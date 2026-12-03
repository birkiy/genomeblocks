"""Cell: the blocks of one cell type, the relations between them, and lazy queries over both.

    cell = gb.Cell("LNCaP", genome="hg19")

    cell["cre"]       = peaks                          # a Loci: intervals
    cell["promoters"] = annot.promoters(1000)          # a Loci
    cell["snps"]      = gwas_sites                     # a Loci of 1-base rows: points
    cell.add("genes", annot.genes, key="gene_name")    # records: columns, no positions
    cell["loops"]     = loops                          # a Pairs: pairs of intervals
    cell["h3k27ac"]   = "h3k27ac.bw"                   # a bigWig path: signal

    cell.relate("snps", "cre", by="overlap")           # computed from coordinates
    cell.relate("cre", "promoters", by="loops")        # through a Pairs block; edges carry loops.score
    cell.relate("genes", "promoters", rows="tss")      # a column of row numbers of the other block
    cell.relate("assoc", "snps", on="rsid")            # a column both blocks hold
    cell.measure("cre", "h3k27ac", stat="mean")        # signal becomes a column of cre

    (cell["snps"].where("p < 5e-8")
         .to("cre").where("h3k27ac > 10")
         .to("promoters").to("genes").where("tpm > 1")
         .paths())

``cell["x"]`` starts a :class:`Chain` at a block. A chain is a plan: ``where``, ``to``, ``having``,
``lacking``, ``count``, ``sum``, ``top``, ``minus``, ``both`` and ``either`` each return a new chain
and compute nothing. A chain is also its table: printing it, ``len``, ``to_pandas`` and every
dataframe protocol run it, as do ``rows`` and ``paths``. ``a & b``, ``a | b`` and ``a - b`` are
``both``, ``either`` and ``minus``. A relation is the distinct pairs of rows of two blocks and is
walked in either direction.
"""
from __future__ import annotations

import ast
import os
import warnings
from collections.abc import Mapping
from typing import Optional

import numpy as np
import scipy.sparse as sp

from ._props import Props, freeze
from ._table import FrameTable
from .bedpe import Pairs
from .genome import _check_names
from .loci import STRANDS, Loci

_INTERVALS = ("intervals", "points")
_CORE = ("chrom", "start", "end", "strand", "length")


# ── small array helpers ──────────────────────────────────────────────────

def _ranges(starts, counts) -> np.ndarray:
    """Concatenated ``arange(s, s + c)`` for every (start, count)."""
    starts, counts = np.asarray(starts, np.int64), np.asarray(counts, np.int64)
    keep = counts > 0
    starts, counts = starts[keep], counts[keep]
    if not len(counts):
        return np.empty(0, np.int64)
    ends = np.cumsum(counts)
    step = np.ones(ends[-1], np.int64)
    step[0] = starts[0]
    step[ends[:-1]] = starts[1:] - (starts[:-1] + counts[:-1] - 1)
    return np.cumsum(step)


def _distinct(*cols):
    """The distinct rows of integer columns, sorted, and for every input row its distinct row."""
    order = np.lexsort(cols[::-1])
    s = [np.asarray(c)[order] for c in cols]
    if not len(order):
        return s, np.empty(0, np.int64)
    new = np.ones(len(order), bool)
    new[1:] = np.logical_or.reduce([c[1:] != c[:-1] for c in s])
    inverse = np.empty(len(order), np.int64)
    inverse[order] = np.cumsum(new) - 1
    return [c[new] for c in s], inverse


def _diag(mask) -> sp.csr_matrix:
    on = np.flatnonzero(mask)
    return sp.csr_matrix((np.ones(len(on), np.int64), (on, on)), shape=(len(mask), len(mask)))


def _reach(m: sp.csr_matrix, mask: np.ndarray) -> np.ndarray:
    """Rows of ``m`` with an entry in a column of ``mask``."""
    return (m @ mask.astype(np.int64)) > 0


def _names(values) -> str:
    return ", ".join(repr(v) for v in values) or "none"


def _once(fn):
    """``fn`` computed on the first call and returned from then on."""
    box = []

    def run():
        if not box:
            box.append(fn())
        return box[0]
    return run


# ── blocks ───────────────────────────────────────────────────────────────

def _is_bigwig(x) -> bool:
    return isinstance(x, (str, os.PathLike)) and str(x).lower().endswith((".bw", ".bigwig"))


class _Block:
    """One named table of a cell: its data, its kind and the columns added through the cell."""

    __slots__ = ("name", "data", "kind", "key", "extra")

    def __init__(self, name: str, data, key: Optional[str]):
        if isinstance(data, Loci):
            kind = "points" if len(data) and bool((data.lengths == 1).all()) else "intervals"
        elif isinstance(data, Pairs):
            kind = "pairs"
        elif _is_bigwig(data) or (isinstance(data, (list, tuple)) and data and all(_is_bigwig(p) for p in data)):
            data = (str(data),) if _is_bigwig(data) else tuple(str(p) for p in data)
            kind = "signal"
        elif isinstance(data, Mapping) or (hasattr(data, "columns") and hasattr(data, "to_numpy")):
            if not isinstance(data, Props):
                data = Props({str(c): np.asarray(data[c]) for c in (data if isinstance(data, Mapping) else data.columns)})
            sizes = {len(v) for v in data.values()}
            if len(sizes) > 1:
                raise ValueError(f"block {name!r}: its columns have different lengths ({sorted(sizes)})")
            kind = "records"
        else:
            hint = ""
            if type(data).__name__ == "Genes":
                hint = "; add its tables instead: genes.genes (records) and genes.promoters(r) (intervals)"
            elif isinstance(data, (str, os.PathLike)):
                hint = ("; read the file first: Loci.make(path) for BED, narrowPeak, bedGraph and VCF, "
                        "Pairs.make(path) for BEDPE, Genes.make(path) for GTF and GFF3")
            raise TypeError(f"block {name!r}: a Loci (intervals), a Pairs (pairs of intervals), a table of columns "
                            f"(records: Props, dict or DataFrame) or a bigWig path (signal), "
                            f"not {type(data).__name__}{hint}")
        self.name, self.data, self.kind, self.extra = name, data, kind, {}
        if key is not None and (kind == "signal" or key not in self.columns()):
            raise ValueError(f"block {name!r}: key {key!r} is not one of its columns ({_names(self.columns())})")
        self.key = key

    def __len__(self) -> int:
        if self.kind == "signal":
            raise TypeError(f"block {self.name!r} is signal: it has no rows; measure it on an interval block "
                            f"(cell.measure(block, {self.name!r}))")
        if self.kind == "records":
            return len(next(iter(self.data.values()), ()))
        return len(self.data)

    def columns(self) -> list:
        if self.kind in _INTERVALS:
            own = list(_CORE) + list(self.data.cols)
        elif self.kind == "pairs":
            own = list(self.data.cols)
        elif self.kind == "records":
            own = list(self.data)
        else:
            own = []
        return own + [c for c in self.extra if c not in own]

    def column(self, name: str) -> np.ndarray:
        if name in self.extra:
            return self.extra[name]
        d = self.data
        if self.kind in _INTERVALS:
            if name == "chrom":
                return d.chroms
            if name == "start":
                return d.starts
            if name == "end":
                return d.ends
            if name == "strand":
                return STRANDS[d.strands]
            if name == "length":
                return d.lengths
            if name in d.cols:
                return d.cols[name]
        elif self.kind == "pairs" and name in d.cols:
            return d.cols[name]
        elif self.kind == "records" and name in d:
            return d[name]
        raise ValueError(f"block {self.name!r} has no column {name!r}; it has {_names(self.columns())}")

    def frame(self, rows: np.ndarray, more: Optional[dict] = None):
        """The given rows as a DataFrame: ``row``, the block's columns, then ``more``."""
        import pandas as pd
        out = {"row": rows}
        if self.kind == "pairs":
            p = self.data.to_pandas().iloc[rows].reset_index(drop=True)
            out.update({c: p[c].to_numpy() for c in p.columns})
            names = list(self.extra)
        else:
            names = [c for c in self.columns() if not (c == "length" and self.kind in _INTERVALS)]
        out.update({c: self.column(c)[rows] for c in names})
        out.update({c: np.asarray(v)[rows] for c, v in (more or {}).items()})
        return pd.DataFrame(out)


# ── relations ────────────────────────────────────────────────────────────

class _Relation:
    """The distinct (row of ``a``, row of ``b``) pairs of one relation, built on first use.

    ``i``, ``j`` are the pairs, ``eid`` the edge of each pair and ``cols`` one value per edge.
    A relation of a block with itself lists every pair in both directions with one shared edge."""

    __slots__ = ("a", "b", "name", "how", "_build", "_shape", "i", "j", "eid", "cols", "_mats")

    def __init__(self, a: str, b: str, name: str, how: str, build, shape):
        self.a, self.b, self.name, self.how, self._build, self._shape = a, b, name, how, build, shape
        self.i = None
        self._mats = {}

    def _edges(self):
        if self.i is None:
            i, j, eid, cols = self._build()
            self.j, self.eid = freeze(np.asarray(j, np.int64)), freeze(np.asarray(eid, np.int64))
            self.cols = {k: freeze(np.asarray(v)) for k, v in cols.items()}
            self.i = freeze(np.asarray(i, np.int64))
        return self

    @property
    def n_edges(self) -> int:
        self._edges()
        return int(self.eid.max()) + 1 if len(self.eid) else 0

    def mat(self, reverse: bool) -> sp.csr_matrix:
        """CSR over (rows of the block walked from, rows of the block walked to); values = edge + 1."""
        if reverse not in self._mats:
            self._edges()
            m = sp.csr_matrix((self.eid + 1, (self.i, self.j)), shape=self._shape)
            m.sort_indices()
            self._mats[False] = m
            self._mats[True] = m if self.a == self.b else m.T.tocsr()
            self._mats[True].sort_indices()
        return self._mats[reverse]


def _by_overlap(la: Loci, lb: Loci):
    i, j = la.overlap_pairs(lb)
    return i, j, np.arange(len(i)), {}


def _cross(x: sp.csr_matrix, ax, y: sp.csr_matrix, ay):
    """(row of x, row of y, loop) for every loop whose ends ``ax`` / ``ay`` are met by those rows."""
    nx, ny = np.diff(x.indptr)[ax], np.diff(y.indptr)[ay]
    k = np.repeat(np.arange(len(ax)), nx)
    rx = x.indices[_ranges(x.indptr[ax], nx)].astype(np.int64)
    rep = ny[k]
    ry = y.indices[_ranges(y.indptr[ay][k], rep)].astype(np.int64)
    return np.repeat(rx, rep), ry, np.repeat(k, rep)


def _by_pairs(la: Loci, lb: Loci, p: Pairs, same: bool):
    """Rows joined by a loop: one end of the loop overlaps the row of ``a``, the other the row of ``b``.

    Each edge sums every numeric column of the loops that join its two rows, each loop once, and
    counts them in ``n``."""
    anchors = p.anchors

    def meets(loci):
        r, a = loci.overlap_pairs(anchors)
        return sp.csr_matrix((np.ones(len(r), np.int8), (a, r)), shape=(len(anchors), len(loci)))

    x = meets(la)
    y = x if same else meets(lb)
    a, b = np.asarray(p.a), np.asarray(p.b)
    parts = [_cross(x, a, y, b), _cross(x, b, y, a)]
    i, j, k = (np.concatenate([t[c] for t in parts]) for c in range(3))
    if same:
        keep = i != j
        i, j, k = i[keep], j[keep], k[keep]
    (i, j, k), _ = _distinct(i, j, k)                       # a loop joins two rows once
    (pi, pj), pair = _distinct(i, j)
    if same:
        (_, _), eid = _distinct(np.minimum(pi, pj), np.maximum(pi, pj))
        once = i < j                                        # the other direction repeats each loop
        edge, loop = eid[pair[once]], k[once]
    else:
        eid = np.arange(len(pi))
        edge, loop = pair, k
    n = int(eid.max()) + 1 if len(eid) else 0
    cols = {c: np.bincount(edge, weights=np.asarray(v, float)[loop], minlength=n)
            for c, v in p.cols.items() if np.asarray(v).dtype.kind in "biuf"}
    cols.setdefault("n", np.bincount(edge, minlength=n))
    return pi, pj, eid, cols


def _by_column(va, vb):
    import pandas as pd
    left = pd.DataFrame({"k": va, "i": np.arange(len(va))}).dropna(subset=["k"])
    right = pd.DataFrame({"k": vb, "j": np.arange(len(vb))}).dropna(subset=["k"])
    m = left.merge(right, on="k")
    (i, j), _ = _distinct(m.i.to_numpy(np.int64), m.j.to_numpy(np.int64))
    return i, j, np.arange(len(i)), {}


def _by_rows(pointer, flip: bool):
    p = np.asarray(pointer, np.int64)
    r = np.flatnonzero(p >= 0)
    (i, j), _ = _distinct(*((p[r], r) if flip else (r, p[r])))
    return i, j, np.arange(len(i)), {}


# ── the cell ─────────────────────────────────────────────────────────────

class Cell:
    """Named blocks on one genome, the relations between their rows, and chains over both.

    A block is set once (``cell[name] = data`` or :meth:`add`); reading ``cell[name]`` or
    ``cell.name`` starts a :class:`Chain` at it, and :meth:`data` returns what was stored.
    ``genome`` is a label (``"hg19"``): a block whose :class:`~genomeblocks.Genome` carries
    another name is refused, and two cells with different labels are not combined."""

    def __init__(self, name: str, genome: Optional[str] = None):
        self.name, self.genome = str(name), genome
        self._blocks: dict = {}
        self._relations: dict = {}          # (a, b) sorted -> {relation name: _Relation}

    # ── blocks ───────────────────────────────────────────────────────────
    def add(self, name: str, data, *, key: Optional[str] = None) -> "Cell":
        """Add a block. ``key`` names the column that ``cell[name][value]`` looks values up in."""
        if not isinstance(name, str) or not name or "." in name or name == "overlap":
            raise ValueError(f"block name {name!r}: a non-empty string without '.', and not 'overlap' "
                             f"(the name of the relation by coordinates)")
        if name in ("name", "genome") or name.startswith("_") or hasattr(type(self), name):
            raise ValueError(f"block name {name!r} is an attribute of Cell; choose another")
        if name in self._blocks:
            raise ValueError(f"block {name!r} exists; blocks are set once (relations and chains rest on them)")
        block = _Block(name, data, key)
        named = getattr(getattr(block.data, "genome", None), "name", None)
        if self.genome is not None and named is not None and str(named) != str(self.genome):
            raise ValueError(f"block {name!r} is on genome {named!r}; cell {self.name!r} is on {self.genome!r}")
        self._blocks[name] = block
        return self

    def __setitem__(self, name: str, data):
        self.add(name, data)

    def __getitem__(self, name: str) -> "Chain":
        b = self._block(name)
        len(b)                                              # a signal block has no rows: raises
        return Chain(self, None, (_Pos(name, ()),), ())

    def __getattr__(self, name: str) -> "Chain":
        blocks = self.__dict__.get("_blocks")
        if blocks is not None and name in blocks:
            return self[name]
        raise AttributeError(f"{type(self).__name__!r} has no attribute or block {name!r}")

    def __contains__(self, name) -> bool:
        return name in self._blocks

    def _block(self, name) -> _Block:
        if name not in self._blocks:
            raise KeyError(f"no block {name!r} in cell {self.name!r}; it has {_names(self._blocks)}")
        return self._blocks[name]

    @property
    def blocks(self) -> dict:
        """``{name: kind}`` in the order the blocks were added."""
        return {k: b.kind for k, b in self._blocks.items()}

    def data(self, name: str):
        """The object stored as block ``name`` (a Loci, a Pairs, a Props, or bigWig paths)."""
        return self._block(name).data

    def column(self, block: str, name: str, values) -> "Cell":
        """Add (or replace) a column of a block: one value per row, kept in the cell."""
        b = self._block(block)
        v = freeze(np.asarray(values))
        if v.shape != (len(b),):
            raise ValueError(f"column {name!r} of {block!r}: one value per row ({len(b)}), got shape {v.shape}")
        if not isinstance(name, str) or not name.isidentifier():
            raise ValueError(f"column name {name!r} must be an identifier, so that where() can name it")
        b.extra[name] = v
        return self

    def measure(self, block: str, signal: str, *, stat: str = "mean", name: Optional[str] = None) -> "Cell":
        """Summarise a signal block over every row of an interval block, as a column of that block.

        ``stat`` is a statistic of the bigWig handle (mean, min, max, sum, std, coverage) over the
        bases of the row; rows without data get NaN; several files are averaged. The column is
        named after the signal block unless ``name`` is given. A file whose chromosomes are named
        in another style raises; rows on chromosomes a file lacks get NaN, with one warning."""
        from .backends.bigwig import open_bigwig
        b, s = self._block(block), self._block(signal)
        if b.kind not in _INTERVALS or s.kind != "signal":
            raise TypeError(f"measure(block, signal): an interval block and a signal block, "
                            f"got {block!r} ({b.kind}) and {signal!r} ({s.kind})")
        loci = b.data
        chroms, starts, ends = loci.chroms.tolist(), loci.starts.tolist(), loci.ends.tolist()
        per_file = np.empty((len(s.data), len(loci)))
        on = {}
        for c in chroms:
            on[c] = on.get(c, 0) + 1
        for f, path in enumerate(s.data):
            h = open_bigwig(path)
            try:
                known = set(h.chroms())
                lack = _check_names(list(on), known)        # another naming style raises
                if chroms and not known.intersection(chroms):
                    raise ValueError(f"{path}: none of the chromosomes of {block!r} "
                                     f"({_names(sorted(set(chroms))[:3])}, ...) is in the file "
                                     f"({_names(sorted(known)[:3])}, ...); rename one side (Loci.rename_chroms)")
                if lack:
                    warnings.warn(f"{sum(on[c] for c in lack):,} rows of {block!r} lie on chromosomes {path} lacks "
                                  f"({', '.join(lack[:3])}{', ...' if len(lack) > 3 else ''}): they get NaN",
                                  UserWarning, stacklevel=2)
                per_file[f] = [h.stats_array(c, a, e, n_bins=1, stat=stat, missing=np.nan)[0]
                               for c, a, e in zip(chroms, starts, ends)]
            finally:
                h.close()
        with np.errstate(invalid="ignore"):
            values = per_file[0] if len(per_file) == 1 else np.nanmean(per_file, axis=0)
        return self.column(block, name or signal, values)

    # ── relations ────────────────────────────────────────────────────────
    def relate(self, a: str, b: str, *, by: Optional[str] = None, on: Optional[str] = None,
               rows: Optional[str] = None) -> "Cell":
        """Declare how the rows of two blocks are related; chains hop along it in both directions.

        ``by="overlap"``: rows that share a base (two interval blocks).
        ``by=<pairs block>``: rows joined by a pair of that block, one end on each; the edges carry
        the pairs' numeric columns, summed over the pairs that join the two rows.
        ``on=<column>``: rows with the same value in a column both blocks hold.
        ``rows=<column>``: a column of one block holding row numbers of the other (-1: none).

        The relation is named ``"overlap"``, the pairs block, or the column: ``.to(b, via=name)``."""
        given = [k for k, v in (("by", by), ("on", on), ("rows", rows)) if v is not None]
        if len(given) != 1:
            raise ValueError(f"relate({a!r}, {b!r}): give one of by=, on=, rows= (got {_names(given)})")
        A, B = self._block(a), self._block(b)
        shape = (len(A), len(B))

        def intervals(what):
            for x in (A, B):
                if x.kind not in _INTERVALS:
                    fix = (f"; a table with chrom, start and end columns is added as Loci.from_frame(table)"
                           if x.kind == "records" and {"chrom", "start", "end"} <= set(x.columns()) else "")
                    raise TypeError(f"relate(..., {what}) needs interval blocks; {x.name!r} is {x.kind}{fix}")

        if by is not None and by != "overlap":
            intervals(f"by={by!r}")
            P = self._block(by)
            if P.kind != "pairs":
                raise TypeError(f"by={by!r}: 'overlap' or a pairs block; {by!r} is {P.kind}")
            name, how = by, "pairs"
            build = lambda: _by_pairs(A.data, B.data, P.data, a == b)        # noqa: E731
        elif a == b:
            raise ValueError(f"a block is related to itself only through a pairs block (by=<pairs block>), not {given[0]}=")
        elif by == "overlap":
            intervals("by='overlap'")
            name, how = "overlap", "overlap"
            build = lambda: _by_overlap(A.data, B.data)                      # noqa: E731
        elif on is not None:
            for x in (A, B):
                if on not in x.columns():
                    raise ValueError(f"on={on!r}: block {x.name!r} has no such column ({_names(x.columns())})")
            name, how = on, "column"
            build = lambda: _by_column(A.column(on), B.column(on))           # noqa: E731
        else:
            holders = [x for x in (A, B) if rows in x.columns()]
            if len(holders) != 1:
                raise ValueError(f"rows={rows!r}: the column must be in exactly one of {a!r} and {b!r} "
                                 f"(found in {len(holders)})")
            holder, target = holders[0], (B if holders[0] is A else A)
            p = np.asarray(holder.column(rows))
            if p.dtype.kind not in "iu" or (len(p) and (p.min() < -1 or p.max() >= len(target))):
                raise ValueError(f"rows={rows!r}: {holder.name}.{rows} must hold int rows of {target.name!r} "
                                 f"(0 to {len(target) - 1}, or -1 for none)")
            name, how = rows, "rows"
            build = lambda: _by_rows(p, holder is B)                         # noqa: E731
        slot = self._relations.setdefault(tuple(sorted((a, b))), {})
        if name in slot:
            raise ValueError(f"{a!r} and {b!r} are already related by {name!r}")
        slot[name] = _Relation(a, b, name, how, build, shape)
        return self

    @property
    def relations(self) -> list:
        """``(a, b, name)`` of every relation, in the order declared."""
        return [(r.a, r.b, r.name) for slot in self._relations.values() for r in slot.values()]

    def _hop(self, x: str, y: str, via: Optional[str]):
        """The relation between two blocks and whether it is walked from its ``b`` side."""
        self._block(y)
        slot = self._relations.get(tuple(sorted((x, y))), {})
        if not slot:
            near = sorted({n for pair in self._relations for n in pair if x in pair and n != x})
            raise ValueError(f"{x!r} and {y!r} are not related; {x!r} is related to {_names(near)} "
                             f"(declare it: cell.relate({x!r}, {y!r}, by=... / on=... / rows=...))")
        if via is None and len(slot) > 1:
            raise ValueError(f"{x!r} and {y!r} are related by {_names(slot)}; pick one with via=")
        if via is not None and via not in slot:
            raise ValueError(f"{x!r} and {y!r} are not related by {via!r} (they are by {_names(slot)})")
        r = slot[via] if via is not None else next(iter(slot.values()))
        return r, r.a != x

    # ── chains ───────────────────────────────────────────────────────────
    def path(self, *blocks) -> "Chain":
        """``cell.path("snps", "cre", "genes")`` is ``cell["snps"].to("cre").to("genes")``; a
        ``(block, via)`` tuple picks the relation of a hop."""
        if not blocks:
            raise ValueError("path() needs at least one block")
        first, rest = blocks[0], blocks[1:]
        if not isinstance(first, str):
            raise TypeError("a path starts at a block name")
        c = self[first]
        for step in rest:
            c = c >> step
        return c

    def __repr__(self) -> str:
        head = f"Cell {self.name!r}" + (f" ({self.genome})" if self.genome else "")
        lines = [f"{head}: {len(self._blocks)} blocks, {len(self.relations)} relations"]
        for k, b in self._blocks.items():
            rows = f"{len(b.data)} file(s)" if b.kind == "signal" else f"{len(b):,} rows"
            lines.append(f"  {k:<14} {b.kind:<10} {rows}" + (f"  key={b.key}" if b.key else ""))
        lines += [f"  {a} -- {b}  by {n}" for a, b, n in self.relations]
        return "\n".join(lines)


# ── chains ───────────────────────────────────────────────────────────────

class _Pos:
    """One block on a chain's route and the filters applied while standing on it."""
    __slots__ = ("block", "filters")

    def __init__(self, block: str, filters: tuple):
        self.block, self.filters = block, filters


class _Result:
    """What running a chain gives: per position the rows selected walking forward, the rows on a
    complete route, the columns computed on the way, and the row order of the last ``top``."""
    __slots__ = ("forward", "alive", "extra", "order")

    def __init__(self, forward, alive, extra, order):
        self.forward, self.alive, self.extra, self.order = forward, alive, extra, order


class Chain(FrameTable):
    """A lazy selection of rows that walks from block to block along the cell's relations.

    Every verb returns a new chain and computes nothing. The chain is also the table of its rows:
    printing it, ``len``, ``columns``, ``head``, :meth:`to_pandas`, ``to_polars``, ``to_arrow`` and
    the dataframe protocols run it once and keep the result. :meth:`rows` gives the row numbers
    and :meth:`paths` one row per route.

    ``chain >> "block"`` is ``chain.to("block")``, ``chain >> other`` hops to the block of another
    chain and keeps its rows, and ``chain[value]`` keeps the rows whose key column holds ``value``.
    ``a & b`` is ``a.both(b)``, ``a | b`` is ``a.either(b)``, ``a - b`` is ``a.minus(b)`` and
    ``a ^ b`` is the rows of either that the other does not match."""

    __slots__ = ("_cell", "_src", "_pos", "_hops", "_res")
    __iter__ = None                                         # a chain is a table, not a sequence of rows

    def __init__(self, cell: Cell, src, pos: tuple, hops: tuple):
        self._cell, self._src, self._pos, self._hops = cell, src, pos, hops
        self._res = None

    # ── building ─────────────────────────────────────────────────────────
    def _filtered(self, f: tuple) -> "Chain":
        last = self._pos[-1]
        return Chain(self._cell, self._src, self._pos[:-1] + (_Pos(last.block, last.filters + (f,)),), self._hops)

    @property
    def block(self) -> str:
        """The block the chain stands on."""
        return self._pos[-1].block

    def where(self, expr: Optional[str] = None, **equals) -> "Chain":
        """Keep the rows for which ``expr`` holds: an expression over the block's columns
        (``"h3k27ac > 10 and chrom == 'chr8'"``). ``column=value`` keywords test equality."""
        if expr is None and not equals:
            raise ValueError("where() needs an expression or column=value keywords")
        c = self
        if expr is not None:
            if not isinstance(expr, str):
                raise TypeError(f"where() takes an expression string, not {type(expr).__name__}")
            ast.parse(expr, mode="eval")                    # a syntax error surfaces here, not at collect()
            c = c._filtered(("expr", expr))
        return c._filtered(("eq", dict(equals))) if equals else c

    def __getitem__(self, value) -> "Chain":
        b = self._cell._block(self.block)
        if b.key is None:
            raise ValueError(f"block {b.name!r} has no key column; add it with "
                             f"cell.add({b.name!r}, data, key=...) or filter with where()")
        return self._filtered(("eq", {b.key: value}))

    def to(self, block: str, via: Optional[str] = None) -> "Chain":
        """Hop to a related block: the rows linked to the current rows."""
        r, reverse = self._cell._hop(self.block, block, via)
        return Chain(self._cell, self._src, self._pos + (_Pos(block, ()),), self._hops + ((r, reverse),))

    def __rshift__(self, step) -> "Chain":
        if isinstance(step, Chain):
            return self.to(step.block).both(step)
        if isinstance(step, tuple) and len(step) == 2:
            return self.to(*step)
        if isinstance(step, str):
            return self.to(step)
        raise TypeError(f">> takes a block name, a (block, via) tuple or a chain, not {type(step).__name__}")

    def _link(self, other, via, negate: bool) -> "Chain":
        target = other.block if isinstance(other, Chain) else other
        r, reverse = self._cell._hop(self.block, target, via)
        return self._filtered(("link", r, reverse, other if isinstance(other, Chain) else None, negate))

    def having(self, other, via: Optional[str] = None) -> "Chain":
        """Keep the rows linked to a row of a related block (or to a row of a chain standing on
        it), without moving."""
        return self._link(other, via, False)

    def lacking(self, other, via: Optional[str] = None) -> "Chain":
        """Keep the rows with no link to a related block (or to the rows of a chain), without moving."""
        return self._link(other, via, True)

    def both(self, other: "Chain") -> "Chain":
        """Rows also selected by ``other``. On another table: rows that overlap its rows (interval
        blocks) or share its key (records)."""
        return self._filtered(("set", self._other(other), False))

    def minus(self, other: "Chain") -> "Chain":
        """Rows not selected by ``other`` (on another table: not overlapping, or not sharing a key)."""
        return self._filtered(("set", self._other(other), True))

    def either(self, other: "Chain") -> "Chain":
        """Rows selected by this chain or by ``other``. On another table the result is a new
        table: this chain's rows, then the rows of ``other`` that ``both`` would not match."""
        other = self._other(other)
        cell, name = self._cell, self.block
        if other._cell is cell and other.block == name:
            def src():
                mask = np.zeros(len(cell._block(name)), bool)
                mask[self.rows()] = True
                mask[other.rows()] = True
                return mask, {}, None
            return Chain(cell, _once(src), (_Pos(name, ()),), ())
        mine, theirs = self._data(), other.minus(self)._data()
        if isinstance(mine, Loci):
            union = mine + theirs
        else:
            union = Props({c: np.concatenate([mine[c], theirs[c]]) for c in mine if c in theirs})
        out = Cell(cell.name if other._cell is cell else f"{cell.name} | {other._cell.name}", cell.genome)
        out.add(name, union)
        key = cell._block(name).key
        if key in out._blocks[name].columns():
            out._blocks[name].key = key
        return out[name]

    def __and__(self, other) -> "Chain":
        return self.both(other)

    def __or__(self, other) -> "Chain":
        return self.either(other)

    def __sub__(self, other) -> "Chain":
        return self.minus(other)

    def __xor__(self, other) -> "Chain":
        return self.minus(other).either(self._other(other).minus(self))

    def _other(self, other) -> "Chain":
        if not isinstance(other, Chain):
            hint = "; start one at a block: cell[name]" if isinstance(other, str) else ""
            raise TypeError(f"a set operation takes another chain, not {type(other).__name__}{hint}")
        g, h = self._cell.genome, other._cell.genome
        if g is not None and h is not None and g != h:
            raise ValueError(f"cells {self._cell.name!r} ({g}) and {other._cell.name!r} ({h}) are on different genomes")
        return other

    def count(self, by: Optional[str] = None, name: str = "count") -> "Chain":
        """Per row of block ``by`` (default: where the chain started), the number of distinct rows
        of the current block it reaches. The result stands on ``by`` with the column ``name``."""
        p = self._by(by)

        def values(res):
            return np.asarray(self._compose(p, len(self._pos) - 1, res).sum(axis=1)).ravel()
        return self._aggregated(p, name, values)

    def sum(self, col: str, by: Optional[str] = None, name: Optional[str] = None) -> "Chain":
        """Per row of block ``by``, the sum of ``col`` over the distinct rows (or edges) it reaches.

        ``col`` is a column of the current block, ``"block.column"`` for another block of the
        route, or ``"relation.column"`` for an edge column of a hop (``"loops.score"``). NaN adds 0."""
        p = self._by(by)
        hop, q, column = self._column(col)

        def values(res):
            if hop is None:
                v = np.nan_to_num(np.asarray(self._cell._block(self._pos[q].block).column(column), float))
                return self._compose(p, q, res) @ v
            r, reverse = self._hops[hop]
            m = r.mat(reverse)                               # rows at hop -> rows at hop + 1, values = edge + 1
            m = (_diag(res.alive[hop]) @ m @ _diag(res.alive[hop + 1])).tocoo()
            row, col, edge = m.row[m.data > 0], m.col[m.data > 0], m.data[m.data > 0] - 1
            side, at = (row, hop) if p <= hop else (col, hop + 1)
            touch = sp.csr_matrix((np.ones(len(edge), np.int64), (side, edge)),
                                  shape=(len(res.alive[at]), r.n_edges))
            reach = (self._compose(p, at, res) @ touch).tocsr()
            reach.data[:] = 1                                # an edge counts once per row of `by`
            return reach @ np.nan_to_num(np.asarray(r.cols[column], float))
        return self._aggregated(p, name or col.replace(".", "_"), values)

    def top(self, n: int, col: Optional[str] = None) -> "Chain":
        """The ``n`` rows with the highest ``col`` (default: the column of the last ``count`` / ``sum``)."""
        if int(n) < 1:
            raise ValueError(f"top(n): n must be at least 1, got {n}")
        return self._filtered(("top", int(n), col))

    # ── running ──────────────────────────────────────────────────────────
    def rows(self, at: Optional[str] = None) -> np.ndarray:
        """Row numbers selected at block ``at`` of the route (default: where the chain stands):
        the rows that lie on a complete route."""
        res, p = self._run(), self._at(at)
        return self._ordered(res, p)

    def to_pandas(self, at: Optional[str] = None):
        """The selected rows of block ``at`` (default: where the chain stands) as a DataFrame:
        ``row``, the block's columns and the columns computed by ``count`` / ``sum``."""
        res, p = self._run(), self._at(at)
        return self._cell._block(self._pos[p].block).frame(self._ordered(res, p), res.extra[p])

    collect = to_pandas                                     # the spelling of 3.0 drafts and of polars

    def __len__(self) -> int:
        return len(self.rows())

    def __array__(self, dtype=None, copy=None):
        return self.to_pandas().to_numpy(dtype=dtype)

    @property
    def columns(self) -> list:
        """The columns of the chain's table, in the order of :meth:`to_pandas`."""
        b, extra = self._cell._block(self.block), self._run().extra[-1]
        return list(b.frame(np.empty(0, np.int64), extra).columns)

    def _preview(self, n: int = 10):
        """(number of rows, the first rows and the last rows as one DataFrame, rows in the first part)."""
        res = self._run()
        rows = self._ordered(res, len(self._pos) - 1)
        first = len(rows) if len(rows) <= n else n // 2
        shown = rows if len(rows) <= n else np.concatenate([rows[:first], rows[first - n:]])
        return len(rows), self._cell._block(self.block).frame(shown, res.extra[-1]), first

    def paths(self, cols: Optional[dict] = None):
        """Every complete route as a DataFrame, one row per route: the row number at each block
        (columns named by block; a block met twice is ``name_2``), ``block.key`` for blocks with a
        key, the edge columns of each hop as ``relation.column``, and ``block.column`` for the
        columns asked for in ``cols={block: [columns]}``."""
        import pandas as pd
        res, labels = self._run(), self._labels()
        unknown = set(cols or {}) - set(labels)
        if unknown:
            raise ValueError(f"cols= names {_names(sorted(unknown))}, not a block of the route ({_names(labels)})")
        route = [self._ordered(res, 0)]
        edges = []
        for h, (r, reverse) in enumerate(self._hops):
            m = (r.mat(reverse) @ _diag(res.alive[h + 1])).tocsr()
            m.eliminate_zeros()
            m.sort_indices()                                 # routes come out in row order
            at = route[-1]
            n = np.diff(m.indptr)[at]
            pick = _ranges(m.indptr[at], n)
            back = np.repeat(np.arange(len(at)), n)
            route = [x[back] for x in route] + [m.indices[pick].astype(np.int64)]
            edges = [e[back] for e in edges] + [m.data[pick] - 1]
        out = {}
        for p, label in enumerate(labels):
            b = self._cell._block(self._pos[p].block)
            out[label] = route[p]
            wanted = ([b.key] if b.key else []) + [c for c in (cols or {}).get(label, []) if c != b.key]
            for c in wanted:
                out[f"{label}.{c}"] = b.column(c)[route[p]]
            for c, v in res.extra[p].items():
                out[f"{label}.{c}"] = v[route[p]]
            if p < len(self._hops):
                r = self._hops[p][0]
                for c, v in r.cols.items():
                    k = f"{r.name}.{c}"
                    out[k if k not in out else f"{k}_{p + 1}"] = v[edges[p]]
        return pd.DataFrame(out)

    def _labels(self) -> list:
        seen, out = {}, []
        for pos in self._pos:
            seen[pos.block] = seen.get(pos.block, 0) + 1
            out.append(pos.block if seen[pos.block] == 1 else f"{pos.block}_{seen[pos.block]}")
        return out

    def _at(self, at: Optional[str]) -> int:
        if at is None:
            return len(self._pos) - 1
        labels = self._labels()
        if at not in labels:
            raise ValueError(f"{at!r} is not a block of the route ({_names(labels)})")
        return labels.index(at)

    def _by(self, by: Optional[str]) -> int:
        p = 0 if by is None else self._at(by)
        if p == len(self._pos) - 1:
            raise ValueError("an aggregate counts the rows the chain stands on, per row of an earlier block of "
                             "the route: hop first (cell['genes'].to('promoters').count()), or name that block in by=")
        return p

    def _column(self, col: str):
        """(hop, position, column): where the column summed by :meth:`sum` lives."""
        labels, last = self._labels(), len(self._pos) - 1
        if "." not in col:
            self._cell._block(self._pos[last].block).column(col)
            return None, last, col
        head, column = col.split(".", 1)
        hops = [h for h, (r, _) in enumerate(self._hops) if r.name == head and column in r._edges().cols]
        if len(hops) == 1:
            return hops[0], None, column
        if len(hops) > 1:
            raise ValueError(f"{col!r}: {len(hops)} hops of the route go through {head!r}; sum one hop at a time")
        if head in labels:
            q = labels.index(head)
            self._cell._block(self._pos[q].block).column(column)
            return None, q, column
        via = sorted({r.name for r, _ in self._hops})
        raise ValueError(f"{col!r}: {head!r} is neither a block of the route ({_names(labels)}) nor a relation "
                         f"of it with that column ({_names(via)})")

    def _aggregated(self, p: int, name: str, values) -> "Chain":
        if not name.isidentifier():
            raise ValueError(f"column name {name!r} must be an identifier, so that where() and top() can name it")
        block = self._pos[p].block

        def src():
            res = self._run()
            return res.forward[p], {name: np.asarray(values(res))}, None
        return Chain(self._cell, _once(src), (_Pos(block, ()),), ())

    def _compose(self, p: int, q: int, res: _Result) -> sp.csr_matrix:
        """Pattern over (rows at position p, rows at position q): q is reached from p along the
        route through rows that lie on a complete route."""
        m = _diag(res.alive[p])
        step = 1 if q >= p else -1
        for k in range(p, q, step):
            h = k if step == 1 else k - 1
            r, reverse = self._hops[h]
            m = (m @ r.mat(reverse if step == 1 else not reverse) @ _diag(res.alive[k + step])).tocsr()
            m.eliminate_zeros()
            m.data[:] = 1
        return m

    def _ordered(self, res: _Result, p: int) -> np.ndarray:
        rows = np.flatnonzero(res.alive[p])
        order = res.order[p]
        return rows if order is None else order[res.alive[p][order]]

    def _run(self) -> _Result:
        if self._res is not None:
            return self._res
        cell = self._cell
        forward, extra, order = [], [], []
        for p, pos in enumerate(self._pos):
            b = cell._block(pos.block)
            if p == 0:
                mask, ex, od = self._src() if self._src is not None else (np.ones(len(b), bool), {}, None)
            else:
                r, reverse = self._hops[p - 1]
                mask, ex, od = _reach(r.mat(not reverse), forward[-1]), {}, None
            for f in pos.filters:
                mask, od = self._apply(b, f, mask, ex, od)
            forward.append(mask)
            extra.append(ex)
            order.append(od)
        alive = list(forward)
        for p in range(len(self._pos) - 2, -1, -1):
            r, reverse = self._hops[p]
            alive[p] = alive[p] & _reach(r.mat(reverse), alive[p + 1])
        self._res = _Result(forward, alive, extra, order)
        return self._res

    def _apply(self, b: _Block, f: tuple, mask: np.ndarray, extra: dict, order):
        kind = f[0]
        if kind == "expr":
            keep = _evaluate(b, f[1], extra)
        elif kind == "eq":
            keep = np.ones(len(mask), bool)
            for c, v in f[1].items():
                col = extra[c] if c in extra else b.column(c)
                many = isinstance(v, (list, tuple, set, frozenset, np.ndarray))
                keep &= np.isin(col, list(v)) if many else np.asarray(col == v, bool)
        elif kind == "link":
            _, r, reverse, other, negate = f
            target = np.ones(r.mat(reverse).shape[1], bool)
            if other is not None:
                target[:] = False
                target[other.rows()] = True
            keep = _reach(r.mat(reverse), target) != negate
        elif kind == "set":
            _, other, negate = f
            keep = self._shared(b, other) != negate
        else:                                                # top
            _, n, col = f
            names = list(extra) + [c for c in b.columns() if c not in extra]
            if col is None:
                if not extra:
                    raise ValueError(f"top(n) without a column follows count() or sum(); name one: "
                                     f"top(n, col) with one of {_names(names)}")
                col = list(extra)[-1]
            v = np.asarray(extra[col] if col in extra else b.column(col), float)
            rows = np.flatnonzero(mask & ~np.isnan(v))
            rows = rows[np.argsort(-v[rows], kind="stable")][:n]
            keep = np.zeros(len(mask), bool)
            keep[rows] = True
            return mask & keep, rows
        mask = mask & keep
        return mask, (None if order is None else order[mask[order]])

    def _shared(self, b: _Block, other: "Chain") -> np.ndarray:
        """Rows of ``b`` that ``other`` selects too: the same rows, overlapping rows, or equal keys."""
        ob = other._cell._block(other.block)
        if other._cell is self._cell and ob is b:
            keep = np.zeros(len(b), bool)
            keep[other.rows()] = True
            return keep
        if b.kind in _INTERVALS and ob.kind in _INTERVALS:
            return b.data.overlap_any(ob.data.take(np.sort(other.rows())))
        if b.key is not None and ob.key is not None:
            return np.isin(b.column(b.key), ob.column(ob.key)[other.rows()])
        raise TypeError(f"cannot compare block {b.name!r} ({b.kind}) with block {ob.name!r} ({ob.kind}): two interval "
                        f"blocks are compared by overlap, two other tables by their key columns (add(..., key=))")

    def _data(self):
        """The selected rows as a table of the block's own type (a Loci or a Props)."""
        b, rows = self._cell._block(self.block), np.sort(self.rows())
        if b.kind in _INTERVALS:
            out = b.data.take(rows)
            for c, v in b.extra.items():
                out[c] = v[rows]
            return out
        if b.kind == "records":
            return Props({c: b.column(c)[rows] for c in b.columns()})
        raise TypeError(f"either() across two tables works on interval and record blocks, not {b.kind}")

    def _plan(self) -> str:
        def show(f):
            if f[0] == "expr":
                return f[1]
            if f[0] == "eq":
                return ", ".join(f"{k}={v!r}" for k, v in f[1].items())
            if f[0] == "link":
                return ("lacking " if f[4] else "having ") + (f[1].a if f[2] else f[1].b)
            if f[0] == "set":
                return ("minus " if f[2] else "both ") + f[1].block
            return f"top {f[1]}"
        steps = []
        for p, pos in enumerate(self._pos):
            via = f" -{self._hops[p - 1][0].name}-> " if p else ""
            steps.append(via + pos.block + "".join(f" [{show(f)}]" for f in pos.filters))
        return f"Chain({self._cell.name}: {'(computed) ' if self._src is not None else ''}{''.join(steps)})"

    def __repr__(self) -> str:
        plan = self._plan()
        try:
            n, frame, first = self._preview()
        except Exception as e:                               # noqa: BLE001 - a repr states the failure, it does not raise
            return f"{plan}\n  not run: {type(e).__name__}: {e}"
        head = f"{plan}\n{n:,} row{'' if n == 1 else 's'} of {self.block}"
        if not n:
            return head
        lines = frame.to_string(index=False).split("\n")
        if n > len(frame):
            lines.insert(first + 1, "...")
        return head + "\n" + "\n".join(lines)

    def _repr_html_(self) -> str:
        from html import escape
        from ._display import table_html
        plan = self._plan()
        try:
            n, frame, first = self._preview()
        except Exception as e:                               # noqa: BLE001
            return f"<div><b>{escape(plan)}</b><br>not run: {escape(type(e).__name__)}: {escape(str(e))}</div>"
        body = [[f"{v:,}" if isinstance(v, (int, np.integer)) and c in ("row", "start", "end") else str(v)
                 for c, v in zip(frame.columns, r)] for r in frame.itertuples(index=False)]
        return table_html(f"{self.block} · {n:,} row{'' if n == 1 else 's'}", list(frame.columns), body,
                          gap_after=first - 1 if n > len(frame) else None, note=plan)


def _evaluate(b: _Block, expr: str, extra: dict) -> np.ndarray:
    """A boolean per row of the block from an expression over its columns."""
    import pandas as pd
    used = {n.id for n in ast.walk(ast.parse(expr, mode="eval")) if isinstance(n, ast.Name)}
    have = set(b.columns()) | set(extra)
    unknown = sorted(used - have - {"True", "False", "None"})
    if unknown:
        raise ValueError(f"where({expr!r}): block {b.name!r} has no column {_names(unknown)}; "
                         f"it has {_names(list(extra) + b.columns())}")
    frame = pd.DataFrame({c: (extra[c] if c in extra else b.column(c)) for c in used & have}, index=range(len(b)))
    out = np.asarray(frame.eval(expr, engine="python"))
    if out.shape != (len(b),) or out.dtype != bool:
        raise ValueError(f"where({expr!r}) must give one True / False per row of {b.name!r}; "
                         f"it gave {out.dtype} of shape {out.shape}")
    return out

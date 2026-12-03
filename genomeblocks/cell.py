"""Cell: the blocks of one cell type, the relations between them, and chains over both.

    cell = gb.Cell("LNCaP", genome="hg19")

    cell["cre"]       = peaks                          # a Loci: intervals
    cell["promoters"] = annot.promoters(1000)          # a Loci
    cell["snps"]      = gwas_sites                     # a Loci of 1-base rows: points
    cell.add("genes", annot.genes, key="gene_name")    # records: columns, no positions
    cell["loops"]     = loops                          # a Pairs: pairs of intervals
    cell["h3k27ac"]   = "h3k27ac.bw"                   # a bigWig path: signal
    cell["hic"]       = "hic.mcool"                    # a .cool / .mcool path: contacts

    cell.relate("snps & cre", "cre > promoters @ loops", "genes ~ promoters @ tss")   # the same, as strings

    cell.relate("snps", "cre", by="overlap")           # computed from coordinates
    cell.relate("cre", "promoters", by="loops")        # through a Pairs block; edges carry loops.score
    cell.relate("genes", "promoters", rows="tss")      # a column of row numbers of the other block
    cell.relate("assoc", "snps", on="rsid")            # a column both blocks hold
    cell.measure("cre", "h3k27ac", stat="mean")        # signal becomes a column of cre
    cell.measure(("cre", "promoters"), "hic", resolution=5000)   # contacts become a column of the edges

    (cell["snps"].where("p < 5e-8")
         .to("cre").where("h3k27ac > 10")
         .to("promoters").to("genes").where("tpm > 1")
         .collect())

``cell["x"]`` starts a :class:`Chain` at a block. ``where``, ``to``, ``having``, ``lacking``,
``count``, ``sum``, ``top``, ``minus``, ``both`` and ``either`` each return a new chain, and each
computes its rows as it is written, so a wrong name raises on its own line and a chain is a value
that later changes to the cell do not touch. A chain is the table of the rows of the block it
stands on: it prints, has a ``len`` and passes to pandas, polars and Arrow. ``collect`` gives the
routes instead, one row for each. ``a & b``, ``a | b`` and ``a - b`` are ``both``, ``either`` and
``minus``. ``chain @ "loops"`` names the relation a hop to that chain
goes through: ``cell.cre >> cell.promoters @ "loops"``. A relation is the distinct pairs of rows of
two blocks and is walked in either direction.

A ``Loci`` that is not a block of the cell can stand where a chain stands: ``cell.cre & peaks``,
``cell.cre.having(peaks)``, ``cell.cre >> peaks``, and ``peaks @ "loops"`` for the rows joined to
it by a pairs block. Nothing is kept: the test is built each time, so declare what several
questions share.
"""
from __future__ import annotations

import ast
import os
import re
import warnings
from collections.abc import Mapping
from typing import Optional

import numpy as np
import scipy.sparse as sp

from ._props import Props, freeze
from ._table import FrameTable
from .backends.cooler import is_cooler
from .bedpe import Pairs
from .genome import _check_names
from .loci import STRANDS, Loci

_INTERVALS = ("intervals", "points")
_DENSE = ("signal", "contacts")                             # kinds without rows: they are measured
_SYMBOLS = "@>~&|"                                          # the symbols of relate("a > b @ loops") and of "b @ loops"
_COMPACT = re.compile(r"^\s*([^\s@>~&|]+)\s*([>~&])\s*([^\s@>~&|]+)\s*(?:@\s*([^\s@>~&|]+)\s*)?$")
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


def _taken(name: str, where: str) -> str:
    """The message for a column that exists and was not asked to be replaced."""
    return (f"column {name!r} of {where} exists; pass overwrite=True to replace it. Chains written before "
            f"keep their rows, which were chosen on the old values")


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
        elif is_cooler(data):
            data, kind = os.fspath(data), "contacts"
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
                            f"(records: Props, dict or DataFrame), a bigWig path (signal) or a .cool / .mcool "
                            f"path (contacts), not {type(data).__name__}{hint}")
        self.name, self.data, self.kind, self.extra = name, data, kind, {}
        if key is not None and (kind in _DENSE or key not in self.columns()):
            raise ValueError(f"block {name!r}: key {key!r} is not one of its columns ({_names(self.columns())})")
        self.key = key

    def __len__(self) -> int:
        if self.kind == "signal":
            raise TypeError(f"block {self.name!r} is signal: it has no rows; measure it on an interval block "
                            f"(cell.measure(block, {self.name!r}))")
        if self.kind == "contacts":
            raise TypeError(f"block {self.name!r} is contacts: it has no rows; measure it on a relation or on a "
                            f"pairs block (cell.measure((a, b), {self.name!r}))")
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

    def new(self, name: str, overwrite: bool) -> None:
        """Refuse a column name that is taken, unless ``overwrite``."""
        if not overwrite and name in self.columns():
            raise ValueError(_taken(name, f"block {self.name!r}"))

    def hold(self, cell: str) -> None:
        """From here on the table refuses to replace or remove one of its columns in place:
        chains rest on them, and :meth:`Cell.column` is where a column is replaced."""
        cols = {"records": self.data, "pairs": getattr(self.data, "cols", None)}.get(
            self.kind, getattr(self.data, "_cols", None))
        if isinstance(cols, Props):
            cols._hold(self.name, cell)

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

    __slots__ = ("a", "b", "name", "how", "_build", "_shape", "i", "j", "eid", "cols", "_mats", "_ends")

    def __init__(self, a: str, b: str, name: str, how: str, build, shape):
        self.a, self.b, self.name, self.how, self._build, self._shape = a, b, name, how, build, shape
        self.i = self._ends = None
        self._mats = {}

    def __str__(self) -> str:
        return f"relation {self.name!r} of {self.a!r} and {self.b!r}"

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

    def ends(self):
        """(row of ``a``, row of ``b``) of every edge, in edge order. A relation of a block with
        itself gives the lower row first."""
        if self._ends is None:
            self._edges()
            keep = self.i < self.j if self.a == self.b else slice(None)
            o = np.argsort(self.eid[keep], kind="stable")
            self._ends = (freeze(self.i[keep][o]), freeze(self.j[keep][o]))
        return self._ends

    def new(self, name: str, overwrite: bool) -> None:
        """Refuse an edge column name that is taken, unless ``overwrite``."""
        if not overwrite and name in self._edges().cols:
            raise ValueError(_taken(name, f"the {self}"))

    def set(self, name: str, values, overwrite: bool = False):
        """Add an edge column, one value per edge. A name that is taken needs ``overwrite``."""
        v = freeze(np.asarray(values))
        if v.shape != (self.n_edges,):
            raise ValueError(f"column {name!r} of the {self}: one value per edge ({self.n_edges}), got shape {v.shape}")
        if not isinstance(name, str) or not name.isidentifier():
            raise ValueError(f"column name {name!r} must be an identifier, so that where= can name it")
        self.new(name, overwrite)
        self.cols[name] = v
        self._mats = {k: m for k, m in self._mats.items() if isinstance(k, bool)}     # filtered matrices are stale

    def mat(self, reverse: bool, where: Optional[str] = None) -> sp.csr_matrix:
        """CSR over (rows of the block walked from, rows of the block walked to); values = edge + 1.
        ``where`` keeps the edges for which an expression over the edge columns holds."""
        if where is not None:
            if (reverse, where) not in self._mats:
                m = self.mat(reverse).copy()
                keep = _evaluate(f"the {self}", list(self.cols), self.cols.__getitem__, self.n_edges, where,
                                 "edge", "to(..., where=)")
                m.data[~keep[m.data - 1]] = 0
                m.eliminate_zeros()
                self._mats[(reverse, where)] = m
            return self._mats[(reverse, where)]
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


def _by_pairs(la: Loci, lb: Loci, p: Pairs, same: bool, r: Optional[int] = None):
    """Rows joined by a loop: one end of the loop meets the row of ``a``, the other the row of ``b``.

    A row meets an end when it overlaps the end's interval, or with ``r`` when it overlaps the
    window of ``r`` bases on each side of the end's midpoint. Each edge sums every numeric column
    of the loops that join its two rows, each loop once, counts them in ``n`` and holds in ``d``
    the distance between the midpoints of its two rows (inf on two chromosomes)."""
    anchors = p.anchors
    a, b = np.asarray(p.a), np.asarray(p.b)
    if r is not None:                                       # one window per distinct (chromosome, midpoint)
        (codes, mid), window = _distinct(np.asarray(anchors.codes, np.int64), np.asarray(anchors.centers, np.int64))
        anchors = Loci._new(anchors.genome, freeze(codes, np.int32), freeze(np.maximum(mid - r, 0)), freeze(mid + r),
                            freeze(np.zeros(len(mid), np.int8)))
        a, b = window[a], window[b]

    def meets(loci):
        rows, end = loci.overlap_pairs(anchors)
        return sp.csr_matrix((np.ones(len(rows), np.int8), (end, rows)), shape=(len(anchors), len(loci)))

    x = meets(la)
    y = x if same else meets(lb)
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
    cis = la.codes[pi] == lb.codes[pj] if la.genome is lb.genome else la.chroms[pi] == lb.chroms[pj]
    d = np.full(n, np.inf)
    d[eid] = np.where(cis, np.abs(la.centers[pi] - lb.centers[pj]), np.inf)
    cols.setdefault("d", d)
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


class _Through:
    """``loci @ "loops"``: a table that is not a block of a cell, reached through a pairs block."""

    __slots__ = ("loci", "name", "where")

    def __init__(self, loci: Loci, relation):
        name, where = relation if isinstance(relation, tuple) and len(relation) == 2 else (relation, None)
        if not isinstance(name, str):
            raise TypeError(f"loci @ name takes the name of a pairs block of the cell, or (name, edge filter), "
                            f"not {type(relation).__name__}")
        self.loci, self.name, self.where = loci, name, _edge_filter(where)

    def __repr__(self) -> str:
        return f"{self.loci!r} @ {self.name!r}" + (f" [{self.where}]" if self.where else "")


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
        if (not isinstance(name, str) or not name or "." in name or name == "overlap"
                or any(c.isspace() or c in _SYMBOLS for c in name)):
            raise ValueError(f"block name {name!r}: a non-empty string without '.', spaces or any of {_SYMBOLS} "
                             f"(the symbols that write a relation), and not 'overlap' (the name of the relation "
                             f"by coordinates)")
        if name in ("name", "genome") or name.startswith("_") or hasattr(type(self), name):
            raise ValueError(f"block name {name!r} is an attribute of Cell; choose another")
        if name in self._blocks:
            raise ValueError(f"block {name!r} exists; blocks are set once (relations and chains rest on them)")
        block = _Block(name, data, key)
        named = getattr(getattr(block.data, "genome", None), "name", None)
        if self.genome is not None and named is not None and str(named) != str(self.genome):
            raise ValueError(f"block {name!r} is on genome {named!r}; cell {self.name!r} is on {self.genome!r}")
        self._blocks[name] = block
        block.hold(self.name)
        return self

    def __setitem__(self, name: str, data):
        self.add(name, data)

    def __setstate__(self, state):
        self.__dict__.update(state)
        for block in self._blocks.values():        # a cell read back holds its tables again
            block.hold(self.name)

    def _name_of(self, loci: Loci) -> Optional[str]:
        """The block that holds this very table, or None."""
        return next((name for name, b in self._blocks.items() if b.data is loci), None)

    def _with(self, loci: Loci):
        """``(cell, block name)`` in which ``loci`` is a block: this cell when it already holds that
        very table, else a copy of it with the table added under the name ``loci``. The copy
        shares the blocks and the relations built so far, and what is added to it stays in it."""
        name = self._name_of(loci)
        if name is not None:
            return self, name
        named = getattr(loci.genome, "name", None)
        if self.genome is not None and named is not None and str(named) != str(self.genome):
            raise ValueError(f"the table given is on genome {named!r}; cell {self.name!r} is on {self.genome!r}")
        view = object.__new__(Cell)
        view.name, view.genome = self.name, self.genome
        view._blocks = dict(self._blocks)
        view._relations = {k: dict(slot) for k, slot in self._relations.items()}
        name, k = "loci", 1
        while name in view._blocks:
            k += 1
            name = f"loci_{k}"
        view._blocks[name] = _Block(name, loci, None)
        return view, name

    def __getitem__(self, name: str) -> "Chain":
        b = self._block(name)
        return Chain._start(self, name, np.ones(len(b), bool))  # a signal block has no rows: len raises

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

    def column(self, block, name: str, values, *, overwrite: bool = False) -> "Cell":
        """Add a column of a block: one value per row, kept in the cell.

        ``block`` may be a relation, ``(a, b)`` or ``(a, b, via)``: the column is then one value
        per edge, in the order of :meth:`edges`.

        A name the block (or the relation) already has raises. ``overwrite=True`` replaces the
        column: a chain written before keeps its rows, which were chosen on the old values, and
        its table shows the new ones."""
        if isinstance(block, tuple):
            self._relation(block).set(name, values, overwrite)
            return self
        b = self._block(block)
        v = freeze(np.asarray(values))
        if v.shape != (len(b),):
            raise ValueError(f"column {name!r} of {block!r}: one value per row ({len(b)}), got shape {v.shape}")
        if not isinstance(name, str) or not name.isidentifier():
            raise ValueError(f"column name {name!r} must be an identifier, so that where() can name it")
        b.new(name, overwrite)
        b.extra[name] = v
        return self

    def measure(self, block, signal: str, *, stat: Optional[str] = None, name: Optional[str] = None,
                resolution: Optional[int] = None, balance=False, share: bool = False,
                overwrite: bool = False) -> "Cell":
        """Turn a block without rows into a column: signal on rows, contacts on pairs of rows.

        **Signal** on an interval block gives a column of that block. ``stat`` is a statistic of
        the bigWig handle (mean, min, max, sum, std, coverage; default mean) over the bases of the
        row; rows without data get NaN; several files are averaged.

        **Contacts** on a relation, ``(a, b)`` or ``(a, b, via)``, give an edge column of that
        relation. On a pairs block they give a column of that block. The value is the pixel
        (bin of one row's midpoint, bin of the other's) of the matrix at ``resolution``, as stored:
        0 where no pixel is stored. ``balance=True`` multiplies by the bins' ``weight`` (or the
        bin-table column named), and a bin without a valid weight gives NaN. ``share=True`` hands
        each pixel out once: its value is divided equally among the edges that fall in it, and an
        edge whose two rows fall in one bin gets 0.

        The column is named after the measured block unless ``name`` is given. A name the block
        (or the relation) already has raises before any file is read; ``overwrite=True`` replaces
        the column, as in :meth:`column`. A file whose chromosomes are named in another style
        raises; rows on chromosomes a file lacks get NaN, with one warning."""
        s = self._block(signal)
        if s.kind == "contacts":
            if stat is not None:
                raise TypeError(f"stat= is an option of a signal block; {signal!r} is contacts "
                                f"(its options are resolution=, balance= and share=)")
            return self._measure_contacts(block, s, name or signal, resolution, balance, share, overwrite)
        if resolution is not None or balance is not False or share:
            raise TypeError(f"resolution=, balance= and share= are options of a contacts block; "
                            f"{signal!r} is {s.kind}")
        if isinstance(block, tuple):
            raise TypeError(f"measure({block!r}, {signal!r}): a relation is measured with a contacts block "
                            f"(a .cool / .mcool path); {signal!r} is {s.kind}")
        stat = "mean" if stat is None else stat
        from .backends.bigwig import open_bigwig
        b = self._block(block)
        if b.kind not in _INTERVALS or s.kind != "signal":
            raise TypeError(f"measure(block, signal): an interval block and a signal block, "
                            f"got {block!r} ({b.kind}) and {signal!r} ({s.kind})")
        b.new(name or signal, overwrite)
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
        return self.column(block, name or signal, values, overwrite=overwrite)

    def _measure_contacts(self, block, s: _Block, name: str, resolution, balance, share, overwrite) -> "Cell":
        from .backends.cooler import open_cooler
        if isinstance(block, tuple):
            r = self._relation(block)
            A, B = self._block(r.a), self._block(r.b)
            for x in (A, B):
                if x.kind not in _INTERVALS:
                    raise TypeError(f"contacts are measured between rows with positions; {x.name!r} of the {r} "
                                    f"is {x.kind}")
            r.new(name, overwrite)
            (i, j), la, lb, what = r.ends(), A.data, B.data, f"edges of the {r}"
        else:
            P = self._block(block)
            if P.kind != "pairs":
                fix = f"; name a relation of it: cell.measure(({block!r}, other), {s.name!r})" \
                    if P.kind in _INTERVALS else ""
                raise TypeError(f"measure(block, contacts): a relation (a, b) or a pairs block, "
                                f"got {block!r} ({P.kind}){fix}")
            P.new(name, overwrite)
            la = lb = P.data.anchors
            i, j, what = np.asarray(P.data.a), np.asarray(P.data.b), f"rows of {block!r}"
        with open_cooler(s.data, resolution) as h:
            ba, lacking = h.bins(la)
            bb = ba
            if lb is not la:
                bb, more = h.bins(lb)
                lacking = list(dict.fromkeys(lacking + more))
            b1, b2 = ba[i], bb[j]
            off = (b1 < 0) | (b2 < 0)
            if off.any():
                warnings.warn(f"{int(off.sum()):,} {what} have an end on chromosomes {h.path} lacks "
                              f"({', '.join(lacking[:3])}{', ...' if len(lacking) > 3 else ''}): they get NaN",
                              UserWarning, stacklevel=3)
            values = h.pixels(b1, b2, balance=balance)
            n_bins = h.n_bins
        if share:
            apart = ~off & (b1 != b2)
            key = np.minimum(b1[apart], b2[apart]) * n_bins + np.maximum(b1[apart], b2[apart])
            _, inverse, sharing = np.unique(key, return_inverse=True, return_counts=True)
            values[apart] /= sharing[inverse]
            values[~off & (b1 == b2)] = 0.0
        if isinstance(block, tuple):
            r.set(name, values, overwrite)
            return self
        return self.column(block, name, values, overwrite=overwrite)

    # ── relations ────────────────────────────────────────────────────────
    def relate(self, *blocks, by: Optional[str] = None, on: Optional[str] = None,
               rows: Optional[str] = None, r: Optional[int] = None) -> "Cell":
        """Declare how the rows of two blocks are related; chains hop along it in both directions.

        Two block names and one keyword declare one relation: ``relate("cre", "promoters", by="loops")``.
        Strings declare several in one call::

            cell.relate("snps & cre",                  # by="overlap"
                        "cre > promoters @ loops",     # by="loops", a pairs block
                        "eqtl ~ snps @ id",            # on="id": a column both blocks hold
                        "genes ~ promoters @ tss")     # rows="tss": a column only one of them holds

        ``a ~ b @ column`` is ``on=`` when both blocks hold the column and ``rows=`` when one does.
        ``r=`` applies to every ``>`` relation of the call. Either all the relations of a call are
        declared or none is.

        ``by="overlap"``: rows that share a base (two interval blocks).
        ``by=<pairs block>``: rows joined by a pair of that block, one end on each. A row meets an
        end when it overlaps the end's interval. With ``r`` it meets the end when it overlaps the
        window of ``r`` bases on each side of the end's midpoint. The edges carry the pairs'
        numeric columns, summed over the pairs that join the two rows, the number of those pairs
        ``n`` and the distance ``d`` between the midpoints of the two rows (inf on two chromosomes).
        ``on=<column>``: rows with the same value in a column both blocks hold.
        ``rows=<column>``: a column of one block holding row numbers of the other (-1: none).

        The relation is named ``"overlap"``, the pairs block, or the column: ``.to(b, via=name)``
        or ``chain >> cell[b] @ name``."""
        if not blocks or not all(isinstance(x, str) for x in blocks):
            raise TypeError("relate() takes two block names and one of by=, on=, rows=, or strings such as "
                            "'cre > promoters @ loops'")
        compact = [any(c in x for c in ">~&") for x in blocks]
        if not any(compact):
            if len(blocks) != 2:
                raise TypeError(f"relate() takes two block names and one of by=, on=, rows= (got {len(blocks)} "
                                f"names), or strings such as 'cre > promoters @ loops'")
            new = [self._declare(blocks[0], blocks[1], by, on, rows, r)]
        elif not all(compact) or by is not None or on is not None or rows is not None:
            raise ValueError(f"relate({', '.join(map(repr, blocks))}): either two block names with by=, on= or "
                             f"rows=, or strings that each hold a relation ('a & b', 'a > b @ pairs', "
                             f"'a ~ b @ column')")
        else:
            specs = [self._compact(x) for x in blocks]
            if r is not None and not any(k.get("by") not in (None, "overlap") for _, _, k in specs):
                raise ValueError("r= is the window around the ends of a pairs block: no 'a > b @ pairs' relation "
                                 "in this call")
            new = [self._declare(a, b, **k, r=r if k.get("by") not in (None, "overlap") else None)
                   for a, b, k in specs]
        seen = set()
        for key, rel in new:
            if rel.name in self._relations.get(key, {}) or (key, rel.name) in seen:
                raise ValueError(f"{rel.a!r} and {rel.b!r} are already related by {rel.name!r}")
            seen.add((key, rel.name))
        for key, rel in new:
            self._relations.setdefault(key, {})[rel.name] = rel
        return self

    def _compact(self, text: str):
        """``(a, b, {keyword: value})`` of one relation written as a string."""
        m = _COMPACT.match(text)
        if m is None:
            raise ValueError(f"relate({text!r}): write 'a & b' (overlap), 'a > b @ pairs' (through a pairs block) "
                             f"or 'a ~ b @ column' (a column), with block names")
        a, op, b, name = m.groups()
        A, B = self._block(a), self._block(b)
        if op == "&":
            if name not in (None, "overlap"):
                raise ValueError(f"relate({text!r}): '&' is the relation by overlap and takes no '@ {name}'")
            return a, b, {"by": "overlap"}
        if name is None:
            names = [k for k, x in self._blocks.items() if x.kind == "pairs"] if op == ">" else \
                [c for c in A.columns() if c in B.columns() and c not in _CORE]
            raise ValueError(f"relate({text!r}): name the {'pairs block' if op == '>' else 'column'} after '@' "
                             f"({_names(names)})")
        if op == ">":
            if name == "overlap":
                raise ValueError(f"relate({text!r}): overlap is written {a + ' & ' + b!r}")
            return a, b, {"by": name}
        holders = sum(name in x.columns() for x in (A, B))
        if not holders:
            raise ValueError(f"relate({text!r}): neither {a!r} nor {b!r} has a column {name!r} "
                             f"({a!r} has {_names(A.columns())}; {b!r} has {_names(B.columns())})")
        return a, b, ({"on": name} if holders == 2 else {"rows": name})

    def _declare(self, a: str, b: str, by=None, on=None, rows=None, r=None):
        """``((a, b) sorted, relation)`` of one relation, checked and not yet added to the cell."""
        given = [k for k, v in (("by", by), ("on", on), ("rows", rows)) if v is not None]
        if len(given) != 1:
            raise ValueError(f"relate({a!r}, {b!r}): give one of by=, on=, rows= (got {_names(given)})")
        if r is not None:
            if by is None or by == "overlap":
                raise ValueError(f"relate({a!r}, {b!r}): r= is the window around the ends of a pairs block "
                                 f"(by=<pairs block>)")
            if isinstance(r, bool) or not isinstance(r, (int, np.integer)) or r < 1:
                raise ValueError(f"r= is a positive number of bases, got {r!r}")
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
            build = lambda: _by_pairs(A.data, B.data, P.data, a == b, r)     # noqa: E731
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
        return tuple(sorted((a, b))), _Relation(a, b, name, how, build, shape)

    @property
    def relations(self) -> list:
        """``(a, b, name)`` of every relation, in the order declared."""
        return [(r.a, r.b, r.name) for slot in self._relations.values() for r in slot.values()]

    def _relation(self, spec) -> _Relation:
        """The relation named by ``(a, b)`` or ``(a, b, via)``, built."""
        if not isinstance(spec, tuple) or len(spec) not in (2, 3) or not all(isinstance(x, str) for x in spec):
            raise TypeError(f"a relation is named (a, b) or (a, b, via) with block names, got {spec!r}")
        self._block(spec[0])
        return self._hop(spec[0], spec[1], spec[2] if len(spec) == 3 else None)[0]._edges()

    def edges(self, a: str, b: str, via: Optional[str] = None):
        """A relation as a DataFrame, one row per edge: the row of ``a``, the row of ``b`` and the
        edge columns. The two row columns are named after the blocks. A block related to itself
        gives ``name`` and ``name_2``, the lower row first."""
        import pandas as pd
        r = self._relation((a, b) if via is None else (a, b, via))
        i, j = r.ends() if r.a == a else r.ends()[::-1]
        return pd.DataFrame({a: i, (b if b != a else f"{b}_2"): j, **r.cols})

    def matrix(self, a: str, b: str, via: Optional[str] = None, weight: Optional[str] = None) -> sp.csr_matrix:
        """A relation as a scipy CSR matrix over (rows of ``a``, rows of ``b``): 1 for every edge,
        or the edge column ``weight``. A block related to itself gives a symmetric matrix."""
        r = self._relation((a, b) if via is None else (a, b, via))
        if weight is not None and weight not in r.cols:
            raise ValueError(f"the {r} has no edge column {weight!r}; it has {_names(r.cols)}")
        m = r.mat(r.a != a).astype(np.float64 if weight is not None else np.int8)
        m.data = np.asarray(r.cols[weight], float)[m.data.astype(np.int64) - 1] if weight is not None \
            else np.ones(len(m.data), np.int8)
        return m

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

    def __repr__(self) -> str:
        head = f"Cell {self.name!r}" + (f" ({self.genome})" if self.genome else "")
        lines = [f"{head}: {len(self._blocks)} blocks, {len(self.relations)} relations"]
        for k, b in self._blocks.items():
            file, sep, group = b.data.partition("::") if b.kind == "contacts" else ("", "", "")
            rows = (f"{len(b.data)} file(s)" if b.kind == "signal" else os.path.basename(file) + sep + group
                    if b.kind == "contacts" else f"{len(b):,} rows")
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
    """A chain's rows at every block of its route: the rows selected walking forward, the rows on
    a complete route, the columns computed on the way, and the row order of the last ``top``."""
    __slots__ = ("forward", "alive", "extra", "order")

    def __init__(self, forward, alive, extra, order):
        self.forward, self.alive, self.extra, self.order = forward, alive, extra, order


class Chain(FrameTable):
    """Rows of one block, reached by walking from block to block along the cell's relations.

    Every verb returns a new chain and computes its rows there and then: a wrong block, relation
    or column name raises on the line that names it. A chain is a value. It holds the rows it had
    when it was built, so a column the cell gains or replaces later shows in a chain written
    after that and leaves the rows of an earlier one as they were.

    The chain is the table of its rows: the rows of the block it stands on, each once. It prints,
    has ``len``, ``columns`` and ``head``, and goes out through :meth:`to_pandas`, ``to_polars``,
    ``to_arrow`` and the dataframe protocols. :meth:`rows` gives the row numbers. :meth:`collect`
    is the one call that returns more than one block: a row per route, or per combination of rows
    of the blocks it names.

    ``chain >> "block"`` is ``chain.to("block")``, ``chain >> other`` hops to the block of another
    chain and keeps its rows, and ``chain[value]`` keeps the rows whose key column holds ``value``.
    ``a & b`` is ``a.both(b)``, ``a | b`` is ``a.either(b)``, ``a - b`` is ``a.minus(b)`` and
    ``a ^ b`` is the rows of either that the other does not match. ``b @ "loops"`` on the right
    of ``&`` or ``-`` tests for a link through that relation in place of overlap."""

    # _pos: the blocks of the route and the filters applied on each. _hops: per hop the relation,
    # its direction, its edge filter and the two matrices it had when the hop was written.
    # _fwd, _extra, _order: per block the rows selected walking forward, the computed columns and
    # the order of the last top(). _label: what the rows of the first block are, when not a block.
    __slots__ = ("_cell", "_pos", "_hops", "_fwd", "_extra", "_order", "_label", "_via", "_res")
    __iter__ = None                                         # a chain is a table, not a sequence of rows

    def __init__(self, cell: Cell, pos: tuple, hops: tuple, fwd: tuple, extra: tuple, order: tuple,
                 label: Optional[str] = None, via: tuple = (None, None)):
        self._cell, self._pos, self._hops, self._via = cell, pos, hops, via
        self._fwd, self._extra, self._order, self._label = fwd, extra, order, label
        self._res = None

    @classmethod
    def _start(cls, cell: Cell, block: str, mask: np.ndarray, extra: Optional[dict] = None,
               label: Optional[str] = None) -> "Chain":
        return cls(cell, (_Pos(block, ()),), (), (mask,), (extra or {},), (None,), label)

    def _on(self, cell: Cell, via: tuple = (None, None)) -> "Chain":
        """This chain on another cell that holds the same blocks, or with another relation mark."""
        return Chain(cell, self._pos, self._hops, self._fwd, self._extra, self._order, self._label, via)

    # ── building ─────────────────────────────────────────────────────────
    def _filtered(self, f: tuple) -> "Chain":
        last = self._pos[-1]
        mask, order = self._apply(self._cell._block(last.block), f, self._fwd[-1], self._extra[-1], self._order[-1])
        return Chain(self._cell, self._pos[:-1] + (_Pos(last.block, last.filters + (f,)),), self._hops,
                     self._fwd[:-1] + (mask,), self._extra, self._order[:-1] + (order,), self._label, self._via)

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
            c = c._filtered(("expr", expr))
        return c._filtered(("eq", dict(equals))) if equals else c

    def __getitem__(self, value) -> "Chain":
        b = self._cell._block(self.block)
        if b.key is None:
            raise ValueError(f"block {b.name!r} has no key column; add it with "
                             f"cell.add({b.name!r}, data, key=...) or filter with where()")
        return self._filtered(("eq", {b.key: value}))

    def _adopt(self, other, via=None, where=None):
        """``(this chain, other as a chain)`` once a table that is not a block has become one.

        ``other`` is a ``Loci`` or ``loci @ "pairs block"``. The chain moves to a copy of the cell
        that holds the table as the block ``loci`` and relates it to the current block, by overlap
        or through the pairs block named. A table that is a block of the cell already is used as
        that block: ``(this chain, (block name, via, where))``. Anything else gives ``(this chain, None)``."""
        if isinstance(other, _Through):
            if via is not None and via != other.name:
                raise ValueError(f"via={via!r} and @ {other.name!r} name two different pairs blocks")
            if where is not None and other.where is not None and where != other.where:
                raise ValueError(f"where={where!r} and the filter after @ ({other.where!r}) are two different filters")
            loci, by, where = other.loci, other.name, (other.where if where is None else where)
        elif isinstance(other, Loci):
            loci, by = other, via
        else:
            return self, None
        cell, name = self._cell._with(loci)
        if cell is self._cell:                              # a declared block: its own relations apply
            return self, (name, by, where)
        if by is None and where is not None:
            raise ValueError("where= filters the edges of a pairs block: name it, as loci @ ('loops', 'd < 1e6')")
        if by is not None and by != "overlap" and (by not in cell._blocks or cell._blocks[by].kind != "pairs"):
            pairs = [k for k, b in cell._blocks.items() if b.kind == "pairs"]
            raise ValueError(f"a table that is not a block is reached by overlap or through a pairs block of the "
                             f"cell; {by!r} is not one ({_names(pairs)})")
        cell.relate(self.block, name, by=by or "overlap")
        return self._on(cell, self._via), cell[name] @ (by or "overlap", where)

    def _mine(self, other: "Chain") -> bool:
        """Whether the block ``other`` stands on is a block of this chain's cell."""
        return other._cell._blocks.get(other.block) is self._cell._blocks.get(other.block)

    def to(self, block, via: Optional[str] = None, where: Optional[str] = None) -> "Chain":
        """Hop to a related block: the rows linked to the current rows.

        ``block`` is a block name, ``"block @ relation"``, or a chain standing on the block, whose
        rows the hop keeps. ``via`` picks the relation when the two blocks have several, as does
        ``chain @ "relation"``. ``where`` keeps the edges for which an expression over the
        relation's edge columns holds (``"d < 1e6 and hic >= 10"``).

        ``block`` may also be a ``Loci`` that is not a block of the cell: the hop goes to the rows
        of that table that overlap the current rows, or with ``loci @ "loops"`` to the rows a pair
        of that pairs block joins them to. The table is called ``loci`` on the route."""
        here, adopted = self._adopt(block, via, where)
        if isinstance(adopted, Chain):
            return here.to(adopted)
        if adopted is not None:
            block, via, where = adopted
        target, via, where = self._target(block, via, where)
        r, reverse = self._cell._hop(self.block, target, via)
        where = _edge_filter(where)
        out, back = r.mat(reverse, where), r.mat(not reverse, where)
        hop = Chain(self._cell, self._pos + (_Pos(target, ()),), self._hops + ((r, reverse, where, out, back),),
                    self._fwd + (_reach(back, self._fwd[-1]),), self._extra + ({},), self._order + (None,),
                    self._label)
        if not isinstance(block, Chain):
            return hop
        whole = self._mine(block) and block._label is None and not block._hops and not block._pos[0].filters
        return hop if whole else hop._set(block, False)         # a chain that holds its whole block keeps every row

    def __rshift__(self, step) -> "Chain":
        if isinstance(step, tuple) and len(step) in (2, 3):
            return self.to(*step)
        if isinstance(step, (str, Chain, Loci, _Through)):
            return self.to(step)
        raise TypeError(f">> takes a block name, 'block @ relation', a (block, via) or (block, via, where) tuple "
                        f"or a chain, not {type(step).__name__}")

    def __matmul__(self, relation) -> "Chain":
        """``chain @ "loops"`` names the relation a hop to this chain goes through, and
        ``chain @ ("loops", "d < 1e6")`` adds a filter on its edge columns. It reads after ``>>``
        and inside ``having`` / ``lacking``: ``cell.cre >> cell.promoters @ "loops"``."""
        name, where = relation if isinstance(relation, tuple) and len(relation) == 2 else (relation, None)
        if not isinstance(name, str):
            raise TypeError(f"chain @ relation takes the name of a relation, or (name, edge filter), "
                            f"not {type(relation).__name__}")
        known = sorted({n for pair, slot in self._cell._relations.items() if self.block in pair for n in slot})
        if name not in known:
            raise ValueError(f"{self.block!r} has no relation named {name!r}; its relations are {_names(known)}")
        where = _edge_filter(where)
        if where is not None:                               # a wrong edge column raises here
            next(r for slot in self._cell._relations.values() for r in slot.values()
                 if r.name == name and self.block in (r.a, r.b)).mat(False, where)
        return self._on(self._cell, (name, where))

    def _target(self, other, via, where):
        """(block name, via, where) of a hop or a link test: ``other`` is a block name,
        ``"block @ relation"`` or a chain that may carry ``@ relation``."""
        if isinstance(other, Chain):
            tag, edge = other._via
            for mine, theirs, what in ((via, tag, "via"), (where, edge, "where")):
                if mine is not None and theirs is not None and mine != theirs:
                    raise ValueError(f"{what}={mine!r} and the chain's @ {theirs!r} name two different things")
            return other.block, (tag if via is None else via), (edge if where is None else where)
        if not isinstance(other, str):
            raise TypeError(f"a block name, 'block @ relation' or a chain, not {type(other).__name__}")
        if "@" in other:
            name, _, tag = (x.strip() for x in other.partition("@"))
            if via is not None and via != tag:
                raise ValueError(f"via={via!r} and {other!r} name two different relations")
            return name, tag, where
        return other, via, where

    def _link(self, other, via, where, negate: bool) -> "Chain":
        here, adopted = self._adopt(other, via, where)
        if isinstance(adopted, Chain):
            return here._link(adopted, None, None, negate)
        if adopted is not None:
            other, via, where = adopted
        if isinstance(other, Chain) and not self._mine(other):
            raise ValueError(f"a relation joins blocks of one cell; the chain given is on cell {other._cell.name!r}, "
                             f"this one on {self._cell.name!r} (two cells are compared by overlap or key: a & b, a - b)")
        target, via, where = self._target(other, via, where)
        r, reverse = self._cell._hop(self.block, target, via)
        return self._filtered(("link", r, reverse, other if isinstance(other, Chain) else None, negate,
                               _edge_filter(where)))

    def having(self, other, via: Optional[str] = None, where: Optional[str] = None) -> "Chain":
        """Keep the rows linked to a row of a related block (or to a row of a chain standing on
        it), without moving. ``where`` counts only the edges for which the expression holds.

        ``other`` may be a ``Loci`` that is not a block of the cell: the rows that overlap a row
        of it, or with ``loci @ "loops"`` the rows a pair of that pairs block joins to it."""
        return self._link(other, via, where, False)

    def lacking(self, other, via: Optional[str] = None, where: Optional[str] = None) -> "Chain":
        """Keep the rows with no link to a related block (or to the rows of a chain), without moving."""
        return self._link(other, via, where, True)

    def _set(self, other: "Chain", negate: bool) -> "Chain":
        """Keep (or drop) the rows ``other`` selects too, whatever relation it is marked with."""
        return self._filtered(("set", self._other(other), negate))

    def both(self, other: "Chain") -> "Chain":
        """Rows also selected by ``other``. On another table: rows that overlap its rows (interval
        blocks) or share its key (records). When ``other`` names a relation (``b @ "loops"``) the
        test is that relation: ``a & b @ "loops"`` is ``a.having(b @ "loops")``."""
        return self._test(other, False)

    def minus(self, other: "Chain") -> "Chain":
        """Rows not selected by ``other`` (on another table: not overlapping, or not sharing a key).
        When ``other`` names a relation the test is that relation: ``a - b @ "loops"`` is
        ``a.lacking(b @ "loops")``."""
        return self._test(other, True)

    def _test(self, other, negate: bool) -> "Chain":
        """``&`` and ``-``: a set comparison, or a link test when ``other`` names a relation or is
        a table that is not a block."""
        if isinstance(other, Loci):
            name = self._cell._name_of(other)
            if name is not None:                            # a block of the cell: compared as cell[name] is
                return self._set(self._cell[name], negate)
            return self._link(other, None, None, negate)
        if isinstance(other, _Through) or self._other(other)._via[0] is not None:
            return self._link(other, None, None, negate)
        return self._set(other, negate)

    def _untagged(self, other, symbol: str) -> "Chain":
        if isinstance(other, _Through):
            raise ValueError(f"{symbol} joins the rows of two tables and a pairs block (@ {other.name!r}) only tests "
                             f"for a link: use & or -")
        if isinstance(other, Loci):                         # a table of its own: compared by overlap
            other = Cell(self._cell.name, self._cell.genome)._with(other)[0]["loci"]
        other = self._other(other)
        if other._via[0] is not None:
            raise ValueError(f"{symbol} joins the rows of two chains and a relation (@ {other._via[0]!r}) only tests "
                             f"for a link: a & b @ {other._via[0]!r} keeps the rows of a linked to b, "
                             f"a - b @ {other._via[0]!r} the rows that are not")
        return other

    def either(self, other: "Chain") -> "Chain":
        """Rows selected by this chain or by ``other``. On another table the result is a new
        table: this chain's rows, then the rows of ``other`` that ``both`` would not match."""
        other = self._untagged(other, "|")
        cell, name = self._cell, self.block
        if other.block == name and self._mine(other):
            return Chain._start(cell, name, self._fwd[-1] | other._fwd[-1],
                                label=f"({self._steps()} | {other._steps()})")
        mine, theirs = self._data(), other._set(self, True)._data()
        if isinstance(mine, Loci):
            union = mine + theirs
        else:
            union = Props({c: np.concatenate([mine[c], theirs[c]]) for c in mine if c in theirs})
        out = Cell(cell.name if other._cell.name == cell.name else f"{cell.name} | {other._cell.name}", cell.genome)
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
        other = self._untagged(other, "^")
        return self._set(other, True).either(other._set(self, True))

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

        return self._aggregated(p, name, np.asarray(self._compose(p, len(self._pos) - 1).sum(axis=1)).ravel())

    def sum(self, col: str, by: Optional[str] = None, name: Optional[str] = None) -> "Chain":
        """Per row of block ``by``, the sum of ``col`` over the distinct rows (or edges) it reaches.

        ``col`` is a column of the current block, ``"block.column"`` for another block of the
        route, or ``"relation.column"`` for an edge column of a hop (``"loops.score"``). NaN adds 0."""
        p = self._by(by)
        hop, q, column = self._column(col)

        name, res = name or col.replace(".", "_"), self._run()
        if hop is None:
            v = np.nan_to_num(np.asarray(self._cell._block(self._pos[q].block).column(column), float))
            return self._aggregated(p, name, self._compose(p, q) @ v)
        r = self._hops[hop][0]
        m = self._mat(hop)                                   # rows at hop -> rows at hop + 1, values = edge + 1
        m = (_diag(res.alive[hop]) @ m @ _diag(res.alive[hop + 1])).tocoo()
        row, col, edge = m.row[m.data > 0], m.col[m.data > 0], m.data[m.data > 0] - 1
        side, at = (row, hop) if p <= hop else (col, hop + 1)
        touch = sp.csr_matrix((np.ones(len(edge), np.int64), (side, edge)),
                              shape=(len(res.alive[at]), r.n_edges))
        reach = (self._compose(p, at) @ touch).tocsr()
        reach.data[:] = 1                                    # an edge counts once per row of `by`
        return self._aggregated(p, name, reach @ np.nan_to_num(np.asarray(r.cols[column], float)))

    def top(self, n: int, col: Optional[str] = None) -> "Chain":
        """The ``n`` rows with the highest ``col`` (default: the column of the last ``count`` / ``sum``)."""
        if int(n) < 1:
            raise ValueError(f"top(n): n must be at least 1, got {n}")
        return self._filtered(("top", int(n), col))

    # ── the table ────────────────────────────────────────────────────────
    def rows(self, at: Optional[str] = None) -> np.ndarray:
        """Row numbers selected at block ``at`` of the route (default: where the chain stands):
        the rows that lie on a complete route."""
        return self._ordered(self._at(at))

    def to_pandas(self, at: Optional[str] = None):
        """The selected rows of block ``at`` (default: where the chain stands) as a DataFrame:
        ``row``, the block's columns and the columns computed by ``count`` / ``sum``."""
        p = self._at(at)
        return self._cell._block(self._pos[p].block).frame(self._ordered(p), self._extra[p])

    def __len__(self) -> int:
        return int(self._fwd[-1].sum())

    def __array__(self, dtype=None, copy=None):
        return self.to_pandas().to_numpy(dtype=dtype)

    @property
    def columns(self) -> list:
        """The columns of the chain's table, in the order of :meth:`to_pandas`."""
        return list(self._cell._block(self.block).frame(np.empty(0, np.int64), self._extra[-1]).columns)

    def _preview(self, n: int = 10):
        """(number of rows, the first rows and the last rows as one DataFrame, rows in the first part)."""
        rows = self._ordered(len(self._pos) - 1)
        first = len(rows) if len(rows) <= n else n // 2
        shown = rows if len(rows) <= n else np.concatenate([rows[:first], rows[first - n:]])
        return len(rows), self._cell._block(self.block).frame(shown, self._extra[-1]), first

    def collect(self, *blocks, **columns):
        """The routes of the chain as a DataFrame, the one table that holds more than one block.

        ``collect()`` gives one row per complete route, with every block walked.
        ``collect("snps", "genes")`` gives each combination of rows of the blocks named once.
        ``collect(snps="id", cre=["chrom", "start", "end"])`` does the same and chooses the
        columns of each block. The two forms mix, and the table reads along the route whatever
        the order the blocks are named in.

        A block gives its row number in a column named after it (a block walked twice is
        ``name_2``). Named without columns it also gives its key as ``block.key`` and the columns
        computed by ``count`` / ``sum``, and named with columns it gives those as ``block.column``.
        The edge columns of a hop come as ``relation.column``, after the block the hop leaves,
        when both of its blocks are in the table. Blocks that are not next to each other on the
        route are joined through the rows between them, and the edge columns of the hops between
        them are left out."""
        import pandas as pd
        res, labels = self._run(), self._labels()
        chosen = {k: [v] if isinstance(v, str) else list(v) for k, v in columns.items()}
        named = list(blocks) + list(chosen)
        bad = [x for x in named if not isinstance(x, str) or x not in labels]
        if bad:
            raise ValueError(f"collect() names {_names(bad)}, not a block of the route ({_names(labels)})")
        twice = sorted({x for x in named if named.count(x) > 1})
        if twice:
            raise ValueError(f"collect() names {_names(twice)} more than once")
        stops = sorted(labels.index(x) for x in named) if named else list(range(len(labels)))
        route, edges = [self._ordered(stops[0])], {}
        for p, q in zip(stops, stops[1:]):
            if q == p + 1:
                m = (self._mat(p) @ _diag(res.alive[q])).tocsr()
                m.eliminate_zeros()
            else:
                m = self._compose(p, q)
            m.sort_indices()                                 # routes come out in row order
            at = route[-1]
            n = np.diff(m.indptr)[at]
            pick = _ranges(m.indptr[at], n)
            back = np.repeat(np.arange(len(at)), n)
            route = [x[back] for x in route] + [m.indices[pick].astype(np.int64)]
            edges = {h: e[back] for h, e in edges.items()}
            if q == p + 1:
                edges[p] = m.data[pick] - 1
        rows = dict(zip(stops, route))
        out = {}
        for p in stops:
            label, b = labels[p], self._cell._block(self._pos[p].block)
            out[label] = rows[p]
            if label in chosen:
                for c in chosen[label]:
                    v = self._extra[p][c] if c in self._extra[p] else b.column(c)
                    out[f"{label}.{c}"] = np.asarray(v)[rows[p]]
            else:
                if b.key:
                    out[f"{label}.{b.key}"] = b.column(b.key)[rows[p]]
                for c, v in self._extra[p].items():
                    out[f"{label}.{c}"] = v[rows[p]]
            if p in edges:                                   # the edges of the hop that leaves this block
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
        hops = [h for h, hop in enumerate(self._hops) if hop[0].name == head and column in hop[0]._edges().cols]
        if len(hops) == 1:
            return hops[0], None, column
        if len(hops) > 1:
            raise ValueError(f"{col!r}: {len(hops)} hops of the route go through {head!r}; sum one hop at a time")
        if head in labels:
            q = labels.index(head)
            self._cell._block(self._pos[q].block).column(column)
            return None, q, column
        via = sorted({hop[0].name for hop in self._hops})
        raise ValueError(f"{col!r}: {head!r} is neither a block of the route ({_names(labels)}) nor a relation "
                         f"of it with that column ({_names(via)})")

    def _aggregated(self, p: int, name: str, values) -> "Chain":
        if not name.isidentifier():
            raise ValueError(f"column name {name!r} must be an identifier, so that where() and top() can name it")
        block = self._pos[p].block
        return Chain._start(self._cell, block, self._fwd[p], {name: freeze(np.asarray(values))},
                            label=f"{block} + {name} ({self._steps()})")

    def _compose(self, p: int, q: int) -> sp.csr_matrix:
        """Pattern over (rows at position p, rows at position q): q is reached from p along the
        route through rows that lie on a complete route."""
        alive = self._run().alive
        m = _diag(alive[p])
        step = 1 if q >= p else -1
        for k in range(p, q, step):
            h = k if step == 1 else k - 1
            m = (m @ self._mat(h, flip=step != 1) @ _diag(alive[k + step])).tocsr()
            m.eliminate_zeros()
            m.data[:] = 1
        return m

    def _mat(self, h: int, flip: bool = False) -> sp.csr_matrix:
        """Hop ``h`` as a matrix over (rows walked from, rows walked to), as it was when the hop
        was written; ``flip`` walks it backwards."""
        return self._hops[h][4 if flip else 3]

    def _ordered(self, p: int) -> np.ndarray:
        alive = self._run().alive[p]
        order = self._order[p]
        return np.flatnonzero(alive) if order is None else order[alive[order]]

    def _run(self) -> _Result:
        """The rows on a complete route at every block. It rests on what the chain holds only,
        so it is worked out on first use and kept."""
        if self._res is None:
            alive = list(self._fwd)
            for p in range(len(self._pos) - 2, -1, -1):
                alive[p] = alive[p] & _reach(self._mat(p), alive[p + 1])
            self._res = _Result(self._fwd, alive, self._extra, self._order)
        return self._res

    def _apply(self, b: _Block, f: tuple, mask: np.ndarray, extra: dict, order):
        kind = f[0]
        if kind == "expr":
            keep = _evaluate(f"block {b.name!r}", list(extra) + b.columns(),
                             lambda c: extra[c] if c in extra else b.column(c), len(b), f[1])
        elif kind == "eq":
            keep = np.ones(len(mask), bool)
            for c, v in f[1].items():
                col = extra[c] if c in extra else b.column(c)
                many = isinstance(v, (list, tuple, set, frozenset, np.ndarray))
                keep &= np.isin(col, list(v)) if many else np.asarray(col == v, bool)
        elif kind == "link":
            _, r, reverse, other, negate, where = f
            m = r.mat(reverse, where)
            target = np.ones(m.shape[1], bool)
            if other is not None:
                target[:] = False
                target[other.rows()] = True
            keep = _reach(m, target) != negate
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
        if ob is b:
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

    def _steps(self) -> str:
        """The route and its filters as one line: what the plan line shows after the cell's name."""
        def operand(other):
            text = other._steps()
            if other._cell.name != self._cell.name:
                text = f"{other._cell.name}: {text}"
            return text if text == other.block else f"({text})"

        def show(f):
            if f[0] == "expr":
                return f[1]
            if f[0] == "eq":
                return ", ".join(f"{k}={v!r}" for k, v in f[1].items())
            if f[0] == "link":
                target = operand(f[3]) if f[3] is not None else (f[1].a if f[2] else f[1].b)
                return f"{'lacking' if f[4] else 'having'} {target} @ {f[1].name}" + (f"[{f[5]}]" if f[5] else "")
            if f[0] == "set":
                return ("minus " if f[2] else "both ") + operand(f[1])
            return f"top {f[1]}" + (f" by {f[2]}" if f[2] else "")
        steps = []
        for p, pos in enumerate(self._pos):
            via = ""
            if p:
                r, _, where = self._hops[p - 1][:3]
                via = f" -{r.name}{f'[{where}]' if where else ''}-> "
            name = self._label if p == 0 and self._label is not None else pos.block
            steps.append(via + name + "".join(f" [{show(f)}]" for f in pos.filters))
        return "".join(steps)

    def _plan(self) -> str:
        tag = f" @ {self._via[0]}" + (f"[{self._via[1]}]" if self._via[1] else "") if self._via[0] else ""
        return f"Chain({self._cell.name}: {self._steps()}{tag})"

    def __repr__(self) -> str:
        n, frame, first = self._preview()
        head = f"{self._plan()}\n{n:,} row{'' if n == 1 else 's'} of {self.block}"
        if not n:
            return head
        lines = frame.to_string(index=False).split("\n")
        if n > len(frame):
            lines.insert(first + 1, "...")
        return head + "\n" + "\n".join(lines)

    def _repr_html_(self) -> str:
        from ._display import table_html
        n, frame, first = self._preview()
        body = [[f"{v:,}" if isinstance(v, (int, np.integer)) and c in ("row", "start", "end") else str(v)
                 for c, v in zip(frame.columns, r)] for r in frame.itertuples(index=False)]
        return table_html(f"{self.block} · {n:,} row{'' if n == 1 else 's'}", list(frame.columns), body,
                          gap_after=first - 1 if n > len(frame) else None, note=self._plan())


def _edge_filter(where) -> Optional[str]:
    """The ``where=`` of a hop, checked for its type and its syntax."""
    if where is None:
        return None
    if not isinstance(where, str):
        raise TypeError(f"where= takes an expression string over the edge columns, not {type(where).__name__}")
    ast.parse(where, mode="eval")
    return where


def _evaluate(owner: str, names: list, column, n: int, expr: str, unit: str = "row", verb: str = "where") -> np.ndarray:
    """A boolean per row of a block (or per edge of a relation) from an expression over its columns."""
    import pandas as pd
    used = {x.id for x in ast.walk(ast.parse(expr, mode="eval")) if isinstance(x, ast.Name)}
    unknown = sorted(used - set(names) - {"True", "False", "None", "inf", "nan"})
    if unknown:
        raise ValueError(f"{verb}({expr!r}): {owner} has no column {_names(unknown)}; it has {_names(names)}")
    frame = pd.DataFrame({c: column(c) for c in used & set(names)}, index=range(n))
    out = np.asarray(frame.eval(expr, engine="python", local_dict={"inf": np.inf, "nan": np.nan}))
    if out.shape != (n,) or out.dtype != bool:
        raise ValueError(f"{verb}({expr!r}) must give one True / False per {unit} of {owner}; "
                         f"it gave {out.dtype} of shape {out.shape}")
    return out

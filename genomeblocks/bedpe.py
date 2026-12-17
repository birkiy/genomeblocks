"""Pairs: BEDPE as a table of row pairs.

A :class:`Pairs` holds the anchor intervals of its loops once, in one
:class:`~genomeblocks.Loci` of distinct intervals (``P.anchors``), and per loop
the rows of its two anchors (``P.a``, ``P.b``) plus loop columns (``P.cols``:
name, score, ...). This module is the one BEDPE reader in genomeblocks.
"""
from __future__ import annotations

import warnings
from typing import Optional

import numpy as np

from .backends.tables import _first_data_line, read_text
from .assembly import Assembly, _check_names
from ._props import Props, freeze, own
from ._table import TableMixin
from .loci import STRANDS, Loci, _need_loci, _same_assembly, _strand_codes
from .locus import Locus

_BEDPE = ["chrom1", "start1", "end1", "chrom2", "start2", "end2", "name", "score", "strand1", "strand2"]
_ON_DUPLICATE = ("raise", "first")


def _check_on_duplicate(on_duplicate):
    if on_duplicate not in _ON_DUPLICATE:
        raise ValueError(f"on_duplicate must be 'raise' or 'first', not {on_duplicate!r}")


def _anchors_of(assembly: Assembly, codes, starts, ends, strands):
    """(the distinct intervals of the anchor ends as a ``Loci`` in genome order, each end's row in it).

    One lexsort over (chromosome rank, start, end, strand) of the ends."""
    codes = np.asarray(codes, np.int32)
    starts, ends = np.asarray(starts, np.int64), np.asarray(ends, np.int64)
    strands = np.zeros(len(codes), np.int8) if strands is None else np.asarray(strands, np.int8)
    order = np.lexsort((strands, ends, starts, assembly.rank[codes]))
    c, s, e, t = codes[order], starts[order], ends[order], strands[order]
    new = np.ones(len(order), bool)
    if len(order) > 1:
        new[1:] = (c[1:] != c[:-1]) | (s[1:] != s[:-1]) | (e[1:] != e[:-1]) | (t[1:] != t[:-1])
    row = np.empty(len(order), np.int64)
    row[order] = np.cumsum(new) - 1
    anchors = Loci(own(c[new]), own(s[new]), own(e[new]), own(t[new]), assembly=assembly, is_sorted=True)
    return anchors, own(row)


def _repeats(a: np.ndarray, b: np.ndarray) -> np.ndarray:
    """Rows that repeat an earlier loop, ascending: one (stable) lexsort over the two anchors,
    lower row first. A loop has no direction, so ``(b, a)`` repeats ``(a, b)``."""
    if len(a) < 2:
        return np.zeros(0, np.int64)
    lo, hi = np.minimum(a, b), np.maximum(a, b)
    order = np.lexsort((hi, lo))
    sa, sb = lo[order], hi[order]
    same = (sa[1:] == sa[:-1]) & (sb[1:] == sb[:-1])
    return np.sort(order[1:][same])


def _repeat_error(anchors: Loci, a, b, rows, fix: str) -> ValueError:
    i = int(rows[0])
    return ValueError(f"{len(rows)} loop(s) repeat an earlier loop; the first is row {i}, "
                      f"{anchors[int(a[i])].uid} to {anchors[int(b[i])].uid}; {fix}")


def _names_line(fields) -> bool:
    """A column-name header line of a BEDPE: a coordinate column (start1 end1 start2 end2) that is
    not a number."""
    for i in (1, 2, 4, 5):
        if i < len(fields):
            try:
                float(fields[i])
            except ValueError:
                return True
    return False


def _bedpe_error(filename, exc) -> ValueError:
    return ValueError(f"{filename}: cannot read as BEDPE (tab-separated chrom1 start1 end1 chrom2 start2 end2, "
                      f"then name score strand1 strand2): {exc}")


_STRAND_SYMBOLS = ["+", "-", ".", "*", "?"]


def _header(filename, skip: int, ncol: int):
    """The column names of a BEDPE's header: the last line before the data that names ``ncol``
    columns (a leading ``#`` dropped), or None when it has none."""
    from .backends.tables import _open_text
    names = None
    with _open_text(filename) as f:
        for _, line in zip(range(skip), f):
            fields = [x.strip() for x in line.rstrip("\r\n").split("\t")]
            fields[0] = fields[0].lstrip("#").strip()
            if len(fields) == ncol and _names_line(fields):
                names = fields
    return names


def _extra_columns(df, ncol: int, header):
    """The columns after the six coordinates: ``({name: values}, strand codes of column 9, of
    column 10)``, as :meth:`Pairs.read` describes them."""
    import polars as pl
    cols, strands = {}, {8: None, 9: None}
    taken = set(_BEDPE[:6]) | {"strand1", "strand2"}
    for i in range(6, ncol):
        c = df[f"c{i}"]
        if i in strands and bool((c.is_in(_STRAND_SYMBOLS) | c.is_null()).all()):
            strands[i] = _strand_codes(c.to_numpy())
            continue
        name = header[i] if header is not None else _BEDPE[i] if i < 8 else ""
        if not name or name in taken:
            name = f"col{i + 1}"
        taken.add(name)
        if i != 6:                                      # a column of numbers (or '.', empty) is read as numbers
            num = c.cast(pl.Float64, strict=False)
            if not bool((num.is_null() & c.is_not_null() & (c != ".")).any()):
                cols[name] = num.to_numpy()
                continue
        cols[name] = c.to_numpy()
    return cols, strands[8], strands[9]


def _coordinates(column, filename, skip):
    """A BEDPE coordinate column (strings) as int64, and which rows held a non-integer value
    (truncated toward zero; None when every value is an integer)."""
    import polars as pl
    whole = column.cast(pl.Int64, strict=False)
    if whole.null_count() == 0:
        return whole.to_numpy(), None
    num = column.cast(pl.Float64, strict=False)
    bad = num.is_null().to_numpy()
    if bad.any():
        k = int(np.flatnonzero(bad)[0])
        raise ValueError(f"{filename}: BEDPE column {_BEDPE[int(column.name[1:])]} is not a number on line "
                         f"{skip + k + 1}: {column[k]!r} (columns: chrom1 start1 end1 chrom2 start2 end2, "
                         f"then name score strand1 strand2)")
    v = num.to_numpy()
    t = np.trunc(v)
    return t.astype(np.int64), v != t


class Pairs(TableMixin):
    """BEDPE loops: the distinct anchor intervals once (``anchors``, a :class:`~genomeblocks.Loci`),
    per loop the rows of its two anchors (``a``, ``b``) and loop columns (``cols``, a ``Props``).

    Behaves like a table: ``len``, ``shape``, ``columns``, ``head()``, ``describe()``,
    ``P['score']``, and the Arrow / dataframe protocols. ``anchors``, ``a`` and ``b`` are read-only,
    so no loop can be re-aimed and no loop repeats: build a new ``Pairs`` (``take``, ``filter``,
    the constructors) to change loops."""

    def __init__(self, anchors: Loci, a, b, cols=None, *, filename: Optional[str] = None):
        if not isinstance(anchors, Loci):
            raise TypeError(f"anchors must be a Loci of the distinct anchor intervals, not "
                            f"{type(anchors).__name__}; per-loop coordinates go through Pairs.read "
                            f"(BEDPE) or Pairs.from_frame (frame)")
        if isinstance(a, Loci) or isinstance(b, Loci):
            raise TypeError("a and b are rows of anchors (int arrays), not Loci; per-loop coordinates "
                            "go through Pairs.read (BEDPE) or Pairs.from_frame (frame)")
        a, b = freeze(a, np.int64), freeze(b, np.int64)
        if len(a) != len(b):
            raise ValueError("both ends need one row per loop")
        n = len(anchors)
        for name, x in (("a", a), ("b", b)):
            if len(x) and (x.min() < 0 or x.max() >= n):
                i = int(np.flatnonzero((x < 0) | (x >= n))[0])
                raise IndexError(f"{name}[{i}] = {int(x[i])} is not a row of anchors ({n} rows)")
        rows = _repeats(a, b)
        if len(rows):
            raise _repeat_error(anchors, a, b, rows, "drop the repeats, or read with on_duplicate='first'")
        self._set(anchors, a, b, cols, filename, {})

    def _set(self, anchors, a, b, cols, filename, meta):
        self._anchors, self._a, self._b = anchors, a, b
        self.cols = Props(cols or {})
        self.filename = filename
        self.meta = meta

    @classmethod
    def _new(cls, anchors, a, b, cols=None, filename=None, meta=None) -> "Pairs":
        """A Pairs from parts already checked: ``a`` / ``b`` read-only int64 rows, loops distinct."""
        P = cls.__new__(cls)
        P._set(anchors, a, b, cols, filename, {} if meta is None else meta)
        return P

    @classmethod
    def _from_ends(cls, assembly: Assembly, end1, end2, cols=None, *, filename=None, on_duplicate="raise",
                   fix="pass on_duplicate='first' to keep the first row of each loop") -> "Pairs":
        """A Pairs from per-loop anchor coordinates, ``end1`` / ``end2`` = (codes, starts, ends, strands
        or None), as ``read``, ``from_frame`` and the loop callers have them: the distinct anchors by one
        lexsort over the ``2n`` ends, then the repeated-loop rule of ``on_duplicate``."""
        _check_on_duplicate(on_duplicate)
        n = len(end1[0])
        strands = None
        if end1[3] is not None or end2[3] is not None:
            strands = np.concatenate([np.zeros(n, np.int8) if s is None else np.asarray(s, np.int8)
                                      for s in (end1[3], end2[3])])
        anchors, row = _anchors_of(assembly, np.concatenate([end1[0], end2[0]]),
                                   np.concatenate([end1[1], end2[1]]), np.concatenate([end1[2], end2[2]]),
                                   strands)
        a, b = row[:n], row[n:]
        cols = dict(cols or {})
        rows = _repeats(a, b)
        if len(rows):
            if on_duplicate == "raise":
                raise _repeat_error(anchors, a, b, rows, fix)
            keep = np.ones(n, bool)
            keep[rows] = False
            a, b = own(a[keep]), own(b[keep])
            cols = {k: np.asarray(v)[keep] for k, v in cols.items()}
        return cls._new(anchors, a, b, cols, filename)

    # ── construction ──────────────────────────────────────────────────────
    @classmethod
    def read(cls, filename: str, *, assembly: Optional[Assembly] = None, min_score: Optional[float] = None,
             max_distance: Optional[float] = None, on_duplicate: str = "raise", verbose: bool = True) -> "Pairs":
        """Read a BEDPE (``.gz`` too, FitHiChIP IGV BEDPE included): the six anchor columns, then
        every other column of the file. Columns 9 and 10 are the strands of the two anchors when
        every value is a strand symbol (``+``, ``-``, ``.``; ``*`` and ``?`` read as ``.``), and
        data columns otherwise. A data column is named by the header line when the file has one,
        else ``name`` (column 7), ``score`` (column 8) or ``col<k>`` for column ``k`` (1-based:
        ``col9``, ``col11``). A data column other than ``name`` is a float when every value is a
        number, ``.`` or empty (``.`` and empty read as NaN), and text otherwise.

        Leading blank, ``#``, ``track``, ``browser`` and column-name lines are skipped; an empty file
        gives an empty Pairs. Non-integer coordinates are truncated (``meta["truncated"]`` holds the
        count, and one ``UserWarning`` says it unless ``verbose=False``). A repeated loop (the same
        two anchors, in either order) raises, or with ``on_duplicate="first"`` only its first row is kept."""
        _check_on_duplicate(on_duplicate)
        a = assembly if assembly is not None else Assembly()
        skip, first = _first_data_line(filename, None, is_header=_names_line, eol="\r\n")
        if not first:
            P = cls._new(Loci(assembly=a), own(np.zeros(0, np.int64)), own(np.zeros(0, np.int64)),
                         filename=str(filename), meta={"truncated": 0})
            return P
        ncol = len(first)
        if ncol < 6:
            raise ValueError(f"{filename}: a BEDPE needs at least 6 columns (chrom1 start1 end1 chrom2 start2 "
                             f"end2), found {ncol} on line {skip + 1}")
        header = _header(filename, skip, ncol) if skip else None
        df = read_text(filename, range(ncol), skip, error=_bedpe_error)
        for i in (0, 3):
            if df[f"c{i}"].null_count():
                k = int(np.flatnonzero(df[f"c{i}"].is_null().to_numpy())[0])
                raise ValueError(f"{filename}: BEDPE column {_BEDPE[i]} is empty on line {skip + k + 1}")
        (s1, f1), (e1, f2), (s2, f3), (e2, f4) = (_coordinates(df[f"c{i}"], filename, skip) for i in (1, 2, 4, 5))
        fractional = [f for f in (f1, f2, f3, f4) if f is not None]
        truncated = int(np.logical_or.reduce(fractional).sum()) if fractional else 0
        if truncated and verbose:
            warnings.warn(f"{filename}: {truncated} BEDPE row(s) have non-integer coordinates; "
                          f"truncated to integers", UserWarning, stacklevel=2)
        n = df.height
        codes = a.encode(np.concatenate([df["c0"].to_numpy(), df["c3"].to_numpy()]))
        cols, strand1, strand2 = _extra_columns(df, ncol, header)
        P = cls._from_ends(a, (codes[:n], s1, e1, strand1), (codes[n:], s2, e2, strand2), cols,
                           filename=str(filename), on_duplicate=on_duplicate)
        P.meta["truncated"] = truncated
        F = P.filter(min_score=min_score, max_distance=max_distance)
        return P if F is P else F._used_anchors()

    def _used_anchors(self) -> "Pairs":
        """The same loops on only the anchors they use (genome order kept: a mask, no sort)."""
        used = np.zeros(len(self._anchors), bool)
        used[self._a] = True
        used[self._b] = True
        if used.all():
            return self
        row = np.cumsum(used) - 1
        return Pairs._new(self._anchors.take(used), own(row[self._a]), own(row[self._b]), self.cols,
                          self.filename, self.meta)

    @classmethod
    def from_frame(cls, df, *, assembly: Optional[Assembly] = None, on_duplicate: str = "raise") -> "Pairs":
        """From a pandas / polars / pyarrow frame with BEDPE columns (chrom1, start1, end1, chrom2,
        start2, end2 by name, else the first six), one loop per row; ``strand1`` / ``strand2`` are read
        as symbols and every other column goes into ``cols`` as is."""
        from .interop import _as_pandas
        _check_on_duplicate(on_duplicate)
        pdf = _as_pandas(df)
        cols = list(pdf.columns)
        low = {str(c).lower(): c for c in cols}
        need = _BEDPE[:6]
        if all(n in low for n in need):
            names = [low[n] for n in need]
        elif len(cols) >= 6:
            names = cols[:6]
        else:
            raise ValueError(f"a BEDPE frame needs the columns {list(need)} (by name, or as its first six "
                             f"columns); got {cols}")
        a = assembly if assembly is not None else Assembly()
        n = len(pdf)
        codes = a.encode(np.concatenate([pdf[names[0]].to_numpy(object), pdf[names[3]].to_numpy(object)]))

        def strand(k):
            c = low.get(k)
            return None if c is None else _strand_codes(pdf[c], as_text=True)
        used = set(names) | {low.get("strand1"), low.get("strand2")}
        extra = {str(k): pdf[k].to_numpy() for k in cols if k not in used}
        return cls._from_ends(a, (codes[:n], pdf[names[1]].to_numpy(np.int64), pdf[names[2]].to_numpy(np.int64),
                                  strand("strand1")),
                              (codes[n:], pdf[names[4]].to_numpy(np.int64), pdf[names[5]].to_numpy(np.int64),
                               strand("strand2")), extra, on_duplicate=on_duplicate)

    def take(self, idx) -> "Pairs":
        """The loops ``idx`` (slice, bool mask or int rows), sharing ``anchors``: a slice gives views
        of ``a``, ``b`` and ``cols``, a mask or rows read-only copies. A repeated row raises."""
        if isinstance(idx, slice):
            a, b = self._a[idx], self._b[idx]
            cols = {k: np.asarray(v)[idx] for k, v in self.cols.items()}
        else:
            idx = np.asarray(idx)
            if idx.dtype != bool:
                idx = idx.astype(np.int64, copy=False)
                if len(idx) > 1:
                    r = np.sort(np.where(idx < 0, idx + len(self), idx))
                    dup = r[1:] == r[:-1]
                    if dup.any():
                        raise ValueError(f"row {int(r[1:][dup][0])} is selected more than once: a Pairs holds "
                                         f"each loop once; to repeat values, index the arrays "
                                         f"(P.distance[rows])")
            a, b = own(self._a[idx]), own(self._b[idx])
            cols = {k: own(np.asarray(v)[idx]) for k, v in self.cols.items()}
        return Pairs._new(self._anchors, a, b, cols, self.filename, dict(self.meta))

    # ── shape ─────────────────────────────────────────────────────────────
    def __len__(self):
        return len(self._a)

    def __getitem__(self, key):
        """``P[i]`` the two anchors of loop i (read-only views of ``anchors`` rows); ``P['score']`` a
        loop column; else a selection (``take``)."""
        if isinstance(key, (int, np.integer)):
            A = self._anchors
            return A[int(self._a[key])], A[int(self._b[key])]
        if isinstance(key, str):
            if key not in self.cols:
                raise KeyError(f"{key!r} is not a loop column (columns: {list(self.cols)}); anchor "
                               f"coordinates are read through P.anchors with the rows P.a / P.b")
            return self.cols[key]
        return self.take(key)

    def __setitem__(self, key: str, values):
        """``P['cf'] = values`` adds or replaces a loop column (one value per loop)."""
        if not isinstance(key, str):
            raise TypeError("only loop columns can be set: P['name'] = values")
        if key in _BEDPE[:6] + ["strand1", "strand2"]:
            raise KeyError(f"{key!r} is an anchor coordinate; build a new Pairs instead")
        v = values if isinstance(values, np.ndarray) else np.asarray(values)
        if v.ndim == 0:
            v = np.full(len(self), v.item())
        if len(v) != len(self):
            raise ValueError(f"{len(v)} values for {len(self)} loops")
        self.cols[key] = v

    # ── set algebra, joins, columns ───────────────────────────────────────
    def __and__(self, x) -> "Pairs":
        """``P & x``: the loops that meet ``x``, with their columns. A loop meets another Pairs when
        both its anchors overlap the two anchors of one of its loops (in either orientation), and
        any other kind ``Loci & x`` takes (a Loci, a Genes, a join, a ``gb.Block``, a Locus or a
        region string) when either of its anchors meets it."""
        return self.take(self._meets(x))

    def __sub__(self, x) -> "Pairs":
        """``P - x``: the loops that do not meet ``x``, as ``P & x`` meets."""
        return self.take(~self._meets(x))

    def _meets(self, x) -> np.ndarray:
        if isinstance(x, Pairs):
            return self._overlapping(x)[0]
        from ._ops import meets
        m = meets(self._anchors, x)
        return m[self._a] | m[self._b]

    def _overlapping(self, other: "Pairs"):
        """``(loop of self meets one of other, loop of other meets one of self)``: two loops meet
        when each anchor of one overlaps an anchor of the other, the first with the first and the
        second with the second or crosswise. The anchors are overlapped once; the candidates are
        the loops whose first anchors meet, checked on the second."""
        import scipy.sparse as sp
        if not isinstance(other, Pairs):
            raise TypeError(f"a Pairs combines with a Pairs here, not {type(other).__name__}")
        i, j = self._anchors.overlap_pairs(other._anchors)
        nb = len(other._anchors)
        key = np.sort(i.astype(np.int64) * nb + j)
        o = sp.csr_array((np.ones(len(i), np.int8), (i, j)), shape=(len(self._anchors), nb))
        mine, theirs = np.zeros(len(self), bool), np.zeros(len(other), bool)

        def ends(rows, n, nloops, flip):
            k = np.arange(nloops)
            return sp.csr_array((np.ones(nloops, np.int8), (rows, k) if flip else (k, rows)),
                                shape=(n, nloops) if flip else (nloops, n))
        first = ends(self._a, len(self._anchors), len(self), False) @ o
        for e1, e2 in ((other._a, other._b), (other._b, other._a)):
            c = (first @ ends(e1, nb, len(other), True)).tocoo()
            x, y = c.row.astype(np.int64), c.col.astype(np.int64)
            k = self._b[x] * nb + e2[y]
            at = np.minimum(np.searchsorted(key, k), max(len(key) - 1, 0))
            ok = key[at] == k if len(key) else np.zeros(len(k), bool)
            mine[x[ok]] = True
            theirs[y[ok]] = True
        return mine, theirs

    def __add__(self, other: "Pairs") -> "Pairs":
        """``P + Q``: every loop of ``P``, then every loop of ``Q``; a loop both hold (the same two
        anchors, in either order) is kept once, as the loop of ``P``. The columns of both are kept,
        a column one side lacks being NaN there (as :meth:`Loci.__add__`)."""
        from ._ops import stacked
        if not isinstance(other, Pairs):
            raise TypeError(f"Pairs + Pairs concatenates loops; got {type(other).__name__}")
        A = self._anchors
        B = A._check(other._anchors)                     # the other anchors on this Assembly

        def end(rows, rows_other):
            return tuple(np.concatenate([x[rows], y[rows_other]]) for x, y in
                         ((A.codes, B.codes), (A.starts, B.starts), (A.ends, B.ends), (A.strands, B.strands)))
        return Pairs._from_ends(A.assembly, end(self._a, other._a), end(self._b, other._b),
                                stacked(self.cols, len(self), other.cols, len(other)), on_duplicate="first")

    def __or__(self, other: "Pairs") -> "Pairs":
        """``P | Q``, union: the loops of ``P``, then the loops of ``Q`` that meet no loop of ``P``
        (``P + (Q - P)``), with the columns of both."""
        _, theirs = self._overlapping(other)
        return self + other.take(~theirs)

    def __xor__(self, other: "Pairs") -> "Pairs":
        """``P ^ Q``: the loops of ``P`` that meet no loop of ``Q``, then those of ``Q`` that meet
        none of ``P``, with the columns of both."""
        mine, theirs = self._overlapping(other)
        return self.take(~mine) + other.take(~theirs)

    @classmethod
    def link(cls, table, a, b, *, on) -> "Pairs":
        """The loops a table of keys names: for each row of ``table`` (a DataFrame, a ``gb.Table``
        or a dict of arrays), a loop from every row of ``a`` whose column ``on[0]`` holds the row's
        ``on[0]`` to every row of ``b`` whose column ``on[1]`` holds its ``on[1]``:
        ``gb.Pairs.link(eqtl, snps, genes, on=("id", "gene_name"))``. ``a`` and ``b`` are a Loci, a
        Genes (standing at its promoters, as in a join) or a ``gb.Block`` (at its positions). The
        columns of the table, the two keys included, become loop columns, in table order. A row
        whose key has no match on either side gives no loop, and neither does a link that repeats
        an earlier one (the same two positions); one ``UserWarning`` counts each."""
        import pandas as pd
        from ._ops import _columns_of, keyed
        try:
            ka, kb = on
        except (TypeError, ValueError):
            raise TypeError(f"link(on=...): a pair of column names, (key of a, key of b), not {on!r}") from None
        cols = _columns_of(table)
        lack = [k for k in (ka, kb) if k not in cols]
        if lack:
            raise ValueError(f"link(on={on!r}): the table has no column {', '.join(map(repr, lack))}; it has "
                             f"{', '.join(map(repr, cols))}")
        n = len(cols[ka])
        (va, la, ra), (vb, lb, rb) = keyed(a, ka, "a"), keyed(b, kb, "b")
        left = pd.DataFrame({"t": np.arange(n), "ka": cols[ka], "kb": cols[kb]}).dropna()
        sides = [pd.DataFrame({k: v, i: np.arange(len(v))})[r >= 0].dropna()
                 for k, v, i, r in (("ka", va, "ia", ra), ("kb", vb, "ib", rb))]
        m = left.merge(sides[0], on="ka").merge(sides[1], on="kb")
        t = m["t"].to_numpy(np.int64)
        lb = la._check(lb)                                # both ends on the Assembly of a
        pa, pb = ra[m["ia"].to_numpy(np.int64)], rb[m["ib"].to_numpy(np.int64)]
        P = cls._from_ends(la.assembly, (la.codes[pa], la.starts[pa], la.ends[pa], la.strands[pa]),
                           (lb.codes[pb], lb.starts[pb], lb.ends[pb], lb.strands[pb]),
                           {c: v[t] for c, v in cols.items()}, on_duplicate="first")
        unmatched, repeated = n - len(np.unique(t)), len(t) - len(P)
        if unmatched or repeated:
            warnings.warn(f"Pairs.link: {unmatched:,} of {n:,} rows of the table match no row of a by {ka!r} or of "
                          f"b by {kb!r}, and {repeated:,} link(s) repeat an earlier loop; neither gives a loop",
                          UserWarning, stacklevel=2)
        return P

    def __getattr__(self, name: str):
        """``P.score``: the loops with their number column ``score`` chosen as the weight of a join
        through them, ``a @ P.score @ b``, whose ``array()``, ``sum()`` and ``@ values`` read it."""
        cols = self.__dict__.get("cols")
        if name.startswith("_") or cols is None or name not in cols:
            raise AttributeError(f"'Pairs' object has no attribute {name!r}")
        from ._ops import Weighted, number_column
        number_column(self, name, cols[name])
        return Weighted(self, name)

    def top(self, n: int, by) -> "Pairs":
        """The ``n`` loops with the highest ``by``, highest first: a number column (``"score"``,
        ``"distance"``) or an array of one number per loop. NaN is never on top; ties keep loop order."""
        from ._ops import top_rows
        return self.take(top_rows(n, self._named(by) if isinstance(by, str) else by, len(self)))

    def indicator(self, column: str, levels=None):
        """``(M, levels)``: the loops grouped by the values of ``column``, as :meth:`Loci.indicator`."""
        from ._ops import indicator
        return indicator(self._named(column), column, levels)

    def _named(self, name: str) -> np.ndarray:
        names = _BEDPE[:6] + ["strand1", "strand2", "distance"] + list(self.cols)
        if name not in names:
            raise ValueError(f"the pairs have no column {name!r}; they have {', '.join(map(repr, names))}")
        return self._column_of(name)

    def where(self, expr=None, **equals) -> "Pairs":
        """The loops for which ``expr`` holds: an expression over the loop columns, the anchor
        coordinates (``chrom1`` ... ``end2``, ``strand1``, ``strand2``) and ``distance``, or a
        boolean mask of one value per loop. ``column=value`` keywords test equality (a list or array
        value: "is in")."""
        from ._ops import where_mask
        names = _BEDPE[:6] + ["strand1", "strand2", "distance"] + list(self.cols)
        return self.take(where_mask("the pairs", len(self), names, self._column_of, expr, equals))

    def _column_of(self, name: str) -> np.ndarray:
        if name in self.cols:
            return self.cols[name]
        if name == "distance":
            return self.distance
        A, end = self._anchors, self._a if name.endswith("1") else self._b
        return {"chrom": A.chroms, "start": A.starts, "end": A.ends, "strand": STRANDS[A.strands]}[name[:-1]][end]

    def measure(self, handle, *, resolution: Optional[int] = None, balance=None, share: Optional[bool] = None,
                flank: Optional[int] = None, min_distance: Optional[int] = None, verbose: bool = True) -> np.ndarray:
        """The contacts between the two anchors of each loop, as a new numpy array:
        ``P["cf"] = P.measure(gb.Contacts.read("hic.mcool"))``. ``handle`` is a ``gb.Contacts`` or
        a path. Each option is the value given here, else the one the handle states, else the
        default; :func:`~genomeblocks.handles.read_contacts` gives the rules. Nothing is kept."""
        from .handles import read_contacts
        A = self._anchors
        return read_contacts(A, self._a, A, self._b, handle, resolution=resolution, balance=balance, share=share,
                             flank=flank, min_distance=min_distance, verbose=verbose, what="loops")

    def resize(self, r: int, *, on_duplicate: str = "raise") -> "Pairs":
        """The same loops, each anchor replaced by the window of ``r`` bases on each side of its
        midpoint (clipped at 0), with its strand and the loop columns: ``cre @ loops.resize(2500) @ pro``
        joins the rows that lie within ``r`` bases of the midpoints of a loop's two ends. Two loops
        that become one (both ends on the same windows) raise, or with ``on_duplicate="first"`` only
        the first is kept."""
        if isinstance(r, bool) or not isinstance(r, (int, np.integer)) or r < 1:
            raise ValueError(f"resize(r): r is a positive number of bases, got {r!r}")
        A = self._anchors
        mid = A.centers
        start, end = np.maximum(mid - int(r), 0), mid + int(r)

        def ends(rows):
            return A.codes[rows], start[rows], end[rows], A.strands[rows]
        return Pairs._from_ends(A.assembly, ends(self._a), ends(self._b), dict(self.cols), filename=self.filename,
                                on_duplicate=on_duplicate,
                                fix=f"pass on_duplicate='first' to keep the first of two loops that resize({r}) "
                                    f"makes one")

    def attach(self, table, on: str) -> "Pairs":
        """A new Pairs with the columns of ``table`` (a DataFrame, a ``gb.Table`` or a dict of
        arrays) matched to the loops on the loop column ``on``; as :meth:`Loci.attach`."""
        from ._ops import attach_columns
        if on not in self.cols:
            raise ValueError(f"attach(on={on!r}): the pairs have no loop column {on!r}; they have "
                             f"{', '.join(map(repr, self.cols)) or 'none'}")
        new = attach_columns(self.cols[on], table, on, self.columns)
        return Pairs._new(self._anchors, self._a, self._b, {**self.cols, **new}, self.filename, dict(self.meta))

    def __iter__(self):
        A = self._anchors
        for i, j in zip(self._a.tolist(), self._b.tolist()):
            yield A[i], A[j]

    @property
    def anchors(self) -> Loci:
        """The distinct anchor intervals (shared with ``take`` results)."""
        return self._anchors

    @property
    def a(self) -> np.ndarray:
        """Row in ``anchors`` of each loop's first anchor (read-only int64)."""
        return self._a

    @property
    def b(self) -> np.ndarray:
        """Row in ``anchors`` of each loop's second anchor (read-only int64)."""
        return self._b

    @property
    def assembly(self) -> Assembly:
        return self._anchors.assembly

    @property
    def mids1(self) -> np.ndarray:
        return self._anchors.centers[self._a]

    @property
    def mids2(self) -> np.ndarray:
        return self._anchors.centers[self._b]

    @property
    def is_cis(self) -> np.ndarray:
        codes = self._anchors.codes
        return codes[self._a] == codes[self._b]

    @property
    def distance(self) -> np.ndarray:
        """|mid2 - mid1| for cis loops, inf for trans."""
        c = self._anchors.centers
        d = np.abs(c[self._b] - c[self._a]).astype(float)
        d[~self.is_cis] = np.inf
        return d

    # ── selections ────────────────────────────────────────────────────────
    def filter(self, *, min_score: Optional[float] = None, max_distance: Optional[float] = None) -> "Pairs":
        """Loops with ``score >= min_score`` and ``distance <= max_distance`` (trans loops are dropped
        by ``max_distance``); ``self`` when nothing is dropped."""
        keep = np.ones(len(self), bool)
        if min_score is not None:
            if "score" not in self.cols:
                raise ValueError("min_score needs a 'score' column, and this Pairs has none "
                                 f"(columns: {list(self.cols)})")
            keep &= np.asarray(self.cols["score"], float) >= min_score
        if max_distance is not None:
            keep &= self.is_cis & (self.distance <= max_distance)
        return self if keep.all() else self.take(keep)

    def _known_names(self) -> list:
        """The chromosome names the anchors' rows use, and the names with a size in ``assembly``."""
        a = self.assembly
        used = np.flatnonzero(np.bincount(self._anchors.codes, minlength=len(a.names)))
        return [a.names[c] for c in used] + list(a.sizes)

    def _codes_of(self, loci: Loci, caller: str) -> np.ndarray:
        """The codes of ``loci``'s rows on ``assembly``, after the naming check (request 1.1): names in
        another style raise; when ``assembly`` holds sizes, rows on names without a size warn once.
        ``assembly`` gains loci's names."""
        a = self.assembly
        _same_assembly(a, loci.assembly)
        if loci.assembly is a:
            return loci.codes
        la = loci.assembly
        names = [la.names[c] for c in np.flatnonzero(np.bincount(loci.codes, minlength=len(la.names)))]
        _check_names(names, self._known_names())                       # another naming style raises
        sizes = a.sizes
        missing = [m for m in names if m not in sizes] if sizes else []
        if missing:
            n_rows = int(np.isin(loci.codes, [la.code[m] for m in missing]).sum())
            warnings.warn(f"{caller}: {n_rows} row(s) of loci lie on chromosomes without a size in the "
                          f"assembly ({', '.join(missing[:3])}{', ...' if len(missing) > 3 else ''}); they "
                          f"overlap nothing", UserWarning, stacklevel=3)
        return a.encode(la.names)[loci.codes] if la.names else loci.codes

    def anchors_overlap(self, loci: Loci, *, r: int = 0):
        """(anchor a overlaps ``loci``, anchor b overlaps ``loci``), one bool per loop; anchors widened
        by ``r`` bp on each side (starts clipped at 0). The overlap runs once on the distinct anchors."""
        from ._intervals import IntervalForm
        if not isinstance(loci, Loci):
            raise TypeError(f"anchors_overlap takes a Loci, not {type(loci).__name__}; build one with "
                            f"Loci.read(path) or Loci.from_frame(df)")
        codes = self._codes_of(loci, "anchors_overlap")
        A = self._anchors
        starts, ends = (np.maximum(A.starts - r, 0), A.ends + r) if r else (A.starts, A.ends)
        m = IntervalForm.build(A.codes, starts, ends).any(IntervalForm.build(codes, loci.starts, loci.ends))
        return m[self._a], m[self._b]

    def overlaps(self, region) -> "Pairs":
        """The loops with either anchor overlapping one region (a string ``'chr1:1,000-2,000'`` or a
        ``Locus``), as a Pairs sharing ``anchors``, in loop order."""
        if isinstance(region, str):
            region = Locus.parse(region)
        elif not isinstance(region, Locus):
            raise TypeError(f"overlaps takes one region, a string 'chr1:1,000-2,000' or a Locus, not "
                            f"{type(region).__name__}; for a Loci use anchors_overlap")
        if region.chrom not in self.assembly:
            _check_names([region.chrom], self._known_names())          # another naming style raises
            return self.take(slice(0, 0))
        m = np.zeros(len(self._anchors), bool)
        m[self._anchors.overlap_rows(region)] = True
        return self.take(m[self._a] | m[self._b])

    def bin_size(self) -> Optional[int]:
        """The bin size of the matrix the loops were called on, read from every row of ``anchors``: the
        most common anchor width, or, when that is <= 2 bp (FitHiChIP IGV anchors), the most common gap
        between consecutive distinct anchor centres on one chromosome; ties go to the smallest. None when
        ``anchors`` is empty."""
        A = self._anchors
        if not len(A):
            return None
        what = "anchor width"
        vals, cnt = np.unique(A.lengths, return_counts=True)
        k = int(np.argmax(cnt))
        if vals[k] <= 2:
            o = np.lexsort((A.centers, A.codes))
            code, cen = A.codes[o], A.centers[o]
            gap = np.diff(cen)
            gap = gap[(code[1:] == code[:-1]) & (gap > 0)]
            if not len(gap):
                return None
            what = "gap between anchor centres"
            vals, cnt = np.unique(gap, return_counts=True)
            k = int(np.argmax(cnt))
        if 2 * cnt[k] < cnt.sum():
            warnings.warn(f"bin_size: the most common {what}, {int(vals[k])} bp, holds for {int(cnt[k])} of "
                          f"{int(cnt.sum())}; the anchors do not share one bin size", UserWarning, stacklevel=2)
        return int(vals[k])

    # ── export ────────────────────────────────────────────────────────────
    def to_pandas(self):
        """One BEDPE-like row per loop, columns in ``columns`` order."""
        import pandas as pd
        A, a, b = self._anchors, self._a, self._b
        chroms = A.chroms
        d = {"chrom1": chroms[a], "start1": A.starts[a], "end1": A.ends[a],
             "chrom2": chroms[b], "start2": A.starts[b], "end2": A.ends[b]}
        d.update({k: v for k, v in self.cols.items() if k in ("name", "score")})
        d["strand1"], d["strand2"] = STRANDS[A.strands[a]], STRANDS[A.strands[b]]
        d.update({k: v for k, v in self.cols.items() if k not in ("name", "score")})
        return pd.DataFrame(d)

    def to_polars(self):
        import polars as pl
        return pl.from_pandas(self.to_pandas())

    def to_arrow(self):
        import pyarrow as pa
        return pa.Table.from_pandas(self.to_pandas(), preserve_index=False)

    def to_bedpe(self, path: str) -> str:
        df = self.to_pandas()
        if "name" not in df:
            df.insert(6, "name", ".")
        if "score" not in df:
            df.insert(7, "score", 0)
        df.to_csv(path, sep="\t", header=False, index=False)
        return path

    def save(self, path: str):
        """One Parquet file, one row per loop (anchors no loop uses are not written)."""
        import pyarrow.parquet as pq
        pq.write_table(self.to_arrow(), path)

    @classmethod
    def load(cls, path: str, *, assembly: Optional[Assembly] = None, on_duplicate: str = "raise") -> "Pairs":
        """Read a Parquet file written by ``save`` (through ``from_frame``)."""
        import pyarrow.parquet as pq
        return cls.from_frame(pq.read_table(path), assembly=assembly, on_duplicate=on_duplicate)

    def __repr__(self):
        n = len(self)
        cis = int(self.is_cis.sum()) if n else 0
        return (f"Pairs(n={n:,}, anchors={len(self._anchors):,}, cis={cis:,}, trans={n - cis:,}"
                f"{', cols=[' + ', '.join(self.cols) + ']' if self.cols else ''})")

    # ── like a DataFrame ─────────────────────────────────────────────────
    @property
    def columns(self) -> list:
        mid = [k for k in ("name", "score") if k in self.cols]
        rest = [k for k in self.cols if k not in ("name", "score")]
        return ["chrom1", "start1", "end1", "chrom2", "start2", "end2"] + mid + ["strand1", "strand2"] + rest

    def head(self, n: int = 5) -> "Pairs":
        return self.take(slice(0, n))

    def tail(self, n: int = 5) -> "Pairs":
        return self.take(slice(max(len(self) - n, 0), len(self)))

    def to_numpy(self) -> np.ndarray:
        """A structured array of the BEDPE columns."""
        return self.to_pandas().to_records(index=False)

    def describe(self):
        """One-table summary: pairs, anchors, cis / trans, chromosomes, cis distance quartiles, score."""
        import pandas as pd
        n = len(self)
        cis = self.is_cis
        d = self.distance[cis]
        if len(d):
            q = np.percentile(d, [0, 25, 50, 75, 100])
            lo, hi = int(q[0]), int(q[4])
        else:
            q, lo, hi = [np.nan] * 5, np.nan, np.nan
        codes = self._anchors.codes
        rows = [("pairs", n), ("anchors", len(self._anchors)), ("cis", int(cis.sum())),
                ("trans", int((~cis).sum())),
                ("chromosomes", int(len(np.unique(np.concatenate([codes[self._a], codes[self._b]]))))),
                ("cis distance min", lo), ("cis distance 25%", float(q[1])),
                ("cis distance median", float(q[2])), ("cis distance 75%", float(q[3])),
                ("cis distance max", hi)]
        if "score" in self.cols and n:
            sc = np.asarray(self.cols["score"], float)
            rows += [("score min", float(np.nanmin(sc))), ("score median", float(np.nanmedian(sc))),
                     ("score max", float(np.nanmax(sc)))]
        return pd.DataFrame({"": [k for k, _ in rows], "value": pd.array([v for _, v in rows], dtype=object)}).set_index("").rename_axis(None)

    summary = describe

    def _repr_html_(self):
        from ._display import table_html
        import pandas as pd
        n = len(self)
        cis = int(self.is_cis.sum()) if n else 0
        df = self.to_pandas()
        show, gap = (pd.concat([df.head(5), df.tail(3)]), 4) if n > 10 else (df, None)
        rows = [[("%.3g" % v if isinstance(v, float) else v) for v in r] for r in show.itertuples(index=False)]
        return table_html(f"Pairs · {n:,} pairs, {len(self._anchors):,} anchors ({cis:,} cis · {n - cis:,} trans)",
                          list(df.columns), rows, gap_after=gap)

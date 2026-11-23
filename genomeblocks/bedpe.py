"""Pairs: BEDPE as a table, and contact counting from pairs files.

A :class:`Pairs` holds the anchor intervals of its loops once, in one
:class:`~genomeblocks.Loci` of distinct intervals (``P.anchors``), and per loop
the rows of its two anchors (``P.a``, ``P.b``) plus loop columns (``P.cols``:
name, score, ...). This module is the one BEDPE reader in genomeblocks:
``Architecture.make`` and the browser call it under the hood.

``count_pairs`` / ``count_pairs_2d`` stream HiC-Pro allValidPairs, 4DN
``.pairs`` or Juicer files once and count contacts per window.
"""
from __future__ import annotations

import warnings
from typing import Iterator, Optional, Tuple

import numpy as np

from .genome import Genome, _check_names
from ._props import Props, freeze
from ._table import TableMixin
from .loci import STRANDS, Loci
from .locus import Locus

_BEDPE = ["chrom1", "start1", "end1", "chrom2", "start2", "end2", "name", "score", "strand1", "strand2"]
_ON_DUPLICATE = ("raise", "first")


def _ro(x: np.ndarray) -> np.ndarray:
    """Mark an array this module just made (or a view of a read-only one) read-only, without a copy."""
    x.flags.writeable = False
    return x


def _strand_codes(values) -> np.ndarray:
    """Strand symbols -> int8 codes (0 '.', 1 '+', 2 '-'); unknown symbols are 0."""
    v = np.asarray(values, dtype=object).astype(str)
    out = np.zeros(len(v), np.int8)
    out[v == "+"] = 1
    out[v == "-"] = 2
    return out


def _check_on_duplicate(on_duplicate):
    if on_duplicate not in _ON_DUPLICATE:
        raise ValueError(f"on_duplicate must be 'raise' or 'first', not {on_duplicate!r}")


def _anchors_of(genome: Genome, codes, starts, ends, strands):
    """(the distinct intervals of the anchor ends as a ``Loci`` in genome order, each end's row in it).

    One lexsort over (chromosome rank, start, end, strand) of the ends."""
    codes = np.asarray(codes, np.int32)
    starts, ends = np.asarray(starts, np.int64), np.asarray(ends, np.int64)
    strands = np.zeros(len(codes), np.int8) if strands is None else np.asarray(strands, np.int8)
    order = np.lexsort((strands, ends, starts, genome.rank[codes]))
    c, s, e, t = codes[order], starts[order], ends[order], strands[order]
    new = np.ones(len(order), bool)
    if len(order) > 1:
        new[1:] = (c[1:] != c[:-1]) | (s[1:] != s[:-1]) | (e[1:] != e[:-1]) | (t[1:] != t[:-1])
    row = np.empty(len(order), np.int64)
    row[order] = np.cumsum(new) - 1
    anchors = Loci(_ro(c[new]), _ro(s[new]), _ro(e[new]), _ro(t[new]), genome=genome, is_sorted=True)
    return anchors, _ro(row)


def _repeats(a: np.ndarray, b: np.ndarray) -> np.ndarray:
    """Rows that repeat an earlier loop ``(a[i], b[i])``, ascending: one (stable) lexsort over (a, b)."""
    if len(a) < 2:
        return np.zeros(0, np.int64)
    order = np.lexsort((b, a))
    sa, sb = a[order], b[order]
    same = (sa[1:] == sa[:-1]) & (sb[1:] == sb[:-1])
    return np.sort(order[1:][same])


def _repeat_error(anchors: Loci, a, b, rows, fix: str) -> ValueError:
    i = int(rows[0])
    return ValueError(f"{len(rows)} loop(s) repeat an earlier loop; the first is row {i}, "
                      f"{anchors[int(a[i])].uid} to {anchors[int(b[i])].uid}; {fix}")


def _first_data_line(filename) -> Tuple[int, list]:
    """(header lines before the first data line, its tab-separated fields; [] when there is none).

    Header lines: blank, ``#``, ``track`` and ``browser`` lines, and lines whose coordinate columns
    (start1 end1 start2 end2) are not numbers (a column-name header)."""
    import gzip

    def number(x):
        try:
            float(x)
        except ValueError:
            return False
        return True

    skip = 0
    with (gzip.open(filename, "rt") if str(filename).endswith(".gz") else open(filename)) as f:
        for line in f:
            fields = line.rstrip("\r\n").split("\t")
            if (not line.strip() or line.startswith(("#", "track", "browser"))
                    or not all(number(fields[i]) for i in (1, 2, 4, 5) if i < len(fields))):
                skip += 1
                continue
            return skip, fields
    return skip, []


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
                            f"{type(anchors).__name__}; per-loop coordinates go through Pairs.make "
                            f"(BEDPE) or Pairs.from_frame (frame)")
        if isinstance(a, Loci) or isinstance(b, Loci):
            raise TypeError("a and b are rows of anchors (int arrays), not Loci; per-loop coordinates "
                            "go through Pairs.make (BEDPE) or Pairs.from_frame (frame)")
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
    def _from_ends(cls, genome: Genome, end1, end2, cols=None, *, filename=None, on_duplicate="raise",
                   fix="pass on_duplicate='first' to keep the first row of each loop") -> "Pairs":
        """A Pairs from per-loop anchor coordinates, ``end1`` / ``end2`` = (codes, starts, ends, strands
        or None), as ``make``, ``from_frame`` and the loop callers have them: the distinct anchors by one
        lexsort over the ``2n`` ends, then the repeated-loop rule of ``on_duplicate``."""
        _check_on_duplicate(on_duplicate)
        n = len(end1[0])
        strands = None
        if end1[3] is not None or end2[3] is not None:
            strands = np.concatenate([np.zeros(n, np.int8) if s is None else np.asarray(s, np.int8)
                                      for s in (end1[3], end2[3])])
        anchors, row = _anchors_of(genome, np.concatenate([end1[0], end2[0]]),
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
            a, b = _ro(a[keep]), _ro(b[keep])
            cols = {k: np.asarray(v)[keep] for k, v in cols.items()}
        return cls._new(anchors, a, b, cols, filename)

    # ── construction ──────────────────────────────────────────────────────
    @classmethod
    def make(cls, filename: str, *, genome: Optional[Genome] = None, min_score: Optional[float] = None,
             max_distance: Optional[float] = None, on_duplicate: str = "raise") -> "Pairs":
        """Read a BEDPE (``.gz`` too, FitHiChIP IGV BEDPE included): the six anchor columns, then
        name, score, strand1, strand2 when present; further columns are kept as ``col11`` ...

        Leading blank, ``#``, ``track``, ``browser`` and column-name lines are skipped; an empty file
        gives an empty Pairs. Non-integer coordinates are truncated (one ``UserWarning`` with the
        count, ``meta["truncated"]``). A repeated loop raises, or with ``on_duplicate="first"`` only
        its first row is kept."""
        _check_on_duplicate(on_duplicate)
        g = genome if genome is not None else Genome()
        skip, first = _first_data_line(filename)
        if not first:
            P = cls._new(Loci(genome=g), _ro(np.zeros(0, np.int64)), _ro(np.zeros(0, np.int64)),
                         filename=str(filename), meta={"truncated": 0})
            return P
        ncol = len(first)
        if ncol < 6:
            raise ValueError(f"{filename}: a BEDPE needs at least 6 columns (chrom1 start1 end1 chrom2 start2 "
                             f"end2), found {ncol} on line {skip + 1}")
        import polars as pl
        try:
            df = pl.read_csv(filename, separator="\t", has_header=False, skip_rows=skip, infer_schema_length=0,
                             quote_char=None, truncate_ragged_lines=True)
        except Exception as e:                           # noqa: BLE001 — polars has many error classes
            raise ValueError(f"{filename}: cannot read as BEDPE (tab-separated chrom1 start1 end1 chrom2 "
                             f"start2 end2, then name score strand1 strand2): {e}") from None
        df.columns = [f"c{i}" for i in range(df.width)]
        for i in (0, 3):
            if df[f"c{i}"].null_count():
                k = int(np.flatnonzero(df[f"c{i}"].is_null().to_numpy())[0])
                raise ValueError(f"{filename}: BEDPE column {_BEDPE[i]} is empty on line {skip + k + 1}")
        (s1, f1), (e1, f2), (s2, f3), (e2, f4) = (_coordinates(df[f"c{i}"], filename, skip) for i in (1, 2, 4, 5))
        fractional = [f for f in (f1, f2, f3, f4) if f is not None]
        truncated = int(np.logical_or.reduce(fractional).sum()) if fractional else 0
        if truncated:
            warnings.warn(f"{filename}: {truncated} BEDPE row(s) have non-integer coordinates; "
                          f"truncated to integers", UserWarning, stacklevel=2)
        n = df.height
        codes = g.encode(np.concatenate([df["c0"].to_numpy(), df["c3"].to_numpy()]))

        def strand(i):
            if i >= df.width:
                return None
            s = df[f"c{i}"]
            return ((s == "+").cast(pl.Int8) + (s == "-").cast(pl.Int8) * 2).fill_null(0).to_numpy()
        cols = {}
        if ncol > 6:
            cols["name"] = df["c6"].to_numpy()
        if ncol > 7:
            cols["score"] = df["c7"].cast(pl.Float64, strict=False).to_numpy()
        for i in range(10, ncol):
            cols[f"col{i + 1}"] = df[f"c{i}"].to_numpy()
        P = cls._from_ends(g, (codes[:n], s1, e1, strand(8)), (codes[n:], s2, e2, strand(9)), cols,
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
        return Pairs._new(self._anchors.take(used), _ro(row[self._a]), _ro(row[self._b]), self.cols,
                          self.filename, self.meta)

    @classmethod
    def from_frame(cls, df, *, genome: Optional[Genome] = None, on_duplicate: str = "raise") -> "Pairs":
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
        g = genome if genome is not None else Genome()
        n = len(pdf)
        codes = g.encode(np.concatenate([pdf[names[0]].to_numpy(object), pdf[names[3]].to_numpy(object)]))

        def strand(k):
            c = low.get(k)
            return None if c is None else _strand_codes(pdf[c])
        used = set(names) | {low.get("strand1"), low.get("strand2")}
        extra = {str(k): pdf[k].to_numpy() for k in cols if k not in used}
        return cls._from_ends(g, (codes[:n], pdf[names[1]].to_numpy(np.int64), pdf[names[2]].to_numpy(np.int64),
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
            a, b = _ro(self._a[idx]), _ro(self._b[idx])
            cols = {k: _ro(np.asarray(v)[idx]) for k, v in self.cols.items()}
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
    def genome(self) -> Genome:
        return self._anchors.genome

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
        """The chromosome names the anchors' rows use, and the names with a size in ``genome``."""
        g = self.genome
        used = np.flatnonzero(np.bincount(self._anchors.codes, minlength=len(g.names)))
        return [g.names[c] for c in used] + list(g.sizes)

    def _codes_of(self, loci: Loci, caller: str) -> np.ndarray:
        """The codes of ``loci``'s rows on ``genome``, after the naming check (request 1.1): names in
        another style raise; when ``genome`` holds sizes, rows on names without a size warn once.
        ``genome`` gains loci's names."""
        g = self.genome
        if loci.genome is g:
            return loci.codes
        lg = loci.genome
        names = [lg.names[c] for c in np.flatnonzero(np.bincount(loci.codes, minlength=len(lg.names)))]
        _check_names(names, self._known_names())                       # another naming style raises
        sizes = g.sizes
        missing = [m for m in names if m not in sizes] if sizes else []
        if missing:
            n_rows = int(np.isin(loci.codes, [lg.code[m] for m in missing]).sum())
            warnings.warn(f"{caller}: {n_rows} row(s) of loci lie on chromosomes without a size in the "
                          f"genome ({', '.join(missing[:3])}{', ...' if len(missing) > 3 else ''}); they "
                          f"overlap nothing", UserWarning, stacklevel=3)
        return g.encode(lg.names)[loci.codes] if lg.names else loci.codes

    def anchors_overlap(self, loci: Loci, *, r: int = 0):
        """(anchor a overlaps ``loci``, anchor b overlaps ``loci``), one bool per loop; anchors widened
        by ``r`` bp on each side (starts clipped at 0). The overlap runs once on the distinct anchors."""
        from ._intervals import IntervalForm
        if not isinstance(loci, Loci):
            raise TypeError(f"anchors_overlap takes a Loci, not {type(loci).__name__}; build one with "
                            f"Loci.make(path) or Loci.from_frame(df)")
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
        if region.chrom not in self.genome:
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
    def load(cls, path: str, *, genome: Optional[Genome] = None, on_duplicate: str = "raise") -> "Pairs":
        """Read a Parquet file written by ``save`` (through ``from_frame``)."""
        import pyarrow.parquet as pq
        return cls.from_frame(pq.read_table(path), genome=genome, on_duplicate=on_duplicate)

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


# ── pairs files: contacts per window ───────────────────────────────────────

# (chrom1_col, pos1_col, chrom2_col, pos2_col) — 0-based columns
PAIRS_FORMAT_COLUMNS = {
    "allvalidpairs": (1, 2, 4, 5),  # HiC-Pro: readID chr1 pos1 strand1 chr2 pos2 strand2 ...
    "pairs":         (1, 2, 3, 4),  # pairtools / 4DN: readID chrom1 pos1 chrom2 pos2 strand1 strand2 ...
    "juicer":        (2, 3, 6, 7),  # Juicer medium: readname str1 chr1 pos1 frag1 str2 chr2 pos2 frag2
}


_TEXT_BLOCK = 1 << 24                    # bytes of text parsed at a time, cut at a line end
_GZIP = (".gz", ".bgz")
_OTHER_COMPRESSION = (".bz2", ".xz", ".zip", ".zst")
_PAIRS_NAMES = ("chrom1", "pos1", "chrom2", "pos2")


def _open_pairs(filename, mode: str):
    """A pairs file, plain text or gzip; another compression raises (polars reads a .bz2 as empty)."""
    import gzip
    low = str(filename).lower()
    if low.endswith(_OTHER_COMPRESSION):
        raise ValueError(f"{filename}: pairs files are read as plain text or gzip (.gz, .bgz); "
                         f"decompress it first")
    return gzip.open(filename, mode) if low.endswith(_GZIP) else open(filename, mode)


def _first_pairs_fields(filename) -> list:
    """The tab-separated fields of the first data line (blank and ``#`` lines skipped)."""
    with _open_pairs(filename, "rt") as f:
        for line in f:
            if line.startswith("#") or not line.strip():
                continue
            return line.rstrip("\r\n").split("\t")
    raise ValueError(f"No data lines in {filename}")


def _pairs_format(fields: list) -> str:
    """The format a first data line shows: Juicer medium, HiC-Pro allValidPairs, else 4DN pairs."""
    num = lambda s: s.lstrip("-").isdigit()                              # noqa: E731
    # Juicer medium: readname str1 chr1 pos1 frag1 str2 chr2 pos2 frag2 ... with the
    # strands as +/- or as SAM flags (0 forward, 16 reverse)
    if (len(fields) >= 8 and fields[1] in ("+", "-", "0", "16") and fields[5] in ("+", "-", "0", "16")
            and num(fields[3]) and num(fields[7]) and not num(fields[2]) and not num(fields[6])):
        return "juicer"
    if len(fields) >= 7 and fields[3] in ("+", "-"):
        return "allvalidpairs"
    return "pairs"


def _detect_pairs_format(filename: str) -> str:
    """The format of a pairs file, sniffed from its first data line."""
    return _pairs_format(_first_pairs_fields(filename))


def read_pairs_chunks(filename: str, *, format: str = "auto", columns: Optional[Tuple[int, int, int, int]] = None,
                      chunksize: int = 2_000_000) -> Iterator:
    """Stream a pairs file (``.gz`` too) as polars batches of ``chunksize`` rows with the columns
    chrom1, pos1, chrom2, pos2 (chromosomes ``pl.String``, positions int64).

    ``columns`` (0-based chrom1, pos1, chrom2, pos2) overrides ``format``. Only lines that start
    with ``#`` are skipped. A row with more fields than the first data line, a missing field or a
    non-integer position raises ``ValueError``. The format and the first line are checked when the
    call is made; the file stays open while the batches are read.
    """
    chunksize = int(chunksize)
    if chunksize < 1:
        raise ValueError(f"chunksize must be at least 1, not {chunksize}")
    fields = _first_pairs_fields(filename)
    if columns is not None:
        use = tuple(int(c) for c in columns)
        if len(use) != 4 or min(use) < 0:
            raise ValueError(f"columns must be four 0-based column numbers (chrom1, pos1, chrom2, pos2), "
                             f"not {tuple(columns)}")
    else:
        if format == "auto":
            format = _pairs_format(fields)
        if format not in PAIRS_FORMAT_COLUMNS:
            raise ValueError(f"Unknown pairs format: {format!r}. Known: {sorted(PAIRS_FORMAT_COLUMNS)}, "
                             f"or pass columns=(c1, p1, c2, p2).")
        use = PAIRS_FORMAT_COLUMNS[format]
    if max(use) >= len(fields):
        raise ValueError(f"{filename}: the first data line has {len(fields)} fields, so no column {max(use)} "
                         f"(columns chrom1, pos1, chrom2, pos2 = {use}, 0-based)")
    return _pairs_batches(str(filename), use, len(fields), chunksize)


def _text_blocks(filename):
    """The file's bytes in blocks of about ``_TEXT_BLOCK`` bytes, each ending at a line end."""
    with _open_pairs(filename, "rb") as f:
        rest = b""
        while True:
            buf = f.read(_TEXT_BLOCK)
            if not buf:
                break
            cut = buf.rfind(b"\n") + 1
            if cut == 0:                                 # a line longer than the block
                rest += buf
                continue
            yield b"".join((rest, memoryview(buf)[:cut])) if rest or cut < len(buf) else buf
            rest = buf[cut:]
        if rest:
            yield rest


def _first_width(block) -> int:
    """Fields of the block's first data line; 0 when it holds comment lines only."""
    i, n = 0, len(block)
    while i < n:
        j = block.find(b"\n", i)
        j = n if j < 0 else j
        if block[i:i + 1] != b"#":
            return block.count(b"\t", i, j) + 1
        i = j + 1
    return 0


def _wide_row(block, ncol: int):
    """Index, among the block's data lines (blank lines counted, comment lines not), of the first
    line with more than ``ncol`` fields; None when there is none."""
    a = np.frombuffer(block, np.uint8)
    ends = np.flatnonzero(a == 10)
    if len(a) and a[-1] != 10:
        ends = np.append(ends, len(a))
    if not len(ends):
        return None
    starts = np.empty_like(ends)
    starts[0] = 0
    starts[1:] = ends[:-1] + 1
    tabs = np.flatnonzero(a == 9)
    n_tabs = np.searchsorted(tabs, ends) - np.searchsorted(tabs, starts)
    data = a[starts] != 35                               # not a '#' line
    wide = np.flatnonzero(data & (n_tabs >= ncol))
    return int(np.count_nonzero(data[:wide[0]])) if len(wide) else None


def _pairs_batches(filename: str, use: tuple, ncol: int, chunksize: int):
    """Parsed text blocks re-cut into batches of ``chunksize`` rows (zero-copy slices)."""
    import polars as pl
    last = ncol - 1
    schema = {f"c{i}": pl.String for i in range(ncol)}
    # The last column is read with the needed ones: polars cuts a wider row without a word, and
    # "every row has its last field and the block holds last tabs per row" proves there is none.
    opts = dict(separator="\t", has_header=False, comment_prefix="#", quote_char=None, schema=schema,
                columns=sorted(set(use) | {last}))
    full = b"\t" * last + b"\n"                          # a line of ncol empty fields
    pending, have, row = [], 0, 0
    for block in _text_blocks(filename):
        width = _first_width(block)
        if width == 0:                                   # a block of comment lines only
            continue
        try:
            if width == ncol:
                df = pl.read_csv(block, **opts)
            else:                                        # polars 2 takes the width from the first line:
                df = pl.read_csv(full + block, **opts).slice(1)        # give it a full one, then drop it
        except pl.exceptions.NoDataError:
            continue
        except Exception as e:                           # noqa: BLE001 — polars has many error classes
            raise ValueError(f"{filename}: cannot read as a tab-separated pairs file: {e}") from None
        tabs = int(np.count_nonzero(np.frombuffer(block, np.uint8) == 9))
        if tabs != last * df.height or df[f"c{last}"].null_count():    # comment lines, short rows, or a wide one
            wide = _wide_row(block, ncol)
            if wide is not None:
                raise ValueError(f"{filename}: data row {row + wide + 1} has more fields than the first "
                                 f"data line ({ncol})")
        batch = _pairs_frame(df, use, filename, row)
        row += df.height
        if batch.height:
            pending.append(batch)
            have += batch.height
        if have >= chunksize:
            whole = pending[0] if len(pending) == 1 else pl.concat(pending, rechunk=False)
            k = 0
            while have - k >= chunksize:
                yield whole.slice(k, chunksize)
                k += chunksize
            pending = [whole.slice(k)] if k < have else []
            have -= k
    if have:
        yield pending[0] if len(pending) == 1 else pl.concat(pending, rechunk=False)


def _pairs_frame(df, use: tuple, filename: str, row: int):
    """One parsed block as chrom1, pos1, chrom2, pos2: blank lines dropped, malformed rows raise
    (``row`` = data rows before the block, for the line in the message)."""
    import polars as pl
    cols = [df[f"c{c}"] for c in use]
    if any(s.null_count() for s in cols):
        null = np.column_stack([s.is_null().to_numpy() for s in cols])
        blank = null.all(axis=1)                         # an empty line
        short = np.flatnonzero(null.any(axis=1) & ~blank)
        if len(short):
            raise ValueError(f"{filename}: data row {row + int(short[0]) + 1} lacks column(s) of "
                             f"chrom1, pos1, chrom2, pos2 = {use} (0-based)")
        keep = pl.Series(~blank)
        cols = [s.filter(keep) for s in cols]
    out = []
    for name, s in zip(_PAIRS_NAMES, cols):
        if name.startswith("pos"):
            v = s.cast(pl.Int64, strict=False)
            if v.null_count():
                k = int(np.flatnonzero(v.is_null().to_numpy())[0])
                raise ValueError(f"{filename}: {name} {s[k]!r} is not an integer (data row near {row + k + 1})")
            s = v
        out.append(s.alias(name))
    return pl.DataFrame(out)


class _Windows:
    """The non-empty windows of a Loci in genome order, for a vectorised lookup of the window
    holding a position. Windows on one chromosome that overlap raise: an end would belong to two."""

    def __init__(self, loci: Loci, what: str):
        rank = loci.genome.rank
        keep = np.flatnonzero(loci.ends > loci.starts)   # an empty window holds no position
        key = rank[loci.codes[keep]] << 40
        key += loci.starts[keep]
        order = np.argsort(key, kind="stable")
        self.rows = keep[order]
        self.key = key[order]
        self.ranks = rank[loci.codes[self.rows]]
        self.ends = loci.ends[self.rows]
        bad = np.flatnonzero((self.ranks[1:] == self.ranks[:-1]) & (loci.starts[self.rows[1:]] < self.ends[:-1]))
        if len(bad):
            i, j = int(self.rows[bad[0]]), int(self.rows[bad[0] + 1])
            raise ValueError(f"windows of {what} overlap: row {i} ({loci._uid_of(i)}) and row {j} "
                             f"({loci._uid_of(j)}); each contact end counts for one window, so merge "
                             f"them first ({what}.merge())")

    def locate(self, ranks: np.ndarray, pos: np.ndarray) -> np.ndarray:
        """Row of the window holding each position (``ranks``: chromosome rank, -1 unknown); -1 if none."""
        if not len(self.key):
            return np.full(len(pos), -1, np.int64)
        key = ranks << 40
        key += pos
        i = np.searchsorted(self.key, key, side="right") - 1
        j = np.maximum(i, 0)
        ok = (ranks >= 0) & (i >= 0) & (self.ranks[j] == ranks) & (pos < self.ends[j])
        return np.where(ok, self.rows[j], -1)


class _FileChroms:
    """The chromosome names of a pairs file, coded in order of appearance, with the rank each has
    in the windows' Genome (-1 for a name it lacks). New names run the naming check against the
    names the windows use (another style raises)."""

    def __init__(self, tables):
        self.tables = tables
        self.genome = tables[0].genome
        g = self.genome
        used = np.unique(np.concatenate([L._used_codes() for L in tables]))
        self.window_names = [g.names[c] for c in used.tolist()]
        self.code: dict = {}
        self.rank = np.zeros(0, np.int64)

    def encode(self, chroms) -> np.ndarray:
        """File codes (int32) of a ``pl.String`` column of chromosome names."""
        import polars as pl
        c = chroms.replace_strict(self.code, default=-1, return_dtype=pl.Int32)
        if (c == -1).any():
            for name in chroms.filter(c == -1).unique(maintain_order=True).to_list():
                self.code[name] = len(self.code)
            _check_names(self.window_names, list(self.code))
            g, rank = self.genome, self.genome.rank
            self.rank = np.fromiter((int(rank[g.code[n]]) if n in g.code else -1 for n in self.code),
                                    np.int64, len(self.code))
            c = chroms.replace_strict(self.code, default=-1, return_dtype=pl.Int32)
        return c.to_numpy()

    def warn_lacking(self, filename) -> None:
        """One UserWarning with the number of windows on chromosomes the file never named."""
        lacking = [n for n in self.window_names if n not in self.code]
        if not lacking:
            return
        g = self.genome
        codes = [g.code[n] for n in lacking]
        rows = sum(int(np.isin(L.codes, codes).sum()) for L in self.tables)
        shown = ", ".join(lacking[:3]) + (", …" if len(lacking) > 3 else "")
        warnings.warn(f"{rows} window{'s' if rows != 1 else ''} on chromosomes {filename} does not name "
                      f"({shown}): they count 0", UserWarning, stacklevel=3)


def count_pairs(loci, pairs_file: str, *, target_chrom: Optional[str] = None, format: str = "auto",
                columns: Optional[Tuple[int, int, int, int]] = None, chunksize: int = 2_000_000,
                verbose: bool = True, progress=None):
    """Contacts landing in each window of ``loci``, split by partner chromosome.

    One streaming pass. Each end inside a window counts once for that window under the other end's
    chromosome (a cis pair with both ends in windows counts once per end); windows on one
    chromosome must not overlap (``ValueError`` before the file is read). Returns a new DataFrame
    aligned to the rows of ``loci``: chrom, start, end, uid, then 'count' (with ``target_chrom``)
    or one int64 column per partner chromosome with at least one contact, sorted by name.
    ``progress``: None, True (a bar) or ``callable(done, total)`` with the pairs read (total None).
    """
    import pandas as pd
    from .signal import _need_loci, _progress
    _need_loci(loci)
    W = _Windows(loci, "loci")
    batches = read_pairs_chunks(pairs_file, format=format, columns=columns, chunksize=chunksize)
    chroms = _FileChroms([loci])
    n = len(loci)
    acc = np.zeros((n, 0), np.int64)                     # windows x file chromosomes
    target = np.zeros(n, np.int64)
    seen = 0
    bar = _progress(progress, None)
    try:
        for chunk in batches:
            f1, f2 = chroms.encode(chunk["chrom1"]), chroms.encode(chunk["chrom2"])
            w1 = W.locate(chroms.rank[f1], chunk["pos1"].to_numpy())
            w2 = W.locate(chroms.rank[f2], chunk["pos2"].to_numpy())
            h1, h2 = w1 >= 0, w2 >= 0
            if target_chrom is not None:
                t = chroms.code.get(target_chrom, -1)
                h1 &= f2 == t
                h2 &= f1 == t
                target += np.bincount(w1[h1], minlength=n)
                target += np.bincount(w2[h2], minlength=n)
            else:
                P = len(chroms.code)
                if P > acc.shape[1]:
                    acc = np.pad(acc, ((0, 0), (0, P - acc.shape[1])))
                keys = np.concatenate((w1[h1] * P + f2[h1], w2[h2] * P + f1[h2]))
                np.add.at(acc.reshape(-1), keys, 1)
            seen += chunk.height
            bar.update(chunk.height)
    finally:
        bar.close()
    chroms.warn_lacking(pairs_file)
    if verbose:
        print(f"[INFO] count_pairs: {seen:,} pairs read from {pairs_file}")
    out = {"chrom": loci.chroms.astype(str), "start": loci.starts, "end": loci.ends, "uid": loci.uid}
    if target_chrom is not None:
        out["count"] = target
    else:
        for name in sorted(chroms.code):
            col = acc[:, chroms.code[name]]
            if col.any():
                out[name] = col
    return pd.DataFrame(out)


def count_pairs_2d(loci_a, pairs_file: str, *, loci_b=None, format: str = "auto",
                   columns: Optional[Tuple[int, int, int, int]] = None, chunksize: int = 2_000_000,
                   verbose: bool = True, progress=None):
    """Window-to-window contact counts as a new int64 ``scipy.sparse.csr_matrix`` (rows of
    ``loci_a`` x rows of ``loci_b``; ``loci_b=None`` uses ``loci_a``, a symmetric matrix). One
    streaming pass; both orientations of every pair are counted, so with ``loci_b=None`` a pair
    inside one window adds 2 to its diagonal cell. A ``loci_b`` on another Genome goes through
    ``loci_a._check`` (naming check, its names added to ``loci_a.genome``). Overlapping windows in
    either table raise; ``verbose`` and ``progress`` as :func:`count_pairs`."""
    import scipy.sparse as sp
    from .signal import _need_loci, _progress
    _need_loci(loci_a, "loci_a")
    same = loci_b is None or loci_b is loci_a
    if not same:
        _need_loci(loci_b, "loci_b")
        loci_b = loci_a._check(loci_b)
    else:
        loci_b = loci_a
    Wa = _Windows(loci_a, "loci_a")
    Wb = Wa if same else _Windows(loci_b, "loci_b")
    batches = read_pairs_chunks(pairs_file, format=format, columns=columns, chunksize=chunksize)
    chroms = _FileChroms([loci_a] if same else [loci_a, loci_b])
    n_a, n_b = len(loci_a), len(loci_b)
    keys_acc, counts_acc = [], []
    seen = 0
    bar = _progress(progress, None)
    try:
        for chunk in batches:
            f1, f2 = chroms.encode(chunk["chrom1"]), chroms.encode(chunk["chrom2"])
            r1, r2 = chroms.rank[f1], chroms.rank[f2]
            p1, p2 = chunk["pos1"].to_numpy(), chunk["pos2"].to_numpy()
            a1, a2 = Wa.locate(r1, p1), Wa.locate(r2, p2)
            b1, b2 = (a1, a2) if same else (Wb.locate(r1, p1), Wb.locate(r2, p2))
            k1, k2 = (a1 >= 0) & (b2 >= 0), (a2 >= 0) & (b1 >= 0)
            keys = np.concatenate((a1[k1] * n_b + b2[k1], a2[k2] * n_b + b1[k2]))
            if keys.size:
                uk, uc = np.unique(keys, return_counts=True)
                keys_acc.append(uk)
                counts_acc.append(uc.astype(np.int64))
            seen += chunk.height
            bar.update(chunk.height)
    finally:
        bar.close()
    chroms.warn_lacking(pairs_file)
    if verbose:
        print(f"[INFO] count_pairs_2d: {seen:,} pairs read from {pairs_file}")
    if not keys_acc:
        return sp.csr_matrix((n_a, n_b), dtype=np.int64)
    keys = np.concatenate(keys_acc)
    coo = sp.coo_matrix((np.concatenate(counts_acc), (keys // n_b, keys % n_b)), shape=(n_a, n_b), dtype=np.int64)
    return coo.tocsr()                                   # sums the cells repeated across batches


def _check_shape(mat, loci_a, loci_b) -> None:
    want = (len(loci_a), len(loci_b))
    if tuple(mat.shape) != want:
        raise ValueError(f"mat has shape {tuple(mat.shape)}, not (len(loci_a), len(loci_b)) = {want}: "
                         f"pass the tables count_pairs_2d counted it for")


def pair_2d_block(mat, loci_a, loci_b, chrom_a: str, chrom_b: str):
    """Dense int64 block of a ``count_pairs_2d`` matrix for one chromosome pair:
    (block, windows of loci_a on chrom_a, windows of loci_b on chrom_b). A chromosome with no
    window gives an empty dimension; a name the table's Genome lacks raises."""
    from .signal import _need_loci
    _need_loci(loci_a, "loci_a")
    _need_loci(loci_b, "loci_b")
    _check_shape(mat, loci_a, loci_b)
    rows = []
    for L, chrom, what in ((loci_a, chrom_a, "loci_a"), (loci_b, chrom_b, "loci_b")):
        code = L.genome.code.get(chrom)
        if code is None:
            names = L.genome.names
            raise ValueError(f"{chrom!r} is not a chromosome of the Genome of {what} "
                             f"({', '.join(names[:5])}{', …' if len(names) > 5 else ''})")
        rows.append(np.flatnonzero(L.codes == code))
    ra, cb = rows
    if not len(ra) or not len(cb):
        block = np.zeros((len(ra), len(cb)), np.int64)
    else:
        block = mat.tocsr()[ra][:, cb].toarray().astype(np.int64, copy=False)
    return block, loci_a.take(ra), loci_b.take(cb)


def pair_2d_to_frame(mat, loci_a, loci_b):
    """The stored non-zero cells of a ``count_pairs_2d`` matrix as a new long DataFrame
    (chrom1 start1 end1 chrom2 start2 end2 count), in the matrix's COO order."""
    import pandas as pd
    from .signal import _need_loci
    _need_loci(loci_a, "loci_a")
    _need_loci(loci_b, "loci_b")
    _check_shape(mat, loci_a, loci_b)
    coo = mat.tocoo()
    r, c = coo.row.astype(np.int64), coo.col.astype(np.int64)
    return pd.DataFrame({"chrom1": loci_a.genome.decode(loci_a.codes[r]), "start1": loci_a.starts[r],
                         "end1": loci_a.ends[r], "chrom2": loci_b.genome.decode(loci_b.codes[c]),
                         "start2": loci_b.starts[c], "end2": loci_b.ends[c],
                         "count": coo.data.astype(np.int64)})

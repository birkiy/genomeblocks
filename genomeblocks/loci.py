"""Loci: genomic intervals as a table of numpy columns.

    codes    int32   chromosome code into the shared Assembly
    starts   int64   0-based start (BED)
    ends     int64   end, exclusive
    strands  int8    0 '.', 1 '+', 2 '-'
    cols     Props   any other columns (name, score, gene_name, ...), aligned to the rows

The row number is the key: a column, a join or a pointer held
by a record names an interval by its row. A table holds each interval ``(chrom, start, end,
strand)`` once, so a ``uid`` names exactly one row, and every array it holds is
read-only: coordinates and columns are replaced by building a new table or a
new column, never edited, so tables share arrays freely. ``L[i]`` hands out a
:class:`LocusView` (a read-only :class:`~genomeblocks.Locus` reading the
columns); whole-set work (overlap, merge, nearest, ...) runs on the numpy
interval kernels, on what the table keeps for them (:mod:`genomeblocks._intervals`).
"""
from __future__ import annotations

import operator
import warnings
from typing import Dict, Optional

import numpy as np

from . import _intervals as K
from ._props import Props, freeze, own
from ._table import TableMixin
from .assembly import Assembly, _arrow, _check_names, _factorize, read_sizes
from .locus import Locus

STRANDS = freeze(np.array([".", "+", "-"], dtype=object))
_SCODE = {".": 0, "+": 1, "-": 2}
_CORE_NAMES = ("chrom", "start", "end", "strand")
_BUILD = "Loci.read / Loci.from_frame / Loci.from_records"
_MODES = ("any", "center", "fraction")


class LocusView(Locus):
    """A read-only Locus whose fields read from row ``i`` of a Loci (nothing is copied)."""

    def __init__(self, owner: "Loci", i: int):
        self.__dict__["_o"] = owner
        self.__dict__["_i"] = int(i)

    chrom = property(lambda s: s._o._assembly.names[s._o._codes[s._i]])
    start = property(lambda s: int(s._o._starts[s._i]))
    end = property(lambda s: int(s._o._ends[s._i]))
    strand = property(lambda s: STRANDS[s._o._strands[s._i]])

    @property
    def row(self) -> int:
        """Row number in the owner."""
        return self.__dict__["_i"]

    def __getattr__(self, name):                       # extra columns: L[i].score
        d = self.__dict__
        cols = d["_o"]._cols if "_o" in d else ()
        if name in cols:
            v = cols[name][d["_i"]]
            return v.item() if hasattr(v, "item") else v
        raise AttributeError(name)

    def __setattr__(self, name, value):
        raise AttributeError(
            f"cannot set {name!r}: a LocusView is read-only. Build a new table (L.slop(n), L.resize(width), "
            f"or Loci(codes, new_starts, new_ends, strands, assembly=L.assembly)); view.copy() gives a Locus "
            f"you can edit")

    def __delattr__(self, name):
        raise AttributeError(f"cannot delete {name!r}: a LocusView is read-only (L.slop(n), L.resize(width) "
                             f"or a new Loci(...) build a new table; view.copy() gives a Locus you can edit)")

    def __repr__(self):
        return f"Locus[{self.row}]({self.uid})"


def _locked(name: str, doc: str):
    """A table attribute without a setter: assigning it raises ``AttributeError`` naming the fix."""
    def refuse(self, value):
        raise AttributeError(
            f"Loci.{name} cannot be assigned: build a new table (slop, resize, rename_chroms, or "
            f"Loci(codes, starts, ends, strands, assembly=...))")
    return property(operator.attrgetter("_" + name), refuse, doc=doc)


class Loci(TableMixin):
    """Genomic intervals as columns sharing one :class:`~genomeblocks.Assembly`.

    Build one with :meth:`read` (BED-like files), :meth:`from_frame` (pandas, polars, pyarrow,
    bioframe, PyRanges, dicts of columns), :meth:`from_records` or the constructor. It behaves like
    a table: ``len``, ``shape``, ``columns``, ``head()``, ``describe()``, ``L['start']``, and it
    hands itself to pandas / polars / Arrow / seaborn / plotly / altair through the standard
    protocols. Each interval is held once and every array is read-only."""

    assembly = _locked("assembly", "The shared code <-> name map; ``codes`` point into its ``names``.")
    codes = _locked("codes", "int32 chromosome code per row (read-only).")
    starts = _locked("starts", "int64 0-based starts (read-only).")
    ends = _locked("ends", "int64 exclusive ends (read-only).")
    strands = _locked("strands", "int8 strand code per row: 0 '.', 1 '+', 2 '-' (read-only).")

    def __init__(self, codes=(), starts=(), ends=(), strands=None, *, assembly: Optional[Assembly] = None,
                 cols: Optional[Dict[str, np.ndarray]] = None, filename: Optional[str] = None,
                 is_sorted: Optional[bool] = None, on_duplicate: str = "raise"):
        if on_duplicate not in ("raise", "first"):
            raise ValueError(f"on_duplicate is 'raise' or 'first', not {on_duplicate!r}")
        self._build(codes, starts, ends, strands, assembly, cols, filename, is_sorted, on_duplicate)

    def _build(self, codes, starts, ends, strands, assembly, cols, filename, is_sorted, on_duplicate):
        """Store the columns read-only and check them; ``on_duplicate=None`` skips the repeat check."""
        a = assembly if assembly is not None else Assembly()
        codes = freeze(codes, np.int32)
        starts, ends = freeze(starts, np.int64), freeze(ends, np.int64)
        n = len(starts)
        strands = own(np.zeros(n, np.int8)) if strands is None else freeze(strands, np.int8)
        if not (len(codes) == len(ends) == len(strands) == n):
            raise ValueError("codes, starts, ends and strands must have the same length")
        props = _columns(cols, n)
        _check_coordinates(a, codes, starts, ends)
        self._assembly, self._codes, self._starts, self._ends, self._strands = a, codes, starts, ends, strands
        self._cols = props
        self.filename = filename
        self._sorted = is_sorted
        self._uid = self._uids = None
        self._indexes = {}
        if on_duplicate is not None and n > 1:
            self._resolve_repeats(on_duplicate)

    def _resolve_repeats(self, on_duplicate):
        """One interval, one row: raise on a repeated interval, or keep the first row of each."""
        assembly, codes = self._assembly, self._codes
        coded = 0 <= int(codes.min()) and int(codes.max()) < len(assembly.names)
        rank = assembly.rank if coded else None          # codes that index no name still tell rows apart
        form = K.IntervalForm.build(rank[codes] if coded else codes, self._starts, self._ends,
                                    is_sorted=True if self._sorted else None)
        rep = _repeats(form, self._strands)
        if rep is None:
            if coded and form.order is not None:         # the sort is paid for: keep it
                self._indexes["form"] = (rank, form)
            return
        if on_duplicate == "raise":
            raise ValueError(
                f"{len(rep)} row{'s repeat' if len(rep) > 1 else ' repeats'} an earlier interval; the first "
                f"is {self._uid_of(int(rep[0]))} (row {int(rep[0])}). A Loci holds each interval once: pass "
                f"on_duplicate='first' to keep the first row of each interval")
        keep = np.ones(len(codes), bool)
        keep[rep] = False
        self._codes, self._starts, self._ends, self._strands = (
            own(a[keep]) for a in (codes, self._starts, self._ends, self._strands))
        self._cols = Props({k: v[keep] for k, v in self._cols.items()})

    @classmethod
    def _new(cls, assembly, codes, starts, ends, strands, cols=None, *, filename=None, is_sorted=None) -> "Loci":
        """Internal: a table from columns that are already valid (read-only arrays of the table's
        dtypes, checked coordinates, distinct intervals). Nothing is copied or checked."""
        self = object.__new__(cls)
        self._assembly, self._codes, self._starts, self._ends, self._strands = assembly, codes, starts, ends, strands
        self._cols = cols if type(cols) is Props else Props(cols or {})
        self.filename = filename
        self._sorted = is_sorted
        self._uid = self._uids = None
        self._indexes = {}
        return self

    def __getstate__(self):
        d = self.__dict__.copy()
        d["_uid"] = d["_uids"] = None
        d["_indexes"] = {}
        return d

    def __setstate__(self, state):
        self.__dict__.update(state)
        own(*(self.__dict__[k] for k in ("_codes", "_starts", "_ends", "_strands")))

    @property
    def cols(self) -> Props:
        """Extra columns aligned to the rows: a ``Props`` of read-only arrays, in insertion order."""
        return self._cols

    @cols.setter
    def cols(self, mapping):
        self._cols = _columns(mapping, len(self._starts))

    # ── construction ──────────────────────────────────────────────────────
    @classmethod
    def read(cls, filename: str, *, assembly: Optional[Assembly] = None, sort: bool = True, keep=False,
             on_duplicate: str = "raise") -> "Loci":
        """Read a BED / narrowPeak / broadPeak, bedGraph or VCF file (``.gz`` too).

        Coordinates and strand are always read. ``keep=True`` also keeps the other columns under
        their usual names (name, score, signalValue, pValue, qValue, peak for narrowPeak); a list
        keeps just those, and a string keeps the one column of that name. A mapping keeps its keys
        and names each column by its value (``keep={"signalValue": "signal"}``). A name that is not
        a column the file can keep raises, and so do a new name given twice and a new name that is
        ``chrom``, ``start``, ``end`` or ``strand``.
        Rows are sorted into genome order unless ``sort=False``. A repeated
        interval raises unless ``on_duplicate='first'`` (keep the first row of each, in file order).

        **bedGraph** (``.bedGraph``, ``.bdg``): column 4 is the float column ``value``.

        **VCF** (``.vcf``): every record is the one base at POS (``start = POS - 1``,
        ``end = POS``) whatever the length of REF, so a deletion sits at its first base and a
        multi-allelic record is one row whose ``alt`` reads ``"A,T"``. ``keep`` names ``id``,
        ``ref``, ``alt``, ``qual``, ``filter`` and INFO keys as the file spells them
        (``keep=["id", "P"]``, or ``keep={"id": "rsid", "P": "pvalue"}`` to rename them); INFO keys
        are typed by the header (:func:`~genomeblocks.backends.tables.read_vcf`).
        Records at one position repeat an interval: ``on_duplicate='first'`` keeps the first.
        FORMAT and the sample columns are not read.
        """
        from .backends.tables import first_fields, keep_names, read_columns
        if on_duplicate not in ("raise", "first"):
            raise ValueError(f"on_duplicate is 'raise' or 'first', not {on_duplicate!r}")
        keep, new = keep_names(keep, f"{filename}: ", _CORE_NAMES)
        low = str(filename).lower().removesuffix(".gz").removesuffix(".bgz")
        if low.endswith((".gtf", ".gff", ".gff3")):
            raise ValueError("this is a gene annotation: use Genes.read()")
        if low.endswith(".bedpe"):
            raise ValueError("this is a BEDPE file: use Pairs.read()")
        if low.endswith(".vcf"):
            return cls._make_vcf(filename, assembly, sort, new or keep, on_duplicate)
        bedgraph = low.endswith((".bedgraph", ".bdg"))
        fields = first_fields(filename)
        ncol = len(fields)
        if ncol == 0:                                  # empty or header-only file
            return cls(assembly=assembly, filename=str(filename))
        if ncol < 3:
            raise ValueError(f"{filename}: expected a tab-separated BED with at least 3 columns "
                             f"(chrom, start, end); the first data line has {ncol}")
        names = _bed_names(low, ncol, fields)
        wanted = []
        strand = None if bedgraph else 5              # the strand column is always the core strand
        if keep is True:
            wanted = [i for i in range(3, ncol) if i != strand]
        elif keep:
            can = [names[i] for i in range(3, ncol) if i != strand]
            lost = [k for k in keep if k not in can and (new or k not in _CORE_NAMES)]
            if lost:                                   # a name is kept or it raises: nothing is dropped
                raise ValueError(f"{filename}: keep= names {', '.join(map(repr, lost))}, not "
                                 f"{'a column' if len(lost) == 1 else 'columns'} this file can keep; it has "
                                 f"{', '.join(map(repr, can)) or 'none'} (chrom, start, end and strand are "
                                 f"always read)")
            wanted = [names.index(k) for k in keep if k in names and names.index(k) >= 3 and names.index(k) != strand]
        use = [0, 1, 2] + ([5] if ncol > 5 and not bedgraph else []) + wanted
        ints = [1, 2] + [i for i in wanted if names[i] in ("peak", "thickStart", "thickEnd", "blockCount")]
        floats = [i for i in wanted if names[i] in ("score", "signalValue", "pValue", "qValue", "value")]
        d = read_columns(filename, use, ints=ints, floats=floats, arrow=(0, strand))
        a = assembly if assembly is not None else Assembly()
        try:
            L = cls(_encode(a, d[0], stacklevel=4), d[1], d[2], _strand_codes(d[5]) if 5 in d else None, assembly=a,
                    cols={new.get(names[i], names[i]): d[i] for i in wanted}, filename=str(filename),
                    on_duplicate=on_duplicate)
        except ValueError as e:
            raise ValueError(f"{filename}: {e}") from None
        return L.sort() if sort else L

    @classmethod
    def _make_vcf(cls, filename, assembly, sort, keep, on_duplicate) -> "Loci":
        from .backends.tables import read_vcf
        chrom, pos, cols = read_vcf(filename, keep)
        a = assembly if assembly is not None else Assembly()
        try:
            L = cls(_encode(a, chrom, stacklevel=5), pos - 1, pos, assembly=a, cols=cols, filename=str(filename),
                    on_duplicate=on_duplicate)
        except ValueError as e:
            more = ". Variants.read reads every record, those at one position too" if "earlier interval" in str(e) else ""
            raise ValueError(f"{filename}: {e}{more}") from None
        return L.sort() if sort else L

    @classmethod
    def from_frame(cls, df, chrom=None, start=None, end=None, strand=None, *, keep=True,
                   assembly: Optional[Assembly] = None, on_duplicate: str = "raise") -> "Loci":
        """From any table: pandas, polars (eager or lazy), pyarrow, or bioframe / pyranges frames.
        Columns are found by name (chrom / chromosome / Chromosome / seqnames / chr, start / Start /
        chromStart, end / End / chromEnd, strand / Strand) or else taken as the first three.
        ``keep=True`` keeps the other columns (a list keeps those, a string keeps one, and a mapping
        keeps its keys under the names given as values). A name the table lacks raises. Row order
        is kept."""
        from . import interop
        return interop.loci_from_frame(df, chrom, start, end, strand, keep=keep, assembly=assembly,
                                       on_duplicate=on_duplicate)

    from_pandas = from_frame

    @classmethod
    def from_polars(cls, df, **kw) -> "Loci":
        return cls.from_frame(df, **kw)

    @classmethod
    def from_arrow(cls, table, **kw) -> "Loci":
        return cls.from_frame(table, **kw)

    @classmethod
    def from_bioframe(cls, df, **kw) -> "Loci":
        return cls.from_frame(df, **kw)

    @classmethod
    def from_pyranges(cls, gr, **kw) -> "Loci":
        from . import interop
        return interop.loci_from_pyranges(gr, **kw)

    @classmethod
    def from_bedtool(cls, bt, **kw) -> "Loci":
        from . import interop
        return interop.loci_from_bedtool(bt, **kw)

    @classmethod
    def from_anndata(cls, adata, axis: str = "var", **kw) -> "Loci":
        """Regions of an AnnData (scATAC peaks as ``var`` by default), in its order: chrom/start/end
        columns if present, else parsed from the names (``chr1:100-200``, ``chr1-100-200``,
        ``chr1_100_200``)."""
        from . import interop
        return interop.loci_from_anndata(adata, axis=axis, **kw)

    @classmethod
    def from_records(cls, items, *, assembly: Optional[Assembly] = None, on_duplicate: str = "raise") -> "Loci":
        """From Locus objects, ``(chrom, start, end[, strand])`` tuples or region strings, in order."""
        a = assembly if assembly is not None else Assembly()
        ch, st, en, sd = [], [], [], []
        for x in items:
            if isinstance(x, str):
                l = Locus.from_uid(x.strip()) if x.rstrip().endswith(")") else Locus.parse(x)
                c, s, e, d = l.chrom, l.start, l.end, l.strand
            elif isinstance(x, Locus):
                c, s, e, d = x.chrom, x.start, x.end, x.strand
            else:
                c, s, e = x[0], x[1], x[2]
                d = x[3] if len(x) > 3 else "."
            ch.append(c)
            st.append(s)
            en.append(e)
            sd.append(_SCODE.get(d, 0))
        return cls(_encode(a, ch), np.asarray(st, np.int64), np.asarray(en, np.int64), np.asarray(sd, np.int8),
                   assembly=a, on_duplicate=on_duplicate)

    @classmethod
    def from_uids(cls, uids, *, assembly: Optional[Assembly] = None, on_duplicate: str = "raise") -> "Loci":
        """From ``chrom:start-end(strand)`` strings (what :attr:`uid` makes)."""
        return cls.from_records([Locus.from_uid(u) for u in uids], assembly=assembly, on_duplicate=on_duplicate)

    @classmethod
    def tile(cls, chrom: str, size: int, chrom_sizes, *, assembly: Optional[Assembly] = None) -> "Loci":
        """Uniform ``size``-bp tiles across one chromosome (the last one clipped). ``chrom_sizes`` is a
        length, a dict, a .chrom.sizes path, a Series or an Assembly."""
        n = (int(chrom_sizes) if isinstance(chrom_sizes, (int, np.integer))
             else read_sizes(chrom_sizes)[chrom])
        return cls.tile_genome({chrom: n}, size, assembly=assembly)

    @classmethod
    def tile_genome(cls, chrom_sizes, size: int, chroms=None, *, assembly: Optional[Assembly] = None) -> "Loci":
        """Uniform ``size``-bp tiles over every chromosome of ``chrom_sizes`` (or just ``chroms``, in
        that order)."""
        sizes = read_sizes(chrom_sizes)
        chroms = list(sizes) if chroms is None else list(chroms)
        seen = set()
        for c in chroms:
            if c in seen:
                raise ValueError(f"chromosome {c!r} is listed twice in chroms: its tiles would repeat")
            seen.add(c)
        lengths = [sizes[c] for c in chroms]             # KeyError for a chromosome without a size
        a = assembly if assembly is not None else Assembly()
        if not chroms:
            return cls(assembly=a)
        codes = _encode(a, chroms)
        parts_c, parts_s, parts_e = [], [], []
        for code, n in zip(codes.tolist(), lengths):
            s = np.arange(0, n, size, dtype=np.int64)
            parts_s.append(s)
            parts_e.append(np.minimum(s + size, n))
            parts_c.append(np.full(len(s), code, np.int32))
        self = object.__new__(cls)                       # tiles of distinct chromosomes are distinct
        self._build(np.concatenate(parts_c), np.concatenate(parts_s), np.concatenate(parts_e), None, a,
                    None, None, None, None)
        return self

    @classmethod
    def load(cls, path: str, *, assembly: Optional[Assembly] = None, on_duplicate: str = "raise") -> "Loci":
        """A table written by :meth:`save` (parquet), in file order with every column."""
        import pyarrow.parquet as pq
        L = cls.from_frame(pq.read_table(path), keep=True, assembly=assembly, on_duplicate=on_duplicate)
        L.filename = str(path)
        return L

    # ── rows ──────────────────────────────────────────────────────────────
    def take(self, idx) -> "Loci":
        """Rows ``idx`` (int array, bool mask, slice or list) as a new Loci. A slice shares the
        arrays; a mask or row numbers copy them. A repeated row raises."""
        if isinstance(idx, tuple):
            raise TypeError("take: rows are an int array, a bool mask, a slice or a list, not a tuple")
        if isinstance(idx, slice):
            keeps_order = idx.step is None or idx.step > 0
            return Loci._new(self._assembly, self._codes[idx], self._starts[idx], self._ends[idx],
                             self._strands[idx], {k: v[idx] for k, v in self._cols.items()},
                             is_sorted=self._sorted if keeps_order else None)
        if isinstance(idx, list):
            idx = np.asarray(idx, dtype=bool if idx and isinstance(idx[0], (bool, np.bool_)) else np.int64)
        else:
            idx = np.asarray(idx)
        if idx.dtype == bool:
            return self._take_rows(idx, self._sorted)
        n = len(self._starts)
        if idx.size == 0:
            idx = idx.astype(np.int64)
        elif idx.dtype.kind not in "iu" or idx.ndim != 1:
            raise IndexError("take: rows are a 1-D integer array, a bool mask, a slice or a list")
        if idx.size:
            lo, hi = int(idx.min()), int(idx.max())
            if lo < -n or hi >= n:
                raise IndexError(f"row {lo if lo < -n else hi} is out of range for a table of {n} rows")
            if lo < 0:
                idx = np.where(idx < 0, idx + n, idx)
            r = _first_repeat(idx, n)
            if r is not None:
                raise ValueError(f"row {r} is taken more than once: a Loci holds each interval once. To "
                                 f"repeat values, index the arrays, not the table (values[rows])")
        return self._take_rows(idx, None)

    def _take_rows(self, idx, is_sorted=None) -> "Loci":
        """Rows ``idx`` (a mask, or row numbers already known to be distinct), copied."""
        return Loci._new(self._assembly, own(self._codes[idx]), own(self._starts[idx]),
                         own(self._ends[idx]), own(self._strands[idx]),
                         {k: own(v[idx]) for k, v in self._cols.items()}, is_sorted=is_sorted)

    def copy(self) -> "Loci":
        """A new table on the same read-only arrays, with its own ``cols`` mapping."""
        out = Loci._new(self._assembly, self._codes, self._starts, self._ends, self._strands,
                        Props(self._cols), filename=self.filename, is_sorted=self._sorted)
        out._uid, out._uids = self._uid, self._uids
        if "form" in self._indexes:
            out._indexes["form"] = self._indexes["form"]
        return out

    def equals(self, other: "Loci", cols: bool = False) -> bool:
        """Same rows (chromosome, start, end, strand) in the same order."""
        if not isinstance(other, Loci):
            raise TypeError(f"equals compares with a Loci, not {type(other).__name__}; build one with {_BUILD}")
        if len(self) != len(other):
            return False
        o = self._check(other)
        same = (np.array_equal(self._codes, o._codes) and np.array_equal(self._starts, o._starts)
                and np.array_equal(self._ends, o._ends) and np.array_equal(self._strands, o._strands))
        if same and cols:
            same = set(self._cols) == set(other._cols) and all(_col_equal(self._cols[k], other._cols[k])
                                                                 for k in self._cols)
        return same

    # ── sequence protocol ─────────────────────────────────────────────────
    def __len__(self):
        return len(self._starts)

    def __bool__(self):
        return len(self._starts) > 0

    def __iter__(self):
        for i in range(len(self._starts)):
            yield LocusView(self, i)

    def __getitem__(self, key):
        """``L[i]`` a row (read-only Locus), ``L['start']`` / ``L['score']`` a column (numpy),
        ``L['chr1:5-9(.)']`` the row with that uid, ``L[mask]`` / ``L[rows]`` / ``L[a:b]`` a new Loci."""
        if isinstance(key, (int, np.integer)):
            n = len(self._starts)
            if not -n <= key < n:
                raise IndexError(key)
            return LocusView(self, int(key) % n)
        if isinstance(key, str):
            core = _CORE.get(key)
            if core is not None:
                return core(self)
            if key in self._cols:
                return self._cols[key]
            try:
                return LocusView(self, self.uids[key])
            except KeyError:
                raise KeyError(f"No column or locus {key!r}.") from None
        if isinstance(key, (list, np.ndarray)) and len(key) and isinstance(
                key[0] if isinstance(key, list) else key.flat[0], str):
            uids = self.uids
            try:
                rows = np.fromiter((uids[k] for k in key), np.int64, len(key))
            except KeyError as e:
                raise KeyError(f"No locus {e.args[0]!r}.") from None
            return self.take(rows)
        return self.take(key)

    def __setitem__(self, key: str, values):
        """``L['score'] = values`` adds or replaces a column (one value per row)."""
        if not isinstance(key, str):
            raise TypeError("only columns can be set: L['name'] = values")
        if key in _CORE_NAMES:
            raise KeyError(f"{key!r} is a coordinate; build a new Loci instead")
        v = values if isinstance(values, np.ndarray) else np.asarray(values)
        if v.ndim == 0:
            v = np.full(len(self), v.item())
        if len(v) != len(self):
            raise ValueError(f"{len(v)} values for {len(self)} rows")
        self._cols[key] = v

    def __contains__(self, key) -> bool:
        if isinstance(key, Locus):
            key = key.uid
        return key in self.uids

    def row(self, uid: str) -> int:
        """The one row with that uid."""
        return self.uids[uid]

    # ── like a DataFrame ─────────────────────────────────────────────────
    @property
    def columns(self) -> list:
        return ["chrom", "start", "end", "strand"] + list(self._cols)

    def head(self, n: int = 5) -> "Loci":
        return self.take(slice(0, n))

    def tail(self, n: int = 5) -> "Loci":
        return self.take(slice(max(len(self) - n, 0), len(self)))

    def describe(self):
        """A one-table summary: rows, chromosomes, bases covered, length distribution, strands."""
        import pandas as pd
        n = len(self)
        lens = self.lengths
        covered = int(self.merge().lengths.sum()) if n else 0
        q = np.percentile(lens, [0, 25, 50, 75, 100]) if n else [0] * 5
        rows = [("rows", n), ("chromosomes", int(len(self._used_codes()))),
                ("bases covered (merged)", covered), ("length min", int(q[0])), ("length 25%", float(q[1])),
                ("length median", float(q[2])), ("length 75%", float(q[3])), ("length max", int(q[4])),
                ("length mean", float(lens.mean()) if n else 0.0),
                ("strand + / - / .", "{} / {} / {}".format(*np.bincount(self._strands, minlength=3)[[1, 2, 0]])),
                ("genome-sorted", self.is_sorted)]
        return pd.DataFrame(rows, columns=["", "value"]).set_index("").rename_axis(None)

    summary = describe

    def to_numpy(self) -> np.ndarray:
        """A structured array (chrom, start, end, strand, then the extra columns)."""
        fields = [("chrom", object), ("start", np.int64), ("end", np.int64), ("strand", object)]
        fields += [(k, v.dtype) for k, v in self._cols.items()]
        out = np.empty(len(self), dtype=fields)
        out["chrom"], out["start"], out["end"], out["strand"] = self.chroms, self._starts, self._ends, self.strand
        for k, v in self._cols.items():
            out[k] = v
        return out

    def __array__(self, dtype=None, copy=None):
        a = self.to_numpy()
        return a if dtype is None else a.astype(dtype)

    # ── derived columns ──────────────────────────────────────────────────
    @property
    def chroms(self) -> np.ndarray:
        return self._assembly.decode(self._codes)

    @property
    def centers(self) -> np.ndarray:
        return (self._starts + self._ends) // 2

    @property
    def lengths(self) -> np.ndarray:
        return self._ends - self._starts

    @property
    def strand(self) -> np.ndarray:
        """Strand symbols ('.', '+', '-') per row."""
        return STRANDS[self._strands]

    @property
    def uid(self) -> np.ndarray:
        """``chrom:start-end(strand)`` per row (built once, read-only)."""
        if self._uid is None:
            self._uid = own(_join_uid(self.chroms, self._starts, self._ends, STRANDS[self._strands]))
        return self._uid

    @property
    def names(self) -> np.ndarray:
        """``chrom:start-end`` per row (the usual region name in AnnData / scATAC)."""
        return _join_uid(self.chroms, self._starts, self._ends, None)

    @property
    def uids(self) -> dict:
        """uid -> row (built once)."""
        if self._uids is None:
            self._uids = dict(zip(self.uid.tolist(), range(len(self))))
        return self._uids

    def _uid_of(self, i: int) -> str:
        code = int(self._codes[i])
        names = self._assembly.names
        chrom = names[code] if 0 <= code < len(names) else f"<code {code}>"
        return f"{chrom}:{int(self._starts[i])}-{int(self._ends[i])}({STRANDS[self._strands[i]]})"

    # ── what the table keeps for interval work ────────────────────────────
    @property
    def is_sorted(self) -> bool:
        """Rows in genome order: natural chromosome rank, then start, end and strand."""
        if self._sorted is None:
            n = len(self._starts)
            hit = self._indexes.get("form")
            if n < 2:
                self._sorted = True
            elif hit is not None:                        # start order is known: only the strand ties are left
                f = hit[1]
                self._sorted = f.order is None and _ties_in_strand_order(f.gs, f.ge, self._strands)
            else:
                gs = self._assembly.rank[self._codes] << K.STRIDE_BITS
                gs += self._starts
                self._sorted = _key_sorted(gs, self._ends, self._strands)
        return self._sorted

    def _form(self) -> K.IntervalForm:
        """What the table keeps for interval work (start order, axis columns, nesting, layers), with
        the axis positions on the Assembly's current ranks: built on first use, moved when the Assembly
        has gained names since (ranks shift; the order of the rows does not)."""
        rank = self._assembly.rank
        hit = self._indexes.get("form")
        if hit is not None:
            used, form = hit
            if used is rank:
                return form
            if len(used) < len(rank):
                key = np.empty(len(used), np.int64)
                key[used] = rank[:len(used)]
                form = form.on_keys(key)
        else:
            form = K.IntervalForm.build(rank[self._codes], self._starts, self._ends,
                                        is_sorted=True if self._sorted else None)
        self._indexes["form"] = (rank, form)
        return form

    def _used_codes(self) -> np.ndarray:
        """Codes of the chromosomes the rows use, ascending (kept)."""
        used = self._indexes.get("used")
        if used is None:
            used = (np.flatnonzero(np.bincount(self._codes, minlength=len(self._assembly.names)))
                    if len(self._codes) else np.zeros(0, np.intp))
            self._indexes["used"] = used
        return used

    def _used_names(self) -> list:
        """Names of the chromosomes the rows use, in code order."""
        names = self._assembly.names
        return [names[c] for c in self._used_codes().tolist()]

    def _known_names(self) -> list:
        """The names another table's or a region's chromosomes are checked against: those the rows
        use, and those with a size in the Assembly."""
        known = dict.fromkeys(self._used_names())
        known.update(dict.fromkeys(self._assembly._sizes))
        return list(known)

    def _check(self, o) -> "Loci":
        """Another table on this Assembly, for a two-table operation.

        Runs the naming check (another naming style raises before any name is added; rows on names
        outside a sized Assembly give one warning), adds the other Assembly's names to this one, and
        returns the other table re-coded: a twin that shares its arrays and what it keeps for interval
        work, kept on the other table for the next call."""
        if not isinstance(o, Loci):
            raise TypeError(f"expected a Loci, not {type(o).__name__}; build one with {_BUILD}")
        a = self._assembly
        _same_assembly(a, o._assembly)
        if o._assembly is a:
            return o
        o_names = o._assembly.names
        used = o._used_codes()
        if len(used):
            lacking = _check_names([o_names[c] for c in used.tolist()], self._known_names())
            if lacking and a._sizes:
                rows = int(np.isin(o._codes, [o._assembly.code[n] for n in lacking]).sum())
                warnings.warn(f"{rows} row{'s' if rows != 1 else ''} of the other table on chromosomes "
                              f"without a size in this table's Assembly ({_some(lacking)}): they match "
                              f"nothing", UserWarning, stacklevel=3)
        hit = o._indexes.get("twin")
        if hit is not None and hit[0] is a:
            twin, coded = hit[1], hit[2]
            for name in o_names[coded:]:                 # names the other Assembly has gained since
                a._add(name)
            if coded != len(o_names):
                o._indexes["twin"] = (a, twin, len(o_names))
            twin._cols = o._cols
            return twin
        lut = np.fromiter((a._add(name) for name in o_names), np.int32, len(o_names))
        twin = Loci._new(a, own(lut[o._codes]) if len(o._codes) else o._codes, o._starts, o._ends,
                         o._strands, o._cols, is_sorted=o._sorted)
        form = o._form()                                 # same rows: only the chromosome keys change
        rank, o_rank = a.rank, o._assembly.rank
        key = np.empty(len(o_rank), np.int64)
        key[o_rank] = rank[lut]
        twin._indexes["form"] = (rank, form.on_keys(key))
        o._indexes["twin"] = (a, twin, len(o_names))
        return twin

    def _region(self, x) -> Locus:
        """One region given as a string or a Locus (a row of another table included)."""
        if isinstance(x, (str, Locus)) or (not isinstance(x, (tuple, list)) and isinstance(
                getattr(x, "chrom", None), str) and hasattr(x, "start") and hasattr(x, "end")):
            return Locus.parse(x)
        raise TypeError(f"expected a Loci, a region string ('chr1:1,000-2,000') or a Locus, not "
                        f"{type(x).__name__}: build Locus(chrom, start, end) for one region, or a table "
                        f"with {_BUILD}")

    def _rows_in(self, chrom: str, start: int, end: int, mode: str = "any", fraction=None) -> np.ndarray:
        """Rows overlapping ``[start, end)`` on ``chrom`` under ``mode``, ascending (kept layers)."""
        a = self._assembly
        code = a.code.get(chrom)
        if code is None:                                 # not added to the Assembly; another style raises
            _check_names([chrom], self._known_names())
            return np.zeros(0, np.int64)
        form, rank = self._form(), int(a.rank[code])
        if mode == "center":                             # one base lower catches a zero-length row at start
            if end <= start:
                return np.zeros(0, np.int64)
            rows = form.window(rank, start - 1, end)
            c = (self._starts[rows] + self._ends[rows]) // 2
            return rows[(c >= start) & (c < end)]
        rows = form.window(rank, start, end)
        if mode == "fraction" and len(rows):
            s, e = self._starts[rows], self._ends[rows]
            rows = rows[_covers(np.minimum(e, end) - np.maximum(s, start), e - s, fraction)]
        return rows

    # ── overlaps ──────────────────────────────────────────────────────────
    def overlap_rows(self, region, *, mode: str = "any", min_fraction: Optional[float] = None) -> np.ndarray:
        """Row numbers overlapping one region (a region string or a Locus), ascending."""
        fraction = _mode(mode, min_fraction)
        if isinstance(region, Loci):
            raise TypeError("overlap_rows takes one region (a string or a Locus); for a table use "
                            "overlap_pairs(x) or np.flatnonzero(overlap_any(x))")
        loc = self._region(region)
        return self._rows_in(loc.chrom, loc.start, loc.end, mode, fraction)

    def overlap_any(self, x, *, mode: str = "any", min_fraction: Optional[float] = None) -> np.ndarray:
        """Boolean mask: the row overlaps ``x`` (a Loci, a region string or a Locus) under ``mode``:
        ``"any"`` shares a base, ``"center"`` has its centre inside, ``"fraction"`` has at least
        ``min_fraction`` of its length covered by one interval of ``x``."""
        fraction = _mode(mode, min_fraction)
        n = len(self._starts)
        if not isinstance(x, Loci):
            loc = self._region(x)
            mask = np.zeros(n, bool)
            mask[self._rows_in(loc.chrom, loc.start, loc.end, mode, fraction)] = True
            return mask
        o = self._check(x)
        if mode == "any":
            return self._form().any(o._form())
        if mode == "center":
            if n == 0 or len(o) == 0:
                return np.zeros(n, bool)
            point = self._assembly.rank[self._codes] << K.STRIDE_BITS
            point += (self._starts + self._ends) // 2
            return o._form().contains(point)
        mask = np.zeros(n, bool)
        i, j = self._form().pairs(o._form())
        if len(i):
            s, e = self._starts[i], self._ends[i]
            mask[i[_covers(np.minimum(e, o._ends[j]) - np.maximum(s, o._starts[j]), e - s, fraction)]] = True
        return mask

    def overlaps(self, x, *, mode: str = "any", min_fraction: Optional[float] = None) -> "Loci":
        """Rows that overlap ``x`` (``A & B``, bedtools intersect -u), kept whole."""
        return self._take_rows(self.overlap_any(x, mode=mode, min_fraction=min_fraction), self._sorted)

    def difference(self, x, *, mode: str = "any", min_fraction: Optional[float] = None) -> "Loci":
        """Rows that do not overlap ``x`` (``A - B``, bedtools intersect -v). To cut out only the
        overlapped bases, use :meth:`subtract`."""
        return self._take_rows(~self.overlap_any(x, mode=mode, min_fraction=min_fraction), self._sorted)

    def __and__(self, x) -> "Loci":
        """``A & x``: the rows that meet ``x``, kept whole with their columns. ``x`` is a Loci, a
        region string or a Locus (overlap), a Genes (the promoter of each gene, where a join places
        gene records), a Pairs (either anchor), a join (the rows it reaches: ``a & (p @ loops)`` is
        the rows of ``a`` at the other end of the loops of ``p``) or a ``gb.Block`` (its positions)."""
        return self._take_rows(self._meets(x), self._sorted)

    def __sub__(self, x) -> "Loci":
        """``A - x``: the rows that meet nothing of ``x``, with the right-hand kinds of ``A & x``."""
        return self._take_rows(~self._meets(x), self._sorted)

    def _meets(self, x) -> np.ndarray:
        if isinstance(x, (Loci, str)):
            return self.overlap_any(x)
        from ._ops import meets
        return meets(self, x)

    def overlap_pairs(self, other: "Loci"):
        """(rows of self, rows of other) for every overlapping pair, sorted."""
        o = self._check(other)
        return self._form().pairs(o._form())

    def count_overlaps(self, o: "Loci") -> np.ndarray:
        """Number of intervals of ``o`` overlapping each row (bedtools intersect -c)."""
        o = self._check(o)
        return self._form().count(o._form())

    def coverage(self, o: "Loci") -> np.ndarray:
        """Bases of each row covered by ``o``, overlapping intervals of ``o`` counted once (bedtools
        coverage's covered-bases column; divide by :attr:`lengths` for the fraction)."""
        o = self._check(o)
        return K.covered_bases(self._codes, self._starts, self._ends, o._codes, o._starts, o._ends)

    def subtract(self, o: "Loci") -> "Loci":
        """The parts of each row that ``o`` does not cover (bedtools subtract): a row cut by ``o``
        becomes one row per surviving piece, keeping its strand and columns; a row ``o`` covers
        entirely disappears. ``cols['source_row']`` says which row each piece came from."""
        o = self._check(o)
        row, s, e = K.subtract(self._codes, self._starts, self._ends, o._codes, o._starts, o._ends)
        keep = e > s
        if not keep.all():                               # zero-length rows cover no base
            row, s, e = row[keep], s[keep], e[keep]
        codes, strands = self._codes[row], self._strands[row]
        hit = _repeated(codes, s, e, strands)
        if hit is not None:
            a, b = hit
            raise ValueError(
                f"subtract: rows {int(row[a])} and {int(row[b])} overlap and both leave the piece "
                f"{self._assembly.names[codes[b]]}:{int(s[b])}-{int(e[b])}({STRANDS[strands[b]]}); a Loci holds "
                f"each interval once: merge() first")
        cols = {k: own(v[row]) for k, v in self._cols.items() if k != "source_row"}
        cols["source_row"] = own(row.astype(np.int64, copy=False))
        return Loci._new(self._assembly, own(codes), own(s), own(e), own(strands), cols)

    def complement(self, chrom_sizes=None) -> "Loci":
        """The genome not covered by any row (bedtools complement), one row per gap.

        ``chrom_sizes`` (a ``{chrom: length}`` dict, a .chrom.sizes path, or anything
        :meth:`Assembly.from_sizes` takes) defaults to the Assembly's sizes; chromosomes without a size
        are left out, chromosomes with a size and no row come back whole."""
        known = read_sizes(chrom_sizes) if chrom_sizes is not None else self._assembly.sizes
        if not known:
            raise ValueError("complement needs chromosome sizes: pass chrom_sizes= or use an Assembly with sizes")
        a = self._assembly
        lacking = _check_names([a.names[c] for c in self._used_codes().tolist()], known)
        if lacking:
            rows = int(np.isin(self._codes, [a.code[n] for n in lacking]).sum())
            warnings.warn(f"{rows} row{'s' if rows != 1 else ''} on chromosomes without a size "
                          f"({_some(lacking)}): left out of the complement", UserWarning, stacklevel=2)
        for name in known:
            a._add(name)
        lens = np.full(len(a.names), -1, np.int64)
        for name, v in known.items():
            lens[a.code[name]] = int(v)
        c, s, e = K.complement(self._codes, self._starts, self._ends, lens)
        # (code, start) order -> genome order: a stable reorder of whole chromosomes, no re-sort of the gaps
        o = np.argsort(a.rank[c], kind="stable") if len(c) else np.zeros(0, np.int64)
        return Loci._new(a, own(c[o].astype(np.int32)), own(s[o]), own(e[o]),
                         own(np.zeros(len(o), np.int8)), is_sorted=True)

    def __add__(self, other: "Loci") -> "Loci":
        """``A + B``, concatenation: every row of ``A``, then every row of ``B``. An interval both
        hold (the same chromosome, start, end and strand) is kept once, as the row of ``A``, since a
        Loci never repeats an interval. The columns of both are kept: a column one side lacks is
        NaN there (integers and booleans become float, text object)."""
        from ._ops import stacked
        o = self._check(other)
        cols = stacked(self._cols, len(self), o._cols, len(o))
        codes = np.concatenate([self._codes, o._codes])
        starts, ends = np.concatenate([self._starts, o._starts]), np.concatenate([self._ends, o._ends])
        strands = np.concatenate([self._strands, o._strands])
        a = self._assembly
        form = K.IntervalForm.build(a.rank[codes], starts, ends)
        rep = _repeats(form, strands)
        if rep is not None:
            keep = np.ones(len(codes), bool)
            keep[rep] = False
            codes, starts, ends, strands = codes[keep], starts[keep], ends[keep], strands[keep]
            cols = {k: v[keep] for k, v in cols.items()}
        out = Loci._new(a, own(codes), own(starts), own(ends), own(strands),
                        {k: own(v) for k, v in cols.items()})
        if rep is None:
            out._indexes["form"] = (a.rank, form)
        return out

    def __or__(self, other) -> "Loci":
        """``A | x``, union: the rows of ``A``, then the rows of ``x`` that overlap no row of ``A``
        (``A + (x - A)``), each site once. The columns of both are kept as :meth:`__add__` keeps
        them. ``x`` takes the right-hand kinds of ``A & x``, as the intervals they stand at."""
        from ._ops import as_loci
        o = self._check(as_loci(other))
        return self + o._take_rows(~o._form().any(self._form()), o._sorted)

    union = __or__

    def __xor__(self, other) -> "Loci":
        """``A ^ x``: the rows of ``A`` that overlap no row of ``x``, then the rows of ``x`` that
        overlap no row of ``A``, with the columns of both."""
        from ._ops import as_loci
        o = self._check(as_loci(other))
        return self._take_rows(~self._form().any(o._form()), self._sorted) + \
            o._take_rows(~o._form().any(self._form()), o._sorted)

    def __matmul__(self, other):
        """``A @ x``: the join of the rows of ``A`` with ``x``, as a :class:`~genomeblocks.Chain`.
        ``A @ B`` pairs overlapping rows, ``A @ loops`` reads to the other ends of the loops, and
        ``A @ loops @ B`` pairs the rows of ``A`` and ``B`` that a loop joins (both orientations of a
        loop). A Genes stands at its promoters and a ``gb.Block`` at its positions. Its steps
        are labelled ``loci``, ``loci_2``, ... (see :meth:`Chain.collect`)."""
        from ._ops import join
        return join(self, other)

    # ── columns and measures ──────────────────────────────────────────────
    def where(self, expr=None, **equals) -> "Loci":
        """The rows for which ``expr`` holds, with their columns: an expression over the columns
        (``"signalValue > 10 and chrom == 'chr8'"``, ``length`` included), or a boolean mask of one
        value per row. ``column=value`` keywords test equality, and a list or array value means
        "is in": ``where(gene_name=["KLK3", "KLK2"])``."""
        from ._ops import where_mask
        names = ["chrom", "start", "end", "strand", "length"] + list(self._cols)
        keep = where_mask("the table", len(self), names, self._column_of, expr, equals)
        return self._take_rows(keep, self._sorted)

    def _column_of(self, name: str) -> np.ndarray:
        return self.lengths if name == "length" else self[name]

    def measure(self, handle, *, stat: Optional[str] = None, r: Optional[int] = None, missing: Optional[float] = None,
                workers: Optional[int] = None, verbose: bool = True) -> np.ndarray:
        """The signal of every row, as a new numpy array: ``L["h3k27ac"] = L.measure(signal)``.
        ``handle`` is a ``gb.Signal`` or a bigWig path (a list of them is averaged). Each option
        is the value given here, else the one the handle states, else the default; the bigWig is
        read in parallel. :func:`~genomeblocks.handles.read_signal` gives the rules. Nothing is kept."""
        from .handles import read_signal
        return read_signal(self, handle, stat=stat, r=r, missing=missing, workers=workers, verbose=verbose)

    def profile(self, handle, *, bins: int, stat: Optional[str] = None, r: Optional[int] = None,
                missing: Optional[float] = None, workers: Optional[int] = None, verbose: bool = True) -> np.ndarray:
        """The signal of every row in ``bins`` bins, as a new array of (rows, bins), a ``-`` row
        read 5' to 3': ``L.profile(signal, r=2000, bins=100)``. The options are those of
        :meth:`measure`, and :func:`~genomeblocks.handles.read_signal` gives the rules. Nothing is kept."""
        from .handles import read_signal
        return read_signal(self, handle, bins=bins, stat=stat, r=r, missing=missing, workers=workers,
                           verbose=verbose)

    def scan(self, motifs, *, fasta, **options):
        """The motif hits inside every row (or with ``r`` inside the window of ``r`` bases on each
        side of its midpoint), as records standing at their sites: ``L.scan("hocomoco.meme", fasta="hg38.fa")``.
        ``motifs`` is a MEME or JASPAR file or a motif library. See :func:`genomeblocks.motifs.scan`
        for the options and what comes back. Needs the optional package MOODS."""
        from .motifs import scan
        return scan(self, motifs, fasta=fasta, **options)

    def enrich(self, collection, **options):
        """Which sets of a collection of interval sets (thousands of public peak sets, say) overlap
        these rows more than expected: one row per set with its overlap, odds ratio, p and score,
        best first. ``L.enrich(gb.enrich.Collection.load(path))``. See :func:`genomeblocks.enrich.enrich`."""
        from .enrich import enrich
        return enrich(self, collection, **options)

    def sample(self, n: int, seed=None) -> "Loci":
        """``n`` rows drawn at random without replacement, in table order, with their columns.
        ``seed`` makes the draw repeatable (``numpy.random.default_rng(seed)``)."""
        n = operator.index(n)
        if not 0 <= n <= len(self):
            raise ValueError(f"sample(n): n is between 0 and the {len(self):,} rows of the table, got {n}")
        rows = np.sort(np.random.default_rng(seed).choice(len(self), n, replace=False))
        return self._take_rows(rows, self._sorted)

    def top(self, n: int, by) -> "Loci":
        """The ``n`` rows with the highest ``by``, highest first, with their columns: ``by`` is a
        number column (``"signalValue"``, ``"length"``) or an array of one number per row. NaN is
        never on top; ties keep table order."""
        from ._ops import top_rows
        return self._take_rows(top_rows(n, self._column_of(by) if isinstance(by, str) else by, len(self)))

    def indicator(self, column: str, levels=None):
        """``(M, levels)``: the rows grouped by the values of ``column`` as a scipy ``csr_array`` of
        one row per row and one column per level, 1 where the row holds it, and the levels in column
        order. The levels are the distinct values, sorted, or exactly ``levels`` in that order when
        given: a level no row holds is a column of zeros, so two subsets share one column order, and
        a value ``levels`` does not list raises ``ValueError``. A missing value is in no column.
        ``(cre @ L).array() @ M`` sums per group."""
        from ._ops import indicator
        return indicator(self._column_of(column), column, levels)

    def shuffle(self, seed=None, *, chroms=None) -> "Loci":
        """The same number of intervals, with the same lengths, strands and columns (row ``i`` is
        the shuffled row ``i``), at uniformly random positions of the assembly: every place an
        interval fits inside a chromosome is equally likely. It needs the chromosome sizes of the
        Assembly (``Assembly.from_sizes``, ``Assembly.from_fasta``); ``chroms`` keeps to those
        chromosomes. ``seed`` makes it repeatable. No two rows land on one interval."""
        a = self._assembly
        sizes = dict(a._sizes)
        if chroms is not None:
            chroms = [chroms] if isinstance(chroms, str) else list(chroms)
            lack = [c for c in chroms if c not in sizes]
            if lack:
                raise ValueError(f"shuffle(chroms=...): {_some(lack)} has no size in the Assembly")
            sizes = {c: sizes[c] for c in chroms}
        if not sizes:
            raise ValueError("shuffle places the intervals at random positions of the assembly and needs its "
                             "chromosome sizes; this table's Assembly holds none. Read the table with "
                             "assembly=gb.Assembly.from_sizes(...) (or Assembly.from_fasta)")
        size = np.fromiter(sizes.values(), np.int64, len(sizes))
        code = np.fromiter((a.code[c] for c in sizes), np.int32, len(sizes))
        offset = np.concatenate([[0], np.cumsum(size)])
        lengths = self.lengths
        n = len(self)
        if n and int(lengths.max()) > int(size.max()):
            raise ValueError(f"shuffle: an interval of {int(lengths.max()):,} bases fits on no chromosome "
                             f"(the largest has {int(size.max()):,})")
        rng = np.random.default_rng(seed)
        on, starts = np.zeros(n, np.int64), np.zeros(n, np.int64)
        todo = np.arange(n)
        for _ in range(1000):
            while len(todo):                             # a start anywhere, kept when the interval fits there
                g = rng.integers(0, int(offset[-1]), len(todo))
                c = np.searchsorted(offset, g, side="right") - 1
                s = g - offset[c]
                fits = s + lengths[todo] <= size[c]
                on[todo[fits]], starts[todo[fits]] = c[fits], s[fits]
                todo = todo[~fits]
            codes = code[on]
            todo = _repeats(K.IntervalForm.build(a.rank[codes], starts, starts + lengths), self._strands)
            if todo is None:                             # one interval, one row
                ends = starts + lengths
                return Loci._new(a, own(codes), own(starts), own(ends), self._strands, Props(self._cols))
        raise ValueError("shuffle: the intervals do not find distinct places on the chromosomes given")

    def attach(self, table, on: str) -> "Loci":
        """A new table with the columns of ``table`` (a pandas DataFrame, a ``gb.Table`` or a dict
        of arrays) matched to the rows on the key column ``on``, which both hold. A row whose key
        the table lacks gets NaN; a key the table holds twice raises. A column the table already
        has raises: drop or rename it in ``table``."""
        from ._ops import attach_columns
        if on not in self.columns:
            raise ValueError(f"attach(on={on!r}): the table has no column {on!r}; it has {_some(self.columns, 99)}")
        out = self.copy()
        for k, v in attach_columns(self[on], table, on, self.columns).items():
            out._cols[k] = v
        return out

    # ── new coordinates ───────────────────────────────────────────────────
    def _sizes_per_row(self):
        """Chromosome size per row (-1 where the Assembly holds none); None when it holds no size."""
        a = self._assembly
        if not a._sizes:
            return None
        lim = np.full(len(a.names), -1, np.int64)
        for name, v in a._sizes.items():
            lim[a.code[name]] = v
        return lim[self._codes]

    def _moved(self, what, starts, ends, check: bool) -> "Loci":
        """A table with these coordinates and this table's codes, strands and columns (shared)."""
        _check_coordinates(self._assembly, self._codes, starts, ends)
        if check:
            hit = _repeated(self._codes, starts, ends, self._strands)
            if hit is not None:
                a, b = hit
                raise ValueError(
                    f"{what}: rows {a} and {b} would both become {self._assembly.names[self._codes[b]]}:"
                    f"{int(starts[b])}-{int(ends[b])}({STRANDS[self._strands[b]]}); a Loci holds each "
                    f"interval once: merge() first")
        return Loci._new(self._assembly, self._codes, own(starts), own(ends), self._strands,
                         Props(self._cols))

    def slop(self, n: int) -> "Loci":
        """Every interval widened by ``n`` bp on each side, clipped at 0 and at the chromosome size
        where the Assembly holds one."""
        n = operator.index(n)
        s, e = self._starts - n, self._ends + n
        clipped = bool(len(s)) and int(s.min()) < 0
        if clipped:
            np.maximum(s, 0, out=s)
        size = self._sizes_per_row()
        if size is not None:
            over = (size >= 0) & (e > size)
            if over.any():
                e[over] = size[over]
                clipped = True
        return self._moved("slop", s, e, clipped)

    def resize(self, width: int) -> "Loci":
        """Fixed-width windows around the centres: ``start = center - width // 2``,
        ``end = start + width``, clipped as :meth:`slop` clips."""
        width = operator.index(width)
        s = (self._starts + self._ends) // 2
        s -= width // 2
        e = s + width
        np.maximum(s, 0, out=s)
        size = self._sizes_per_row()
        if size is not None:
            over = (size >= 0) & (e > size)
            e[over] = size[over]
        return self._moved("resize", s, e, True)

    def sort(self) -> "Loci":
        """Order along the genome: natural chromosome order (chr1, chr2, ..., chr10), start, end, strand."""
        n = len(self._starts)
        f = self._form()
        order = np.arange(n) if f.order is None else f.order.copy()
        pos, group = _tie_groups(f.gs, f.ge)
        if pos is not None:                              # rows on one interval: by strand, then row
            rows = order[pos]
            order[pos] = rows[np.lexsort((rows, self._strands[rows], group))]
        out = self._take_rows(order, True)
        out.filename = self.filename
        out._indexes["form"] = (self._assembly.rank, f.in_start_order())
        return out

    def merge(self) -> "Loci":
        """bedtools merge: overlapping or book-ended rows fuse (strand of the first)."""
        a = self._assembly
        gs, ge, row = self._form().merged()
        rank = gs >> K.STRIDE_BITS
        base = rank << K.STRIDE_BITS
        code = np.empty(len(a.names), np.int32)
        code[a.rank] = np.arange(len(a.names), dtype=np.int32)
        out = Loci._new(a, own(code[rank]), own(gs - base), own(ge - base),
                        own(self._strands[row]), is_sorted=True)
        out._indexes["form"] = (a.rank, K.IntervalForm(len(gs), None, own(gs), own(ge), False))
        return out

    def nearest(self, other: "Loci"):
        """(row in ``other``, distance) of the nearest interval of ``other`` for every row.

        Overlaps are 0 apart; otherwise the gap in bases (book-ended = 0). Rows with nothing on
        their chromosome get (-1, -1)."""
        o = self._check(other)
        return self._form().nearest(o._form())

    def liftover(self, chain_file: str, *, assembly=None, min_match: float = 0.95, verbose: bool = True) -> "Loci":
        """Lift to another assembly with a UCSC chain file (pyliftover): the rows that lift, with
        all their columns, on the target assembly.

        Each end that falls in a chain gap walks inward by up to ``1 - min_match`` of the length
        before giving up (UCSC's base-fraction rule). Rows that do not lift are dropped;
        ``cols['source_row']`` says which row each came from (it replaces a ``source_row`` the
        table had). The result is on a new Assembly holding the target chromosome sizes of the
        chain file, labelled ``assembly`` (a name such as ``"hg38"``), else the target of a file
        named ``<from>To<To>.over.chain[.gz]`` (``hg19ToHg38.over.chain.gz``: ``"hg38"``), else
        unlabelled. ``assembly`` may also be an Assembly, which the rows are then put on."""
        from .interop import liftover
        return liftover(self, chain_file, assembly=assembly, min_match=min_match, verbose=verbose)

    def rename_chroms(self, mapping) -> "Loci":
        """The same rows on a new Assembly whose names are this Assembly's with ``mapping`` applied
        (old name -> new name): the fix for a naming-style error."""
        mapping = dict(mapping)
        for k, v in mapping.items():
            if not isinstance(k, str) or not isinstance(v, str):
                raise TypeError(f"rename_chroms maps names to names (str -> str), got {k!r}: {v!r}")
        a = self._assembly
        names, taken = [], {}
        for old in a.names:
            new = mapping.get(old, old)
            if new in taken:
                raise ValueError(f"rename_chroms would give {taken[new]!r} and {old!r} one name, {new!r}: "
                                 f"two chromosomes cannot share a code")
            taken[new] = old
            names.append(new)
        renamed = Assembly(names, sizes={mapping.get(k, k): v for k, v in a._sizes.items()}, name=a.name)
        return Loci._new(renamed, self._codes, self._starts, self._ends, self._strands, Props(self._cols))

    # ── sequences ─────────────────────────────────────────────────────────
    def sequences(self, fasta, r: Optional[int] = None, *, strand: bool = False, upper: bool = False) -> list:
        """Sequence of every row (or of ``center ± r``) from a FASTA path or a ``{chrom: str}`` dict.
        Windows are clipped to the chromosome (so they can come back shorter); ``strand=True``
        reverse-complements '-' rows."""
        from .interop import sequences
        return sequences(self, fasta, r=r, strand=strand, upper=upper)

    def gc(self, fasta, r: Optional[int] = None) -> np.ndarray:
        """(G + C) / called bases of every row (or of ``center ± r``); NaN when no base is called."""
        from .interop import gc
        return gc(self, fasta, r=r)

    def to_fasta(self, path: str, fasta, r: Optional[int] = None, *, strand: bool = False, **kw) -> str:
        """Write the rows' sequences as FASTA (headers are uids)."""
        from .interop import write_fasta
        return write_fasta(self, path, fasta, r=r, strand=strand, **kw)

    # ── export ────────────────────────────────────────────────────────────
    def to_pandas(self, uid: bool = False):
        """pandas DataFrame: chrom (categorical, genome order), start, end, strand, then the extra
        columns: bioframe's column names."""
        from .interop import loci_to_pandas
        return loci_to_pandas(self, uid=uid)

    def to_arrow(self):
        from .interop import loci_to_arrow
        return loci_to_arrow(self)

    def to_records(self) -> list:
        """``(chrom, start, end, strand)`` tuples."""
        return list(zip(self.chroms.tolist(), self._starts.tolist(), self._ends.tolist(),
                        STRANDS[self._strands].tolist()))

    def to_bed(self, path: Optional[str] = None, *, name: Optional[str] = None,
               score: Optional[str] = None):
        """BED6 text (written to ``path`` when given): name = ``cols[name]`` or the uid."""
        nm = self._cols[name] if name else self.uid
        sc = self._cols[score] if score else np.zeros(len(self), int)
        lines = "\n".join(f"{c}\t{s}\t{e}\t{u}\t{v}\t{d}" for c, s, e, u, v, d in
                          zip(self.chroms, self._starts.tolist(), self._ends.tolist(), nm, sc,
                              STRANDS[self._strands]))
        if path is None:
            return lines
        with open(path, "w") as f:
            f.write(lines + ("\n" if lines else ""))
        return path

    def save(self, path: str):
        """Parquet (needs pyarrow); :meth:`load` reads it back on any Assembly."""
        import pyarrow.parquet as pq
        pq.write_table(self.to_arrow(), path)

    # ── display ───────────────────────────────────────────────────────────
    def __repr__(self):
        nch = len(np.unique(self._codes)) if len(self) else 0
        extra = f", cols=[{', '.join(self._cols)}]" if self._cols else ""
        return f"Loci(n={len(self):,}, chroms={nch}{', sorted' if self._sorted else ''}{extra})"

    def _repr_html_(self):
        from ._display import table_html
        rows = list(range(min(5, len(self))))
        if len(self) > 10:
            rows += list(range(len(self) - 3, len(self)))
        body = [[str(i), self._assembly.names[self._codes[i]], f"{self._starts[i]:,}", f"{self._ends[i]:,}",
                 STRANDS[self._strands[i]]] + [str(v[i]) for v in self._cols.values()] for i in rows]
        head = ["row", "chrom", "start", "end", "strand"] + list(self._cols)
        nch = len(np.unique(self._codes)) if len(self) else 0
        mb = sum(a.nbytes for a in (self._codes, self._starts, self._ends, self._strands)) / 1e6
        return table_html(f"Loci · {len(self):,} rows · {nch} chromosomes · {mb:.1f} MB",
                          head, body, gap_after=4 if len(self) > 10 else None)


_CORE = {"chrom": lambda L: L.chroms, "start": lambda L: L._starts, "end": lambda L: L._ends,
         "strand": lambda L: L.strand}


# ── checks shared by the constructors and the transforms ─────────────────────

def _columns(cols, n: int) -> Props:
    """Extra columns as a new ``Props`` (a read-only array is shared, any other value copied once and
    frozen); a core name as key or a column of the wrong length raises."""
    cols = dict(cols) if cols else {}
    for k in cols:
        if k in _CORE_NAMES:
            raise ValueError(f"cols key {k!r} is a core column of the table (chrom, start, end, strand): "
                             f"give the extra column another name")
    props = Props(cols)
    for k, v in props.items():
        if v.ndim == 0 or len(v) != n:
            raise ValueError(f"column {k!r} has {len(v) if v.ndim else 1} values for {n} rows")
    return props


def _check_coordinates(assembly, codes, starts, ends):
    """``start >= 0`` and ``start <= end`` on every row, or ``ValueError`` naming the count and the first row."""
    if not len(starts) or (int(starts.min()) >= 0 and not (ends < starts).any()):
        return
    bad = np.flatnonzero((ends < starts) | (starts < 0))
    i = int(bad[0])
    code, names = int(codes[i]), assembly.names
    chrom = names[code] if 0 <= code < len(names) else f"<code {code}>"
    raise ValueError(f"{len(bad)} row{'s' if len(bad) != 1 else ''} with end < start or start < 0; the first "
                     f"is row {i}: {chrom}:{int(starts[i])}-{int(ends[i])}")


def _tie_groups(gs, ge):
    """Positions (ascending) that share their axis start and end with a neighbour, and a group
    number per such position; ``(None, None)`` when no two rows share an interval."""
    if len(gs) < 2:
        return None, None
    same = gs[1:] == gs[:-1]
    same &= ge[1:] == ge[:-1]
    tie = np.flatnonzero(same)
    if not len(tie):
        return None, None
    slots = np.zeros(len(gs), bool)
    slots[tie] = True
    slots[tie + 1] = True
    pos = np.flatnonzero(slots)
    first = np.ones(len(pos), bool)                      # a position opens a group unless it ties with the one before
    later = pos > 0
    first[later] = ~same[pos[later] - 1]
    return pos, np.cumsum(first)


def _repeats(form: K.IntervalForm, strands):
    """Rows that repeat an earlier row's interval and strand, ascending; None when every row is distinct."""
    pos, group = _tie_groups(form.gs, form.ge)
    if pos is None:
        return None
    rows = pos if form.order is None else form.order[pos]
    strand = strands[rows]
    o = np.lexsort((rows, strand, group))
    rows, strand, group = rows[o], strand[o], group[o]
    again = (group[1:] == group[:-1]) & (strand[1:] == strand[:-1])
    if not again.any():
        return None
    return np.sort(rows[1:][again])


def _repeated(key, starts, ends, strands):
    """``(earlier row, later row)`` of the first row that repeats an earlier ``(key, start, end,
    strand)``; None when the rows are distinct."""
    if len(starts) < 2:
        return None
    rep = _repeats(K.IntervalForm.build(key, starts, ends), strands)
    if rep is None:
        return None
    b = int(rep[0])
    same = (key == key[b]) & (starts == starts[b]) & (ends == ends[b]) & (strands == strands[b])
    return int(np.flatnonzero(same)[0]), b


def _first_repeat(rows, n: int):
    """The first row number that appears a second time in ``rows`` (None when all are distinct)."""
    k = len(rows)
    if k < 2:
        return None
    if k * 16 >= n:
        if int(np.bincount(rows, minlength=n).max()) <= 1:
            return None
    else:
        s = np.sort(rows)
        if not (s[1:] == s[:-1]).any():
            return None
    seen = np.ones(k, bool)
    seen[np.unique(rows, return_index=True)[1]] = False
    return int(rows[np.flatnonzero(seen)[0]])


def _ties_in_strand_order(gs, ge, strands) -> bool:
    """Rows in start order: are the rows that share an interval in strand order too?"""
    same = gs[1:] == gs[:-1]
    same &= ge[1:] == ge[:-1]
    tie = np.flatnonzero(same)
    return not len(tie) or bool((strands[tie + 1] >= strands[tie]).all())


def _key_sorted(gs, ends, strands) -> bool:
    """Rows non-decreasing in (axis start, end, strand)."""
    step = np.diff(gs)
    if step.min() < 0:
        return False
    tie = np.flatnonzero(step == 0)
    if not len(tie):
        return True
    e0, e1 = ends[tie], ends[tie + 1]
    if (e1 < e0).any():
        return False
    tie = tie[e1 == e0]
    return bool((strands[tie + 1] >= strands[tie]).all())


def _mode(mode, min_fraction):
    """Validate an overlap rule; returns the fraction for ``mode='fraction'``, else None."""
    if mode not in _MODES:
        raise ValueError(f"mode is 'any', 'center' or 'fraction', not {mode!r}")
    if mode == "fraction":
        if min_fraction is None or not 0 < min_fraction <= 1:
            raise ValueError(f"mode='fraction' needs min_fraction in (0, 1], got {min_fraction!r}")
        return float(min_fraction)
    if min_fraction is not None:
        raise ValueError(f"min_fraction goes with mode='fraction', not with mode={mode!r}")
    return None


def _covers(overlap, length, fraction) -> np.ndarray:
    """overlap / length >= fraction per pair; a zero-length row has no base to cover (False)."""
    with np.errstate(divide="ignore", invalid="ignore"):
        ok = overlap / length >= fraction
    ok &= length > 0
    return ok


def _some(names, k: int = 3) -> str:
    return ", ".join(map(str, names[:k])) + (", …" if len(names) > k else "")


def _same_assembly(a, b) -> None:
    """Refuse to combine two assemblies whose labels differ (``Assembly(name="hg19")`` and
    ``"hg38"``); an assembly without a label combines with any."""
    x, y = getattr(a, "name", None), getattr(b, "name", None)
    if a is not b and x is not None and y is not None and str(x) != str(y):
        raise ValueError(f"the two objects are on different assemblies, {x!r} and {y!r}: coordinates of one "
                         f"genome build do not compare with those of another (lift one over first, "
                         f"Loci.liftover)")


def _need_loci(x, what: str = "loci") -> Loci:
    """``x`` when it is a Loci, else ``TypeError`` naming ``what`` and the constructors."""
    if not isinstance(x, Loci):
        raise TypeError(f"{what} must be a Loci, not {type(x).__name__}; build one with {_BUILD}")
    return x


def _strand_codes(symbols, *, as_text: bool = False, numeric: bool = False) -> np.ndarray:
    """int8 strand codes of a column of symbols: '+' 1, '-' 2, anything else 0.

    ``as_text`` compares the text of each symbol (a frame column: missing values, categories,
    numbers); ``numeric`` also reads '1' / '-1' as '+' / '-' (other libraries' strand columns).
    Symbols held in Arrow are numbered there: the few distinct ones are read, with no Python
    string per row."""
    held = _arrow(symbols)
    if held is not None:
        coded = held.dictionary_encode()
        each = np.append(_strand_codes(coded.dictionary.to_pylist(), as_text=True, numeric=numeric), np.int8(0))
        return each[coded.indices.fill_null(len(each) - 1).to_numpy()]      # a missing symbol is '.'
    v = np.asarray(symbols, dtype=object)
    if as_text or numeric:
        v = v.astype(str)
    plus, minus = v == "+", v == "-"
    if numeric:
        plus |= v == "1"
        minus |= v == "-1"
    out = np.zeros(len(v), np.int8)
    out[plus] = 1
    out[minus] = 2
    return out


def _encode(assembly: Assembly, names, *, stacklevel: int = 3) -> np.ndarray:
    """int32 codes of chromosome names on ``assembly``; unseen names are added.

    When the Assembly already codes names, the incoming ones pass the naming check first: another
    naming style raises before any name is added, and rows on names without a size in an Assembly that
    holds sizes give one ``UserWarning`` with their count."""
    inv, uniq = _factorize(names)
    if not uniq:
        return np.zeros(0, np.int32)
    if assembly.names:
        _check_names(uniq, assembly)
        if assembly._sizes:
            lacking = [k for k, u in enumerate(uniq) if u not in assembly._sizes]
            if lacking:
                rows = int(np.isin(inv, lacking).sum())
                warnings.warn(f"{rows} row{'s' if rows != 1 else ''} on chromosomes without a size in the "
                              f"Assembly ({_some([uniq[k] for k in lacking])})", UserWarning, stacklevel=stacklevel)
    lut = np.fromiter((assembly._add(u) for u in uniq), np.int32, len(uniq))
    return lut[inv]


def _join_uid(chroms, starts, ends, strands):
    if len(starts) == 0:
        return np.zeros(0, object)
    import pandas as pd
    s = (pd.Series(chroms, dtype=object) + ":" + pd.Series(starts).astype(str) + "-"
         + pd.Series(ends).astype(str))
    if strands is not None:
        s = s + "(" + pd.Series(strands, dtype=object) + ")"
    return s.to_numpy(object)


_NARROWPEAK = ["chrom", "start", "end", "name", "score", "strand", "signalValue", "pValue", "qValue", "peak"]
_BEDGRAPH = ["chrom", "start", "end", "value"]
_BED12 = ["chrom", "start", "end", "name", "score", "strand", "thickStart", "thickEnd", "itemRgb",
          "blockCount", "blockSizes", "blockStarts"]


def _col_equal(a, b) -> bool:
    """Same values, NaN counting as equal to NaN (float and object columns)."""
    a, b = np.asarray(a), np.asarray(b)
    if a.shape != b.shape:
        return False
    if a.dtype.kind == "f" and b.dtype.kind == "f":
        return bool(np.array_equal(a, b, equal_nan=True))
    if a.dtype == object or b.dtype == object:
        import pandas as pd
        na, nb = pd.isna(a), pd.isna(b)
        return bool(np.array_equal(na, nb) and np.array_equal(a[~na], b[~nb]))
    return bool(np.array_equal(a, b))


def _bed_names(low: str, ncol: int, fields=()):
    """Column names: narrowPeak / broadPeak for those extensions, and for a 9- or
    10-column file whose columns 7-9 are not BED12's integer thickStart, thickEnd
    and itemRgb (ChIP-Atlas and ENCODE ship peaks as .bed); BED12 otherwise."""
    if low.endswith((".bedgraph", ".bdg")):
        return _BEDGRAPH[:ncol] + [f"col{i + 1}" for i in range(len(_BEDGRAPH), ncol)]
    peak = low.endswith(("narrowpeak", "broadpeak"))
    if not peak and ncol in (9, 10) and len(fields) >= 9 and "," not in fields[8]:
        peak = not all(x.isdigit() for x in fields[6:9])
    base = _NARROWPEAK if peak else _BED12
    names = list(base[:ncol])
    names += [f"col{i + 1}" for i in range(len(names), ncol)]
    return names

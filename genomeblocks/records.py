"""Records: tables of rows that stand at positions (:class:`Block`, :class:`Variants`) and plain
tables without positions (:class:`Table`)."""
from __future__ import annotations

import operator
import os
from collections.abc import Mapping

import numpy as np

from ._props import Props, own
from ._table import TableMixin
from .bedpe import Pairs
from .loci import Loci

_VCF = (".vcf", ".vcf.gz", ".vcf.bgz")
_TABLE = (".tsv", ".txt", ".csv")


def _names(values) -> str:
    return ", ".join(repr(v) for v in values) or "none"


def _is_table(data) -> bool:
    return isinstance(data, Mapping) or (hasattr(data, "columns") and hasattr(data, "to_numpy"))


class Table(Props):
    """Records with no position of their own, as an expression table or a sample sheet: columns
    of equal length, each a read-only numpy array. ``data`` is a dict of columns, a DataFrame or
    another table. A table joins nothing by itself: ``obj.attach(table, on=key)`` brings its
    columns to a positioned object, and ``gb.Block(table, at=...)`` stands its records at positions."""

    __slots__ = ()

    def __init__(self, data):
        if not _is_table(data):
            raise TypeError(f"Table(data): a table of columns (a dict of columns or a DataFrame), "
                            f"not {type(data).__name__}")
        columns = {str(c): np.asarray(data[c]) for c in (data if isinstance(data, Mapping) else data.columns)}
        sizes = {len(v) for v in columns.values()}
        if len(sizes) > 1:
            raise ValueError(f"Table(data): its columns have different lengths ({sorted(sizes)})")
        super().__init__(columns)

    def __reduce__(self):
        return type(self), (dict(self),)

    @classmethod
    def read(cls, path, **options) -> "Table":
        """A ``.tsv``, ``.txt`` or ``.csv`` file (``.gz`` too): ``pandas.read_csv`` with a tab (a
        comma for ``.csv``) as separator unless ``sep=`` says otherwise, and ``options`` passed to it."""
        import pandas as pd
        stem = os.fspath(path).lower().removesuffix(".gz")
        if not stem.endswith(_TABLE):
            raise ValueError(f"Table.read reads .tsv, .txt and .csv (.gz too); {path} is read with "
                             f"{_reader_of(path)}, not Table.read")
        return cls(pd.read_csv(path, **{"sep": "," if stem.endswith(".csv") else "\t", **options}))


def _reader_of(path) -> str:
    """The reader that takes a file, by its extension, as a message names it."""
    stem = os.fspath(path).lower().removesuffix(".gz")
    return ("Genes.read" if stem.endswith((".gtf", ".gff", ".gff3")) else
            "Pairs.read" if stem.endswith(".bedpe") else
            "Variants.read (the alleles) or Loci.read (the sites)" if stem.endswith((".vcf", ".vcf.bgz")) else
            "Table.read" if stem.endswith(_TABLE) else
            "Loci.read")


def _positions(table, columns):
    """``(loci, row of each record)`` from the position columns of a table: each distinct position
    once, in the order met, and for every record the row of its position."""
    import pandas as pd
    columns = [columns] if isinstance(columns, str) else list(columns)
    missing = [c for c in columns if c not in table]
    if len(columns) not in (3, 4) or missing:
        raise ValueError(f"Block(at={tuple(columns)!r}): at names the chrom, start and end columns of the table, "
                         f"and a strand column if it has one" + (f"; it has no column {_names(missing)}" if missing else ""))
    frame = pd.DataFrame({k: table[c] for k, c in zip(("chrom", "start", "end", "strand"), columns)})
    row = frame.groupby(list(frame.columns), sort=False, dropna=False).ngroup().to_numpy(np.int64)
    return Loci.from_frame(frame.drop_duplicates(ignore_index=True)), row


class Block(TableMixin):
    """Records of your own: a table of records, and where they stand.

    A ``Loci`` and a ``Pairs`` are already both. ``Block`` is for several records at one position
    (copy-number segments per patient, motif hits per site). ``data`` is the table of records (a
    DataFrame, a dict of columns or a :class:`Table`) and ``at`` says where they stand::

        gb.Block(calls, at=("chrom", "start", "end"))        # position columns of the table itself
        gb.Block(hits, at=peaks, rows="peak")                # a column of row numbers of ``peaks`` (-1: none)
        gb.Block(scores, at=peaks)                           # one record per row of ``peaks``, in order

    Position columns are read once: ``at`` becomes the ``Loci`` of the distinct positions, in the
    order met, and ``rows`` the row of each record's position.

    A block is a table of its records: ``len``, ``columns``, ``b["col"]``, ``b["col"] = values``,
    ``where``, ``take``, ``head``, ``sample``, ``top``, ``attach``, ``indicator``, ``to_pandas``,
    ``to_polars`` and ``to_arrow``; a subset of a block is a block of the same class, so a kind of
    records of your own is a subclass (:class:`Variants` is one). It meets the other objects where
    its records stand: ``calls & cre`` keeps the records on an element, ``cre & calls`` the
    elements with a record, ``cre @ calls`` joins them, and ``calls.measure(signal)`` reads the
    signal once per position, one value per record. ``calls.dosage`` chooses a number column as
    the weight of a join: ``(cre @ calls.dosage).array()``. ``a + b`` stacks two blocks of one kind.
    """

    __slots__ = ("data", "at", "rows", "_coords")
    __iter__ = None                                         # a table of records, not a sequence of them

    def __init__(self, data, at, *, rows=None):
        if isinstance(at, Pairs):
            raise TypeError("Block(data, at=...): at is where records stand, as a Loci or position columns of the "
                            "table. A Pairs carries its own columns: pairs[name] = values")
        data = data if isinstance(data, Table) else Table(data)
        coords = None
        if isinstance(at, (tuple, list)):                   # position columns of the table itself
            if rows is not None:
                raise TypeError("Block(at=columns) finds the position of each record itself; rows= goes with a Loci")
            coords = tuple(at)
            at, rows = _positions(data, at)
        elif not isinstance(at, Loci):
            raise TypeError(f"Block(data, at=...): at is a Loci or the position columns of the table, not "
                            f"{type(at).__name__}")
        self.data, self.at, self.rows, self._coords = data, at, rows, coords
        self._placed()                                      # the records stand somewhere, or say why not

    def _with(self, data: Table, rows) -> "Block":
        """A block of the same class standing as this one does, with other records."""
        out = object.__new__(type(self))
        out.data, out.at, out.rows, out._coords = data, self.at, rows, self._coords
        return out

    # ── the table of records ─────────────────────────────────────────────
    def __len__(self) -> int:
        return len(next(iter(self.data.values()), ()))

    @property
    def columns(self) -> list:
        return list(self.data)

    def _column_of(self, name: str) -> np.ndarray:
        if name not in self.data:
            raise KeyError(f"{type(self).__name__} has no column {name!r}; it has {_names(self.data)}")
        return self.data[name]

    def __getitem__(self, key):
        """``b["col"]`` a column (numpy); ``b[mask]``, ``b[rows]``, ``b[a:b]`` the records chosen (``take``)."""
        if isinstance(key, str):
            return self._column_of(key)
        return self.take(key)

    def __setitem__(self, key: str, values):
        """``b["vaf"] = values`` adds or replaces a column, one value per record. The columns that
        place the records (``rows=`` and the position columns of ``at=``) are not replaced."""
        if not isinstance(key, str):
            raise TypeError("only columns can be set: block['name'] = values")
        if (isinstance(self.rows, str) and key == self.rows) or key in (self._coords or ()):
            raise KeyError(f"{key!r} places the records; build a new block to move them")
        v = values if isinstance(values, np.ndarray) else np.asarray(values)
        if v.ndim == 0:
            v = np.full(len(self), v.item())
        if len(v) != len(self):
            raise ValueError(f"{len(v)} values for {len(self)} records")
        self.data[key] = v

    def take(self, idx) -> "Block":
        """The records ``idx`` (int array, bool mask, slice or list), as a block of the same class
        standing at the same positions."""
        if isinstance(idx, (int, np.integer, str, tuple)):
            raise TypeError("take: records are an int array, a bool mask, a slice or a list")
        if isinstance(idx, list):
            idx = np.asarray(idx, dtype=bool if idx and isinstance(idx[0], (bool, np.bool_)) else np.int64)
        elif not isinstance(idx, slice):
            idx = np.asarray(idx)
        rows = np.arange(len(self)) if self.rows is None else self.rows   # record i stood at position i: say so
        if not isinstance(rows, str):
            rows = np.asarray(rows)[idx]
        return self._with(Table({k: v[idx] for k, v in self.data.items()}), rows)

    def head(self, n: int = 5) -> "Block":
        return self.take(slice(0, n))

    def tail(self, n: int = 5) -> "Block":
        return self.take(slice(max(len(self) - n, 0), len(self)))

    def where(self, expr=None, **equals) -> "Block":
        """The records for which ``expr`` holds: an expression over the columns, a boolean mask of
        one value per record, and ``column=value`` keywords (a list or array value: "is in")."""
        from ._ops import where_mask
        return self.take(where_mask("the records", len(self), self.columns, self._column_of, expr, equals))

    def sample(self, n: int, seed=None) -> "Block":
        """``n`` records drawn at random without replacement, in table order (``seed``: repeatable)."""
        n = operator.index(n)
        if not 0 <= n <= len(self):
            raise ValueError(f"sample(n): n is between 0 and the {len(self):,} records, got {n}")
        return self.take(np.sort(np.random.default_rng(seed).choice(len(self), n, replace=False)))

    def top(self, n: int, by) -> "Block":
        """The ``n`` records with the highest ``by`` (a number column or an array of one number per
        record), highest first; NaN is never on top, ties keep record order."""
        from ._ops import top_rows
        return self.take(top_rows(n, self._column_of(by) if isinstance(by, str) else by, len(self)))

    def attach(self, table, on: str) -> "Block":
        """A new block with the columns of ``table`` (a DataFrame, a ``gb.Table`` or a dict of
        arrays) matched to the records on the key column ``on``, as :meth:`Loci.attach`."""
        from ._ops import attach_columns
        new = attach_columns(self._column_of(on), table, on, self.columns)
        return self._with(Table({**self.data, **new}), self.rows)

    def indicator(self, column: str, levels=None):
        """``(M, levels)``: the records grouped by the values of ``column`` (``"sample"``), as
        :meth:`Loci.indicator`: ``(cre @ calls).array() @ M`` is elements x samples, and
        ``levels=`` fixes the samples and their order."""
        from ._ops import indicator
        return indicator(self._column_of(column), column, levels)

    def to_pandas(self):
        import pandas as pd
        return pd.DataFrame(dict(self.data))

    def to_arrow(self):
        import pyarrow as pa
        return pa.Table.from_pandas(self.to_pandas(), preserve_index=False)

    def __getattr__(self, name: str):
        """``calls.dosage``: the records with their number column ``dosage`` chosen as the weight of
        a join, ``cre @ calls.dosage``, whose ``array()``, ``sum()`` and ``@ values`` read it."""
        if name.startswith("_") or name in Block.__slots__ or name not in self.data:
            raise AttributeError(f"{type(self).__name__!r} object has no attribute {name!r}")
        from ._ops import Weighted, number_column
        number_column(self, name, self.data[name])
        return Weighted(self, name)

    def __add__(self, other: "Block") -> "Block":
        """``a + b``: the records of ``a``, then those of ``b``, two blocks of one kind (two
        cohorts read separately). Their positions are ``a.at + b.at`` (a position both hold is
        one), and the columns of both are kept, a column one side lacks being NaN there (as
        :meth:`Loci.__add__`)."""
        import pandas as pd
        from ._ops import stacked
        if type(other) is not type(self):
            raise TypeError(f"{type(self).__name__} + {type(other).__name__}: + stacks two blocks of one kind")
        at = self.at + other.at
        keys = ["chrom", "start", "end", "strand"]

        def where(L):                                       # the row of at of each position of L
            frame = pd.DataFrame({"chrom": L.chroms, "start": L.starts, "end": L.ends, "strand": L.strands})
            known = pd.DataFrame({"chrom": at.chroms, "start": at.starts, "end": at.ends, "strand": at.strands,
                                  "u": np.arange(len(at))})
            return frame.merge(known, how="left", on=keys)["u"].to_numpy(np.int64)

        def rows(B):
            p = np.arange(len(B)) if B.rows is None else np.asarray(B._column_of(B.rows) if isinstance(B.rows, str)
                                                                    else B.rows, np.int64)
            moved = where(B.at)
            return np.where(p >= 0, moved[np.maximum(p, 0)], -1) if len(moved) else p
        pointer = np.concatenate([rows(self), rows(other)])
        data = stacked(dict(self.data), len(self), dict(other.data), len(other))
        name = self.rows if isinstance(self.rows, str) and self.rows == other.rows else None
        if name is not None:                                # the column that places the records follows them
            data[name] = pointer
        out = object.__new__(type(self))
        out.data, out.at, out.rows = Table(data), at, pointer if name is None else name
        out._coords = self._coords if self._coords == other._coords else None
        return out

    # ── where the records stand ──────────────────────────────────────────
    def _placed(self):
        """``(the Loci the records stand at, the row of each record's position, -1 for none)``;
        None for the rows when record ``i`` stands at row ``i``."""
        at, rows, n = self.at, self.rows, len(self)
        if rows is None:
            if n != len(at):
                raise ValueError(f"{n:,} records and {len(at):,} positions; without rows= each record stands at the "
                                 f"position of the same row. Pass rows= (a column of row numbers of the positions, "
                                 f"-1 for none)")
            return at, None
        p = np.asarray(self._column_of(rows) if isinstance(rows, str) else rows)
        if p.dtype.kind not in "iu" or p.shape != (n,) or (n and (p.min() < -1 or p.max() >= len(at))):
            raise ValueError(f"Block(rows=...) holds one row number of the positions per record ({n:,} records, "
                             f"rows 0 to {len(at) - 1:,}, -1 for none)")
        return at, p.astype(np.int64, copy=False)

    def __and__(self, x) -> "Block":
        """``b & x``: the records whose position meets ``x`` (the kinds ``Loci & x`` takes)."""
        return self.take(self._meets(x))

    def __sub__(self, x) -> "Block":
        """``b - x``: the records whose position meets nothing of ``x``; a record that stands
        nowhere meets nothing."""
        return self.take(~self._meets(x))

    def _meets(self, x) -> np.ndarray:
        from ._ops import meets
        at, p = self._placed()
        m = meets(at, x)
        return m if p is None else (p >= 0) & m[np.maximum(p, 0)]

    def __matmul__(self, other):
        """``b @ x``: the join of the records, at their positions, with ``x``, as ``Loci @ x``."""
        from ._ops import join
        return join(self, other)

    def measure(self, handle, **options) -> np.ndarray:
        """The signal at the position of every record, one value per record (NaN for one that
        stands nowhere): each distinct position is read once. Options as :meth:`Loci.measure`."""
        return self._at_positions(handle, options, None)

    def profile(self, handle, *, bins: int, **options) -> np.ndarray:
        """The signal at the position of every record in ``bins`` bins, (records, bins), each
        distinct position read once, as :meth:`Loci.profile`."""
        return self._at_positions(handle, options, bins)

    def _at_positions(self, handle, options: dict, bins):
        from .handles import read_signal
        at, p = self._placed()
        if p is None:
            return read_signal(at, handle, bins=bins, what="records", **options)
        on = p >= 0
        used, back = np.unique(p[on], return_inverse=True)
        v = read_signal(at.take(used), handle, bins=bins, what="records", **options)
        out = np.full((len(p),) + v.shape[1:], np.nan)
        out[on] = v[back]
        return out

    def __repr__(self) -> str:
        n = len(self)
        return (f"{type(self).__name__}({n:,} record{'' if n == 1 else 's'}, at={type(self.at).__name__}"
                f"[{len(self.at):,}], columns=[{', '.join(self.columns)}])")


class Variants(Block):
    """The alleles of a VCF: a :class:`Block` of records, one per alternate allele that a sample
    carries, standing at the reference bases it changes. Made with :meth:`read`."""

    __slots__ = ()

    @classmethod
    def read(cls, source, *, samples=None, keep=False, fields=None, within=None, genotypes="alt") -> "Variants":
        """The alleles of a VCF (``.vcf``, ``.vcf.gz``, ``.vcf.bgz``) as a block of records: one
        record per alternate allele that a sample carries, standing at the reference bases it
        changes. ``Loci.read`` reads the sites of a VCF, one row per line at POS;
        ``Variants.read`` reads its alleles.

        ``source`` is one path, whose sample columns name the records, or a mapping
        ``{sample: path}`` of one file per sample, read in its order: each file then gives at most
        one sample column after ``samples=``, or none (sites only: every alternate allele of every
        line is a record of that sample), and the files of one mapping are all of one kind. The
        records carry ``sample``, ``chrom``, ``start``, ``end``, ``pos``, ``ref``, ``alt``,
        ``type``, ``dosage`` and ``phased`` (the last two not for sites), then what ``keep=`` and
        ``fields=`` ask for; :func:`~genomeblocks.backends.tables.read_vcf_records` gives the rules,
        and ``samples=``, ``keep=``, ``fields=``, ``within=`` (a ``Loci``: only records that
        overlap one of its rows) and ``genotypes=`` are its options.

        ``genotypes="missing"`` reads the genotypes that hold no called allele instead (``./.``,
        ``.``): one record per line and sample, with ``sample``, ``chrom``, ``start``, ``end``,
        ``pos`` and ``ref``, standing at the bases of REF. A missing genotype is not an allele, so
        it is a block of its own: ``uncalled & cre`` is who was not called there."""
        from .backends.tables import read_vcf_records
        files = source if isinstance(source, Mapping) else {None: source}
        if not files:
            raise ValueError("Variants.read({}): the mapping names no file")
        parts = []
        for name, path in files.items():
            if not os.fspath(path).lower().endswith(_VCF):
                raise ValueError(f"Variants.read reads VCF (.vcf, .vcf.gz, .vcf.bgz); {path} is read with "
                                 f"{_reader_of(path)}, not Variants.read")
            part = read_vcf_records(path, name=name, samples=samples, keep=keep, fields=fields, within=within,
                                    genotypes=genotypes)
            if parts and ("dosage" in part) != ("dosage" in parts[0]):
                calls, sites = (path, prev) if "dosage" in part else (prev, path)
                raise ValueError(f"Variants.read: {calls} has a sample column and {sites} has none; the files of "
                                 f"one mapping are all of one kind, calls or sites")
            if parts and list(part) != list(parts[0]):
                raise ValueError(f"Variants.read: {path} gives the columns {', '.join(part)} and {prev} "
                                 f"{', '.join(parts[0])}; name the same keys in keep= and fields=")
            parts.append(part)
            prev = path
        records = parts[0] if len(parts) == 1 else {k: np.concatenate([p[k] for p in parts]) for k in parts[0]}
        own(*records.values())                              # built here: the table takes them without a copy
        return cls(records, at=("chrom", "start", "end"))

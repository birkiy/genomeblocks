"""Genome: named blocks on one genome, and three operators that ask questions of them.

    genome = gb.Genome("LNCaP", assembly="hg19")

    genome.add("cre", peaks)                            # a Loci: positions, with any columns
    genome.add("snps", gwas_sites, key="id")            # a Loci again, here of single bases
    genome.add("genes", annot)                          # a Genes: gene records, and their promoters
    genome.add("eqtl", table)                           # a table: no position of its own
    genome.add("loops", loops)                          # a Pairs: two positions per row
    genome.add("h3k27ac", "h3k27ac.bw")                 # a handle on a bigWig: signal
    genome.add("hic", "hic.mcool")                      # a handle on a contact matrix

    genome.cre & genome.snps                            # regions that hold a SNP
    genome.cre - genome.promoters                       # regions that overlap no promoter
    (genome.cre @ genome.loops) & genome.promoters      # regions that a loop joins to a promoter
    genome.promoters - genome.cre @ genome.loops        # promoters that no loop joins to a region
    genome.genes & genome.eqtl                          # genes that an eQTL record names
    (genome.genes @ genome.loops @ genome.cre).count()  # per gene, the regions its promoter loops to

``a & b`` keeps the rows of ``a`` that meet a row of ``b`` and ``a - b`` the rows that meet none.
The answer is always rows of the block on the left, with every column it carries. ``a @ b`` joins the two blocks: it is the
pairs of rows that meet, and it is what ``count``, ``sum`` and ``collect`` read. Each operator has
a method of the same meaning: ``a.having(b)``, ``a.lacking(b)`` and ``a.join(b)``.

How the rows of two blocks meet is read from the blocks:

- two blocks with positions meet by overlap;
- ``a @ genome.loops @ b`` meets through a pairs block: one end of a pair on a row of ``a``, the
  other on a row of ``b``. ``a @ genome.loops`` alone is ``a`` seen through its pairs:
  ``(a @ genome.loops) & b`` keeps the rows of ``a`` joined to ``b``, and ``b & a @ genome.loops``
  the rows of ``b`` joined to ``a``;
- a table with a key meets a table that holds that column (``eqtl.id`` and the key of ``snps``);
- gene records have no position of their own and stand at their promoter, so
  ``genome.cre & genome.genes["KLK3"] @ genome.loops`` is the regions that loop to the promoter of KLK3;
- :meth:`Genome.relate` declares anything else: ``genome.relate("eqtl", "snps", by="rsid")``.

Every step computes its rows as it is written, so a wrong name raises on its own line. A chain is
a table: it prints, has a ``len`` and passes to pandas, polars and Arrow. A join is the table of
its pairs, and ``collect`` gives the routes through every block walked.

A ``Loci`` that is not a block of the genome can stand where a block stands: ``genome.cre & peaks``,
``genome.cre @ peaks``, and ``peaks @ genome.loops`` for the rows a pairs block joins to it. Nothing
is kept: the test is built each time, so add what several questions share.
"""
from __future__ import annotations

import ast
import keyword
import operator
import os
import re
import warnings
from collections.abc import Mapping
from functools import partial
from typing import Optional

import numpy as np
import scipy.sparse as sp

from ._props import Props, freeze, own
from ._table import FrameTable, TableMixin
from .backends.cooler import is_cooler
from .backends.readpairs import is_read_pairs
from .bedpe import Pairs
from .assembly import _check_names
from .loci import STRANDS, Loci

_INTERVALS = ("loci",)                                      # blocks whose rows are positions
_DENSE = ("signal", "contacts")                             # the two handles: no rows, they are measured
_SYMBOLS = "@>~&|`"                                         # operators and the quote of a name, kept out of block names
_NAME = re.compile(r"^[A-Za-z_]\w*(\.[A-Za-z_]\w*)?$")     # a column, block.column or relation.column
_STRING = r"""'(?:[^'\\]|\\.)*'|"(?:[^"\\]|\\.)*\""""   # a string literal in an expression, kept as it is
_QUOTED = re.compile(rf"({_STRING})|`([^`]*)`")             # a name with spaces in an expression: `H3K27ac ChIP`
_HELD = re.compile(rf"({_STRING})|\b_gbq\d+_\b")           # the identifier a quoted name stands as while parsed
_CORE = ("chrom", "start", "end", "strand", "length")
_MEASURED = ("on", "column", "handle", "kind", "stat", "r", "missing", "files", "bins", "resolution", "balance",
             "share", "flank", "min_distance", "says")         # the columns of Genome.measured


def _bad_column(name) -> Optional[str]:
    """Why ``name`` cannot be a column added through the genome, or None. A name with a space is
    written in backticks in an expression; a dot would read as ``block.column``."""
    if not isinstance(name, str) or not name.strip() or name != name.strip():
        return "a non-empty string without spaces at either end"
    if "." in name or "`" in name:
        return "a name without '.' or '`', so that where() and sum() can name it"
    return None


def _unquote(expr: str):
    """``(text, names)``: the expression with each `quoted name` replaced by an identifier, and
    that identifier's name, so that ``ast`` and pandas read names with spaces. A backtick inside
    a string literal is part of the string."""
    names = {}

    def hold(m):
        if m.group(1) is not None:
            return m.group(1)
        key = f"_gbq{len(names)}_"
        names[key] = m.group(2)
        return key
    return _QUOTED.sub(hold, expr), names


def _requote(text: str, names: dict) -> str:
    """The inverse of :func:`_unquote` on an expression it produced: a name written back bare when
    Python reads it as that name, else in backticks (a space, a keyword such as ``class``, or
    ``inf`` / ``nan``, which read as numbers)."""
    def back(m):
        if m.group(1) is not None:
            return m.group(1)
        name = names[m.group(0)]
        bare = name.isidentifier() and not keyword.iskeyword(name) and name not in ("inf", "nan")
        return name if bare else f"`{name}`"
    return _HELD.sub(back, text)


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


def _csr(data, row, col, shape) -> sp.csr_array:
    """A CSR array from (value, row, column) triples. Its index arrays are int32 when every size
    fits, as scipy's compiled passes are fastest with, and int64 past that: a sparse array keeps
    the index dtype it is given."""
    idx = np.int32 if max(*shape, len(data)) < 2**31 - 1 else np.int64
    return sp.csr_array((data, (np.asarray(row).astype(idx, copy=False), np.asarray(col).astype(idx, copy=False))),
                        shape=shape)


def _diag(mask) -> sp.csr_array:
    on = np.flatnonzero(mask)
    return _csr(np.ones(len(on), np.int64), on, on, (len(mask), len(mask)))


def _reach(m: sp.csr_array, mask: np.ndarray) -> np.ndarray:
    """Rows of ``m`` with an entry in a column of ``mask``."""
    return (m @ mask.astype(np.int64)) > 0


def _grouped(op: str, keys: np.ndarray, values: np.ndarray, n: int, ordered: bool = False) -> np.ndarray:
    """``max``, ``min`` or ``mean`` of ``values`` per key ``0 .. n - 1``, as float64. NaN values
    are left out, and a key with no value left gives NaN. ``ordered``: the keys are ascending."""
    keep = ~np.isnan(values)
    keys, values = keys[keep], values[keep]
    out = np.full(n, np.nan)
    if op == "mean":
        count = np.bincount(keys, minlength=n)
        has = count > 0
        out[has] = np.bincount(keys, weights=values, minlength=n)[has] / count[has]
        return out
    if not len(keys):
        return out
    if not ordered:
        order = np.argsort(keys, kind="stable")
        keys, values = keys[order], values[order]
    starts = np.flatnonzero(np.r_[True, keys[1:] != keys[:-1]])
    out[keys[starts]] = (np.maximum if op == "max" else np.minimum).reduceat(values, starts)
    return out


def _per_row(op: str, m: sp.csr_array, values) -> np.ndarray:
    """:func:`_grouped` over the rows of a CSR array: ``values`` holds one value per stored entry."""
    rows = np.repeat(np.arange(m.shape[0]), np.diff(m.indptr))
    return _grouped(op, rows, np.asarray(values, float), m.shape[0], ordered=True)


def _is_values(other) -> bool:
    """Whether ``other`` is an array of values to multiply a join by (a numpy array, a Series, a
    list or tuple of numbers), rather than a block, a chain or a table of the package."""
    if isinstance(other, (str, bytes, TableMixin, _Handle, _Through, Block)):
        return False
    if isinstance(other, (list, tuple)):
        try:
            return np.asarray(other).dtype.kind in "biuf"
        except ValueError:                                  # ragged: not an array of numbers
            return False
    return isinstance(other, np.ndarray) or hasattr(other, "__array__")


def _names(values) -> str:
    return ", ".join(repr(v) for v in values) or "none"


def _taken(name: str, where: str) -> str:
    """The message for a column that exists and was not asked to be replaced."""
    return (f"column {name!r} of {where} exists; pass overwrite=True to replace it. Chains written before "
            f"keep their rows, which were chosen on the old values")


def _options(names: list) -> str:
    """``"r= is an option"`` or ``"r=, stat= are options"``, the start of a message."""
    return f"{', '.join(n + '=' for n in names)} {'is an option' if len(names) == 1 else 'are options'}"


# ── blocks ───────────────────────────────────────────────────────────────

def _is_bigwig(x) -> bool:
    return isinstance(x, (str, os.PathLike)) and str(x).lower().endswith((".bw", ".bigwig"))


def _is_contacts(x) -> bool:
    """A path to contacts: a matrix (``.cool``, ``.mcool``) or read pairs (``.pairs``, ``.allValidPairs``)."""
    return is_cooler(x) or is_read_pairs(x)


def _number(x, name: str, least: int) -> int:
    """``x`` as a number of bases of at least ``least`` (0 or 1), or the error that says what it is."""
    if isinstance(x, bool) or not isinstance(x, (int, np.integer)) or x < least:
        raise ValueError(f"{name}= is a {'positive number' if least else 'number'} of bases"
                         f"{'' if least else ', 0 or more'}, got {x!r}")
    return int(x)


def _rule_text(rule: dict) -> str:
    """The options a handle states, as the printed genome gives them: ``, resolution 5,000, balance``."""
    def show(k, v):
        if v is True:
            return k
        if isinstance(v, (int, np.integer)):
            return f"{k} {v:,}"
        return f"{k} {v:g}" if isinstance(v, float) else f"{k} {v}"
    return "".join(f", {show(k, v)}" for k, v in rule.items())


def _remade(cls, path, rule, name=None):
    return cls.read(path, **rule)._named(name)


_SIGNAL_OPTIONS = ("stat", "r", "missing")
_CONTACTS_OPTIONS = ("resolution", "balance", "share", "flank", "min_distance")


class _Handle:
    """A file and the options stated for it, once: what :class:`Signal` and :class:`Contacts` share.
    It opens nothing, and it cannot be changed: call it for another one.

    ``genome.hic`` gives the handle of the block ``hic``, which goes by that name. Calling it,
    ``genome.hic(resolution=5000)``, gives a new handle of the same file and name with the options
    given laid over its rule; the block keeps its own. A handle has no rows: it is read onto the
    rows of a block with :meth:`Genome.measure` or :meth:`Genome.profile`."""

    __slots__ = ("_path", "_rule", "_name")
    _OPTIONS: tuple = ()
    _WORD = ""

    def __init__(self, *args, **kwargs):
        raise TypeError(f"a {type(self).__name__} is made with gb.{type(self).__name__}.read(path, ...)")

    def __setattr__(self, name, value):
        raise AttributeError(f"a {type(self).__name__} cannot be changed; call it for a new one with other options")

    __delattr__ = __setattr__

    @classmethod
    def _made(cls, path, rule: dict, name: Optional[str] = None) -> "_Handle":
        self = object.__new__(cls)
        object.__setattr__(self, "_path", path)
        object.__setattr__(self, "_rule", rule)
        object.__setattr__(self, "_name", name)
        return self

    def _named(self, name: Optional[str]) -> "_Handle":
        return type(self)._made(self._path, self._rule, name)

    @property
    def path(self):
        """The path, or for a :class:`Signal` the tuple of paths."""
        return self._path

    @property
    def rule(self) -> dict:
        """The options stated, ``{option: value}``; an option not stated is left out."""
        return dict(self._rule)

    @property
    def name(self) -> Optional[str]:
        """The name of the block it was reached from (``genome.hic`` is ``"hic"``), or None."""
        return self._name

    @property
    def label(self) -> str:
        """The name it goes by: the block it was reached from, else its file name."""
        if self._name is not None:
            return self._name
        paths = self._path if isinstance(self._path, tuple) else (self._path,)
        return ", ".join(os.path.basename(p) for p in paths)

    @property
    def kind(self) -> str:
        """``signal``, ``contacts (matrix)`` or ``contacts (read pairs)``."""
        return _handle_kind(self._path)

    def __call__(self, **options) -> "_Handle":
        """A new handle of the same file and name, with ``options`` laid over the rule."""
        unknown = [k for k in options if k not in self._OPTIONS]
        if unknown:
            other = _CONTACTS_OPTIONS if self._OPTIONS is _SIGNAL_OPTIONS else _SIGNAL_OPTIONS
            if all(k in other for k in unknown):
                raise TypeError(f"{_options(unknown)} of a {'contacts' if other is _CONTACTS_OPTIONS else 'signal'} "
                                f"handle; {self.label!r} is a {self._WORD} handle")
            raise TypeError(f"{self.label!r} takes the options {', '.join(o + '=' for o in self._OPTIONS)}; "
                            f"got {_names(unknown)}")
        return type(self).read(self._path, **{**self._rule, **options})._named(self._name)

    def __repr__(self) -> str:
        if self._name is not None:
            paths = self._path if isinstance(self._path, tuple) else (self._path,)
            return (f"<handle {self._name!r}: {self.kind}, {', '.join(os.path.basename(p) for p in paths)}"
                    f"{_rule_text(self._rule)}>")
        path = self._path[0] if isinstance(self._path, tuple) and len(self._path) == 1 else \
            list(self._path) if isinstance(self._path, tuple) else self._path
        return f"{type(self).__name__}.read({path!r}" + "".join(f", {k}={v!r}" for k, v in self._rule.items()) + ")"

    def __eq__(self, other) -> bool:
        return (type(other) is type(self) and other._path == self._path and other._rule == self._rule
                and other._name == self._name)

    def __hash__(self) -> int:
        return hash((type(self), self._path, tuple(self._rule.items()), self._name))

    def __reduce__(self):
        return _remade, (type(self), list(self._path) if isinstance(self._path, tuple) else self._path, self.rule,
                         self._name)

    # ── a handle has no rows ─────────────────────────────────────────────
    def _rowless(self) -> TypeError:
        return TypeError(f"{self.label!r} is a {self._WORD} handle: it has no rows; read it onto the rows of a block "
                         f"with genome.measure(block, handle) or genome.profile(block, handle, bins=...)")

    def __bool__(self) -> bool:
        return True

    def __len__(self):
        raise self._rowless()

    def __iter__(self):
        raise self._rowless()

    def __getitem__(self, value):
        raise self._rowless()

    def where(self, *args, **kwargs):
        """A handle has no rows to keep: raises, naming measure and profile."""
        raise self._rowless()

    def _no(self, other):
        raise self._rowless()

    __and__ = __rand__ = __sub__ = __rsub__ = __matmul__ = __rmatmul__ = _no
    __or__ = __ror__ = __xor__ = __rxor__ = _no


class Signal(_Handle):
    """A bigWig handle that states how it is measured, once: ``gb.Signal.read("h3k27ac.bw", r=500)``.

    ``genome.add("h3k27ac", gb.Signal.read(...))`` adds it as a handle, and it may also be given
    to :meth:`Genome.measure` and :meth:`Genome.profile` in place of a handle's name. It opens
    nothing."""

    __slots__ = ()
    _OPTIONS, _WORD = _SIGNAL_OPTIONS, "signal"

    @classmethod
    def read(cls, paths, *, stat: Optional[str] = None, r: Optional[int] = None,
             missing: Optional[float] = None) -> "Signal":
        """One bigWig path or a list of them, averaged as :meth:`Genome.measure` averages several
        files, with the options ``stat``, ``r`` and ``missing`` of ``measure`` and ``profile``
        stated once. A value given in the call wins over the one stated here, and an option stated
        nowhere takes its default."""
        many = isinstance(paths, (list, tuple))
        if not (_is_bigwig(paths) or (many and paths and all(_is_bigwig(p) for p in paths))):
            hint = "; a contact matrix or read pairs is gb.Contacts.read(path)" if _is_contacts(paths) or (
                many and any(_is_contacts(p) for p in paths)) else ""
            raise ValueError(f"gb.Signal.read takes one bigWig path (.bw, .bigWig) or a list of them, not "
                             f"{paths!r}{hint}")
        rule = {}
        if stat is not None:
            from .backends.bigwig import _STATS
            if stat not in _STATS:
                raise ValueError(f"unknown stat {stat!r}; use mean, min, max, sum, std or coverage")
            rule["stat"] = stat
        if r is not None:
            rule["r"] = _number(r, "r", 1)
        if missing is not None:
            rule["missing"] = float(missing)
        return cls._made(tuple(os.fspath(p) for p in paths) if many else (os.fspath(paths),), rule)


class Contacts(_Handle):
    """A contacts handle that states how it is measured, once:
    ``gb.Contacts.read("LNCaP.mcool", resolution=5000)``.

    The same file may be added under two names with two rules, as
    ``genome.add("hic", gb.Contacts.read(path))`` and
    ``genome.add("hic_balanced", gb.Contacts.read(path, balance=True))``. It opens nothing."""

    __slots__ = ()
    _OPTIONS, _WORD = _CONTACTS_OPTIONS, "contacts"

    @classmethod
    def read(cls, path, *, resolution: Optional[int] = None, balance=False, share: bool = False,
             flank: Optional[int] = None, min_distance: Optional[int] = None) -> "Contacts":
        """A contact matrix (``.cool``, ``.mcool``, with an optional ``::group``) or read pairs
        (``.pairs``, ``.allValidPairs``, gzipped or not), with its options stated once: a matrix
        takes ``resolution``, ``balance`` and ``share``, read pairs ``flank`` and
        ``min_distance``, with the meaning they have in :meth:`Genome.measure`. A value given in
        the call wins over the one stated here, and an option stated nowhere takes its default."""
        if not _is_contacts(path):
            hint = "; a bigWig is gb.Signal.read(path)" if _is_bigwig(path) else ""
            raise ValueError(f"gb.Contacts.read takes a contact matrix (.cool, .mcool, with an optional ::group) or "
                             f"read pairs (.pairs, .allValidPairs, gzipped or not), not {path!r}{hint}")
        path = os.fspath(path)
        pairs = is_read_pairs(path)
        matrix = {k: v for k, v in (("resolution", resolution), ("balance", balance), ("share", share))
                  if v is not None and v is not False}
        reads = {k: v for k, v in (("flank", flank), ("min_distance", min_distance)) if v is not None}
        wrong = list(matrix if pairs else reads)
        if wrong:
            own = ("read pairs (its options are flank= and min_distance=)" if pairs else
                   "a contact matrix (its options are resolution=, balance= and share=)")
            raise TypeError(f"{_options(wrong)} of {'a contact matrix' if pairs else 'read pairs'}; "
                            f"{os.path.basename(path)} is {own}")
        if "resolution" in matrix:
            matrix["resolution"] = _number(resolution, "resolution", 1)
        if "share" in matrix:
            matrix["share"] = bool(share)
        for k in reads:
            reads[k] = _number(reads[k], k, 0)
        return cls._made(path, reads if pairs else matrix)


def _handle_kind(path) -> str:
    """The kind of a handle as the printed genome and :attr:`Genome.measured` say it."""
    if isinstance(path, tuple):
        return "signal"
    return "contacts (read pairs)" if is_read_pairs(path) else "contacts (matrix)"


class _Block:
    """One named block of a genome: its data, how it sits on the genome and the columns added
    through the genome.

    ``kind`` is ``"loci"`` (rows are positions), ``"pairs"`` (rows are two positions), ``"table"``
    (rows have no position of their own) or one of the two handles, ``"signal"`` and
    ``"contacts"``, which have no rows and are measured onto the rows of the others."""

    __slots__ = ("name", "data", "kind", "key", "extra", "place", "rule")

    @property
    def word(self) -> str:
        """The kind as ``genome.blocks`` gives it: loci, pairs, table or handle."""
        return "handle" if self.kind in _DENSE else self.kind

    @property
    def says(self) -> str:
        """The kind as a message says it after "is"."""
        return {"table": "a table", "signal": "a signal handle", "contacts": "a contacts handle"}.get(self.kind, self.kind)

    def __init__(self, name: str, data, key: Optional[str]):
        rule = {}
        if isinstance(data, _Handle):                       # a handle with the options it states
            data, rule = data._path, data.rule
            kind = "signal" if isinstance(data, tuple) else "contacts"
        elif isinstance(data, Loci):
            kind = "loci"
        elif isinstance(data, Pairs):
            kind = "pairs"
        elif _is_bigwig(data) or (isinstance(data, (list, tuple)) and data and all(_is_bigwig(p) for p in data)):
            data = (str(data),) if _is_bigwig(data) else tuple(str(p) for p in data)
            kind = "signal"
        elif _is_contacts(data):
            data, kind = os.fspath(data), "contacts"
        elif isinstance(data, Mapping) or (hasattr(data, "columns") and hasattr(data, "to_numpy")):
            if not isinstance(data, Props):
                data = Props({str(c): np.asarray(data[c]) for c in (data if isinstance(data, Mapping) else data.columns)})
            sizes = {len(v) for v in data.values()}
            if len(sizes) > 1:
                raise ValueError(f"block {name!r}: its columns have different lengths ({sorted(sizes)})")
            kind = "table"
        else:
            hint = ""
            if type(data).__name__ == "Genes":
                hint = "; a Genes is added through the genome: genome.add(name, genes)"
            elif isinstance(data, (str, os.PathLike)):
                hint = "; a file is read through the genome: genome.add(name, path)"
            raise TypeError(f"block {name!r}: a Loci, a Pairs, a table of columns (a Props, dict or DataFrame), or "
                            f"a handle on a file (a bigWig path or gb.Signal for signal, a .cool / .mcool or a .pairs "
                            f"/ .allValidPairs path or gb.Contacts for contacts), not {type(data).__name__}{hint}")
        self.name, self.data, self.kind, self.extra, self.rule = name, data, kind, {}, rule
        self.place = None                                   # records that stand elsewhere: the block of their positions
        if key is not None and (kind in _DENSE or key not in self.columns()):
            raise ValueError(f"block {name!r}: key {key!r} is not one of its columns ({_names(self.columns())})")
        self.key = key

    def __len__(self) -> int:
        if self.kind == "signal":
            raise TypeError(f"block {self.name!r} is a signal handle: it has no rows; measure it on a loci block "
                            f"(genome.measure(block, {self.name!r}))")
        if self.kind == "contacts":
            raise TypeError(f"block {self.name!r} is a contacts handle: it has no rows; measure it on a relation or on a "
                            f"pairs block (genome.measure((a, b), {self.name!r}))")
        if self.kind == "table":
            return len(next(iter(self.data.values()), ()))
        return len(self.data)

    def columns(self) -> list:
        if self.kind in _INTERVALS:
            own = list(_CORE) + list(self.data.cols)
        elif self.kind == "pairs":
            own = list(self.data.cols)
        elif self.kind == "table":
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
        elif self.kind == "table" and name in d:
            return d[name]
        raise ValueError(f"block {self.name!r} has no column {name!r}; it has {_names(self.columns())}")

    def profiles(self) -> list:
        """The kept profiles: columns of several values per row (``genome.profile(..., name=...)``)."""
        return [c for c, v in self.extra.items() if v.ndim > 1]

    def flat(self, name: str) -> np.ndarray:
        """:meth:`column` of a column that holds one value per row; a profile raises."""
        v = self.column(name)
        if v.ndim > 1:
            raise TypeError(f"column {name!r} of block {self.name!r} is a profile of {v.shape[1]:,} bins, not one "
                            f"value per row; read it with column({name!r})")
        return v

    def new(self, name: str, overwrite: bool) -> None:
        """Refuse a column name that is taken, unless ``overwrite``."""
        if not overwrite and name in self.columns():
            raise ValueError(_taken(name, f"block {self.name!r}"))

    def hold(self, genome: str) -> None:
        """From here on the table refuses to replace or remove one of its columns in place:
        chains rest on them, and :meth:`Genome.column` is where a column is replaced."""
        cols = {"table": self.data, "pairs": getattr(self.data, "cols", None)}.get(
            self.kind, getattr(self.data, "_cols", None))
        if isinstance(cols, Props):
            cols._hold(self.name, genome)

    def frame(self, rows: np.ndarray, more: Optional[dict] = None):
        """The given rows as a DataFrame: ``row``, the block's columns, then ``more``. A kept
        profile is not a column of a table."""
        import pandas as pd
        out = {"row": rows}
        if self.kind == "pairs":
            p = self.data.to_pandas().iloc[rows].reset_index(drop=True)
            out.update({c: p[c].to_numpy() for c in p.columns})
            names = list(self.extra)
        else:
            names = [c for c in self.columns() if not (c == "length" and self.kind in _INTERVALS)]
        profiles = self.profiles()
        out.update({c: self.column(c)[rows] for c in names if c not in profiles})
        out.update({c: np.asarray(v)[rows] for c, v in (more or {}).items()})
        return pd.DataFrame(out)


# ── relations ────────────────────────────────────────────────────────────

class _Relation:
    """The distinct (row of ``a``, row of ``b``) pairs of one relation, built on first use.

    ``i``, ``j`` are the pairs, ``eid`` the edge of each pair and ``cols`` one value per edge.
    A relation of a block with itself lists every pair in both directions with one shared edge."""

    __slots__ = ("a", "b", "name", "how", "auto", "added", "_build", "_shape", "i", "j", "eid", "cols", "_mats",
                 "_ends", "_loops")

    def __init__(self, a: str, b: str, name: str, how: str, build, shape):
        self.a, self.b, self.name, self.how, self._build, self._shape = a, b, name, how, build, shape
        self.i = self._ends = self._loops = None
        self._mats = {}
        self.auto = False                                   # read from the blocks, not declared
        self.added = []                                     # the columns set or measured on it

    def __str__(self) -> str:
        return f"relation {self.name!r} of {self.a!r} and {self.b!r}"

    def _edges(self):
        if self.i is None:
            i, j, eid, cols, *loops = self._build()
            self.j, self.eid = freeze(np.asarray(j, np.int64)), freeze(np.asarray(eid, np.int64))
            self.cols = {k: freeze(np.asarray(v)) for k, v in cols.items()}
            self._loops = loops[0] if loops else None       # through a pairs block: (edge, pair) of each joining pair
            self.i = freeze(np.asarray(i, np.int64))
        return self

    def spread(self, name: str, values) -> None:
        """A column of the pairs block this relation goes through, added or replaced there: its
        sum per edge over the pairs that join the two rows, each pair once, as a column of the
        Pairs file is summed. A built relation takes it now, one built later when it is built."""
        if self.i is None:
            return
        edge, loop = self._loops
        v = np.asarray(values)
        if v.dtype.kind in "biuf":
            self.cols[name] = freeze(np.bincount(edge, weights=np.asarray(v, float)[loop], minlength=self.n_edges))
        else:
            self.cols.pop(name, None)
        self._mats = {k: m for k, m in self._mats.items() if isinstance(k, bool)}     # filtered matrices are stale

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
        why = _bad_column(name)
        if why:
            raise ValueError(f"column name {name!r}: {why}")
        self.new(name, overwrite)
        self.cols[name] = v
        if name not in self.added:
            self.added.append(name)
        self._mats = {k: m for k, m in self._mats.items() if isinstance(k, bool)}     # filtered matrices are stale

    def mat(self, reverse: bool, where: Optional[str] = None) -> sp.csr_array:
        """CSR over (rows of the block walked from, rows of the block walked to); values = edge + 1.
        ``where`` keeps the edges for which an expression over the edge columns holds."""
        if where is not None:
            if (reverse, where) not in self._mats:
                m = self.mat(reverse).copy()
                keep = _evaluate(f"the {self}", list(self.cols), self.cols.__getitem__, self.n_edges, where,
                                 "pair")
                m.data[~keep[m.data - 1]] = 0
                m.eliminate_zeros()
                self._mats[(reverse, where)] = m
            return self._mats[(reverse, where)]
        if reverse not in self._mats:
            self._edges()
            m = _csr(self.eid + 1, self.i, self.j, self._shape)
            m.sort_indices()
            self._mats[False] = m
            self._mats[True] = m if self.a == self.b else m.T.tocsr()
            self._mats[True].sort_indices()
        return self._mats[reverse]


def _by_overlap(la: Loci, lb: Loci):
    i, j = la.overlap_pairs(lb)
    return i, j, np.arange(len(i)), {}


def _cross(x: sp.csr_array, ax, y: sp.csr_array, ay):
    """(row of x, row of y, loop) for every loop whose ends ``ax`` / ``ay`` are met by those rows."""
    nx, ny = np.diff(x.indptr)[ax], np.diff(y.indptr)[ay]
    k = np.repeat(np.arange(len(ax)), nx)
    rx = x.indices[_ranges(x.indptr[ax], nx)].astype(np.int64)
    rep = ny[k]
    ry = y.indices[_ranges(y.indptr[ay][k], rep)].astype(np.int64)
    return np.repeat(rx, rep), ry, np.repeat(k, rep)


def _by_pairs(la: Loci, lb: Loci, p: Pairs, same: bool, r: Optional[int] = None, extra: Optional[dict] = None,
              ends: bool = False):
    """Rows joined by a loop: one end of the loop meets the row of ``a``, the other the row of ``b``.

    A row meets an end when it overlaps the end's interval, or with ``r`` when it overlaps the
    window of ``r`` bases on each side of the end's midpoint. Each edge sums every numeric column
    of the loops that join its two rows, each loop once (the columns of the file, and ``extra``,
    the columns added to the pairs block through the genome), counts them in ``n`` and holds in
    ``d`` the distance between the midpoints of its two rows (inf on two chromosomes). The fifth
    value is (edge, loop) of every loop that joins two rows, for a column added later.

    ``ends=True`` takes ``lb`` to be the anchors of ``p`` themselves: the row of ``b`` is the
    other end of the loop, not a row that overlaps it (``loci @ loops`` read to the other ends)."""
    anchors = p.anchors
    a, b = np.asarray(p.a), np.asarray(p.b)
    if r is not None:                                       # one window per distinct (chromosome, midpoint)
        (codes, mid), window = _distinct(np.asarray(anchors.codes, np.int64), np.asarray(anchors.centers, np.int64))
        anchors = Loci._new(anchors.assembly, freeze(codes, np.int32), freeze(np.maximum(mid - r, 0)), freeze(mid + r),
                            freeze(np.zeros(len(mid), np.int8)))
        a, b = window[a], window[b]

    def meets(loci):
        rows, end = loci.overlap_pairs(anchors)
        return _csr(np.ones(len(rows), np.int8), end, rows, (len(anchors), len(loci)))

    x = meets(la)
    if ends:
        n = len(anchors)
        y = _csr(np.ones(n, np.int8), np.arange(n), np.arange(n), (n, n))
    else:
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
            for c, v in {**p.cols, **(extra or {})}.items() if np.asarray(v).dtype.kind in "biuf"}
    cols.setdefault("n", np.bincount(edge, minlength=n))
    cis = la.codes[pi] == lb.codes[pj] if la.assembly is lb.assembly else la.chroms[pi] == lb.chroms[pj]
    d = np.full(n, np.inf)
    d[eid] = np.where(cis, np.abs(la.centers[pi] - lb.centers[pj]), np.inf)
    cols.setdefault("d", d)
    return pi, pj, eid, cols, (freeze(np.asarray(edge, np.int64)), freeze(np.asarray(loop, np.int64)))


def _by_column(va, vb):
    import pandas as pd
    left = pd.DataFrame({"k": va, "i": np.arange(len(va))}).dropna(subset=["k"])
    right = pd.DataFrame({"k": vb, "j": np.arange(len(vb))}).dropna(subset=["k"])
    m = left.merge(right, on="k")
    (i, j), _ = _distinct(m.i.to_numpy(np.int64), m.j.to_numpy(np.int64))
    return i, j, np.arange(len(i)), {}


def _by_columns(A: "_Block", ca: str, B: "_Block", cb: str):
    """``_by_column`` of a column of each block, read when the relation is built."""
    return _by_column(A.column(ca), B.column(cb))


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


def _by_rows(pointer, flip: bool):
    p = np.asarray(pointer, np.int64)
    r = np.flatnonzero(p >= 0)
    (i, j), _ = _distinct(*((p[r], r) if flip else (r, p[r])))
    return i, j, np.arange(len(i)), {}


class _Through:
    """``loci @ genome.loops``: a ``Loci`` that is not a block of a genome, seen through a pairs block."""

    __slots__ = ("loci", "name", "filter")

    def __init__(self, loci: Loci, name: str, filter: Optional[str] = None):
        self.loci, self.name, self.filter = loci, name, filter

    def __repr__(self) -> str:
        return f"{self.loci!r} @ {self.name}" + (f" [{self.filter}]" if self.filter else "")

    def where(self, expr: str) -> "_Through":
        """Keep the pairs for which ``expr`` holds, each column written with the pairs block before
        it: ``(loci @ genome.loops).where("loops.d < 5e5")``. The rows of the table are filtered on
        the table itself, before the join."""
        if not isinstance(expr, str):
            raise TypeError(f"where() takes an expression string, not {type(expr).__name__}")
        new = _pair_filter(expr, self.name)
        if new is None:
            raise ValueError(f"where({expr!r}) names no column of the pairs: write each as {self.name}.column, as "
                             f"(loci @ genome.{self.name}).where('{self.name}.d < 5e5'), and filter the rows of the "
                             f"table before the join")
        return _Through(self.loci, self.name, new if self.filter is None else f"({self.filter}) and ({new})")

    def __matmul__(self, other):
        """``loci @ genome.loops @ b``: the table joined through the pairs block to a block of the genome."""
        if not isinstance(other, Chain):
            return NotImplemented
        genome, name = other._genome._with(self.loci)
        return genome[name]._on(genome, (self.name, self.filter))._joined(other._on(genome, other._via))


class Block(TableMixin):
    """Records of your own: a table of records, and where they stand on the genome.

    A ``Loci`` and a ``Pairs`` are already both. ``Block`` is for data that is not: records with
    no position of their own, or several records at one position. ``data`` is the table of
    records (a DataFrame, a dict of columns or a Props; it is kept as a :class:`Table`) and ``at``
    says where they stand::

        gb.Block(hits, at=peaks, rows="peak")                # a column of row numbers of ``peaks`` (-1: none)
        gb.Block(hits, at="cre", rows="peak")                # the same, at a block a genome already has
        gb.Block(calls, at=("chrom", "start", "end"))        # position columns of the table itself
        gb.Block(scores, at=peaks)                           # one record per row of ``peaks``, in order

    Position columns are read once: ``at`` becomes the ``Loci`` of the distinct positions, in the
    order met, and ``rows`` the row of each record's position.

    A block is a table of its records: ``len``, ``columns``, ``b["col"]``, ``b["col"] = values``,
    ``where``, ``take``, ``head``, ``sample``, ``top``, ``attach``, ``indicator``, ``to_pandas``,
    ``to_polars`` and ``to_arrow``; a subset of a block is a block of the same class. With
    positions it meets the other objects where its records stand: ``calls & cre`` keeps the
    records on an element, ``cre & calls`` the elements with a record, ``cre @ calls`` joins them,
    and ``calls.measure(signal)`` reads the signal once per position, one value per record.
    ``calls.dosage`` chooses a number column as the weight of a join: ``(cre @ calls.dosage).array()``.

    ``genome.add("hits", block)`` gives a genome the records as a table block and, unless ``at``
    named a block it has, their positions as a block of loci called ``place`` (``<name>_loci``
    by default). ``key`` names the column that ``genome.hits[value]`` looks up and that other
    tables meet. :class:`Variants` is the block of the alleles of a VCF, ``gb.Variants.read("cohort.vcf.gz")``.

    A class of your own becomes a block by returning one from ``__genomeblock__``::

        class Hits:
            def __genomeblock__(self):
                return gb.Block(self.records, at=self.peaks, rows="peak", key="motif")

        genome.add("hits", Hits(...))
    """

    __slots__ = ("data", "at", "rows", "key", "place", "_label", "_suffix", "_coords")
    __iter__ = None                                         # a table of records, not a sequence of them

    def __init__(self, data, at=None, *, rows=None, key: Optional[str] = None, place: Optional[str] = None):
        if isinstance(at, Pairs):
            raise TypeError("Block(data, at=...): at is where records stand, as a Loci, the name of a block or "
                            "position columns of the table. A Pairs carries its own columns: add them to it "
                            "(pairs[name] = values) and add the Pairs")
        if at is None and (rows is not None or place is not None):
            raise TypeError("Block(data, rows=..., place=...): rows and place describe at=, which is missing")
        if not isinstance(data, (TableMixin, Block)) and (
                isinstance(data, Mapping) or (hasattr(data, "columns") and hasattr(data, "to_numpy"))):
            data = Table(data)
        coords = None
        if isinstance(at, (tuple, list)):                   # position columns of the table itself
            if rows is not None:
                raise TypeError("Block(at=columns) finds the position of each record itself; rows= goes with a "
                                "Loci or the name of a block")
            if not isinstance(data, Table):
                raise TypeError(f"Block(data, at=...) takes a table of columns as data; {type(data).__name__} "
                                f"already sits on the genome, so add it as it is")
            coords = tuple(at)
            at, rows = _positions(data, at)
        self.data, self.at, self.rows, self.key, self.place = data, at, rows, key, place
        self._label = "position"                            # the name of the relation to the positions
        self._suffix = "loci"                               # their block is <name>_loci unless place= names it
        self._coords = coords                               # the position columns at= named

    def _with(self, data: "Table", rows) -> "Block":
        """A block of the same class standing as this one does, with other records."""
        out = object.__new__(type(self))
        out.data, out.at, out.rows, out.key, out.place = data, self.at, rows, self.key, self.place
        out._label, out._suffix, out._coords = self._label, self._suffix, self._coords
        return out

    # ── the table of records ─────────────────────────────────────────────
    def _table(self) -> "Table":
        if not isinstance(self.data, Table):
            raise TypeError(f"{type(self).__name__}(data) holds a {type(self.data).__name__}, not a table of records: "
                            f"use the {type(self.data).__name__} itself")
        return self.data

    def __len__(self) -> int:
        if not isinstance(self.data, Table):
            return len(self.data)
        return len(next(iter(self.data.values()), ()))

    @property
    def columns(self) -> list:
        return list(self._table())

    def _column_of(self, name: str) -> np.ndarray:
        t = self._table()
        if name not in t:
            raise KeyError(f"{type(self).__name__} has no column {name!r}; it has {_names(t)}")
        return t[name]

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
        t = self._table()
        v = values if isinstance(values, np.ndarray) else np.asarray(values)
        if v.ndim == 0:
            v = np.full(len(self), v.item())
        if len(v) != len(self):
            raise ValueError(f"{len(v)} values for {len(self)} records")
        t[key] = v

    def take(self, idx) -> "Block":
        """The records ``idx`` (int array, bool mask, slice or list), as a block of the same class
        standing at the same positions."""
        if isinstance(idx, (int, np.integer, str, tuple)):
            raise TypeError("take: records are an int array, a bool mask, a slice or a list")
        t = self._table()
        if isinstance(idx, list):
            idx = np.asarray(idx, dtype=bool if idx and isinstance(idx[0], (bool, np.bool_)) else np.int64)
        elif not isinstance(idx, slice):
            idx = np.asarray(idx)
        rows = self.rows
        if rows is None and self.at is not None:            # record i stood at position i: say so now
            rows = np.arange(len(self))
        if rows is not None and not isinstance(rows, str):
            rows = np.asarray(rows)[idx]
        return self._with(Table({k: v[idx] for k, v in t.items()}), rows)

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
        return self._with(Table({**self._table(), **new}), self.rows)

    def indicator(self, column: str):
        """``(M, levels)``: the records grouped by the values of ``column`` (``"sample"``), as
        :meth:`Loci.indicator`: ``(cre @ calls).array() @ M`` is elements x samples."""
        from ._ops import indicator
        return indicator(self._column_of(column))

    def to_pandas(self):
        import pandas as pd
        return pd.DataFrame(dict(self._table()))

    def to_arrow(self):
        import pyarrow as pa
        return pa.Table.from_pandas(self.to_pandas(), preserve_index=False)

    def __getattr__(self, name: str):
        """``calls.dosage``: the records with their number column ``dosage`` chosen as the weight of
        a join, ``cre @ calls.dosage``, whose ``array()``, ``sum()`` and ``@ values`` read it."""
        if name.startswith("_") or name in Block.__slots__ or not isinstance(self.data, Table) \
                or name not in self.data:
            raise AttributeError(f"{type(self).__name__!r} object has no attribute {name!r}")
        from ._ops import Weighted, number_column
        number_column(self, name, self.data[name])
        return Weighted(self, name)

    # ── where the records stand ──────────────────────────────────────────
    def _placed(self):
        """``(the Loci the records stand at, the row of each record's position, -1 for none)``;
        None for the rows when record ``i`` stands at row ``i``."""
        at, rows, n = self.at, self.rows, len(self)
        if not isinstance(at, Loci):
            raise TypeError(f"{type(self).__name__}(at={at!r}) stands at a block of a Genome; outside one, at= is a "
                            f"Loci or the position columns of the table" if at is not None else
                            f"{type(self).__name__}(data) stands nowhere: give it positions with at=")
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
        at, p = self._placed()
        if p is None:
            return at.measure(handle, **options) if bins is None else at.profile(handle, bins=bins, **options)
        on = p >= 0
        used, back = np.unique(p[on], return_inverse=True)
        at = at.take(used)
        v = at.measure(handle, **options) if bins is None else at.profile(handle, bins=bins, **options)
        out = np.full((len(p),) + v.shape[1:], np.nan)
        out[on] = v[back]
        return out

    def __repr__(self) -> str:
        at = ("" if self.at is None else f", at={self.at!r}" if isinstance(self.at, str)
              else f", at={type(self.at).__name__}[{len(self.at):,}]")
        key = f", key={self.key!r}" if self.key else ""
        if not isinstance(self.data, Table):
            return f"{type(self).__name__}({type(self.data).__name__}{at}{key})"
        n = len(self)
        return f"{type(self).__name__}({n:,} record{'' if n == 1 else 's'}{at}{key}, columns=[{', '.join(self.columns)}])"


class Variants(Block):
    """The alleles of a VCF: a :class:`Block` of records, one per alternate allele that a sample
    carries, standing at the reference bases it changes, with ``sample`` as the key. Made with
    :meth:`read`; ``genome.add("calls", gb.Variants.read("cohort.vcf.gz"))`` adds the records and
    their positions (``calls_loci``)."""

    __slots__ = ()

    @classmethod
    def read(cls, source, *, samples=None, keep=False, fields=None, within=None, genotypes="alt") -> "Variants":
        """The alleles of a VCF (``.vcf``, ``.vcf.gz``, ``.vcf.bgz``) as a block of records: one
        record per alternate allele that a sample carries, standing at the reference bases it
        changes, with ``sample`` as the key. ``Loci.read`` reads the sites of a VCF, one row per
        line at POS; ``Variants.read`` reads its alleles.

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
        it is a block of its own: added as ``uncalled`` next to the calls,
        ``genome.patients & (genome.uncalled & genome.cre)`` is who was not called there."""
        from .backends.tables import read_vcf_records
        files = source if isinstance(source, Mapping) else {None: source}
        if not files:
            raise ValueError("Variants.read({}): the mapping names no file")
        parts = []
        for name, path in files.items():
            if not os.fspath(path).lower().endswith(_VCF):
                raise ValueError(f"Variants.read reads VCF (.vcf, .vcf.gz, .vcf.bgz); {path} is read with "
                                 f"{_reader_of(path)} not Variants.read")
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
        return cls(records, at=("chrom", "start", "end"), key="sample")


class Table(Props):
    """Records with no position of their own, as an expression table or a sample sheet: columns
    of equal length, each a read-only numpy array. ``data`` is a dict of columns, a DataFrame or
    another table. It is what the genome holds for a table block, so ``genome.add("expr",
    gb.Table.read("expr.tsv"), key="gene_name")`` is ``genome.add("expr", "expr.tsv",
    key="gene_name")``, and ``gb.Block(table, at=...)`` stands its records at positions."""

    __slots__ = ()

    def __init__(self, data):
        if not (isinstance(data, Mapping) or (hasattr(data, "columns") and hasattr(data, "to_numpy"))):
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
        """A ``.tsv``, ``.txt`` or ``.csv`` file (``.gz`` too), read as ``genome.add(name, path)``
        reads it: ``pandas.read_csv`` with a tab (a comma for ``.csv``) as separator unless
        ``sep=`` says otherwise, and ``options`` passed to it."""
        if not os.fspath(path).lower().removesuffix(".gz").endswith(_TABLE):
            raise ValueError(f"Table.read reads .tsv, .txt and .csv (.gz too); {path} is read with "
                             f"{_reader_of(path)} not Table.read")
        return cls(_read_table(path, options))


_VCF = (".vcf", ".vcf.gz", ".vcf.bgz")
_TABLE = (".tsv", ".txt", ".csv")


def _reader_of(path) -> str:
    """The reader that takes a file, by its extension, as a message names it."""
    stem = os.fspath(path).lower().removesuffix(".gz")
    return ("Genes.read" if stem.endswith((".gtf", ".gff", ".gff3")) else
            "Pairs.read" if stem.endswith(".bedpe") else
            "Loci.read" if stem.endswith((".bed", ".narrowpeak", ".broadpeak", ".bedgraph", ".bdg")) else
            "Variants.read (the alleles) or Loci.read (the sites)" if stem.endswith((".vcf", ".vcf.bgz")) else
            "Table.read" if stem.endswith(_TABLE) else
            "genome.add(name, path), which reads a file by its extension,")


def _read_table(path, options: dict):
    """A delimited text file as a DataFrame: a tab separates, a comma for ``.csv``."""
    import pandas as pd
    sep = "," if os.fspath(path).lower().removesuffix(".gz").endswith(".csv") else "\t"
    return pd.read_csv(path, **{"sep": sep, **options})


def _gene_block(G, key: str, window, place: Optional[str]) -> Block:
    """The block a ``Genes`` makes: the gene table, standing at one promoter per gene."""
    frame = G.to_pandas("genes")
    table = {c: frame[c].to_numpy() for c in frame.columns if c not in ("span", "tss")}
    if window is None or window is False:
        return Block(table, key=key)
    windows, row = _promoters(G, window)
    block = Block(table, at=windows, rows=row, key=key, place=place)
    block._label, block._suffix = "promoter", "promoters"
    return block


def _read(path, options: dict):
    """The table a file holds, read by the reader its extension names."""
    name = os.fspath(path).lower()
    name = name[:-3] if name.endswith(".gz") else name
    if name.endswith((".gtf", ".gff", ".gff3")):
        from .genes import Genes
        return Genes.read(path, **options)
    if name.endswith(".bedpe"):
        return Pairs.read(path, **options)
    if name.endswith(_TABLE):
        return _read_table(path, options)
    return Loci.read(path, **options)


def _promoters(G, window):
    """``(windows, row of each gene)``: the distinct promoter windows of an annotation and, per
    gene record, the row of its one promoter.

    A gene's promoter is the window around the start of one transcript: the canonical one when
    isoforms were selected (``Genes.select_isoforms``), else the one with the longest body. A
    gene record without a transcript uses its own start. Two genes that start at the same base
    share one window."""
    rep, T = G.representative(), G.transcripts
    start = np.asarray(G.genes["tss"], np.int64).copy()
    has = rep >= 0
    start[has] = np.asarray(T["tss"], np.int64)[rep[has]]
    distinct, row = np.unique(start, return_inverse=True)
    tss = G.tss.take(distinct)
    if isinstance(window, (int, np.integer)) and not isinstance(window, bool):
        if window < 0:
            raise ValueError(f"promoters= is a number of bases on each side of the start, got {window}")
        return tss.slop(int(window)), row
    try:
        up, down = (operator.index(x) for x in window)
    except (TypeError, ValueError):
        raise TypeError(f"promoters= is a number of bases on each side of the start, or (upstream, downstream), "
                        f"got {window!r}") from None
    if up < 0 or down < 0:
        raise ValueError(f"promoters=(upstream, downstream) are two numbers of bases, got {window!r}")
    minus = tss.strands == 2
    s = np.maximum(np.where(minus, tss.starts - down, tss.starts - up), 0)
    e = np.where(minus, tss.ends + up, tss.ends + down)
    size = tss._sizes_per_row()
    if size is not None:
        over = (size >= 0) & (e > size)
        e[over] = size[over]
    return Loci._new(tss.assembly, tss.codes, freeze(s), freeze(e), tss.strands), row


# ── the genome ─────────────────────────────────────────────────────────────

class Genome:
    """Named blocks on one genome, and how their rows meet.

    A block is set once (:meth:`add`, or ``genome[name] = data``); reading ``genome.name`` or
    ``genome[name]`` gives its rows as a :class:`Chain`, and :meth:`data` returns what was stored.
    ``assembly`` is a label (``"hg19"``): a block whose :class:`~genomeblocks.Assembly` carries
    another name is refused, and two genomes with different labels are not combined."""

    _bare = False                       # a genome of one's own; _Scratch is the private one of an expression

    def __init__(self, name: str, assembly: Optional[str] = None):
        self.name, self.assembly = str(name), assembly
        self._blocks: dict = {}
        self._relations: dict = {}          # (a, b) sorted -> {relation name: _Relation}
        self._measured: dict = {}           # (block, or (a, b, relation name), column) -> its record

    # ── blocks ───────────────────────────────────────────────────────────
    def add(self, name: str, data, *, key: Optional[str] = None, promoters=1000, **read) -> "Genome":
        """Add a block. ``key`` names the column that ``genome[name][value]`` looks values up in, and
        the column other tables meet this one by.

        ``data`` is a ``Loci`` (rows are positions), a ``Pairs`` (rows are two positions), a table
        of columns (a DataFrame, dict or Props, with no position of its own), a ``Genes``, or a
        handle on a file whose values are measured onto the others: a bigWig path (signal), or
        for contacts a ``.cool`` / ``.mcool`` path (a contact matrix) or a ``.pairs`` /
        ``.allValidPairs`` path, gzipped or not (read pairs). The path of another file is read
        first, by the reader its extension names, and ``read`` holds that reader's options:
        ``genome.add("cre", "atac.narrowPeak", keep=["signalValue"])``.

        A ``Genes`` gives two blocks. ``name`` holds the gene records, with ``gene_name`` as the
        key unless ``key`` names another column. ``promoters`` (``<name>_promoters`` for a name
        other than ``"genes"``) holds one window per gene: ``promoters`` bases on each side of
        the start of its transcript, or ``(upstream, downstream)``. The transcript is the
        canonical one when isoforms were selected, else the longest. Gene records have no
        position of their own, so they stand at their promoter wherever a question meets them
        with positions. ``promoters=None`` adds the records alone. A block named ``promoters``
        that is already in the genome is used as it is, when it holds the key column.

        A :class:`Block` is a block of your own: a table of records and the positions they
        stand at, ``genome.add("hits", gb.Block(hits, at="cre", rows="peak"))``. An object whose
        class has a ``__genomeblock__`` method is added as what that method returns."""
        self._free(name)
        if isinstance(data, (str, os.PathLike)) and not _is_bigwig(data) and not _is_contacts(data):
            data = _read(data, read)
        elif read:
            raise TypeError(f"add({name!r}, ...): {_names(read)} {'is an option' if len(read) == 1 else 'are options'} "
                            f"of a file reader, and the data given is not a file the genome reads (a table is added "
                            f"as it is, and a bigWig or contacts path is measured, not read)")
        if type(data).__name__ == "Genes":
            return self._add_genes(name, data, "gene_name" if key is None else key, promoters)
        if not isinstance(data, Block) and hasattr(type(data), "__genomeblock__"):
            made = data.__genomeblock__()                   # a class of the user's that says what block it is
            if hasattr(type(made), "__genomeblock__") or isinstance(made, (str, os.PathLike)):
                raise TypeError(f"add({name!r}, ...): {type(data).__name__}.__genomeblock__() gives a gb.Block, a Loci, "
                                f"a Pairs or a table of columns, not {type(made).__name__}")
            data = made
        if isinstance(data, Block):
            return self._add_block(name, data, key)
        self._put(_Block(name, data, key))
        return self

    def _add_block(self, name: str, B: "Block", key: Optional[str]) -> "Genome":
        """Add the records of a ``Block`` and make them stand at their positions."""
        key = B.key if key is None else key
        if B.at is None:                                    # nothing to stand at: the data alone
            if isinstance(B.data, Block) or type(B.data).__name__ == "Genes":
                raise TypeError(f"add({name!r}, ...): Block(data) holds a table of columns, a Loci or a Pairs, not "
                                f"{type(B.data).__name__}")
            self._put(_Block(name, B.data, key))
            return self
        block = _Block(name, B.data, key)
        if block.kind != "table":
            raise TypeError(f"add({name!r}, ...): Block(data, at=...) takes a table of columns as data; "
                            f"{type(B.data).__name__} already sits on the genome, so add it as it is")
        n, at, rows, place = len(block), B.at, B.rows, B.place
        if isinstance(at, Chain):
            at = at.block
        if isinstance(at, str):
            if at not in self._blocks or self._blocks[at].kind not in _INTERVALS:
                what = f"is {self._blocks[at].says}" if at in self._blocks else "is not a block of the genome"
                raise ValueError(f"add({name!r}, ...): Block(at={at!r}) names a block of positions, and {at!r} {what}")
            if place not in (None, at):
                raise ValueError(f"add({name!r}, ...): Block(at={at!r}, place={place!r}): the positions are the block "
                                 f"{at!r}, which keeps its name")
            place = at
        elif isinstance(at, Loci):
            held = self._name_of(at)
            if held is not None and place not in (None, held):
                raise ValueError(f"add({name!r}, ...): Block(place={place!r}): the positions are the block {held!r} "
                                 f"already, which keeps its name")
            place = held if held is not None else f"{name}_{B._suffix}" if place is None else place
        else:
            raise TypeError(f"add({name!r}, ...): Block(at=...) is a Loci, the name of a block of positions or the "
                            f"position columns of the table, not {type(at).__name__}")
        size = len(self._blocks[place]) if place in self._blocks else len(at)
        if rows is None:
            if n != size:
                raise ValueError(f"add({name!r}, ...): {n:,} records and {size:,} positions; without rows= each record "
                                 f"stands at the position of the same row. Pass rows= (a column of row numbers of "
                                 f"the positions, -1 for none)")
            pointer = np.arange(n, dtype=np.int64)
        else:
            if isinstance(rows, str) and rows not in block.columns():
                raise ValueError(f"add({name!r}, ...): Block(rows={rows!r}) is not a column of the table; it has "
                                 f"{_names(block.columns())}")
            pointer = np.asarray(block.column(rows) if isinstance(rows, str) else rows)
            if pointer.dtype.kind not in "iu" or pointer.shape != (n,) or (n and (pointer.min() < -1
                                                                                  or pointer.max() >= size)):
                raise ValueError(f"add({name!r}, ...): Block(rows=...) holds one row number of the positions per "
                                 f"record ({n:,} records, rows 0 to {size - 1:,}, -1 for none)")
            pointer = pointer.astype(np.int64)
        if place not in self._blocks:
            self._free(place)
            self._put(block)
            self._put(_Block(place, at, None))
        else:
            self._put(block)
        rel = _Relation(name, place, B._label, "rows", partial(_by_rows, pointer, False), (n, size))
        self._relations.setdefault(tuple(sorted((name, place))), {})[rel.name] = rel
        block.place = place
        return self

    def _free(self, name: str) -> None:
        """Refuse a block name that cannot be used or is taken. A name with spaces, or one that is
        an attribute of Genome (``edges``), is a block reached as ``genome["H3K27ac ChIP"]``."""
        if (not isinstance(name, str) or not name.strip() or name != name.strip() or "." in name
                or name == "overlap" or any(c in _SYMBOLS or (c.isspace() and c != " ") for c in name)):
            raise ValueError(f"block name {name!r}: a non-empty string without '.' or any of {_SYMBOLS}, with spaces "
                             f"only between words, and not 'overlap' (the name of the relation by coordinates)")
        if name.startswith("_"):
            raise ValueError(f"block name {name!r}: a name that starts with '_' is kept for Genome itself; choose another")
        if name in self._blocks:
            raise ValueError(f"block {name!r} exists; blocks are set once (relations and chains rest on them)")
        if self._kept_at(name) is not None:
            raise ValueError(f"{name!r} exists: it is the measurement kept on {self._on(self._kept_at(name))}, and a "
                             f"name of the genome is set once")

    def _put(self, block: _Block) -> None:
        named = getattr(getattr(block.data, "assembly", None), "name", None)
        if self.assembly is not None and named is not None and str(named) != str(self.assembly):
            raise ValueError(f"block {block.name!r} is on assembly {named!r}; genome {self.name!r} is on {self.assembly!r}")
        self._blocks[block.name] = block
        block.hold(self.name)

    def _add_genes(self, name: str, G, key: str, promoters) -> "Genome":
        place = "promoters" if name == "genes" else f"{name}_promoters"
        if promoters is None or promoters is False or place not in self._blocks:
            return self._add_block(name, _gene_block(G, key, promoters, place), key)
        P = self._blocks[place]                             # promoters the user set stand as they are
        if P.kind not in _INTERVALS or key not in P.columns():
            raise ValueError(f"block {place!r} is in the genome and cannot stand for the promoters of {name!r}: "
                             f"it needs positions and the column {key!r}. Add the genes with promoters=None, "
                             f"or add them before {place!r}")
        block = _Block(name, _gene_block(G, key, None, None).data, key)
        self._put(block)
        self.relate(name, place, by=key)
        block.place = place
        return self

    def __setitem__(self, name: str, data):
        self.add(name, data)

    def __setstate__(self, state):
        self.__dict__.update(state)
        for block in self._blocks.values():        # a genome read back holds its tables again
            block.hold(self.name)

    def _name_of(self, loci: Loci) -> Optional[str]:
        """The block that holds this very table, or None."""
        return next((name for name, b in self._blocks.items() if b.data is loci), None)

    def _with(self, loci: Loci):
        """``(genome, block name)`` in which ``loci`` is a block: this genome when it already holds that
        very table, else a copy of it with the table added under the name ``loci``. The copy
        shares the blocks and the relations built so far, and what is added to it stays in it."""
        name = self._name_of(loci)
        if name is not None:
            return self, name
        named = getattr(loci.assembly, "name", None)
        if self.assembly is not None and named is not None and str(named) != str(self.assembly):
            raise ValueError(f"the table given is on assembly {named!r}; genome {self.name!r} is on {self.assembly!r}")
        view = self._view()
        name, k = "loci", 1
        while name in view._blocks:
            k += 1
            name = f"loci_{k}"
        view._blocks[name] = _Block(name, loci, None)
        return view, name

    def _view(self) -> "Genome":
        """A copy of the genome that shares its blocks and the relations built so far; what is
        added to the copy stays in it."""
        view = object.__new__(type(self))
        view.__dict__.update(self.__dict__)
        view._blocks = dict(self._blocks)
        view._relations = {k: dict(slot) for k, slot in self._relations.items()}
        view._measured = dict(self._measured)
        return view

    def __getitem__(self, name: str):
        """The rows of a block as a :class:`Chain`; for a handle its ``gb.Signal`` / ``gb.Contacts``,
        named after the block (``genome.hic(resolution=5000)`` is measured with that rule); for a
        kept measurement the thing measured (see :meth:`measure`)."""
        if name not in self._blocks and self._kept_at(name) is not None:
            return self._measurement(name)
        b = self._block(name)
        if b.kind in _DENSE:
            return (Signal if b.kind == "signal" else Contacts)._made(b.data, dict(b.rule), name)
        return Chain._start(self, name, np.ones(len(b), bool))

    def __getattr__(self, name: str) -> "Chain":
        blocks, measured = self.__dict__.get("_blocks"), self.__dict__.get("_measured")
        if blocks is not None and (name in blocks or (measured is not None and self._kept_at(name) is not None)):
            return self[name]
        raise AttributeError(f"{type(self).__name__!r} has no attribute or block {name!r}")

    def __contains__(self, name) -> bool:
        return name in self._blocks or self._kept_at(name) is not None

    def _measurement(self, name: str):
        """A kept measurement as the thing measured: on a block (rows or pairs) the block with the
        column as its weight; on a relation through a pairs block the join weighted by it; on a
        relation of two blocks of their own the join of the two, weighted by it; a profile its
        array, rows by bins."""
        key = self._kept_at(name)
        if isinstance(key, str):
            values = self._blocks[key].extra[name]
            return values if values.ndim > 1 else Chain.__getattr__(self[key], name)
        a, b, via = key
        if via in self._blocks and self._blocks[via].kind == "pairs":
            return self[a] @ Chain.__getattr__(self[via], name) @ self[b]
        join = self[a] @ self[b]
        join._weight = f"{via}.{name}"                      # the column of their relation weighs the join
        return join

    def _block(self, name) -> _Block:
        if name not in self._blocks:
            raise KeyError(f"no block {name!r} in genome {self.name!r}; it has {_names(self._blocks)}")
        return self._blocks[name]

    @property
    def blocks(self) -> dict:
        """``{name: kind}`` in the order the blocks were added. A kind says how a block sits on the
        genome: ``"loci"`` (positions), ``"pairs"`` (two positions), ``"table"`` (no position of its
        own) or ``"handle"`` (a bigWig or a contact matrix, measured onto the others)."""
        return {k: b.word for k, b in self._blocks.items()}

    def data(self, name: str):
        """The object stored as block ``name`` (a Loci, a Pairs, a Props, or bigWig paths)."""
        return self._block(name).data

    def column(self, block, name: str, values, *, overwrite: bool = False) -> "Genome":
        """Add a column of a block: one value per row, kept in the genome, and recorded as set by
        hand in :attr:`measured`.

        ``block`` may be a relation, ``(a, b)`` or ``(a, b, via)``: the column is then one value
        per edge, in the order of :meth:`edges`. A block of records that stand at positions (gene
        records) named in a relation through a pairs block, or with a block it does not meet by
        itself, stands for the block of its positions (``promoters``), as in :meth:`measure`.

        A column of a pairs block is summed per pair of rows in every relation through it, as a
        column of the Pairs file is.

        A name the block (or the relation) already has raises. ``overwrite=True`` replaces the
        column: a chain written before keeps its rows, which were chosen on the old values, and
        its table shows the new ones."""
        self._keep(block, name, values, overwrite, None)
        return self

    def _keep(self, block, name: str, values, overwrite: bool, record: Optional[dict], bins: Optional[int] = None):
        """Keep a column in the genome with its record (None: set by hand). ``bins`` keeps a profile,
        ``bins`` values per row."""
        row = dict.fromkeys(_MEASURED)
        row.update({"kind": "set by hand", "says": "set by hand"} if record is None else record)
        if isinstance(block, tuple):
            r = self._relation(self._standing(block))
            key = (r.a, r.b, r.name)
            if record is None and overwrite:
                self._by_hand(key, name)
            r.set(name, values, overwrite)
            row["on"] = self._on(key)
        else:
            b = self._block(block)
            v = freeze(np.asarray(values))
            if v.shape != ((len(b),) if bins is None else (len(b), bins)):
                raise ValueError(f"column {name!r} of {block!r}: one value per row ({len(b)}), got shape {v.shape}")
            why = _bad_column(name)
            if why:
                raise ValueError(f"column name {name!r}: {why}")
            b.new(name, overwrite)
            key = block
            if record is None:
                self._by_hand(key, name)
            b.extra[name] = v
            for r in self._through(block):                  # each relation through it sums the column
                r.spread(name, v)
            row["on"] = block
        row["column"] = name
        self._measured[(key, name)] = row                   # a replaced column replaces its record

    def _by_hand(self, key, name: str) -> None:
        """Refuse to set by hand a column that is a kept measurement: it is replaced where it was made."""
        if self._measured.get((key, name), {}).get("kind", "set by hand") != "set by hand":
            raise ValueError(f"column {name!r} of {self._on(key)} is the measurement kept as {name!r}; replace it "
                             f"with genome.measure(..., name={name!r}, overwrite=True)")

    def _through(self, pairs: str) -> list:
        """The relations through the pairs block ``pairs`` the genome holds so far."""
        return [r for slot in self._relations.values() for r in slot.values() if r.how == "pairs" and r.name == pairs]

    def _one_meaning(self, place, name: str) -> None:
        """Refuse a column name that would mean two things through one pairs block: a column of the
        pairs block, summed per pair of rows, and a column of a relation through it."""
        if isinstance(place, _Relation):
            if place.how == "pairs" and name in self._blocks[place.name].columns():
                raise ValueError(f"{place.name!r} has a column {name!r}, and in every relation through {place.name!r} "
                                 f"{place.name}.{name} is its sum over the pairs that join two rows. A name means one "
                                 f"thing per pairs block: give the column of the {place} another name (name=...)")
            return
        held = [r for r in self._through(place.name) if name in r.added]
        if held:
            raise ValueError(f"the {held[0]} holds a column {name!r}, so {place.name}.{name} names it in a join "
                             f"through {place.name!r}. A name means one thing per pairs block: give the column of "
                             f"{place.name!r} another name (name=...)")

    def _standing(self, spec, what: Optional[str] = None):
        """``spec``, a relation ``(a, b)`` or ``(a, b, via)``, with a block of records that stand at
        positions replaced by the block of its positions, where the relation is through a pairs
        block or the two blocks do not meet by themselves. With ``what`` (the call, for the
        message) a record that stands at several positions raises, as it does for signal."""
        if not (isinstance(spec, tuple) and len(spec) in (2, 3) and all(isinstance(x, str) for x in spec)
                and spec[0] in self._blocks and spec[1] in self._blocks):
            return spec
        via = spec[2] if len(spec) == 3 else None
        pairs = via in self._blocks and self._blocks[via].kind == "pairs"
        A, B = self._blocks[spec[0]], self._blocks[spec[1]]
        moved = [X for X in (A, B) if X.kind == "table" and X.place is not None]
        if not moved or (not pairs and self._direct(A, B)):
            return spec
        out = tuple(X.place if X in moved else X.name for X in (A, B)) + spec[2:]
        for X in moved if what is not None else ():
            rel, back = self._hop(X.name, X.place)
            many = np.bincount(rel.ends()[1 if back else 0], minlength=len(X)) > 1
            if many.any():
                raise ValueError(f"{what}: {int(many.sum()):,} records of {X.name!r} stand at several positions of "
                                 f"{X.place!r} (the first is row {int(np.flatnonzero(many)[0])}), and no rule says "
                                 f"which a record takes. Measure the positions, genome.measure({out!r}, ...)")
        return out

    def _handle(self, signal):
        """``(block, name)`` of a handle: a block of the genome, or a gb.Signal / gb.Contacts given in
        its place, which goes by the block it came from (``genome.hic(...)``), else by its file name."""
        if isinstance(signal, _Handle):
            return _Block(signal.label, signal, None), signal.label
        return self._block(signal), signal

    @staticmethod
    def _kept(what: str, name: Optional[str], overwrite: bool, rows) -> None:
        """Refuse what cannot be kept: overwrite=True without a name, and a name for chosen rows."""
        if name is None and overwrite:
            raise TypeError(f"{what}(..., overwrite=True) replaces a kept measurement; give its name=")
        if name is not None and rows is not None:
            raise ValueError(f"{what}(..., name={name!r}): the chain holds some rows of its block, and a kept "
                             f"measurement has one value per row of the block. Measure the whole block to keep it, "
                             f"or leave name= out for the values of these rows")

    def _kept_at(self, name) -> Optional[object]:
        """Where the measurement named ``name`` is kept (a block, or ``(a, b, relation)``), or None."""
        return next((key for (key, c), row in self._measured.items() if c == name and row["kind"] != "set by hand"),
                    None)

    def _claim(self, name: str, key, where: str, overwrite: bool) -> None:
        """Refuse a name a measurement on ``key`` cannot be kept under, before any file is read: a
        kept measurement is a name of the genome, so it is unique in it."""
        why = _bad_column(name)
        if why:
            raise ValueError(f"column name {name!r}: {why}")
        if (name == "overlap" or name.startswith("_") or name in dir(Genome) or name in ("name", "assembly")
                or any(c in _SYMBOLS or (c.isspace() and c != " ") for c in name)):
            raise ValueError(f"name {name!r}: a kept measurement is a name of the genome (genome.{name}), so it is "
                             f"not a name Genome uses itself and follows the rule of block names (no {_SYMBOLS}, no "
                             f"leading '_', not 'overlap'); choose another")
        if name in self._blocks:
            raise ValueError(f"name {name!r} is a block of the genome; a kept measurement takes a name of its own")
        at = self._kept_at(name)
        if at is not None and at != key:
            raise ValueError(f"name {name!r} is kept on {self._on(at)}; a name of the genome is kept once, and "
                             f"overwrite=True replaces it on that target only")
        row = self._measured.get((key, name))
        if row is not None and row["kind"] == "set by hand":
            raise ValueError(f"column {name!r} of {where} was set by hand with genome.column; a kept measurement "
                             f"takes another name")

    @staticmethod
    def _on(key) -> str:
        return key if isinstance(key, str) else f"{key[0]} -- {key[1]} by {key[2]}"

    def _target(self, target, what: str):
        """``(block or relation, rows)`` from what ``measure`` and ``profile`` are given: a block name,
        ``(a, b)`` / ``(a, b, via)``, or the chain that is that thing (``genome.cre``,
        ``genome.cre @ genome.loops @ genome.cre``). A chain of some rows of one block gives their
        row numbers; anything else raises."""
        if not isinstance(target, Chain):
            return target, None
        if target._genome is not self:
            raise ValueError(f"{what}(target, ...): the chain is on genome {target._genome.name!r}, this genome is "
                             f"{self.name!r}")
        fix = (f"{what}(target, ...): a target is a block (genome.cre, or 'cre'), a join of two blocks "
               f"(genome.cre @ genome.loops @ genome.cre, or ('cre', 'cre', 'loops')), or some rows of one block "
               f"(genome.cre.where(...)) when nothing is kept; {target._text()} is ")
        if target._via[0] is not None:
            raise ValueError(fix + f"a join left open after {target._via[0]!r}")
        if target._chosen() is not None:
            raise ValueError(fix + f"a join with the weight {target._chosen()}; measure the block or the join as it is")
        if any(target._extra) or any(f[0] == "top" for p in target._pos for f in p.filters):
            raise ValueError(fix + "computed (count, sum or top); measure the block or the join as it is")
        names = [p.block for p in target._pos]
        hops = [h[0] for h in target._hops]
        if len(names) == 1:
            return (names[0], None) if target._whole() else (names[0], target.rows())
        blocks = [self._blocks[n] for n in names]               # records joined to their positions stand for them
        if len(names) > 2 and blocks[0].kind == "table" and blocks[0].place == names[1] and hops[0].how == "rows":
            names, hops = names[1:], hops[1:]
            names[0] = blocks[0].name
        if len(names) > 2 and blocks[-1].kind == "table" and blocks[-1].place == names[-2] and hops[-1].how == "rows":
            names, hops = names[:-1], hops[:-1]
            names[-1] = blocks[-1].name
        if len(names) != 2:
            raise ValueError(fix + f"a route through {len(names)} blocks")
        if target._label is not None or any(p.filters for p in target._pos) or any(h[2] for h in target._hops):
            raise ValueError(fix + "a filtered join: measure the whole relation, then filter it with where()")
        r = hops[0]
        return (names[0], names[1], r.name) if r.how == "pairs" else (names[0], names[1]), None

    def _resolved(self, s: _Block, stat, r, missing):
        """``stat``, ``r`` and ``missing`` as a signal is read: the call's, else the handle's, else the default."""
        rule = s.rule
        return (rule.get("stat", "mean") if stat is None else stat, rule.get("r") if r is None else r,
                rule.get("missing", np.nan) if missing is None else float(missing))

    def _signal_record(self, block, s: _Block, stat, r, missing, bins: int, profile: bool) -> dict:
        files = len(s.data)
        says = f"{stat} of {s.name} ({files} file{'s, averaged' if files > 1 else ''})"
        says += " over each row" if r is None else f", {r:,} bases each side of the midpoint"
        b = self._block(block)
        if b.kind == "table" and b.place is not None:
            says += f", read at {b.place}"
        if not np.isnan(missing):
            says += f", {missing:g} where a file has no data"
        if profile:
            says = f"{bins:,} bin{'' if bins == 1 else 's'} of {says}, - rows read 5' to 3'"
        return {"handle": s.name, "kind": "signal", "stat": stat, "r": r, "missing": missing, "files": files,
                "bins": bins, "says": says}

    def measure(self, target, handle, *, name: Optional[str] = None, stat: Optional[str] = None,
                r: Optional[int] = None, missing: Optional[float] = None, workers: Optional[int] = None,
                resolution: Optional[int] = None, balance=None, share: Optional[bool] = None,
                flank: Optional[int] = None, min_distance: Optional[int] = None,
                overwrite: bool = False, verbose: bool = True) -> np.ndarray:
        """Read a handle: signal on rows, contacts on pairs of rows. The values come back as a new
        array; with ``name=`` they are also kept, as a name of the genome.

        ``target`` is a block, ``genome.cre``, a join of two blocks, ``genome.cre @ genome.loops @
        genome.cre`` or ``genome.cre @ genome.promoters``, or their names, ``"cre"``,
        ``("cre", "cre", "loops")``, ``("cre", "promoters")``. Some rows of one block,
        ``genome.cre.where(...)``, are read alone when nothing is kept. ``handle`` is a handle of
        the genome, ``genome.h3k27ac`` or ``genome.hic(resolution=5000)``, its name, or a
        ``gb.Signal`` / ``gb.Contacts``. Every option is the value given here, else the one the
        handle states, else the default.

        The array has one value per row of a block (or of the rows chosen), per pair of a pairs
        block, or per pair of rows of a relation in the order of :meth:`edges`: what
        :meth:`column` takes. ``name=`` keeps it as a column of the block or the relation, with a
        record of how it was measured in :attr:`measured`, and ``genome.<name>`` gives the measured
        thing: the block with the column as its weight, or the join of the relation weighted by
        it. The name is unique in the genome: the name of a block, of another kept measurement, of
        a column the target has or of an attribute of Genome raises before any file is read, and
        ``overwrite=True`` replaces a kept measurement on the same target.

        **Signal** on a loci block: ``stat`` is a statistic of the bigWig handle (mean, min, max,
        sum, std, coverage; default mean) over the bases of the row, or with ``r`` over the window
        of ``r`` bases on each side of the row's midpoint. A row without data in a file gets
        ``missing`` (NaN by default), and several files are averaged: NaN stays out of the average,
        so with ``missing=0`` a file without data counts as 0. ``workers`` reads in that many
        processes; the default chooses from the number of rows and the cpus this process may use
        (at most 8). The values do not depend on it. Records that stand at positions (gene records
        at their promoter, the records of a :class:`Block`) are read through their positions.

        **Contacts** on a relation give one value per pair of its rows, and on a pairs block one per
        pair, between its two ends. A block of records that stand at positions (gene records) named
        in the relation stands for the block of its positions, so ``("genes", "cre", "loops")`` is
        measured on, and kept on, ``("promoters", "cre", "loops")``. From a contact matrix the value
        is the pixel (bin of one row's midpoint, bin of the other's) of the matrix at
        ``resolution``, as stored: 0 where no pixel is stored. ``balance=True`` multiplies by the
        bins' ``weight`` (or the bin-table column named), and a bin without a valid weight gives
        NaN. ``share=True`` hands each pixel out once: its value is divided equally among the
        edges that fall in it, and an edge whose two rows fall in one bin gets 0.

        From read pairs the value is the number of read pairs between the two rows, as
        :meth:`ReadPairsHandle.count <genomeblocks.backends.readpairs.ReadPairsHandle.count>`
        counts them. An end of a read pair belongs to the row that holds it, else to the nearest
        row within ``flank`` bases, else to no row; ``flank`` has no default, and ``flank=0``
        counts inside the rows only. A cis read pair whose ends are fewer than ``min_distance``
        bases apart (1,000 by default) is left out. The rows of a block must not overlap, and the
        counts are raw.

        A file whose chromosomes are named in another style raises. Rows on chromosomes a file
        lacks get NaN (``missing`` for signal), and 0 from read pairs, with one warning that
        ``verbose=False`` leaves out."""
        block, rows = self._target(target, "measure")
        self._kept("measure", name, overwrite, rows)
        s, shown = self._handle(handle)
        matrix = [k for k, v in (("resolution", resolution), ("balance", balance), ("share", share)) if v is not None]
        reads = [k for k, v in (("flank", flank), ("min_distance", min_distance)) if v is not None]
        if s.kind == "contacts":
            pairs = is_read_pairs(s.data)
            given = [k for k, v in (("stat", stat), ("r", r), ("missing", missing), ("workers", workers))
                     if v is not None]
            wrong = given or (matrix if pairs else reads)
            if wrong:
                of = "a signal handle" if given else "a contact matrix" if pairs else "read pairs"
                own = ("read pairs (its options are flank= and min_distance=)" if pairs else
                       "a contact matrix (its options are resolution=, balance= and share=)")
                raise TypeError(f"{_options(wrong)} of {of}; {shown!r} is a contacts handle on {own}")
            rule = s.rule
            if not pairs:
                return self._measure_contacts(block, s, name, overwrite, verbose, rows,
                                              resolution=rule.get("resolution") if resolution is None else resolution,
                                              balance=rule.get("balance", False) if balance is None else balance,
                                              share=bool(rule.get("share", False) if share is None else share))
            flank = rule.get("flank") if flank is None else flank
            if flank is None:
                raise TypeError(f"measure({block!r}, {shown!r}): read pairs need flank=, since an end of a read "
                                f"pair belongs to the row that holds it, else to the nearest row within flank bases, "
                                f"else to no row; flank=0 counts inside the rows only")
            return self._measure_contacts(block, s, name, overwrite, verbose, rows, flank=flank,
                                          min_distance=rule.get("min_distance", 1000) if min_distance is None
                                          else min_distance)
        if matrix or reads:
            raise TypeError(f"{_options(matrix + reads)} of a contacts handle; {shown!r} is {s.says}")
        if isinstance(block, tuple):
            raise TypeError(f"measure({block!r}, {shown!r}): a relation is measured with a contacts handle "
                            f"(a .cool / .mcool or a .pairs / .allValidPairs path); {shown!r} is {s.says}")
        stat, r, missing = self._resolved(s, stat, r, missing)
        if name is not None:
            self._block(block).new(name, overwrite)
            self._claim(name, block, f"block {block!r}", overwrite)
        values = self._signal(block, s, "measure", 1, r, stat, missing, workers, verbose, rows=rows)[:, 0]
        if name is not None:
            self._keep(block, name, values, overwrite, self._signal_record(block, s, stat, r, missing, 1, False))
        return values

    def profile(self, target, handle, *, bins: int, name: Optional[str] = None, r: Optional[int] = None,
                stat: Optional[str] = None, missing: Optional[float] = None, workers: Optional[int] = None,
                overwrite: bool = False, verbose: bool = True) -> np.ndarray:
        """The signal of every row of a loci block in ``bins`` bins: a new array of (rows, bins).

        The bins split the row, or with ``r`` the window of ``r`` bases on each side of the row's
        midpoint, as :meth:`PyBigToolsHandle.stats_array` splits a window. A row on the ``-``
        strand reads 5' to 3', as the mirror image of a ``+`` row: with ``r`` its window is
        centred on ``(start + end + 1) // 2``, and its bin ``b`` covers the bases
        ``[end - floor(n*(b+1)/bins), end - floor(n*b/bins))`` of its window ``[start, end)`` of
        ``n`` bases, so bin 0 is the window's right end. The target and the handle, ``stat``,
        ``missing``, ``workers``, ``verbose``, the options a handle states, the rule for several
        files and the records read through their positions are those of :meth:`measure`, which
        reads every row unstranded, so ``profile(block, signal, bins=1)[:, 0]`` is the array
        ``measure`` gives for rows read without ``r``, and with ``r`` for every row not on the
        ``-`` strand or with an even ``start + end``.

        ``name=`` keeps the array as a profile of the block, with its record in :attr:`measured`,
        and ``genome.<name>`` and ``chain.column(name)`` give it, rows by bins; ``overwrite=`` is
        that of :meth:`measure`. A profile is not a column of a table, and ``where``, ``sum``,
        ``top`` and a weight on it raise."""
        block, rows = self._target(target, "profile")
        self._kept("profile", name, overwrite, rows)
        s, shown = self._handle(handle)
        if s.kind != "signal":
            raise TypeError(f"profile(block, signal): {shown!r} is {s.says}; a profile is read from a signal "
                            f"handle (a bigWig path)")
        if isinstance(bins, bool) or not isinstance(bins, (int, np.integer)) or bins < 1:
            raise ValueError(f"bins= is a positive number of bins, got {bins!r}")
        stat, r, missing = self._resolved(s, stat, r, missing)
        if name is not None:
            self._block(block).new(name, overwrite)
            self._claim(name, block, f"block {block!r}", overwrite)
        values = self._signal(block, s, "profile", int(bins), r, stat, missing, workers, verbose, stranded=True,
                              rows=rows)
        if name is not None:
            self._keep(block, name, values, overwrite,
                       self._signal_record(block, s, stat, r, missing, int(bins), True), bins=int(bins))
        return values

    def _signal(self, block, s: _Block, what: str, n_bins: int, r, stat, missing, workers, verbose,
                stranded: bool = False, rows: Optional[np.ndarray] = None) -> np.ndarray:
        """(rows, n_bins): the bins of each row of ``block`` read from the signal handle ``s``, a row
        on the ``-`` strand read as :meth:`profile` reads it when ``stranded``. ``rows`` (sorted row
        numbers) reads those rows only, in that order.

        A loci block is read row by row. Records that stand at positions (gene records at their
        promoter, the records of a :class:`Block`) are read through their positions: each record
        takes the values of its position, so two records at one position each get them, and a
        record that stands at none gets ``missing``. A record that stands at several positions
        raises, since no rule says which of them it takes."""
        b = self._block(block)
        if s.kind != "signal" or not (b.kind in _INTERVALS or (b.kind == "table" and b.place is not None)):
            raise TypeError(f"{what}(block, signal): a loci block, or records that stand at positions (gene records, "
                            f"a gb.Block with at=), and a signal handle; got {block!r} ({b.word}) and {s.name!r} "
                            f"({s.word})")
        if b.kind in _INTERVALS:
            return self._read_signal(b.data if rows is None else b.data.take(rows), block, s, n_bins, r, stat,
                                     missing, workers, verbose, stranded)
        rel, back = self._hop(block, b.place)
        rec, pos = rel.ends()[::-1] if back else rel.ends()
        n = len(b)
        if rows is not None:                                # the records asked for, numbered in their order
            keep = np.isin(rec, rows)
            rec, pos, n = np.searchsorted(rows, rec[keep]), pos[keep], len(rows)
        many = np.bincount(rec, minlength=n) > 1
        if many.any():
            first = int(np.flatnonzero(many)[0]) if rows is None else int(rows[np.flatnonzero(many)[0]])
            raise ValueError(f"{what}({block!r}, {s.name!r}): {int(many.sum()):,} records of {block!r} stand at several "
                             f"positions of {b.place!r} (the first is row {first}), and no rule "
                             f"says which a record takes. Measure the positions, genome.{what}({b.place!r}, "
                             f"{s.name!r}), and choose for each record")
        at = self._block(b.place).data
        used = np.unique(pos)
        read = self._read_signal(at.take(used), b.place, s, n_bins, r, stat, missing, workers, verbose, stranded)
        values = np.full((n, n_bins), np.nan if missing is None else float(missing))
        values[rec] = read[np.searchsorted(used, pos)]
        return values

    def _read_signal(self, loci: Loci, block: str, s: _Block, n_bins: int, r, stat, missing, workers,
                     verbose, stranded: bool) -> np.ndarray:
        """(rows, n_bins): the bins of every row of ``loci``, the rows of ``block`` (or of its window
        of ``r`` bases on each side of the midpoint) in each file of ``s``, averaged over the files
        without NaN. ``stranded`` reads a ``-`` row as the mirror image of a ``+`` row."""
        from .backends.bigwig import open_bigwig
        if r is not None and (isinstance(r, bool) or not isinstance(r, (int, np.integer)) or r < 1):
            raise ValueError(f"r= is a positive number of bases, got {r!r}")
        stat = "mean" if stat is None else stat
        missing = np.nan if missing is None else float(missing)
        starts, ends = (loci.starts, loci.ends) if r is None else (loci.centers - r, loci.centers + r)
        chroms = loci.chroms
        minus = np.flatnonzero(np.asarray(loci.strands) == 2) if stranded else np.empty(0, np.int64)
        if r is not None:                                   # a - row centred on (start + end + 1) // 2
            odd = minus[(loci.starts[minus] + loci.ends[minus]) % 2 == 1]
            starts[odd] += 1
            ends[odd] += 1
        width = ends[minus] - starts[minus]
        whole = minus[width % n_bins == 0]                  # bins of one width: the bins of a + row, reversed
        split = minus[width % n_bins != 0]                  # else each bin read as a window of its own
        if len(split):
            k, w, end = np.arange(n_bins), (ends[split] - starts[split])[:, None], ends[split][:, None]
            lo, hi = (end - w * (k + 1) // n_bins).ravel(), (end - w * k // n_bins).ravel()
            rest = np.ones(len(loci), bool)
            rest[split] = False
        on = np.bincount(loci.codes, minlength=len(loci.assembly.names)) if len(loci) else np.zeros(0, np.int64)
        used = loci._used_names()
        per_file = np.empty((len(s.data), len(loci), n_bins))
        for f, path in enumerate(s.data):
            h = open_bigwig(path)
            try:
                known = set(h.chroms())
                lack = _check_names(used, known)            # another naming style raises
                if used and not known.intersection(used):
                    raise ValueError(f"{path}: none of the chromosomes of {block!r} "
                                     f"({_names(sorted(used)[:3])}, ...) is in the file "
                                     f"({_names(sorted(known)[:3])}, ...); rename one side (Loci.rename_chroms)")
                if lack and verbose:                        # stacklevel 4: the call of measure or profile
                    rows = int(sum(on[loci.assembly.code[c]] for c in lack))
                    warnings.warn(f"{rows:,} rows of {block!r} lie on chromosomes {path} lacks "
                                  f"({', '.join(lack[:3])}{', ...' if len(lack) > 3 else ''}): they get "
                                  f"{'NaN' if np.isnan(missing) else missing}", UserWarning, stacklevel=4)
                out = per_file[f]
                if len(split):
                    out[rest] = h.stats_windows(chroms[rest], starts[rest], ends[rest], n_bins=n_bins, stat=stat,
                                                missing=missing, workers=workers)
                    out[split] = h.stats_windows(np.repeat(chroms[split], n_bins), lo, hi, stat=stat,
                                                 missing=missing, workers=workers).reshape(-1, n_bins)
                else:
                    out[:] = h.stats_windows(chroms, starts, ends, n_bins=n_bins, stat=stat, missing=missing,
                                             workers=workers)
                out[whole] = out[whole, ::-1]
            finally:
                h.close()
        if len(per_file) == 1:
            return per_file[0]
        with warnings.catch_warnings(), np.errstate(invalid="ignore"):
            warnings.simplefilter("ignore", RuntimeWarning)  # a row without data in any file stays NaN
            return np.nanmean(per_file, axis=0)

    def _measure_contacts(self, block, s: _Block, name: Optional[str], overwrite, verbose, rows=None,
                          resolution=None, balance=False, share=False, flank=None, min_distance=None) -> np.ndarray:
        from .backends.cooler import open_cooler
        from .backends.readpairs import open_read_pairs
        if isinstance(block, tuple):
            block = self._standing(block, f"measure({block!r}, {s.name!r})")
            r = self._relation(block)
            A, B = self._block(r.a), self._block(r.b)
            for x in (A, B):
                if x.kind not in _INTERVALS:
                    raise TypeError(f"contacts are measured between rows with positions; {x.name!r} of the {r} "
                                    f"is {x.says}")
            if name is not None:
                self._one_meaning(r, name)                  # a sum of the pairs block's column says so first
                r.new(name, overwrite)
                self._claim(name, (r.a, r.b, r.name), f"the {r}", overwrite)
            (i, j), la, lb, what = r.ends(), A.data, B.data, f"edges of the {r}"
        else:
            P = self._block(block)
            if P.kind != "pairs":
                fix = f"; name a relation of it: genome.measure(({block!r}, other), {s.name!r})" \
                    if P.kind in _INTERVALS else ""
                raise TypeError(f"measure(block, contacts): a relation (a, b) or a pairs block, "
                                f"got {block!r} ({P.word}){fix}")
            if name is not None:
                P.new(name, overwrite)
                self._one_meaning(P, name)
                self._claim(name, block, f"block {block!r}", overwrite)
            la = lb = P.data.anchors
            i, j, what = np.asarray(P.data.a), np.asarray(P.data.b), f"rows of {block!r}"
        between = "the two rows" if isinstance(block, tuple) else "the two ends of each pair"
        if is_read_pairs(s.data):
            h = open_read_pairs(s.data)
            values, lacking = h.count(la, i, j, flank=flank, min_distance=min_distance, b=None if lb is la else lb)
            record = {"kind": "contacts (read pairs)", "flank": flank, "min_distance": min_distance,
                      "says": f"read pairs of {s.name} between {between}, flank {flank:,}"
                              + (f", cis pairs under {min_distance:,} bases left out" if min_distance else "") + ", raw"}
            gone = np.zeros(0, bool)
            if lacking and verbose:
                gone = np.isin(la.chroms[i], lacking) | np.isin(lb.chroms[j], lacking)
            if gone.any():                                  # rows in no pair may lie there too: nothing to say
                on = [n for n in lacking if n in set(la.chroms[i][gone]) | set(lb.chroms[j][gone])]
                warnings.warn(f"{int(gone.sum()):,} {what} have an end on chromosomes no read of {h.path} lies on "
                              f"({', '.join(on[:3])}{', ...' if len(on) > 3 else ''}): they get 0",
                              UserWarning, stacklevel=3)
        else:
            with open_cooler(s.data, resolution) as h:
                ba, lacking = h.bins(la)
                bb = ba
                if lb is not la:
                    bb, more = h.bins(lb)
                    lacking = list(dict.fromkeys(lacking + more))
                b1, b2 = ba[i], bb[j]
                off = (b1 < 0) | (b2 < 0)
                if off.any() and verbose:
                    warnings.warn(f"{int(off.sum()):,} {what} have an end on chromosomes {h.path} lacks "
                                  f"({', '.join(lacking[:3])}{', ...' if len(lacking) > 3 else ''}): they get NaN",
                                  UserWarning, stacklevel=3)
                values = h.pixels(b1, b2, balance=balance)
                n_bins, res = h.n_bins, h.resolution
            if share:
                apart = ~off & (b1 != b2)
                key = np.minimum(b1[apart], b2[apart]) * n_bins + np.maximum(b1[apart], b2[apart])
                _, inverse, sharing = np.unique(key, return_inverse=True, return_counts=True)
                values[apart] /= sharing[inverse]
                values[~off & (b1 == b2)] = 0.0
            record = {"kind": "contacts (matrix)", "resolution": res, "balance": balance, "share": share,
                      "says": f"pixel of {s.name} at {res:,} between {between}"
                              + (", each pixel shared among the pairs of rows in it" if share else "")
                              + (", raw" if balance is False else ", balanced" if balance is True
                                 else f", balanced by {balance}")}
        if name is not None:
            self._keep(block, name, values, overwrite, {"handle": s.name, "bins": 1, **record})
        return values if rows is None else values[rows]   # read on every pair: share= hands pixels out among all

    # ── relations ────────────────────────────────────────────────────────
    def relate(self, a, b, by=None, *, rows: Optional[str] = None, r: Optional[int] = None) -> "Genome":
        """Declare how the rows of two blocks meet, where the genome cannot read it from the blocks.

        Nothing needs declaring for overlap (two blocks with positions), for a pairs block (it is
        named where it is used: ``a @ genome.loops @ b``), or for a table with a key and a table
        that holds that column. Declare the rest::

            genome.relate("eqtl", "snps", by="rsid")            # a column both tables hold
            genome.relate("eqtl", "snps", by=("variant", "id"))  # a column of each
            genome.relate("genes", "tss", rows="tss")           # a column of row numbers of the other (-1: none)
            genome.relate("cre", "promoters", by="loops", r=2500) # a pairs block, with a window

        ``by=<pairs block>`` with ``r`` changes how a row meets an end of a pair: it meets it when
        it overlaps the window of ``r`` bases on each side of the end's midpoint. Without ``r`` it
        meets it when it overlaps the end's interval, which is what ``a @ genome.loops @ b`` does
        undeclared. The pairs' numeric columns are summed per pair of rows, with the number of
        pairs ``n`` and the distance ``d`` between the midpoints of the two rows.

        ``a``, ``b`` and ``by`` take block names, or the blocks themselves (``genome.eqtl``). Two
        blocks have one relation of their own, and one more for each pairs block."""
        a, b, by = (x.block if isinstance(x, Chain) else x for x in (a, b, by))
        for x in (a, b):
            if not isinstance(x, str):
                raise TypeError(f"relate(a, b, by=...) takes two blocks of the genome (their names, or genome.a and "
                                f"genome.b), not {type(x).__name__}")
            if any(c in x for c in _SYMBOLS):
                raise ValueError(f"relate({x!r}): a relation is declared with two block names and by=, as "
                                 f"genome.relate('eqtl', 'snps', by='id'); overlap and pairs blocks need no declaration")
        key, rel = self._declare(a, b, by=by, rows=rows, r=r)
        slot = self._relations.setdefault(key, {})
        old = slot.get(rel.name)
        if old is not None and not old.auto:
            raise ValueError(f"{a!r} and {b!r} are already related by {rel.name!r}")
        for x in ([old] if old is not None else [x for x in slot.values() if x.how != "pairs"] if rel.how != "pairs"
                  else []):
            if x.added:                                     # a declaration would replace the relation that holds them
                raise ValueError(f"the {x} already holds {_names(x.added)}, set or measured on it; declare a "
                                 f"relation before columns are added to it")
        if rel.how != "pairs":
            taken = [x.name for x in slot.values() if x.how != "pairs" and not x.auto]
            if taken:
                raise ValueError(f"{a!r} and {b!r} already meet by {taken[0]!r}: two blocks have one relation of "
                                 f"their own, and one more for each pairs block")
            for name in [n for n, x in slot.items() if x.how != "pairs"]:
                del slot[name]                              # the relation read from the blocks gives way
        slot[rel.name] = rel
        return self

    def _own(self, A: _Block, B: _Block):
        """What ``by=`` is when nothing was declared: how two blocks meet by themselves."""
        if A.kind in _INTERVALS and B.kind in _INTERVALS:
            return "overlap"
        for P, X in ((A, B), (B, A)):
            if P.kind == "pairs":
                raise ValueError(f"the pairs block {P.name!r} joins two blocks and has no rows to test by itself: "
                                 f"write genome.{X.name} @ genome.{P.name} @ b, or (genome.{X.name} @ genome.{P.name}) & b")
        keys = []
        if B.key is not None and B.key in A.columns():
            keys.append(B.key)
        if A.key is not None and A.key in B.columns() and A.key not in keys:
            keys.append(A.key)
        if len(keys) == 1:
            return keys[0]
        if keys:
            raise ValueError(f"{A.name!r} and {B.name!r} can meet by {_names(keys)}; say which: "
                             f"genome.relate({A.name!r}, {B.name!r}, by=...)")
        raise ValueError(f"{A.name!r} ({A.word}) and {B.name!r} ({B.word}) do not meet by themselves: two blocks "
                         f"with positions meet by overlap, and a table with a key meets a table that holds that "
                         f"column. Declare the column: genome.relate({A.name!r}, {B.name!r}, by=...)")

    def _direct(self, A: _Block, B: _Block) -> bool:
        """Whether two blocks meet without going through the promoters of one of them."""
        slot = self._relations.get(tuple(sorted((A.name, B.name))), {})
        if any(x.how != "pairs" for x in slot.values()):
            return True
        try:
            self._own(A, B)
        except ValueError:
            return False
        return True

    def _named(self, a: str, b: str) -> bool:
        """Whether a relation was declared for two blocks (pairs blocks aside)."""
        return any(x.how != "pairs" and not x.auto for x in self._relations.get(tuple(sorted((a, b))), {}).values())

    def _declare(self, a: str, b: str, by=None, rows=None, r=None, auto: bool = False):
        """``((a, b) sorted, relation)`` of one relation, checked and not yet added to the genome."""
        A, B = self._block(a), self._block(b)
        if by is not None and rows is not None:
            raise ValueError(f"relate({a!r}, {b!r}): give by= or rows=, not both")
        pairs = isinstance(by, str) and by in self._blocks and self._blocks[by].kind == "pairs"
        if r is not None:
            if not pairs:
                raise ValueError(f"relate({a!r}, {b!r}): r= is the window around the ends of a pairs block "
                                 f"(by=<pairs block>)")
            if isinstance(r, bool) or not isinstance(r, (int, np.integer)) or r < 1:
                raise ValueError(f"r= is a positive number of bases, got {r!r}")
        shape = (len(A), len(B))

        def intervals(what):
            for x in (A, B):
                if x.kind not in _INTERVALS:
                    fix = (f"; a table with chrom, start and end columns is added as Loci.from_frame(table)"
                           if x.kind == "table" and {"chrom", "start", "end"} <= set(x.columns()) else "")
                    raise TypeError(f"{what} joins rows that have positions; {x.name!r} is {x.says}{fix}")

        if pairs:
            intervals(f"the pairs block {by!r}")
            P = self._blocks[by]
            name, how = by, "pairs"
            build = partial(_by_pairs, A.data, B.data, P.data, a == b, r, P.extra)
        elif a == b:
            raise ValueError(f"{a!r} meets itself only through a pairs block: genome.{a} @ genome.loops @ genome.{a}")
        elif rows is not None:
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
            build = partial(_by_rows, p, holder is B)
        else:
            if by is None:
                by = self._own(A, B)
            if by == "overlap":
                intervals("overlap")
                name, how = "overlap", "overlap"
                build = partial(_by_overlap, A.data, B.data)
            else:
                if isinstance(by, str):
                    ca = cb = by
                elif isinstance(by, (tuple, list)) and len(by) == 2 and all(isinstance(c, str) for c in by):
                    ca, cb = by
                else:
                    raise TypeError(f"by= is 'overlap', a pairs block, a column both blocks hold, or a column of "
                                    f"each as (column of {a!r}, column of {b!r}); got {by!r}")
                for x, c in ((A, ca), (B, cb)):
                    if c not in x.columns():
                        what = f" ({by!r} is {self._blocks[by].says}, not a pairs block)" \
                            if isinstance(by, str) and by in self._blocks else ""
                        raise ValueError(f"by={by!r}: block {x.name!r} has no column {c!r}{what}; it has "
                                         f"{_names(x.columns())}")
                name, how = (ca if ca == cb else f"{ca}={cb}"), "column"
                build = partial(_by_columns, A, ca, B, cb)
        rel = _Relation(a, b, name, how, build, shape)
        rel.auto = auto
        return tuple(sorted((a, b))), rel

    @property
    def relations(self) -> list:
        """``(a, b, name)`` of every relation that was declared, in the order declared. The
        relations the genome reads from its blocks (overlap, a key column, a pairs block named in
        a question) are not listed: they exist whether or not a question has used them."""
        return [(r.a, r.b, r.name) for slot in self._relations.values() for r in slot.values() if not r.auto]

    def _relation(self, spec) -> _Relation:
        """The relation named by ``(a, b)`` or ``(a, b, via)``, built."""
        if not isinstance(spec, tuple) or len(spec) not in (2, 3) or not all(isinstance(x, str) for x in spec):
            raise TypeError(f"a relation is named (a, b) or (a, b, via) with block names, got {spec!r}")
        self._block(spec[0])
        return self._hop(spec[0], spec[1], spec[2] if len(spec) == 3 else None)[0]._edges()

    def edges(self, a: str, b: str, via: Optional[str] = None):
        """A relation as a DataFrame, one row per pair of rows that meet: the row of ``a``, the row
        of ``b`` and the columns of the pair. ``via`` names a pairs block. The two row columns are named after the blocks. A block related to itself
        gives ``name`` and ``name_2``, the lower row first."""
        import pandas as pd
        r = self._relation((a, b) if via is None else (a, b, via))
        i, j = r.ends() if r.a == a else r.ends()[::-1]
        return pd.DataFrame({a: i, (b if b != a else f"{b}_2"): j, **r.cols})

    def array(self, a: str, b: str, via: Optional[str] = None, weight: Optional[str] = None) -> sp.csr_array:
        """A relation as a scipy sparse array (``csr_array``) over (rows of ``a``, rows of ``b``): 1
        for every edge, or the edge column ``weight``. A block related to itself gives a symmetric
        array."""
        r = self._relation((a, b) if via is None else (a, b, via))
        if weight is not None and weight not in r.cols:
            raise ValueError(f"the {r} has no edge column {weight!r}; it has {_names(r.cols)}")
        m = r.mat(r.a != a).astype(np.float64 if weight is not None else np.int8)
        m.data = np.asarray(r.cols[weight], float)[m.data.astype(np.int64) - 1] if weight is not None \
            else np.ones(len(m.data), np.int8)
        return m

    def _hop(self, x: str, y: str, via: Optional[str] = None):
        """The relation between two blocks and whether it is walked from its ``b`` side.

        ``via`` names a pairs block. Without it the relation is the one declared for the two
        blocks, else the one they have by themselves (overlap, or a key column). A relation that
        was not declared is built the first time it is asked for, and kept."""
        self._block(x), self._block(y)
        key = tuple(sorted((x, y)))
        slot = self._relations.get(key, {})
        if via is not None and via in self._blocks and self._blocks[via].kind != "pairs":
            raise TypeError(f"{via!r} is {self._blocks[via].says}, not a pairs block: rows are joined through pairs "
                            f"of positions (a Pairs)")
        if via is not None and via not in self._blocks:
            r = self._hop(x, y)[0]                          # the relation of their own, asked for by its name
            if r.name != via:
                raise ValueError(f"{x!r} and {y!r} are not related by {via!r}: they meet by {r.name!r}, or through "
                                 f"a pairs block")
        elif via is not None:
            r = slot.get(via)
            if r is None:
                r = self._declare(x, y, by=via, auto=True)[1]
                self._relations.setdefault(key, {})[via] = r
        else:
            plain = [q for q in slot.values() if q.how != "pairs"]
            r = next((q for q in plain if not q.auto), plain[0] if plain else None)
            if r is None:
                if x == y:
                    pairs = [k for k, b in self._blocks.items() if b.kind == "pairs"]
                    raise ValueError(f"{x!r} meets itself only through a pairs block ({_names(pairs)}): name it, as "
                                     f"genome.{x} @ genome.loops @ genome.{x}, or ({x!r}, {x!r}, 'loops') for a relation")
                r = self._declare(x, y, auto=True)[1]
                self._relations.setdefault(key, {})[r.name] = r
        return r, r.a != x

    def __repr__(self) -> str:
        head = f"Genome {self.name!r}" + (f" ({self.assembly})" if self.assembly else "")
        lines = [f"{head}: {len(self._blocks)} blocks" + (f", {len(self.relations)} declared relation"
                                                           f"{'' if len(self.relations) == 1 else 's'}"
                                                           if self.relations else "")]
        width = max([14, *map(len, self._blocks)])          # the names in one column, however long
        for k, b in self._blocks.items():
            file, sep, group = b.data.partition("::") if b.kind == "contacts" else ("", "", "")
            kind = "contacts (read pairs), " if is_read_pairs(file) else "contacts (matrix), "
            rows = (f"signal, {len(b.data)} file(s)" if b.kind == "signal" else kind + os.path.basename(file)
                    + sep + group if b.kind == "contacts" else f"{len(b):,} rows")
            lines.append(f"  {k:<{width}} {b.word:<10} {rows}" + _rule_text(b.rule) + (f"  key={b.key}" if b.key else ""))
            lines += [f"    {c}  {row['says']}" for (on, c), row in self._measured.items() if on == k]
        held = [on for on, _ in self._measured if isinstance(on, tuple)]
        for a, b, n in list(dict.fromkeys(self.relations + held)):     # a relation that holds columns is listed
            lines.append(f"  {a} -- {b}  by {n}")
            lines += [f"    {c}  {row['says']}" for (on, c), row in self._measured.items() if on == (a, b, n)]
        return "\n".join(lines)

    @property
    def measured(self):
        """How each column added through the genome was made: a DataFrame with one row per column,
        in the order added (a replaced column keeps its place). ``on`` is the block, or the
        relation as ``a -- b by via``; ``handle`` and ``kind`` say what was read (``signal``,
        ``contacts (matrix)``, ``contacts (read pairs)``, or ``set by hand`` for
        :meth:`column`); ``stat``, ``r``, ``missing``, ``files``, ``bins``, ``resolution``,
        ``balance``, ``share``, ``flank`` and ``min_distance`` are the options used, the defaults
        filled in (None where an option does not apply); ``says`` is the recipe as one sentence."""
        import pandas as pd
        return pd.DataFrame(list(self._measured.values()), columns=list(_MEASURED))

    def _elsewhere(self, via: str, column: str, x: str, y: str) -> Optional[str]:
        """Why ``via.column`` is not a column of the join of ``x`` and ``y`` through ``via``, when it is
        a column of other relations through it; None when it is not."""
        held = [r for r in self._through(via) if column in r.added]
        if not held:
            return None
        row = self._measured.get(((held[0].a, held[0].b, via), column), {})
        if row.get("handle") is None:
            call = f"genome.column(({x!r}, {y!r}, {via!r}), {column!r}, values)"
        else:
            options = {"contacts (matrix)": ("resolution", "balance", "share"),
                       "contacts (read pairs)": ("flank", "min_distance")}.get(row["kind"], ())
            stated = "".join(f", {k}={row[k]!r}" for k in options if row[k] is not None and row[k] is not False
                             and not (k == "min_distance" and row[k] == 1000))
            call = f"genome.measure(({x!r}, {y!r}, {via!r}), {row['handle']!r}{stated}, name=...)"
        return (f"{via}.{column} is a column of the pairs of rows of {'; '.join(f'{r.a!r} and {r.b!r}' for r in held)} "
                f"joined through {via!r}, not of those of {x!r} and {y!r}. Measure it between the blocks of this "
                f"join under a name of its own: {call}")


# ── the private genome of an expression between objects ───────────────────

def _one_region(x) -> Loci:
    """A region string or a Locus as a table of one row."""
    from .locus import Locus
    return Loci.from_records([Locus.parse(x)])


def _is_genes(x) -> bool:
    return type(x).__name__ == "Genes"


class _Scratch(Genome):
    """The private genome of one expression between objects that are in no genome
    (``cre @ loops @ cre``, ``cre.measure(signal)``). Its blocks are the objects themselves, held
    by reference and left free to change. A block is named by its kind, ``loci``, ``pairs``,
    ``genes`` (with its ``promoters``) or ``records`` (a :class:`Block`, with its ``positions``),
    and ``_2``, ``_3`` for the next object of that kind. Each expression makes its own; nobody
    else sees it, and it goes with its result."""

    _bare = True

    def __init__(self):
        super().__init__("join")
        self._objects, self._base = {}, {}               # block -> the object it is; block -> its kind

    def _put(self, block: _Block) -> None:
        self._blocks[block.name] = block                 # the objects stay the user's: nothing is held

    def _view(self) -> "_Scratch":
        view = super()._view()
        view._objects, view._base = dict(self._objects), dict(self._base)
        return view

    def _held(self, obj) -> Optional[str]:
        """The block that is this very object, or None."""
        name = next((n for n, o in self._objects.items() if o is obj), None)
        return self._name_of(obj) if name is None and isinstance(obj, Loci) else name

    def _fresh(self, base: str) -> str:
        name, k = base, 1
        while name in self._blocks:
            k += 1
            name = f"{base}_{k}"
        return name

    def _add_object(self, obj) -> str:
        """Add an object as a block of its kind and return the block's name."""
        if isinstance(obj, Loci):
            kind = "loci"
        elif isinstance(obj, Pairs):
            kind = "pairs"
        elif _is_genes(obj):
            kind = "genes"
        elif isinstance(obj, Block):
            kind = "records"
        else:
            raise TypeError(f"a Loci, a Pairs, a Genes, a gb.Block, a Locus or a region string, not "
                            f"{type(obj).__name__}")
        name = self._fresh(kind)
        if kind == "genes":                                  # gene records stand at one promoter each
            self._add_genes(name, obj, "gene_name", 1000)
            self._base[self._blocks[name].place] = "promoters"
        elif kind == "records":                              # records stand at their positions
            self._add_block(name, obj, None)
            place = self._blocks[name].place
            if place is not None and place not in self._base:
                self._base[place] = "positions"
                if isinstance(obj.at, Loci):
                    self._objects[place] = obj.at
        else:
            self._put(_Block(name, obj, None))
        self._objects[name], self._base[name] = obj, kind
        return name

    def _adding(self, obj):
        """``(genome, block name)`` in which ``obj`` is a block: this genome when it already holds
        that very object, else a copy with it added. A Locus or a region string is a table of one row."""
        if isinstance(obj, str) or (not isinstance(obj, (Loci, Pairs, Block)) and not _is_genes(obj)
                                    and hasattr(obj, "chrom") and hasattr(obj, "start")):
            obj = _one_region(obj)
        name = self._held(obj)
        if name is not None:
            return self, name
        view = self._view()
        return view, view._add_object(obj)

    def _with(self, loci: Loci):
        return self._adding(loci)

    def _as_object(self, chain: "Chain"):
        """The rows a chain holds as the object they are rows of (a Loci, a Pairs, a Genes or a
        ``gb.Block``), with its columns; a chain whose rows are of no such object comes back as it is."""
        obj = self._objects.get(chain.block)
        if obj is None:
            return chain
        return obj.take(chain.mask())


# ── chains ───────────────────────────────────────────────────────────────

class _Pos:
    """One block on a chain's route, the filters applied while standing on it, and the column of
    the block chosen as the weight of the join (``genome.calls.dosage``), if any."""
    __slots__ = ("block", "filters", "weight")

    def __init__(self, block: str, filters: tuple, weight: Optional[str] = None):
        self.block, self.filters, self.weight = block, filters, weight


class _Result:
    """A chain's rows at every block of its route: the rows selected walking forward, the rows on
    a complete route, the columns computed on the way, and the row order of the last ``top``."""
    __slots__ = ("forward", "alive", "extra", "order")

    def __init__(self, forward, alive, extra, order):
        self.forward, self.alive, self.extra, self.order = forward, alive, extra, order


class Chain(FrameTable):
    """Rows of one block, or the pairs of rows of two blocks that meet.

    ``genome.cre`` is a chain: every row of the block. ``where`` and ``chain[key]`` keep some of
    its rows. Three operators combine it with another block, each with a method of the same
    meaning:

    - ``a & b`` (``a.having(b)``) keeps the rows of ``a`` that meet a row of ``b``;
    - ``a - b`` (``a.lacking(b)``) keeps the rows of ``a`` that meet none;
    - ``a @ b`` (``a.join(b)``) is the pairs of rows that meet. ``count``, ``sum``, ``max``,
      ``min`` and ``mean`` reduce it to one value per row of ``a``, ``a @ b @ c`` walks on, and
      ``collect`` gives the routes. ``(a @ b) @ values`` is the product of the join's
      :meth:`array` with a numpy array.

    ``a | b`` (``a.either(b)``) is the rows of either and ``a ^ b`` the rows of either that the
    other does not match. The result of ``&``, ``-``, ``|`` and ``^`` is always rows of the block
    on the left.

    A pairs block is named where rows meet through it: ``a @ genome.loops @ b``. Left open,
    ``a @ genome.loops`` is ``a`` seen through its pairs: ``(a @ genome.loops) & b`` and
    ``a & b @ genome.loops`` both keep the rows of ``a`` that a pair joins to a row of ``b``.

    Every step returns a new chain and computes its rows there and then: a wrong block or column
    name raises on the line that names it. A chain is a value. It holds the rows it had when it
    was built, so a column the genome gains or replaces later shows in a chain written after that
    and leaves the rows of an earlier one as they were.

    A chain is a table. It prints, has ``len``, ``columns`` and ``head``, and goes out through
    :meth:`to_pandas`, ``to_polars``, ``to_arrow`` and the dataframe protocols. A chain of rows
    is the table of those rows. A join is the table of its pairs: the row of the block it starts
    from, the row of the block it ends on, and the columns of the pair. :meth:`rows` gives row
    numbers and :meth:`collect` the routes through every block of a longer join."""

    # _pos: the blocks of the route, the filters applied on each and the column chosen as the weight
    # on one of them. _weight: the column of a pairs block chosen as the weight, as "loops.score".
    # _hops: per hop the relation, its direction, its edge filter and the two matrices it had when
    # the hop was written.
    # _fwd, _extra, _order: per block the rows selected walking forward, the computed columns and
    # the order of the last top(). _label: what the rows of the first block are, when not a block.
    # _shut: a join of objects left open on a pairs block (cre @ loops), closed on the other ends of the pairs.
    __slots__ = ("_genome", "_pos", "_hops", "_fwd", "_extra", "_order", "_label", "_via", "_weight", "_res",
                 "_shut")
    __iter__ = None                                         # a chain is a table, not a sequence of rows

    def __init__(self, genome: Genome, pos: tuple, hops: tuple, fwd: tuple, extra: tuple, order: tuple,
                 label: Optional[str] = None, via: tuple = (None, None), weight: Optional[str] = None):
        self._genome, self._pos, self._hops, self._via, self._weight = genome, pos, hops, via, weight
        self._fwd, self._extra, self._order, self._label = fwd, extra, order, label
        self._res = self._shut = None

    @classmethod
    def _start(cls, genome: Genome, block: str, mask: np.ndarray, extra: Optional[dict] = None,
               label: Optional[str] = None) -> "Chain":
        return cls(genome, (_Pos(block, ()),), (), (mask,), (extra or {},), (None,), label)

    def _on(self, genome: Genome, via: tuple = (None, None)) -> "Chain":
        """This chain on another genome that holds the same blocks, or with another relation mark."""
        return Chain(genome, self._pos, self._hops, self._fwd, self._extra, self._order, self._label, via,
                     self._weight)

    # ── a join of objects (no Genome) ────────────────────────────────────
    def _open(self) -> bool:
        """Whether the chain is a join of objects left open on a pairs block, ``cre @ loops``."""
        return self._genome._bare and self._via[0] is not None

    def _closed(self) -> "Chain":
        """``cre @ loops`` read to the other ends of the pairs: a join of the rows of ``cre`` and the
        anchors of ``loops``, an anchor being the end opposite the one a row meets. Made once."""
        if self._shut is None:
            via, edge = self._via
            view = self._genome._view()
            P = view._block(via)
            anchors = P.data.anchors
            name = view._name_of(anchors)
            if name is None:
                name = view._fresh("anchors")
                view._put(_Block(name, anchors, None))
                view._objects[name], view._base[name] = anchors, "anchors"
            here = self._on(view)
            A = view._block(here.block)
            r = _Relation(A.name, name, via, "pairs",
                          partial(_by_pairs, A.data, anchors, P.data, False, None, P.extra, True),
                          (len(A), len(anchors)))
            r.auto = True
            view._relations.setdefault(tuple(sorted((A.name, name))), {})[via] = r
            self._shut = here._step(name, r, r.a != A.name, edge)
        return self._shut

    def _pair_edges(self):
        """``(row of the first step, row of the second, edge)`` of every joined pair of a join of two
        steps, in the order of :meth:`collect`."""
        if len(self._pos) != 2:
            raise ValueError(f"a value per joined pair is read on a join of two steps; this join walks "
                             f"{len(self._pos)} ({', '.join(self._labels())})")
        m = (self._mat(0) @ _diag(self._run().alive[1])).tocsr()
        m.eliminate_zeros()
        m.sort_indices()
        at = self._ordered(0)
        n = np.diff(m.indptr)[at]
        pick = _ranges(m.indptr[at], n)
        return np.repeat(at, n), m.indices[pick].astype(np.int64), (m.data[pick] - 1).astype(np.int64)

    def __setitem__(self, name: str, values) -> None:
        """``join[name] = values``: a column of a join of objects, one value per joined pair in the
        order of :meth:`collect`. ``sum(name)``, ``where`` and ``collect`` read it, as a join made
        from this one does. A pair of a table with itself is one pair, so its two orientations
        take one value."""
        if not self._genome._bare:
            raise TypeError("a chain of a genome takes a column through the genome: "
                            "genome.column((a, b, via), name, values)")
        c = self._closed() if self._open() else self
        why = _bad_column(name)
        if why:
            raise ValueError(f"column name {name!r}: {why}")
        _, _, edge = c._pair_edges()
        v = np.asarray(values)
        if v.shape != (len(edge),):
            raise ValueError(f"join[{name!r}] = values: one value per joined pair ({len(edge):,}), got shape {v.shape}")
        r = c._hops[0][0]
        full = np.full(r.n_edges, np.nan) if v.dtype.kind in "biuf" else np.full(r.n_edges, None, object)
        full[edge] = v
        if r.a == r.b:
            same = full[edge] == v
            if v.dtype.kind == "f":
                same |= np.isnan(v) & np.isnan(full[edge])
            if not np.all(same):
                raise ValueError(f"join[{name!r}] = values: a pair of a table with itself is one pair, and "
                                 f"its two orientations are given two values (the first at row "
                                 f"{int(np.flatnonzero(~same)[0])} of collect())")
        r.set(name, full, overwrite=True)

    def measure(self, handle, **options) -> np.ndarray:
        """The contacts between the two rows of each joined pair of a join of objects, in the order
        of :meth:`collect`: ``(pro @ loops @ cre).measure(gb.Contacts.read("hic.mcool"))``.
        ``handle`` is a ``gb.Contacts`` or a path, and the options are those of
        :meth:`Genome.measure` for contacts. Nothing is kept: ``join[name] = join.measure(...)``
        keeps it."""
        if not self._genome._bare:
            raise TypeError("a chain of a genome is measured with genome.measure(chain, handle)")
        from ._ops import as_handle, no_keeping
        no_keeping(options)
        c = self._closed() if self._open() else self
        _, _, edge = c._pair_edges()
        r = c._hops[0][0]
        spec = (r.a, r.b, r.name) if r.how == "pairs" else (r.a, r.b)
        return c._genome.measure(spec, as_handle(handle), **options)[edge]

    def _bare_expr(self, expr: str) -> str:
        """An expression over a join of objects, its bare names written as the chain reads them: a
        column of the pairs of the last join as ``pairs.column``, ``label.column`` of the last step
        as the bare column. A name of both needs its step."""
        labels = self._labels()
        if self._via[0] is not None:
            rel = self._via[0]
            pair = set(self._genome._block(rel).columns()) | {"n", "d"}
        elif self._hops:
            rel = self._hops[-1][0].name
            pair = set(self._hops[-1][0]._edges().cols)
        else:
            return expr
        own = set(self._genome._block(self.block).columns()) | set(self._extra[-1])
        text, held = _unquote(expr)

        class Bare(ast.NodeTransformer):
            def visit_Attribute(self, node):
                if isinstance(node.value, ast.Name) and held.get(node.value.id, node.value.id) == labels[-1]:
                    return ast.copy_location(ast.Name(id=node.attr, ctx=ast.Load()), node)
                return self.generic_visit(node)

            def visit_Name(self, node):
                name = held.get(node.id, node.id)
                if name in pair and name in own:
                    raise ValueError(f"where({expr!r}): {name!r} is a column of {labels[-1]!r} and of the pairs "
                                     f"{rel!r}; write {labels[-1]}.{name} or {rel}.{name}")
                if name in pair:
                    return ast.copy_location(ast.Attribute(value=ast.Name(id=rel, ctx=ast.Load()), attr=node.id,
                                                           ctx=ast.Load()), node)
                return node

        return _requote(ast.unparse(Bare().visit(ast.parse(text, mode="eval"))), held)

    def _rows_of(self, chain: "Chain"):
        """What ``&`` and ``-`` give: on a join of objects the rows as the object they are rows of."""
        return chain._genome._as_object(chain) if chain._genome._bare else chain

    # ── building ─────────────────────────────────────────────────────────
    def _filtered(self, f: tuple) -> "Chain":
        last = self._pos[-1]
        mask, order = self._apply(self._genome._block(last.block), f, self._fwd[-1], self._extra[-1], self._order[-1])
        return Chain(self._genome, self._pos[:-1] + (_Pos(last.block, last.filters + (f,), last.weight),), self._hops,
                     self._fwd[:-1] + (mask,), self._extra, self._order[:-1] + (order,), self._label, self._via,
                     self._weight)

    @property
    def block(self) -> str:
        """The block the chain stands on."""
        return self._pos[-1].block

    def where(self, expr: Optional[str] = None, **equals) -> "Chain":
        """Keep the rows for which ``expr`` holds: an expression over the block's columns
        (``"h3k27ac > 10 and chrom == 'chr8'"``). ``column=value`` keywords test equality.

        On a join the rows are those of the block it ends on. An expression that names the
        columns of the joined pairs filters the pairs instead, each written with the pairs block
        (or the relation) before it: ``(a @ genome.loops @ b).where("loops.d < 5e5 and loops.score > 3")``."""
        if expr is None and not equals:
            raise ValueError("where() needs an expression or column=value keywords")
        c = self
        if expr is not None:
            if not isinstance(expr, str):
                raise TypeError(f"where() takes an expression string, not {type(expr).__name__}")
            if self._genome._bare:                          # a join of objects: bare names of its pairs
                expr = self._bare_expr(expr)
            via, old = self._via
            if via is not None and _pair_filter(expr, via) is not None:     # an open join: its pairs, when it closes
                new = _pair_filter(expr, via)
                c = c._on(c._genome, (via, new if old is None else f"({old}) and ({new})"))
            else:
                pairs = _pair_filter(expr, self._hops[-1][0].name) if self._hops else None
                c = c._edges_where(pairs) if pairs is not None else c._filtered(("expr", expr))
        return c._filtered(("eq", dict(equals))) if equals else c

    def __getattr__(self, name: str) -> "Chain":
        """``genome.loops.score``: the pairs block with one of its columns chosen as the weight of a
        join through it. ``a @ genome.loops.score @ b`` is ``a @ genome.loops @ b`` whose
        :meth:`array` and :meth:`sum` read ``loops.score``.

        ``genome.calls.dosage`` does the same for a block with rows: its rows, with one of its
        number columns chosen as the weight of a join they are part of, so
        ``genome.cre @ genome.calls.dosage @ genome.patients`` reads ``calls.dosage``. The weight
        belongs to the block where it is written (in ``a @ genome.loops @ a.x``, the second ``a``),
        and a filtered block keeps its filter: ``genome.calls.where("type == 'deletion'").dosage``.
        A join has one weight, since more than one is a product of matrices. A column that is not a
        number is not an attribute of the block (``hasattr(genome.cre, "chrom")`` is False). A
        column named as a method or attribute of a chain (``count``, ``block``) is that method or
        attribute here, and is named as a weight in ``array("calls.count")``.

        ``genome.loops.hic_cp`` is also the column kept on a relation through ``loops``,
        ``genome.measure(("cre", "promoters", "loops"), "hic", name="hic_cp")``: a join of ``cre``
        and ``promoters`` through ``loops`` reads it, and a join of two other blocks through
        ``loops`` raises, naming the call that measures it between them."""
        if name.startswith("_"):
            raise AttributeError(name)
        b = self._genome._block(self.block)
        if name in b.columns() and (self._whole() if b.kind == "pairs" else not self._hops and self._via[0] is None):
            values = b.flat(name)                           # a kept profile is not a weight
            if np.asarray(values).dtype.kind not in "biuf":
                error = TypeError if b.kind == "pairs" else AttributeError
                raise error(f"{b.name}.{name} is not a number column, so it cannot weigh a join; read it with "
                            f"column({name!r}) or where()")
            if b.kind == "pairs":
                out = self._on(self._genome, self._via)
                out._weight = name
                return out
            self._one_weight(f"{b.name}.{name}")
            pos = self._pos[0]
            return Chain(self._genome, (_Pos(pos.block, pos.filters, name),), self._hops, self._fwd, self._extra,
                         self._order, self._label, self._via, self._weight)
        if b.kind == "pairs" and self._whole() and any(name in r.added for r in self._genome._through(b.name)):
            out = self._on(self._genome, self._via)         # a column of a relation through the pairs block
            out._weight = name
            return out
        hint = (f"; the column {name!r} of {b.name!r} is read with column({name!r}), where() or sum(), and weighs a "
                f"join written on the block itself, genome.{b.name}.{name}, or named in "
                f"array('{self._labels()[-1]}.{name}')" if name in b.columns() else "")
        raise AttributeError(f"{type(self).__name__!r} has no attribute {name!r}{hint}")

    def _chosen(self) -> Optional[str]:
        """The weight the chain was written with, named as :meth:`array` and :meth:`sum` take it:
        ``"loops.score"``, or ``"calls.dosage"`` with the label of the block in the route
        (``cre_2`` for a block walked twice). None without one."""
        if self._weight is not None:
            return self._weight
        labels = self._labels()
        return next((f"{labels[p]}.{pos.weight}" for p, pos in enumerate(self._pos) if pos.weight is not None), None)

    def _one_weight(self, theirs: Optional[str]) -> None:
        """Refuse a second weight in one join."""
        mine = self._chosen()
        if mine is not None and theirs is not None:
            raise ValueError(f"a join has one weight, and {mine} and {theirs} are two: more than one weight is a product "
                             f"of matrices, so write a join for each and multiply their array()")

    def __getitem__(self, value) -> "Chain":
        b = self._genome._block(self.block)
        if b.key is None:
            raise ValueError(f"block {b.name!r} has no key column; add it with "
                             f"genome.add({b.name!r}, data, key=...) or filter with where()")
        return self._filtered(("eq", {b.key: value}))

    def _adopt(self, other):
        """``(this chain, other as a chain)`` once a ``Loci`` that is not a block has become one.

        A ``Loci``, or ``loci @ genome.loops``, moves the chain to a copy of the genome that holds it
        as the block ``loci``. A ``Loci`` that is a block of the genome already is used as that
        block. On a join of objects a ``Pairs``, a ``Genes``, a :class:`Block`, a ``Locus`` and a
        region string become blocks the same way. Anything else is returned as it came."""
        from ._ops import Weighted
        if isinstance(other, Weighted):                     # loops.score, calls.dosage: the object, weighted
            here, chain = self._adopt(other.obj)
            return (here, Chain.__getattr__(chain, other.column)) if isinstance(chain, Chain) else (self, other)
        if isinstance(other, _Through):
            loci, tag = other.loci, (other.name, other.filter)
        elif isinstance(other, Loci):
            loci, tag = other, (None, None)
        elif self._genome._bare and (isinstance(other, (Pairs, Block, str)) or _is_genes(other) or (
                not isinstance(other, (Chain, _Handle)) and hasattr(other, "chrom") and hasattr(other, "start"))):
            loci, tag = other, (None, None)
        else:
            return self, other
        genome, name = self._genome._with(loci)
        return self._on(genome, self._via), genome[name]._on(genome, tag)

    def _mine(self, other: "Chain") -> bool:
        """Whether the block ``other`` stands on is a block of this chain's genome."""
        return other._genome._blocks.get(other.block) is self._genome._blocks.get(other.block)

    def _kind(self) -> str:
        return self._genome._block(self.block).kind

    def _whole(self) -> bool:
        """Whether the chain is a block as it was added: every row, nothing computed."""
        return self._label is None and not self._hops and not self._pos[0].filters and not self._extra[0]

    def _head(self) -> "Chain":
        """The rows the chain starts from, as a chain of their own."""
        return Chain(self._genome, self._pos[:1], (), self._fwd[:1], self._extra[:1], self._order[:1], self._label)

    def _tail(self) -> "Chain":
        """The rows the chain ends on, as a chain of their own. A pairs block named last stays named."""
        if not self._hops:
            return self
        return Chain._start(self._genome, self.block, self._fwd[-1], dict(self._extra[-1]),
                            label=f"({self._steps()})")._on(self._genome, self._via)

    def _placed(self, facing: Optional[_Block] = None) -> "Chain":
        """The chain joined to the positions its records stand at (the promoters of gene records,
        the ``at`` of a :class:`Block`), when what it faces has positions: rows of its own, or
        records of another block that stand somewhere. A pairs block is faced with ``facing=None``."""
        genome, A = self._genome, self._genome._block(self.block)
        if A.kind != "table" or A.place is None:
            return self
        if facing is not None and (facing is A or facing.name == A.place or (facing.kind not in _INTERVALS
                                                                            and facing.place is None)
                                   or genome._direct(A, facing)):
            return self
        return self._joined(genome[A.place])

    # ── joining: @ ───────────────────────────────────────────────────────
    def join(self, *others) -> "Chain":
        """``a.join(b)`` is ``a @ b``: the pairs of rows of the two blocks that meet. ``a.join(b, c)``
        is ``a @ b @ c``, a route through three blocks.

        How two blocks meet is read from them: overlap for two blocks with positions, a key column
        for tables, the promoter for gene records, or what :meth:`Genome.relate` declared. A pairs
        block is named between the two blocks it joins: ``genome.genes.join(genome.loops, genome.cre)``.
        Named last it leaves the join open: ``genome.cre.join(genome.loops)`` is ``genome.cre`` seen
        through its loops, for ``&`` and ``-`` to test.

        ``b`` may be a chain, whose rows the join keeps, or a ``Loci`` that is not a block."""
        if not others:
            raise TypeError("join() takes the block to join, or several in the order they are walked")
        chain = self
        for other in others:
            chain = chain._joined(other)
        return chain

    # numpy hands ``values @ chain`` back to the chain, which takes it as the product with its array
    __array_ufunc__ = None

    def __matmul__(self, other):
        if _is_values(other):
            return self._times(other, False)
        return self._joined(other)

    def __rshift__(self, other):
        raise TypeError("chains no longer hop with >>: a @ b joins two blocks, a @ genome.loops @ b joins them through "
                        "a pairs block, and a & b keeps the rows of a that meet b")

    def __rmatmul__(self, other):
        if _is_values(other):
            return self._times(other, True)
        if not isinstance(other, Loci):
            return NotImplemented
        if self._kind() == "pairs":                         # loci @ genome.loops
            if not self._whole():
                raise ValueError(f"the pairs block {self.block!r} joins as a whole; filter the joined pairs instead: "
                                 f"(a @ genome.{self.block} @ b).where('{self.block}.score > 5')")
            return _Through(other, self.block)
        genome, name = self._genome._with(other)
        return genome[name]._joined(self._on(genome, self._via))

    def _times(self, values, left: bool) -> np.ndarray:
        """``join @ values`` (``values @ join`` when ``left``): the product of :meth:`array` with a
        numeric array, as a numpy array. It is the plain product, so a NaN value stays NaN in every
        value it is part of."""
        if self._open():
            return self._closed()._times(values, left)
        shown = "values @ chain" if left else "chain @ values"
        if not self._hops and self._via[0] is None:
            raise ValueError(f"{shown} is the product of a join with an array; {self.block!r} is the rows of one "
                             f"block, so write the join: genome.a @ genome.b @ values")
        v = np.asarray(values)
        if v.dtype.kind not in "biuf" or v.ndim not in (1, 2):
            raise TypeError(f"{shown}: values is a numeric array of 1 or 2 dimensions, got "
                            f"{v.ndim}-dimensional {v.dtype}")
        m = self.array()
        p = 0 if left else len(self._pos) - 1
        n, got = m.shape[0 if left else 1], v.shape[-1 if left else 0]
        if n != got:
            which = "starts from" if left else "ends on"
            raise ValueError(f"{shown}: values holds one value per row of {self._labels()[p]!r}, the block the join "
                             f"{which}, which has {n:,} rows; got {got:,}")
        return v @ m if left else m @ v

    def _joined(self, other) -> "Chain":
        if isinstance(other, _Handle):
            raise other._rowless()
        if isinstance(other, str) and not self._genome._bare:
            raise TypeError(f"@ and join() take a block, not its name: genome.{other}" if other.isidentifier()
                            else f"@ and join() take a block of the genome, not the string {other!r}")
        if isinstance(other, _Through):
            raise TypeError("a table seen through a pairs block (loci @ genome.loops) stands on the right of & or -; "
                            "to join through the pairs block write a @ genome.loops @ loci")
        here, other = self._adopt(other)
        if not isinstance(other, Chain):
            raise TypeError(f"@ and join() take a block of the genome, a chain or a Loci, not {type(other).__name__}")
        genome = here._genome
        if not here._mine(other):
            raise ValueError(f"@ joins blocks of one genome; the block given is on genome {other._genome.name!r}, this one "
                             f"on {genome.name!r} (two genomes are compared by overlap or key: a & b, a - b)")
        via, edge = here._via
        B = genome._block(other._pos[0].block)
        if B.kind == "pairs":                               # the join stays open until the next block
            if via is not None:
                raise ValueError(f"two pairs blocks in a row ({via!r}, {B.name!r}): name the block between them, as "
                                 f"a @ genome.{via} @ b @ genome.{B.name}")
            if not other._whole():
                raise ValueError(f"the pairs block {B.name!r} joins as a whole; filter the joined pairs instead: "
                                 f"(a @ genome.{B.name} @ b).where('{B.name}.score > 5')")
            here = here._placed()
            if here._kind() not in _INTERVALS:
                raise TypeError(f"the pairs block {B.name!r} joins rows that have positions; {here.block!r} is "
                                f"{genome._block(here.block).says}")
            here = here._on(genome, (B.name, None))
            if other._weight is not None:                   # a @ genome.loops.score: the column the join sums
                here._one_weight(f"{B.name}.{other._weight}")
                here._weight = f"{B.name}.{other._weight}"
            return here
        if other._via[0] is not None:
            raise ValueError(f"the pairs block {other._via[0]!r} has no block after it on the right of @; write the "
                             f"join left to right: a @ b @ genome.{other._via[0]} @ c")
        if via is None:
            here = here._placed(B)
        A = genome._block(here.block)
        if (B.kind == "table" and B.place is not None and A.kind in _INTERVALS     # records are reached through
                and (via is not None or (A.name != B.place and not genome._direct(A, B)))):  # the positions they stand at
            head = other._head()
            mid = genome[B.place] if head._whole() else genome[B.place]._test(head, False)
            return here._joined(mid)._joined(other)
        r, reverse = genome._hop(A.name, B.name, via)
        if r.how == "pairs":
            weight = here._weight[len(r.name) + 1:] if (here._weight or "").startswith(r.name + ".") else None
            here._absent(r, A.name, B.name, ([weight] if weight else []) + (sorted(_mentioned(edge)) if edge else []))
        return here._step(B.name, r, reverse, edge)._follow(other)

    def _absent(self, r: _Relation, x: str, y: str, columns) -> None:
        """Raise for a column named on the pairs of a join of ``x`` and ``y`` through a pairs block
        that is a column of another relation through it, saying where it was measured."""
        for c in columns:
            why = None if c in r._edges().cols else self._genome._elsewhere(r.name, c, x, y)
            if why:
                raise ValueError(why)

    def _step(self, target: str, r: _Relation, reverse: bool, where: Optional[str]) -> "Chain":
        """The chain one block further along a relation, on every row it reaches."""
        out, back = r.mat(reverse, where), r.mat(not reverse, where)
        return Chain(self._genome, self._pos + (_Pos(target, ()),), self._hops + ((r, reverse, where, out, back),),
                     self._fwd + (_reach(back, self._fwd[-1]),), self._extra + ({},), self._order + (None,),
                     self._label, weight=self._weight)

    def _follow(self, other: "Chain") -> "Chain":
        """Keep the rows ``other`` starts from, then walk the rest of its route. A weight chosen on
        the block ``other`` starts from stays on that block, the one the chain stands on."""
        self._one_weight(other._chosen())
        chain = self if other._whole() else self._set(other._head(), False)
        first = other._pos[0]
        if first.weight is not None:
            last = chain._pos[-1]
            chain = Chain(chain._genome, chain._pos[:-1] + (_Pos(last.block, last.filters, first.weight),), chain._hops,
                          chain._fwd, chain._extra, chain._order, chain._label, chain._via, chain._weight)
        for p in range(1, len(other._pos)):
            back = other._hops[p - 1][4]
            chain = Chain(chain._genome, chain._pos + (other._pos[p],), chain._hops + (other._hops[p - 1],),
                          chain._fwd + (other._fwd[p] & _reach(back, chain._fwd[-1]),),
                          chain._extra + (other._extra[p],), chain._order + (None,), chain._label,
                          weight=chain._weight or other._weight)
        return chain

    def _edges_where(self, where: str) -> "Chain":
        """The chain with the pairs of its last join filtered on their own columns."""
        r, reverse, old = self._hops[-1][:3]
        if r.how == "pairs":
            self._absent(r, self._pos[-2].block, self._pos[-1].block, sorted(_mentioned(where)))
        where = where if old is None else f"({old}) and ({where})"
        out, back = r.mat(reverse, where), r.mat(not reverse, where)
        last = self._pos[-1]
        b, mask, order = self._genome._block(last.block), _reach(back, self._fwd[-2]), None
        for f in last.filters:
            mask, order = self._apply(b, f, mask, self._extra[-1], order)
        return Chain(self._genome, self._pos, self._hops[:-1] + ((r, reverse, where, out, back),),
                     self._fwd[:-1] + (mask,), self._extra, self._order[:-1] + (order,), self._label, self._via,
                     self._weight)

    # ── testing: & and - ─────────────────────────────────────────────────
    def having(self, other) -> "Chain":
        """``a.having(b)`` is ``a & b``: the rows of ``a`` that meet a row of ``b``.

        Rows meet as in :meth:`join`. With a pairs block on either side they meet through it:
        ``(a @ genome.loops) & b`` and ``a & b @ genome.loops`` both keep the rows of ``a`` that a
        loop joins to a row of ``b``. A join on the right is tested on the rows it ends on, and a
        join on the left answers with the rows it starts from: ``(a @ b) & c`` is the rows of
        ``a`` that meet a row of ``b`` that meets ``c``."""
        return self._rows_of(self._test(other, False))

    def lacking(self, other) -> "Chain":
        """``a.lacking(b)`` is ``a - b``: the rows of ``a`` that meet no row of ``b``."""
        return self._rows_of(self._test(other, True))

    def _set(self, other: "Chain", negate: bool) -> "Chain":
        """Keep (or drop) the rows ``other`` selects too: the same rows, overlapping rows, or equal keys."""
        return self._filtered(("set", self._other(other), negate))

    def _link(self, other, via: Optional[str], where: Optional[str], negate: bool) -> "Chain":
        """Keep (or drop) the rows that a relation joins to the rows of ``other``."""
        here, other = self._adopt(other)
        if not isinstance(other, Chain):
            raise TypeError(f"& and - take a block of the genome, a chain or a Loci, not {type(other).__name__}")
        if not here._mine(other):
            raise ValueError(f"a pairs block joins blocks of one genome; the block given is on genome "
                             f"{other._genome.name!r}, this one on {here._genome.name!r} (two genomes are compared by "
                             f"overlap or key: a & b, a - b)")
        if via is None:
            via, where = other._via
        r, reverse = here._genome._hop(here.block, other.block, via)
        return here._filtered(("link", r, reverse, None if other._whole() else other, negate, where))

    def _test(self, other, negate: bool) -> "Chain":
        """``&`` and ``-``: the rows on the left that meet (or do not meet) the rows on the right."""
        if isinstance(other, _Handle):
            raise other._rowless()
        genome = self._genome
        if genome._bare:                                    # a join of objects: every kind of object tests
            if isinstance(other, Block) or _is_genes(other):
                here, other = self._adopt(other)
                return here._test(other, negate)
            if isinstance(other, Pairs):
                other = other._used_anchors().anchors       # a pair meets by either anchor
            elif isinstance(other, str) or (not isinstance(other, (Chain, Loci, _Through)) and hasattr(other, "chrom")
                                            and hasattr(other, "start")):
                other = _one_region(other)
        elif isinstance(other, str):
            raise TypeError(f"& and - take a block, not its name: genome.{other}" if other.isidentifier()
                            else f"& and - take a block of the genome, not the string {other!r}")
        if self._hops:                                      # a join answers with the rows it starts from
            hit = self._tail()._test(other, False)
            reach = _reach(self._compose(0, len(self._pos) - 1), hit._fwd[-1])
            return Chain._start(genome, self._pos[0].block, self._fwd[0] & (reach != negate), dict(self._extra[0]),
                                label=f"{self._text()} {'-' if negate else '&'} {_show(other)}")
        if isinstance(other, Loci) and genome._name_of(other) is not None:
            other = genome[genome._name_of(other)]          # a block of the genome: compared as genome[name] is
        if isinstance(other, Chain) and other._hops:
            other = other._tail()                           # a join is tested on the rows it ends on
        loose = isinstance(other, (Loci, _Through))
        tagged = isinstance(other, _Through) or (isinstance(other, Chain) and other._via[0] is not None)
        A = genome._block(self.block)
        via, edge = self._via
        if via is not None:                                 # a @ loops on the left: joined through loops
            if tagged:
                raise ValueError("a pairs block on both sides of the test; name it once: (a @ genome.loops) & b, or "
                                 "a & b @ genome.loops")
            if isinstance(other, Chain):
                B = other._genome._block(other.block)
                if B.kind == "table" and B.place is not None and self._mine(other):
                    other = genome[B.place] if other._whole() else genome[B.place]._test(other, False)
            return self._on(genome)._link(other, via, edge, negate)
        if not loose:
            other = self._other(other)
        B = None if loose else other._genome._block(other.block)
        if A.kind == "table" and A.place is not None and (loose or tagged or (
                self._mine(other) and (B.kind in _INTERVALS or (B.place is not None and B is not A))
                and B.name != A.place and not genome._direct(A, B))):
            return self._link(genome[A.place]._test(other, False), None, None, negate)  # where the genes stand
        if loose or tagged:
            return self._link(other, None, None, negate)
        if not self._mine(other) or B is A or (A.kind in _INTERVALS and B.kind in _INTERVALS
                                               and not genome._named(A.name, B.name)):
            return self._set(other, negate)                 # the same block, overlap, or keys across two genomes
        if (B.kind == "table" and B.place is not None and A.kind in _INTERVALS and A.name != B.place
                and not genome._direct(A, B)):
            return self._test(genome[B.place] if other._whole() else genome[B.place]._test(other, False), negate)
        return self._link(other, None, None, negate)

    def _untagged(self, other, symbol: str) -> "Chain":
        """The right-hand side of ``|`` or ``^``, which combine the rows of two blocks and nothing else."""
        fix = f"{symbol} combines the rows of two blocks; a join (a @ b) is tested with & or -"
        if isinstance(other, _Handle):
            raise other._rowless()
        if self._hops or self._via[0] is not None or isinstance(other, _Through):
            raise ValueError(fix)
        if isinstance(other, Loci):                         # a table of its own: compared by overlap
            other = Genome(self._genome.name, self._genome.assembly)._with(other)[0]["loci"]
        other = self._other(other)
        if other._hops or other._via[0] is not None:
            raise ValueError(fix)
        return other

    def either(self, other: "Chain") -> "Chain":
        """``a.either(b)`` is ``a | b``: rows selected by this chain or by ``other``. On another
        table the result is a new table: this chain's rows, then the rows of ``other`` that
        ``a & b`` would not match."""
        other = self._untagged(other, "|")
        genome, name = self._genome, self.block
        if other.block == name and self._mine(other):
            return Chain._start(genome, name, self._fwd[-1] | other._fwd[-1],
                                label=f"({self._steps()} | {other._steps()})")
        mine, theirs = self._data(), other._set(self, True)._data()
        if isinstance(mine, Loci):                          # the columns both tables have
            shared = [c for c in mine.cols if c in theirs.cols]
            mine, theirs = mine.copy(), theirs.copy()
            mine.cols, theirs.cols = ({c: x.cols[c] for c in shared} for x in (mine, theirs))
            union = mine + theirs
        else:
            union = Props({c: np.concatenate([mine[c], theirs[c]]) for c in mine if c in theirs})
        out = Genome(genome.name if other._genome.name == genome.name else f"{genome.name} | {other._genome.name}", genome.assembly)
        out.add(name, union)
        key = genome._block(name).key
        if key in out._blocks[name].columns():
            out._blocks[name].key = key
        return out[name]

    def __and__(self, other) -> "Chain":
        return self._rows_of(self._test(other, False))

    def __or__(self, other) -> "Chain":
        return self.either(other)

    def __sub__(self, other) -> "Chain":
        return self._rows_of(self._test(other, True))

    def __xor__(self, other) -> "Chain":
        other = self._untagged(other, "^")
        return self._set(other, True).either(other._set(self, True))

    def _other(self, other) -> "Chain":
        if not isinstance(other, Chain):
            raise TypeError(f"&, -, | and ^ take a block of the genome, a chain or a Loci, not {type(other).__name__}")
        a, b = self._genome.assembly, other._genome.assembly
        if a is not None and b is not None and a != b:
            raise ValueError(f"genomes {self._genome.name!r} ({a}) and {other._genome.name!r} ({b}) are on different assemblies")
        return other

    def count(self, by: Optional[str] = None, name: str = "count") -> "Chain":
        """Of a join: per row of the block it starts from, the number of distinct rows it is joined
        to. The result is the rows of that block with the column ``name``. ``by`` names another
        block of the route to count for. A join of objects gives the counts as a numpy array, one
        per row of the object it starts from; there ``by`` may name the step it ends on, which
        counts per row of that object the distinct rows of the one it starts from, and reduces
        ``sum``, ``max``, ``min`` and ``mean`` per row of it: ``(cre @ loops @ genes).count(by="genes")``."""
        if self._open():
            return self._closed().count(by, name)
        p, last = self._by(by), len(self._pos) - 1
        return self._aggregated(p, name, self._compose(p, 0 if p == last else last).sum(axis=1))

    def array(self, weight: Optional[str] = None) -> sp.csr_array:
        """The join as a scipy sparse array (``csr_array``): one row per row of the block it starts
        from, one column per row of the block it ends on. From here on it is linear algebra: on a
        sparse array ``*`` is element-wise and ``@`` the matrix product, so ``C * a`` weighs each
        entry and ``C @ a`` sums over the rows the join ends on, and ``C.sum(axis=1)`` is a 1-D
        array. ``chain @ values`` is ``chain.array() @ values``. ``np.asarray(chain)`` is something
        else: the table of the chain, as ``to_pandas()`` gives it.

        Without a weight an entry is 1 where two rows are joined. ``weight`` names one of three
        things, and an entry is then a sum over what lies between the two rows:

        - ``"loops.score"``, a column of the pairs a join was made through: the sum of that column
          over the pairs that join the two rows, each pair once;
        - ``"calls.dosage"``, a number column of a block of the route, named by its label in the
          route (``cre_2`` for a block walked twice): the sum of that column over the distinct rows
          of that block on a route between the two rows. A row counts once for a pair of rows
          however many routes pass through it, and NaN adds 0;
        - ``"calls"``, a block of the route: the number of its distinct rows between the two rows,
          as integers.

        A name that is both a column of the pairs and a column of a block is the column of the
        pairs. A join written with a weight, ``a @ genome.loops.score @ b`` or
        ``a @ genome.calls.dosage @ b``, uses that weight when none is given."""
        if self._open():
            return self._closed().array(weight)
        if self._via[0] is not None:
            raise ValueError(f"the pairs block {self._via[0]!r} has no block after it: array() is of a join that "
                             f"names both ends, as (a @ genome.{self._via[0]} @ b).array()")
        if len(self._pos) == 1:
            raise ValueError("array() is of a join, over the rows of the block it starts from and the rows of the "
                             "block it ends on: (genome.genes @ genome.cre).array(). Rows of one block have no array")
        weight = self._chosen() if weight is None else weight
        last = len(self._pos) - 1
        if weight is None:
            return self._compose(0, last).astype(np.int8)
        if "." in weight or (self._genome._bare and weight not in self._labels()):
            hop, q, column = self._column(weight)
        else:
            labels = self._labels()
            if weight not in labels:
                via = sorted({h[0].name for h in self._hops if h[0].how == "pairs"})
                raise ValueError(f"array({weight!r}): the weight is a block of the route ({_names(labels)}), "
                                 f"\"block.column\" for a column of one, or \"relation.column\" for a column of the pairs "
                                 f"joined through {_names(via) if via else 'a pairs block (none here)'}")
            hop, q, column = None, labels.index(weight), None
        if hop is not None:
            # pattern, weighted step, pattern: a weight is never multiplied by the number of routes to it
            return (self._compose(0, hop) @ self._weighted(hop, column) @ self._compose(hop + 1, last)).tocsr()
        # pattern, weighted block, pattern: a row of the block counts once for each pair of rows it lies between
        if column is None:
            return (self._compose(0, q) @ self._compose(q, last)).astype(np.int64, copy=False)
        values = np.asarray(self._genome._block(self._pos[q].block).flat(column))
        if values.dtype.kind not in "biuf":
            raise TypeError(f"array({weight!r}): {self._labels()[q]}.{column} is not a number column, so it cannot "
                            f"weigh a join")
        weighted = sp.diags_array(np.nan_to_num(np.asarray(values, float)), offsets=0, format="csr")
        return (self._compose(0, q) @ weighted @ self._compose(q, last)).tocsr()

    def _weighted(self, hop: int, column: str) -> sp.csr_array:
        """Join ``hop`` of the route as a sparse array over (rows it leaves, rows it reaches) whose
        values are the pair column ``column``, on the rows that lie on a complete route. NaN is 0."""
        alive, r = self._run().alive, self._hops[hop][0]
        m = (_diag(alive[hop]) @ self._mat(hop) @ _diag(alive[hop + 1])).tocsr().astype(np.float64)
        m.data = np.nan_to_num(np.asarray(r.cols[column], float))[m.data.astype(np.int64) - 1]
        return m

    def sum(self, col=None, by: Optional[str] = None, name: Optional[str] = None):
        """Of a join: per row of the block it starts from, the sum of ``col`` over the distinct rows
        (or pairs) it is joined to.

        ``col`` is a column of the block the join ends on, ``"block.column"`` for another block of
        the route, or ``"loops.score"`` for a column of the pairs joined through ``loops``. NaN
        adds 0. An expression over such names is summed over the distinct routes through the
        blocks it names, and needs ``name``: ``sum("cre.signalValue * loops.hic", name="abc")``.

        A join with a weight, ``a @ genome.loops.score @ b`` or ``a @ genome.calls.dosage @ b``,
        sums that weight when no column is given, as ``sum("loops.score")`` or
        ``sum("calls.dosage")`` does. That adds each pair, or each row of the weighted block, once
        per row of the block the join starts from, and the row sums of :meth:`array` add it once
        for each row of the block the join ends on that it leads to, so the two differ where it
        leads to several. ``sum(1)`` and ``sum(0)`` are the row and column sums of :meth:`array`
        as plain arrays, one value per row of the block the join starts from (``1``) or ends on (``0``).

        ``join @ values`` is the plain product with :meth:`array`, where a NaN value stays NaN;
        ``sum`` leaves NaN out.

        A join of objects (``pro @ loops @ cre``, no Genome) gives a numpy array, one value per row
        of the object it starts from, and a bare name, ``sum("cf_16h")``, is the column of the one
        step that has it (the pairs, here); a name two steps have is written ``label.column``."""
        return self._reduce("sum", col, by, name)

    def max(self, col=None, by: Optional[str] = None, name: Optional[str] = None):
        """Of a join: per row of the block it starts from, the largest value of ``col`` over the
        distinct rows (or pairs) it is joined to, with the forms of :meth:`sum`. A row joined to
        nothing, or to values that are all NaN, gives NaN; NaN values are left out. ``max(1)`` and
        ``max(0)`` reduce the stored entries of :meth:`array` along that axis."""
        return self._reduce("max", col, by, name)

    def min(self, col=None, by: Optional[str] = None, name: Optional[str] = None):
        """Of a join: per row of the block it starts from, the smallest value of ``col``, as
        :meth:`max` gives the largest."""
        return self._reduce("min", col, by, name)

    def mean(self, col=None, by: Optional[str] = None, name: Optional[str] = None):
        """Of a join: per row of the block it starts from, the mean of ``col`` over the distinct rows
        (or pairs) it is joined to: the sum of the values that are not NaN divided by their number.
        A row joined to nothing, or to values that are all NaN, gives NaN. ``mean(1)`` and
        ``mean(0)`` reduce the stored entries of :meth:`array` along that axis."""
        return self._reduce("mean", col, by, name)

    def _reduce(self, op: str, col, by: Optional[str], name: Optional[str]):
        """``sum``, ``max``, ``min`` or ``mean`` of a join: one value per row of the block ``by``
        (default: the one it starts from), over the things :meth:`sum` adds."""
        if self._open():
            return self._closed()._reduce(op, col, by, name)
        if isinstance(col, (int, np.integer)) and not isinstance(col, bool):
            if col not in (0, 1):
                raise ValueError(f"{op}(axis) of a join is {op}(1), per row of the block it starts from, or {op}(0), "
                                 f"per row of the block it ends on; got {col}")
            m = self.array()
            if col == 0:
                m = m.T.tocsr()                              # rows of the transpose: a symmetric join gives
            if op == "sum":                                  # sum(0) equal to sum(1), bit for bit
                return m.sum(axis=1)
            return _per_row(op, m, m.data)
        if col is None:
            col = self._chosen()
            if col is None:
                raise TypeError(f"{op}() needs a column, or a join with a weight: (a @ genome.loops.score @ b).{op}(), "
                                f"(a @ genome.calls.dosage @ b).{op}()")
        p = self._by(by)
        text, held = _unquote(col)
        if held and _NAME.match(text):                       # `class`, `my loops`.score: a path in backticks
            col = ".".join(held.get(x, x) for x in text.split("."))
        if not (_NAME.match(col) or self._is_path(col)):
            return self._reduce_of(op, col, p, name)
        hop, q, column = self._column(col)

        name, res = name or col.replace(".", "_"), self._run()
        if hop is None:
            v = np.asarray(self._genome._block(self._pos[q].block).flat(column), float)
            reach = self._compose(p, q)
            if op == "sum":
                return self._aggregated(p, name, reach @ np.nan_to_num(v))
            return self._aggregated(p, name, _per_row(op, reach, v[reach.indices]))
        r = self._hops[hop][0]
        m = self._mat(hop)                                   # rows at hop -> rows at hop + 1, values = edge + 1
        m = (_diag(res.alive[hop]) @ m @ _diag(res.alive[hop + 1])).tocoo()
        row, col, edge = m.row[m.data > 0], m.col[m.data > 0], m.data[m.data > 0] - 1
        side, at = (row, hop) if p <= hop else (col, hop + 1)
        touch = _csr(np.ones(len(edge), np.int64), side, edge, (len(res.alive[at]), r.n_edges))
        reach = (self._compose(p, at) @ touch).tocsr()
        reach.sort_indices()                                 # edges in order, each once per row of `by`
        values = np.asarray(r.cols[column], float)[reach.indices]
        if op != "sum":
            return self._aggregated(p, name, _per_row(op, reach, values))
        reach.data = np.nan_to_num(values)
        # the bits of array().sum(1) on a join a @ loops @ b; on a longer route that adds a pair once for
        # every row of the last block it leads to, and this once
        return self._aggregated(p, name, reach.sum(axis=1))

    def _reduce_of(self, op: str, expr: str, p: int, name: Optional[str]) -> "Chain":
        """``sum`` (``max``, ``min``, ``mean``) of an expression: one value per distinct route
        through the blocks it names."""
        if name is None and not self._genome._bare:
            raise ValueError(f"{op}({expr!r}): the {op} of an expression needs name=, the column it becomes")
        name = name or op
        labels, via = self._labels(), [hop[0].name for hop in self._hops]
        want, chain = {}, self

        text, held = _unquote(expr)                          # `my loops`.w and `H3K27ac ChIP`

        class Names(ast.NodeTransformer):
            def visit_Attribute(self, node):
                if not isinstance(node.value, ast.Name):
                    return self.generic_visit(node)
                key = (held.get(node.value.id, node.value.id), held.get(node.attr, node.attr))
                alias = want.setdefault(key, f"_{len(want)}")
                return ast.copy_location(ast.Name(id=alias, ctx=ast.Load()), node)

            def visit_Name(self, node):
                if node.id in ("inf", "nan"):
                    return node
                column = held.get(node.id, node.id)
                if chain._genome._bare:                      # a bare name: the column of the one step that has it
                    hop, q, column = chain._column(column)
                    head = chain._hops[hop][0].name if hop is not None else labels[q]
                else:
                    head = labels[-1]
                alias = want.setdefault((head, column), f"_{len(want)}")
                return ast.copy_location(ast.Name(id=alias, ctx=ast.Load()), node)

        text = ast.unparse(Names().visit(ast.parse(text, mode="eval")))
        chosen = {labels[p]: []}
        for head, column in want:
            if head in labels:
                self._genome._block(self._pos[labels.index(head)].block).flat(column)
                chosen.setdefault(head, []).append(column)
            elif via.count(head) == 1:
                h = via.index(head)
                if column not in self._hops[h][0]._edges().cols:
                    self._absent(self._hops[h][0], self._pos[h].block, self._pos[h + 1].block, [column])
                    raise ValueError(f"{op}({expr!r}): the pairs joined through {head!r} have no column {column!r}; "
                                     f"they have {_names(self._hops[h][0].cols)}")
                chosen.setdefault(labels[h], [])
                chosen.setdefault(labels[h + 1], [])
            elif head in via:
                raise ValueError(f"{op}({expr!r}): {via.count(head)} joins of the route go through {head!r}; "
                                 f"{op} one at a time")
            else:
                raise ValueError(f"{op}({expr!r}): {head!r} is neither a block of the route ({_names(labels)}) nor "
                                 f"a relation of it ({_names(sorted(set(via)))})")
        import pandas as pd
        routes = self._collect(**chosen)
        frame = pd.DataFrame({alias: routes[f"{head}.{column}"].to_numpy() for (head, column), alias in want.items()},
                             index=range(len(routes)))
        values = np.asarray(frame.eval(text, engine="python", local_dict={"inf": np.inf, "nan": np.nan}), float)
        if values.shape != (len(routes),):
            raise ValueError(f"{op}({expr!r}) must give one number per route; it gave shape {values.shape}")
        rows, n = routes[labels[p]].to_numpy(), len(self._fwd[p])
        if op == "sum":
            return self._aggregated(p, name, np.bincount(rows, weights=np.nan_to_num(values), minlength=n))
        return self._aggregated(p, name, _grouped(op, rows, values, n))

    def top(self, n: int, col: Optional[str] = None) -> "Chain":
        """The ``n`` rows with the highest ``col`` (default: the column of the last ``count`` /
        ``sum``). Without either, a block with a weight, ``genome.cre.h3k27ac``, takes its weight
        column, and a join with a weight, ``genome.hic_cf``, is ``sum().top(n)``: the rows of the
        block it starts from with the highest sum of the weight."""
        if int(n) < 1:
            raise ValueError(f"top(n): n must be at least 1, got {n}")
        if col is None and not self._extra[-1]:
            if self._hops and self._via[0] is None and self._chosen() is not None:
                return self.sum().top(n)
            if not self._hops and self._pos[0].weight is not None:
                col = self._pos[0].weight
        return self._filtered(("top", int(n), col))

    # ── the table ────────────────────────────────────────────────────────
    def rows(self, at: Optional[str] = None) -> np.ndarray:
        """Row numbers selected at block ``at`` of the route (default: the block the chain stands
        on, which for a join is the one it ends on): the rows that lie on a complete route."""
        return self._ordered(self._at(at))

    def column(self, name: str, at: Optional[str] = None) -> np.ndarray:
        """The values of a column as a new numpy array, one per row of :meth:`rows` and in its
        order: ``genome.cre.column("h3k27ac")``. ``name`` is a column of the block, or one that
        ``count`` or ``sum`` computed, as in ``(genome.genes @ genome.cre).count().column("count")``.
        ``at`` names another block of the route, as in :meth:`rows`."""
        p = self._at(at)
        extra = self._extra[p]
        values = extra[name] if name in extra else self._genome._block(self._pos[p].block).column(name)
        return np.asarray(values)[self._ordered(p)]

    def mask(self, at: Optional[str] = None) -> np.ndarray:
        """The rows of :meth:`rows` as a new boolean array over every row of the block, True on
        the rows the chain holds: ``(genome.cre & genome.snps).mask()``."""
        return self._run().alive[self._at(at)].copy()

    def to_pandas(self, at: Optional[str] = None):
        """The chain as a DataFrame. Rows of a block give ``row``, the block's columns and the
        columns computed by ``count`` / ``sum``. A join gives its pairs: the row of the block it
        starts from and the row of the block it ends on, each with its key and its coordinates,
        and the columns of the pair when the two blocks are joined directly. ``at`` names a
        block of the route and gives its selected rows instead. A join of objects gives its
        :meth:`collect`."""
        if self._open():
            return self._closed().to_pandas(at)
        if at is None and self._paired():
            return self._pairs()
        p = self._at(at)
        return self._genome._block(self._pos[p].block).frame(self._ordered(p), self._extra[p])

    def __len__(self) -> int:
        if self._open():
            return len(self._closed())
        if self._paired():
            return int(self._compose(0, len(self._pos) - 1).nnz)
        return int(self._fwd[-1].sum())

    def _paired(self) -> bool:
        """Whether the chain is a join that names both of its ends: its table is its pairs."""
        return bool(self._hops) and self._via[0] is None

    def _pairs(self):
        """The pairs of a join: the rows it starts from and the rows it ends on, each pair once."""
        labels, ends = self._labels(), {}
        for p in (0, len(self._pos) - 1):
            b = self._genome._block(self._pos[p].block)
            ends[labels[p]] = (([b.key] if b.key else []) + (["chrom", "start", "end"] if b.kind in _INTERVALS else [])
                               + [c for c in self._extra[p] if c != b.key])
        return self.collect() if self._genome._bare else self._collect(**ends)

    def __array__(self, dtype=None, copy=None):
        return self.to_pandas().to_numpy(dtype=dtype)

    @property
    def columns(self) -> list:
        """The columns of the chain's table, in the order of :meth:`to_pandas`."""
        if self._open():
            return self._closed().columns
        if self._paired():
            return list(self._pairs().columns)
        return list(self._genome._block(self.block).frame(np.empty(0, np.int64), self._extra[-1]).columns)

    def _preview(self, n: int = 10):
        """(number of rows, the first rows and the last rows as one DataFrame, rows in the first part)."""
        if self._open():
            return self._closed()._preview(n)
        if self._paired():
            import pandas as pd
            frame = self._pairs()
            first = len(frame) if len(frame) <= n else n // 2
            shown = frame if len(frame) <= n else pd.concat([frame.iloc[:first], frame.iloc[first - n:]])
            return len(frame), shown, first
        rows = self._ordered(len(self._pos) - 1)
        first = len(rows) if len(rows) <= n else n // 2
        shown = rows if len(rows) <= n else np.concatenate([rows[:first], rows[first - n:]])
        return len(rows), self._genome._block(self.block).frame(shown, self._extra[-1]), first

    def collect(self, *blocks, once: bool = False, **columns):
        """The routes of the chain as a DataFrame, the one table that holds more than one block.

        ``collect()`` gives one row per complete route, with every block walked.
        ``collect("snps", "genes")`` gives each combination of rows of the blocks named once.
        ``collect(snps="id", cre=["chrom", "start", "end"])`` does the same and chooses the
        columns of each block. The two forms mix, and the table reads along the route whatever
        the order the blocks are named in.

        A block gives its row number in a column named after it (a block walked twice is
        ``name_2``). Named without columns it also gives its key as ``block.key`` and the columns
        computed by ``count`` / ``sum``, and named with columns it gives those as ``block.column``.
        The columns of the pairs a join made come as ``relation.column`` (``loops.score``), after
        the first of its two blocks, when both blocks are in the table. Blocks that are not next
        to each other on the route are joined through the rows between them, and the pair columns
        of the joins between them are left out.

        ``once=True`` lists a pair of rows of one table once: where the route starts and ends on
        the same block (``pro @ loops @ pro``), it keeps the routes whose first row is not above
        the last. :meth:`count`, :meth:`sum` and the other reductions keep both orientations,
        since each row has its own.

        A join of objects (no Genome) labels each step by its kind, ``loci``, ``genes``,
        ``promoters``, ``anchors`` or ``records``, with ``_2``, ``_3`` for the next step of that
        kind, left to right; the pairs a join went through are labelled ``pairs`` (``pairs_2`` for
        another Pairs). A step named without columns, or every step when none is named, gives all
        its columns. A column whose name one step alone has is written bare (``cf_16h``,
        ``gene_name``), and a name several steps have is written ``label.column``
        (``loci.start``, ``loci_2.start``)."""
        if self._open():
            return self._closed().collect(*blocks, once=once, **columns)
        labels = self._labels()
        if self._genome._bare:                               # every column of each step named
            named = list(blocks) + list(columns)
            columns = dict(columns)
            for x in (blocks if named else labels):
                if isinstance(x, str) and x in labels:
                    columns.setdefault(x, self._own_columns(labels.index(x)))
            blocks = tuple(x for x in blocks if not (isinstance(x, str) and x in labels))
        frame = self._collect(*blocks, **columns)
        if once and len(labels) > 1 and self._pos[0].block == self._pos[-1].block and labels[0] in frame \
                and labels[-1] in frame:
            frame = frame[frame[labels[0]].to_numpy() <= frame[labels[-1]].to_numpy()].reset_index(drop=True)
        return self._bare_names(frame) if self._genome._bare else frame

    def _own_columns(self, p: int) -> list:
        """Every column of the block at position ``p`` a table holds (no kept profile, no ``length``)."""
        b = self._genome._block(self._pos[p].block)
        skip = set(b.profiles()) | ({"length"} if b.kind in _INTERVALS else set())
        own = [c for c in b.columns() if c not in skip]
        return own + [c for c in self._extra[p] if c not in own]

    def _bare_names(self, frame):
        """The columns of a collected join of objects named by the rule of :meth:`collect`."""
        labels = set(self._labels())
        heads = {}
        for c in frame.columns:
            if c not in labels and "." in c:
                heads.setdefault(c.split(".", 1)[1], []).append(c)
        return frame.rename(columns={cs[0]: bare for bare, cs in heads.items() if len(cs) == 1 and bare not in labels})

    def _collect(self, *blocks, **columns):
        """:meth:`collect` as a chain of a genome names its columns."""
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
            label, b = labels[p], self._genome._block(self._pos[p].block)
            out[label] = rows[p]
            if label in chosen:
                for c in chosen[label]:
                    v = self._extra[p][c] if c in self._extra[p] else b.flat(c)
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
        bare = self._genome._base if self._genome._bare else None
        seen, out = {}, []
        for pos in self._pos:
            base = pos.block if bare is None else bare.get(pos.block, pos.block)
            seen[base] = seen.get(base, 0) + 1
            out.append(base if seen[base] == 1 else f"{base}_{seen[base]}")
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
        if self._via[0] is not None:
            raise ValueError(f"the pairs block {self._via[0]!r} has no block after it: count(), sum(), max(), min() and "
                             f"mean() reduce a join that names both ends, as (a @ genome.{self._via[0]} @ b).count()")
        if p == len(self._pos) - 1 and not (self._genome._bare and by is not None and p):
            raise ValueError("count(), sum(), max(), min() and mean() reduce a join to one value per row of the block it "
                             "starts from: "
                             "(genome.genes @ genome.cre).count(). Rows of one block have nothing to count" if by is None
                             else f"by={by!r} is the block the join ends on; name an earlier block of the route")
        return p

    def _column(self, col: str):
        """(hop, position, column): where the column summed by :meth:`sum` lives."""
        labels, last = self._labels(), len(self._pos) - 1
        if "." not in col and self._genome._bare:           # a join of objects: the one step that has it
            hits = [(None, q, col) for q in range(len(self._pos))
                    if col in self._extra[q] or col in self._genome._block(self._pos[q].block).columns()]
            hits += [(h, None, col) for h, hop in enumerate(self._hops) if col in hop[0]._edges().cols]
            where = [labels[q] if h is None else self._hops[h][0].name for h, q, _ in hits]
            if not hits:
                raise ValueError(f"{col!r} is not a column of any step of the join ({_names(labels)}) nor of the "
                                 f"pairs it went through ({_names(sorted({h[0].name for h in self._hops}))})")
            if len(hits) > 1:
                raise ValueError(f"{col!r} is a column of {len(hits)} steps of the join ({_names(where)}); name the "
                                 f"step before it, as {where[0]}.{col}")
            if hits[0][1] is not None and col not in self._extra[hits[0][1]]:
                self._genome._block(self._pos[hits[0][1]].block).flat(col)     # a kept profile raises
            return hits[0]
        if "." not in col:
            self._genome._block(self._pos[last].block).flat(col)
            return None, last, col
        head, column = col.split(".", 1)
        hops = [h for h, hop in enumerate(self._hops) if hop[0].name == head and column in hop[0]._edges().cols]
        if len(hops) == 1:
            return hops[0], None, column
        if len(hops) > 1:
            raise ValueError(f"{col!r}: {len(hops)} joins of the route go through {head!r}; reduce one at a time")
        if head in labels:
            q = labels.index(head)
            self._genome._block(self._pos[q].block).flat(column)
            return None, q, column
        via = sorted({hop[0].name for hop in self._hops})
        for h, hop in enumerate(self._hops):
            if hop[0].name == head and hop[0].how == "pairs":
                self._absent(hop[0], self._pos[h].block, self._pos[h + 1].block, [column])
        raise ValueError(f"{col!r}: {head!r} is neither a block of the route ({_names(labels)}) nor a relation "
                         f"of it with that column ({_names(via)})")

    def _is_path(self, col: str) -> bool:
        """Whether ``col`` names a column, ``block.column`` or ``relation.column`` of the route as
        written, names with spaces included (``"my loops.w"``), rather than an expression."""
        try:
            self._column(col)
        except ValueError:
            return False
        return True

    def _aggregated(self, p: int, name: str, values) -> "Chain":
        if self._genome._bare:                               # a join of objects: the values themselves
            return np.asarray(values)
        why = _bad_column(name)
        if why:
            raise ValueError(f"column name {name!r}: {why}")
        block = self._pos[p].block
        return Chain._start(self._genome, block, self._fwd[p], {name: freeze(np.asarray(values))},
                            label=f"{block} + {name} ({self._steps()})")

    def _compose(self, p: int, q: int) -> sp.csr_array:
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

    def _mat(self, h: int, flip: bool = False) -> sp.csr_array:
        """Hop ``h`` as a sparse array over (rows walked from, rows walked to), as it was when the hop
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
            for c in _mentioned(f[1]) & set(b.profiles()) - set(extra):
                b.flat(c)                                    # a kept profile raises
            keep = _evaluate(f"block {b.name!r}", list(extra) + b.columns(),
                             lambda c: extra[c] if c in extra else b.column(c), len(b), f[1])
        elif kind == "eq":
            keep = np.ones(len(mask), bool)
            for c, v in f[1].items():
                col = extra[c] if c in extra else b.flat(c)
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
            v = np.asarray(extra[col] if col in extra else b.flat(col), float)
            rows = np.flatnonzero(mask & ~np.isnan(v))
            rows = rows[np.argsort(-v[rows], kind="stable")][:n]
            keep = np.zeros(len(mask), bool)
            keep[rows] = True
            return mask & keep, rows
        mask = mask & keep
        return mask, (None if order is None else order[mask[order]])

    def _shared(self, b: _Block, other: "Chain") -> np.ndarray:
        """Rows of ``b`` that ``other`` selects too: the same rows, overlapping rows, or equal keys."""
        ob = other._genome._block(other.block)
        if ob is b:
            keep = np.zeros(len(b), bool)
            keep[other.rows()] = True
            return keep
        if b.kind in _INTERVALS and ob.kind in _INTERVALS:
            return b.data.overlap_any(ob.data.take(np.sort(other.rows())))
        if b.key is not None and ob.key is not None:
            return np.isin(b.column(b.key), ob.column(ob.key)[other.rows()])
        raise TypeError(f"cannot compare block {b.name!r} ({b.word}) with block {ob.name!r} ({ob.word}): two loci "
                        f"blocks are compared by overlap, two tables by their key columns (add(..., key=))")

    def _data(self):
        """The selected rows as a table of the block's own type (a Loci or a Props)."""
        b, rows = self._genome._block(self.block), np.sort(self.rows())
        if b.kind in _INTERVALS:
            out = b.data.take(rows)
            for c, v in b.extra.items():
                if v.ndim == 1:                              # a kept profile is not a column of the table
                    out[c] = v[rows]
            return out
        if b.kind == "table":
            return Props({c: b.column(c)[rows] for c in b.columns() if c not in b.profiles()})
        raise TypeError(f"either() across two tables works on loci and table blocks, not {b.says}")

    def _steps(self) -> str:
        """The route and its filters as one line: what the plan line shows after the genome's name."""
        def operand(other):
            text = other._steps()
            if other._genome.name != self._genome.name:
                text = f"{other._genome.name}: {text}"
            return text if text == other.block else f"({text})"

        def show(f):
            if f[0] == "expr":
                return f[1]
            if f[0] == "eq":
                return ", ".join(f"{k}={v!r}" for k, v in f[1].items())
            if f[0] == "link":
                target = operand(f[3]) if f[3] is not None else (f[1].a if f[2] else f[1].b)
                through = f" @ {f[1].name}" + (f"[{f[5]}]" if f[5] else "") if f[1].how == "pairs" else ""
                return f"{'-' if f[4] else '&'} {target}{through}"
            if f[0] == "set":
                return ("- " if f[2] else "& ") + operand(f[1])
            return f"top {f[1]}" + (f" by {f[2]}" if f[2] else "")
        steps = []
        for p, pos in enumerate(self._pos):
            via = ""
            if p:
                r, _, where = self._hops[p - 1][:3]
                weight = self._weight[len(r.name):] if (self._weight or "").startswith(r.name + ".") else ""
                via = (f" @ {r.name}{weight}{f'[{where}]' if where else ''} @ " if r.how == "pairs" else " @ ")
            name = (self._label if p == 0 and self._label is not None else pos.block) + (
                f".{pos.weight}" if pos.weight is not None else "")
            steps.append(via + name + "".join(f" [{show(f)}]" for f in pos.filters))
        return "".join(steps)

    def _text(self) -> str:
        """The steps, with the pairs block a join was left open on."""
        if self._via[0] is None:
            return self._steps()
        weight = self._weight[len(self._via[0]):] if (self._weight or "").startswith(self._via[0] + ".") else ""
        return self._steps() + f" @ {self._via[0]}{weight}" + (f"[{self._via[1]}]" if self._via[1] else "")

    def _plan(self) -> str:
        return f"Chain({self._genome.name}: {self._text()})"

    def _title(self, n: int, sep: str = " of ") -> str:
        if self._paired():
            return f"{n:,} pair{'' if n == 1 else 's'}{sep}{self._pos[0].block} and {self.block}"
        return f"{n:,} row{'' if n == 1 else 's'}{sep}{self.block}"

    def __repr__(self) -> str:
        n, frame, first = self._preview()
        head = f"{self._plan()}\n{self._title(n)}"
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
        return table_html(self._title(n, " · "), list(frame.columns), body,
                          gap_after=first - 1 if n > len(frame) else None, note=self._plan())


def _mentioned(expr: str) -> set:
    """The names an expression reads, a name in backticks as it is written."""
    text, held = _unquote(expr)
    return {held.get(x.id, x.id) for x in ast.walk(ast.parse(text, mode="eval")) if isinstance(x, ast.Name)}


def _pair_filter(expr: str, name: str) -> Optional[str]:
    """``expr`` over the columns of the pairs joined through ``name``, with that name before each
    column removed; None when the expression names no such column (it is about the block then)."""
    found, other = [], []
    text, held = _unquote(expr)

    class Columns(ast.NodeTransformer):
        def visit_Attribute(self, node):
            if isinstance(node.value, ast.Name) and held.get(node.value.id, node.value.id) == name:
                found.append(held.get(node.attr, node.attr))
                return ast.copy_location(ast.Name(id=node.attr, ctx=ast.Load()), node)
            return self.generic_visit(node)

        def visit_Name(self, node):
            if node.id not in ("inf", "nan"):
                other.append(held.get(node.id, node.id))
            return node

    tree = Columns().visit(ast.parse(text, mode="eval"))
    if found and other:
        raise ValueError(f"where({expr!r}) names columns of the joined pairs ({_names(name + '.' + c for c in found)}) "
                         f"and columns of the block ({_names(other)}); filter each in its own where()")
    return _requote(ast.unparse(tree), held) if found else None


def _show(x) -> str:
    """One operand of ``&`` or ``-`` as the plan line writes it."""
    if isinstance(x, Chain):
        text = x._text()
        return text if text == x.block else f"({text})"
    if isinstance(x, _Through):
        return f"Loci[{len(x.loci):,}] @ {x.name}" + (f"[{x.filter}]" if x.filter else "")
    return f"{type(x).__name__}[{len(x):,}]" if hasattr(x, "__len__") else type(x).__name__


def _evaluate(owner: str, names: list, column, n: int, expr: str, unit: str = "row", verb: str = "where") -> np.ndarray:
    """A boolean per row of a block (or per edge of a relation) from an expression over its columns.
    A name with spaces is written in backticks: ``"`H3K27ac ChIP` > 5"``."""
    import pandas as pd
    text, held = _unquote(expr)
    ids = {x.id for x in ast.walk(ast.parse(text, mode="eval")) if isinstance(x, ast.Name)}
    used = {held.get(i, i) for i in ids}
    unknown = sorted(used - set(names) - {"True", "False", "None", "inf", "nan"})
    if unknown:
        raise ValueError(f"{verb}({expr!r}): {owner} has no column {_names(unknown)}; it has {_names(names)}")
    frame = pd.DataFrame({i: column(held.get(i, i)) for i in ids if held.get(i, i) in names}, index=range(n))
    out = np.asarray(frame.eval(text, engine="python", local_dict={"inf": np.inf, "nan": np.nan}))
    if out.shape != (n,) or out.dtype != bool:
        raise ValueError(f"{verb}({expr!r}) must give one True / False per {unit} of {owner}; "
                         f"it gave {out.dtype} of shape {out.shape}")
    return out

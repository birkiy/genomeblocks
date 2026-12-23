"""Joins between objects: ``a @ b``, ``a @ loops @ b`` and longer routes, as a :class:`Chain`.

An expression between objects (``cre @ loops @ cre``) runs on a private scope made for it alone:
the objects are its steps, held by reference, each named by its kind (``loci``, ``pairs``,
``genes`` with its ``promoters``, ``records`` with their ``positions``, ``anchors``) and ``_2``,
``_3`` for the next object of that kind. How two steps meet is read from them: overlap for two
tables of intervals, a pairs object for the rows its loops join, the promoter of a gene, the
position of a record. A relation between two steps is a sparse array of the pairs of rows that
meet, built once per expression.
"""
from __future__ import annotations

import ast
import re
from functools import partial
from typing import Optional

import numpy as np
import scipy.sparse as sp

from ._ops import evaluate as _evaluate, operand as _operand, requote as _requote, unquote as _unquote
from ._props import freeze
from ._table import FrameTable, TableMixin
from .bedpe import Pairs
from .handles import _Handle
from .loci import STRANDS, Loci
from .records import Block, Table

_INTERVALS = ("loci",)                                      # steps whose rows are positions
_NAME = re.compile(r"^[A-Za-z_]\w*(\.[A-Za-z_]\w*)?$")     # a column, or label.column
_CORE = ("chrom", "start", "end", "strand", "length")


def _bad_column(name) -> Optional[str]:
    """Why ``name`` cannot be a column of a join, or None. A name with a space is written in
    backticks in an expression; a dot would read as ``label.column``."""
    if not isinstance(name, str) or not name.strip() or name != name.strip():
        return "a non-empty string without spaces at either end"
    if "." in name or "`" in name:
        return "a name without '.' or '`', so that where() and sum() can name it"
    return None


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


def _reached(m: sp.csr_array, mask: np.ndarray) -> np.ndarray:
    """Columns of ``m`` with an entry in a row of ``mask``: :func:`_reach` on the transpose of
    ``m``, read off ``m`` itself."""
    hit = np.zeros(m.shape[1], bool)
    hit[m.indices if mask.all() else m.indices[np.repeat(mask, np.diff(m.indptr))]] = True
    return hit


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
    list or tuple of numbers), rather than an object or a join of the package."""
    if isinstance(other, (str, bytes, TableMixin, _Handle, Block)):
        return False
    if isinstance(other, (list, tuple)):
        try:
            return np.asarray(other).dtype.kind in "biuf"
        except ValueError:                                  # ragged: not an array of numbers
            return False
    return isinstance(other, np.ndarray) or hasattr(other, "__array__")


def _names(values) -> str:
    return ", ".join(repr(v) for v in values) or "none"


def _is_genes(x) -> bool:
    return type(x).__name__ == "Genes"


def _one_region(x) -> Loci:
    """A region string or a Locus as a table of one row."""
    from .locus import Locus
    return Loci.from_records([Locus.parse(x)])


# ── steps and relations ──────────────────────────────────────────────────

class _Step:
    """One object of an expression as the engine reads it: its data and how it sits on the genome.
    ``kind`` is ``"loci"`` (rows are positions), ``"pairs"`` (rows are two positions) or
    ``"table"`` (records, which stand at the rows of the step ``place``)."""

    __slots__ = ("name", "data", "kind", "place")

    def __init__(self, name: str, data, kind: str, place: Optional[str] = None):
        self.name, self.data, self.kind, self.place = name, data, kind, place

    @property
    def says(self) -> str:
        """The kind as a message says it after "is"."""
        return "records" if self.kind == "table" else self.kind

    def __len__(self) -> int:
        if self.kind == "table":
            return len(next(iter(self.data.values()), ()))
        return len(self.data)

    def columns(self) -> list:
        if self.kind in _INTERVALS:
            return list(_CORE) + list(self.data.cols)
        return list(self.data.cols) if self.kind == "pairs" else list(self.data)

    def column(self, name: str) -> np.ndarray:
        d = self.data
        if self.kind in _INTERVALS:
            core = {"chrom": "chroms", "start": "starts", "end": "ends", "length": "lengths"}
            if name in core:
                return getattr(d, core[name])
            if name == "strand":
                return STRANDS[d.strands]
            if name in d.cols:
                return d.cols[name]
        elif self.kind == "pairs" and name in d.cols:
            return d.cols[name]
        elif self.kind == "table" and name in d:
            return d[name]
        raise ValueError(f"{self.name!r} has no column {name!r}; it has {_names(self.columns())}")

    def take(self, name: str, rows: np.ndarray):
        """Column ``name`` at ``rows`` as a table shows it: the chromosomes and the strands of
        intervals are read off their codes as pandas categories, as ``Loci.to_pandas()`` gives
        them, with no string per row."""
        if self.kind in _INTERVALS and name in ("chrom", "strand"):
            import pandas as pd
            from .interop import _chrom_categorical
            if name == "chrom":
                return _chrom_categorical(self.data, rows)
            return pd.Categorical.from_codes(self.data.strands[rows], STRANDS.tolist())
        return np.asarray(self.column(name))[rows]


class _Relation:
    """The distinct (row of ``a``, row of ``b``) pairs of one relation, built on first use.

    ``i``, ``j`` are the pairs, ``eid`` the edge of each pair and ``cols`` one value per edge.
    A relation of a step with itself lists every pair in both directions with one shared edge."""

    __slots__ = ("a", "b", "name", "how", "_build", "_shape", "i", "j", "eid", "cols", "_mats", "_ends")

    def __init__(self, a: str, b: str, name: str, how: str, build, shape):
        self.a, self.b, self.name, self.how, self._build, self._shape = a, b, name, how, build, shape
        self.i = self._ends = None
        self._mats = {}

    def __str__(self) -> str:
        return f"the pairs of {self.a!r} and {self.b!r}" + (f" through {self.name!r}" if self.how == "pairs" else "")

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
        """(row of ``a``, row of ``b``) of every edge, in edge order. A relation of a step with
        itself gives the lower row first."""
        if self._ends is None:
            self._edges()
            keep = self.i < self.j if self.a == self.b else slice(None)
            o = np.argsort(self.eid[keep], kind="stable")
            self._ends = (freeze(self.i[keep][o]), freeze(self.j[keep][o]))
        return self._ends

    def set(self, name: str, values) -> None:
        """Add or replace an edge column, one value per edge."""
        self.cols[name] = freeze(np.asarray(values))
        self._mats = {k: m for k, m in self._mats.items() if isinstance(k, bool)}     # filtered matrices are stale

    def mat(self, reverse: bool, where: Optional[str] = None) -> sp.csr_array:
        """CSR over (rows of the step walked from, rows of the step walked to); values = edge + 1.
        ``where`` keeps the edges for which an expression over the edge columns holds. Each
        direction is made the first time it is walked."""
        if where is not None:
            if (reverse, where) not in self._mats:
                m = self.mat(reverse).copy()
                keep = _evaluate(f"the pairs {self.name!r}", list(self.cols), self.cols.__getitem__, self.n_edges,
                                 where, "pair")
                m.data[~keep[m.data - 1]] = 0
                m.eliminate_zeros()
                self._mats[(reverse, where)] = m
            return self._mats[(reverse, where)]
        if reverse not in self._mats:
            if False not in self._mats:
                self._edges()
                m = _csr(self.eid + 1, self.i, self.j, self._shape)
                m.sort_indices()
                self._mats[False] = m
            if reverse:
                m = self._mats[False]
                if self.a != self.b:
                    m = m.T.tocsr()
                    m.sort_indices()
                self._mats[True] = m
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


def _by_pairs(la: Loci, lb: Loci, p: Pairs, same: bool, ends: bool = False):
    """Rows joined by a loop: one end of the loop overlaps the row of ``a``, the other the row of
    ``b``. Each edge sums every numeric column of the loops that join its two rows, each loop once,
    counts them in ``n`` and holds in ``d`` the distance between the midpoints of its two rows (inf
    on two chromosomes).

    ``ends=True`` takes ``lb`` to be the anchors of ``p`` themselves: the row of ``b`` is the
    other end of the loop, not a row that overlaps it (``loci @ loops`` read to the other ends)."""
    anchors = p.anchors
    a, b = np.asarray(p.a), np.asarray(p.b)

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
            for c, v in p.cols.items() if np.asarray(v).dtype.kind in "biuf"}
    cols.setdefault("n", np.bincount(edge, minlength=n))
    cis = la.codes[pi] == lb.codes[pj] if la.assembly is lb.assembly else la.chroms[pi] == lb.chroms[pj]
    d = np.full(n, np.inf)
    d[eid] = np.where(cis, np.abs(la.centers[pi] - lb.centers[pj]), np.inf)
    cols.setdefault("d", d)
    return pi, pj, eid, cols


def _by_rows(pointer):
    p = np.asarray(pointer, np.int64)
    r = np.flatnonzero(p >= 0)
    (i, j), _ = _distinct(r, p[r])
    return i, j, np.arange(len(i)), {}


# ── the scope of one expression ──────────────────────────────────────────

class _Scope:
    """The steps and relations of one expression between objects. Its steps are the objects
    themselves, held by reference. Each expression makes its own; nobody else sees it, and it goes
    with its result. A copy (:meth:`_view`) shares the steps and relations built so far."""

    def __init__(self):
        self._steps: dict = {}             # name -> _Step
        self._relations: dict = {}         # (a, b) sorted -> {relation name: _Relation}
        self._objects: dict = {}           # step -> the object it is
        self._base: dict = {}              # step -> its kind, the label it goes by

    def _view(self) -> "_Scope":
        view = object.__new__(type(self))
        view._steps, view._objects, view._base = dict(self._steps), dict(self._objects), dict(self._base)
        view._relations = {k: dict(slot) for k, slot in self._relations.items()}
        return view

    def __getitem__(self, name: str) -> "Chain":
        return Chain._start(self, name, np.ones(len(self._steps[name]), bool))

    def _step(self, name) -> _Step:
        return self._steps[name]

    def _name_of(self, obj) -> Optional[str]:
        """The step that is this very object, or None."""
        name = next((n for n, o in self._objects.items() if o is obj), None)
        if name is None and isinstance(obj, Loci):
            name = next((n for n, s in self._steps.items() if s.data is obj), None)
        return name

    def _fresh(self, base: str) -> str:
        name, k = base, 1
        while name in self._steps:
            k += 1
            name = f"{base}_{k}"
        return name

    def _put(self, step: _Step, obj, base: str) -> str:
        self._steps[step.name], self._objects[step.name], self._base[step.name] = step, obj, base
        return step.name

    def _add(self, obj) -> str:
        """Add an object as a step of its kind and return the step's name."""
        if isinstance(obj, Loci):
            return self._put(_Step(self._fresh("loci"), obj, "loci"), obj, "loci")
        if isinstance(obj, Pairs):
            return self._put(_Step(self._fresh("pairs"), obj, "pairs"), obj, "pairs")
        if _is_genes(obj):                                  # gene records stand at one promoter each
            from ._ops import gene_windows
            frame = obj.to_pandas("genes")
            table = Table({c: frame[c].to_numpy() for c in frame.columns if c not in ("span", "tss")})
            windows, row = gene_windows(obj)
            return self._records(obj, "genes", table, windows, row, "promoters", None)
        if isinstance(obj, Block):                          # records stand at their positions
            at, row = obj._placed()
            return self._records(obj, "records", obj.data, at, np.arange(len(obj)) if row is None else row,
                                 "positions", at)
        raise TypeError(f"a Loci, a Pairs, a Genes, a gb.Block, a Locus or a region string, not {type(obj).__name__}")

    def _records(self, obj, base: str, table, at: Loci, row, place_base: str, place_obj) -> str:
        """Add records and the positions they stand at, joined by the row of each record's position."""
        name = self._fresh(base)
        place = self._name_of(at)
        if place is None:
            place = self._fresh(place_base)
            self._put(_Step(place, at, "loci"), place_obj, place_base)
        self._put(_Step(name, table, "table", place), obj, base)
        n = len(next(iter(table.values()), ()))
        rel = _Relation(name, place, "position", "rows", partial(_by_rows, row), (n, len(at)))
        self._relations.setdefault(tuple(sorted((name, place))), {})[rel.name] = rel
        return name

    def _with(self, obj):
        """``(scope, step name)`` in which ``obj`` is a step: this scope when it already holds that
        very object, else a copy with it added. A Locus or a region string is a table of one row."""
        if isinstance(obj, str) or (not isinstance(obj, (Loci, Pairs, Block)) and not _is_genes(obj)
                                    and hasattr(obj, "chrom") and hasattr(obj, "start")):
            obj = _one_region(obj)
        name = self._name_of(obj)
        if name is not None:
            return self, name
        view = self._view()
        return view, view._add(obj)

    def _as_object(self, chain: "Chain"):
        """The rows a chain holds as the object they are rows of (a Loci, a Pairs, a Genes or a
        ``gb.Block``), with its columns."""
        return self._objects[chain.block].take(chain.mask())

    def _direct(self, A: _Step, B: _Step) -> bool:
        """Whether two steps meet without going through the positions records stand at."""
        slot = self._relations.get(tuple(sorted((A.name, B.name))), {})
        return any(x.how != "pairs" for x in slot.values()) or (A.kind in _INTERVALS and B.kind in _INTERVALS)

    def _hop(self, x: str, y: str, via: Optional[str] = None):
        """The relation between two steps and whether it is walked from its ``b`` side: through the
        pairs step ``via``, else the one the two steps have by themselves (overlap, or the position
        of a record). A relation is built the first time it is asked for, and kept."""
        A, B = self._steps[x], self._steps[y]
        key = tuple(sorted((x, y)))
        slot = self._relations.setdefault(key, {})
        if via is not None:
            r = slot.get(via)
            if r is None:
                for s in (A, B):
                    if s.kind not in _INTERVALS:
                        raise TypeError(f"the pairs {via!r} join rows that have positions; {s.name!r} is {s.says}")
                r = _Relation(x, y, via, "pairs", partial(_by_pairs, A.data, B.data, self._steps[via].data, x == y),
                              (len(A), len(B)))
                slot[via] = r
            return r, r.a != x
        r = next((q for q in slot.values() if q.how != "pairs"), None)
        if r is None:
            if x == y:
                raise ValueError(f"{x!r} meets itself only through pairs: {x} @ pairs @ {x}")
            if A.kind not in _INTERVALS or B.kind not in _INTERVALS:
                raise ValueError(f"{x!r} ({A.says}) and {y!r} ({B.says}) do not meet by themselves; two tables of "
                                 f"intervals meet by overlap")
            r = _Relation(x, y, "overlap", "overlap", partial(_by_overlap, A.data, B.data), (len(A), len(B)))
            slot[r.name] = r
        return r, r.a != x


# ── joins ────────────────────────────────────────────────────────────────

class _Pos:
    """One step on a chain's route, the filters applied while standing on it, and the column of
    the step chosen as the weight of the join (``calls.dosage``), if any."""
    __slots__ = ("block", "filters", "weight")

    def __init__(self, block: str, filters: tuple, weight: Optional[str] = None):
        self.block, self.filters, self.weight = block, filters, weight


class Chain(FrameTable):
    """A join of objects: ``a @ b`` (rows that overlap), ``a @ loops`` (rows of ``a`` seen through
    the loops, to their other ends), ``a @ loops @ b`` (rows of ``a`` and rows of ``b`` joined by a
    loop, one end on each) and longer routes. A Genes stands at its promoters and a ``gb.Block``
    at the positions of its records.

    A join is the table of its pairs of rows (:meth:`collect`); several loops between the same two
    rows are one pair, their columns summed and counted in ``n``. ``count``, ``sum``, ``max``,
    ``min`` and ``mean`` reduce it to one value per row of the object it starts from,
    :meth:`array` gives it as a sparse array, and ``join @ values`` is the product of that array
    with numbers. ``obj & join`` and ``obj - join`` keep the rows of ``obj`` that meet (or do not
    meet) the rows the join reaches; ``join & obj`` keeps the rows of the object it starts from
    whose pairs reach ``obj``.

    Steps are labelled by kind, ``loci``, ``pairs``, ``genes``, ``promoters``, ``records``,
    ``positions`` or ``anchors``, with ``_2``, ``_3`` for the next step of that kind, left to right.
    A column only one step has is written bare (``sum("cf")``); a name several steps have is
    written ``label.column`` (``loci_2.start``). Column names must not contain ``.``."""

    # _pos: the steps of the route, the filters applied on each and the column chosen as the weight
    # on one of them. _weight: the column of a pairs step chosen as the weight, as "pairs.score".
    # _hops: per hop the relation, its direction, its edge filter and the two matrices it had when
    # the hop was written. _fwd: per step the rows selected walking forward. _label: what the rows of
    # the first step are, when not an object. _via: the pairs step a join was left open on, and its
    # filter. _shut: a join left open on pairs (cre @ loops), closed on the other ends of the pairs.
    __slots__ = ("_scope", "_pos", "_hops", "_fwd", "_label", "_via", "_weight", "_alive", "_shut")
    __iter__ = None                                         # a join is a table, not a sequence of rows

    def __init__(self, scope: _Scope, pos: tuple, hops: tuple, fwd: tuple, label: Optional[str] = None,
                 via: tuple = (None, None), weight: Optional[str] = None):
        self._scope, self._pos, self._hops, self._via, self._weight = scope, pos, hops, via, weight
        self._fwd, self._label = fwd, label
        self._alive = self._shut = None

    @classmethod
    def _start(cls, scope: _Scope, block: str, mask: np.ndarray, label: Optional[str] = None) -> "Chain":
        return cls(scope, (_Pos(block, ()),), (), (mask,), label)

    def _on(self, scope: _Scope, via: tuple = (None, None)) -> "Chain":
        """This chain on another scope that holds the same steps, or with another open mark."""
        return Chain(scope, self._pos, self._hops, self._fwd, self._label, via, self._weight)

    def _open(self) -> bool:
        """Whether the join is left open on pairs, ``cre @ loops``."""
        return self._via[0] is not None

    def _closed(self) -> "Chain":
        """``cre @ loops`` read to the other ends of the pairs: a join of the rows of ``cre`` and the
        anchors of ``loops``, an anchor being the end opposite the one a row meets. Made once."""
        if self._shut is None:
            via, edge = self._via
            view = self._scope._view()
            P = view._step(via)
            anchors = P.data.anchors
            name = view._name_of(anchors)
            if name is None:
                name = view._put(_Step(view._fresh("anchors"), anchors, "loci"), anchors, "anchors")
            here = self._on(view)
            A = view._step(here.block)
            r = _Relation(A.name, name, via, "pairs", partial(_by_pairs, A.data, anchors, P.data, False, True),
                          (len(A), len(anchors)))
            view._relations.setdefault(tuple(sorted((A.name, name))), {})[via] = r
            self._shut = here._step(name, r, r.a != A.name, edge)
        return self._shut

    def _pair_edges(self):
        """``(row of the first step, row of the second, edge)`` of every joined pair of a join of two
        steps, in the order of :meth:`collect`."""
        if len(self._pos) != 2:
            raise ValueError(f"a value per joined pair is read on a join of two steps; this join walks "
                             f"{len(self._pos)} ({', '.join(self._labels())})")
        rows, edges = self._routes([0, 1])
        return rows[0], rows[1], edges[0]

    def __setitem__(self, name: str, values) -> None:
        """``join[name] = values``: a column of a join of two steps, one value per joined pair in
        the order of :meth:`collect`. ``sum(name)``, ``where`` and ``collect`` read it, as a join
        made from this one does. A pair of a table with itself is one pair, so its two orientations
        take one value."""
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
        r.set(name, full)

    def measure(self, handle, **options) -> np.ndarray:
        """The contacts between the two rows of each joined pair of a join of two steps, in the
        order of :meth:`collect`: ``(pro @ loops @ cre).measure(gb.Contacts.read("hic.mcool"))``.
        ``handle`` is a ``gb.Contacts`` or a path, and the options those of
        :func:`~genomeblocks.handles.read_contacts`. ``share=True`` shares each pixel among every
        pair of the two tables the join's pairs could hold. Nothing is kept: ``join[name] =
        join.measure(...)`` keeps it."""
        from .handles import read_contacts
        c = self._closed() if self._open() else self
        _, _, edge = c._pair_edges()
        r = c._hops[0][0]
        A, B = c._scope._step(r.a), c._scope._step(r.b)
        for x in (A, B):
            if x.kind not in _INTERVALS:
                raise TypeError(f"contacts are measured between rows with positions; {x.name!r} is {x.says}")
        i, j = r.ends()
        return read_contacts(A.data, i, B.data, j, handle, what="pairs of rows", **options)[edge]

    def _bare_expr(self, expr: str) -> str:
        """An expression over a join, its bare names written as the chain reads them: a column of the
        pairs of the last join as ``pairs.column``, ``label.column`` of the last step as the bare
        column. A name of both needs its step."""
        labels = self._labels()
        if self._via[0] is not None:
            rel = self._via[0]
            pair = set(self._scope._step(rel).columns()) | {"n", "d"}
        elif self._hops:
            rel = self._hops[-1][0].name
            pair = set(self._hops[-1][0]._edges().cols)
        else:
            return expr
        own = set(self._scope._step(self.block).columns())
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

    # ── building ─────────────────────────────────────────────────────────
    def _filtered(self, f: tuple) -> "Chain":
        last = self._pos[-1]
        mask = self._apply(self._scope._step(last.block), f, self._fwd[-1])
        return Chain(self._scope, self._pos[:-1] + (_Pos(last.block, last.filters + (f,), last.weight),), self._hops,
                     self._fwd[:-1] + (mask,), self._label, self._via, self._weight)

    @property
    def block(self) -> str:
        """The step the join stands on (the one it ends on)."""
        return self._pos[-1].block

    def where(self, expr: Optional[str] = None, **equals) -> "Chain":
        """Keep the pairs for which ``expr`` holds. An expression over the columns of the joined
        pairs filters the pairs (``j.where("cf > 5")``, or ``pairs.cf``); one over the columns of the
        step the join ends on keeps rows of that step. ``column=value`` keywords test equality on
        that step."""
        if expr is None and not equals:
            raise ValueError("where() needs an expression or column=value keywords")
        c = self
        if expr is not None:
            if not isinstance(expr, str):
                raise TypeError(f"where() takes an expression string, not {type(expr).__name__}")
            expr = self._bare_expr(expr)
            via, old = self._via
            if via is not None and _pair_filter(expr, via) is not None:     # an open join: its pairs, when it closes
                new = _pair_filter(expr, via)
                c = c._on(c._scope, (via, new if old is None else f"({old}) and ({new})"))
            else:
                pairs = _pair_filter(expr, self._hops[-1][0].name) if self._hops else None
                c = c._edges_where(pairs) if pairs is not None else c._filtered(("expr", expr))
        return c._filtered(("eq", dict(equals))) if equals else c

    def _weighted_by(self, name: str) -> "Chain":
        """The rows of one step (or a pairs step, whole) with its number column ``name`` chosen as the
        weight of a join: ``a @ loops.score @ b`` and ``a @ calls.dosage``."""
        b = self._scope._step(self.block)
        if b.kind == "pairs":
            out = self._on(self._scope, self._via)
            out._weight = name
            return out
        pos = self._pos[0]
        return Chain(self._scope, (_Pos(pos.block, pos.filters, name),), self._hops, self._fwd, self._label,
                     self._via, self._weight)

    def _chosen(self) -> Optional[str]:
        """The weight the join was written with, named as :meth:`array` and :meth:`sum` take it:
        ``"pairs.score"``, or ``"records.dosage"`` with the label of the step in the route. None
        without one."""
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

    def _adopt(self, other):
        """``(this chain, other as a chain)`` once an object has become a step of a copy of the
        scope (or the step it already is). Anything else is returned as it came."""
        from ._ops import Weighted
        other = _operand(other)
        if isinstance(other, Weighted):                     # loops.score, calls.dosage: the object, weighted
            here, chain = self._adopt(other.obj)
            return (here, chain._weighted_by(other.column)) if isinstance(chain, Chain) else (self, other)
        if isinstance(other, (Loci, Pairs, Block, str)) or _is_genes(other) or (
                not isinstance(other, (Chain, _Handle)) and hasattr(other, "chrom") and hasattr(other, "start")):
            scope, name = self._scope._with(other)
            return self._on(scope, self._via), scope[name]
        return self, other

    def _mine(self, other: "Chain") -> bool:
        """Whether the step ``other`` stands on is a step of this chain's scope."""
        return other._scope._steps.get(other.block) is self._scope._steps.get(other.block)

    def _kind(self) -> str:
        return self._scope._step(self.block).kind

    def _whole(self) -> bool:
        """Whether the chain is one object as it was given: every row."""
        return self._label is None and not self._hops and not self._pos[0].filters

    def _head(self) -> "Chain":
        """The rows the chain starts from, as a chain of their own."""
        return Chain(self._scope, self._pos[:1], (), self._fwd[:1], self._label)

    def _tail(self) -> "Chain":
        """The rows the chain ends on, as a chain of their own. Pairs named last stay named."""
        if not self._hops:
            return self
        return Chain._start(self._scope, self.block, self._fwd[-1], label=f"({self._steps()})")._on(
            self._scope, self._via)

    def _placed(self, facing: Optional[_Step] = None) -> "Chain":
        """The chain joined to the positions its records stand at (the promoters of genes, the
        ``at`` of a :class:`Block`), when what it faces has positions: rows of its own, or records
        that stand somewhere. Pairs are faced with ``facing=None``."""
        scope, A = self._scope, self._scope._step(self.block)
        if A.kind != "table":
            return self
        if facing is not None and (facing is A or facing.name == A.place or facing.kind not in _INTERVALS
                                   and facing.place is None or scope._direct(A, facing)):
            return self
        return self._joined(scope[A.place])

    # numpy hands ``values @ chain`` back to the chain, which takes it as the product with its array
    __array_ufunc__ = None

    def __matmul__(self, other):
        if _is_values(other):
            return self._times(other, False)
        return self._joined(other)

    def __rmatmul__(self, other):
        if _is_values(other):
            return self._times(other, True)
        return NotImplemented

    def _times(self, values, left: bool) -> np.ndarray:
        """``join @ values`` (``values @ join`` when ``left``): the product of :meth:`array` with a
        numeric array, as a numpy array. It is the plain product, so a NaN value stays NaN in every
        value it is part of."""
        if self._open():
            return self._closed()._times(values, left)
        shown = "values @ join" if left else "join @ values"
        if not self._hops:
            raise ValueError(f"{shown} is the product of a join with an array; {self._labels()[0]!r} is one object, "
                             f"so write the join: a @ b @ values")
        v = np.asarray(values)
        if v.dtype.kind not in "biuf" or v.ndim not in (1, 2):
            raise TypeError(f"{shown}: values is a numeric array of 1 or 2 dimensions, got "
                            f"{v.ndim}-dimensional {v.dtype}")
        m = self.array()
        p = 0 if left else len(self._pos) - 1
        n, got = m.shape[0 if left else 1], v.shape[-1 if left else 0]
        if n != got:
            which = "starts from" if left else "ends on"
            raise ValueError(f"{shown}: values holds one value per row of {self._labels()[p]!r}, the step the join "
                             f"{which}, which has {n:,} rows; got {got:,}")
        return v @ m if left else m @ v

    def _joined(self, other) -> "Chain":
        if isinstance(other, _Handle):
            raise other._rowless()
        here, other = self._adopt(other)
        if not isinstance(other, Chain):
            raise TypeError(f"@ takes a Loci, a Pairs, a Genes, a gb.Block, a Locus or a region string, not "
                            f"{type(other).__name__}")
        scope = here._scope
        if not here._mine(other):
            raise TypeError("a join is not taken on the right of @; write the route left to right, a @ loops @ b @ c, "
                            "and test rows against a join with & or -")
        via, edge = here._via
        B = scope._step(other._pos[0].block)
        if B.kind == "pairs":                               # the join stays open until the next step
            if via is not None:
                raise ValueError(f"two pairs in a row ({via!r}, {B.name!r}): name the table between them, as "
                                 f"a @ loops @ b @ loops_2")
            here = here._placed()
            if here._kind() not in _INTERVALS:
                raise TypeError(f"the pairs {B.name!r} join rows that have positions; {here.block!r} is "
                                f"{scope._step(here.block).says}")
            here = here._on(scope, (B.name, None))
            if other._weight is not None:                   # a @ loops.score: the column the join sums
                here._one_weight(f"{B.name}.{other._weight}")
                here._weight = f"{B.name}.{other._weight}"
            return here
        if via is None:
            here = here._placed(B)
        A = scope._step(here.block)
        if (B.kind == "table" and A.kind in _INTERVALS                         # records are reached through
                and (via is not None or (A.name != B.place and not scope._direct(A, B)))):  # their positions
            return here._joined(scope[B.place])._joined(other)
        r, reverse = scope._hop(A.name, B.name, via)
        return here._step(B.name, r, reverse, edge)._follow(other)

    def _step(self, target: str, r: _Relation, reverse: bool, where: Optional[str]) -> "Chain":
        """The chain one step further along a relation, on every row it reaches. The array that
        walks the hop backwards is kept with it when the pairs are filtered, since their columns
        can change later; without a filter it is the relation's, asked for when needed."""
        out = r.mat(reverse, where)
        back = None if where is None else r.mat(not reverse, where)
        return Chain(self._scope, self._pos + (_Pos(target, ()),), self._hops + ((r, reverse, where, out, back),),
                     self._fwd + (_reached(out, self._fwd[-1]),), self._label, weight=self._weight)

    def _follow(self, other: "Chain") -> "Chain":
        """Keep the weight chosen on the step ``other`` stands for, which this chain now stands on."""
        self._one_weight(other._chosen())
        weight = other._pos[0].weight
        if weight is None:
            return self
        last = self._pos[-1]
        return Chain(self._scope, self._pos[:-1] + (_Pos(last.block, last.filters, weight),), self._hops,
                     self._fwd, self._label, self._via, self._weight)

    def _edges_where(self, where: str) -> "Chain":
        """The chain with the pairs of its last join filtered on their own columns."""
        r, reverse, old = self._hops[-1][:3]
        where = where if old is None else f"({old}) and ({where})"
        out, back = r.mat(reverse, where), r.mat(not reverse, where)
        last = self._pos[-1]
        b, mask = self._scope._step(last.block), _reached(out, self._fwd[-2])
        for f in last.filters:
            mask = self._apply(b, f, mask)
        return Chain(self._scope, self._pos, self._hops[:-1] + ((r, reverse, where, out, back),),
                     self._fwd[:-1] + (mask,), self._label, self._via, self._weight)

    # ── testing: & and - ─────────────────────────────────────────────────
    def __and__(self, other):
        return self._as_object(self._test(other, False))

    def __sub__(self, other):
        return self._as_object(self._test(other, True))

    def _as_object(self, chain: "Chain"):
        """What ``&`` and ``-`` give: the rows as the object they are rows of."""
        return chain._scope._as_object(chain)

    def _set(self, other: "Chain", negate: bool) -> "Chain":
        """Keep (or drop) the rows ``other`` selects too: the same rows, or overlapping rows."""
        return self._filtered(("set", other, negate))

    def _link(self, other, via: Optional[str], where: Optional[str], negate: bool) -> "Chain":
        """Keep (or drop) the rows that a relation joins to the rows of ``other``."""
        here, other = self._adopt(other)
        if not here._mine(other):
            raise TypeError("a join is tested against an object, as loci & (b @ loops), not against another join")
        if via is None:
            via, where = other._via
        r, reverse = here._scope._hop(here.block, other.block, via)
        return here._filtered(("link", r, reverse, None if other._whole() else other, negate, where))

    def _test(self, other, negate: bool) -> "Chain":
        """``&`` and ``-``: the rows on the left that meet (or do not meet) the rows on the right."""
        if isinstance(other, _Handle):
            raise other._rowless()
        other = _operand(other)
        scope = self._scope
        if isinstance(other, Block) or _is_genes(other):
            here, other = self._adopt(other)
            return here._test(other, negate)
        if isinstance(other, Pairs):
            other = other._used_anchors().anchors           # a pair meets by either anchor
        elif isinstance(other, str) or (not isinstance(other, (Chain, Loci)) and hasattr(other, "chrom")
                                        and hasattr(other, "start")):
            other = _one_region(other)
        if self._hops:                                      # a join answers with the rows it starts from
            hit = self._tail()._test(other, False)
            reach = _reach(self._compose(0, len(self._pos) - 1), hit._fwd[-1])
            return Chain._start(scope, self._pos[0].block, self._fwd[0] & (reach != negate),
                                label=f"{self._text()} {'-' if negate else '&'} {_show(other)}")
        if isinstance(other, Loci) and scope._name_of(other) is not None:
            other = scope[scope._name_of(other)]             # a step of the scope: compared as that step is
        if isinstance(other, Chain) and other._hops:
            other = other._tail()                           # a join is tested on the rows it ends on
        if not isinstance(other, (Chain, Loci)):
            raise TypeError(f"& and - take a Loci, a Pairs, a Genes, a join, a gb.Block, a Locus or a region "
                            f"string, not {type(other).__name__}")
        loose = isinstance(other, Loci)
        tagged = isinstance(other, Chain) and other._via[0] is not None
        A = scope._step(self.block)
        via, edge = self._via
        if via is not None:                                 # a @ loops on the left: joined through loops
            if tagged:
                raise ValueError("pairs on both sides of the test; name them once: (a @ loops) & b, or a & b @ loops")
            if isinstance(other, Chain):
                B = other._scope._step(other.block)
                if B.kind == "table" and self._mine(other):
                    other = scope[B.place] if other._whole() else scope[B.place]._test(other, False)
            return self._on(scope)._link(other, via, edge, negate)
        B = None if loose else other._scope._step(other.block)
        if A.kind == "table" and (loose or tagged or (
                self._mine(other) and (B.kind in _INTERVALS or (B.kind == "table" and B is not A))
                and B.name != A.place and not scope._direct(A, B))):
            return self._link(scope[A.place]._test(other, False), None, None, negate)  # where the records stand
        if loose or tagged:
            return self._link(other, None, None, negate)
        if not self._mine(other) or B is A or (A.kind in _INTERVALS and B.kind in _INTERVALS):
            return self._set(other, negate)                 # the same step, or overlap
        if B.kind == "table" and A.kind in _INTERVALS and A.name != B.place and not scope._direct(A, B):
            return self._test(scope[B.place] if other._whole() else scope[B.place]._test(other, False), negate)
        return self._link(other, None, None, negate)

    # ── reductions ───────────────────────────────────────────────────────
    def count(self, by: Optional[str] = None) -> np.ndarray:
        """Per row of the object the join starts from, the number of distinct rows it is joined to,
        as a numpy array. ``by`` names the step it ends on (its label) to count per row of that
        object instead; ``sum``, ``max``, ``min`` and ``mean`` take ``by`` the same way:
        ``(cre @ loops @ genes).count(by="genes")``."""
        if self._open():
            return self._closed().count(by)
        p, last = self._by(by), len(self._pos) - 1
        return np.asarray(self._compose(p, 0 if p == last else last).sum(axis=1))

    def array(self, weight: Optional[str] = None) -> sp.csr_array:
        """The join as a scipy sparse array (``csr_array``): one row per row of the object it starts
        from, one column per row of the object it ends on. From here on it is linear algebra: on a
        sparse array ``*`` is element-wise and ``@`` the matrix product, so ``C * a`` weighs each
        entry and ``C @ a`` sums over the rows the join ends on, and ``C.sum(axis=1)`` is a 1-D
        array. ``join @ values`` is ``join.array() @ values``. ``np.asarray(join)`` is something
        else: the table of the join, as ``collect()`` gives it.

        Without a weight an entry is 1 where two rows are joined, as int64, so that products of
        such arrays count. ``weight`` names one of three things, and an entry is then a sum over
        what lies between the two rows:

        - a column of the pairs the join went through (``"cf"``, ``"pairs.cf"``): the sum of that
          column over the pairs that join the two rows, each pair once;
        - a number column of a step of the route (``"records.dosage"``): the sum of that column over
          the distinct rows of that step on a route between the two rows. A row counts once for a
          pair of rows however many routes pass through it, and NaN adds 0;
        - a step of the route by its label (``"records"``): the number of its distinct rows between
          the two rows, as integers.

        A join written with a weight, ``a @ loops.score @ b`` or ``a @ calls.dosage``, uses that
        weight when none is given."""
        if self._open():
            return self._closed().array(weight)
        weight = self._chosen() if weight is None else weight
        last = len(self._pos) - 1
        if weight is None:
            return self._compose(0, last)
        labels = self._labels()
        if weight in labels:
            q = labels.index(weight)                         # pattern, a step, pattern: its rows counted once
            return (self._compose(0, q) @ self._compose(q, last)).astype(np.int64, copy=False)
        hop, q, column = self._column(weight)
        if hop is not None:
            # pattern, weighted step, pattern: a weight is never multiplied by the number of routes to it
            return (self._compose(0, hop) @ self._weighted(hop, column) @ self._compose(hop + 1, last)).tocsr()
        values = np.asarray(self._scope._step(self._pos[q].block).column(column))
        if values.dtype.kind not in "biuf":
            raise TypeError(f"array({weight!r}): {labels[q]}.{column} is not a number column, so it cannot "
                            f"weigh a join")
        weighted = sp.diags_array(np.nan_to_num(np.asarray(values, float)), offsets=0, format="csr")
        return (self._compose(0, q) @ weighted @ self._compose(q, last)).tocsr()

    def _weighted(self, hop: int, column: str) -> sp.csr_array:
        """Join ``hop`` of the route as a sparse array over (rows it leaves, rows it reaches) whose
        values are the pair column ``column``, on the rows that lie on a complete route. NaN is 0."""
        alive, r = self._run(), self._hops[hop][0]
        m = (_diag(alive[hop]) @ self._mat(hop) @ _diag(alive[hop + 1])).tocsr().astype(np.float64)
        m.data = np.nan_to_num(np.asarray(r.cols[column], float))[m.data.astype(np.int64) - 1]
        return m

    def sum(self, col=None, by: Optional[str] = None) -> np.ndarray:
        """Per row of the object the join starts from, the sum of ``col`` over the distinct rows (or
        pairs) it is joined to, as a numpy array. NaN adds 0.

        ``col`` is a column of one step (``"sig"``), or of the pairs the join went through
        (``"cf"``), written ``label.column`` when several steps have it (``"loci_2.sig"``,
        ``"pairs.cf"``). An expression over such names is summed over the distinct routes through
        the steps it names: ``sum("cf * loci_2.sig")``.

        A join with a weight, ``a @ loops.score @ b`` or ``a @ calls.dosage``, sums that weight when
        no column is given. That adds each pair, or each row of the weighted step, once per row of
        the object the join starts from, and the row sums of :meth:`array` add it once for each row
        of the object the join ends on that it leads to, so the two differ where it leads to
        several. ``sum(1)`` and ``sum(0)`` are the row and column sums of :meth:`array`.
        ``join @ values`` is the plain product with :meth:`array`, where a NaN value stays NaN;
        ``sum`` leaves NaN out."""
        return self._reduce("sum", col, by)

    def max(self, col=None, by: Optional[str] = None) -> np.ndarray:
        """Per row of the object the join starts from, the largest value of ``col`` over the
        distinct rows (or pairs) it is joined to, with the forms of :meth:`sum`. A row joined to
        nothing, or to values that are all NaN, gives NaN; NaN values are left out. ``max(1)`` and
        ``max(0)`` reduce the stored entries of :meth:`array` along that axis."""
        return self._reduce("max", col, by)

    def min(self, col=None, by: Optional[str] = None) -> np.ndarray:
        """Per row of the object the join starts from, the smallest value of ``col``, as :meth:`max`
        gives the largest."""
        return self._reduce("min", col, by)

    def mean(self, col=None, by: Optional[str] = None) -> np.ndarray:
        """Per row of the object the join starts from, the mean of ``col`` over the distinct rows (or
        pairs) it is joined to: the sum of the values that are not NaN divided by their number. A
        row joined to nothing, or to values that are all NaN, gives NaN. ``mean(1)`` and ``mean(0)``
        reduce the stored entries of :meth:`array` along that axis."""
        return self._reduce("mean", col, by)

    def _reduce(self, op: str, col, by: Optional[str]) -> np.ndarray:
        """``sum``, ``max``, ``min`` or ``mean`` of a join: one value per row of the step ``by``
        (default: the one it starts from), over the things :meth:`sum` adds."""
        if self._open():
            return self._closed()._reduce(op, col, by)
        if isinstance(col, (int, np.integer)) and not isinstance(col, bool):
            if col not in (0, 1):
                raise ValueError(f"{op}(axis) of a join is {op}(1), per row of the object it starts from, or "
                                 f"{op}(0), per row of the object it ends on; got {col}")
            m = self.array()
            if col == 0:
                m = m.T.tocsr()                              # rows of the transpose: a symmetric join gives
            if op == "sum":                                  # sum(0) equal to sum(1), bit for bit
                return m.sum(axis=1)
            return _per_row(op, m, m.data)
        if col is None:
            col = self._chosen()
            if col is None:
                raise TypeError(f"{op}() needs a column, or a join with a weight: (a @ loops.score @ b).{op}(), "
                                f"(a @ calls.dosage).{op}()")
        p = self._by(by)
        text, held = _unquote(col)
        if held and _NAME.match(text):                       # `class`, `my col`: a name in backticks
            col = ".".join(held.get(x, x) for x in text.split("."))
        if not (_NAME.match(col) or self._is_path(col)):
            return self._reduce_of(op, col, p)
        hop, q, column = self._column(col)
        alive = self._run()
        if hop is None:
            v = np.asarray(self._scope._step(self._pos[q].block).column(column), float)
            reach = self._compose(p, q)
            if op == "sum":
                return np.asarray(reach @ np.nan_to_num(v))
            return _per_row(op, reach, v[reach.indices])
        r = self._hops[hop][0]
        m = self._mat(hop)                                   # rows at hop -> rows at hop + 1, values = edge + 1
        m = (_diag(alive[hop]) @ m @ _diag(alive[hop + 1])).tocoo()
        row, col, edge = m.row[m.data > 0], m.col[m.data > 0], m.data[m.data > 0] - 1
        side, at = (row, hop) if p <= hop else (col, hop + 1)
        touch = _csr(np.ones(len(edge), np.int64), side, edge, (len(alive[at]), r.n_edges))
        reach = (self._compose(p, at) @ touch).tocsr()
        reach.sort_indices()                                 # edges in order, each once per row of `by`
        values = np.asarray(r.cols[column], float)[reach.indices]
        if op != "sum":
            return _per_row(op, reach, values)
        reach.data = np.nan_to_num(values)
        # the bits of array().sum(1) on a join a @ loops @ b; on a longer route that adds a pair once for
        # every row of the last step it leads to, and this once
        return np.asarray(reach.sum(axis=1))

    def _reduce_of(self, op: str, expr: str, p: int) -> np.ndarray:
        """``sum`` (``max``, ``min``, ``mean``) of an expression: one value per distinct route
        through the steps it names."""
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
                hop, q, column = chain._column(held.get(node.id, node.id))   # the one step that has it
                head = chain._hops[hop][0].name if hop is not None else labels[q]
                alias = want.setdefault((head, column), f"_{len(want)}")
                return ast.copy_location(ast.Name(id=alias, ctx=ast.Load()), node)

        text = ast.unparse(Names().visit(ast.parse(text, mode="eval")))
        chosen = {labels[p]: []}
        for head, column in want:
            if head in labels:
                self._scope._step(self._pos[labels.index(head)].block).column(column)
                chosen.setdefault(head, []).append(column)
            elif via.count(head) == 1:
                h = via.index(head)
                if column not in self._hops[h][0]._edges().cols:
                    raise ValueError(f"{op}({expr!r}): the pairs {head!r} have no column {column!r}; they have "
                                     f"{_names(self._hops[h][0].cols)}")
                chosen.setdefault(labels[h], [])
                chosen.setdefault(labels[h + 1], [])
            elif head in via:
                raise ValueError(f"{op}({expr!r}): {via.count(head)} joins of the route go through {head!r}; "
                                 f"{op} one at a time")
            else:
                raise ValueError(f"{op}({expr!r}): {head!r} is neither a step of the route ({_names(labels)}) nor "
                                 f"pairs of it ({_names(sorted(set(via)))})")
        import pandas as pd
        routes = self._collect(**chosen)
        rows, n = routes[labels[p]], len(self._fwd[p])
        frame = pd.DataFrame({alias: np.asarray(routes[f"{head}.{column}"]) for (head, column), alias in want.items()},
                             index=range(len(rows)))
        values = np.asarray(frame.eval(text, engine="python", local_dict={"inf": np.inf, "nan": np.nan}), float)
        if values.shape != (len(rows),):
            raise ValueError(f"{op}({expr!r}) must give one number per route; it gave shape {values.shape}")
        if op == "sum":
            return np.bincount(rows, weights=np.nan_to_num(values), minlength=n)
        return _grouped(op, rows, values, n)

    # ── the table ────────────────────────────────────────────────────────
    def rows(self, at: Optional[str] = None) -> np.ndarray:
        """Row numbers of the step ``at`` (a label; default: the step the join ends on) that lie on a
        complete route."""
        return self._ordered(self._at(at))

    def mask(self, at: Optional[str] = None) -> np.ndarray:
        """The rows of :meth:`rows` as a new boolean array over every row of that step."""
        return self._run()[self._at(at)].copy()

    def to_pandas(self):
        """The join as a DataFrame: its :meth:`collect`."""
        return self.collect()

    def __len__(self) -> int:
        """The number of joined pairs."""
        if self._open():
            return len(self._closed())
        if self._hops:
            return int(self._compose(0, len(self._pos) - 1).nnz)
        return int(self._fwd[-1].sum())

    def __array__(self, dtype=None, copy=None):
        return self.to_pandas().to_numpy(dtype=dtype)

    @property
    def columns(self) -> list:
        """The columns of the join's table, in the order of :meth:`collect`."""
        return list(self.collect().columns)

    def _preview(self, n: int = 10):
        """(number of rows, the first rows and the last rows as one DataFrame, rows in the first part)."""
        import pandas as pd
        frame = self.collect()
        first = len(frame) if len(frame) <= n else n // 2
        shown = frame if len(frame) <= n else pd.concat([frame.iloc[:first], frame.iloc[first - n:]])
        return len(frame), shown, first

    def collect(self, *steps, once: bool = False, **columns):
        """The routes of the join as a DataFrame, one row per complete route, with the row number of
        each step in a column named by its label and every column of each step.

        ``collect("loci", "genes")`` gives each combination of rows of the steps named once, with
        their columns; ``collect(loci="start", genes=["gene_name"])`` chooses the columns. The two
        forms mix, and the table reads along the route whatever the order the steps are named in.
        The columns of the pairs a join went through (``cf``, ``n``, ``d``) come after the first of
        its two steps, when both steps are in the table. Steps that are not next to each other on
        the route are joined through the rows between them, and the pair columns of the joins
        between them are left out.

        A column whose name one step alone has is written bare (``cf``, ``gene_name``), and a name
        several steps have is written ``label.column`` (``loci.start``, ``loci_2.start``).

        ``once=True`` lists a pair of rows of one table once: where the route starts and ends on
        the same object (``pro @ loops @ pro``), it keeps the routes whose first row is not above
        the last. :meth:`count`, :meth:`sum` and the other reductions keep both orientations,
        since each row has its own.

        The ``chrom`` and ``strand`` of a table of intervals are categorical columns, as in
        ``Loci.to_pandas()``."""
        import pandas as pd
        if self._open():
            return self._closed().collect(*steps, once=once, **columns)
        labels = self._labels()
        named = list(steps) + list(columns)
        columns = dict(columns)
        for x in (steps if named else labels):
            if isinstance(x, str) and x in labels:
                columns.setdefault(x, self._own_columns(labels.index(x)))
        table = self._collect(*(x for x in steps if not (isinstance(x, str) and x in labels)), **columns)
        if once and len(labels) > 1 and self._pos[0].block == self._pos[-1].block and labels[0] in table \
                and labels[-1] in table:
            keep = table[labels[0]] <= table[labels[-1]]
            table = {c: v[keep] for c, v in table.items()}
        heads = {}
        for c in table:
            if c not in labels and "." in c:
                heads.setdefault(c.split(".", 1)[1], []).append(c)
        bare = {cs[0]: b for b, cs in heads.items() if len(cs) == 1 and b not in labels}
        return pd.DataFrame({bare.get(c, c): v for c, v in table.items()}, copy=False)   # the columns are new arrays

    def _own_columns(self, p: int) -> list:
        """Every column of the step at position ``p`` a table holds (no ``length``)."""
        return [c for c in self._scope._step(self._pos[p].block).columns() if c != "length"]

    def _collect(self, *steps, **columns) -> dict:
        """The routes through the steps named in ``columns`` (label -> columns) as the columns of
        their table: the row number of each step under its label, each column as ``label.column``
        and each pair column as ``pairs.column``."""
        labels = self._labels()
        chosen = {k: [v] if isinstance(v, str) else list(v) for k, v in columns.items()}
        named = list(steps) + list(chosen)
        bad = [x for x in named if not isinstance(x, str) or x not in labels]
        if bad:
            raise ValueError(f"collect() names {_names(bad)}, not a step of the route ({_names(labels)})")
        twice = sorted({x for x in named if named.count(x) > 1})
        if twice:
            raise ValueError(f"collect() names {_names(twice)} more than once")
        stops = sorted(labels.index(x) for x in named) if named else list(range(len(labels)))
        rows, edges = self._routes(stops)
        out = {}
        for p in stops:
            label, b = labels[p], self._scope._step(self._pos[p].block)
            out[label] = rows[p]
            for c in chosen.get(label, ()):
                out[f"{label}.{c}"] = b.take(c, rows[p])
            if p in edges:                                   # the edges of the hop that leaves this step
                r = self._hops[p][0]
                for c, v in r.cols.items():
                    k = f"{r.name}.{c}"
                    out[k if k not in out else f"{k}_{p + 1}"] = v[edges[p]]
        return out

    def _routes(self, stops: list):
        """Every complete route through the positions ``stops`` (ascending), in row order: the row
        of each stop (position -> int64 rows) and, for two stops next to each other on the route,
        the edge of the hop between them (the first position -> edges)."""
        alive = self._run()
        route, edges = [self._ordered(stops[0])], {}
        for p, q in zip(stops, stops[1:]):
            near = q == p + 1
            m = self._mat(p) if near else self._compose(p, q)
            m.sort_indices()                                 # routes come out in row order
            at = route[-1]
            n = np.diff(m.indptr)[at]
            pick = _ranges(m.indptr[at], n)
            back = np.repeat(np.arange(len(at)), n)
            if near and not alive[q].all():                  # a hop keeps the pairs that end on a complete route
                keep = alive[q][m.indices[pick]]
                pick, back = pick[keep], back[keep]
            route = [x[back] for x in route] + [m.indices[pick].astype(np.int64)]
            edges = {h: e[back] for h, e in edges.items()}
            if near:
                edges[p] = m.data[pick] - 1
        return dict(zip(stops, route)), edges

    def _labels(self) -> list:
        base = self._scope._base
        seen, out = {}, []
        for pos in self._pos:
            kind = base.get(pos.block, pos.block)
            seen[kind] = seen.get(kind, 0) + 1
            out.append(kind if seen[kind] == 1 else f"{kind}_{seen[kind]}")
        return out

    def _at(self, at: Optional[str]) -> int:
        if at is None:
            return len(self._pos) - 1
        labels = self._labels()
        if at not in labels:
            raise ValueError(f"{at!r} is not a step of the route ({_names(labels)})")
        return labels.index(at)

    def _by(self, by: Optional[str]) -> int:
        p = 0 if by is None else self._at(by)
        if p == len(self._pos) - 1 and not (by is not None and p):
            raise ValueError("count(), sum(), max(), min() and mean() reduce a join; one object has nothing to count")
        return p

    def _column(self, col: str):
        """(hop, position, column): where a column named in :meth:`sum` lives. A bare name is the
        column of the one step (or pairs) that has it; ``label.column`` names the step."""
        labels = self._labels()
        if "." not in col:
            hits = [(None, q, col) for q in range(len(self._pos))
                    if col in self._scope._step(self._pos[q].block).columns()]
            hits += [(h, None, col) for h, hop in enumerate(self._hops) if col in hop[0]._edges().cols]
            where = [labels[q] if h is None else self._hops[h][0].name for h, q, _ in hits]
            if not hits:
                raise ValueError(f"{col!r} is not a column of any step of the join ({_names(labels)}) nor of the "
                                 f"pairs it went through ({_names(sorted({h[0].name for h in self._hops}))})")
            if len(hits) > 1:
                raise ValueError(f"{col!r} is a column of {len(hits)} steps of the join ({_names(where)}); name the "
                                 f"step before it, as {where[0]}.{col}")
            return hits[0]
        head, column = col.split(".", 1)
        hops = [h for h, hop in enumerate(self._hops) if hop[0].name == head and column in hop[0]._edges().cols]
        if len(hops) == 1:
            return hops[0], None, column
        if len(hops) > 1:
            raise ValueError(f"{col!r}: {len(hops)} joins of the route go through {head!r}; reduce one at a time")
        if head in labels:
            q = labels.index(head)
            self._scope._step(self._pos[q].block).column(column)
            return None, q, column
        via = sorted({hop[0].name for hop in self._hops})
        raise ValueError(f"{col!r}: {head!r} is neither a step of the route ({_names(labels)}) nor pairs of it with "
                         f"that column ({_names(via)})")

    def _is_path(self, col: str) -> bool:
        """Whether ``col`` names a column or ``label.column`` of the route as written, names with
        spaces included (``"my loops.w"``), rather than an expression."""
        try:
            self._column(col)
        except ValueError:
            return False
        return True

    def _compose(self, p: int, q: int) -> sp.csr_array:
        """Pattern over (rows at position p, rows at position q): q is reached from p along the
        route through rows that lie on a complete route."""
        alive = self._run()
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
        r, reverse, _, out, back = self._hops[h]
        if not flip:
            return out
        return r.mat(not reverse) if back is None else back

    def _ordered(self, p: int) -> np.ndarray:
        return np.flatnonzero(self._run()[p])

    def _run(self) -> list:
        """The rows on a complete route at every step. It rests on what the chain holds only, so it
        is worked out on first use and kept."""
        if self._alive is None:
            alive = list(self._fwd)
            for p in range(len(self._pos) - 2, -1, -1):
                alive[p] = alive[p] & _reach(self._mat(p), alive[p + 1])
            self._alive = alive
        return self._alive

    def _apply(self, b: _Step, f: tuple, mask: np.ndarray) -> np.ndarray:
        kind = f[0]
        if kind == "expr":
            keep = _evaluate(repr(b.name), b.columns(), b.column, len(b), f[1])
        elif kind == "eq":
            keep = np.ones(len(mask), bool)
            for c, v in f[1].items():
                col = b.column(c)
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
        else:                                                # set
            _, other, negate = f
            keep = self._shared(b, other) != negate
        return mask & keep

    def _shared(self, b: _Step, other: "Chain") -> np.ndarray:
        """Rows of ``b`` that ``other`` selects too: the same rows of one object, or overlapping rows."""
        ob = other._scope._step(other.block)
        if ob is b or (ob.kind == b.kind == "table"
                       and other._scope._objects.get(ob.name) is self._scope._objects.get(b.name)):
            keep = np.zeros(len(b), bool)
            keep[other.rows()] = True
            return keep
        if b.kind in _INTERVALS and ob.kind in _INTERVALS:
            return b.data.overlap_any(ob.data.take(np.sort(other.rows())))
        raise TypeError(f"{b.name!r} ({b.says}) and {ob.name!r} ({ob.says}) do not meet by themselves; two tables of "
                        f"intervals meet by overlap")

    def _steps(self) -> str:
        """The route and its filters as one line, as the plan line shows it."""
        def operand(other):
            text = other._steps()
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
            return ("- " if f[2] else "& ") + operand(f[1])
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
        """The steps, with the pairs a join was left open on."""
        if self._via[0] is None:
            return self._steps()
        weight = self._weight[len(self._via[0]):] if (self._weight or "").startswith(self._via[0] + ".") else ""
        return self._steps() + f" @ {self._via[0]}{weight}" + (f"[{self._via[1]}]" if self._via[1] else "")

    def _plan(self) -> str:
        return f"Chain({self._text()})"

    def _title(self, n: int, sep: str = " of ") -> str:
        c = self._closed() if self._open() else self
        return f"{n:,} pair{'' if n == 1 else 's'}{sep}{c._pos[0].block} and {c.block}"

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
        body = [[f"{v:,}" if isinstance(v, (int, np.integer)) and c in ("start", "end") else str(v)
                 for c, v in zip(frame.columns, r)] for r in frame.itertuples(index=False)]
        return table_html(self._title(n, " · "), list(frame.columns), body,
                          gap_after=first - 1 if n > len(frame) else None, note=self._plan())


def _pair_filter(expr: str, name: str) -> Optional[str]:
    """``expr`` over the columns of the pairs ``name``, with that name before each column removed;
    None when the expression names no such column (it is about a step then)."""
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
                         f"and columns of a step ({_names(other)}); filter each in its own where()")
    return _requote(ast.unparse(tree), held) if found else None


def _show(x) -> str:
    """One operand of ``&`` or ``-`` as the plan line writes it."""
    if isinstance(x, Chain):
        text = x._text()
        return text if text == x.block else f"({text})"
    return f"{type(x).__name__}[{len(x):,}]" if hasattr(x, "__len__") else type(x).__name__


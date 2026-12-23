"""What the objects share when they combine: the right-hand side of ``&`` and ``-``, the join
``@``, ``where`` (its expression grammar), ``attach``, ``top``, ``indicator`` and the weight of a
join. Nothing here is imported with ``import genomeblocks``.
"""
from __future__ import annotations

import ast
import keyword
import re
from collections.abc import Mapping

import numpy as np

from .loci import Loci
from .locus import Locus

_STRING = r"""'(?:[^'\\]|\\.)*'|"(?:[^"\\]|\\.)*\""""   # a string literal in an expression, kept as it is
_QUOTED = re.compile(rf"({_STRING})|`([^`]*)`")             # a name with spaces in an expression: `H3K27ac ChIP`
_HELD = re.compile(rf"({_STRING})|\b_gbq\d+_\b")           # the identifier a quoted name stands as while parsed


def _is_genes(x) -> bool:
    return type(x).__name__ == "Genes"


def operand(x):
    """``x`` as an operator takes it: one gene looked up in a Genes (``genes["KLK3"]``) is the Genes
    of that one gene, as ``genes.where(gene_name="KLK3")`` gives it; anything else is ``x``."""
    return x._genes() if type(x).__name__ == "GeneView" else x


def _names(values) -> str:
    return ", ".join(repr(v) for v in values) or "none"


# ── expressions ──────────────────────────────────────────────────────────

def unquote(expr: str):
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


def requote(text: str, names: dict) -> str:
    """The inverse of :func:`unquote` on an expression it produced: a name written back bare when
    Python reads it as that name, else in backticks (a space, a keyword such as ``class``, or
    ``inf`` / ``nan``, which read as numbers)."""
    def back(m):
        if m.group(1) is not None:
            return m.group(1)
        name = names[m.group(0)]
        bare = name.isidentifier() and not keyword.iskeyword(name) and name not in ("inf", "nan")
        return name if bare else f"`{name}`"
    return _HELD.sub(back, text)


def evaluate(owner: str, names: list, column, n: int, expr: str, unit: str = "row", verb: str = "where") -> np.ndarray:
    """A boolean per row of a table (or per pair of a join) from an expression over its columns.
    A name with spaces is written in backticks: ``"`H3K27ac ChIP` > 5"``."""
    import pandas as pd
    text, held = unquote(expr)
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


# ── joins and the right-hand side of & and - ─────────────────────────────

def join(left, right):
    """``left @ right`` as a :class:`~genomeblocks.Chain` on a scope of its own; NotImplemented for
    a string, which is not an object to join."""
    from .chain import _Scope
    if isinstance(right, str):
        return NotImplemented
    scope = _Scope()
    return scope[scope._add(left)] @ right


def gene_windows(G):
    """``(windows, row of each gene)``: the promoter windows gene records stand at in a join, 1,000
    bases on each side of the start of one transcript per gene (the canonical one when isoforms were
    selected, else the one with the longest body; a gene record without a transcript uses its own
    start). Two genes that start at the same base share one window. Kept on the annotation."""
    if G._windows is None:
        rep, T = G.representative(), G.transcripts
        start = np.asarray(G.genes["tss"], np.int64).copy()
        has = rep >= 0
        start[has] = np.asarray(T["tss"], np.int64)[rep[has]]
        distinct, row = np.unique(start, return_inverse=True)
        G._windows = G.tss.take(distinct).slop(1000), row
    return G._windows


def block_positions(B) -> Loci:
    """The positions the records of a ``gb.Block`` stand at, each once."""
    at, pointer = B._placed()
    if pointer is None:
        return at
    return at.take(np.unique(pointer[pointer >= 0]))


def keyed(obj, key: str, side: str):
    """``(key of each row, positions, row of its position)`` of a Loci, a Genes (at its promoters)
    or a ``gb.Block`` (at its positions, -1 for a record that stands nowhere)."""
    from .records import Block
    if isinstance(obj, Loci):
        cols = obj.columns
        at, row = obj, np.arange(len(obj))
    elif _is_genes(obj):
        cols = ["chrom", "start", "end", "strand"] + [c for c in obj.genes if c not in ("span", "tss", "canonical")]
        at, row = gene_windows(obj)
    elif isinstance(obj, Block):
        cols = obj.columns
        at, row = obj._placed()
        row = np.arange(len(obj)) if row is None else row
    else:
        raise TypeError(f"link: {side} is a Loci, a Genes or a gb.Block, not {type(obj).__name__}")
    if key not in cols:
        raise ValueError(f"link: {side} has no column {key!r}; it has {', '.join(map(repr, cols))}")
    return np.asarray(obj._column_of(key) if _is_genes(obj) else obj[key]), at, np.asarray(row, np.int64)


def positions(x):
    """What ``x`` stands at when a table of intervals meets it: a Loci, a region string, a Locus,
    or None for a join (a Chain)."""
    from .bedpe import Pairs
    from .chain import Chain
    from .records import Block
    x = operand(x)
    if isinstance(x, (Loci, str, Locus)):
        return x
    if isinstance(x, Pairs):
        return x._used_anchors().anchors
    if _is_genes(x):
        return gene_windows(x)[0]
    if isinstance(x, Block):
        return block_positions(x)
    if isinstance(x, Chain):
        return None
    if isinstance(getattr(x, "chrom", None), str) and hasattr(x, "start") and hasattr(x, "end") \
            and not isinstance(x, (tuple, list)):
        return Locus.parse(x)
    raise TypeError(f"&, -, | and ^ take a Loci, a Pairs, a Genes, a join (a @ b), a gb.Block, a Locus or a region "
                    f"string, not {type(x).__name__}; build a table with Loci.read / Loci.from_frame / "
                    f"Loci.from_records")


def meets(loci: Loci, x) -> np.ndarray:
    """A boolean per row of ``loci``: the row meets ``x`` (overlap, or for a join a row it reaches)."""
    at = positions(x)
    if at is not None:
        return loci.overlap_any(at)
    view, name = x._scope._with(loci)
    return view[name]._test(x._on(view, x._via), False).mask()


def as_loci(x) -> Loci:
    """The intervals ``x`` stands at, as a Loci: for a join the rows it ends on."""
    at = positions(x)
    if isinstance(at, Loci):
        return at
    if at is not None:
        try:
            return Loci.from_records([Locus.parse(at)])
        except ValueError:
            raise TypeError(f"| and ^ take a Loci, a Pairs, a Genes, a join, a gb.Block, a Locus or a region "
                            f"string ('chr1:1,000-2,000'), not {at!r}; read a file with Loci.read (or "
                            f"Loci.from_frame / Loci.from_records)") from None
    c = x._closed() if x._open() else x
    data = c._scope._step(c.block).data
    if not isinstance(data, Loci):
        raise TypeError(f"| and ^ combine intervals; the join ends on {c.block!r}, which has none")
    return data.take(np.sort(c.rows()))


# ── where and attach ─────────────────────────────────────────────────────

def where_mask(owner: str, n: int, names: list, column, expr=None, equals=None) -> np.ndarray:
    """A boolean per row from an expression over the columns (the grammar of ``Chain.where``), a
    boolean mask, and ``column=value`` keywords (a list or array value: "is in")."""
    if expr is None and not equals:
        raise ValueError("where() needs an expression, a boolean mask or column=value keywords")
    keep = np.ones(n, bool)
    if isinstance(expr, str):
        keep &= evaluate(owner, names, column, n, expr)
    elif expr is not None:
        m = np.asarray(expr)
        if m.dtype != bool or m.shape != (n,):
            raise ValueError(f"where(mask): a mask holds one True / False per row ({n:,}); got {m.dtype} of shape "
                             f"{m.shape}")
        keep &= m
    for c, v in (equals or {}).items():
        if c not in names:
            raise ValueError(f"where({c}=...): {owner} has no column {c!r}; it has {', '.join(map(repr, names))}")
        col = column(c)
        if isinstance(v, (set, frozenset)) or (not isinstance(v, (str, bytes)) and np.ndim(v) > 0):
            keep &= np.isin(col, np.asarray(list(v) if isinstance(v, (set, frozenset)) else v, dtype=object))
        else:
            keep &= np.asarray(col == v, bool)
    return keep


def _columns_of(table) -> dict:
    """The columns of a DataFrame (pandas or polars), a ``gb.Table`` or a dict of arrays."""
    if isinstance(table, Mapping):
        cols = {str(k): np.asarray(v) for k, v in table.items()}
    elif hasattr(table, "columns") and hasattr(table, "__getitem__"):
        cols = {str(c): np.asarray(table[c]) for c in table.columns}
    else:
        raise TypeError(f"attach(table, ...): a DataFrame, a gb.Table or a dict of arrays, not {type(table).__name__}")
    sizes = {len(v) for v in cols.values()}
    if len(sizes) > 1:
        raise ValueError(f"attach(table, ...): the columns of the table have different lengths ({sorted(sizes)})")
    return cols


def attach_columns(keys, table, on: str, taken) -> dict:
    """The columns of ``table`` other than ``on``, one value per key of ``keys``: the row of the
    table with that key, NaN where it has none (integers and booleans become float or object
    then). A key the table holds twice raises, and so does a column named as one of ``taken``."""
    import pandas as pd
    if hasattr(table, "index") and getattr(table.index, "name", None) == on and on not in getattr(table, "columns", ()):
        table = table.reset_index()                          # the key as the index of a DataFrame
    cols = _columns_of(table)
    if on not in cols:
        raise ValueError(f"attach(on={on!r}): the table has no column {on!r}; it has {', '.join(map(repr, cols))}")
    index = pd.Index(cols.pop(on))
    if index.has_duplicates:
        twice = index[index.duplicated()][0]
        raise ValueError(f"attach(on={on!r}): the key {twice!r} is in the table {int((index == twice).sum())} "
                         f"times; a key names one row")
    clash = [c for c in cols if c in set(taken)]
    if clash:
        raise ValueError(f"attach: the table brings {', '.join(map(repr, clash))}, which the object has already; "
                         f"drop or rename {'it' if len(clash) == 1 else 'them'} in the table")
    pos = index.get_indexer(np.asarray(keys))
    hit = pos >= 0
    out = {}
    for c, v in cols.items():
        if hit.all():
            out[c] = v[pos]
            continue
        fill = missing(v, len(pos))
        fill[hit] = v[pos[hit]]
        out[c] = fill
    return out


def missing(v: np.ndarray, n: int) -> np.ndarray:
    """``n`` missing values for a column like ``v``: NaN of its dtype for floats, NaN as float for
    integers and booleans, NaN as object otherwise."""
    kind = v.dtype.kind
    return np.full(n, np.nan, v.dtype if kind in "fc" else float if kind in "iub" else object)


def stacked(first: dict, n_first: int, second: dict, n_second: int) -> dict:
    """The columns of two tables, the rows of ``first`` then those of ``second``: the columns of
    ``first``, then those only ``second`` has. A column one side lacks is filled with
    :func:`missing`; two sides of other kinds (text and numbers) meet as object."""
    out = {}
    for c in list(first) + [c for c in second if c not in first]:
        parts = [np.asarray(first[c]) if c in first else None, np.asarray(second[c]) if c in second else None]
        like = next(p for p in parts if p is not None)
        parts = [missing(like, n) if p is None else p for p, n in zip(parts, (n_first, n_second))]
        kinds = {p.dtype.kind for p in parts}
        if len(kinds) > 1 and not kinds <= set("biuf"):
            parts = [p.astype(object) for p in parts]
        out[c] = np.concatenate(parts)
    return out


# ── top, indicator, weights ──────────────────────────────────────────────

def top_rows(n: int, values, rows: int) -> np.ndarray:
    """The ``n`` rows with the highest of ``values`` (one number per row), highest first; ties in
    row order, NaN left out."""
    import operator
    n = operator.index(n)
    if n < 0:
        raise ValueError(f"top(n): n is 0 or more, got {n}")
    v = np.asarray(values)
    if v.shape != (rows,) or v.dtype.kind not in "biuf":
        raise ValueError(f"top(n, by): by is a number column, or an array of one number per row ({rows:,}); got "
                         f"{v.dtype} of shape {v.shape}")
    v = v.astype(float, copy=False)
    keep = np.flatnonzero(~np.isnan(v))
    return keep[np.argsort(-v[keep], kind="stable")][:n]


def indicator(values, column: str, levels=None):
    """``(M, levels)``: a ``csr_array`` of one row per value and one column per level, 1 where the
    row holds it, and the levels in column order. Without ``levels`` the levels are the distinct
    values, sorted; with ``levels`` they are exactly those values in that order, a level no row
    holds giving a column of zeros, and a value the levels do not list raises ``ValueError``. A
    missing value (None, NaN) is in no column. The ones are int64: a product of two sparse arrays
    keeps their dtype, and it counts rows."""
    import pandas as pd
    import scipy.sparse as sp
    values = np.asarray(values)
    if levels is None:
        codes, levels = pd.factorize(values, sort=True)
    else:
        if isinstance(levels, (str, bytes)) or np.ndim(levels) != 1:
            raise TypeError(f"indicator({column!r}, levels=...): levels is a list of values, got {levels!r}")
        levels = pd.Index(levels)
        if levels.has_duplicates:
            raise ValueError(f"indicator({column!r}, levels=...): {levels[levels.duplicated()].tolist()[0]!r} is "
                             f"listed twice")
        codes = levels.get_indexer(values)
        bad = (codes < 0) & ~pd.isna(values)
        if bad.any():
            unknown = pd.unique(values[bad]).tolist()
            raise ValueError(f"indicator({column!r}, levels=...): the column holds {_names(unknown[:3])}"
                             f"{', ...' if len(unknown) > 3 else ''}, which levels does not list")
    rows = np.flatnonzero(codes >= 0)
    m = sp.csr_array((np.ones(len(rows), np.int64), (rows, codes[rows])), shape=(len(codes), len(levels)))
    return m, np.asarray(levels)


def number_column(owner, name: str, values) -> None:
    """Raise ``AttributeError`` unless ``values`` is a number column: only those weigh a join."""
    if np.asarray(values).dtype.kind not in "biuf":
        raise AttributeError(f"{type(owner).__name__}.{name}: {name!r} is not a number column, so it does not weigh "
                             f"a join; read it as obj[{name!r}]")


class Weighted:
    """``loops.score`` or ``calls.dosage``: an object with one of its number columns chosen as the
    weight of the join it stands in, ``a @ loops.score @ b``. ``array()``, ``sum()`` and
    ``join @ values`` of that join read the column; a join has one weight."""

    __slots__ = ("obj", "column")

    def __init__(self, obj, column: str):
        self.obj, self.column = obj, column

    def __repr__(self) -> str:
        return f"{type(self.obj).__name__}[{len(self.obj):,}].{self.column}"

    def __matmul__(self, other):
        from .bedpe import Pairs
        from .chain import _Scope
        if isinstance(self.obj, Pairs):
            raise TypeError(f"the loops join two objects: a @ loops.{self.column} @ b")
        scope = _Scope()
        return scope[scope._add(self.obj)]._weighted_by(self.column) @ other

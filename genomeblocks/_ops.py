"""What objects that are in no Genome share when they combine: the right-hand side of ``&`` and
``-``, the join ``@``, ``measure`` and ``profile``, ``where`` and ``attach``.

An expression between objects (``cre @ loops @ cre``, ``cre.measure(signal)``) runs on a private
genome made for it alone (``genome._Scratch``): the objects are its blocks, held by reference,
and it goes with the result. Nothing here is imported with ``import genomeblocks``.
"""
from __future__ import annotations

from collections.abc import Mapping

import numpy as np

from .loci import Loci
from .locus import Locus


def _is_genes(x) -> bool:
    return type(x).__name__ == "Genes"


# ── handles ──────────────────────────────────────────────────────────────

def as_handle(x):
    """A ``gb.Signal`` / ``gb.Contacts`` as it is, or the handle of a bigWig, contact matrix or
    read-pairs path."""
    from .genome import Contacts, Signal, _Handle, _is_bigwig, _is_contacts
    if isinstance(x, _Handle):
        return x
    if _is_bigwig(x) or (isinstance(x, (list, tuple)) and x and all(_is_bigwig(p) for p in x)):
        return Signal.read(x)
    if _is_contacts(x):
        return Contacts.read(x)
    raise TypeError(f"a handle is a gb.Signal, a gb.Contacts, or the path of a bigWig, a .cool / .mcool or read "
                    f"pairs; got {x!r}")


def no_keeping(options: dict) -> None:
    """Refuse the options that keep a measurement: an object gives the values back."""
    kept = [k for k in ("name", "overwrite") if k in options]
    if kept:
        raise TypeError(f"{', '.join(k + '=' for k in kept)} keeps a measurement in a gb.Genome; here the values "
                        f"come back as an array: obj[column] = obj.measure(handle)")


def measured(obj, handle, options: dict, bins=None) -> np.ndarray:
    """``Genome.measure`` (or ``Genome.profile`` with ``bins``) of one object, on a genome of its own."""
    from .genome import _Scratch
    no_keeping(options)
    g = _Scratch()
    name = g._add_object(obj)
    h = as_handle(handle)
    if bins is None:
        return g.measure(name, h, **options)
    return g.profile(name, h, bins=bins, **options)


# ── joins and the right-hand side of & and - ─────────────────────────────

def join(left, right):
    """``left @ right`` as a :class:`~genomeblocks.Chain` on a genome of its own; NotImplemented
    for a chain of a Genome, which takes the Loci on its own terms (``loci @ genome.loops``), and
    for a string, which is not an object to join."""
    from .genome import Chain, _Scratch
    if isinstance(right, str) or (isinstance(right, Chain) and not right._genome._bare):
        return NotImplemented
    g = _Scratch()
    return g[g._add_object(left)] @ right


def gene_windows(G):
    """``(windows, row of each gene)``: the promoter windows gene records stand at, as a Genome
    places them (1,000 bases on each side of the start of the canonical, else the longest,
    transcript). Kept on the annotation."""
    if G._windows is None:
        from .genome import _promoters
        G._windows = _promoters(G, 1000)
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
    from .genome import Block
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
    from .genome import Block, Chain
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
    genome = x._genome
    view, name = genome._with(loci)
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
    data = c._genome._block(c.block).data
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
        from .genome import _evaluate
        keep &= _evaluate(owner, names, column, n, expr)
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


def indicator(values):
    """``(M, levels)``: a ``csr_array`` of one row per value and one column per distinct value
    (sorted), 1 where the row holds it, and the distinct values in column order. A missing value
    (None, NaN) is in no column."""
    import pandas as pd
    import scipy.sparse as sp
    codes, levels = pd.factorize(np.asarray(values), sort=True)
    rows = np.flatnonzero(codes >= 0)
    m = sp.csr_array((np.ones(len(rows), np.int8), (rows, codes[rows])), shape=(len(codes), len(levels)))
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
        from .genome import Chain, _Scratch
        if isinstance(self.obj, Pairs):
            raise TypeError(f"the loops join two objects: a @ loops.{self.column} @ b")
        g = _Scratch()
        return Chain.__getattr__(g[g._add_object(self.obj)], self.column) @ other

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
    at, rows, data = B.at, B.rows, B.data
    if isinstance(at, Loci):
        if rows is None:
            return at
        p = np.asarray(data[rows] if isinstance(rows, str) else rows, np.int64)
        return at.take(np.unique(p[p >= 0]))
    if isinstance(at, (tuple, list)):
        import pandas as pd
        frame = pd.DataFrame({k: np.asarray(data[c]) for k, c in zip(("chrom", "start", "end", "strand"), at)})
        return Loci.from_frame(frame.drop_duplicates(ignore_index=True), keep=False)
    raise TypeError(f"gb.Block(at={at!r}) stands at a block of a Genome; outside one, at= is a Loci or the "
                    f"position columns of the table")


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
    raise TypeError(f"& and - take a Loci, a Pairs, a Genes, a join (a @ b), a gb.Block, a Locus or a region "
                    f"string, not {type(x).__name__}")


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
                            f"string ('chr1:1,000-2,000'), not {at!r}") from None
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
        fill = np.full(len(pos), np.nan, v.dtype if v.dtype.kind in "fc" else float if v.dtype.kind in "iub"
                       else object)
        fill[hit] = v[pos[hit]]
        out[c] = fill
    return out

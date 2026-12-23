"""What a set of regions has in common: any annotation as a regions x features matrix, and the
features that one group of regions holds more often than another.

Motif hits, public peak sets, chromatin states, variants and the genes at the other ends of loops
all answer one question of a region, whether it has a feature. :func:`features` puts the answers
of one source in a sparse matrix, and :func:`compare` tests every column of such a matrix between
two groups of rows::

    import genomeblocks as gb
    from genomeblocks.features import compare, features

    hits = cre.scan("motifs.meme", fasta="hg38.fa")
    M, motif = features(cre, hits, "motif", rows="row")     # regions x motifs
    compare(M, motif, cre["group"] == "gained")             # against every other region
"""
from __future__ import annotations

import numpy as np

__all__ = ["features", "compare"]


def features(x, source, by=None, *, rows=None):
    """``(M, names)``: a scipy ``csr_array`` of one row per row of ``x`` and one column per feature
    (int64), 1 where the row has the feature, and the features in column order.

    ``source`` holds the features:

    - an object ``x`` joins with ``@`` (records, a ``Loci``, a ``Genes``): a row has the feature
      ``v`` when it is joined to a row of ``source`` whose column ``by`` holds ``v``. The features
      are the distinct values, sorted, and a missing value is none. ``x`` can be a join itself:
      ``features(cre @ loops, genes, "gene_type")`` reads the genes at the other ends of the loops;
    - a :class:`~genomeblocks.enrich.Collection`: a row has the feature when it overlaps an interval
      of the set. ``by`` names a metadata column, whose values are then the features; without it
      each set is one, in the collection's order.

    ``rows`` names a column of ``source`` that holds the row of ``x`` each record belongs to, and
    is used in place of the overlap: ``features(cre, hits, "motif", rows="row")`` gives a motif to
    the rows it was found in, also when the scan read beyond them or the rows overlap each other."""
    from .enrich import Collection
    if isinstance(source, Collection):
        if rows is not None:
            raise ValueError("rows= names a column of records; the sets of a Collection are met by overlap")
        return _of_sets(x, source, by)
    if by is None:
        raise ValueError(f"features(x, source, by): by names the column of the {type(source).__name__} that holds "
                         f"the features")
    if rows is not None:
        return _of_rows(x, source, by, rows)
    return _of_join(x @ source, by)


def _pattern(m):
    """``m`` with 1 at every entry, sorted."""
    m = m.tocsr()
    m.data = np.ones(len(m.data), np.int64)
    m.sort_indices()
    return m


def _of_join(j, by: str):
    from ._ops import indicator
    j = j._closed() if j._open() else j
    I, names = indicator(j._scope._step(j._pos[-1].block).column(by), by)
    return _pattern(j._compose(0, len(j._pos) - 1) @ I), names


def _of_rows(x, source, by: str, rows: str):
    from ._ops import indicator
    from .chain import Chain
    if isinstance(x, Chain):
        raise TypeError("rows= names the rows of a table; x is a join, whose rows are met by overlap")
    n = len(x)
    at = np.asarray(source[rows])
    if at.dtype.kind not in "iu":
        raise TypeError(f"rows={rows!r}: the column holds {at.dtype}, not row numbers")
    if len(at) and (at.min() < 0 or at.max() >= n):
        raise ValueError(f"rows={rows!r}: the column names row {int(at.max() if at.max() >= n else at.min())} and x "
                         f"has {n:,} rows; it must hold rows of x")
    I, names = indicator(source[by], by)
    R, _ = indicator(at, rows, levels=np.arange(n))
    return _pattern(R.T @ I), names


def _of_sets(x, collection, by):
    from ._ops import indicator
    from .loci import Loci
    if not isinstance(x, Loci):
        raise TypeError(f"the sets of a Collection are overlapped by a Loci, not {type(x).__name__}; use its positions "
                        f"(genes.promoters(...), records.at)")
    M, meta = collection._sets_of(x), collection.meta
    if by is None:
        return M, meta["name"].to_numpy()
    if by not in meta:
        raise ValueError(f"the collection has no metadata column {by!r}; it has {', '.join(map(repr, meta.columns))}")
    I, names = indicator(meta[by].to_numpy(), by)
    return _pattern(M @ I), names


def _group(rows, n: int, which: str) -> np.ndarray:
    """``rows`` (a boolean mask, or distinct row numbers) as a mask of ``n`` rows."""
    rows = np.asarray(rows)
    if rows.dtype == bool:
        if rows.shape != (n,):
            raise ValueError(f"compare: {which} is a mask of shape {rows.shape} for a matrix of {n:,} rows")
        mask = rows
    else:
        if rows.ndim != 1 or (rows.dtype.kind not in "iu" and len(rows)):
            raise TypeError(f"compare: {which} is a boolean mask or an array of row numbers")
        rows = rows.astype(np.int64)
        if len(rows) and (rows.min() < 0 or rows.max() >= n):
            raise ValueError(f"compare: {which} names a row outside the {n:,} rows of the matrix")
        mask = np.zeros(n, bool)
        mask[rows] = True
        if mask.sum() != len(rows):
            raise ValueError(f"compare: {which} names a row twice")
    if not mask.any():
        raise ValueError(f"compare: {which} holds no row")
    return mask


def compare(M, names, a, b=None):
    """Features ranked by how much more often the rows of group ``a`` have them than those of ``b``.

    ``M`` is a rows x features matrix of 0 and 1 (sparse or dense), as :func:`features` gives it,
    and ``names`` the feature of each column. ``a`` and ``b`` are boolean masks over the rows or
    arrays of row numbers, with no row in common; without ``b`` it is every row outside ``a``.

    A pandas DataFrame in rank order, one row per feature: ``feature``, the rows that have it and
    their share in each group (``rows_a``, ``share_a``, ``rows_b``, ``share_b``),
    ``log2_ratio = log2(share_a / share_b)`` (``inf`` / ``-inf`` when one share is 0, NaN when both
    are), the two-sided Fisher exact ``p`` of the 2 x 2 table (rows with / without the feature in a
    and b), not corrected for the number of features, and ``rank``: 1 is the feature most
    significantly higher in a, the last the one most significantly higher in b (ordered by
    ``sign(log2_ratio) * -log10(p)``, then by ``log2_ratio``, which orders the features whose p is
    too small for a float and comes out 0)."""
    import scipy.sparse as sp
    M = sp.csr_array(M)
    if M.dtype != bool and not ((M.data == 0) | (M.data == 1)).all():
        raise ValueError("compare counts the rows that have a feature, so M holds 0 and 1; for a matrix of counts "
                         "give M > 0")
    names = np.asarray(names)
    if names.shape != (M.shape[1],):
        raise ValueError(f"compare: {len(names):,} names for a matrix of {M.shape[1]:,} features")
    n = M.shape[0]
    a = _group(a, n, "a")
    b = _group(~a if b is None else b, n, "b")
    both = int((a & b).sum())
    if both:
        raise ValueError(f"compare: {both:,} rows are in both groups; the background b leaves out the rows of a")
    T = M.T
    return _ranked("feature", names, *(v for g in (a, b) for v in (T @ g.astype(np.int64), int(g.sum()))))


def _ranked(head: str, names, rows_a, n_a: int, rows_b, n_b: int):
    """The table of :func:`compare` from the counts, with the features in a column ``head``."""
    import pandas as pd
    from .enrich import _fisher_two
    rows_a, rows_b = np.asarray(rows_a, np.int64), np.asarray(rows_b, np.int64)
    share_a, share_b = rows_a / n_a, rows_b / n_b
    p = _fisher_two(rows_a, n_a - rows_a, rows_b, n_b - rows_b, floor=0)
    with np.errstate(divide="ignore", invalid="ignore"):
        ratio = np.log2(share_a) - np.log2(share_b)
        by_ratio = np.where(np.isnan(ratio), 0.0, ratio)         # a feature no row has: no difference
        order = np.lexsort((-by_ratio, np.sign(by_ratio) * np.log10(p)))
    return pd.DataFrame({head: names[order], "rows_a": rows_a[order], "share_a": share_a[order],
                         "rows_b": rows_b[order], "share_b": share_b[order], "log2_ratio": ratio[order],
                         "p": p[order], "rank": np.arange(1, len(names) + 1)})

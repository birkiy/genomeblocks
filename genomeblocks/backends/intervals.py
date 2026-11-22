"""Interval operations: overlap, nearest, merge and point lookups.

Every function takes columnar ``Loci`` that share one Genome, runs the
genomeblocks numpy kernels (``_intervals``) and returns row numbers:

* intervals are half-open; two intervals overlap when ``s1 < e2 and s2 < e1``;
* ``overlap_pairs`` is sorted by (query row, reference row);
* ``nearest`` gives distance 0 to an overlap and otherwise the gap in bases
  (book-ended intervals are 0 apart), -1 when the chromosome has nothing;
* ``merge`` fuses overlapping and book-ended intervals (bedtools merge).

Zero-length intervals are points between two bases: ``[p, p)`` overlaps
``[s, e)`` exactly when ``s < p < e``.
"""
from __future__ import annotations

import numpy as np

from .. import _intervals as K


def overlap_pairs(q, r):
    """(query rows, reference rows) of every overlapping pair."""
    if len(q) == 0 or len(r) == 0:
        z = np.zeros(0, np.int64)
        return z, z.copy()
    qi, ri = K.overlap_pairs(q.codes, q.starts, q.ends, r.codes, r.starts, r.ends)
    qi, ri = np.asarray(qi, np.int64), np.asarray(ri, np.int64)
    o = np.lexsort((ri, qi))
    return qi[o], ri[o]


def overlap_any(q, r):
    """Boolean mask over the query rows: overlaps at least one reference row."""
    return K.overlaps_any(q.codes, q.starts, q.ends, r.codes, r.starts, r.ends)


def nearest(q, r):
    """(reference row, distance) of the nearest reference interval per query row."""
    return K.nearest(q.codes, q.starts, q.ends, r.codes, r.starts, r.ends)


def merge(L):
    """Merged blocks of ``L``: (codes, starts, ends, first) where ``first`` is the
    row of the first interval (lowest start) of each block."""
    return K.merge(L.codes, L.starts, L.ends)


def point_rows(L, code: int, start: int, end: int) -> np.ndarray:
    """Rows of ``L`` overlapping one window (sorted). The index is cached on ``L``."""
    idx = L._index_cache("point", lambda: K.PointIndex(L.codes, L.starts, L.ends))
    return idx.query(code, start, end)

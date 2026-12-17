"""Normalisation across samples: edgeR's TMM factors, counts per million, and TMM-normalised values.

Pure numpy. A matrix holds one row per feature (a region, a gene, a loop) and one column per
sample; the rules follow edgeR (``calcNormFactors(method="TMM")`` and ``cpm``) with the same
defaults.

    from genomeblocks import norm

    f   = norm.tmm_factors(counts)            # one factor per column, geometric mean 1
    x   = norm.tmm(counts)                    # counts per million of the TMM library sizes
    heat = norm.tmm({c: sites.profile(chip[c], r=2000, bins=100) for c in chip})
"""
from __future__ import annotations

from typing import Optional

import numpy as np

__all__ = ["tmm_factors", "cpm", "tmm"]


def _matrix(counts) -> np.ndarray:
    x = np.asarray(counts, dtype=float)
    if x.ndim != 2:
        raise ValueError(f"expected a matrix of rows x samples, got shape {x.shape}")
    return x


def _rank(a: np.ndarray) -> np.ndarray:
    """1-based ranks, ties given their average rank (R's ``rank``)."""
    order = np.argsort(a, kind="stable")
    s = a[order]
    first = np.empty(len(s), bool)
    first[:1] = True
    np.not_equal(s[1:], s[:-1], out=first[1:])
    starts = np.flatnonzero(first)
    size = np.diff(np.append(starts, len(s)))
    out = np.empty(len(s))
    out[order] = np.repeat(starts + (size + 1) / 2, size)
    return out


def _tmm_one(o, r, no, nr, trim_lfc, trim_mag) -> float:
    """edgeR ``.calcFactorTMM`` of one sample against the reference (log2 of the factor)."""
    with np.errstate(divide="ignore", invalid="ignore"):
        so, sr = o / no, r / nr
        logr = np.log2(so / sr)        # edgeR's exact expressions: ties in M must stay ties
        abse = (np.log2(so) + np.log2(sr)) / 2
        v = (no - o) / no / o + (nr - r) / nr / r
    fin = np.isfinite(logr) & np.isfinite(abse) & (abse > -1e10)
    logr, abse, v = logr[fin], abse[fin], v[fin]
    n = len(logr)
    if n == 0 or np.max(np.abs(logr)) < 1e-6:
        return 0.0
    lo_l = np.floor(n * trim_lfc) + 1
    lo_s = np.floor(n * trim_mag) + 1
    rl, rs = _rank(logr), _rank(abse)
    keep = (rl >= lo_l) & (rl <= n + 1 - lo_l) & (rs >= lo_s) & (rs <= n + 1 - lo_s)
    if not keep.any():
        return 0.0
    w = 1 / v[keep]
    f = np.sum(logr[keep] * w) / np.sum(w)
    return float(f) if np.isfinite(f) else 0.0


def tmm_factors(counts, *, trim_lfc: float = 0.3, trim_mag: float = 0.05, ref: Optional[int] = None,
                lib_size=None) -> np.ndarray:
    """TMM normalisation factors, one per column of ``counts`` (rows x samples), as edgeR's
    ``calcNormFactors(method="TMM")``.

    Each sample is compared with a reference sample: per row, ``M`` is the log2 ratio of the two
    samples' shares of their library and ``A`` their mean log2 share. Rows with a zero in either
    sample take no part. The rows in the outer ``trim_lfc`` of ``M`` (30% at each end) and the
    outer ``trim_mag`` of ``A`` (5% at each end) are trimmed, by rank with ties averaged, and the
    rest give a mean of ``M`` weighted by its inverse asymptotic variance; the factor is 2 to that
    mean. The factors are scaled to a geometric mean of 1.

    The reference (``ref``, a column index) is by default the sample whose upper quartile of
    ``count / library size`` is closest to the mean upper quartile; when the median upper quartile
    is 0 (sparse counts), the sample with the largest sum of square-root counts. Library sizes are
    the column sums unless ``lib_size`` gives them. Rows that are 0 in every sample are dropped
    first; rows holding a NaN are left out.

    >>> norm.tmm_factors(counts)            # doctest: +SKIP
    array([0.98, 1.07, 0.95])
    """
    x = _matrix(counts)
    x = x[~np.isnan(x).any(axis=1)]
    m = x.shape[1]
    lib = x.sum(axis=0) if lib_size is None else np.broadcast_to(np.asarray(lib_size, float), (m,))
    if m == 0:
        return np.zeros(0)
    if not (lib > 0).all():
        raise ValueError("tmm_factors: every sample needs a positive library size")
    x = x[(x > 0).any(axis=1)]
    if x.shape[0] == 0 or m == 1:
        return np.ones(m)
    if ref is None:
        f75 = np.percentile(x, 75, axis=0) / lib
        if np.median(f75) < 1e-20:
            ref = int(np.argmax(np.sqrt(x).sum(axis=0)))
        else:
            ref = int(np.argmin(np.abs(f75 - f75.mean())))
    elif not -m <= ref < m:
        raise IndexError(f"tmm_factors: ref={ref} is not a column of {m} samples")
    r, nr = x[:, ref], lib[ref]
    logf = np.array([_tmm_one(x[:, j], r, lib[j], nr, trim_lfc, trim_mag) for j in range(m)])
    return 2.0 ** (logf - logf.mean())


def cpm(counts, *, lib_size=None, factors=None, log: bool = False, prior: float = 2.0) -> np.ndarray:
    """Counts per million, as edgeR's ``cpm``: each column of ``counts`` (rows x samples) divided by
    its library size (the column sum unless ``lib_size`` gives it) times ``factors`` (TMM factors,
    for instance) and multiplied by a million.

    ``log=True`` gives log2 CPM with edgeR's prior count: ``prior`` scaled by each library's size
    relative to the mean library size is added to the counts, and twice that to the library size.
    """
    x = _matrix(counts)
    lib = np.nansum(x, axis=0) if lib_size is None else np.asarray(lib_size, float)
    if factors is not None:
        lib = lib * np.asarray(factors, float)
    if not log:
        return x / lib * 1e6
    ps = lib / lib.mean() * prior
    return np.log2((x + ps) / (lib + 2 * ps) * 1e6)


def tmm(x, *, trim_lfc: float = 0.3, trim_mag: float = 0.05, ref=None):
    """TMM-normalised values: counts per million of each sample's effective library size (its
    library size times its TMM factor), as edgeR's ``cpm`` after ``calcNormFactors``.

    ``x`` is either

    - a matrix, rows x samples: the factors come from the matrix itself and a new matrix comes
      back;
    - a dict or a list of equally shaped arrays, one per sample, such as the rows x bins profile
      of one set of regions in each cell line. The rows are the features: the factors come from
      each sample's row totals (summed over the other axes, NaN as 0) and every array is divided
      by its sample's library size (the sum of its row totals) times its factor, times a million.
      The same container comes back, with the same keys in the same order.

    ``ref`` picks the reference sample (a column index; a key for a dict). Floating dtypes are
    kept, integer counts become float64. The input is not modified.

    >>> heat = norm.tmm({c: sites.profile(chip[c], r=2000, bins=100) for c in chip})  # doctest: +SKIP
    """
    if isinstance(x, dict):
        keys, arrays = list(x), list(x.values())
        if ref is not None:
            try:
                ref = keys.index(ref)
            except ValueError:
                raise KeyError(f"tmm: ref={ref!r} is not one of the samples {keys}") from None
    elif isinstance(x, (list, tuple)):
        keys, arrays = None, list(x)
    else:
        a = np.asarray(x)
        m = _matrix(a)
        lib = np.nansum(m, axis=0)
        scale = 1e6 / (lib * tmm_factors(m, trim_lfc=trim_lfc, trim_mag=trim_mag, ref=ref, lib_size=lib))
        return a * scale.astype(_float(a.dtype))
    arrays = [np.asarray(a) for a in arrays]
    if not arrays:
        raise ValueError("tmm: no samples")
    shape = arrays[0].shape
    if arrays[0].ndim == 0 or any(a.shape != shape for a in arrays):
        raise ValueError(f"tmm: every sample needs the same shape (rows first), got "
                         f"{[a.shape for a in arrays]}")
    totals = np.stack([np.nansum(a.reshape(len(a), -1), axis=1, dtype=float) for a in arrays], axis=1)
    lib = totals.sum(axis=0)
    scale = 1e6 / (lib * tmm_factors(totals, trim_lfc=trim_lfc, trim_mag=trim_mag, ref=ref, lib_size=lib))
    out = [a * s.astype(_float(a.dtype)) for a, s in zip(arrays, scale)]
    if keys is not None:
        return dict(zip(keys, out))
    return type(x)(out) if isinstance(x, tuple) else out


def _float(dtype) -> np.dtype:
    return dtype if np.issubdtype(dtype, np.floating) else np.dtype(float)

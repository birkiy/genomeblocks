"""Super-enhancers, ROSE-style, on columnar tables.

    peaks ─▶ (drop peaks inside TSS windows) ─▶ stitch (gap <= ``stitch`` bp: one region)
          ─▶ (crowded promoter regions back to their peaks) ─▶ score = summed signal
          ─▶ slope-1 knee on the ranked scores ─▶ SEs

The score is the region's total signal (``signal(agg='sum')``), what ROSE
ranks by. A bigWig mean averages only the bases that carry data, so mean x width
would inflate regions with gaps in their coverage.

``knee`` is also the rule of ``Architecture.prime_hubs``, so SEs and hubs are
cut the same way.
"""
from __future__ import annotations

import warnings

import numpy as np

from . import _intervals as K
from .loci import Loci

_BUILD = "build one with Loci.make, Loci.from_frame or Loci.from_records"
_FIXED = ("span", "n_bins", "agg")                       # what call_se reads, not the caller's choice


def _need_loci(x, what: str) -> Loci:
    if not isinstance(x, Loci):
        raise TypeError(f"{what} must be a Loci, not {type(x).__name__}: {_BUILD}")
    return x


def knee(values, *, descending: bool = True) -> tuple[int, np.ndarray]:
    """Slope-1 knee on a ranked curve. Returns ``(cutoff, order)``: ``order`` are the indices of
    the positive values sorted by value (descending, or ascending with ``descending=False``;
    stable), and the first ``cutoff`` of them lie beyond the knee.

    The ranked curve is normalised to [0, 1] on both axes, curves of 50 or more points are
    smoothed with a uniform filter of ``max(11, m // 200)`` points, and the knee is the first
    point where the slope reaches 1. ``descending=False`` runs the same rule on the reflected
    values ``c - v`` (``c`` = min + max of the positive values): the knee of the low end. A
    ``UserWarning`` says why when the curve has no knee."""
    v = np.asarray(values, float).ravel()
    idx = np.flatnonzero(v > 0)
    sign = -1.0 if descending else 1.0
    order = idx[np.argsort(sign * v[idx], kind="stable")]
    y = v[order]
    m = len(y)
    if m < 3:
        warnings.warn(f"no knee: {m} positive value{'s' if m != 1 else ''} (a knee needs 3); every one "
                      f"is kept", UserWarning, stacklevel=2)
        return m, order
    if y[0] == y[-1]:
        warnings.warn(f"no knee: the curve is flat (all {m} positive values equal); none is kept",
                      UserWarning, stacklevel=2)
        return 0, order
    if not descending:
        y = (y[0] + y[-1]) - y                           # reflected: c - v, now descending
    from scipy.ndimage import uniform_filter1d
    ys = y[::-1]
    xn = np.arange(m) / (m - 1)
    yn = (ys - ys[0]) / (ys[-1] - ys[0])
    size = max(11, m // 200) if m >= 50 else 1           # smooth long curves only
    yn_s = uniform_filter1d(yn, size=size, mode="nearest") if size > 1 else yn
    crossed = np.flatnonzero(np.gradient(yn_s, xn) >= 1.0)
    i = int(crossed[0]) if len(crossed) else m
    gap = float(np.max(xn - yn_s))
    if gap < 0.05:
        warnings.warn(f"no knee: the ranked curve never comes more than 0.05 below the diagonal "
                      f"(at most {gap:.3g})", UserWarning, stacklevel=2)
    return m - i, order


def _stitch(peaks: Loci, stitch: int):
    """The clusters of ``peaks.slop(stitch // 2).merge()``, read off the coordinate arrays.

    Returns ``(P, cluster, regions)``: ``P`` the peaks in genome order, ``cluster`` the region row
    of each row of ``P``, and ``regions`` one row per cluster from its first peak's start to its
    last peak's end with ``n_peaks``. Two widened peaks fuse when ``start - running end <= 2 *
    (stitch // 2)``; clipping the windows at 0 or at the chromosome end never changes that."""
    stitch = int(stitch)
    if stitch < 0:
        raise ValueError(f"stitch must be >= 0, not {stitch}")
    P = peaks if peaks.is_sorted else peaks.sort()
    n = len(P)
    if n == 0:
        return P, np.zeros(0, np.int64), Loci(genome=P.genome, is_sorted=True,
                                              cols={"n_peaks": np.zeros(0, np.int64)})
    rank = P.genome.rank[P.codes]
    base = rank << K.STRIDE_BITS
    reach = np.maximum.accumulate(base + P.ends)         # running end on the genome axis
    new = np.empty(n, bool)
    new[0] = True
    new[1:] = (rank[1:] != rank[:-1]) | ((base[1:] + P.starts[1:]) - reach[:-1] > 2 * (stitch // 2))
    first = np.flatnonzero(new)
    last = np.r_[first[1:], n] - 1
    cluster = np.cumsum(new) - 1
    regions = Loci(P.codes[first], P.starts[first], reach[last] - base[last], genome=P.genome,
                   cols={"n_peaks": np.diff(np.r_[first, n]).astype(np.int64)}, is_sorted=True)
    return P, cluster, regions


def stitch_peaks(peaks, stitch: int = 12_500) -> Loci:
    """ROSE stitching: peaks whose gap is at most ``stitch`` bp form one region
    (``peaks.slop(stitch // 2).merge()`` finds the clusters) running from the first peak's
    start to the last peak's end. A new unstranded ``Loci`` in genome order with ``n_peaks``."""
    return _stitch(_need_loci(peaks, "peaks"), stitch)[2]


def _crowded(regions: Loci, G) -> np.ndarray:
    """Mask of the regions that overlap the TSS ± 50 bp windows of more than two distinct gene
    records (ROSE's ``len(tssNames) > 2``); a window belongs to the genes whose record or
    transcripts start there."""
    n_genes = len(G.genes["tss"])
    if not len(regions) or not n_genes:
        return np.zeros(len(regions), bool)
    ri, wi = regions.overlap_pairs(G.tss.slop(50))
    if not len(ri):
        return np.zeros(len(regions), bool)
    starts_at = np.concatenate([G.genes["tss"], G.transcripts["tss"]]).astype(np.int64)   # tss row -> gene
    gene = np.concatenate([np.arange(n_genes), G.transcripts["gene"]]).astype(np.int64)
    o = np.argsort(starts_at, kind="stable")
    gene = gene[o]
    ptr = np.zeros(len(G.tss) + 1, np.int64)
    np.cumsum(np.bincount(starts_at, minlength=len(G.tss)), out=ptr[1:])
    cnt = ptr[wi + 1] - ptr[wi]
    total = int(cnt.sum())
    if not total:
        return np.zeros(len(regions), bool)
    seg = np.repeat(np.cumsum(cnt) - cnt, cnt)           # expand each (region, window) to its genes
    pos = np.repeat(ptr[wi], cnt) + (np.arange(total) - seg)
    key = np.unique(np.repeat(ri.astype(np.int64), cnt) * n_genes + gene[pos])
    return np.bincount(key // n_genes, minlength=len(regions)) > 2


def call_se(peaks, bigwigs, *, stitch: int = 12_500, exclude_tss: int = 0, tss=None, workers: int = 1,
            verbose: bool = False, return_all: bool = False, progress=None, **signal_kw):
    """ROSE with genomeblocks: stitch peaks, score each region by its summed signal (the mean over
    ``bigwigs``), keep the stitched regions above the slope-1 knee of the ranked scores.

    ``exclude_tss=w > 0`` with ``tss`` (a ``Genes``) is ROSE's ``-t``: peaks contained in a TSS ± w
    window are dropped before stitching, and a stitched region overlapping the TSS ± 50 bp windows
    of more than two genes is replaced by its peaks. ``workers``, ``progress`` and other keywords go
    to :func:`genomeblocks.signal.signal` (``span``, ``n_bins`` and ``agg`` are fixed).

    Returns the SEs in genome order with ``n_peaks``, ``score`` and ``rank`` (1 = strongest, 0 for a
    score <= 0); ``return_all=True`` returns ``(se, every stitched region)``.
    """
    from .genes import Genes
    from .signal import signal
    peaks = _need_loci(peaks, "peaks")
    fixed = [k for k in _FIXED if k in signal_kw]
    if fixed:
        raise TypeError(f"call_se reads the summed signal over each region (span=True, n_bins=1, "
                        f"agg='sum'): {', '.join(fixed)} cannot be passed")
    if tss is not None and not isinstance(tss, Genes):
        raise TypeError(f"tss must be a Genes, not {type(tss).__name__}: build one with Genes.make")
    exclude_tss = int(exclude_tss)
    if exclude_tss < 0:
        raise ValueError(f"exclude_tss must be >= 0, not {exclude_tss}")
    if exclude_tss > 0 and tss is None:
        raise ValueError("exclude_tss > 0 needs tss, a Genes whose TSSs are excluded")
    kept = peaks
    if exclude_tss > 0:
        kept = peaks.difference(tss.tss.slop(exclude_tss), mode="fraction", min_fraction=1.0)
    P, cluster, st = _stitch(kept, stitch)
    if exclude_tss > 0 and len(st):
        crowded = _crowded(st, tss)
        if crowded.any():
            st = _unstitch(P, cluster, st, crowded)
    n = len(st)
    if n:
        signal_kw.setdefault("verbose", False)
        signal_kw.setdefault("dtype", np.float64)
        cube = signal(st, bigwigs, span=True, n_bins=1, agg="sum", workers=workers, progress=progress,
                      **signal_kw)
        score = np.nan_to_num(cube[:, :, 0]).mean(1).astype(np.float64)
    else:
        score = np.zeros(0, np.float64)
    cut, order = knee(score) if n else (0, np.zeros(0, np.int64))
    rank = np.zeros(n, np.int64)
    rank[order] = np.arange(1, len(order) + 1)
    every = Loci(st.codes, st.starts, st.ends, genome=st.genome, is_sorted=True,
                 cols={"n_peaks": st.cols["n_peaks"], "score": score, "rank": rank})
    se = every.take(np.sort(order[:cut]))
    if verbose:
        print(f"[INFO] {len(peaks):,} peaks, {len(peaks) - len(kept):,} dropped at TSSs → {n:,} stitched "
              f"regions → {len(se):,} SEs (median {int(np.median(se.lengths)) if len(se) else 0:,} bp)")
    return (se, every) if return_all else se


def _unstitch(P: Loci, cluster: np.ndarray, st: Loci, crowded: np.ndarray) -> Loci:
    """The stitched regions with each crowded one replaced by its peaks (``n_peaks = 1``), genome order.

    Peaks of one region that share an interval on two strands give one (unstranded) region that counts
    them both."""
    take = crowded[cluster]
    codes, s, e = P.codes[take], P.starts[take], P.ends[take]
    same = np.zeros(len(s), bool)                        # P is in genome order: twins are adjacent
    same[1:] = (codes[1:] == codes[:-1]) & (s[1:] == s[:-1]) & (e[1:] == e[:-1])
    first = np.flatnonzero(~same)
    n_peaks = np.diff(np.r_[first, len(s)]).astype(np.int64)
    keep = ~crowded
    codes = np.concatenate([st.codes[keep], codes[first]])
    s = np.concatenate([st.starts[keep], s[first]])
    e = np.concatenate([st.ends[keep], e[first]])
    n = np.concatenate([st.cols["n_peaks"][keep], n_peaks])
    o = np.lexsort((e, s, st.genome.rank[codes]))        # regions are disjoint: their peaks slot in
    return Loci(codes[o], s[o], e[o], genome=st.genome, cols={"n_peaks": n[o]}, is_sorted=True)

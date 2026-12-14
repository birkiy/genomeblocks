"""Functions on contact columns: observed over expected by distance, and the cut-off of a ranked curve.

Both take plain arrays, so they work on a column of joined pairs and on a column of a block:

    e = genome.edges("cre", "cre", "loops")                        # one row per pair: cre, cre_2, d, hic, ...
    genome.column(("cre", "cre", "loops"), "oe", observed_over_expected(e["hic"], e["d"]))

    strength = (genome.cre @ genome.loops @ genome.cre).sum("loops.hic").to_pandas()  # per row, the contact of its pairs
    cutoff, order = rank_cutoff(strength["loops_hic"])
    hubs = strength["row"].to_numpy()[order[:cutoff]]
"""
from __future__ import annotations

import warnings

import numpy as np

__all__ = ["observed_over_expected", "rank_cutoff"]
_TIES = ("split", "keep", "drop")


def _power_law(x, C, alpha):
    x = np.asarray(x, float)
    out = np.full(x.shape, np.inf)
    pos = x > 0
    out[pos] = C * (x[pos] ** (-alpha))
    return out


def _fit(x, y):
    """``(expected at x, {"alpha", "C"})`` of ``y ~ C * x ** -alpha``; NaN when the fit cannot be made."""
    from scipy.optimize import curve_fit
    m = (x > 0) & (y > 0) & np.isfinite(x) & np.isfinite(y)
    if m.sum() < 3 or len(np.unique(x[m])) < 2:
        return np.full_like(y, np.nan), {"alpha": np.nan, "C": np.nan}
    try:
        b, a = np.polyfit(np.log10(x[m]), np.log10(y[m]), 1)
        popt, _ = curve_fit(_power_law, x[m], y[m], p0=[10.0 ** a, -b])
        return _power_law(x, *popt), {"alpha": float(popt[1]), "C": float(popt[0])}
    except (RuntimeError, TypeError, np.linalg.LinAlgError, ValueError):
        return np.full_like(y, np.nan), {"alpha": np.nan, "C": np.nan}


def observed_over_expected(value, distance, *, fit: bool = False):
    """Each value divided by the value expected at its distance.

    ``value`` and ``distance`` are one number per edge. Edges at a finite distance are the cis
    edges: their expectation is the power law ``C * distance ** -alpha`` fitted to the edges with
    a positive value and a positive distance. Edges at an infinite distance are the trans edges:
    their expectation is the mean trans value. An edge without a usable expectation gets 0, and a
    ``UserWarning`` says so when the fit cannot be made (it needs 3 edges at 2 distances).

    ``fit=True`` returns ``(ratio, {"alpha": ..., "C": ...})``."""
    w, d = np.asarray(value, float), np.asarray(distance, float)
    if w.shape != d.shape or w.ndim != 1:
        raise ValueError(f"value and distance: two 1-D arrays of one length, got shapes {w.shape} and {d.shape}")
    cis = np.isfinite(d)
    expected = np.empty(len(w))
    expected[cis], found = _fit(d[cis], w[cis])
    if cis.any() and not np.isfinite(found["alpha"]):
        usable = (d[cis] > 0) & (w[cis] > 0) & np.isfinite(w[cis])
        warnings.warn(f"the power-law fit on distance failed: {int(usable.sum())} cis edges with a positive value "
                      f"and distance at {len(np.unique(d[cis][usable]))} distinct distances (it needs 3 edges at 2 "
                      f"distances); all {int(cis.sum())} cis edges get 0", UserWarning, stacklevel=2)
    trans = w[~cis & np.isfinite(w)]
    expected[~cis] = trans.mean() if len(trans) and trans.mean() > 0 else np.nan
    with np.errstate(invalid="ignore", divide="ignore"):
        ratio = w / np.maximum(expected, 1e-12)
    ratio[~np.isfinite(ratio)] = 0.0
    return (ratio, found) if fit else ratio


def rank_cutoff(values, *, slope: float = 1.0, descending: bool = True, ties: str = "keep", verbose: bool = True):
    """The ROSE inflection point of a ranked curve, as ``(cutoff, order)``.

    ``order`` holds the positions of the positive values sorted by value (descending, or ascending
    with ``descending=False``; equal values keep their order), and the first ``cutoff`` of them lie
    beyond the cut-off.

    The ranked curve is scaled to [0, 1] on both axes, a curve of 50 or more points is smoothed
    with a uniform filter of ``max(11, m // 200)`` points, and the cut-off is the first point where
    the slope reaches ``slope``: the rule ROSE uses for super-enhancers. ``descending=False`` runs
    the same rule on the reflected values.

    ``ties`` says what happens to equal values on both sides of the cut-off: ``"keep"`` (the
    default) keeps all of them, so the values kept are every value at or beyond the value at the
    cut, whatever their order; ``"drop"`` keeps none of them, the values strictly beyond it;
    ``"split"`` cuts them by their order. A ``UserWarning`` says why when the curve has no clear
    cut-off; ``verbose=False`` leaves it out."""
    if ties not in _TIES:
        raise ValueError(f"ties must be 'split', 'keep' or 'drop', not {ties!r}")
    if isinstance(slope, bool) or not isinstance(slope, (int, float, np.integer, np.floating)) or not slope > 0:
        raise ValueError(f"slope must be a positive number, not {slope!r}")
    v = np.asarray(values, float).ravel()
    idx = np.flatnonzero(v > 0)
    order = idx[np.argsort((-1.0 if descending else 1.0) * v[idx], kind="stable")]
    y = v[order]
    m = len(y)
    if m < 3:
        if verbose:
            warnings.warn(f"no cut-off: {m} positive value{'s' if m != 1 else ''} (a cut-off needs 3); every one "
                          f"is kept", UserWarning, stacklevel=2)
        return m, order
    if y[0] == y[-1]:
        if verbose:
            warnings.warn(f"no cut-off: the curve is flat (all {m} positive values equal); none is kept",
                          UserWarning, stacklevel=2)
        return 0, order
    ranked = y
    if not descending:
        y = (y[0] + y[-1]) - y                              # reflected, now descending
    from scipy.ndimage import uniform_filter1d
    ys = y[::-1]
    xn = np.arange(m) / (m - 1)
    yn = (ys - ys[0]) / (ys[-1] - ys[0])
    size = max(11, m // 200) if m >= 50 else 1              # long curves only
    smooth = uniform_filter1d(yn, size=size, mode="nearest") if size > 1 else yn
    crossed = np.flatnonzero(np.gradient(smooth, xn) >= slope)
    cutoff = m - (int(crossed[0]) if len(crossed) else m)
    gap = float(np.max(xn - smooth))
    if gap < 0.05 and verbose:
        warnings.warn(f"no clear cut-off: the ranked curve never comes more than 0.05 below the diagonal (at most "
                      f"{gap:.3g})", UserWarning, stacklevel=2)
    if ties != "split" and 0 < cutoff < m and ranked[cutoff - 1] == ranked[cutoff]:
        tied = ranked == ranked[cutoff]                    # one run of equal values in the ranked order
        cutoff = int(np.flatnonzero(tied)[-1]) + 1 if ties == "keep" else int(np.flatnonzero(tied)[0])
    return cutoff, order

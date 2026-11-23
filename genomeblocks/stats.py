"""The statistics genomeblocks' own results report, each named after its
reference implementation.

    bh                  Benjamini-Hochberg p_adj               R p.adjust(p, "BH")
    fisher              Fisher exact 2 x 2 + Woolf odds ratio   R fisher.test
    rate_ratio          presence rate ratio, Katz interval      R epitools::riskratio.wald
    topk                hypergeometric top-k per group          scipy hypergeom.sf
    matched_background  covariate-stratified background draw
    balance             its balance table (SMD)                 R cobalt bal.tab

Every function is pure except ``matched_background``, which draws from a local
RNG seeded by ``seed``. scipy is imported on call.
"""
from __future__ import annotations

import math
import warnings
from statistics import NormalDist

import numpy as np
import pandas as pd

_LN_2PI = math.log(2.0 * math.pi)
_LN10 = math.log(10.0)
_REL_ERR = math.log1p(1e-7)          # R fisher.test: probability <= observed * (1 + 1e-7)
_CHUNK = 1 << 20                     # tail terms evaluated at once by fisher
_NEGLIGIBLE = -50.0                  # a tail stops once its terms fall below e^-50 of its first

# Loader's stirlerr(n) = lgamma(n + 1) - (n + 1/2) log n + n - log sqrt(2 pi), n = 0 … 15
# (n = 0 is a placeholder, never read); R nmath/stirlerr.c.
_SFERR = np.array([
    0.0, 0.08106146679532726, 0.0413406959554093, 0.02767792568499834,
    0.020790672103765093, 0.016644691189821193, 0.013876128823070748,
    0.01189670994589177, 0.010411265261972096, 0.009255462182712733,
    0.00833056343336287, 0.007573675487951841, 0.00694284010720953,
    0.006408994188004207, 0.0059513701127588475, 0.005554733551962801,
])
_S0, _S1, _S2, _S3, _S4 = 1 / 12, 1 / 360, 1 / 1260, 1 / 1680, 1 / 1188


def _z(ci) -> float:
    ci = float(ci)
    if not 0.0 < ci < 1.0:
        raise ValueError(f"ci must be in (0, 1), got {ci}")
    return NormalDist().inv_cdf((1.0 + ci) / 2.0)


# ---- bh ------------------------------------------------------------------


def bh(p) -> np.ndarray:
    """Benjamini-Hochberg adjusted p-values, capped at 1, aligned to ``p``.

    NaN stays NaN and is not counted among the tests, as R ``p.adjust(p, "BH")``.
    """
    p = np.asarray(p, dtype=np.float64)
    if p.ndim != 1:
        raise ValueError(f"p must be 1-D, got shape {p.shape}")
    ok = ~np.isnan(p)
    v = p[ok]
    if ((v < 0) | (v > 1)).any():
        raise ValueError("p-values must be in [0, 1]")
    m = v.size
    o = np.argsort(-v, kind="stable")
    q = np.minimum.accumulate(m / np.arange(m, 0, -1) * v[o])
    adj = np.empty(m)
    adj[o] = np.minimum(q, 1.0)
    out = np.full(p.shape, np.nan)
    out[ok] = adj
    return out


# ---- fisher --------------------------------------------------------------


def _stirlerr(n):
    """Loader's Stirling-series error term at non-negative integers (float array)."""
    small = n <= 15
    nb = np.where(small, 16.0, n)
    nn = nb * nb
    big = (_S0 - (_S1 - (_S2 - (_S3 - _S4 / nn) / nn) / nn) / nn) / nb
    return np.where(small, _SFERR[np.where(small, n, 0).astype(np.intp)], big)


def _bd0(x, m):
    """Loader's deviance term ``x log(x/m) + m - x``, by its series when x is near m."""
    d = x - m
    s_ = x + m
    v = d / s_
    s = d * v
    ej = 2.0 * x * v
    v2 = v * v
    for j in range(1, 11):                    # |v| < 0.1: ten terms reach the last ulp
        ej = ej * v2
        s = s + ej / (2 * j + 1)
    return np.where(np.abs(d) < 0.1 * s_, s, x * np.log(x / m) + m - x)


def _ldbinom(x, n, p, q):
    """log of R's ``dbinom_raw(x, n, p, q)`` (Loader's saddle point): accurate to a
    few ulps far into the tails, where differences of ``lgamma`` lose digits."""
    inner = (x > 0) & (x < n)
    xi = np.where(inner, x, 1.0)
    ni = np.where(inner, n, 2.0)
    lc = (_stirlerr(ni) - _stirlerr(xi) - _stirlerr(ni - xi)
          - _bd0(xi, ni * p) - _bd0(ni - xi, ni * q))
    out = lc - 0.5 * (_LN_2PI + np.log(xi) + np.log1p(-xi / ni))
    at0 = np.where(p < 0.1, -_bd0(n, n * q) - n * p, n * np.log(q))
    atn = np.where(q < 0.1, -_bd0(n, n * p) - n * q, n * np.log(p))
    out = np.where(x == 0, np.where(n == 0, 0.0, at0), out)
    out = np.where((x == n) & (n > 0), atn, out)
    out = np.where(p == 0, np.where(x == 0, 0.0, -np.inf), out)
    return np.where(q == 0, np.where(x == n, 0.0, -np.inf), out)


def _lpmf(x, n, K, N):
    """log pmf of Hypergeom(N, K, n) at ``x`` (R ``dhyper``: three saddle-point binomials)."""
    nn = np.where(N > 0, N, 1.0)
    p, q = n / nn, (N - n) / nn
    out = _ldbinom(x, K, p, q) + _ldbinom(n - x, N - K, p, q) - _ldbinom(n, N, p, q)
    return np.where(n == 0, 0.0, out)


def _tail(first, x, up, n, K, N, lo, hi):
    """log Σ pmf from ``x`` outward (upward to ``hi`` when ``up``, else downward to ``lo``) for
    tails that lead away from the mode, given ``first`` = log pmf(x).

    Terms follow from the ratio of neighbouring probabilities, pmf(x+1) / pmf(x) =
    (K-x)(n-x) / ((x+1)(N-K-n+x+1)), so each costs two logarithms; away from the mode they fall
    monotonically, and the sum stops once they are negligible or the support ends."""
    total = np.ones(x.size)                              # Σ of the terms relative to the first
    carry = np.zeros(x.size)                             # log of the last term, relative to the first
    pos = x.copy()
    active = np.arange(x.size)
    width = 64
    while active.size:
        w = max(min(width, _CHUNK // active.size), 1)
        nA, KA, NA = n[active, None], K[active, None], N[active, None]
        xs = pos[active, None] + (np.arange(w) if up else -np.arange(w))
        if up:                                           # steps x -> x + 1
            lr = np.log((KA - xs) * (nA - xs)) - np.log((xs + 1.0) * (NA - KA - nA + xs + 1.0))
            lr = np.where(xs < hi[active, None], lr, -np.inf)
        else:                                            # steps x -> x - 1
            lr = np.log(xs * (NA - KA - nA + xs)) - np.log((KA - xs + 1.0) * (nA - xs + 1.0))
            lr = np.where(xs > lo[active, None], lr, -np.inf)
        cum = np.cumsum(lr, axis=1)
        cum += carry[active, None]
        total[active] += np.exp(cum).sum(axis=1)
        carry[active] = cum[:, -1]
        pos[active] += w if up else -w
        active = active[cum[:, -1] > _NEGLIGIBLE]
        width *= 2
    return first + np.log(total)


def _tail_from(x, up, n, K, N, lo, hi):
    """log P(X >= x) (``up``) or log P(X <= x) per table; -inf where ``x`` is off the support on
    the tail's side. Every such tail must lead away from the mode."""
    out = np.full(x.size, -np.inf)
    ok = (x <= hi) if up else (x >= lo)
    if ok.any():
        xo, no, Ko, No = x[ok], n[ok], K[ok], N[ok]
        out[ok] = _tail(_lpmf(xo, no, Ko, No), xo, up, no, Ko, No, lo[ok], hi[ok])
    return out


def _edge(thr, left, right, rising, n, K, N):
    """Bisect a monotone stretch of the log pmf: ``left`` and ``right`` bracket the place where
    ``log pmf <= thr`` changes (true at ``left`` when ``rising``, at ``right`` otherwise).
    Returns the last position on the true side."""
    left, right = left.copy(), right.copy()
    while True:
        open_ = np.flatnonzero(right - left > 1)
        if not open_.size:
            return left if rising else right
        mid = np.floor((left[open_] + right[open_]) / 2.0)
        under = _lpmf(mid, n[open_], K[open_], N[open_]) <= thr[open_]
        to_left = under if rising else ~under            # the bracket end that takes the midpoint
        left[open_] = np.where(to_left, mid, left[open_])
        right[open_] = np.where(to_left, right[open_], mid)


def _fisher_logp(a, n, K, N, alternative):
    """Natural-log Fisher p per table.

    The hypergeometric pmf has one mode and falls on both sides of it. A one-sided p is the tail
    that leads away from the mode, or one minus the opposite tail when the wanted tail holds the
    mode. The two-sided p (every value no more probable than the observed one) is the two outer
    tails, whose inner ends are found by bisection on each side of the mode."""
    lo = np.maximum(0.0, n - (N - K))
    hi = np.minimum(n, K)
    mode = np.clip(np.floor((n + 1.0) * (K + 1.0) / (N + 2.0)), lo, hi)
    if alternative in ("greater", "less"):               # P(X >= a) or P(X <= a)
        up = alternative == "greater"
        direct = (a > mode) if up else (a < mode)        # the wanted tail leads away from the mode
        start = np.where(direct, a, a - 1.0 if up else a + 1.0)
        out = np.empty(a.size)
        for rows, upward in ((np.flatnonzero(direct), up), (np.flatnonzero(~direct), not up)):
            if rows.size:
                t = _tail_from(start[rows], upward, n[rows], K[rows], N[rows], lo[rows], hi[rows])
                out[rows] = t if upward == up else np.log1p(-np.exp(t))
    else:
        thr = _lpmf(a, n, K, N) + _REL_ERR
        out = np.zeros(a.size)
        part = np.flatnonzero(_lpmf(mode, n, K, N) > thr)   # elsewhere every value counts: p = 1
        if part.size:
            n_, K_, N_, lo_, hi_ = n[part], K[part], N[part], lo[part], hi[part]
            xl = _edge(thr[part], lo_ - 1.0, mode[part], True, n_, K_, N_)     # last value under thr, left of the mode
            xr = _edge(thr[part], mode[part], hi_ + 1.0, False, n_, K_, N_)    # first such value right of it
            out[part] = np.logaddexp(_tail_from(xl, False, n_, K_, N_, lo_, hi_),
                                     _tail_from(xr, True, n_, K_, N_, lo_, hi_))
    return np.minimum(out, 0.0)


def _cells(a, b, c, d):
    arrs = [np.asarray(x) for x in (a, b, c, d)]
    if any(x.ndim > 1 for x in arrs):
        raise ValueError("a, b, c, d must be 1-D or scalars")
    lengths = {x.shape[0] for x in arrs if x.ndim == 1}
    if len(lengths) > 1:
        raise ValueError(f"a, b, c, d differ in length: {sorted(lengths)}")
    m = lengths.pop() if lengths else 1
    out = []
    for name, x in zip("abcd", arrs):
        if x.dtype.kind not in "biuf":
            raise ValueError(f"{name} must hold non-negative integers")
        v = np.broadcast_to(x.astype(np.float64), (m,))
        if not (np.isfinite(v) & (v >= 0) & (v == np.floor(v))).all():
            raise ValueError(f"{name} must hold non-negative integers")
        out.append(v)
    return out


def fisher(a, b, c, d, *, alternative: str = "two-sided", ci: float = 0.95) -> pd.DataFrame:
    """Fisher's exact test and the Woolf odds ratio of many 2 x 2 tables ``[[a, b], [c, d]]``.

    ``p`` is R ``fisher.test``'s: ``X ~ Hypergeom(N = a+b+c+d, K = a+c, n = a+b)``;
    ``"greater"`` is ``P(X >= a)``, ``"less"`` ``P(X <= a)``, ``"two-sided"`` the sum
    over every table with the same margins whose probability is at most the observed
    one's x (1 + 1e-7), capped at 1. Probabilities are Loader's saddle-point log pmf
    (R ``dhyper``) summed in log space, so ``log10_p`` stays finite where ``p``
    underflows to 0. ``odds_ratio = (a+½)(d+½) / ((b+½)(c+½))`` with the Woolf
    interval ``exp(ln OR ∓ z √Σ 1/(cell+½))``.

    Cost per table: a handful of log pmf evaluations (the observed value, the mode, a bisection
    on each side of the mode for two-sided) and, per tail, two logarithms per term until the
    terms are negligible: it does not grow with the size of the support.
    """
    if alternative not in ("two-sided", "greater", "less"):
        raise ValueError(f"alternative must be 'two-sided', 'greater' or 'less', got {alternative!r}")
    z = _z(ci)
    a, b, c, d = _cells(a, b, c, d)
    with np.errstate(divide="ignore", invalid="ignore", over="ignore", under="ignore"):
        logp = _fisher_logp(a, a + b, a + c, a + b + c + d, alternative)
    h = [x + 0.5 for x in (a, b, c, d)]
    log_or = np.log(h[0] * h[3] / (h[1] * h[2]))
    se = np.sqrt(1 / h[0] + 1 / h[1] + 1 / h[2] + 1 / h[3])
    return pd.DataFrame({
        "odds_ratio": np.exp(log_or),
        "odds_ratio_low": np.exp(log_or - z * se),
        "odds_ratio_high": np.exp(log_or + z * se),
        "p": np.exp(logp),
        "log10_p": logp / _LN10,
    })


# ---- rate_ratio ----------------------------------------------------------


def _presence(x, name):
    arr = np.asarray(x)
    if arr.ndim == 1:
        arr = arr[:, None]
    if arr.ndim != 2:
        raise ValueError(f"{name} must be 1-D or 2-D, got {arr.ndim} dimensions")
    if arr.shape[0] == 0:
        raise ValueError(f"{name} has no rows")
    if arr.dtype != bool and not ((arr == 0) | (arr == 1)).all():
        raise ValueError(f"{name} must hold 0/1 or bool values")
    return arr


def rate_ratio(a, b, *, weights_b=None, ci: float = 0.95) -> pd.DataFrame:
    """Presence rate in ``a`` over the (weighted) presence rate in ``b``, per column.

    ``rate_b = Σ w·b / Σ w``; the control counts at its Kish size ``n_b = (Σ w)² / Σ w²``
    in the Katz log interval ``exp(ln RR ∓ z √((1 − r_a)/(r_a n_a) + (1 − r_b)/(r_b n_b)))``
    (R ``epitools::riskratio.wald`` when unweighted). A zero rate gives ``0``, ``inf``
    or NaN and a NaN interval, with one ``UserWarning`` counting such columns.
    """
    z = _z(ci)
    index = None
    if isinstance(a, pd.DataFrame) and isinstance(b, pd.DataFrame):
        if len(a.columns) != len(b.columns) or set(a.columns) != set(b.columns):
            raise ValueError("a and b have different column sets")
        b = b[a.columns]
    for x in (b, a):
        if isinstance(x, pd.DataFrame):
            index = x.columns
    A = _presence(a, "a")
    B = _presence(b, "b")
    if A.shape[1] != B.shape[1]:
        raise ValueError(f"a has {A.shape[1]} columns, b has {B.shape[1]}")
    n_a = A.shape[0]
    if weights_b is None:
        n_b = float(B.shape[0])
        rate_b = B.sum(axis=0) / n_b
    else:
        w = np.asarray(weights_b, dtype=np.float64)
        if w.shape != (B.shape[0],):
            raise ValueError(f"weights_b must have one weight per row of b ({B.shape[0]}), got shape {w.shape}")
        if not np.isfinite(w).all() or (w < 0).any() or not (w > 0).any():
            raise ValueError("weights_b must be finite, non-negative and not all zero")
        sw = w.sum()
        rate_b = (w @ B) / sw
        n_b = sw * sw / (w @ w)
    with np.errstate(divide="ignore", invalid="ignore"):
        rate_a = A.sum(axis=0) / n_a
        rr = rate_a / rate_b
        zero = (rate_a == 0) | (rate_b == 0)
        se = np.sqrt((1 - rate_a) / (rate_a * n_a) + (1 - rate_b) / (rate_b * n_b))
        lr = np.where(zero, np.nan, np.log(rr))
    n_zero = int(zero.sum())
    if n_zero:
        warnings.warn(f"{n_zero} of {zero.size} columns have a zero rate: their rate_ratio "
                      "is 0, inf or NaN and their interval NaN", UserWarning, stacklevel=2)
    k = A.shape[1]
    return pd.DataFrame({
        "rate_a": rate_a,
        "rate_b": rate_b,
        "n_a": np.full(k, n_a, dtype=np.int64),
        "n_b": np.full(k, n_b),
        "rate_ratio": rr,
        "rate_ratio_low": np.exp(lr - z * se),
        "rate_ratio_high": np.exp(lr + z * se),
    }, index=index)


# ---- topk ----------------------------------------------------------------


def topk(scores, groups, k: int, *, descending: bool = True) -> pd.DataFrame:
    """Hypergeometric enrichment of each group among the top ``k`` scores.

    Top = the first ``k`` after a stable sort (NaN last); per group
    ``p = P(X >= n_top)``, ``X ~ Hypergeom(N, n_group, k)`` (scipy ``hypergeom.sf``),
    ``p_adj`` = :func:`bh` over the groups. Rows sorted by ``p``, then group label.
    """
    from scipy.stats import hypergeom
    s = np.asarray(scores, dtype=np.float64)
    g = np.asarray(groups)
    if s.ndim != 1 or g.ndim != 1:
        raise ValueError("scores and groups must be 1-D")
    N = s.size
    if g.size != N:
        raise ValueError(f"scores ({N}) and groups ({g.size}) differ in length")
    if not 1 <= k <= N:
        raise ValueError(f"k must be in 1 … {N}, got {k}")
    order = np.argsort(-s if descending else s, kind="stable")
    labels, inv = np.unique(g, return_inverse=True)
    n_group = np.bincount(inv, minlength=labels.size)
    n_top = np.bincount(inv[order[:k]], minlength=labels.size)
    p = hypergeom.sf(n_top - 1, N, n_group, k)
    o = np.lexsort((np.arange(labels.size), p))
    return pd.DataFrame({
        "group": labels[o],
        "n_group": n_group[o],
        "n_top": n_top[o],
        "expected": k * n_group[o] / N,
        "p": p[o],
        "p_adj": bh(p)[o],
    })


# ---- matched_background / balance ----------------------------------------


def _covariates(covariates):
    """(n, k) float64 matrix and the feature names."""
    if isinstance(covariates, pd.DataFrame):
        return covariates.to_numpy(dtype=np.float64), list(covariates.columns)
    X = np.asarray(covariates, dtype=np.float64)
    if X.ndim == 1:
        X = X[:, None]
    if X.ndim != 2:
        raise ValueError(f"covariates must be 1-D or 2-D, got {X.ndim} dimensions")
    return X, list(range(X.shape[1]))


def _row_numbers(x, n, name):
    r = np.asarray(x)
    if r.ndim != 1:
        raise ValueError(f"{name} must be 1-D")
    if r.size == 0:
        return np.zeros(0, dtype=np.int64)
    if r.dtype.kind not in "iu":
        raise ValueError(f"{name} must be int64 row numbers")
    if r.min() < 0 or r.max() >= n:
        raise ValueError(f"{name} holds row numbers outside 0 … {n - 1}")
    return r.astype(np.int64, copy=False)


def _selection(x, n, name):
    """Row numbers of a boolean mask (of length ``n``) or of given row numbers."""
    m = np.asarray(x)
    if m.dtype == bool:
        if m.shape != (n,):
            raise ValueError(f"{name} mask has shape {m.shape}, the covariates have {n} rows")
        return np.flatnonzero(m)
    return _row_numbers(m, n, name)


def matched_background(target, pool, covariates, *, ratio=2, bins=None, seed=0):
    """Draw pool rows that match the target rows' covariate distribution.

    Strata are the cells of per-covariate bins whose edges are the interior
    quantiles of the target's values; every row is binned with ``np.digitize``,
    so pool values outside the target's range land in the end strata. A stratum
    with ``n_t`` target and ``n_pool`` pool rows gives
    ``take = min(n_pool, max(1, floor(ratio·n_t + 0.5)))`` rows drawn without
    replacement, each weighing ``ratio·n_t / take``; weights are then scaled to
    mean 1. Target rows in strata without pool rows, and rows with a NaN
    covariate, take no part (one ``UserWarning`` counts the dropped target rows).

    Returns ``(rows, weights, kept)``: drawn row numbers (ascending), their
    weights, and a mask over the target rows (in their given order) of those kept.
    """
    X, _ = _covariates(covariates)
    n, k = X.shape
    t = _selection(target, n, "target")
    pl = _selection(pool, n, "pool")
    if t.size == 0:
        raise ValueError("target is empty")
    pl = np.setdiff1d(pl, t)
    if pl.size == 0:
        raise ValueError("pool has no row outside the target")
    if not ratio > 0:
        raise ValueError(f"ratio must be > 0, got {ratio}")
    if bins is None:
        bins = [20 if k == 1 else 8 if k == 2 else 5] * k
    elif np.ndim(bins) == 0:
        bins = [int(bins)] * k
    else:
        bins = [int(v) for v in bins]
        if len(bins) != k:
            raise ValueError(f"bins has {len(bins)} entries for {k} covariates")
    if min(bins) < 1:
        raise ValueError(f"bins must be >= 1, got {bins}")

    t_ok = ~np.isnan(X[t]).any(axis=1)
    p_rows = pl[~np.isnan(X[pl]).any(axis=1)]
    rng = np.random.default_rng(seed)
    key = rng.random(p_rows.size)
    kept = np.zeros(t.size, dtype=bool)
    rows = np.zeros(0, dtype=np.int64)
    weights = np.zeros(0, dtype=np.float64)
    if t_ok.any() and p_rows.size:
        Xt, Xp = X[t[t_ok]], X[p_rows]
        it = np.empty((k, Xt.shape[0]), dtype=np.intp)
        ip = np.empty((k, Xp.shape[0]), dtype=np.intp)
        for j in range(k):                                        # covariates, not rows
            edges = np.quantile(Xt[:, j], np.arange(1, bins[j]) / bins[j])
            it[j] = np.digitize(Xt[:, j], edges)
            ip[j] = np.digitize(Xp[:, j], edges)
        cell_t = np.ravel_multi_index(it, bins)
        cell_p = np.ravel_multi_index(ip, bins)

        cells, n_t = np.unique(cell_t, return_counts=True)
        order = np.lexsort((key, cell_p))                         # random order within a cell
        cs = cell_p[order]
        n_pool = np.searchsorted(cs, cells, side="right") - np.searchsorted(cs, cells, side="left")
        take = np.minimum(n_pool, np.maximum(1, np.floor(ratio * n_t + 0.5).astype(np.int64)))
        rank = np.arange(cs.size) - np.searchsorted(cs, cs, side="left")
        j = np.minimum(np.searchsorted(cells, cs), cells.size - 1)
        pick = (cells[j] == cs) & (rank < take[j])
        drawn = p_rows[order[pick]]
        w = ratio * n_t[j[pick]] / take[j[pick]]
        s = np.argsort(drawn)
        rows = drawn[s]
        weights = w[s] / w.mean() if w.size else w
        kept[t_ok] = n_pool[np.searchsorted(cells, cell_t)] > 0
    dropped = int(t.size - kept.sum())
    if dropped:
        warnings.warn(f"{dropped} of {t.size} target rows dropped (a NaN covariate or no "
                      "pool row in their stratum)", UserWarning, stacklevel=2)
    return rows, weights, kept


def _nan_mean_var(Y):
    """Per-column mean and sample variance (n − 1) of the non-NaN values."""
    ok = ~np.isnan(Y)
    cnt = ok.sum(axis=0)
    mean = np.where(ok, Y, 0.0).sum(axis=0) / cnt
    var = (np.where(ok, Y - mean, 0.0) ** 2).sum(axis=0) / (cnt - 1)
    return mean, var


def balance(covariates, target, rows, weights, *, pool=None) -> pd.DataFrame:
    """Covariate balance of a background against the target, before and after matching.

    "before" is the unweighted ``pool`` (every non-target row when ``None``),
    "after" the ``weights``-weighted ``rows``; SMDs are target minus background
    over the pooled SD ``√((s²_target + s²_before) / 2)``, the same denominator
    for both (R cobalt ``bal.tab``, ``s.d.denom = "pooled"``). NaN values are
    left out of each mean.
    """
    X, names = _covariates(covariates)
    n = X.shape[0]
    t = _selection(target, n, "target")
    r = _row_numbers(rows, n, "rows")
    w = np.asarray(weights, dtype=np.float64)
    if w.shape != r.shape:
        raise ValueError(f"rows ({r.size}) and weights ({w.size}) differ in length")
    if not np.isfinite(w).all() or (w < 0).any():
        raise ValueError("weights must be finite and non-negative")
    if pool is None:
        before = np.ones(n, dtype=bool)
    else:
        before = np.zeros(n, dtype=bool)
        before[_selection(pool, n, "pool")] = True
    before[t] = False
    if pool is not None and not before.any():
        raise ValueError("pool has no row outside the target")
    with np.errstate(divide="ignore", invalid="ignore"):
        mt, vt = _nan_mean_var(X[t])
        mb, vb = _nan_mean_var(X[before])
        Xa = X[r]
        nan = np.isnan(Xa)
        W = np.where(nan, 0.0, w[:, None])
        ma = (W * np.where(nan, 0.0, Xa)).sum(axis=0) / W.sum(axis=0)
        sd = np.sqrt((vt + vb) / 2)
        return pd.DataFrame({
            "feature": names,
            "target_mean": mt,
            "background_mean_before": mb,
            "background_mean_after": ma,
            "smd_before": (mt - mb) / sd,
            "smd_after": (mt - ma) / sd,
        })

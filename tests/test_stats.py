"""Independent tests of ``genomeblocks.stats`` (reference page 09, section
``genomeblocks.stats``, with the spec freeze of 2026-11-21).

Every expected value is a literal from the named reference implementation (R,
command in the comment) or is recomputed here by an independent route: exact
integer combinatorics for the hypergeometric probabilities, the written-out
formulas for the intervals and the balance table, and hand-worked strata for
the matched background.
"""
from __future__ import annotations

import math
import warnings
from fractions import Fraction
from statistics import NormalDist

import numpy as np
import pandas as pd
import pytest

from genomeblocks import stats


def _z(ci):
    return NormalDist().inv_cdf((1 + ci) / 2)


def _user_warnings(record):
    return [w for w in record if issubclass(w.category, UserWarning)]


def _no_warning(fn, *args, **kwargs):
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        return fn(*args, **kwargs)


# ── bh ───────────────────────────────────────────────────────────────────────

def _bh_brute(p):
    """Step-up BH by its definition: min over p_j >= p_i of m p_j / rank_j."""
    p = np.asarray(p, float)
    ok = ~np.isnan(p)
    v = p[ok]
    m = v.size
    adj = np.empty(m)
    for i in range(m):
        best = 1.0
        for j in range(m):
            if v[j] >= v[i]:
                rank = np.count_nonzero(v <= v[j])
                best = min(best, m * v[j] / rank)
        adj[i] = best
    out = np.full(p.shape, np.nan)
    out[ok] = adj
    return out


def test_bh_matches_r_p_adjust_and_keeps_nan():
    p = [0.01, 0.04, np.nan, 0.03, 0.2, 0.04, 0.9, 0.001, 1, 0]
    # Rscript -e 'options(digits=17); print(p.adjust(c(0.01,0.04,NA,0.03,0.2,0.04,0.9,0.001,1,0), method="BH"))'
    r = [0.0299999999999999989, 0.0599999999999999978, np.nan,
         0.0599999999999999978, 0.2571428571428571730, 0.0599999999999999978,
         1.0, 0.0045000000000000005, 1.0, 0.0]
    out = stats.bh(p)
    assert isinstance(out, np.ndarray) and out.dtype == np.float64
    assert out.shape == (10,)
    np.testing.assert_allclose(out, r, rtol=1e-12, atol=0, equal_nan=True)
    assert np.isnan(out[2]) and np.isfinite(np.delete(out, 2)).all()


def test_bh_against_definition_with_ties_and_cap():
    rng = np.random.default_rng(11)
    p = np.round(rng.uniform(0, 1, 60) ** 3, 2)   # rounding makes ties
    p[[5, 17, 40]] = np.nan
    before = p.copy()
    out = stats.bh(p)
    np.testing.assert_allclose(out, _bh_brute(p), rtol=1e-12, atol=0, equal_nan=True)
    assert np.nanmax(out) <= 1.0
    np.testing.assert_array_equal(p, before)   # pure: input untouched
    assert not np.shares_memory(out, p)


@pytest.mark.parametrize("bad", [[0.1, -0.01], [0.5, 1.01], [[0.1, 0.2], [0.3, 0.4]]])
def test_bh_rejects_out_of_range_and_non_1d(bad):
    with pytest.raises(ValueError):
        stats.bh(bad)


# ── fisher ───────────────────────────────────────────────────────────────────

def _fisher_brute(a, b, c, d, alternative):
    """Exact p and log10 p of Fisher's test by integer enumeration of the tables
    with the margins of [[a, b], [c, d]]; two-sided keeps every table whose
    probability is at most the observed one's × (1 + 1e-7), capped at 1."""
    N, K, n = a + b + c + d, a + c, a + b
    lo, hi = max(0, n - (N - K)), min(n, K)

    def num(x):
        return math.comb(K, x) * math.comb(N - K, n - x)

    den = math.comb(N, n)
    if alternative == "greater":
        s = sum(num(x) for x in range(a, hi + 1))
    elif alternative == "less":
        s = sum(num(x) for x in range(lo, a + 1))
    else:
        obs = num(a)
        s = sum(num(x) for x in range(lo, hi + 1) if num(x) * 10**7 <= obs * (10**7 + 1))
    p = min(Fraction(s, den), Fraction(1))
    return float(p), min(0.0, math.log10(s) - math.log10(den))


# (a, b, c, d): R two-sided, greater, less, from
# Rscript -e 'for (t in list(c(3,1,1,3), c(10,2,3,15), c(0,5,7,2), c(1,9,11,3), c(7,12,0,4),
#   c(2,7,8,2), c(5,5,5,5), c(0,0,0,0), c(20,380,30,9570))) { m <- matrix(t, 2, byrow=TRUE);
#   cat(t, sprintf("%.17g", c(fisher.test(m)$p.value, fisher.test(m, alternative="greater")$p.value,
#   fisher.test(m, alternative="less")$p.value)), "\n") }'
R_FISHER = [
    ((3, 1, 1, 3), 0.48571428571428582, 0.24285714285714288, 0.98571428571428577),
    ((10, 2, 3, 15), 0.00053672411914343593, 0.00046518094336290585, 0.99998451901868612),
    ((0, 5, 7, 2), 0.020979020979020973, 1.0, 0.010489510489510493),
    ((1, 9, 11, 3), 0.0027594561852200836, 0.99996634809530227, 0.0013797280926100422),
    ((7, 12, 0, 4), 0.27272727272727271, 0.20553359683794464, 1.0),
    ((2, 7, 8, 2), 0.023014137565221159, 0.9990149169715733, 0.018521725952066501),
    ((5, 5, 5, 5), 1.0, 0.67185910065167032, 0.67185910065167043),
    ((0, 0, 0, 0), 1.0, 1.0, 1.0),
    ((20, 380, 30, 9570), 1.0757866683656885e-15, 1.0757866683656878e-15, 1.0),
]


@pytest.mark.parametrize("col, alternative", [(1, "two-sided"), (2, "greater"), (3, "less")])
def test_fisher_p_matches_r_fisher_test(col, alternative):
    a, b, c, d = (np.array([t[0][i] for t in R_FISHER]) for i in range(4))
    expected = np.array([t[col] for t in R_FISHER])
    res = stats.fisher(a, b, c, d, alternative=alternative)
    assert isinstance(res, pd.DataFrame) and len(res) == len(R_FISHER)
    np.testing.assert_allclose(res["p"].to_numpy(), expected, rtol=1e-9, atol=0)
    np.testing.assert_allclose(res["log10_p"].to_numpy(), np.log10(expected), rtol=1e-9, atol=1e-9)


def test_fisher_default_alternative_is_two_sided():
    t = R_FISHER[1][0]
    np.testing.assert_allclose(stats.fisher(*t)["p"].to_numpy(), [R_FISHER[1][1]], rtol=1e-9)


@pytest.mark.parametrize("alternative", ["two-sided", "greater", "less"])
def test_fisher_p_and_log10_p_against_enumeration(alternative):
    rng = np.random.default_rng(5)
    cells = rng.integers(0, 16, size=(4, 300))
    cells[:, :20] = rng.integers(0, 3, size=(4, 20))     # sparse tables, zero margins
    res = stats.fisher(*cells, alternative=alternative)
    exp = np.array([_fisher_brute(*map(int, cells[:, i]), alternative) for i in range(300)])
    np.testing.assert_allclose(res["p"].to_numpy(), exp[:, 0], rtol=1e-9, atol=0)
    np.testing.assert_allclose(res["log10_p"].to_numpy(), exp[:, 1], rtol=1e-9, atol=1e-9)
    assert (res["p"].to_numpy() <= 1).all()


def test_fisher_log10_p_finite_where_p_underflows():
    # [[2000, 0], [0, 2000]]: P(a = 2000) = 1 / C(4000, 2000) ~ 1e-1203.
    # Two-sided keeps the two extreme tables (a = 0 and a = 2000, equally likely).
    log_c = math.log10(math.comb(4000, 2000))
    expected = {"greater": -log_c, "two-sided": math.log10(2) - log_c, "less": 0.0}
    for alternative, lp in expected.items():
        res = stats.fisher([2000], [0], [0], [2000], alternative=alternative)
        assert np.isfinite(res["log10_p"].iloc[0])
        np.testing.assert_allclose(res["log10_p"].iloc[0], lp, rtol=1e-9, atol=1e-9)
        if alternative == "less":
            assert res["p"].iloc[0] == pytest.approx(1.0)
        else:
            assert res["p"].iloc[0] == 0.0    # not clipped at 1e-300


def test_fisher_odds_ratio_woolf_interval_and_broadcast():
    a = np.array([3, 10, 0, 7, 0])
    b, c, d = 4, np.array([1, 3, 7, 0, 0]), 9      # scalars broadcast
    for ci in (0.95, 0.8):
        res = stats.fisher(a, b, c, d, ci=ci)
        assert len(res) == 5
        cells = [np.broadcast_to(x, 5).astype(float) + 0.5 for x in (a, b, c, d)]
        or_ = cells[0] * cells[3] / (cells[1] * cells[2])
        se = np.sqrt(sum(1 / x for x in cells))
        np.testing.assert_allclose(res["odds_ratio"].to_numpy(), or_, rtol=1e-12)
        np.testing.assert_allclose(res["odds_ratio_low"].to_numpy(),
                                   np.exp(np.log(or_) - _z(ci) * se), rtol=1e-9)
        np.testing.assert_allclose(res["odds_ratio_high"].to_numpy(),
                                   np.exp(np.log(or_) + _z(ci) * se), rtol=1e-9)


def test_fisher_rows_follow_input_order():
    tabs = [t[0] for t in R_FISHER][::-1]
    a, b, c, d = (np.array([t[i] for t in tabs]) for i in range(4))
    res = stats.fisher(a, b, c, d, alternative="greater")
    np.testing.assert_allclose(res["p"].to_numpy(), [t[2] for t in R_FISHER][::-1], rtol=1e-9)


def test_fisher_all_zero_table_has_p_one():
    for alternative in ("two-sided", "greater", "less"):
        res = stats.fisher(0, 0, 0, 0, alternative=alternative)
        assert res["p"].iloc[0] == pytest.approx(1.0)
        assert res["log10_p"].iloc[0] == pytest.approx(0.0, abs=1e-12)
        assert res["odds_ratio"].iloc[0] == pytest.approx(1.0)


@pytest.mark.parametrize("args, kwargs", [
    (([1, -1], [2, 2], [3, 3], [4, 4]), {}),
    (([1, 1.5], [2, 2], [3, 3], [4, 4]), {}),
    (([1, 2], [2, 2, 2], [3, 3], [4, 4]), {}),
    (([1], [2], [3], [4]), {"ci": 0.0}),
    (([1], [2], [3], [4]), {"ci": 1.0}),
    (([1], [2], [3], [4]), {"ci": 1.5}),
    (([1], [2], [3], [4]), {"alternative": "two.sided"}),
    (([1], [2], [3], [4]), {"alternative": "both"}),
])
def test_fisher_errors(args, kwargs):
    with pytest.raises(ValueError):
        stats.fisher(*args, **kwargs)


def test_fisher_accepts_integral_floats_rejects_fractions():
    a, b, c, d = [3, 10, 0], [1, 2, 5], [1, 3, 7], [3, 15, 2]
    as_int = stats.fisher(a, b, c, d)
    as_float = stats.fisher(*(np.array(x, dtype=float) for x in (a, b, c, d)))
    pd.testing.assert_frame_equal(as_float, as_int)
    with pytest.raises(ValueError):
        stats.fisher([2.5], [1.0], [1.0], [3.0])


# ── rate_ratio ───────────────────────────────────────────────────────────────

def _katz(rate_a, n_a, rate_b, n_b, ci):
    rr = rate_a / rate_b
    se = math.sqrt((1 - rate_a) / (rate_a * n_a) + (1 - rate_b) / (rate_b * n_b))
    return rr, math.exp(math.log(rr) - _z(ci) * se), math.exp(math.log(rr) + _z(ci) * se)


def test_rate_ratio_weighted_kish_katz():
    a = np.array([[1, 0, 1], [1, 1, 0], [0, 0, 1], [1, 0, 1], [0, 1, 1], [1, 0, 0]])
    b = np.array([[1, 0, 0], [0, 1, 1], [0, 0, 1], [1, 1, 0], [0, 0, 1]])
    w = np.array([0.5, 1.0, 2.0, 1.0, 0.5])
    for ci in (0.95, 0.9):
        res = _no_warning(stats.rate_ratio, a, b, weights_b=w, ci=ci)
        assert isinstance(res, pd.DataFrame) and len(res) == 3
        n_b = w.sum() ** 2 / (w ** 2).sum()
        for j in range(3):
            rate_a = a[:, j].mean()
            rate_b = (w * b[:, j]).sum() / w.sum()
            rr, lo, hi = _katz(rate_a, 6, rate_b, n_b, ci)
            row = res.iloc[j]
            assert row["rate_a"] == pytest.approx(rate_a, rel=1e-12)
            assert row["rate_b"] == pytest.approx(rate_b, rel=1e-12)
            assert row["n_a"] == 6
            assert row["n_b"] == pytest.approx(n_b, rel=1e-12)
            assert row["rate_ratio"] == pytest.approx(rr, rel=1e-12)
            assert row["rate_ratio_low"] == pytest.approx(lo, rel=1e-9)
            assert row["rate_ratio_high"] == pytest.approx(hi, rel=1e-9)


def test_rate_ratio_unweighted_matches_epitools_wald_form():
    # epitools::riskratio.wald: se(log RR) = sqrt(1/x_a - 1/n_a + 1/x_b - 1/n_b) on counts.
    a = np.array([1, 1, 0, 1, 0, 0, 1, 1], dtype=bool)     # 5 of 8
    b = np.array([1, 0, 0, 0, 1, 0, 0, 0, 0, 0])           # 2 of 10
    res = _no_warning(stats.rate_ratio, a, b)
    assert len(res) == 1
    rr = (5 / 8) / (2 / 10)
    se = math.sqrt(1 / 5 - 1 / 8 + 1 / 2 - 1 / 10)
    row = res.iloc[0]
    assert row["n_b"] == pytest.approx(10)
    assert row["n_a"] == 8
    assert row["rate_ratio"] == pytest.approx(rr, rel=1e-12)
    assert row["rate_ratio_low"] == pytest.approx(rr * math.exp(-_z(0.95) * se), rel=1e-9)
    assert row["rate_ratio_high"] == pytest.approx(rr * math.exp(_z(0.95) * se), rel=1e-9)
    # weights all 1 are the unweighted call
    res_w = _no_warning(stats.rate_ratio, a, b, weights_b=np.ones(10))
    np.testing.assert_allclose(res_w.to_numpy(float), res.to_numpy(float), rtol=1e-12)


def test_rate_ratio_dataframe_columns_index_by_name():
    a = pd.DataFrame({"m1": [1, 1, 0, 1], "m2": [0, 1, 1, 1]})
    b = pd.DataFrame({"m2": [1, 0, 0, 0, 1], "m1": [1, 1, 0, 0, 0]})   # same set, other order
    res = _no_warning(stats.rate_ratio, a, b)
    assert set(res.index) == {"m1", "m2"}
    assert res.loc["m1", "rate_a"] == pytest.approx(0.75)
    assert res.loc["m1", "rate_b"] == pytest.approx(0.4)
    assert res.loc["m2", "rate_a"] == pytest.approx(0.75)
    assert res.loc["m2", "rate_b"] == pytest.approx(0.4)
    assert res.loc["m1", "rate_ratio"] == pytest.approx(0.75 / 0.4)


def test_rate_ratio_zero_rates_one_warning_with_count():
    # columns: rate_a = 0, rate_b = 0, both 0, neither
    a = np.array([[0, 1, 0, 1], [0, 0, 0, 1], [0, 1, 0, 0]])
    b = np.array([[1, 0, 0, 1], [0, 0, 0, 0], [1, 0, 0, 1], [0, 0, 0, 0]])
    with warnings.catch_warnings(record=True) as rec:
        warnings.simplefilter("always")
        res = stats.rate_ratio(a, b)
    uw = _user_warnings(rec)
    assert len(uw) == 1
    assert "3" in str(uw[0].message)
    rr = res["rate_ratio"].to_numpy()
    assert rr[0] == 0.0
    assert rr[1] == np.inf
    assert np.isnan(rr[2])
    assert rr[3] == pytest.approx((2 / 3) / 0.5)
    for col in ("rate_ratio_low", "rate_ratio_high"):
        v = res[col].to_numpy()
        assert np.isnan(v[:3]).all() and np.isfinite(v[3])


@pytest.mark.parametrize("a, b, kwargs", [
    (np.array([[1, 2], [0, 1]]), np.array([[1, 0], [0, 1]]), {}),
    (np.array([[1, 0], [0, 1]]), np.array([[1, -1], [0, 1]]), {}),
    (np.array([[1, 0], [0, 1]]), np.array([[1, 0, 1], [0, 1, 0]]), {}),
    (pd.DataFrame({"x": [1, 0], "y": [0, 1]}), pd.DataFrame({"x": [1, 0], "z": [0, 1]}), {}),
    (np.array([1, 0, 1]), np.array([1, 0]), {"weights_b": np.ones(3)}),
    (np.array([1, 0, 1]), np.array([1, 0]), {"weights_b": np.array([1.0, -0.5])}),
    (np.array([1, 0, 1]), np.array([1, 0]), {"weights_b": np.array([1.0, np.nan])}),
    (np.array([1, 0, 1]), np.array([1, 0]), {"weights_b": np.array([1.0, np.inf])}),
    (np.array([1, 0, 1]), np.array([1, 0]), {"weights_b": np.zeros(2)}),
    (np.array([1, 0, 1]), np.array([1, 0]), {"ci": 0.0}),
    (np.array([1, 0, 1]), np.array([1, 0]), {"ci": 1.0}),
])
def test_rate_ratio_errors(a, b, kwargs):
    with pytest.raises(ValueError):
        stats.rate_ratio(a, b, **kwargs)


def test_rate_ratio_array_index_and_count_dtypes():
    a = np.array([[1, 0, 1], [1, 1, 0], [0, 1, 1]])
    b = np.array([[1, 0, 0], [0, 1, 1], [1, 1, 1], [0, 1, 1]])
    res = _no_warning(stats.rate_ratio, a, b, weights_b=np.array([1.0, 2.0, 1.0, 0.5]))
    assert isinstance(res.index, pd.RangeIndex)
    assert list(res.index) == [0, 1, 2]
    assert res["n_a"].dtype == np.int64
    assert res["n_b"].dtype == np.float64
    unweighted = _no_warning(stats.rate_ratio, a, b)
    assert unweighted["n_a"].dtype == np.int64
    assert unweighted["n_b"].dtype == np.float64
    assert (unweighted["n_b"] == 4.0).all()


def test_rate_ratio_dataframe_with_array_matches_by_position():
    df = pd.DataFrame({"m1": [1, 1, 0, 1], "m2": [0, 0, 1, 1]})   # rates 0.75, 0.5
    arr = np.array([[1, 1], [1, 0], [0, 0], [0, 0], [0, 0]])       # rates 0.4, 0.2
    res = _no_warning(stats.rate_ratio, df, arr)
    assert list(res.index) == ["m1", "m2"]
    np.testing.assert_allclose(res["rate_a"], [0.75, 0.5])
    np.testing.assert_allclose(res["rate_b"], [0.4, 0.2])
    np.testing.assert_allclose(res["rate_ratio"], [0.75 / 0.4, 0.5 / 0.2])
    # the DataFrame may be the control: its columns index the result
    a = np.array([[1, 0], [1, 0], [0, 1], [1, 1]])                 # rates 0.75, 0.5
    b = pd.DataFrame({"x": [1, 1, 0, 0, 0], "y": [1, 0, 0, 0, 0]})  # rates 0.4, 0.2
    res = _no_warning(stats.rate_ratio, a, b)
    assert list(res.index) == ["x", "y"]
    np.testing.assert_allclose(res["rate_ratio"], [0.75 / 0.4, 0.5 / 0.2])
    with pytest.raises(ValueError):
        stats.rate_ratio(df, np.ones((5, 3), dtype=int))
    with pytest.raises(ValueError):
        stats.rate_ratio(np.ones((4, 3), dtype=int), b)


@pytest.mark.parametrize("a, b", [
    (np.zeros((0, 2), dtype=int), np.array([[1, 0], [0, 1]])),
    (np.array([[1, 0], [0, 1]]), np.zeros((0, 2), dtype=int)),
    (np.array([], dtype=int), np.array([1, 0, 1])),
    (np.array([1, 0, 1]), np.array([], dtype=int)),
    (pd.DataFrame({"m": pd.Series([], dtype=int)}), pd.DataFrame({"m": [1, 0]})),
])
def test_rate_ratio_empty_input_raises(a, b):
    with pytest.raises(ValueError):
        stats.rate_ratio(a, b)


# ── topk ─────────────────────────────────────────────────────────────────────

def _hyper_sf(n_top, N, n_group, k):
    """P(X >= n_top), X ~ Hypergeom(N, n_group, k), by exact enumeration."""
    hi = min(k, n_group)
    s = sum(math.comb(n_group, x) * math.comb(N - n_group, k - x) for x in range(n_top, hi + 1))
    return float(Fraction(s, math.comb(N, k)))


def _topk_brute(scores, groups, k, descending):
    N = len(scores)
    def key(i):
        s = scores[i]
        nan = math.isnan(s)
        return (nan, 0.0 if nan else (-s if descending else s), i)
    top = set(sorted(range(N), key=key)[:k])
    rows = []
    for g in set(groups):
        idx = [i for i in range(N) if groups[i] == g]
        n_top = sum(i in top for i in idx)
        rows.append((g, len(idx), n_top, k * len(idx) / N, _hyper_sf(n_top, N, len(idx), k)))
    rows.sort(key=lambda r: (r[4], r[0]))
    return rows


def test_topk_hand_case():
    res = stats.topk(np.array([6, 5, 4, 3, 2, 1.0]), np.array(["A"] * 3 + ["B"] * 3), 3)
    assert list(res["group"]) == ["A", "B"]
    assert list(res["n_group"]) == [3, 3]
    assert list(res["n_top"]) == [3, 0]
    np.testing.assert_allclose(res["expected"], [1.5, 1.5])
    np.testing.assert_allclose(res["p"], [1 / 20, 1.0])      # C(3,3) C(3,0) / C(6,3)
    np.testing.assert_allclose(res["p_adj"], [0.1, 1.0])     # BH over 2 groups


@pytest.mark.parametrize("descending", [True, False])
def test_topk_against_enumeration(descending):
    rng = np.random.default_rng(3)
    N = 40
    scores = np.round(rng.normal(size=N), 1)                 # ties
    scores[[3, 19, 27]] = np.nan
    groups = rng.choice(np.array(["a", "b", "c", "d", "e"]), size=N)
    for k in (1, 7, 20, N):
        res = stats.topk(scores, groups, k, descending=descending)
        exp = _topk_brute(list(scores), list(groups), k, descending)
        assert list(res["group"]) == [r[0] for r in exp]
        assert list(res["n_group"]) == [r[1] for r in exp]
        assert list(res["n_top"]) == [r[2] for r in exp]
        np.testing.assert_allclose(res["expected"], [r[3] for r in exp], rtol=1e-12)
        np.testing.assert_allclose(res["p"], [r[4] for r in exp], rtol=1e-9)
        np.testing.assert_allclose(res["p_adj"], _bh_brute([r[4] for r in exp]), rtol=1e-9)


@pytest.mark.parametrize("descending, k, top", [
    (True, 3, {"g1", "g4", "g2"}),         # 5, 5 (input order), then the first 3
    (True, 5, {"g1", "g4", "g2", "g6", "g5"}),
    (False, 2, {"g5", "g2"}),              # 1, then the first 3
    (False, 5, {"g5", "g2", "g6", "g1", "g4"}),
])
def test_topk_stable_ties_and_nan_last(descending, k, top):
    scores = np.array([5.0, 3.0, np.nan, 5.0, 1.0, 3.0])
    groups = np.array(["g1", "g2", "g3", "g4", "g5", "g6"])
    res = stats.topk(scores, groups, k, descending=descending)
    got = set(res.loc[res["n_top"] == 1, "group"])
    assert got == top
    # one item per group: p = k/6 for a top item, 1 otherwise; sorted by p, then label
    assert list(res["group"]) == sorted(top) + sorted(set(groups) - top)
    np.testing.assert_allclose(res["p"], [k / 6] * len(top) + [1.0] * (6 - len(top)))


@pytest.mark.parametrize("scores, groups, k", [
    (np.arange(5.0), np.array(list("aabbc")), 0),
    (np.arange(5.0), np.array(list("aabbc")), 6),
    (np.arange(5.0), np.array(list("aabb")), 2),
])
def test_topk_errors(scores, groups, k):
    with pytest.raises(ValueError):
        stats.topk(scores, groups, k)


# ── matched_background ───────────────────────────────────────────────────────
# Bin edges are np.quantile(target values, k / bins), k = 1 … bins − 1, with
# numpy's default linear rule. Most layouts keep the edges well between the
# values (or on tied values) so they do not depend on that rule;
# test_matched_background_linear_quantile_edges pins it.

def _main_layout():
    """bins=2, target [1, 2, 10, 11] → edge 6. Stratum 0: 2 targets, pool
    rows 4–8 (−5 below the target range); stratum 1: 2 targets, pool rows 9–10
    (50 above the range)."""
    x = np.array([1, 2, 10, 11, -5, 0, 1.5, 3, 5, 7, 50.0])
    target = np.zeros(11, bool)
    target[:4] = True
    return x, target


def test_matched_background_strata_take_and_weights():
    x, target = _main_layout()
    pool = np.ones(11, bool)                         # target rows are left out
    rows, weights, kept = _no_warning(stats.matched_background, target, pool, x,
                                      ratio=2.5, bins=2)
    # stratum 0: take = min(5, floor(5 + .5)) = 5, weight 5/5 = 1
    # stratum 1: take = min(2, 5) = 2, weight 5/2 = 2.5; mean of [1]*5+[2.5]*2 = 10/7
    assert rows.dtype == np.int64 and weights.dtype == np.float64 and kept.dtype == bool
    np.testing.assert_array_equal(rows, [4, 5, 6, 7, 8, 9, 10])
    np.testing.assert_allclose(weights, [0.7] * 5 + [1.75] * 2, rtol=1e-12)
    assert weights.mean() == pytest.approx(1.0)
    np.testing.assert_array_equal(kept, [True] * 4)


def test_matched_background_row_numbers_and_kept_order():
    # 2-D: cells of the per-covariate bins; target 2 sits in the empty (hi, lo) cell.
    cov = pd.DataFrame({
        "x": [1, 2, 10, 11, 0, -100, 12.0],
        "y": [1, 10, 2, 11, 0, 100, 12.0],
    })
    target = np.array([3, 0, 2, 1], dtype=np.int64)
    pool = np.array([6, 0, 4, 5], dtype=np.int64)    # row 0 is a target row: left out
    with warnings.catch_warnings(record=True) as rec:
        warnings.simplefilter("always")
        rows, weights, kept = stats.matched_background(target, pool, cov, ratio=1, bins=[2, 2])
    uw = _user_warnings(rec)
    assert len(uw) == 1 and "1" in str(uw[0].message)
    np.testing.assert_array_equal(rows, [4, 5, 6])
    np.testing.assert_allclose(weights, [1.0, 1.0, 1.0])
    np.testing.assert_array_equal(kept, [True, True, False, True])
    # the same table as a 2-D array, masks instead of row numbers, bins as one int
    tmask = np.zeros(7, bool)
    tmask[:4] = True
    pmask = np.zeros(7, bool)
    pmask[[0, 4, 5, 6]] = True
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", UserWarning)
        r2, w2, k2 = stats.matched_background(tmask, pmask, cov.to_numpy(), ratio=1, bins=2)
    np.testing.assert_array_equal(r2, [4, 5, 6])
    np.testing.assert_allclose(w2, [1.0, 1.0, 1.0])
    np.testing.assert_array_equal(k2, [True, True, False, True])


def test_matched_background_rounds_half_up():
    # bins=2, targets 1 and 10 (one per stratum), 5 pool rows each;
    # take = min(5, floor(2.5 * 1 + 0.5)) = 3 (banker's rounding would give 2)
    x = np.array([1, 10, 0, 2, 3, 4, 5, 6, 7, 8, 9, 20.0])
    target = np.zeros(12, bool)
    target[:2] = True
    rows, weights, kept = _no_warning(stats.matched_background, target, ~target, x,
                                      ratio=2.5, bins=2)
    assert len(rows) == 6 and len(np.unique(rows)) == 6
    assert (np.diff(rows) > 0).all()
    assert np.isin(rows, np.arange(2, 7)).sum() == 3
    assert np.isin(rows, np.arange(7, 12)).sum() == 3
    np.testing.assert_allclose(weights, np.ones(6), rtol=1e-12)
    assert kept.all()


def test_matched_background_takes_at_least_one():
    # target [1, 10, 10, 10]: every quantile rule puts the median edge at 10, and
    # np.digitize sends 10 up: stratum 0 has 1 target, stratum 1 has 3.
    # ratio 0.25: take = max(1, floor(0.75)) = 1, weight 0.25;
    #             take = floor(0.75 + 0.5) = 1, weight 0.75; mean 0.5 → [0.5, 1.5]
    x = np.array([1, 10, 10, 10, 0, 2, 4, 6, 10.5, 12, 20, 30])
    target = np.zeros(12, bool)
    target[:4] = True
    rows, weights, kept = _no_warning(stats.matched_background, target, ~target, x,
                                      ratio=0.25, bins=2)
    assert len(rows) == 2
    assert 4 <= rows[0] <= 7 and 8 <= rows[1] <= 11
    np.testing.assert_allclose(weights, [0.5, 1.5], rtol=1e-12)
    assert kept.all()


def test_matched_background_nan_rows_take_no_part():
    x, _ = _main_layout()
    # main layout + two NaN target rows (11, 12) and one NaN pool row (13)
    x = np.concatenate([x, [np.nan, np.nan, np.nan]])
    target = np.zeros(14, bool)
    target[[0, 1, 2, 3, 11, 12]] = True
    with warnings.catch_warnings(record=True) as rec:
        warnings.simplefilter("always")
        rows, weights, kept = stats.matched_background(target, ~target, x, ratio=2.5, bins=2)
    uw = _user_warnings(rec)
    assert len(uw) == 1 and "2" in str(uw[0].message)
    np.testing.assert_array_equal(rows, [4, 5, 6, 7, 8, 9, 10])
    np.testing.assert_allclose(weights, [0.7] * 5 + [1.75] * 2, rtol=1e-12)
    np.testing.assert_array_equal(kept, [True] * 4 + [False] * 2)


def test_matched_background_default_bins_one_covariate_is_20():
    # 20 targets at 0, 10, …, 190: 20 strata hold one target each; a pool row
    # 0.1 above every target except 50 (and the last one far above the range).
    # 20 strata: target 50 has no pool row and is dropped; fewer strata would
    # merge it with a neighbour's pool row.
    t = np.arange(20) * 10.0
    p = np.delete(t + 0.1, 5)
    p[-1] = 500.0
    x = np.concatenate([t, p])
    target = np.zeros(x.size, bool)
    target[:20] = True
    with warnings.catch_warnings(record=True) as rec:
        warnings.simplefilter("always")
        rows, weights, kept = stats.matched_background(target, ~target, x, ratio=1)
    assert len(_user_warnings(rec)) == 1
    np.testing.assert_array_equal(rows, np.arange(20, 39))
    np.testing.assert_allclose(weights, np.ones(19), rtol=1e-12)
    np.testing.assert_array_equal(kept, np.arange(20) != 5)


def test_matched_background_default_bins_two_covariates_is_8():
    # 8 targets on the diagonal at 0, 10, …, 70 → 8 × 8 cells, one target each
    # on the diagonal; pool rows 0.5 above every target except 30.
    t = np.arange(8) * 10.0
    p = np.delete(t + 0.5, 3)
    v = np.concatenate([t, p])
    cov = pd.DataFrame({"a": v, "b": v})
    target = np.zeros(v.size, bool)
    target[:8] = True
    with warnings.catch_warnings(record=True) as rec:
        warnings.simplefilter("always")
        rows, weights, kept = stats.matched_background(target, ~target, cov, ratio=1)
    assert len(_user_warnings(rec)) == 1
    np.testing.assert_array_equal(rows, np.arange(8, 15))
    np.testing.assert_allclose(weights, np.ones(7), rtol=1e-12)
    np.testing.assert_array_equal(kept, np.arange(8) != 3)


def test_matched_background_default_bins_three_covariates_is_5():
    # 10 targets on the diagonal at 0, 10, …, 90 → 5 strata per covariate hold
    # two targets each ({0,10}, {20,30}, …); one pool row 0.5 above every even
    # target, so each diagonal cell has n_t = 2, n_pool = 1: take 1, equal weights.
    # 8 strata would leave target 30 alone without a pool row; 3 would give
    # unequal weights.
    t = np.arange(10) * 10.0
    p = t[::2] + 0.5
    v = np.concatenate([t, p])
    cov = np.column_stack([v, v, v])
    target = np.zeros(v.size, bool)
    target[:10] = True
    rows, weights, kept = _no_warning(stats.matched_background, target, ~target, cov, ratio=1)
    np.testing.assert_array_equal(rows, np.arange(10, 15))
    np.testing.assert_allclose(weights, np.ones(5), rtol=1e-12)
    assert kept.all()


def _random_draw_layout():
    x = np.array([1, 10, 0, 2, 3, 4, 5, 6, 7, 8, 9, 20.0])
    target = np.zeros(12, bool)
    target[:2] = True
    return x, target


def test_matched_background_seed_determinism():
    x, target = _random_draw_layout()
    draws = []
    for seed in range(10):
        r1, w1, k1 = stats.matched_background(target, ~target, x, ratio=2, bins=2, seed=seed)
        r2, w2, k2 = stats.matched_background(target, ~target, x, ratio=2, bins=2, seed=seed)
        np.testing.assert_array_equal(r1, r2)
        np.testing.assert_array_equal(w1, w2)
        np.testing.assert_array_equal(k1, k2)
        draws.append(tuple(r1))
    assert len(set(draws)) > 1                       # the seed drives the draw
    r_default, _, _ = stats.matched_background(target, ~target, x, ratio=2, bins=2)
    assert tuple(r_default) == draws[0]              # seed=0 by default


def test_matched_background_leaves_global_rng_alone():
    x, target = _random_draw_layout()
    np.random.seed(1)
    state = np.random.get_state()
    r1, _, _ = stats.matched_background(target, ~target, x, ratio=2, bins=2, seed=4)
    after = np.random.get_state()
    np.testing.assert_array_equal(state[1], after[1])
    assert state[2:] == after[2:]
    np.random.seed(99)
    r2, _, _ = stats.matched_background(target, ~target, x, ratio=2, bins=2, seed=4)
    np.testing.assert_array_equal(r1, r2)


@pytest.mark.parametrize("target, pool, kwargs", [
    (np.array([0, 1, 20]), np.arange(4, 11), {}),                 # target row out of range
    (np.arange(4), np.array([4, 5, 11]), {}),                     # pool row out of range
    (np.ones(10, bool), np.ones(11, bool), {}),                   # target mask too short
    (np.arange(11) < 4, np.ones(12, bool), {}),                   # pool mask too long
    (np.zeros(11, bool), np.ones(11, bool), {}),                  # empty target
    (np.arange(4), np.array([], dtype=np.int64), {}),             # empty pool
    (np.arange(4), np.arange(4, 11), {"ratio": 0}),
    (np.arange(4), np.arange(4, 11), {"ratio": -1}),
    (np.arange(4), np.arange(4, 11), {"bins": [2, 2]}),           # one covariate
])
def test_matched_background_errors(target, pool, kwargs):
    x, _ = _main_layout()
    with pytest.raises(ValueError):
        stats.matched_background(target, pool, x, **kwargs)


def test_matched_background_bins_length_must_match_covariates():
    cov = np.column_stack([np.arange(10.0), np.arange(10.0)])
    with pytest.raises(ValueError):
        stats.matched_background(np.arange(3), np.arange(3, 10), cov, bins=[2, 2, 2])


def test_matched_background_linear_quantile_edges():
    # target [0, 10, 20, 30], bins=4: linear edges 7.5, 15, 22.5, one target per
    # stratum; pool rows 6, 12, 17, 24 → one per stratum, take 1 each, weights 1.
    # Weibull (2.5, 15, 27.5), Hazen (5, 15, 25) or median-unbiased edges would
    # move 6 up and 24 down, leaving the strata of 0 and 30 without a pool row.
    x = np.array([0, 10, 20, 30, 6, 12, 17, 24.0])
    target = np.arange(8) < 4
    rows, weights, kept = _no_warning(stats.matched_background, target, ~target, x,
                                      ratio=1, bins=4)
    np.testing.assert_array_equal(rows, [4, 5, 6, 7])
    np.testing.assert_allclose(weights, np.ones(4), rtol=1e-12)
    assert kept.all()


def test_matched_background_stratum_without_target_draws_nothing():
    # bins=2 per covariate, edges x = 6, y = 6; targets fill the (lo, lo) and
    # (hi, hi) cells only. Pool rows 4, 5 in (lo, lo), 6, 7 in (hi, hi):
    # take min(2, 2) = 2 each, all drawn. Rows 8 (lo, hi) and 9 (hi, lo) sit in
    # cells without a target row and are never drawn.
    cov = np.array([
        [1, 1], [2, 2], [10, 10], [11, 11],
        [0, 0], [3, 3], [9, 9], [12, 12],
        [0, 50], [50, 0],
    ], dtype=float)
    target = np.arange(10) < 4
    rows, weights, kept = _no_warning(stats.matched_background, target, ~target, cov,
                                      ratio=1, bins=2)
    np.testing.assert_array_equal(rows, [4, 5, 6, 7])
    np.testing.assert_allclose(weights, np.ones(4), rtol=1e-12)
    assert kept.all()


@pytest.mark.parametrize("target, pool", [
    (np.array([-1, 0, 1]), np.arange(4, 11)),                     # negative target row
    (np.arange(4), np.array([-1, 5, 6])),                         # negative pool row
    (np.arange(4), np.arange(4)),                                 # pool = target rows
    (np.arange(11) < 4, np.arange(11) < 2),                       # pool ⊂ target (masks)
])
def test_matched_background_negative_rows_and_target_only_pool(target, pool):
    x, _ = _main_layout()
    with pytest.raises(ValueError):
        stats.matched_background(target, pool, x)


@pytest.mark.parametrize("bins", [0, -1, [2, 0], [-1, 3]])
def test_matched_background_bins_below_one(bins):
    cov = np.column_stack([np.arange(10.0), np.arange(10.0) * 2])
    with pytest.raises(ValueError):
        stats.matched_background(np.arange(4), np.arange(4, 10), cov, bins=bins)


# ── balance ──────────────────────────────────────────────────────────────────

def _balance_brute(X, t_idx, before_idx, rows, w):
    """Means without NaN; SMD = (target − background) / √((s²_t + s²_before) / 2),
    sample variances (n − 1) as cobalt's pooled denominator for continuous data."""
    out = []
    for j in range(X.shape[1]):
        xt = X[t_idx, j][~np.isnan(X[t_idx, j])]
        xb = X[before_idx, j][~np.isnan(X[before_idx, j])]
        xa, wa = X[rows, j], np.asarray(w, float)
        ok = ~np.isnan(xa)
        mt, mb = xt.mean(), xb.mean()
        ma = (wa[ok] * xa[ok]).sum() / wa[ok].sum()
        sd = math.sqrt((xt.var(ddof=1) + xb.var(ddof=1)) / 2)
        out.append((mt, mb, ma, (mt - mb) / sd, (mt - ma) / sd))
    return np.array(out)


def _balance_layout():
    X = np.array([
        [0.61, 220.0], [0.58, 180.0], [0.66, np.nan], [0.55, 310.0],
        [0.40, 150.0], [0.45, 260.0], [np.nan, 90.0], [0.52, 200.0],
        [0.38, 120.0], [0.49, 400.0], [0.60, 170.0], [0.35, 140.0],
    ])
    cov = pd.DataFrame(X, columns=["gc", "length"])
    target = np.array([0, 1, 2, 3], dtype=np.int64)
    rows = np.array([5, 6, 7, 9], dtype=np.int64)
    weights = np.array([0.5, 1.0, 1.5, 1.0])
    return X, cov, target, rows, weights


def test_balance_with_pool():
    X, cov, target, rows, weights = _balance_layout()
    pool = np.array([2, 3, 4, 5, 6, 7, 8, 9], dtype=np.int64)    # 2, 3 are targets
    res = stats.balance(cov, target, rows, weights, pool=pool)
    assert isinstance(res, pd.DataFrame)
    assert list(res["feature"]) == ["gc", "length"]
    exp = _balance_brute(X, target, np.arange(4, 10), rows, weights)
    cols = ["target_mean", "background_mean_before", "background_mean_after",
            "smd_before", "smd_after"]
    np.testing.assert_allclose(res[cols].to_numpy(float), exp, rtol=1e-10)
    # masks give the same table
    tmask = np.isin(np.arange(12), target)
    pmask = np.isin(np.arange(12), pool)
    res_m = stats.balance(cov, tmask, rows, weights, pool=pmask)
    np.testing.assert_allclose(res_m[cols].to_numpy(float), exp, rtol=1e-10)


def test_balance_pool_none_uses_every_non_target_row():
    X, cov, target, rows, weights = _balance_layout()
    res = stats.balance(cov, target, rows, weights)
    exp = _balance_brute(X, target, np.arange(4, 12), rows, weights)
    cols = ["target_mean", "background_mean_before", "background_mean_after",
            "smd_before", "smd_after"]
    np.testing.assert_allclose(res[cols].to_numpy(float), exp, rtol=1e-10)


def test_balance_one_dimensional_covariates():
    X, _, target, rows, weights = _balance_layout()
    x = X[:, 1]
    res = stats.balance(x, target, rows, weights)
    assert len(res) == 1
    exp = _balance_brute(X[:, [1]], target, np.arange(4, 12), rows, weights)[0]
    row = res.iloc[0]
    assert row["target_mean"] == pytest.approx(exp[0], rel=1e-10)
    assert row["background_mean_before"] == pytest.approx(exp[1], rel=1e-10)
    assert row["background_mean_after"] == pytest.approx(exp[2], rel=1e-10)
    assert row["smd_before"] == pytest.approx(exp[3], rel=1e-10)
    assert row["smd_after"] == pytest.approx(exp[4], rel=1e-10)


@pytest.mark.parametrize("target, rows, weights, kwargs", [
    (np.arange(4), np.array([5, 6]), np.array([1.0]), {}),
    (np.array([0, 12]), np.array([5, 6]), np.ones(2), {}),
    (np.arange(4), np.array([5, 12]), np.ones(2), {}),
    (np.arange(4), np.array([5, 6]), np.ones(2), {"pool": np.array([4, 12])}),
    (np.arange(11) < 4, np.array([5, 6]), np.ones(2), {}),
    (np.arange(4), np.array([5, 6]), np.ones(2), {"pool": np.ones(13, bool)}),
    (np.arange(4), np.array([5, 6]), np.array([1.0, -0.1]), {}),
    (np.arange(4), np.array([5, 6]), np.array([1.0, np.inf]), {}),
    (np.arange(4), np.array([5, 6]), np.array([1.0, np.nan]), {}),
])
def test_balance_errors(target, rows, weights, kwargs):
    _, cov, _, _, _ = _balance_layout()
    with pytest.raises(ValueError):
        stats.balance(cov, target, rows, weights, **kwargs)


@pytest.mark.parametrize("target, rows, kwargs", [
    (np.array([-1, 0, 1]), np.array([5, 6]), {}),                 # negative target row
    (np.arange(4), np.array([-1, 6]), {}),                        # negative drawn row
    (np.arange(4), np.array([5, 6]), {"pool": np.array([-1, 5])}),  # negative pool row
    (np.arange(4), np.array([5, 6]), {"pool": np.arange(4)}),     # pool = target rows
    (np.arange(4), np.array([5, 6]), {"pool": np.arange(12) < 3}),  # pool ⊂ target (mask)
])
def test_balance_negative_rows_and_target_only_pool(target, rows, kwargs):
    _, cov, _, _, _ = _balance_layout()
    with pytest.raises(ValueError):
        stats.balance(cov, target, rows, np.ones(len(rows)), **kwargs)


def test_balance_feature_names():
    X, cov, target, rows, weights = _balance_layout()
    assert list(stats.balance(X, target, rows, weights)["feature"]) == [0, 1]
    assert list(stats.balance(X[:, 1], target, rows, weights)["feature"]) == [0]
    assert list(stats.balance(cov, target, rows, weights)["feature"]) == ["gc", "length"]

"""TMM normalisation: edgeR's rules, conorm's numbers, and the per-sample containers of ``tmm``."""
import warnings

import numpy as np
import pytest

from genomeblocks import norm


# ── edgeR (4.10.7) on three deterministic matrices ──────────────────────────
# Factors from calcNormFactors(x); log CPM rows 1 and 6 from cpm(x, lib.size=colSums(x)*f, log=TRUE).

def lowcount(n=200, m=4):
    """Small integer counts with many tied ratios, a composition shift in sample 1, zeros."""
    i, j = np.arange(n)[:, None], np.arange(m)[None, :]
    x = ((i * 7919 + 13) % 23) * (j + 1) + (i * (j + 3)) % 5
    x[:20, 1] *= 6
    x[50:60, 2] = 0
    return x.astype(float)


def libs(n=300, m=5):
    """Library sizes 1x to 40x: edgeR's reference is chosen on count / library size."""
    i = np.arange(n)[:, None]
    x = np.floor(((i * 104729) % 1009 + 1) * np.array([1, 40, 3, 25, 8.0]) + (i * np.arange(1, m + 1)) % 17)
    x[:30, 3] *= 5
    x[100:110, 0] = 0
    return x


def sparse10(n=400, m=10):
    """Each row counted in two of ten samples: the median upper quartile is 0."""
    i = np.arange(n)
    x = np.zeros((n, m))
    x[i, i % m] = (i * 37) % 50 + 1
    x[i, (3 * i + 1) % m] = (i * 53) % 40 + 1 + (i % m) * 3
    return x


EDGER = {
    "lowcount": (lowcount, [1.0779217937414656, 0.7473888548800095, 1.1396219333348803, 1.0891942270335733],
                 [[12.274817518488428, 14.85877787260373, 12.491973665482732, 12.427015996418586],
                  [10.00848589735358, 12.240431946748503, 10.172280990886009, 10.12265353683531]]),
    "libs": (libs, [1.0930061743984778, 1.0609826962011253, 1.0609947499812731, 0.76602705284667238,
                    1.0609911014290307],
             [[2.7662046961342264, 2.7840349299452094, 2.777943554691213, 4.9653869974126774, 2.7820415974556463],
              [12.537883095513754, 12.551095670720946, 12.551157723676358, 14.87111391473465, 12.549942559879977]]),
    "sparse10": (sparse10, [0.99862297262120914] * 5 + [1.8678731933213408] + [0.99862297262120914] * 3
                 + [0.54130269684767474],
                 [[10.291590607116564, 10.416772182989021] + [9.6419068775050185] * 8,
                  [9.6419068775050185] * 5 + [12.905241719384851, 14.149108792385844] + [9.6419068775050185] * 3]),
}


@pytest.mark.parametrize("name", list(EDGER))
def test_factors_and_log_cpm_are_edgers(name):
    make, factors, logcpm = EDGER[name]
    x = make()
    f = norm.tmm_factors(x)
    np.testing.assert_allclose(f, factors, rtol=1e-12)
    np.testing.assert_allclose(norm.cpm(x, factors=f, log=True)[[0, 5]], logcpm, rtol=1e-12)


def test_reference_is_the_sample_whose_upper_quartile_share_is_nearest_the_mean():
    x = libs()
    f75 = np.percentile(x[(x > 0).any(axis=1)], 75, axis=0) / x.sum(axis=0)
    ref = int(np.argmin(np.abs(f75 - f75.mean())))
    raw = np.percentile(x, 75, axis=0)                      # the rule on raw counts picks another
    assert int(np.argmin(np.abs(raw - raw.mean()))) != ref
    np.testing.assert_array_equal(norm.tmm_factors(x), norm.tmm_factors(x, ref=ref))
    assert not np.allclose(norm.tmm_factors(x), norm.tmm_factors(x, ref=4), rtol=1e-9, atol=0)


def test_sparse_counts_take_the_largest_sum_of_square_roots_as_reference():
    x = sparse10()
    ref = int(np.argmax(np.sqrt(x).sum(axis=0)))
    np.testing.assert_array_equal(norm.tmm_factors(x), norm.tmm_factors(x, ref=ref))


def _tie_free(seed, m=3):
    rng = np.random.default_rng(seed)
    x = rng.poisson(rng.gamma(2.0, 2000.0, 501)[:, None] * rng.uniform(0.5, 3, m)).astype(float)
    return x


def test_without_trimming_the_factor_is_the_variance_weighted_mean_of_m():
    x = _tie_free(1, m=2)
    lib = x.sum(axis=0)
    p = x / lib
    M = np.log2(p[:, 1] / p[:, 0])
    v = (lib[1] - x[:, 1]) / lib[1] / x[:, 1] + (lib[0] - x[:, 0]) / lib[0] / x[:, 0]
    f = np.sum(M / v) / np.sum(1 / v)
    np.testing.assert_allclose(norm.tmm_factors(x, trim_lfc=0, trim_mag=0, ref=0),
                               [2 ** (-f / 2), 2 ** (f / 2)], rtol=1e-12)


def test_trimming_m_to_the_middle_keeps_the_median_row():
    x = _tie_free(2, m=2)                                   # 501 rows: one middle rank
    p = x / x.sum(axis=0)
    med = np.median(np.log2(p[:, 1] / p[:, 0]))
    np.testing.assert_allclose(norm.tmm_factors(x, trim_lfc=0.5, trim_mag=0, ref=0),
                               [2 ** (-med / 2), 2 ** (med / 2)], rtol=1e-12)


def test_depth_alone_gives_factors_of_one_and_rows_outside_take_no_part():
    x = _tie_free(3)
    np.testing.assert_array_equal(norm.tmm_factors(x[:, :1] * [1, 2, 8]), [1, 1, 1])
    f = norm.tmm_factors(x)
    assert np.isclose(np.exp(np.log(f).mean()), 1, rtol=1e-14)
    extra = np.vstack([x, np.zeros((40, 3)), np.full((5, 3), np.nan)])
    np.testing.assert_array_equal(norm.tmm_factors(extra), f)
    np.testing.assert_array_equal(norm.tmm_factors(x[:, :1]), [1.0])
    with pytest.raises(ValueError, match="positive library size"):
        norm.tmm_factors(np.c_[x[:, :2], np.zeros(len(x))])


# ── conorm ──────────────────────────────────────────────────────────────────
# conorm trims on nearest quantiles and picks its reference on raw counts; with the reference
# given and no ties at the trimming ranks it computes edgeR's factors. Each sample here has its
# own block of 20 zero rows, so every pair keeps a multiple of 20 rows and both trims agree.

def _random_counts(seed, m):
    rng = np.random.default_rng(seed)
    n = 2000
    x = rng.poisson(rng.gamma(2.0, 2000.0, n)[:, None] * rng.uniform(0.3, 4.0, m)).astype(float)
    x[:100, 1] *= 6                                        # composition shift
    x[n - 40:] = 0
    for j in range(m):
        x[100 + 20 * j: 120 + 20 * j, j] = 0
    return x


@pytest.mark.parametrize("seed", range(6))
def test_factors_equal_conorm(seed):
    conorm = pytest.importorskip("conorm")
    m = 3 + seed % 4
    x = _random_counts(seed, m)
    for ref in range(m):
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", DeprecationWarning)
            theirs = np.asarray(conorm.tmm_norm_factors(x, index_ref=ref), float).ravel()
        np.testing.assert_allclose(norm.tmm_factors(x, ref=ref), theirs, rtol=0, atol=1e-9)


# ── tmm ─────────────────────────────────────────────────────────────────────

def test_tmm_of_a_matrix_is_cpm_of_the_effective_library_sizes():
    x = libs()
    np.testing.assert_allclose(norm.tmm(x), norm.cpm(x, factors=norm.tmm_factors(x)), rtol=1e-14)
    f = np.array(EDGER["libs"][1])
    np.testing.assert_allclose(norm.tmm(x), x / (x.sum(axis=0) * f) * 1e6, rtol=1e-12)


def _profiles(dtype):
    """Rows x bins per cell line, the second with three times the depth and a shifted composition."""
    rng = np.random.default_rng(5)
    base = rng.gamma(2.0, 30.0, (300, 1)) * rng.uniform(0.5, 1.5, (1, 40))
    b = base * 3
    b[:30] *= 4
    c = base * 0.7
    c[60:80] = 0
    return {"LNCaP": base.astype(dtype), "PC3": b.astype(dtype), "VCaP": c.astype(dtype)}


@pytest.mark.parametrize("dtype", [np.float64, np.float32])
def test_tmm_of_profiles_scales_each_by_the_factors_of_the_row_totals(dtype):
    heat = _profiles(dtype)
    before = {k: v.copy() for k, v in heat.items()}
    out = norm.tmm(heat)
    assert list(out) == list(heat)
    totals = np.stack([v.sum(axis=1, dtype=float) for v in heat.values()], axis=1)
    lib = totals.sum(axis=0)
    scale = 1e6 / (lib * norm.tmm_factors(totals))
    for (k, v), s in zip(heat.items(), scale):
        assert out[k].shape == v.shape and out[k].dtype == dtype
        np.testing.assert_allclose(out[k], v * s, rtol=1e-6 if dtype == np.float32 else 1e-14)
        np.testing.assert_array_equal(heat[k], before[k])
    rows = [norm.tmm(list(heat.values()))[i] for i in range(3)]
    for a, b in zip(rows, out.values()):
        np.testing.assert_array_equal(a, b)
    by_key = norm.tmm(heat, ref="PC3")
    np.testing.assert_array_equal(by_key["VCaP"], norm.tmm(list(heat.values()), ref=1)[2])


def test_tmm_of_columns_and_integer_counts():
    x = lowcount().astype(np.int64)
    cols = {f"t{j}": x[:, j] for j in range(x.shape[1])}
    out = norm.tmm(cols)
    assert all(v.dtype == np.float64 and v.shape == (len(x),) for v in out.values())
    np.testing.assert_allclose(np.column_stack(list(out.values())), norm.tmm(x), rtol=1e-14)


def test_tmm_refuses_ragged_samples_and_unknown_references():
    with pytest.raises(ValueError, match="same shape"):
        norm.tmm([np.ones((3, 2)), np.ones((4, 2))])
    with pytest.raises(KeyError, match="'DU145' is not one of the samples"):
        norm.tmm(_profiles(float), ref="DU145")

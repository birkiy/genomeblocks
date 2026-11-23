"""Contacts (reference/08-contacts.md, `## Contacts`).

Every file is written here with cooler from one known dense matrix ``M`` (21 x 21 bins of
1 kb over chr1 10 500 bp, chr2 6 200 bp, chr3 3 000 bp, so every chromosome but chr3 ends in a
short bin): symmetric integer counts from a seeded generator, with

- chr1 bin 3 and chr2 bin 6 empty (no contact at all, weight NaN);
- chr2 bin 2 with trans contacts only (raw-valid for the cis expected, which counts any partner);
- chr1 bin 8 with contacts but weight NaN (invalid only when balanced);
- chr3 pixel (0, 2) empty between two valid bins, so the raw expected of chr3 at distance 2 is 0;
- a second weight column ``alt`` that is 0 on chr2 bin 4 (not a positive weight: the bin is invalid,
  as with a NaN weight).

A second file holds the same matrix with the divisive columns ``KR``, ``VC`` and ``VC_SQRT``
(``count / (w_i * w_j)``, as cooler 0.10.4 reads them, each 0 on one bin) next to ``weight``,
``alt`` and ``kr`` (the ``KR`` values under another name, multiplicative like every name but those three).

Expected values are brute force on ``M``: balanced pixels ``count * w_i * w_j`` (``count / (w_i * w_j)``
for the divisive columns), NaN on bins whose weight is not finite and positive, the expected
per diagonal over pairs of valid bins, bins of row centres, viewpoint profiles with an explicit
Gaussian kernel, the decay table. The two-resolution file holds ``M`` at 1 kb and the 2 kb matrix
summed from it.
"""
from __future__ import annotations

import re
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

import genomeblocks as gb
from genomeblocks.contacts import Contacts

RES = 1000
SIZES = {"chr1": 10_500, "chr2": 6_200, "chr3": 3_000}


# ── the known matrix and its files ───────────────────────────────────────────

def _bins_table(sizes, res):
    rows = [(c, s, min(s + res, n)) for c, n in sizes.items() for s in range(0, n, res)]
    return pd.DataFrame(rows, columns=["chrom", "start", "end"])


def _layout(sizes, res):
    """{chrom: (first global bin, number of bins)}."""
    out, o = {}, 0
    for c, n in sizes.items():
        nb = -(-n // res)
        out[c] = (o, nb)
        o += nb
    return out


BINS = _layout(SIZES, RES)
NBINS = sum(nb for _, nb in BINS.values())
EMPTY = [BINS["chr1"][0] + 3, BINS["chr2"][0] + 6]
TRANS_ONLY = BINS["chr2"][0] + 2
NAN_WEIGHT = BINS["chr1"][0] + 8
ZERO_ALT = BINS["chr2"][0] + 4


def _dense():
    rng = np.random.default_rng(20261122)
    u = rng.integers(0, 6, (NBINS, NBINS))
    m = np.triu(u) + np.triu(u, 1).T
    m[EMPTY, :] = 0
    m[:, EMPTY] = 0
    o2, n2 = BINS["chr2"]
    m[TRANS_ONLY, o2:o2 + n2] = 0
    m[o2:o2 + n2, TRANS_ONLY] = 0
    c1 = BINS["chr1"][0]
    m[TRANS_ONLY, c1] = m[c1, TRANS_ONLY] = 4
    o3, _ = BINS["chr3"]
    m[o3, o3 + 2] = m[o3 + 2, o3] = 0
    m[o3, o3] = m[o3 + 2, o3 + 2] = 3
    return m.astype(np.int64)


def _weights():
    rng = np.random.default_rng(7)
    w = rng.uniform(0.5, 1.5, NBINS)
    w[EMPTY + [NAN_WEIGHT]] = np.nan
    alt = rng.uniform(0.5, 1.5, NBINS)
    alt[EMPTY] = np.nan
    alt[ZERO_ALT] = 0.0
    return w, alt


M = _dense()
W, ALT = _weights()

DIVISIVE = ("KR", "VC", "VC_SQRT")
ZERO_W = {"KR": BINS["chr1"][0] + 9, "VC": BINS["chr1"][0] + 1, "VC_SQRT": BINS["chr2"][0] + 3}


def _divisive_weights():
    rng = np.random.default_rng(11)
    out = {}
    for name in DIVISIVE:
        v = rng.uniform(0.5, 1.5, NBINS)
        v[EMPTY] = np.nan
        v[ZERO_W[name]] = 0.0
        out[name] = v
    return out


WEIGHT_COLUMNS = {"weight": W, "alt": ALT, **_divisive_weights()}
WEIGHT_COLUMNS["kr"] = WEIGHT_COLUMNS["KR"]
# (balance argument, column it reads) for every column of the weights file
BALANCES = [(True, "weight"), ("weight", "weight"), ("alt", "alt"), ("kr", "kr"),
            ("KR", "KR"), ("VC", "VC"), ("VC_SQRT", "VC_SQRT")]


def _coarse(m, sizes, res, factor):
    """The matrix at ``res * factor`` as ``cooler coarsen`` builds it: upper-triangle pixels summed
    into the coarse bin pair holding them (a coarse diagonal pixel counts each fine pair once)."""
    fine = _bins_table(sizes, res)
    first = {c: o for c, (o, _) in _layout(sizes, res * factor).items()}
    idx = np.array([first[c] + s // (res * factor) for c, s in zip(fine["chrom"], fine["start"])])
    a = np.zeros((len(fine), idx.max() + 1), np.int64)
    a[np.arange(len(fine)), idx] = 1
    u = a.T @ np.triu(m) @ a
    return np.triu(u) + np.triu(u, 1).T


M2 = _coarse(M, SIZES, RES, 2)


def write_cool(uri, m, sizes=SIZES, res=RES, columns=None, mode="w"):
    """A fixed-bin cooler at ``uri`` holding the upper triangle of ``m`` (extra bin columns from ``columns``)."""
    import cooler
    bins = _bins_table(sizes, res)
    for k, v in (columns or {}).items():
        bins[k] = v
    i, j = np.nonzero(np.triu(m))
    pixels = pd.DataFrame({"bin1_id": i, "bin2_id": j, "count": m[i, j]})
    cooler.create_cooler(str(uri), bins, pixels, ordered=True, mode=mode)
    return str(uri).split("::")[0]


def write_variable_cool(path):
    """A cooler whose bins differ in size (500 bp, then 1 kb, then 1.5 kb)."""
    import cooler
    bins = pd.DataFrame({"chrom": "chr1", "start": [0, 500, 1500], "end": [500, 1500, 3000]})
    pixels = pd.DataFrame({"bin1_id": [0, 1], "bin2_id": [1, 2], "count": [2, 3]})
    cooler.create_cooler(str(path), bins, pixels, ordered=True)
    return str(path)


@pytest.fixture(scope="module")
def files(tmp_path_factory):
    """Read-only files shared by the tests (tests that change a file write their own)."""
    d = tmp_path_factory.mktemp("contacts")
    out = {
        "cool": write_cool(d / "m.cool", M, columns={"weight": W, "alt": ALT}),
        "noweight": write_cool(d / "noweight.cool", M, columns={"alt": ALT}),
        "mcool1": write_cool(f"{d / 'one.mcool'}::resolutions/{RES}", M, columns={"weight": W}),
        "variable": write_variable_cool(d / "variable.cool"),
    }
    mc = d / "two.mcool"
    write_cool(f"{mc}::resolutions/{RES}", M, columns={"weight": W, "alt": ALT})
    write_cool(f"{mc}::resolutions/{2 * RES}", M2, res=2 * RES, mode="a")
    out["mcool"] = str(mc)
    bad = d / "not_a_cooler.cool"
    bad.write_text("chr1\t0\t100\n")
    out["bad"] = str(bad)
    return out


@pytest.fixture
def C(files):
    return Contacts.open(files["cool"])


@pytest.fixture(scope="module")
def weights_file(tmp_path_factory):
    return write_cool(tmp_path_factory.mktemp("contacts_weights") / "w.cool", M, columns=WEIGHT_COLUMNS)


@pytest.fixture
def CW(weights_file):
    """The matrix with every column of WEIGHT_COLUMNS in its bin table."""
    return Contacts.open(weights_file)


# ── brute-force oracles ─────────────────────────────────────────────────────

def block(m, chrom, lo, hi, chrom2=None, lo2=None, hi2=None):
    """Rows: local bins [lo, hi) of chrom; columns: [lo2, hi2) of chrom2 (default the same)."""
    o = BINS[chrom][0]
    if chrom2 is None:
        chrom2, lo2, hi2 = chrom, lo, hi
    o2 = BINS[chrom2][0]
    return m[o + lo:o + hi, o2 + lo2:o2 + hi2].astype(np.float64)


def balanced(m, w):
    return m * np.outer(w, w)


def factors(name):
    """Per-bin factor of a balanced pixel for a column of WEIGHT_COLUMNS: 1 / w for the divisive
    columns, w for any other; NaN on invalid bins (weight not finite or not > 0)."""
    w = WEIGHT_COLUMNS[name]
    valid = np.isfinite(w) & (w > 0)
    f = np.full(NBINS, np.nan)
    f[valid] = 1.0 / w[valid] if name in DIVISIVE else w[valid]
    return f


def expected_bf(m, chrom, w=None, *, span=None, valid=None):
    """Mean of each diagonal over pairs of valid bins (raw: any contact; balanced: finite positive weight).

    ``span`` = (first global bin, number of bins) for a matrix at another resolution; ``valid``
    overrides the valid-bin mask (to show what another rule would give)."""
    o, nb = span or BINS[chrom]
    if w is None:
        vals = m[o:o + nb, o:o + nb].astype(np.float64)
        if valid is None:
            valid = m.sum(axis=1)[o:o + nb] > 0
    else:
        ww = w[o:o + nb]
        vals = m[o:o + nb, o:o + nb] * np.outer(ww, ww)
        if valid is None:
            valid = np.isfinite(ww) & (ww > 0)
    out = np.full(nb, np.nan)
    for d in range(nb):
        s, n = 0.0, 0
        for i in range(nb - d):
            if valid[i] and valid[i + d]:
                s += vals[i, i + d]
                n += 1
        if n:
            out[d] = s / n
    return out


def obs_exp_bf(vals, exp, rows, cols):
    """vals / exp[|i - j|] for local bin ids rows x cols, NaN where the expected is 0 or NaN."""
    e = exp[np.abs(np.subtract.outer(np.asarray(rows), np.asarray(cols)))]
    with np.errstate(divide="ignore", invalid="ignore"):
        return np.where((e == 0) | np.isnan(e), np.nan, vals / e)


def gbin(chrom, start, end):
    """Global bin of a row's centre, capped at the chromosome's last bin."""
    o, nb = BINS[chrom]
    return o + min(((start + end) // 2) // RES, nb - 1)


def smooth_bf(raw, mask, sigma):
    """(G * (raw * m)) / (G * m), G truncated at int(4 sigma + 0.5) bins, zeros outside."""
    r = int(4 * sigma + 0.5)
    x = np.arange(-r, r + 1)
    g = np.exp(-x ** 2 / (2 * sigma ** 2))
    num = np.pad(raw * mask, r)
    den = np.pad(mask.astype(np.float64), r)
    n = len(raw)
    a = np.array([num[i:i + 2 * r + 1] @ g for i in range(n)])
    b = np.array([den[i:i + 2 * r + 1] @ g for i in range(n)])
    return a / b


def v4c_bf(m, vp_chrom, vp_bin, flank, reg_chrom, lo, hi, sigma):
    """Profile of viewpoint local bin vp_bin ± flank over local bins [lo, hi) of reg_chrom."""
    ov, nv = BINS[vp_chrom]
    vbins = [ov + j for j in range(vp_bin - flank, vp_bin + flank + 1) if 0 <= j < nv]
    orr = BINS[reg_chrom][0]
    rbins = np.arange(orr + lo, orr + hi)
    raw = m[np.ix_(vbins, rbins)].sum(axis=0).astype(np.float64)
    inv = np.isin(rbins, vbins)
    starts = np.arange(lo, hi) * RES
    ends = np.minimum(starts + RES, SIZES[reg_chrom])
    return starts, ends, raw, smooth_bf(raw, (~inv).astype(np.float64), sigma), inv


def v4c_balanced_bf(B, vp_chrom, vp_bin, flank, reg_chrom, lo, hi, sigma):
    """v4c_bf on a balanced matrix: raw is NaN where every contributing pixel is NaN, such bins are
    masked in the smoothing like the viewpoint bins, and smoothed is NaN where the kernel reaches no
    unmasked bin. Only cases whose columns are all NaN or all finite are used (a partly NaN sum is
    left open by the page)."""
    ov, nv = BINS[vp_chrom]
    vbins = [ov + j for j in range(vp_bin - flank, vp_bin + flank + 1) if 0 <= j < nv]
    orr = BINS[reg_chrom][0]
    rbins = np.arange(orr + lo, orr + hi)
    sub = B[np.ix_(vbins, rbins)]
    nan = np.isnan(sub)
    assert (nan.all(axis=0) | ~nan.any(axis=0)).all()
    raw = sub.sum(axis=0)
    inv = np.isin(rbins, vbins)
    keep = ~inv & ~np.isnan(raw)
    with np.errstate(invalid="ignore"):
        smoothed = smooth_bf(np.where(keep, raw, 0.0), keep.astype(np.float64), sigma)
    starts = np.arange(lo, hi) * RES
    ends = np.minimum(starts + RES, SIZES[reg_chrom])
    return starts, ends, raw, smoothed, inv


def loci(rows, extra_names=()):
    """A Loci of (chrom, start, end) rows on a Genome that may code names no row uses."""
    g = gb.Genome([*SIZES, *extra_names])
    chroms = [r[0] for r in rows]
    return gb.Loci(g.encode(chroms), [r[1] for r in rows], [r[2] for r in rows], genome=g)


def user_warnings(record):
    return [w for w in record if issubclass(w.category, UserWarning)]


# ── Contacts.open ────────────────────────────────────────────────────────────

def test_open_cool_state(files):
    """A .cool opened without resolution: one resolution, its sizes, its weight column."""
    import cooler
    C = Contacts.open(files["cool"])
    assert C.path == files["cool"]
    assert C.resolution == RES
    assert C.resolutions == [RES]
    assert list(C.chrom_sizes) == list(SIZES) and C.chrom_sizes == SIZES
    assert C.balanced is True
    assert isinstance(C.cooler, cooler.Cooler) and C.cooler.binsize == RES


def test_open_cool_with_own_bin_size_and_path_like(files):
    """2.0.1 refused a .cool given its own bin size; a path-like is a path."""
    C = Contacts.open(Path(files["cool"]), resolution=RES)
    assert C.resolution == RES and C.path == files["cool"]
    np.testing.assert_array_equal(C.matrix("chr2:0-6200"), block(M, "chr2", 0, 7))


def test_open_cool_other_resolution_names_its_one(files):
    with pytest.raises(ValueError, match="1000"):
        Contacts.open(files["cool"], resolution=2 * RES)


def test_open_mcool_resolution(files):
    """An .mcool at a held resolution reads that resolution; path drops the group."""
    C = Contacts.open(files["mcool"], resolution=2 * RES)
    assert C.path == files["mcool"]
    assert C.resolution == 2 * RES and C.cooler.binsize == 2 * RES
    assert C.resolutions == [RES, 2 * RES]
    np.testing.assert_array_equal(C.matrix("chr1:0-10500"), M2[:6, :6].astype(np.float64))
    assert C.balanced is False                                       # no weight at 2 kb


def test_open_mcool_several_resolutions_needs_one(files):
    with pytest.raises(ValueError, match=r"1000.*2000|2000.*1000"):
        Contacts.open(files["mcool"])


def test_open_mcool_missing_resolution_lists_held(files):
    with pytest.raises(ValueError, match=r"1000.*2000|2000.*1000"):
        Contacts.open(files["mcool"], resolution=5000)


def test_open_one_resolution_mcool_without_resolution(files):
    """2.0.1 raised "is multi-resolution" for an .mcool holding one resolution."""
    C = Contacts.open(files["mcool1"])
    assert C.resolution == RES and C.resolutions == [RES]
    np.testing.assert_array_equal(C.matrix("chr3:0-3000"), block(M, "chr3", 0, 3))


def test_open_uri(files):
    C = Contacts.open(f"{files['mcool']}::resolutions/{2 * RES}")
    assert C.resolution == 2 * RES and C.path == files["mcool"]
    np.testing.assert_array_equal(C.matrix("chr2:0-6200"), M2[6:10, 6:10].astype(np.float64))


def test_open_cooler_object_used_as_is(files):
    import cooler
    clr = cooler.Cooler(files["cool"])
    C = Contacts.open(clr)
    assert C.cooler is clr
    assert C.resolution == RES and C.path == files["cool"]


def test_open_not_a_cooler(files):
    with pytest.raises(ValueError, match=r"not a \.cool / \.mcool file"):
        Contacts.open(files["bad"])


def test_open_variable_bins(files):
    """Variable-size bins raise ValueError (2.0.1: NotImplementedError)."""
    with pytest.raises(ValueError):
        Contacts.open(files["variable"])


def test_open_without_weight_column(files):
    C = Contacts.open(files["noweight"])
    assert C.balanced is False


def test_resolution_is_read_only(C):
    with pytest.raises(AttributeError):
        C.resolution = 2 * RES


# ── Contacts.with_resolution ────────────────────────────────────────────────

def test_with_resolution_new_object_same_file(files):
    """Another object on the same file at the other bin size; self unchanged."""
    C = Contacts.open(files["mcool"], resolution=RES)
    C2 = C.with_resolution(2 * RES)
    assert C2 is not C
    assert C2.path == C.path and C2.resolution == 2 * RES and C2.resolutions == [RES, 2 * RES]
    np.testing.assert_array_equal(C2.matrix("chr1:0-10500"), M2[:6, :6].astype(np.float64))
    assert C.resolution == RES
    np.testing.assert_array_equal(C.matrix("chr1:0-10500"), block(M, "chr1", 0, 11))


def test_with_resolution_own_expected_cache(files):
    """The new object's expected is computed at its own bin size, not taken from self's cache."""
    C = Contacts.open(files["mcool"], resolution=RES)
    e1 = C.expected("chr1")
    C2 = C.with_resolution(2 * RES)
    e2 = C2.expected("chr1")
    np.testing.assert_allclose(e2, expected_bf(M2, "chr1", span=(0, 6)), rtol=1e-12, equal_nan=True)
    assert len(e1) == 11 and C.expected("chr1") is e1


def test_with_resolution_same_on_cool(C):
    C3 = C.with_resolution(RES)
    assert C3 is not C and C3.resolution == RES and C3.path == C.path
    e = C.expected("chr1")
    e3 = C3.expected("chr1")
    assert e3 is not e
    np.testing.assert_array_equal(e3, e)


def test_with_resolution_unknown(files, C):
    with pytest.raises(ValueError, match="1000"):
        C.with_resolution(2 * RES)
    with pytest.raises(ValueError, match=r"1000.*2000|2000.*1000"):
        Contacts.open(files["mcool"], resolution=RES).with_resolution(5000)


# ── Contacts.matrix ─────────────────────────────────────────────────────────

def test_matrix_raw_square(C):
    """Bins overlapping the region, symmetric, 0 where no pixel; a new writable float64 array."""
    got = C.matrix("chr1:1500-4200")
    assert got.dtype == np.float64 and got.flags.writeable
    np.testing.assert_array_equal(got, block(M, "chr1", 1, 5))
    np.testing.assert_array_equal(C.matrix("chr1:0-10500"), block(M, "chr1", 0, 11))   # short last bin


def test_matrix_half_open_region_and_locus(C):
    """[1000, 3000) covers bins 1 and 2 only; a Locus reads the same."""
    want = block(M, "chr1", 1, 3)
    np.testing.assert_array_equal(C.matrix("chr1:1000-3000"), want)
    np.testing.assert_array_equal(C.matrix(gb.Locus("chr1", 1000, 3000)), want)


def test_matrix_rectangle_cis_and_trans(C):
    np.testing.assert_array_equal(C.matrix("chr1:0-4000", "chr1:6000-9000"),
                                  block(M, "chr1", 0, 4, "chr1", 6, 9))
    got = C.matrix("chr1:2000-5000", "chr2:0-6200")
    assert got.shape == (3, 7)
    np.testing.assert_array_equal(got, block(M, "chr1", 2, 5, "chr2", 0, 7))


def test_matrix_balanced_weight(C):
    """count * w_i * w_j; NaN rows and columns on bins whose weight is NaN (bins 3 and 8)."""
    B = balanced(M, W)
    got = C.matrix("chr1:0-10500", balance=True)
    np.testing.assert_allclose(got, block(B, "chr1", 0, 11), rtol=1e-12, equal_nan=True)
    assert np.isnan(got[3]).all() and np.isnan(got[:, 8]).all()
    np.testing.assert_allclose(C.matrix("chr1:0-4000", "chr2:0-6200", balance=True),
                               block(B, "chr1", 0, 4, "chr2", 0, 7), rtol=1e-12, equal_nan=True)


def test_matrix_balanced_named_column(C):
    np.testing.assert_allclose(C.matrix("chr1:0-10500", balance="alt"),
                               block(balanced(M, ALT), "chr1", 0, 11), rtol=1e-12, equal_nan=True)


def test_matrix_obs_exp_raw(C):
    """Each pixel over the chromosome's expected at |i - j| in chromosome bins, cis rectangles included."""
    for chrom in SIZES:
        nb = BINS[chrom][1]
        e = expected_bf(M, chrom)
        got = C.matrix(f"{chrom}:0-{SIZES[chrom]}", obs_exp=True)
        np.testing.assert_allclose(got, obs_exp_bf(block(M, chrom, 0, nb), e, range(nb), range(nb)),
                                   rtol=1e-12, equal_nan=True)
    e1 = expected_bf(M, "chr1")
    got = C.matrix("chr1:1000-4000", "chr1:6000-10500", obs_exp=True)
    np.testing.assert_allclose(got, obs_exp_bf(block(M, "chr1", 1, 4, "chr1", 6, 11), e1, range(1, 4), range(6, 11)),
                               rtol=1e-12, equal_nan=True)


def test_matrix_obs_exp_nan_where_expected_zero_or_nan(C):
    assert expected_bf(M, "chr3")[2] == 0                            # the fixture's empty diagonal
    assert np.isnan(expected_bf(M, "chr2")[6])                       # no pair of valid bins at d = 6
    assert np.isnan(C.matrix("chr3:0-3000", obs_exp=True)[0, 2])
    assert np.isnan(C.matrix("chr2:0-6200", obs_exp=True)[0, 6])


def test_matrix_obs_exp_balanced(C):
    e = expected_bf(M, "chr1", W)
    got = C.matrix("chr1:0-10500", balance=True, obs_exp=True)
    np.testing.assert_allclose(got, obs_exp_bf(block(balanced(M, W), "chr1", 0, 11), e, range(11), range(11)),
                               rtol=1e-12, equal_nan=True)


def test_matrix_obs_exp_trans_raises_naming_both(C):
    with pytest.raises(ValueError, match=r"chr1.*chr2|chr2.*chr1"):
        C.matrix("chr1:0-4000", "chr2:0-4000", obs_exp=True)


def test_matrix_region_errors(C):
    with pytest.raises(ValueError):
        C.matrix("chr9:0-1000")                                      # chromosome the file lacks
    with pytest.raises(ValueError):
        C.matrix("chr1:0-11000")                                     # end past the chromosome
    with pytest.raises(ValueError, match="rename_chroms"):
        C.matrix("1:0-1000")                                         # other naming style


def test_matrix_missing_balance_column(files):
    C = Contacts.open(files["noweight"])
    with pytest.raises(ValueError, match="weight") as e:
        C.matrix("chr1:0-3000", balance=True)
    assert "cooler balance" in str(e.value)
    with pytest.raises(ValueError, match="ICE"):
        C.matrix("chr1:0-3000", balance="ICE")
    np.testing.assert_allclose(C.matrix("chr1:0-3000", balance="alt"),
                               block(balanced(M, ALT), "chr1", 0, 3), rtol=1e-12, equal_nan=True)


def test_matrix_divisive_and_multiplicative_columns(CW):
    """KR, VC and VC_SQRT divide (count / (w_i * w_j), as cooler reads them); weight and every other
    name, kr included, multiply. Cis squares and a trans rectangle."""
    assert not np.allclose(balanced(M, factors("KR")), balanced(M, factors("kr")), equal_nan=True)
    for bal, name in BALANCES:
        B = balanced(M, factors(name))
        for chrom in ("chr1", "chr2"):
            nb = BINS[chrom][1]
            np.testing.assert_allclose(CW.matrix(f"{chrom}:0-{SIZES[chrom]}", balance=bal),
                                       block(B, chrom, 0, nb), rtol=1e-12, equal_nan=True, err_msg=repr(bal))
        np.testing.assert_allclose(CW.matrix("chr1:0-10500", "chr2:0-6200", balance=bal),
                                   block(B, "chr1", 0, 11, "chr2", 0, 7), rtol=1e-12, equal_nan=True,
                                   err_msg=repr(bal))


def test_matrix_zero_weight_is_invalid(CW):
    """A weight of 0 makes the bin invalid like NaN: NaN row and column, not 0 (multiplicative) or
    inf (divisive); every pixel between two valid bins stays finite."""
    for bal, chrom, k in (("alt", "chr2", 4), ("kr", "chr1", 9), ("KR", "chr1", 9),
                          ("VC", "chr1", 1), ("VC_SQRT", "chr2", 3)):
        o, nb = BINS[chrom]
        assert WEIGHT_COLUMNS[bal][o + k] == 0
        got = CW.matrix(f"{chrom}:0-{SIZES[chrom]}", balance=bal)
        assert np.isnan(got[k]).all() and np.isnan(got[:, k]).all(), bal
        valid = np.isfinite(factors(bal)[o:o + nb])
        assert np.isfinite(got[np.ix_(valid, valid)]).all(), bal


# ── Contacts.expected ───────────────────────────────────────────────────────

def test_expected_raw(C):
    """Mean per diagonal over pairs of valid bins, missing pixels 0, NaN where no pair."""
    for chrom in SIZES:
        got = C.expected(chrom)
        assert got.dtype == np.float64 and len(got) == BINS[chrom][1]
        np.testing.assert_allclose(got, expected_bf(M, chrom), rtol=1e-12, equal_nan=True)


def test_expected_raw_valid_bins_count_trans_contacts(C):
    """chr2 bin 2 has only trans contacts: still valid, its zero cis pairs count in n_d."""
    o, nb = BINS["chr2"]
    right = expected_bf(M, "chr2")
    cis_rule = expected_bf(M, "chr2", valid=M[o:o + nb, o:o + nb].sum(axis=1) > 0)
    assert right[1] != pytest.approx(cis_rule[1])                     # the fixture tells the rules apart
    np.testing.assert_allclose(C.expected("chr2"), right, rtol=1e-12, equal_nan=True)


def test_expected_balanced(C):
    """Balanced: valid bins have a finite positive weight (alt is 0 on chr2 bin 4)."""
    for chrom in SIZES:
        np.testing.assert_allclose(C.expected(chrom, balance=True), expected_bf(M, chrom, W),
                                   rtol=1e-12, equal_nan=True)
        np.testing.assert_allclose(C.expected(chrom, balance="alt"), expected_bf(M, chrom, ALT),
                                   rtol=1e-12, equal_nan=True)


def test_expected_cached_read_only_per_balance(C):
    e = C.expected("chr1")
    assert C.expected("chr1") is e
    assert not e.flags.writeable
    with pytest.raises(ValueError):
        e[0] = 1.0
    eb = C.expected("chr1", balance=True)
    assert eb is not e and C.expected("chr1", balance=True) is eb
    np.testing.assert_allclose(eb, expected_bf(M, "chr1", W), rtol=1e-12, equal_nan=True)
    np.testing.assert_allclose(C.expected("chr1"), expected_bf(M, "chr1"), rtol=1e-12, equal_nan=True)


def test_expected_cache_never_invalidated(tmp_path):
    """Once read, the expected stays what it was even if the file changes underneath."""
    import h5py
    path = write_cool(tmp_path / "m.cool", M, columns={"weight": W})
    C = Contacts.open(path)
    before = C.expected("chr1").copy()
    with h5py.File(path, "r+") as f:
        f["pixels/count"][:] = f["pixels/count"][:] * 2
    np.testing.assert_allclose(Contacts.open(path).expected("chr1"), 2 * before, equal_nan=True)
    np.testing.assert_array_equal(C.expected("chr1"), before)


def test_expected_errors(C, files):
    with pytest.raises(ValueError):
        C.expected("chr9")
    with pytest.raises(ValueError, match="rename_chroms"):
        C.expected("1")
    with pytest.raises(ValueError, match="ICE"):
        C.expected("chr1", balance="ICE")
    with pytest.raises(ValueError, match="weight"):
        Contacts.open(files["noweight"]).expected("chr1", balance=True)


def test_expected_divisive_and_multiplicative_columns(CW):
    """Mean per diagonal of count / (w_i * w_j) for KR, VC, VC_SQRT and of count * w_i * w_j for the
    others, over pairs of bins whose weight is finite and > 0 (a 0 weight is left out, divisive or not)."""
    for bal, name in BALANCES:
        for chrom in SIZES:
            np.testing.assert_allclose(CW.expected(chrom, balance=bal), expected_bf(M, chrom, factors(name)),
                                       rtol=1e-12, equal_nan=True, err_msg=f"{bal!r} {chrom}")


# ── Contacts.lookup ─────────────────────────────────────────────────────────

ROWS_A = [("chr1", 900, 1300),       # centre 1100: bin 1 (its start is in bin 0)
          ("chr1", 999, 1002),       # centre 1000: bin 1
          ("chr1", 998, 1001),       # centre 999: bin 0
          ("chr1", 10_800, 12_000),  # centre past the end: last bin
          ("chr2", 4_100, 4_300),
          ("chr1", 5_100, 5_200)]
ROWS_B = [("chr1", 7_000, 7_100),
          ("chr2", 2_500, 2_600),    # trans
          ("chr1", 11_000, 11_200),  # entirely past the end: last bin
          ("chr3", 0, 3_000),        # centre 1500: bin 1
          ("chr2", 4_500, 4_900),    # same bin as its a row: self-contact
          ("chr1", 9_990, 10_020)]   # centre 10005: bin 10


def test_lookup_aligned_rows_raw(C):
    """pairs=None: row i with row i; bin of the centre, capped; cis, trans, self-contact."""
    a, b = loci(ROWS_A), loci(ROWS_B)
    got = C.lookup(a, b)
    want = [M[gbin(*ra), gbin(*rb)] for ra, rb in zip(ROWS_A, ROWS_B)]
    assert got.dtype == np.float64 and got.flags.writeable
    np.testing.assert_array_equal(got, want)
    assert gbin(*ROWS_A[0]) == 1 and gbin(*ROWS_A[2]) == 0 and gbin(*ROWS_A[3]) == 10


def test_lookup_pairs(C):
    """Entry k is a row ia[k] with b row ib[k]; rows repeat through the index arrays, b may be a."""
    a = loci(ROWS_A)
    ia = np.array([0, 0, 3, 5, 4, 2])
    ib = np.array([1, 5, 3, 0, 4, 4])
    got = C.lookup(a, a, pairs=(ia, ib))
    want = [M[gbin(*ROWS_A[i]), gbin(*ROWS_A[j])] for i, j in zip(ia, ib)]
    np.testing.assert_array_equal(got, want)
    assert got[4] == M[gbin(*ROWS_A[4]), gbin(*ROWS_A[4])]           # one row with itself


def test_lookup_zero_where_no_pixel(C):
    """Raw: an absent pixel is 0 (chr3 bins 0 and 2, and the empty chr1 bin 3)."""
    a = loci([("chr3", 0, 100), ("chr1", 3_100, 3_200)])
    b = loci([("chr3", 2_000, 2_100), ("chr2", 0, 100)])
    np.testing.assert_array_equal(C.lookup(a, b), [0.0, 0.0])


def test_lookup_balanced(C):
    """count * w_i * w_j; NaN where either bin's weight is NaN (last pair: chr1 bin 8)."""
    ra = ROWS_A + [("chr1", 8_100, 8_200)]
    rb = ROWS_B + [("chr1", 0, 100)]
    got = C.lookup(loci(ra), loci(rb), balance=True)
    B = balanced(M, W)
    np.testing.assert_allclose(got, [B[gbin(*x), gbin(*y)] for x, y in zip(ra, rb)], rtol=1e-12, equal_nan=True)
    assert np.isnan(got[-1])
    keep = [k for k, (x, y) in enumerate(zip(ra, rb)) if ZERO_ALT not in (gbin(*x), gbin(*y))]
    gotk = C.lookup(loci(ra), loci(rb), pairs=(np.array(keep), np.array(keep)), balance="alt")
    BK = balanced(M, ALT)
    np.testing.assert_allclose(gotk, [BK[gbin(*ra[k]), gbin(*rb[k])] for k in keep], rtol=1e-12, equal_nan=True)


def test_lookup_rows_on_missing_chromosomes(C):
    """Under one style, rows on chromosomes the file lacks give NaN and one UserWarning with the count."""
    a = loci([("chr1", 0, 100), ("chr9", 0, 100), ("chr9", 500, 600), ("chr2", 0, 100)], extra_names=["chr9"])
    b = loci([("chr1", 4_000, 4_100), ("chr1", 0, 100), ("chr2", 0, 100), ("chr3", 0, 100)])
    with warnings.catch_warnings(record=True) as rec:
        warnings.simplefilter("always")
        got = C.lookup(a, b)
    uw = user_warnings(rec)
    assert len(uw) == 1
    assert "2" in str(uw[0].message)
    assert np.isnan(got[1]) and np.isnan(got[2])
    np.testing.assert_array_equal(got[[0, 3]], [M[gbin("chr1", 0, 100), gbin("chr1", 4_000, 4_100)],
                                                M[gbin("chr2", 0, 100), gbin("chr3", 0, 100)]])


def test_lookup_no_warning_for_unused_genome_names(C):
    """Only rows count: a Genome that codes a name no row uses says nothing."""
    a = loci([("chr1", 0, 100)], extra_names=["chr9"])
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        got = C.lookup(a, a)
    np.testing.assert_array_equal(got, [M[0, 0]])


def test_lookup_naming_style(C):
    g = gb.Genome(["1", "2"])
    a = gb.Loci(g.encode(["1"]), [0], [100], genome=g)
    with pytest.raises(ValueError, match="rename_chroms"):
        C.lookup(a, a)


def test_lookup_errors(C):
    a, b = loci(ROWS_A), loci(ROWS_B[:3])
    with pytest.raises(ValueError):
        C.lookup(a, b)                                               # pairs=None, lengths differ
    with pytest.raises(ValueError):
        C.lookup(a, b, pairs=(np.array([0, 1]), np.array([0])))       # ia, ib lengths differ
    with pytest.raises(ValueError):
        C.lookup(a, b, pairs=(np.array([0, 6]), np.array([0, 1])))    # a row index past len(a)
    with pytest.raises(ValueError):
        C.lookup(a, b, pairs=(np.array([0]), np.array([3])))          # b row index past len(b)
    with pytest.raises(TypeError):
        C.lookup(ROWS_A, b, pairs=(np.array([0]), np.array([0])))     # not a Loci


def test_lookup_negative_row_raises(C):
    """Row numbers are 0 .. n - 1: a negative one is out of range, not counted from the end."""
    a, b = loci(ROWS_A), loci(ROWS_B)
    with pytest.raises(ValueError):
        C.lookup(a, b, pairs=(np.array([0, -1]), np.array([0, 1])))
    with pytest.raises(ValueError):
        C.lookup(a, b, pairs=(np.array([0]), np.array([-len(b)])))


def _lookup_warning(C, *args, **kwargs):
    """(message of the one UserWarning, result) of one lookup call."""
    with warnings.catch_warnings(record=True) as rec:
        warnings.simplefilter("always")
        got = C.lookup(*args, **kwargs)
    uw = user_warnings(rec)
    assert len(uw) == 1
    return str(uw[0].message), got


def test_lookup_warning_counts_rows_of_each_table_once(C):
    """The count is every row of the tables given on a chromosome the file lacks, whether pairs uses
    it or not; a and b the same object count once, two equal objects twice."""
    extra = ["chr8", "chr9"]
    rows = [("chr1", 0, 100), ("chr9", 0, 100), ("chr2", 0, 100), ("chr8", 500, 600), ("chr3", 0, 100)]
    a = loci(rows, extra)
    b = loci([("chr1", 4_000, 4_100), ("chr9", 10, 20), ("chr3", 0, 100)], extra)
    msg, got = _lookup_warning(C, a, b, pairs=(np.array([0, 2]), np.array([0, 2])))
    assert re.search(r"\b3\b", msg), msg                              # 2 rows of a, 1 of b, none paired
    np.testing.assert_array_equal(got, [M[gbin("chr1", 0, 100), gbin("chr1", 4_000, 4_100)],
                                        M[gbin("chr2", 0, 100), gbin("chr3", 0, 100)]])
    msg, _ = _lookup_warning(C, a, a, pairs=(np.array([0, 2]), np.array([2, 4])))
    assert re.search(r"\b2\b", msg) and not re.search(r"\b4\b", msg), msg
    msg, _ = _lookup_warning(C, a, loci(rows, extra), pairs=(np.array([0, 2]), np.array([2, 4])))
    assert re.search(r"\b4\b", msg), msg


LOOKUP_A = ROWS_A + [("chr1", 9_100, 9_200), ("chr2", 3_400, 3_500), ("chr1", 4_000, 4_100)]
LOOKUP_B = ROWS_B + [("chr1", 5_000, 5_100), ("chr1", 6_000, 6_100), ("chr2", 4_200, 4_300)]


def test_lookup_divisive_and_multiplicative_columns(CW):
    """Pixel values as matrix reads them per column; NaN where either bin's weight is 0 or NaN
    (chr1 bin 1: VC 0; chr1 bin 9: KR and kr 0; chr2 bin 3: VC_SQRT 0; chr2 bin 4: alt 0)."""
    a, b = loci(LOOKUP_A), loci(LOOKUP_B)
    for bal, name in BALANCES:
        B = balanced(M, factors(name))
        want = [B[gbin(*x), gbin(*y)] for x, y in zip(LOOKUP_A, LOOKUP_B)]
        np.testing.assert_allclose(CW.lookup(a, b, balance=bal), want, rtol=1e-12, equal_nan=True,
                                   err_msg=repr(bal))
    hits = {gbin(*r) for r in LOOKUP_A + LOOKUP_B}
    assert set(ZERO_W.values()) | {ZERO_ALT} <= hits                  # every 0 weight is met


# ── Contacts.virtual4c ──────────────────────────────────────────────────────

V4C_COLUMNS = ["start", "end", "raw", "smoothed", "in_viewpoint"]


def check_v4c(df, want):
    starts, ends, raw, smoothed, inv = want
    assert isinstance(df, pd.DataFrame) and list(df.columns) == V4C_COLUMNS
    np.testing.assert_array_equal(df["start"].to_numpy(), starts)
    np.testing.assert_array_equal(df["end"].to_numpy(), ends)
    np.testing.assert_allclose(df["raw"].to_numpy(dtype=float), raw, rtol=1e-12)
    np.testing.assert_allclose(df["smoothed"].to_numpy(dtype=float), smoothed, rtol=1e-12)
    np.testing.assert_array_equal(df["in_viewpoint"].to_numpy(dtype=bool), inv)


def test_virtual4c_cis_inside_region(C):
    """Viewpoint centre 4300 (bin 4, its start is in bin 3), ± 1 bin, region bins 2..7 only."""
    df = C.virtual4c("chr1:3900-4700", "chr1:2500-7300")
    check_v4c(df, v4c_bf(M, "chr1", 4, 1, "chr1", 2, 8, 1.5))
    assert df["in_viewpoint"].tolist() == [False, True, True, True, False, False]


def test_virtual4c_flank_and_sigma(C):
    df = C.virtual4c(gb.Locus("chr1", 7000, 7999), "chr1:0-10500", flank_bins=0, smooth=1.0)
    check_v4c(df, v4c_bf(M, "chr1", 7, 0, "chr1", 0, 11, 1.0))


def test_virtual4c_viewpoint_at_chromosome_end(C):
    """Viewpoint bin 10 is the last: the bin past the end is dropped from the sum; last bin ends at 10500."""
    df = C.virtual4c("chr1:10100-10400", "chr1:5000-10500")
    want = v4c_bf(M, "chr1", 10, 1, "chr1", 5, 11, 1.5)
    np.testing.assert_allclose(want[2], M[[9, 10]][:, 5:11].sum(axis=0))
    check_v4c(df, want)


def test_virtual4c_trans(C):
    """A viewpoint on another chromosome: every in_viewpoint False, plain normalised smoothing."""
    df = C.virtual4c("chr2:3000-3100", "chr1:0-10500")
    want = v4c_bf(M, "chr2", 3, 1, "chr1", 0, 11, 1.5)
    assert not want[4].any()
    check_v4c(df, want)


def test_virtual4c_balanced(C):
    """Balanced profile on bins whose weights are all valid (chr1 bins 4..7)."""
    df = C.virtual4c("chr1:5000-6000", "chr1:4000-8000", balance=True)
    check_v4c(df, v4c_bf(balanced(M, W), "chr1", 5, 1, "chr1", 4, 8, 1.5))


def test_virtual4c_errors(C):
    with pytest.raises(ValueError, match="rename_chroms"):
        C.virtual4c("1:3900-4700", "1:0-10000")
    with pytest.raises(ValueError):
        C.virtual4c("chr9:0-1000", "chr1:0-10000")
    with pytest.raises(ValueError):
        C.virtual4c("chr1:3900-4700", "chr1:0-20000")


def test_virtual4c_divisive_and_multiplicative_columns(CW):
    """raw sums balanced pixels per column (divisive for KR, VC, VC_SQRT); bins with a 0 or NaN weight
    are NaN in raw and masked in the smoothing. Viewpoint chr1 bins 4..6 are valid in every column."""
    for bal, name in BALANCES:
        B = balanced(M, factors(name))
        check_v4c(CW.virtual4c("chr1:5000-6000", "chr1:0-10500", balance=bal),
                  v4c_balanced_bf(B, "chr1", 5, 1, "chr1", 0, 11, 1.5))
        check_v4c(CW.virtual4c("chr1:5000-6000", "chr2:0-6200", balance=bal),
                  v4c_balanced_bf(B, "chr1", 5, 1, "chr2", 0, 7, 1.5))


def test_virtual4c_nan_bins_masked_and_smoothed_nan_out_of_reach(C):
    """Under weight, chr1 bins 3 and 8 are NaN in raw and masked. With smooth=0.3 the kernel reaches one
    bin each side, so bins 4 and 5 (reach all masked) are NaN in smoothed."""
    df = C.virtual4c("chr1:5000-6000", "chr1:1000-10000", balance=True, smooth=0.3)
    check_v4c(df, v4c_balanced_bf(balanced(M, W), "chr1", 5, 1, "chr1", 1, 10, 0.3))
    raw, sm = df["raw"].to_numpy(dtype=float), df["smoothed"].to_numpy(dtype=float)   # local bins 1..9
    assert np.isnan(raw[[2, 7]]).all() and np.isfinite(raw[[0, 1, 3, 4, 5, 6, 8]]).all()
    assert np.isnan(sm[[3, 4]]).all()
    assert sm[2] == pytest.approx(raw[1])                             # bin 3: only bin 2 in reach
    assert sm[5] == pytest.approx(raw[6])                             # bin 6: only bin 7 in reach
    assert sm[7] == pytest.approx((raw[6] + raw[8]) / 2)              # bin 8: bins 7 and 9, equal weight


def test_virtual4c_invalid_viewpoint_all_nan(C):
    """Viewpoint chr1 bin 8 (weight NaN), no flank: every pixel is on an invalid bin, so raw and
    smoothed are NaN throughout; raw counts there are finite."""
    df = C.virtual4c("chr1:8000-9000", "chr1:5000-10500", flank_bins=0, balance=True)
    assert list(df.columns) == V4C_COLUMNS and len(df) == 6
    assert np.isnan(df["raw"].to_numpy(dtype=float)).all()
    assert np.isnan(df["smoothed"].to_numpy(dtype=float)).all()
    assert df["in_viewpoint"].tolist() == [False, False, False, True, False, False]
    assert M[NAN_WEIGHT].sum() > 0


# ── Contacts.decay ──────────────────────────────────────────────────────────

def decay_bf(m, chroms, w=None, layout=BINS, res=RES):
    """(chrom, distance, mean) by brute force: chromosomes in the given order, diagonals ascending."""
    chrom = [c for c in chroms for _ in range(layout[c][1])]
    distance = np.concatenate([np.arange(layout[c][1]) * res for c in chroms])
    mean = np.concatenate([expected_bf(m, c, w, span=layout[c]) for c in chroms])
    return chrom, distance, mean


def check_decay(df, want):
    """The frame row by row, in order."""
    chrom, distance, mean = want
    assert isinstance(df, pd.DataFrame) and list(df.columns) == ["chrom", "distance", "mean"]
    assert df["chrom"].tolist() == chrom
    np.testing.assert_array_equal(df["distance"].to_numpy(), distance)
    np.testing.assert_allclose(df["mean"].to_numpy(dtype=float), mean, rtol=1e-12, equal_nan=True)


def test_decay_every_chromosome(C):
    """One row per chromosome and diagonal, chromosomes in file order, diagonals ascending:
    distance d * resolution, mean the expected."""
    df = C.decay()
    assert len(df) == NBINS
    check_decay(df, decay_bf(M, list(SIZES)))


def test_decay_chroms_and_balance(C):
    """Rows follow the order of chroms."""
    check_decay(C.decay(chroms=["chr2"], balance="alt"), decay_bf(M, ["chr2"], ALT))
    check_decay(C.decay(chroms=["chr3", "chr1"], balance=True), decay_bf(M, ["chr3", "chr1"], W))


def test_decay_rows_in_file_order(tmp_path):
    """A file whose chromosomes are neither in name nor in natural order: rows follow the file."""
    import cooler
    sizes = {"chr2": 3_000, "chr10": 2_000, "chr1": 2_500}
    layout = _layout(sizes, RES)
    n = sum(nb for _, nb in layout.values())
    u = np.random.default_rng(3).integers(1, 6, (n, n))
    m = np.triu(u) + np.triu(u, 1).T
    path = write_cool(tmp_path / "order.cool", m, sizes=sizes)
    assert cooler.Cooler(path).chromnames == list(sizes)
    check_decay(Contacts.open(path).decay(), decay_bf(m, list(sizes), layout=layout))


def test_decay_divisive_and_multiplicative_columns(CW):
    for bal, name in BALANCES:
        check_decay(CW.decay(balance=bal), decay_bf(M, list(SIZES), factors(name)))


def test_decay_mean_is_a_copy(C):
    """The frame's mean column is the caller's: writable, sharing no memory with the read-only cache."""
    df = C.decay(chroms=["chr1"])
    e = C.expected("chr1")
    m = df["mean"].to_numpy(copy=False)
    assert not np.shares_memory(m, e)
    df.loc[:, "mean"] = -1.0
    np.testing.assert_allclose(C.expected("chr1"), expected_bf(M, "chr1"), rtol=1e-12, equal_nan=True)


def test_decay_fills_expected_cache(tmp_path):
    """decay reads every chromosome into the cache: later changes to the file are not seen."""
    import h5py
    path = write_cool(tmp_path / "m.cool", M)
    C = Contacts.open(path)
    C.decay()
    with h5py.File(path, "r+") as f:
        f["pixels/count"][:] = f["pixels/count"][:] * 3
    for chrom in SIZES:
        np.testing.assert_allclose(C.expected(chrom), expected_bf(M, chrom), rtol=1e-12, equal_nan=True)


def test_decay_progress(files):
    """A callable gets (1, n) .. (n, n) in order, n the number of chromosomes read."""
    calls = []
    Contacts.open(files["cool"]).decay(progress=lambda done, total: calls.append((done, total)))
    assert calls == [(1, 3), (2, 3), (3, 3)]
    calls = []
    Contacts.open(files["cool"]).decay(chroms=["chr3", "chr1"], progress=lambda d, t: calls.append((d, t)))
    assert calls == [(1, 2), (2, 2)]


def test_decay_progress_false_and_none_silent(files, capsys):
    for progress in (False, None):
        df = Contacts.open(files["cool"]).decay(progress=progress)
        check_decay(df, decay_bf(M, list(SIZES)))
        out = capsys.readouterr()
        assert out.out == "" and out.err == "", progress


def test_decay_errors(C, files):
    with pytest.raises(ValueError):
        C.decay(chroms=["chr1", "chr9"])
    with pytest.raises(ValueError, match="rename_chroms"):
        C.decay(chroms=["1"])
    with pytest.raises(ValueError, match="ICE"):
        C.decay(balance="ICE")
    with pytest.raises(ValueError, match="weight"):
        Contacts.open(files["noweight"]).decay(balance=True)

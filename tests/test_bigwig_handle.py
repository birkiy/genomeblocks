"""PyBigToolsHandle and open_bigwig (reference/06-backend-objects.md, `## PyBigToolsHandle`).

Expected values come from the records the session fixtures write (tests/conftest.py,
`data_dir`): `signal.bw` holds 199 records `[s, s + 50)` on chr1 for s = 0, 100, …, 19 800,
values `default_rng(0).uniform(1, 10, 199)`, nothing on chr2; `signal2.bw` holds the next 199
draws on chr1 the same way plus `[s, s + 20) = 2.0` on chr2 for s = 0, 100, …, 7 800. A bigWig
stores float32 values, so the oracle rounds them once to float32. Every statistic is checked
against a brute-force reduction of the per-base vector built here.
"""
from __future__ import annotations

import sys
import warnings
from pathlib import Path

import numpy as np
import pybigtools
import pytest

from genomeblocks.backends.bigwig import PyBigToolsHandle, open_bigwig

SIZES = {"chr1": 20_000, "chr2": 8_000}
STARTS = np.arange(0, 19_900, 100)


def _fixture_values():
    """The record values of signal.bw and signal2.bw, as stored (float32)."""
    rng = np.random.default_rng(0)
    v1 = rng.uniform(1, 10, 199).astype(np.float32).astype(np.float64)
    v2 = rng.uniform(1, 10, 199).astype(np.float32).astype(np.float64)
    return v1, v2


V1, V2 = _fixture_values()


def _dense():
    """Per-base values (NaN where no record) of each fixture file: {file: {chrom: array}}."""
    bw1 = np.full(SIZES["chr1"], np.nan)
    bw2 = np.full(SIZES["chr1"], np.nan)
    for i, s in enumerate(STARTS):
        bw1[s:s + 50] = V1[i]
        bw2[s:s + 50] = V2[i]
    chr2 = np.full(SIZES["chr2"], np.nan)
    for s in range(0, 7_900, 100):
        chr2[s:s + 20] = 2.0
    return {"bw": {"chr1": bw1}, "bw2": {"chr1": bw2, "chr2": chr2}}


DENSE = _dense()


def _per_base(which, chrom, start, end):
    """Brute-force per-base values of [start, end): NaN off the chromosome or without data."""
    out = np.full(max(end - start, 0), np.nan)
    dense = DENSE[which].get(chrom)
    if dense is not None:
        lo, hi = max(start, 0), min(end, len(dense))
        if hi > lo:
            out[lo - start:hi - start] = dense[lo:hi]
    return out


def _oracle(which, chrom, start, end, n_bins, stat, missing):
    return _reduce_bins(_per_base(which, chrom, start, end), n_bins, stat, missing)


def _reduce_bins(x, n_bins, stat, missing):
    """Bin b of the per-base vector x (n bases) = x[floor(n*b/n_bins) : floor(n*(b+1)/n_bins)];
    a bin without data is `missing`."""
    n = len(x)
    out = np.empty(n_bins)
    for b in range(n_bins):
        seg = x[(n * b) // n_bins:(n * (b + 1)) // n_bins]
        ok = ~np.isnan(seg)
        if not ok.any():
            out[b] = missing
        elif stat == "mean":
            out[b] = seg[ok].mean()
        elif stat == "min":
            out[b] = seg[ok].min()
        elif stat == "max":
            out[b] = seg[ok].max()
        elif stat == "sum":
            out[b] = seg[ok].sum()
        elif stat == "std":
            out[b] = seg[ok].std(ddof=0)
        else:  # coverage / cov
            out[b] = ok.sum() / len(seg)
    return out


@pytest.fixture
def paths(bw_path, bw2_path):
    return {"bw": bw_path, "bw2": bw2_path}


# ── open_bigwig / __init__ ────────────────────────────────────────────────────

@pytest.mark.parametrize("as_path", [str, Path])
def test_open_bigwig_path_gives_owning_handle(bw_path, as_path):
    """A str or PathLike path opens a new handle that owns (and so closes) the file."""
    h = open_bigwig(as_path(bw_path))
    assert type(h) is PyBigToolsHandle
    np.testing.assert_allclose(h.values("chr1", 0, 3), [V1[0]] * 3, rtol=1e-12)
    h.close()
    with pytest.raises(pybigtools.BBIFileClosed):
        h.values("chr1", 0, 3)


def test_open_bigwig_returns_handle_unchanged(bw_path):
    h = PyBigToolsHandle(bw_path)
    try:
        assert open_bigwig(h) is h
    finally:
        h.close()


@pytest.mark.parametrize("make", [open_bigwig, PyBigToolsHandle])
def test_reader_is_wrapped_and_not_owned(bw_path, make):
    """An open pybigtools reader is wrapped; close() on the handle leaves the reader open."""
    reader = pybigtools.open(bw_path, "r")
    try:
        h = make(reader)
        assert type(h) is PyBigToolsHandle
        h.close()
        np.testing.assert_allclose(reader.values("chr1", 100, 102, fillna=np.nan), [V1[1]] * 2, rtol=1e-6)
        np.testing.assert_allclose(h.values("chr1", 100, 102), [V1[1]] * 2, rtol=1e-12)
    finally:
        reader.close()


class _DuckHandle:
    """Has `stats_array` but is no handle: 2.0.1 returned such objects unchanged."""

    def stats_array(self, *args, **kwargs):
        return np.zeros(1)


@pytest.mark.parametrize("src", [None, 42, 3.5, ["signal.bw"], {"path": "signal.bw"}, _DuckHandle()],
                         ids=["none", "int", "float", "list", "dict", "duck-stats_array"])
def test_open_bigwig_rejects_other_types(src):
    with pytest.raises(TypeError):
        open_bigwig(src)


def test_no_public_attributes_and_not_a_context_manager(bw_path):
    h = PyBigToolsHandle(bw_path)
    try:
        with pytest.raises(AttributeError):
            h.anything = 1
        assert not hasattr(h, "__dict__")
        assert not hasattr(h, "__enter__") and not hasattr(h, "__exit__")
    finally:
        h.close()


# ── chroms ────────────────────────────────────────────────────────────────────

def test_chroms_sizes_and_cached_object(bw2_path):
    h = PyBigToolsHandle(bw2_path)
    try:
        c = h.chroms()
        assert c == SIZES
        assert h.chroms() is c
    finally:
        h.close()


def test_chroms_matches_the_file_header(bw_path):
    """signal.bw has records on chr1 only; the handle lists what the reader lists."""
    reader = pybigtools.open(bw_path, "r")
    expected = dict(reader.chroms())
    reader.close()
    h = PyBigToolsHandle(bw_path)
    try:
        assert h.chroms() == expected
        assert h.chroms()["chr1"] == SIZES["chr1"]
    finally:
        h.close()


def test_chroms_edit_changes_clipping(bw_path):
    """The cached dict is the handle's bounds: shrinking chr1 to 100 bp makes bases >= 100 off-chromosome."""
    h = PyBigToolsHandle(bw_path)
    try:
        h.chroms()["chr1"] = 100
        vals = h.values("chr1", 0, 200)
        np.testing.assert_allclose(vals[:50], V1[0], rtol=1e-12)
        assert np.isnan(vals[50:]).all()          # [100, 150) holds V1[1] in the file
        np.testing.assert_allclose(h.stats_array("chr1", 0, 200, n_bins=2), [V1[0], 0.0], rtol=1e-12)
    finally:
        h.close()


def test_chroms_works_after_close_once_cached(bw2_path):
    h = PyBigToolsHandle(bw2_path)
    c = h.chroms()
    h.close()
    assert h.chroms() is c
    assert c == SIZES


# ── summary ───────────────────────────────────────────────────────────────────

def _zoom_levels(path):
    reader = pybigtools.open(path, "r")
    try:
        return reader.info()["zoomLevels"]
    finally:
        reader.close()


def test_summary_signal_bw(bw_path):
    h = PyBigToolsHandle(bw_path)
    try:
        s = h.summary()
        assert set(s) == {"mean", "max", "n_bases_covered", "n_zoom_levels"}
        assert s["n_bases_covered"] == 199 * 50
        np.testing.assert_allclose(s["mean"], V1.mean(), rtol=1e-9)      # 50 bases per record
        np.testing.assert_allclose(s["max"], V1.max(), rtol=1e-9)
        assert s["n_zoom_levels"] == _zoom_levels(bw_path)
        assert h.summary() is not s
    finally:
        h.close()


def test_summary_signal2_bw(bw2_path):
    """chr1: 199 records x 50 bp; chr2: 79 records x 20 bp at 2.0."""
    h = PyBigToolsHandle(bw2_path)
    try:
        s = h.summary()
        covered = 199 * 50 + 79 * 20
        assert s["n_bases_covered"] == covered
        np.testing.assert_allclose(s["mean"], (50 * V2.sum() + 20 * 79 * 2.0) / covered, rtol=1e-9)
        np.testing.assert_allclose(s["max"], max(V2.max(), 2.0), rtol=1e-9)
    finally:
        h.close()


def test_summary_after_close_raises(bw_path):
    h = PyBigToolsHandle(bw_path)
    h.close()
    with pytest.raises(pybigtools.BBIFileClosed):
        h.summary()


# ── stats_array ───────────────────────────────────────────────────────────────

WINDOWS = [
    ("bw", "chr1", 0, 20_000, 1),        # whole chromosome, native
    ("bw", "chr1", 0, 1_000, 3),         # edges 0, 333, 666, 1000: partial records in bins
    ("bw", "chr1", 1_234, 5_678, 7),     # native, edges off the record grid
    ("bw", "chr1", 30, 130, 4),          # edges 30, 55, 80, 105, 130: bin [55, 80) is empty
    ("bw", "chr1", 0, 3, 5),             # narrower than n_bins: bins 0 and 2 have no bases
    ("bw", "chr1", -100, 100, 2),        # starts before the chromosome
    ("bw", "chr1", 19_800, 20_100, 3),   # leaves the chromosome
    ("bw", "chr2", 0, 1_000, 4),         # chromosome without records in this file
    ("bw", "chrX", 0, 100, 2),           # unknown chromosome
    ("bw2", "chr1", 0, 1_000, 3),
    ("bw2", "chr2", 0, 8_000, 9),
    ("bw2", "chr2", 7_950, 8_050, 4),    # chr2 end: [7950, 8000) has no data, [8000, 8050) is off-chromosome
    ("bw2", "chr2", 85, 145, 6),         # 10-bp bins across one 20-bp record
]
STATS = ["mean", "min", "max", "sum", "std", "coverage", "cov"]


@pytest.mark.parametrize("stat", STATS)
@pytest.mark.parametrize("which,chrom,start,end,n_bins", WINDOWS)
def test_stats_array_matches_brute_force(paths, which, chrom, start, end, n_bins, stat):
    h = PyBigToolsHandle(paths[which])
    try:
        got = h.stats_array(chrom, start, end, n_bins=n_bins, stat=stat)
    finally:
        h.close()
    assert isinstance(got, np.ndarray) and got.dtype == np.float64 and got.shape == (n_bins,)
    np.testing.assert_allclose(got, _oracle(which, chrom, start, end, n_bins, stat, 0.0), rtol=1e-6, atol=1e-9)


@pytest.mark.parametrize("missing", [-1.5, np.nan])
@pytest.mark.parametrize("stat", ["mean", "max", "sum", "coverage"])
@pytest.mark.parametrize("which,chrom,start,end,n_bins", WINDOWS)
def test_stats_array_missing_fills_bins_without_data(paths, which, chrom, start, end, n_bins, stat, missing):
    h = PyBigToolsHandle(paths[which])
    try:
        got = h.stats_array(chrom, start, end, n_bins=n_bins, stat=stat, missing=missing)
    finally:
        h.close()
    np.testing.assert_allclose(got, _oracle(which, chrom, start, end, n_bins, stat, missing),
                               rtol=1e-6, atol=1e-9, equal_nan=True)


def test_stats_array_bin_edges_by_hand(bw_path):
    """n = 1000, 3 bins: [0, 333) covers 50+50+50+33 bases of records 0..3 -> weighted mean."""
    h = PyBigToolsHandle(bw_path)
    try:
        got = h.stats_array("chr1", 0, 1_000, n_bins=3)
        cov = h.stats_array("chr1", 0, 1_000, n_bins=3, stat="coverage")
    finally:
        h.close()
    v = V1
    expected = [(50 * (v[0] + v[1] + v[2]) + 33 * v[3]) / 183,      # [0, 333)
                (17 * v[3] + 50 * (v[4] + v[5] + v[6])) / 167,  # [333, 666): 333-350, 400-450, 500-550, 600-650
                50 * (v[7] + v[8] + v[9]) / 150]                # [666, 1000): 700-750, 800-850, 900-950
    np.testing.assert_allclose(got, expected, rtol=1e-9)
    np.testing.assert_allclose(cov, [183 / 333, 167 / 333, 150 / 334], rtol=1e-12)


def test_stats_array_default_missing_is_zero(bw_path):
    """chr2 has no records in signal.bw and [55, 80) on chr1 has none: 0.0, not NaN."""
    h = PyBigToolsHandle(bw_path)
    try:
        np.testing.assert_array_equal(h.stats_array("chr2", 0, 1_000, n_bins=4), np.zeros(4))
        np.testing.assert_array_equal(h.stats_array("chr1", 55, 80), [0.0])
        np.testing.assert_array_equal(h.stats_array("chr1", 55, 80, stat="coverage"), [0.0])
    finally:
        h.close()


def test_stats_array_window_past_end_by_hand(bw_path):
    """[19800, 20100) in 3 bins: record 198 half-covers the first bin; the others hold no data."""
    h = PyBigToolsHandle(bw_path)
    try:
        np.testing.assert_allclose(h.stats_array("chr1", 19_800, 20_100, n_bins=3), [V1[198], 0.0, 0.0], rtol=1e-12)
        np.testing.assert_allclose(h.stats_array("chr1", 19_800, 20_100, n_bins=3, stat="coverage"),
                                   [0.5, 0.0, 0.0], rtol=1e-12)
    finally:
        h.close()


def test_stats_array_native_and_padded_paths_agree(bw_path):
    """The same bins read inside the chromosome and as part of a window running past its end."""
    h = PyBigToolsHandle(bw_path)
    try:
        inside = h.stats_array("chr1", 19_000, 20_000, n_bins=10, stat="mean")
        padded = h.stats_array("chr1", 19_000, 21_000, n_bins=20, stat="mean")
    finally:
        h.close()
    np.testing.assert_allclose(padded[:10], inside, rtol=1e-9)
    np.testing.assert_array_equal(padded[10:], np.zeros(10))


def _fine_dense():
    """Per-base values of a 2 000-bp contig: runs of 1 to 4 bases whose value changes at every run,
    separated by gaps of 0 to 3 bases without data. Values are multiples of 0.25 (exact in float32)."""
    dense = np.full(2_000, np.nan)
    p, k = 0, 0
    while p < 1_990:
        run = 1 + k % 4
        dense[p:p + run] = 1 + (7 * k) % 13 + 0.25 * (k % 3)
        p += run + (0, 0, 1, 3, 2)[k % 5]
        k += 1
    return dense


FINE = _fine_dense()


@pytest.fixture(scope="module")
def fine_bw(tmp_path_factory):
    starts = np.flatnonzero(~np.isnan(FINE) & ((np.arange(len(FINE)) == 0)
                                              | (np.r_[np.nan, FINE[:-1]] != FINE)))
    recs = []
    for s in starts:
        e = s + 1
        while e < len(FINE) and FINE[e] == FINE[s]:
            e += 1
        recs.append(("c1", int(s), int(e), float(FINE[s])))
    path = tmp_path_factory.mktemp("fine") / "fine.bw"
    pybigtools.open(str(path), "w").write({"c1": len(FINE)}, recs)
    return str(path)


@pytest.mark.parametrize("missing", [0.0, -2.5])
@pytest.mark.parametrize("stat", ["mean", "min", "max", "sum", "std", "coverage"])
@pytest.mark.parametrize("start,end,n_bins", [(5, 1_002, 600), (100, 199, 49), (1_500, 1_724, 17), (333, 340, 3)],
                         ids=["997in600", "99in49", "224in17", "7in3"])
def test_stats_array_bins_not_dividing_window_follow_floor_rule(fine_bw, start, end, n_bins, stat, missing):
    """Windows inside the chromosome whose length n_bins does not divide: every base belongs to the
    bin floor(n*b/n_bins) gives it (boundary bases are not dropped), and a bin without data is `missing`, never NaN."""
    h = PyBigToolsHandle(fine_bw)
    try:
        got = h.stats_array("c1", start, end, n_bins=n_bins, stat=stat, missing=missing)
    finally:
        h.close()
    assert not np.isnan(got).any()
    np.testing.assert_allclose(got, _reduce_bins(FINE[start:end], n_bins, stat, missing), rtol=1e-9, atol=1e-12)


@pytest.mark.parametrize("missing", [0.0, -2.5])
@pytest.mark.parametrize("stat", ["mean", "min", "max", "sum", "std", "coverage"])
@pytest.mark.parametrize("start,end,n_bins", [(0, 1_000, 250),      # 182 partly covered bins, none empty
                                              (7, 107, 50),         # 15 partly covered, 9 empty
                                              (1_000, 1_600, 600),  # 1-bp bins: 193 empty
                                              (1_960, 2_000, 8)],   # 4 partly covered, 2 empty past the data
                         ids=["1000in250", "100in50", "600in600", "40in8-tail"])
def test_stats_array_bins_dividing_window_match_brute_force(fine_bw, start, end, n_bins, stat, missing):
    """Windows inside the chromosome whose length n_bins divides (pybigtools may bin these itself):
    1-bp bins on gaps hold no data and take `missing`; partly covered bins count only covered bases,
    except `coverage`, which divides by the bin width."""
    h = PyBigToolsHandle(fine_bw)
    try:
        got = h.stats_array("c1", start, end, n_bins=n_bins, stat=stat, missing=missing)
    finally:
        h.close()
    np.testing.assert_allclose(got, _reduce_bins(FINE[start:end], n_bins, stat, missing), rtol=1e-9, atol=1e-12)


def test_handle_makes_pybigtools_warn_nowhere(bw2_path):
    """The handle passes pybigtools 0.3's own keywords (`fillna`, never `missing=`), so no call warns."""
    windows = [("chr1", 0, 1_000, 4),        # bins divide the window
               ("chr1", 0, 1_000, 3),        # they do not
               ("chr2", 7_900, 8_100, 4),    # runs past the chromosome end
               ("chrX", 0, 100, 2)]          # chromosome the file lacks
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        h = PyBigToolsHandle(bw2_path)
        try:
            for chrom, start, end, n_bins in windows:
                for stat in ["mean", "min", "max", "sum", "std", "coverage"]:
                    h.stats_array(chrom, start, end, n_bins=n_bins, stat=stat)
                    h.stats_array(chrom, start, end, n_bins=n_bins, stat=stat, missing=-1.0)
            inside = h.values("chr2", 90, 130)
            past = h.values("chr2", 7_990, 8_010)
        finally:
            h.close()
    assert [f"{w.category.__name__}: {w.message}" for w in caught] == []
    np.testing.assert_array_equal(np.isnan(inside), np.isnan(_per_base("bw2", "chr2", 90, 130)))
    assert np.isnan(past[10:]).all()


def test_stats_array_casts_numpy_integers(bw_path):
    h = PyBigToolsHandle(bw_path)
    try:
        got = h.stats_array("chr1", np.int64(0), np.int64(1_000), n_bins=3)
    finally:
        h.close()
    np.testing.assert_allclose(got, _oracle("bw", "chr1", 0, 1_000, 3, "mean", 0.0), rtol=1e-9)


@pytest.mark.parametrize("start,end", [(0, 1_000), (19_900, 20_100)], ids=["native", "padded"])
@pytest.mark.parametrize("n_bins", [0, -1])
def test_stats_array_n_bins_below_one_raises(bw_path, start, end, n_bins):
    h = PyBigToolsHandle(bw_path)
    try:
        with pytest.raises(ValueError):
            h.stats_array("chr1", start, end, n_bins=n_bins)
    finally:
        h.close()


@pytest.mark.parametrize("start,end", [(0, 1_000), (19_900, 20_100)], ids=["native", "padded"])
def test_stats_array_unknown_stat_raises(bw_path, start, end):
    h = PyBigToolsHandle(bw_path)
    try:
        with pytest.raises(ValueError, match="unknown stat"):
            h.stats_array("chr1", start, end, stat="median")
    finally:
        h.close()


def test_stats_array_after_close_raises(bw_path):
    h = PyBigToolsHandle(bw_path)
    h.close()
    with pytest.raises(pybigtools.BBIFileClosed):
        h.stats_array("chr1", 0, 1_000, n_bins=2)


# ── values ────────────────────────────────────────────────────────────────────

@pytest.mark.parametrize("which,chrom,start,end", [
    ("bw", "chr1", 40, 110),          # data, gap, data
    ("bw", "chr1", -5, 5),            # before the chromosome
    ("bw", "chr1", 19_840, 20_010),   # past its end
    ("bw", "chr2", 0, 30),            # no records in this file
    ("bw", "chrX", 0, 10),            # unknown chromosome
    ("bw2", "chr2", 90, 130),
    ("bw2", "chr2", 7_895, 8_005),
])
def test_values_per_base(paths, which, chrom, start, end):
    h = PyBigToolsHandle(paths[which])
    try:
        got = h.values(chrom, start, end)
    finally:
        h.close()
    assert isinstance(got, np.ndarray) and got.dtype == np.float64 and got.shape == (end - start,)
    np.testing.assert_allclose(got, _per_base(which, chrom, start, end), rtol=1e-12, equal_nan=True)


def test_values_by_hand(bw_path):
    h = PyBigToolsHandle(bw_path)
    try:
        got = h.values("chr1", 40, 110)
    finally:
        h.close()
    np.testing.assert_allclose(got[:10], V1[0], rtol=1e-12)
    assert np.isnan(got[10:60]).all()
    np.testing.assert_allclose(got[60:], V1[1], rtol=1e-12)


def test_values_empty_window(bw_path):
    h = PyBigToolsHandle(bw_path)
    try:
        got = h.values("chr1", 500, 500)
    finally:
        h.close()
    assert got.dtype == np.float64 and got.shape == (0,)


@pytest.mark.parametrize("start,end", [(100, 50), (1, 0)])
def test_values_reversed_window_raises(bw_path, start, end):
    h = PyBigToolsHandle(bw_path)
    try:
        with pytest.raises(ValueError):
            h.values("chr1", start, end)
    finally:
        h.close()


# ── stats_windows ─────────────────────────────────────────────────────────────

def _windows():
    """Tiles of 250 bp over chr1 and chr2 (runs read with one binned call), out of order, between
    single windows: overlapping, empty, past both ends, of odd widths, and on a chromosome the
    file lacks."""
    rng = np.random.default_rng(3)
    tiles = [("chr1", s, s + 250) for s in range(0, 20_000, 250)] + [("chr2", s, s + 250) for s in range(0, 8_000, 250)]
    other = [("chr1", -40, 60), ("chr1", 19_950, 20_050), ("chr2", 500, 500), ("chrX", 0, 100), ("chr1", 333, 1_334)]
    other += [("chr1", int(s), int(s) + int(w)) for s, w in zip(rng.integers(0, 19_000, 30), rng.integers(1, 900, 30))]
    rows = tiles + other
    order = rng.permutation(len(rows))
    return [rows[i] for i in order]


@pytest.mark.parametrize("n_bins", [1, 5])
@pytest.mark.parametrize("stat", ["mean", "min", "max", "sum", "std", "coverage"])
def test_stats_windows_is_stats_array_of_every_window_bit_for_bit(bw2_path, stat, n_bins):
    """Row i is stats_array of window i, bit for bit, read in this process or in three."""
    rows = _windows()
    chroms, starts, ends = (np.array([r[k] for r in rows], dtype=object if k == 0 else np.int64) for k in range(3))
    h = PyBigToolsHandle(bw2_path)
    try:
        want = np.array([h.stats_array(c, s, e, n_bins=n_bins, stat=stat, missing=np.nan) for c, s, e in rows])
        for workers in (1, 3):
            got = h.stats_windows(chroms, starts, ends, n_bins=n_bins, stat=stat, missing=np.nan, workers=workers)
            assert got.shape == (len(rows), n_bins)
            np.testing.assert_array_equal(got, want)
        got = h.stats_windows(chroms, starts, ends, n_bins=n_bins, stat=stat, missing=-1.0)
        np.testing.assert_array_equal(got, np.where(np.isnan(want), -1.0, want))
    finally:
        h.close()


def test_stats_windows_in_processes_needs_a_path(bw_path):
    reader = pybigtools.open(bw_path, "r")
    h = PyBigToolsHandle(reader)
    try:
        np.testing.assert_array_equal(h.stats_windows(["chr1"], [0], [100])[:, 0], h.stats_array("chr1", 0, 100))
        with pytest.raises(ValueError, match="workers > 1 reads in other processes.*pass the path"):
            h.stats_windows(["chr1"], [0], [100], workers=2)
    finally:
        reader.close()


def test_the_cpus_are_the_affinity_capped_by_slurm(monkeypatch):
    from genomeblocks.backends import bigwig
    monkeypatch.setattr(bigwig.os, "sched_getaffinity", lambda pid: set(range(16)), raising=False)
    monkeypatch.delenv("SLURM_CPUS_PER_TASK", raising=False)
    assert bigwig._cpus() == 16
    monkeypatch.setenv("SLURM_CPUS_PER_TASK", "3")
    assert bigwig._cpus() == 3


def test_stats_windows_chooses_its_processes_from_the_windows_and_the_cpus(bw2_path, monkeypatch):
    """workers=None: one process below _MIN_WINDOWS windows, else one per _PER_WORKER windows up to
    the cpus; the same bits as one process. Tiles of the genome count as windows, though a run of them is
    one binned call (112 tiles are 2 calls here)."""
    from genomeblocks.backends import bigwig
    used = []
    real = bigwig._pool
    monkeypatch.setattr(bigwig, "_pool", lambda n: used.append(n) or real(n))
    monkeypatch.setattr(bigwig, "_cpus", lambda: 3)
    tiles = [("chr1", s, s + 250) for s in range(0, 20_000, 250)] + [("chr2", s, s + 250) for s in range(0, 8_000, 250)]
    chroms, starts, ends = (np.array([r[k] for r in tiles], dtype=object if k == 0 else np.int64) for k in range(3))
    h = PyBigToolsHandle(bw2_path)
    try:
        want = h.stats_windows(chroms, starts, ends, workers=1)
        np.testing.assert_array_equal(h.stats_windows(chroms, starts, ends), want)
        assert used == []                                                     # 112 windows: this process
        monkeypatch.setattr(bigwig, "_MIN_WINDOWS", 100)
        monkeypatch.setattr(bigwig, "_PER_WORKER", 10)
        np.testing.assert_array_equal(h.stats_windows(chroms, starts, ends), want)
        assert used == [3]                                                    # 11 by the windows, 3 by the cpus
    finally:
        h.close()


def _auto_then_three(path):
    """In a pool worker: the automatic read of a large enough request, then workers=3."""
    from genomeblocks.backends import bigwig
    bigwig._MIN_WINDOWS = bigwig._PER_WORKER = 1                               # every read is large enough
    bigwig._cpus = lambda: 8                                                   # on a machine of any size
    rows = _windows()
    chroms, starts, ends = (np.array([r[k] for r in rows], dtype=object if k == 0 else np.int64) for k in range(3))
    h = PyBigToolsHandle(path)
    try:
        auto = h.stats_windows(chroms, starts, ends)
        same = np.array_equal(auto, h.stats_windows(chroms, starts, ends, workers=1), equal_nan=True)
        try:
            h.stats_windows(chroms, starts, ends, workers=3)
            return same, None
        except ValueError as e:
            return same, str(e)
    finally:
        h.close()


def test_stats_windows_inside_a_pool_worker_reads_in_that_worker(bw2_path):
    """A multiprocessing.Pool worker is daemonic and may not start processes: the automatic read
    stays in it (it raised AssertionError), and workers > 1 says why it cannot be had."""
    import multiprocessing
    with multiprocessing.get_context("fork" if sys.platform == "linux" else None).Pool(1) as pool:
        same, refused = pool.apply(_auto_then_three, (bw2_path,))
    assert same
    assert refused is not None and "daemonic worker" in refused and "workers=1" in refused


_THREADS = """
import sys
from concurrent.futures import ThreadPoolExecutor
import numpy as np
from genomeblocks.backends.bigwig import PyBigToolsHandle
starts = np.arange(0, 19_750, 250)
chroms, ends = np.full(len(starts), "chr1", dtype=object), starts + 250
h = PyBigToolsHandle(sys.argv[1])
want = h.stats_windows(chroms, starts, ends, workers=1)
def three(_):
    return [h.stats_windows(chroms, starts, ends, workers=3) for _ in range(3)]
with ThreadPoolExecutor(4) as ex:
    got = [x for part in ex.map(three, range(4)) for x in part]
print(len(got), all(np.array_equal(x, want, equal_nan=True) for x in got))
"""


def test_stats_windows_in_processes_from_several_threads(bw2_path):
    """Four threads, each reading three times in three processes, finish with the bits of one
    process (they hung: a worker forked while another thread's pool was alive waited on it at
    exit). Run in a process of its own, so that a hang fails the test instead of the run."""
    import subprocess
    import genomeblocks
    root = Path(genomeblocks.__file__).parents[1]
    done = subprocess.run([sys.executable, "-c", _THREADS, bw2_path], cwd=root, capture_output=True, text=True,
                          timeout=60)
    assert done.returncode == 0, done.stderr
    assert done.stdout.split() == ["12", "True"]


# ── close ─────────────────────────────────────────────────────────────────────

def test_close_twice_keeps_owned_handle_closed(bw_path):
    h = PyBigToolsHandle(bw_path)
    np.testing.assert_allclose(h.values("chr1", 0, 2), [V1[0]] * 2, rtol=1e-12)
    h.close()
    h.close()
    with pytest.raises(pybigtools.BBIFileClosed):
        h.values("chr1", 0, 2)

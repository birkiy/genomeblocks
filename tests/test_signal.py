"""genomeblocks.signal (page 09): signal cubes against a brute-force reduction of the
fixture bigWigs, profiles, order_rows, tmm and write_bigwig."""
import warnings

import numpy as np
import pytest

from genomeblocks import Genome, Loci
from genomeblocks import signal as sig

from conftest import CHROM_SIZES

AGGS = ["mean", "min", "max", "sum", "std", "coverage"]


# ── the per-base signal of the fixture bigWigs, rebuilt from conftest's records ──

def _fixture_tracks():
    """{chrom: float64 per-base values, NaN without data} for signal.bw and signal2.bw.
    conftest draws both value runs from one default_rng(0), signal.bw first; a bigWig
    stores float32. pybigtools writes no header entry for a chromosome without records,
    so signal.bw holds chr1 only: its chr2 rows are rows on a chromosome the file lacks."""
    rng = np.random.default_rng(0)
    v1 = rng.uniform(1, 10, 199)
    v2 = rng.uniform(1, 10, 199)
    t1 = {"chr1": np.full(CHROM_SIZES["chr1"], np.nan)}
    t2 = {c: np.full(n, np.nan) for c, n in CHROM_SIZES.items()}
    for s, a, b in zip(range(0, 19_900, 100), v1, v2):
        t1["chr1"][s:s + 50] = np.float32(a)
        t2["chr1"][s:s + 50] = np.float32(b)
    for s in range(0, 7_900, 100):
        t2["chr2"][s:s + 20] = 2.0
    return t1, t2


TRACK1, TRACK2 = _fixture_tracks()


def _window(track, chrom, a, b):
    """Per-base values of [a, b), NaN outside the chromosome or on a chromosome the file lacks."""
    seg = np.full(b - a, np.nan)
    v = track.get(chrom)
    if v is not None:
        lo, hi = max(a, 0), min(b, len(v))
        if hi > lo:
            seg[lo - a:hi - a] = v[lo:hi]
    return seg


def _bins(seg, n_bins, agg):
    """Bin b covers [floor(n*b/n_bins), floor(n*(b+1)/n_bins)); statistics over the bases with
    data, coverage over the whole bin width, 0 for a bin without data (page 06 bin rule)."""
    n = len(seg)
    edges = (n * np.arange(n_bins + 1)) // n_bins
    out = np.zeros(n_bins)
    for b in range(n_bins):
        x = seg[edges[b]:edges[b + 1]]
        d = x[~np.isnan(x)]
        if d.size == 0:
            continue
        out[b] = {"mean": d.mean, "min": d.min, "max": d.max, "sum": d.sum, "std": d.std,
                  "coverage": lambda: d.size / x.size}[agg]()
    return out


def _brute(rows, tracks, n_bins, flank, agg, span):
    """The expected cube of `signal` for (chrom, start, end, strand) rows."""
    out = np.zeros((len(rows), len(tracks), n_bins))
    for i, (chrom, start, end, strand) in enumerate(rows):
        if span:
            a, b = start, end
        else:
            c = (start + end) // 2
            a, b = c - flank, c + flank
        for t, track in enumerate(tracks):
            v = _bins(_window(track, chrom, a, b), n_bins, agg)
            out[i, t] = v[::-1] if strand == "-" else v
    return out


def _loci(rows, genome=None):
    return Loci.from_records(rows, genome=genome)


# rows at both chromosome ends, on both strands, unstranded, on chr2 (no data in signal.bw)
EDGE_ROWS = [("chr1", 20, 80, "+"), ("chr1", 19_950, 20_000, "-"), ("chr2", 10, 20, "."),
             ("chr1", 2_000, 2_100, "-"), ("chr1", 5_030, 5_170, "."), ("chr2", 7_950, 8_000, "+")]
# (n_bins, flank, span): bins that divide the window (20 in 600, 200 in 6000), that do not (7 in 200),
# whole intervals of 60, 50, 10, 100, 140 and 50 bp in 7 bins and in 300 bins (wider than every row)
CONFIGS = [(20, 300, False), (7, 100, False), (200, 3_000, False), (7, 0, True), (300, 0, True)]


# ── signal.signal ─────────────────────────────────────────────────────────────

@pytest.mark.parametrize("agg", AGGS)
def test_signal_matches_brute_force(bw_path, bw2_path, agg):
    # catches: a wrong bin edge where n_bins does not divide the window, clipping windows at the
    # chromosome ends, zeros counted as data, a strand left unreversed, tracks swapped; signal.bw lacks
    # chr2, so its two chr2 rows stay 0 with the warning
    L = _loci(EDGE_ROWS)
    for n_bins, flank, span in CONFIGS:
        with pytest.warns(UserWarning, match=r"\b2\b"):
            S = sig.signal(L, [bw_path, bw2_path], n_bins=n_bins, flank=flank, agg=agg, span=span,
                           dtype=np.float64, verbose=False, workers=1)
        assert S.shape == (len(EDGE_ROWS), 2, n_bins)
        want = _brute(EDGE_ROWS, [TRACK1, TRACK2], n_bins, flank, agg, span)
        np.testing.assert_allclose(S, want, rtol=1e-5, atol=1e-4, err_msg=f"{agg} {n_bins} {flank} {span}")


def test_signal_bins_follow_the_floor_rule_where_pybigtools_does_not(bw_path):
    # catches: pybigtools' own binning used on a window n_bins does not divide. On [1035, 1065) in 22 bins
    # pybigtools 0.3.0 `values(..., bins=22, summary="mean", exact=True)` puts a bin edge one base low next
    # to the data boundary at 1050 and differs from the floor rule (checked when this test was written)
    rows = [("chr1", 1_035, 1_065, "+"), ("chr1", 1_049, 1_051, ".")]   # whole interval; centre 1050 +- 15
    L = _loci(rows)
    for span in (True, False):
        for agg in ("mean", "max", "coverage"):
            S = sig.signal(L, bw_path, n_bins=22, flank=15, agg=agg, span=span, dtype=np.float64,
                           verbose=False, workers=1)
            row = 0 if span else 1
            np.testing.assert_allclose(S[row, 0], _bins(TRACK1["chr1"][1_035:1_065], 22, agg), rtol=1e-6,
                                       err_msg=f"{agg} span={span}")


def test_signal_minus_rows_read_five_prime_to_three_prime(bw_path):
    # catches: no strand reversal, reversal of + or unstranded rows, reversal of the track axis
    rows = [("chr1", 1_000, 1_300, "+"), ("chr1", 1_000, 1_300, "-"), ("chr1", 1_000, 1_300, ".")]
    S = sig.signal(_loci(rows), bw_path, n_bins=9, flank=150, dtype=np.float64, verbose=False, workers=1)
    assert not np.allclose(S[0], S[0][:, ::-1])                      # the window is not a palindrome
    np.testing.assert_allclose(S[1], S[0][:, ::-1], rtol=1e-6)
    np.testing.assert_allclose(S[2], S[0], rtol=1e-6)
    np.testing.assert_allclose(S[0, 0], _brute(rows[:1], [TRACK1], 9, 150, "mean", False)[0, 0], rtol=1e-5)


def test_signal_dtype_and_new_array(bw_path):
    # catches: the dtype argument ignored, a read-only or shared result
    L = _loci(EDGE_ROWS)
    S = sig.signal(L, bw_path, n_bins=20, flank=300, verbose=False, workers=1)
    assert S.dtype == np.float32 and S.shape == (len(L), 1, 20) and S.flags.writeable
    S64 = sig.signal(L, bw_path, n_bins=20, flank=300, dtype=np.float64, verbose=False, workers=1)
    assert S64.dtype == np.float64
    np.testing.assert_allclose(S, S64, rtol=1e-6, atol=1e-5)
    S[:] = -1                                                         # writable and not shared
    S2 = sig.signal(L, bw_path, n_bins=20, flank=300, verbose=False, workers=1)
    assert (S2 >= 0).all()


def test_signal_track_inputs_and_open_handles_stay_open(bw_path, bw2_path):
    # catches: dict tracks out of dict order, a handle closed by signal (2.0.1 closed a PyBigToolsHandle
    # that owned its file), a pybigtools reader read differently from its path
    import pathlib

    import pybigtools

    from genomeblocks.backends.bigwig import open_bigwig
    L = _loci(EDGE_ROWS)
    kw = dict(n_bins=7, flank=100, dtype=np.float64, verbose=False, workers=1)
    want = _brute(EDGE_ROWS, [TRACK2, TRACK1], 7, 100, "mean", False)
    S = sig.signal(L, {"b": bw2_path, "a": bw_path}, **kw)
    np.testing.assert_allclose(S, want, rtol=1e-5, atol=1e-4)
    np.testing.assert_allclose(sig.signal(L, bw_path, **kw)[:, 0], want[:, 1], rtol=1e-5, atol=1e-4)
    np.testing.assert_allclose(sig.signal(L, pathlib.Path(bw_path), **kw)[:, 0], want[:, 1], rtol=1e-5, atol=1e-4)
    h = open_bigwig(bw_path)
    r = pybigtools.open(bw2_path, "r")
    try:
        S = sig.signal(L, [r, h], **kw)
        np.testing.assert_allclose(S, want, rtol=1e-5, atol=1e-4)
        # both still answer afterwards
        np.testing.assert_allclose(h.stats_array("chr1", 1_000, 1_300, n_bins=3),
                                   _bins(TRACK1["chr1"][1_000:1_300], 3, "mean"), rtol=1e-5)
        assert sum(1 for _ in r.records("chr2")) == 79
        S = sig.signal(L, [r, h], **kw)                               # and can be read again
        np.testing.assert_allclose(S, want, rtol=1e-5, atol=1e-4)
    finally:
        h.close()
        r.close()


def test_signal_rows_on_a_chromosome_the_file_lacks(bw_path):
    # catches: a missing chromosome raising, reading another chromosome's data, no warning or a wrong count
    rows = [("chr3", 0, 100, "."), ("chr1", 1_000, 1_300, "-"), ("chr3", 500, 900, "+"), ("chr3", 2_000, 2_010, "-")]
    L = _loci(rows)
    with pytest.warns(UserWarning, match=r"\b3\b"):
        S = sig.signal(L, bw_path, n_bins=10, flank=200, dtype=np.float64, verbose=False, workers=1)
    assert (S[[0, 2, 3]] == 0).all()
    np.testing.assert_allclose(S, _brute(rows, [TRACK1], 10, 200, "mean", False), rtol=1e-5, atol=1e-4)
    with warnings.catch_warnings():                                   # no row off the files: no warning
        warnings.simplefilter("error", UserWarning)
        sig.signal(_loci(rows[1:2]), bw_path, n_bins=10, flank=200, verbose=False, workers=1)


def test_signal_workers_two_gives_the_same_cube(bw_path, bw2_path):
    # catches: rows written to the wrong slot of the shared cube, strands lost in the worker path
    L = Loci.tile_genome(CHROM_SIZES, 1_000)
    rows = [(c, int(s), int(e), "-" if i % 3 == 0 else ".") for i, (c, s, e) in
            enumerate(zip(L.chroms, L.starts, L.ends))]
    L = _loci(rows)
    kw = dict(n_bins=7, flank=250, dtype=np.float64, verbose=False)
    one = sig.signal(L, [bw_path, bw2_path], workers=1, **kw)
    two = sig.signal(L, {"x": bw_path, "y": bw2_path}, workers=2, **kw)
    assert np.array_equal(one, two)
    np.testing.assert_allclose(one, _brute(rows, [TRACK1, TRACK2], 7, 250, "mean", False), rtol=1e-5, atol=1e-4)


def test_signal_errors(bw_path):
    # catches: inputs 2.0.1 accepted that version 3 refuses, a chr / no-chr mismatch read as zeros
    from genomeblocks.backends.bigwig import open_bigwig
    L = _loci(EDGE_ROWS)
    with pytest.raises(TypeError):
        sig.signal([("chr1", 0, 100)], bw_path, verbose=False, workers=1)
    with pytest.raises(TypeError):
        sig.signal(L.to_pandas(), bw_path, verbose=False, workers=1)
    with pytest.raises(ValueError):
        sig.signal(Loci(), bw_path, verbose=False, workers=1)
    with pytest.raises(ValueError):
        sig.signal(L, [], verbose=False, workers=1)
    h = open_bigwig(bw_path)
    try:
        with pytest.raises(ValueError):
            sig.signal(L, [h], n_bins=4, flank=100, verbose=False, workers=2)
    finally:
        h.close()
    with pytest.raises(ValueError, match="rename_chroms"):
        sig.signal(_loci([("1", 0, 100, "."), ("2", 0, 100, ".")]), bw_path, n_bins=4, flank=100,
                   verbose=False, workers=1)


def test_signal_memory_guard(bw_path):
    # catches: allocating a cube larger than the machine instead of refusing it
    with pytest.raises(MemoryError):
        sig.signal(_loci(EDGE_ROWS[:1]), bw_path, n_bins=10**13, dtype=np.float64,
                   verbose=False, workers=1)


def test_signal_unknown_agg_raises_before_opening(tmp_path):
    # catches: an unknown statistic found only after the files are opened (the path below does not
    # exist, so opening first fails with another error), a message that does not list the choices
    with pytest.raises(ValueError) as err:
        sig.signal(_loci(EDGE_ROWS), str(tmp_path / "missing.bw"), agg="median", verbose=False, workers=1)
    assert all(a in str(err.value) for a in AGGS)


def test_signal_verbose_and_progress(bw_path, bw2_path, capsys):
    # catches: printing when silent, more than one summary line, progress totals that are not rows x tracks
    L = _loci(EDGE_ROWS)
    sig.signal(L, [bw_path, bw2_path], n_bins=4, flank=100, verbose=False, workers=1)
    assert capsys.readouterr().out == ""
    sig.signal(L, [bw_path, bw2_path], n_bins=4, flank=100, verbose=True, workers=1)
    lines = capsys.readouterr().out.splitlines()
    assert len(lines) == 1 and "[INFO]" in lines[0]
    calls = []
    sig.signal(L, [bw_path, bw2_path], n_bins=4, flank=100, verbose=False, workers=1,
               progress=lambda done, total: calls.append((done, total)))
    total = len(L) * 2
    assert calls and all(t == total for _, t in calls)
    done = [d for d, _ in calls]
    assert done == sorted(done) and done[-1] == total
    assert capsys.readouterr().out == ""


# ── signal.profiles and signal.order_rows: a cube small enough to average by hand ──

HAND_ROWS = [("chr1", 0, 10, "."), ("chr1", 20, 30, "+"), ("chr1", 40, 50, "."), ("chr2", 0, 10, "."),
             ("chr2", 20, 30, ".")]
#                 track 0      track 1        row mean over tracks and bins
HAND_S = np.array([[[1, 2, 3], [1, 1, 1]],    # 1.5
                   [[4, 5, 6], [0, 2, 4]],    # 3.5
                   [[0, 0, 0], [3, 3, 3]],    # 1.5
                   [[2, 2, 2], [5, 5, 5]],    # 3.5
                   [[9, 0, 3], [1, 0, 0]]],   # 13/6
                  dtype=np.float64)


def _hand_groups():
    # g2 as a Loci on its own Genome, one row on the other strand: matches rows 1 and 3
    g2 = Loci.from_records([("chr1", 20, 30, "-"), ("chr2", 0, 10, ".")], genome=Genome())
    return {"g1": np.array([0, 2, 4]), "g2": g2, "empty": np.zeros(5, dtype=bool)}


def test_profiles_hand_computed():
    # catches: means over the wrong axis, blocks or tracks out of order, an empty block as 0, wrong labels
    L = _loci(HAND_ROWS)
    P = sig.profiles(L, HAND_S, groups=_hand_groups(), sets=["g2", "empty", "g1"], samples=["a", "b"])
    assert list(P.columns) == ["group", "track", "bin", "mean", "n_rows"]
    assert P["group"].tolist() == ["g2"] * 6 + ["empty"] * 6 + ["g1"] * 6
    assert P["track"].tolist() == (["a"] * 3 + ["b"] * 3) * 3
    assert P["bin"].tolist() == [0, 1, 2] * 6
    assert P["n_rows"].tolist() == [2] * 6 + [0] * 6 + [3] * 6
    want = [3, 3.5, 4, 2.5, 3.5, 4.5] + [np.nan] * 6 + [10 / 3, 2 / 3, 2, 5 / 3, 4 / 3, 4 / 3]
    np.testing.assert_allclose(P["mean"].to_numpy(dtype=float), want)


def test_profiles_defaults():
    # catches: a default block other than every row, default labels other than track_0 ..., sets ignored
    L = _loci(HAND_ROWS)
    P = sig.profiles(L, HAND_S)
    assert P["group"].tolist() == ["all"] * 6 and P["n_rows"].tolist() == [5] * 6
    assert P["track"].tolist() == ["track_0"] * 3 + ["track_1"] * 3
    np.testing.assert_allclose(P["mean"].to_numpy(dtype=float), [16 / 5, 9 / 5, 14 / 5, 2, 11 / 5, 13 / 5])
    P = sig.profiles(L, HAND_S, groups=_hand_groups())                # sets default: the keys of groups
    assert P["group"].drop_duplicates().tolist() == ["g1", "g2", "empty"]


def test_profiles_errors():
    # catches: a cube of the wrong shape or labels of the wrong length accepted silently
    L = _loci(HAND_ROWS)
    with pytest.raises(ValueError):
        sig.profiles(L, HAND_S[:, 0])                                 # 2-D
    with pytest.raises(ValueError):
        sig.profiles(L, HAND_S[:4])                                   # 4 rows for 5
    with pytest.raises(ValueError):
        sig.profiles(L, HAND_S, groups=_hand_groups(), sets=["g1", "nope"])
    with pytest.raises(ValueError):
        sig.profiles(L, HAND_S, samples=["a"])
    with pytest.raises(ValueError):
        sig.profiles(L, HAND_S, groups={"g": np.array([True, False])})   # mask of the wrong length
    with pytest.raises(IndexError):
        sig.profiles(L, HAND_S, groups={"g": np.array([0, 5])})
    with pytest.raises(TypeError):
        sig.profiles(L, HAND_S, groups={"g": {"chr1": 0}})
    with pytest.raises(TypeError):
        sig.profiles(L.to_pandas(), HAND_S)


def _expected_order(S, rows):
    """order_rows' rule: block rows in row order, by mean over tracks and bins, np.argsort reversed."""
    m = S[rows].mean(axis=(1, 2))
    return rows[np.argsort(m)[::-1]]


def test_order_rows_hand_computed():
    # catches: ascending order, ties broken another way than the heatmap did, "global" differing,
    # sort=None reordering, keys out of sets order
    L = _loci(HAND_ROWS)
    groups = _hand_groups()
    sets = ["g2", "g1", "empty"]
    O = sig.order_rows(L, HAND_S, groups=groups, sets=sets)
    assert list(O) == sets and all(v.dtype == np.int64 for v in O.values())
    assert O["g1"].tolist() == _expected_order(HAND_S, np.array([0, 2, 4])).tolist()
    assert O["g1"][0] == 4                                            # 13/6 above the tied 1.5s
    assert O["g2"].tolist() == _expected_order(HAND_S, np.array([1, 3])).tolist()
    assert O["empty"].tolist() == []
    G = sig.order_rows(L, HAND_S, groups=groups, sets=sets, sort="global")
    assert {k: v.tolist() for k, v in G.items()} == {k: v.tolist() for k, v in O.items()}
    N = sig.order_rows(L, HAND_S, groups=groups, sets=sets, sort=None)
    assert {k: v.tolist() for k, v in N.items()} == {"g2": [1, 3], "g1": [0, 2, 4], "empty": []}
    A = sig.order_rows(L, HAND_S)
    assert list(A) == ["all"]
    assert A["all"].tolist() == _expected_order(HAND_S, np.arange(5)).tolist()
    m = HAND_S.mean(axis=(1, 2))
    assert np.all(np.diff(m[A["all"]]) <= 0)


def test_order_rows_errors():
    # catches: an unknown sort read as row order (2.0.1), the shape checks of profiles skipped
    L = _loci(HAND_ROWS)
    with pytest.raises(ValueError):
        sig.order_rows(L, HAND_S, sort="mean")
    with pytest.raises(ValueError):
        sig.order_rows(L, HAND_S[:4])
    with pytest.raises(ValueError):
        sig.order_rows(L, HAND_S, groups=_hand_groups(), sets=["nope"])
    with pytest.raises(IndexError):
        sig.order_rows(L, HAND_S, groups={"g": np.array([7])})


# ── signal.tmm ────────────────────────────────────────────────────────────────

def _tmm_cube():
    rng = np.random.default_rng(3)
    cube = rng.gamma(2.0, 3.0, size=(12, 3, 4))
    cube[:, 1] *= 1.7
    cube[:, 2] *= rng.uniform(0.5, 2.0, size=(12, 1))
    cube[0, 0, 1] = np.nan
    return cube


# edgeR 4.10.7: normLibSizes(m, method="TMM") (= calcNormFactors) on m = np.nanmean(_tmm_cube(), axis=2),
# written with np.savetxt(fmt="%.17g") and read with as.matrix(read.csv(..., header=FALSE))
EDGER_TMM = np.array([1.03154593993456, 1.02748674518216, 0.943485429999212])


def test_tmm_matches_edger():
    # catches: library sizes from sums instead of row means, NaN counted as 0, factors not edgeR's
    cube = _tmm_cube()
    before = cube.copy()
    out = sig.tmm(cube)
    lib = np.nanmean(cube, axis=2).sum(axis=0)
    want = cube * (1e6 / (EDGER_TMM * lib))[None, :, None]
    assert out.shape == cube.shape and out is not cube
    np.testing.assert_allclose(out, want, rtol=1e-8, equal_nan=True)
    np.testing.assert_array_equal(cube, before)                       # input untouched


def test_tmm_undoes_track_scaling():
    # catches: TMM factors applied the wrong way round (scaled copies must come out equal)
    rng = np.random.default_rng(0)
    base = np.abs(rng.normal(size=(50, 1, 4))) + 0.1
    cube = np.concatenate([base, 3.0 * base, 0.5 * base], axis=1)
    out = sig.tmm(cube)
    want = base[:, 0] * 1e6 / base.mean(axis=2).sum()
    for t in range(3):
        np.testing.assert_allclose(out[:, t], want, rtol=1e-9)


def test_tmm_empty_track_warns_and_stays_zero():
    # catches: NaN or inf for an empty track, the old RuntimeWarning, the empty track spoiling the others
    rng = np.random.default_rng(1)
    base = np.abs(rng.normal(size=(30, 1, 5))) + 0.1
    cube = np.concatenate([base, 2.0 * base, np.zeros_like(base)], axis=1)
    with pytest.warns(UserWarning):
        out = sig.tmm(cube)
    assert (out[:, 2] == 0).all()
    want = base[:, 0] * 1e6 / base.mean(axis=2).sum()
    np.testing.assert_allclose(out[:, 0], want, rtol=1e-9)
    np.testing.assert_allclose(out[:, 1], want, rtol=1e-9)


def test_tmm_empty_track_left_out_of_the_factors():
    # catches: an empty track counted in the factors. With the zero track's upper quartile counted, the
    # reference becomes the last track (edgeR refColumn=3 gives 1.1106, 0.9902, 0.9093), and a factor of
    # 1 in the geometric-mean scaling changes the others too; left out, the factors are edgeR's on the
    # three tracks with signal (EDGER_TMM)
    three = _tmm_cube()
    cube = np.concatenate([three[:, :1], np.zeros_like(three[:, :1]), three[:, 1:]], axis=1)
    with pytest.warns(UserWarning) as rec:
        out = sig.tmm(cube)
    msgs = [str(w.message) for w in rec if issubclass(w.category, UserWarning)]
    assert len(msgs) == 1 and "1" in msgs[0]                          # one warning, naming track 1
    assert (out[:, 1] == 0).all()
    lib = np.nanmean(three, axis=2).sum(axis=0)
    want = three * (1e6 / (EDGER_TMM * lib))[None, :, None]
    np.testing.assert_allclose(out[:, [0, 2, 3]], want, rtol=1e-8, equal_nan=True)


def test_tmm_errors():
    # catches: an all-empty cube divided by zero, numpy's AxisError leaking for a 2-D input
    with pytest.raises(ValueError):
        sig.tmm(np.zeros((5, 2, 3)))
    with pytest.raises(ValueError):
        sig.tmm(np.ones((5, 2)))


# ── signal.write_bigwig ───────────────────────────────────────────────────────

def _read_back(path):
    import pybigtools
    r = pybigtools.open(str(path), "r")
    try:
        sizes = dict(r.chroms())
        recs = {c: [(int(s), int(e), float(v)) for s, e, v in r.records(c)] for c in sizes}
    finally:
        r.close()
    return sizes, {c: v for c, v in recs.items() if v}


WB_ROWS = [("chr2", 300, 400, "+"), ("chr1", 500, 600, "-"), ("chr1", 0, 100, "."), ("chr2", 0, 50, "."),
           ("chr1", 200, 250, "+")]
WB_VALUES = np.array([1.5, 2.25, np.nan, 4.0, 0.5])
WB_SIZES = {"chr1": 1_000, "chr2": 500}


def test_write_bigwig_round_trip(tmp_path):
    # catches: NaN rows written, rows out of start order, values attached to the wrong row
    L = _loci(WB_ROWS)
    path = str(tmp_path / "out.bw")
    assert sig.write_bigwig(L, path, WB_VALUES, chrom_sizes=WB_SIZES) == path
    sizes, recs = _read_back(path)
    assert sizes == WB_SIZES
    assert recs == {"chr1": [(200, 250, 0.5), (500, 600, 2.25)], "chr2": [(0, 50, 4.0), (300, 400, 1.5)]}
    # overwrite
    sig.write_bigwig(L, path, np.full(len(L), 7.0), chrom_sizes=WB_SIZES)
    assert _read_back(path)[1]["chr1"] == [(0, 100, 7.0), (200, 250, 7.0), (500, 600, 7.0)]


def test_write_bigwig_column_and_sizes_sources(tmp_path):
    # catches: a column name not looked up, chrom_sizes from a path or a Genome ignored, None not using loci.genome
    G = Genome(sizes=WB_SIZES)
    base = _loci(WB_ROWS, genome=G)
    L = Loci(base.codes, base.starts, base.ends, base.strands, genome=G, cols={"score": WB_VALUES})
    want = {"chr1": [(200, 250, 0.5), (500, 600, 2.25)], "chr2": [(0, 50, 4.0), (300, 400, 1.5)]}
    sizes_file = tmp_path / "g.chrom.sizes"
    sizes_file.write_text("chr1\t1000\nchr2\t500\n")
    for k, cs in enumerate([None, str(sizes_file), Genome(sizes=WB_SIZES), dict(WB_SIZES)]):
        path = str(tmp_path / f"c{k}.bw")
        sig.write_bigwig(L, path, "score", chrom_sizes=cs)
        sizes, recs = _read_back(path)
        assert sizes == WB_SIZES and recs == want, k


def test_write_bigwig_errors(tmp_path):
    # catches: overlapping or out-of-chromosome rows written into a corrupt file, strand read as separating rows
    L = _loci(WB_ROWS)
    path = str(tmp_path / "e.bw")
    with pytest.raises(KeyError):
        sig.write_bigwig(L, path, "nope", chrom_sizes=WB_SIZES)
    with pytest.raises(ValueError):
        sig.write_bigwig(L, path, WB_VALUES[:4], chrom_sizes=WB_SIZES)
    with pytest.raises(ValueError):
        sig.write_bigwig(L, path, WB_VALUES)                           # no sizes held or given
    with pytest.raises(ValueError):
        sig.write_bigwig(L, path, WB_VALUES, chrom_sizes={"chr1": 1_000, "chr2": 350})   # chr2 row ends at 400
    with pytest.raises(ValueError):
        sig.write_bigwig(L, path, WB_VALUES, chrom_sizes={"chr1": 1_000})                 # chr2 has no size
    with pytest.raises(ValueError):
        sig.write_bigwig(L, path, WB_VALUES, chrom_sizes={"1": 1_000, "2": 500})          # naming style
    with pytest.raises(TypeError):
        sig.write_bigwig(L.to_pandas(), path, WB_VALUES, chrom_sizes=WB_SIZES)
    both = _loci([("chr1", 100, 200, "+"), ("chr1", 100, 200, "-"), ("chr1", 150, 300, ".")])
    with pytest.raises(ValueError):
        sig.write_bigwig(both, path, np.array([1.0, 2.0, np.nan]), chrom_sizes=WB_SIZES)  # strand ignored
    # an overlapping row whose value is NaN is left out, so the rest writes
    sig.write_bigwig(both, path, np.array([1.0, np.nan, np.nan]), chrom_sizes=WB_SIZES)
    assert _read_back(path)[1] == {"chr1": [(100, 200, 1.0)]}

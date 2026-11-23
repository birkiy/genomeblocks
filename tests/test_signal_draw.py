"""genomeblocks.signal_draw (page 09), headless: what each figure draws is the numbers of its
numeric twin (signal.profiles / signal.order_rows), read back from the artists."""
import matplotlib

matplotlib.use("Agg")

import matplotlib.colors as mcolors  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pytest  # noqa: E402

from genomeblocks import Genome, Loci  # noqa: E402
from genomeblocks import signal as sig  # noqa: E402
from genomeblocks import signal_draw as sd  # noqa: E402


@pytest.fixture(autouse=True)
def _close_figures():
    yield
    plt.close("all")


def _loci(rows, genome=None):
    return Loci.from_records(rows, genome=genome)


def _heat(ax):
    """(cells top to bottom, mappable) of the heatmap drawn on `ax` (imshow or pcolormesh)."""
    if ax.images:
        m = ax.images[0]
    else:
        m = next(c for c in ax.collections if isinstance(c, matplotlib.collections.QuadMesh))
    arr = np.asarray(np.ma.getdata(m.get_array()), dtype=float)
    return (arr if ax.yaxis_inverted() else arr[::-1]), m


def _curves(ax, n_bins):
    """The data lines of a profile panel (reference lines such as a centre mark have 2 points)."""
    return [ln for ln in ax.lines if len(ln.get_ydata()) == n_bins]


def _same_colour(a, b):
    return np.allclose(mcolors.to_rgba(a), mcolors.to_rgba(b))


def _tab10(i):
    return matplotlib.colormaps["tab10"](i)


ROWS = [("chr1", 0, 10, "."), ("chr1", 20, 30, "+"), ("chr1", 40, 50, "."), ("chr2", 0, 10, "."),
        ("chr2", 20, 30, ".")]
# 5 rows, 2 tracks, 6 bins; row means over tracks and bins all differ
S5 = np.array([[[1, 2, 3, 3, 2, 1], [0, 1, 1, 1, 1, 0]],
               [[4, 5, 6, 6, 5, 4], [2, 2, 4, 4, 2, 2]],
               [[0, 0, 1, 1, 0, 0], [3, 3, 3, 3, 3, 3]],
               [[2, 2, 2, 2, 2, 2], [5, 6, 7, 7, 6, 5]],
               [[9, 0, 3, 3, 0, 9], [1, 0, 0, 0, 0, 1]]], dtype=np.float64)


def _groups():
    return {"up": np.array([0, 2, 4]),
            "down": Loci.from_records([("chr1", 20, 30, "-"), ("chr2", 0, 10, ".")], genome=Genome())}


# ── signal_draw.plot_heatmap ──────────────────────────────────────────────────

def test_plot_heatmap_draws_order_rows_and_profiles():
    # catches: rows drawn unsorted or from the wrong block, profiles from the wrong rows or track,
    # colours, titles and y-limits not applied, a Figure returned instead of the Axes array
    L = _loci(ROWS)
    sets = ["down", "up"]
    axes = sd.plot_heatmap(L, S5, groups=_groups(), sets=sets, samples=["a", "b"], ymin=-1, ymax=[8, 9],
                           vmax=10)
    assert isinstance(axes, np.ndarray) and axes.dtype == object and axes.shape == (3, 2)
    assert all(isinstance(ax, matplotlib.axes.Axes) for ax in axes.ravel())
    assert all(ax.figure is axes[0, 0].figure for ax in axes.ravel())
    order = sig.order_rows(L, S5, groups=_groups(), sets=sets)
    prof = sig.profiles(L, S5, groups=_groups(), sets=sets)
    for t in range(2):
        for j, name in enumerate(sets):
            cells, _ = _heat(axes[1 + j, t])
            np.testing.assert_allclose(cells, S5[order[name], t])
        curves = _curves(axes[0, t], 6)
        assert len(curves) == 2
        for j, name in enumerate(sets):
            want = prof[(prof["group"] == name) & (prof["track"] == f"track_{t}")]["mean"].to_numpy(dtype=float)
            hit = [ln for ln in curves if np.allclose(ln.get_ydata(), want)]
            assert len(hit) == 1, (t, name)
            assert _same_colour(hit[0].get_color(), _tab10(j))        # tab10 in block order
        assert axes[0, t].get_ylim() == pytest.approx((-1, [8, 9][t]))
        titles = {ax.get_title(loc=loc) for ax in axes[:, t] for loc in ("left", "center", "right")}
        assert ["a", "b"][t] in titles


def test_plot_heatmap_sort_and_colours():
    # catches: sort=None reordering rows, colors ignored, profile=False still drawing a profile row
    L = _loci(ROWS)
    axes = sd.plot_heatmap(L, S5, groups=_groups(), sort=None, colors={"up": "red", "down": "black"}, vmax=10)
    assert axes.shape == (3, 2)
    np.testing.assert_allclose(_heat(axes[1, 0])[0], S5[[0, 2, 4], 0])
    np.testing.assert_allclose(_heat(axes[2, 1])[0], S5[[1, 3], 1])
    colours = [ln.get_color() for ln in _curves(axes[0, 0], 6)]
    assert any(_same_colour(c, "red") for c in colours) and any(_same_colour(c, "black") for c in colours)
    axes = sd.plot_heatmap(L, S5, groups=_groups(), profile=False, vmax=10)
    assert axes.shape == (2, 2)
    order = sig.order_rows(L, S5, groups=_groups())
    np.testing.assert_allclose(_heat(axes[0, 1])[0], S5[order["up"], 1])
    axes = sd.plot_heatmap(L, S5, vmax=10)                            # one block of every row
    assert axes.shape == (2, 2)
    np.testing.assert_allclose(_heat(axes[1, 0])[0], S5[sig.order_rows(L, S5)["all"], 0])


def test_plot_heatmap_colour_scale():
    # catches: the old vmax=10 default, a percentile over rows not drawn, no fallback for an all-zero
    # track, per-track vmax / cmap not applied
    L = _loci(ROWS + [("chr2", 40, 50, ".")])
    S = np.zeros((6, 2, 6))
    S[:5, 0] = np.arange(30).reshape(5, 6) % 7                       # values 0..6 on the drawn rows
    S[0, 0, :3] = 8                                                   # the top three drawn values: 98th pct = 8
    S[5] = 100                                                        # row 5 is not drawn
    groups = {"top": np.array([0, 1, 2]), "bot": np.array([3, 4])}
    axes = sd.plot_heatmap(L, S, groups=groups)
    for j in (1, 2):
        assert _heat(axes[j, 0])[1].get_clim() == pytest.approx((0, 8))
        assert _heat(axes[j, 1])[1].get_clim() == pytest.approx((0, 1))   # 98th percentile 0 -> 1
    axes = sd.plot_heatmap(L, S, groups=groups, vmax=5)
    assert all(_heat(axes[j, t])[1].get_clim() == pytest.approx((0, 5)) for j in (1, 2) for t in (0, 1))
    axes = sd.plot_heatmap(L, S, groups=groups, vmax=[2, 3], cmap=["Reds", "Greens"])
    for t, (v, c) in enumerate(((2, "Reds"), (3, "Greens"))):
        m = _heat(axes[1, t])[1]
        assert m.get_clim() == pytest.approx((0, v)) and m.get_cmap().name == c


def test_plot_heatmap_empty_block_draws_nothing():
    # catches: an empty block raising (an empty percentile or an empty image), drawing an empty image or
    # a NaN profile line, or shifting the blocks after it
    L = _loci(ROWS)
    groups = {"up": np.array([0, 2, 4]), "none": np.zeros(5, dtype=bool), "down": np.array([1, 3])}
    axes = sd.plot_heatmap(L, S5, groups=groups)
    assert axes.shape == (4, 2)
    order = sig.order_rows(L, S5, groups=groups)
    prof = sig.profiles(L, S5, groups=groups)
    for t in range(2):
        ax = axes[2, t]
        assert not ax.images and not any(isinstance(c, matplotlib.collections.QuadMesh) for c in ax.collections)
        np.testing.assert_allclose(_heat(axes[1, t])[0], S5[order["up"], t])
        np.testing.assert_allclose(_heat(axes[3, t])[0], S5[order["down"], t])
        curves = _curves(axes[0, t], 6)
        assert len(curves) == 2
        for name in ("up", "down"):
            want = prof[(prof["group"] == name) & (prof["track"] == f"track_{t}")]["mean"].to_numpy(dtype=float)
            assert sum(np.allclose(ln.get_ydata(), want) for ln in curves) == 1


def test_plot_heatmap_given_axes():
    # catches: a new figure created although ax= was given, axes of the wrong shape accepted
    L = _loci(ROWS)
    fig, given = plt.subplots(3, 2, squeeze=False)
    n_figs = len(plt.get_fignums())
    out = sd.plot_heatmap(L, S5, groups=_groups(), vmax=10, ax=given)
    assert len(plt.get_fignums()) == n_figs
    assert out.shape == (3, 2) and all(out[i, j] is given[i, j] for i in range(3) for j in range(2))
    order = sig.order_rows(L, S5, groups=_groups())
    np.testing.assert_allclose(_heat(given[2, 1])[0], S5[order["down"], 1])
    with pytest.raises(ValueError):
        sd.plot_heatmap(L, S5, groups=_groups(), ax=given[:2])
    with pytest.raises(ValueError):
        sd.plot_heatmap(L, S5, groups=_groups(), profile=False, ax=given)
    plt.close(fig)


def test_plot_heatmap_errors():
    # catches: shapes and per-track arguments of the wrong length drawn silently
    L = _loci(ROWS)
    for bad in (dict(S=S5[:, 0]), dict(S=S5[:4]), dict(S=S5, groups=_groups(), sets=["up", "nope"]),
                dict(S=S5, samples=["only one"]), dict(S=S5, vmax=[1, 2, 3]), dict(S=S5, cmap=["Reds"] * 3),
                dict(S=S5, ymax=[1, 2, 3]), dict(S=S5, ymin=[0, 0, 0]), dict(S=S5, sort="mean")):
        S = bad.pop("S")
        with pytest.raises(ValueError):
            sd.plot_heatmap(L, S, **bad)
    with pytest.raises(TypeError):
        sd.plot_heatmap(L.to_pandas(), S5)


def _ticks(ax):
    ax.figure.canvas.draw()
    return [t.get_text() for t in ax.get_xticklabels()]


def test_profile_and_heatmap_tick_labels_agree():
    # catches: the two figures labelling the same window differently, height ignored
    L = _loci(ROWS)
    seen = []
    for h in (250, 500, 1500, 3000):
        p = _ticks(sd.plot_profiles(L, S5, height=h)[0])
        q = _ticks(sd.plot_heatmap(L, S5, height=h, vmax=10)[-1, 0])
        assert p == q and any(p), h
        seen.append(tuple(p))
        plt.close("all")
    assert len(set(seen)) == 4


# ── signal_draw.plot_profiles ─────────────────────────────────────────────────

# 4 rows, 2 tracks, 4 bins: block "a" (rows 0, 1) has curves [2, 3, 5, 5] and [1, 1, 2, 2],
# block "z" (rows 2, 3) has [0, 0, 0, 0] and [2, 2, 2, 2]; block "e" is empty
PS = np.array([[[1, 3, 5, 5], [0, 1, 2, 2]],
               [[3, 3, 5, 5], [2, 1, 2, 2]],
               [[0, 0, 0, 0], [4, 4, 4, 4]],
               [[0, 0, 0, 0], [0, 0, 0, 0]]], dtype=np.float64)
PGROUPS = {"a": np.array([0, 1]), "z": np.array([2, 3]), "e": np.zeros(4, dtype=bool)}


def test_plot_profiles_draws_profiles():
    # catches: the wrong track drawn, an empty block drawn as a zero line (2.0.1), the y top not the
    # 99th percentile of the curve or not 1 for an all-zero curve, a Figure returned
    L = _loci(ROWS[:4])
    axes = sd.plot_profiles(L, PS, groups=PGROUPS)
    assert isinstance(axes, np.ndarray) and axes.shape == (3,)
    assert all(isinstance(ax, matplotlib.axes.Axes) for ax in axes)
    prof = sig.profiles(L, PS, groups=PGROUPS)
    for j, name in enumerate(["a", "z"]):
        (ln,) = _curves(axes[j], 4)
        want = prof[(prof["group"] == name) & (prof["track"] == "track_0")]["mean"].to_numpy(dtype=float)
        np.testing.assert_allclose(ln.get_ydata(), want)
        assert _same_colour(ln.get_color(), _tab10(j))
    np.testing.assert_allclose(_curves(axes[0], 4)[0].get_ydata(), [2, 3, 5, 5])
    assert axes[0].get_ylim()[1] == pytest.approx(5)
    assert axes[1].get_ylim()[1] == pytest.approx(1)                 # all-zero curve
    assert _curves(axes[2], 4) == []                                  # empty block: nothing
    axes = sd.plot_profiles(L, PS, groups=PGROUPS, sets=["z", "a"], track=1, ylim=7, colors={"a": "red", "z": "blue"})
    assert axes.shape == (2,)
    np.testing.assert_allclose(_curves(axes[0], 4)[0].get_ydata(), [2, 2, 2, 2])
    np.testing.assert_allclose(_curves(axes[1], 4)[0].get_ydata(), [1, 1, 2, 2])
    assert _same_colour(_curves(axes[0], 4)[0].get_color(), "blue")
    assert _same_colour(_curves(axes[1], 4)[0].get_color(), "red")
    assert [ax.get_ylim()[1] for ax in axes] == pytest.approx([7, 7])


def test_plot_profiles_given_axes_and_errors():
    # catches: ax= ignored, a track out of range or an unchecked cube drawn silently
    L = _loci(ROWS[:4])
    fig, given = plt.subplots(1, 3)
    n_figs = len(plt.get_fignums())
    out = sd.plot_profiles(L, PS, groups=PGROUPS, ax=given)
    assert len(plt.get_fignums()) == n_figs and all(o is g for o, g in zip(out, given))
    np.testing.assert_allclose(_curves(given[0], 4)[0].get_ydata(), [2, 3, 5, 5])
    with pytest.raises(ValueError):
        sd.plot_profiles(L, PS, groups=PGROUPS, ax=given[:2])
    with pytest.raises(IndexError):
        sd.plot_profiles(L, PS, track=2)
    with pytest.raises(ValueError):
        sd.plot_profiles(L, PS[:, 0])
    with pytest.raises(ValueError):
        sd.plot_profiles(L, PS[:3])
    with pytest.raises(ValueError):
        sd.plot_profiles(L, PS, groups=PGROUPS, sets=["nope"])
    plt.close(fig)


# ── signal_draw.compare_heatmap ───────────────────────────────────────────────

A_ROWS = [("chr1", 1_000, 1_300, "+"), ("chr1", 3_000, 3_200, "-"), ("chr1", 5_000, 5_100, ".")]
B_ROWS = [("chr1", 3_100, 3_400, "."), ("chr1", 8_000, 8_300, "-"), ("chr2", 100, 200, ".")]
# a-only rows, then the rows of a overlapping b, then b-only rows
UNION = [A_ROWS[0], A_ROWS[2], A_ROWS[1], B_ROWS[1], B_ROWS[2]]
MASKS = {"A": [1, 1, 0, 0, 0], "common": [0, 0, 1, 0, 0], "B": [0, 0, 0, 1, 1]}


def _rows_of(L):
    sym = {0: ".", 1: "+", 2: "-"}
    return [(c, int(s), int(e), sym[int(d)]) for c, s, e, d in zip(L.chroms, L.starts, L.ends, L.strands)]


def test_compare_heatmap_with_a_cube():
    # catches: union rows out of block order, masks not matching the rows, the given cube altered without
    # tmm, replicate columns not averaged
    a, b = _loci(A_ROWS), _loci(B_ROWS)
    S = np.arange(5 * 2 * 4, dtype=float).reshape(5, 2, 4)
    axes, union, S2, groups = sd.compare_heatmap(a, b, [], S=S.copy(), normalize=False, vmax=10)
    assert isinstance(union, Loci) and _rows_of(union) == UNION
    assert list(groups) == ["A", "common", "B"]                        # union row order: a-only, common, b-only
    assert {k: v.astype(int).tolist() for k, v in groups.items()} == MASKS
    assert axes.shape == (4, 2)
    order = sig.order_rows(union, S, groups=groups, sets=["A", "common", "B"])
    for j, name in enumerate(["A", "common", "B"]):                       # default sets [a, common, b]
        np.testing.assert_allclose(_heat(axes[1 + j, 1])[0], S[order[name], 1])
    np.testing.assert_allclose(S2, S)
    axes, union, S3, groups = sd.compare_heatmap(a, b, [], S=S.copy(), normalize=False, samples={"x": [0, 1]},
                                                 a_name="left", b_name="right", common_name="both",
                                                 sets=["both", "left", "right"], vmax=10)
    assert axes.shape == (4, 1)
    assert list(groups) == ["left", "both", "right"]                   # union row order, not sets order
    assert groups["both"].astype(int).tolist() == MASKS["common"]
    np.testing.assert_allclose(S3[:, 0], S.mean(axis=1))
    order = sig.order_rows(union, S3, groups=groups, sets=["both", "left", "right"])
    np.testing.assert_allclose(_heat(axes[2, 0])[0], S3[order["left"], 0])     # blocks drawn in sets order
    np.testing.assert_allclose(_heat(axes[1, 0])[0], S3[order["both"], 0])


def test_compare_heatmap_reads_the_bigwigs(bw_path, bw2_path):
    # catches: the union read with other windows than signal's, minus rows unreversed, tmm skipped
    from test_signal import TRACK1, TRACK2, _brute
    a, b = _loci(A_ROWS), _loci(B_ROWS)
    _, union, S, _ = sd.compare_heatmap(a, b, [bw_path, bw2_path], n_bins=7, flank=100, normalize=False,
                                        vmax=10, signal_kw={"verbose": False, "workers": 1})
    want = _brute(UNION, [TRACK1, TRACK2], 7, 100, "mean", False)
    np.testing.assert_allclose(S, want, rtol=1e-5, atol=1e-4)
    # one track: its TMM factor is 1, so tmm only scales to a library of 1e6
    _, _, S, _ = sd.compare_heatmap(a, b, [bw2_path], n_bins=7, flank=100, normalize=True, vmax=10,
                                    signal_kw={"verbose": False, "workers": 1})
    one = want[:, 1:]
    np.testing.assert_allclose(S, one * 1e6 / one.mean(axis=2).sum(), rtol=1e-4)


def test_compare_heatmap_errors():
    # catches: non-Loci inputs, a chr / no-chr mismatch, a cube of the wrong height, per-column
    # arguments counted against tracks instead of merged columns
    a, b = _loci(A_ROWS), _loci(B_ROWS)
    S = np.ones((5, 4, 4))
    with pytest.raises(TypeError):
        sd.compare_heatmap(a.to_pandas(), b, [], S=S, normalize=False)
    with pytest.raises(TypeError):
        sd.compare_heatmap(a, b.to_pandas(), [], S=S, normalize=False)
    with pytest.raises(ValueError):
        sd.compare_heatmap(a, _loci([("1", 3_100, 3_400, ".")]), [], S=S, normalize=False)
    with pytest.raises(ValueError):
        sd.compare_heatmap(a, b, [], S=S[:4], normalize=False)
    merged = {"x": [0, 1], "y": [2, 3]}
    for kw in ({"cmap": ["Reds"] * 4}, {"vmax": [1, 2, 3, 4]}, {"ymax": [1, 2, 3, 4]}):
        with pytest.raises(ValueError):
            sd.compare_heatmap(a, b, [], S=S, samples=merged, normalize=False, **kw)


# ── signal_draw.group_mask ────────────────────────────────────────────────────

def test_group_mask_inputs():
    # catches: a mask copied, row numbers mis-set, strand used to match a Loci, the other Genome's
    # names not added
    L = _loci(ROWS)
    mask = np.array([True, False, False, True, False])
    assert sd.group_mask(L, mask) is mask
    assert sd.group_mask(L, np.array([0, 2])).tolist() == [True, False, True, False, False]
    assert sd.group_mask(L, [4]).tolist() == [False, False, False, False, True]
    other = Loci.from_records([("chr1", 20, 30, "-"), ("chr2", 20, 30, "+"), ("chr9", 0, 10, "."),
                               ("chr1", 0, 11, ".")], genome=Genome())
    got = sd.group_mask(L, other)
    assert got.dtype == bool and got.tolist() == [False, True, False, False, True]
    assert "chr9" in L.genome.names


def test_group_mask_errors():
    # catches: masks of the wrong length, row numbers out of range, frames read as intervals (2.0.1)
    L = _loci(ROWS)
    with pytest.raises(ValueError):
        sd.group_mask(L, np.array([True, False]))
    with pytest.raises(IndexError):
        sd.group_mask(L, np.array([0, 5]))
    with pytest.raises(TypeError):
        sd.group_mask(L, L.to_pandas())
    with pytest.raises(TypeError):
        sd.group_mask(L, "chr1:0-10")
    with pytest.raises(ValueError):
        sd.group_mask(L, Loci.from_records([("1", 0, 10, ".")], genome=Genome()))

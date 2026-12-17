"""Contacts: the cooler reader, measure on loops and joins, filters on the joined pairs and the anchor window.

Every expected value is worked out from a dense numpy matrix of the same pixels."""
import warnings

import numpy as np
import pytest

import genomeblocks as gb
from genomeblocks.backends.cooler import is_cooler, open_cooler, write_cool
from genomeblocks.contacts import observed_over_expected, rank_cutoff

from conftest import requires

RES = 5000
SIZES = {"chr1": 103_000, "chr2": 52_500}                   # 21 and 11 bins
NB = 32


@pytest.fixture(scope="module")
def pixels():
    rng = np.random.default_rng(1)
    b1, b2, c = rng.integers(0, NB, 500), rng.integers(0, NB, 500), rng.integers(1, 50, 500)
    w = rng.uniform(0.5, 1.5, NB)
    w[3] = np.nan                                            # one bin without a balancing weight
    dense = np.zeros((NB, NB))
    np.add.at(dense, (np.minimum(b1, b2), np.maximum(b1, b2)), c)
    dense = dense + np.triu(dense, 1).T
    return b1, b2, c, w, dense


@pytest.fixture(scope="module")
def cool(tmp_path_factory, pixels):
    b1, b2, c, w, _ = pixels
    d = tmp_path_factory.mktemp("cool")
    write_cool(d / "t.cool", SIZES, RES, b1, b2, c, weight=w)
    write_cool(f"{d / 't.mcool'}::resolutions/{RES}", SIZES, RES, b1, b2, c, weight=w)
    write_cool(f"{d / 't.mcool'}::resolutions/{2 * RES}", SIZES, 2 * RES, b1 // 2, b2 // 2, c)
    return d


def _bin(chrom, mid):
    return (0 if chrom == "chr1" else 21) + min(mid // RES, 20 if chrom == "chr1" else 10)


# ── the reader ───────────────────────────────────────────────────────────

def test_pixels_are_the_stored_counts_in_either_order(cool, pixels):
    dense, w = pixels[4], pixels[3]
    i, j = (x.ravel() for x in np.meshgrid(np.arange(NB), np.arange(NB)))
    with open_cooler(cool / "t.cool") as h:
        assert h.resolution == RES and h.resolutions == [RES] and h.chroms() == SIZES and h.n_bins == NB
        assert h.columns == ["weight"]
        assert np.array_equal(h.pixels(i, j), dense[i, j])
        assert np.allclose(h.pixels(i, j, balance=True), dense[i, j] * w[i] * w[j], equal_nan=True)
        assert np.isnan(h.pixels([3], [5], balance="weight")).all()
        assert np.isnan(h.pixels([-1, 2], [4, -1])).all() and len(h.pixels([], [])) == 0
        with pytest.raises(ValueError, match="no bin-table column 'KR'"):
            h.pixels([0], [1], balance="KR")
        with pytest.raises(ValueError, match="past the last one"):
            h.pixels([0], [NB])


@requires("cooler")
def test_the_writer_and_the_reader_agree_with_cooler(cool, pixels):
    import cooler
    clr = cooler.Cooler(str(cool / "t.cool"))
    assert np.array_equal(clr.matrix(balance=False)[:], pixels[4])
    assert clr.chromsizes.to_dict() == SIZES and clr.binsize == RES
    assert cooler.fileops.list_coolers(str(cool / "t.mcool")) == [f"/resolutions/{RES}", f"/resolutions/{2 * RES}"]
    wide = cooler.Cooler(f"{cool / 't.mcool'}::resolutions/{2 * RES}").matrix(balance=False)[:]
    i, j = (x.ravel() for x in np.meshgrid(np.arange(len(wide)), np.arange(len(wide))))
    with open_cooler(cool / "t.mcool", 2 * RES) as h:
        assert np.array_equal(h.pixels(i, j), wide[i, j])


def test_resolutions_and_what_is_not_a_cooler(cool, tmp_path):
    with pytest.raises(ValueError, match="several resolutions: pass resolution= one of 5000, 10000"):
        open_cooler(cool / "t.mcool")
    with pytest.raises(ValueError, match="no resolution 1000; the file holds 5000, 10000"):
        open_cooler(cool / "t.mcool", 1000)
    with pytest.raises(ValueError, match="a matrix at 5000 bp; resolution=10000"):
        open_cooler(cool / "t.cool", 10000)
    with open_cooler(f"{cool / 't.mcool'}::resolutions/10000") as h:
        assert h.resolution == 10000 and h.resolutions == [5000, 10000] and h.n_bins == 17
    (tmp_path / "x.cool").write_text("not hdf5")
    with pytest.raises(ValueError, match="not a .cool / .mcool file"):
        open_cooler(tmp_path / "x.cool")
    with pytest.raises(FileNotFoundError):
        open_cooler(tmp_path / "none.cool")
    assert is_cooler("a.mcool") and is_cooler("a.MCOOL::resolutions/5") and not is_cooler("a.bw") and not is_cooler(3)
    with pytest.raises(ValueError, match="holds a matrix already"):
        write_cool(f"{cool / 't.mcool'}::resolutions/{RES}", SIZES, RES, [0], [1], [1])


# ── measuring contacts on loops and joins ──────────────────────────────────

@pytest.fixture
def cell(cool):
    rng = np.random.default_rng(7)
    starts = np.sort(rng.choice(np.arange(0, 100_000, 100), 60, replace=False))
    cre = gb.Loci.from_records([("chr1", int(s), int(s) + 60) for s in starts[:45]]
                               + [("chr2", int(s) // 2, int(s) // 2 + 60) for s in starts[45:]]).sort()
    mid, chrom = cre.centers, cre.chroms
    rows = set()
    for i, j in np.sort(rng.integers(0, len(cre), (150, 2)), axis=1):    # a loop has no direction: one order
        if i != j:
            rows.add((chrom[i], int(mid[i]) // 1000 * 1000, int(mid[i]) // 1000 * 1000 + 1000,
                      chrom[j], int(mid[j]) // 1000 * 1000, int(mid[j]) // 1000 * 1000 + 1000))
    import pandas as pd
    frame = pd.DataFrame(sorted(rows), columns=["chrom1", "start1", "end1", "chrom2", "start2", "end2"])
    frame = frame[(frame.chrom1 != frame.chrom2) | (frame.start1 != frame.start2)].reset_index(drop=True)
    frame["score"] = np.arange(len(frame), dtype=float) + 1
    return cre, gb.Pairs.from_frame(frame), str(cool / "t.mcool")


def _bins(loci):
    return np.array([_bin(c, int(m)) for c, m in zip(loci.chroms, loci.centers)])


def _routes(j):
    """The joined pairs of a join of one table with itself, both orientations, and their bins."""
    t = j.collect()
    b = _bins(j._scope._step(j._pos[0].block).data)
    return t, b[t["loci"].to_numpy()], b[t["loci_2"].to_numpy()]


def test_a_cooler_path_is_a_contacts_handle(cool):
    h = gb.Contacts.read(str(cool / "t.mcool"))
    assert h.kind == "contacts (matrix)" and h.rule == {} and h.label == "t.mcool"
    with pytest.raises(TypeError, match="'t.mcool' is a contacts handle: it has no rows"):
        len(h)


def test_measure_on_a_join_is_the_pixel_of_the_two_midpoints(cell, pixels):
    cre, loops, path = cell
    dense, w = pixels[4], pixels[3]
    j = cre @ loops @ cre
    values = j.measure(path, resolution=RES)
    t, b1, b2 = _routes(j)
    assert len(t) > 100 and values.flags.writeable
    assert np.array_equal(values, dense[b1, b2])
    assert (b1 == b2).any() and np.isinf(t["d"]).any()                      # same-bin and trans pairs are read too
    assert np.allclose(j.measure(path, resolution=RES, balance=True), dense[b1, b2] * w[b1] * w[b2], equal_nan=True)
    assert not np.array_equal(j.measure(path, resolution=2 * RES), values)
    j["contact"] = values                                                   # a column of the join, summed like any other
    by_hand = np.bincount(t["loci"], values, len(cre))
    assert np.allclose(j.sum("contact"), by_hand) and "contact" in j.collect().columns
    m = j.array("contact")
    assert (m != m.T).nnz == 0 and np.allclose(m.sum(axis=1), by_hand)
    with pytest.raises(ValueError, match="'loci' meets itself only through pairs"):
        cre @ cre


def test_share_hands_each_pixel_out_once(cell, pixels):
    cre, loops, path = cell
    dense = pixels[4]
    j = cre @ loops @ cre
    shared = j.measure(path, resolution=RES, share=True)
    t, b1, b2 = _routes(j)
    once = (t["loci"] < t["loci_2"]).to_numpy()                             # each pair of rows once
    key = np.minimum(b1, b2) * NB + np.maximum(b1, b2)
    n = np.bincount(key[once], minlength=NB * NB)[key]
    assert (n > 1).any()
    assert np.allclose(shared, np.where(b1 == b2, 0.0, dense[b1, b2] / n))
    apart = once & (b1 != b2)
    lo, hi = np.unique(key[apart]) // NB, np.unique(key[apart]) % NB
    assert np.isclose(shared[once].sum(), dense[lo, hi].sum())             # every pixel once


def test_measure_on_loops_is_the_pixel_between_their_anchors(cell, pixels):
    cre, loops, path = cell
    dense = pixels[4]
    b = _bins(loops.anchors)
    loops["pixel"] = loops.measure(gb.Contacts.read(path, resolution=RES))
    assert np.array_equal(loops["pixel"], dense[b[loops.a], b[loops.b]])
    assert len(loops.where("pixel >= 20")) == int((dense[b[loops.a], b[loops.b]] >= 20).sum())


def test_rows_off_the_file_and_other_naming_styles(cool):
    cre = gb.Loci.from_records([("chr1", 100, 200), ("chr1", 50_000, 50_100), ("chrX", 5, 50)])
    loops = gb.Pairs.from_frame({"chrom1": ["chr1", "chr1"], "start1": [0, 0], "end1": [1000, 1000],
                                 "chrom2": ["chr1", "chrX"], "start2": [50_000, 0], "end2": [51_000, 1000]})
    j = cre @ loops @ cre
    with pytest.warns(UserWarning, match=r"1 pairs of rows have an end on chromosomes .*t\.cool lacks \(chrX\): they "
                                         r"get NaN") as got:
        j["contact"] = j.measure(str(cool / "t.cool"))
    assert [w.filename for w in got] == [__file__]
    assert np.isnan(j.collect()["contact"]).tolist() == [False, True, False, True]
    assert not np.isnan(j.sum("contact")).any()                             # NaN adds 0
    one = gb.Loci.from_records([("1", 100, 200), ("1", 50_000, 50_100)])
    links = gb.Pairs.from_frame({"chrom1": ["1"], "start1": [0], "end1": [1000],
                                 "chrom2": ["1"], "start2": [50_000], "end2": [51_000]})
    with pytest.raises(ValueError, match="another naming style"):
        (one @ links @ one).measure(str(cool / "t.cool"))


def test_measure_names_what_it_cannot_do(cell, bw_path):
    cre, loops, path = cell
    j = cre @ loops @ cre
    with pytest.raises(TypeError, match="unexpected keyword argument 'stat'"):
        j.measure(path, stat="max")
    with pytest.raises(TypeError, match="'t.mcool' is a contacts handle: it is read between two positions"):
        cre.measure(path)
    with pytest.raises(TypeError, match="unexpected keyword argument 'resolution'"):
        cre.measure(bw_path, resolution=RES)
    with pytest.raises(TypeError, match="'signal.bw' is a signal handle: it is read on rows"):
        j.measure(bw_path)
    with pytest.raises(ValueError, match="several resolutions"):
        j.measure(path)
    with pytest.raises(ValueError, match=r"a value per joined pair is read on a join of two steps; this join walks 3"):
        (cre @ cre.take([0, 1]) @ cre.take([2, 3])).measure(path, resolution=RES)


def _promoters(cre):
    return gb.Loci.from_records([(c, int(s) + 20, int(s) + 90) for c, s in zip(cre.chroms[::3], cre.starts[::3])])


def _joining(loops, la, lb, values, same):
    """{(row of a, row of b): the sum of values over the loops that join the two rows, each loop once}, by hand:
    one end of a loop overlaps the row of a and the other the row of b; a table with itself, both orders."""
    anchors = loops.anchors

    def meet(rows, e):
        return np.flatnonzero((rows.chroms == anchors.chroms[e]) & (rows.starts < anchors.ends[e])
                              & (anchors.starts[e] < rows.ends))
    out = {}
    for k, (e1, e2) in enumerate(zip(np.asarray(loops.a), np.asarray(loops.b))):
        pairs = {(i, j) for x, y in ((e1, e2), (e2, e1)) for i in meet(la, x) for j in meet(lb, y)}
        if same:
            pairs = {(i, j) for i, j in pairs if i != j}
        for p in pairs:
            out[p] = out.get(p, 0.0) + float(values[k])
    return out


def test_a_column_of_the_loops_is_summed_in_every_join_through_them(cell):
    cre, loops, path = cell
    pro = _promoters(cre)
    loops["pixel"] = v = loops.measure(path, resolution=RES)
    for b, same in ((cre, True), (pro, False)):
        t = (cre @ loops @ b).collect()
        got = dict(zip(zip(t["loci"].tolist(), t["loci_2"].tolist()), t["pixel"].tolist()))
        assert got == pytest.approx(_joining(loops, cre, b, v, same))
    cc = cre @ loops @ cre
    weighted = cre @ loops.pixel @ cre
    np.testing.assert_array_equal(weighted.sum(), cc.sum("pixel"))
    np.testing.assert_array_equal(weighted.array().toarray(), cc.array("pixel").toarray())
    t = cc.collect()
    strong = t[t["pixel"] >= 20]
    assert cc.where("pixel >= 20").rows().tolist() == sorted(set(strong["loci"]) | set(strong["loci_2"]))


def test_a_contacts_handle_states_its_rule_and_the_call_wins(cell, pixels):
    cre, loops, path = cell
    w = pixels[3]
    j = cre @ loops @ cre
    raw = j.measure(path, resolution=RES)
    np.testing.assert_array_equal(j.measure(gb.Contacts.read(path, resolution=RES)), raw)     # the rule of the handle
    np.testing.assert_array_equal(j.measure(gb.Contacts.read(path, resolution=RES), resolution=2 * RES),
                                  j.measure(gb.Contacts.read(path, resolution=2 * RES)))
    balanced = gb.Contacts.read(path, resolution=RES, balance=True)
    np.testing.assert_array_equal(j.measure(balanced, balance=False), raw)  # the call wins
    _, b1, b2 = _routes(j)
    assert np.allclose(j.measure(balanced), raw * w[b1] * w[b2], equal_nan=True)
    assert balanced.rule == {"resolution": RES, "balance": True}
    assert repr(balanced) == f"Contacts.read({path!r}, resolution={RES}, balance=True)"
    with pytest.raises(TypeError, match=r"flank= is an option of read pairs; t\.mcool is a contact matrix \(its options "
                                        r"are resolution=, balance= and share=\)"):
        gb.Contacts.read(path, flank=100)
    with pytest.raises(TypeError, match=r"resolution= is an option of a contact matrix; x\.pairs is read pairs"):
        gb.Contacts.read("x.pairs", resolution=RES)
    with pytest.raises(ValueError, match=r"gb\.Contacts\.read takes a contact matrix .* gb\.Signal\.read\(path\)"):
        gb.Contacts.read("x.bw")
    with pytest.raises(AttributeError, match="cannot be changed"):
        balanced.path = "other.mcool"


def test_a_handle_has_no_rows(cell):
    cre, loops, path = cell
    h = gb.Contacts.read(path)
    rowless = r"'t.mcool' is a contacts handle: it has no rows; read it onto rows with pairs\.measure\(handle\)"
    for ask in (lambda: len(h), lambda: h & cre, lambda: h - cre, lambda: cre @ h, lambda: h @ cre,
                lambda: h.where("x > 1"), lambda: h[0], lambda: list(h), lambda: cre @ loops @ h):
        with pytest.raises(TypeError, match=rowless):
            ask()
    with pytest.raises(TypeError, match="take a Loci, a Pairs"):
        cre & h


# ── columns of the joined pairs and filters on them ──────────────────────

def test_a_join_through_loops_carries_the_distance_of_its_two_rows(cell):
    cre, loops, path = cell
    t = (cre @ loops @ cre).collect(once=True)
    i, j = t["loci"].to_numpy(), t["loci_2"].to_numpy()
    cis = cre.chroms[i] == cre.chroms[j]
    assert np.array_equal(t["d"].to_numpy(), np.where(cis, np.abs(cre.centers[i] - cre.centers[j]), np.inf))
    assert {"score", "n", "d"} <= set(t.columns)


def test_where_filters_the_joined_pairs_on_their_columns(cell):
    cre, loops, path = cell
    cc = cre @ loops @ cre
    cc["contact"] = cc.measure(path, resolution=RES)
    t = cc.collect(once=True)
    keep = t[(t["d"] < 40_000) & (t["contact"] >= 10)]
    assert 0 < len(keep) < len(t)
    q = cc.where("d < 40000 and contact >= 10")
    assert sorted(q.rows()) == sorted(set(keep["loci"]) | set(keep["loci_2"]))
    assert len(q) == 2 * len(keep)                                          # each kept pair in both directions
    assert "@ pairs[d < 40000 and contact >= 10] @" in repr(q).splitlines()[0]
    row = int(keep["loci"].iloc[0])                                         # one row and its filtered partners
    partners = set(keep.loc[keep["loci"] == row, "loci_2"]) | set(keep.loc[keep["loci_2"] == row, "loci"])
    start = cre.where(f"start == {int(cre.starts[row])}")
    one = start @ loops @ cre
    one["contact"] = one.measure(path, resolution=RES)
    assert set(one.where("d < 40000 and contact >= 10").rows()) == set(one.where("d < 40000").where("contact >= 10")
                                                                       .rows()) == partners
    both = np.r_[keep["loci"], keep["loci_2"]]                              # reductions see the kept pairs only
    assert np.array_equal(q.count(), np.bincount(both, minlength=len(cre)))
    assert np.allclose(q.sum("contact"), np.bincount(both, np.r_[keep["contact"], keep["contact"]], len(cre)))
    routes = q.collect()
    assert len(routes) == 2 * len(keep) and (routes["d"] < 40_000).all() and (routes["contact"] >= 10).all()
    assert len(cc.where("d == inf")) == 2 * int(np.isinf(t["d"]).sum())    # trans pairs at an infinite distance
    linked = set(keep["loci"]) | set(keep["loci_2"])                        # & and - see the kept pairs only
    starts = {int(cre.starts[r]) for r in linked}
    assert set((cre & q).starts) == set((q & cre).starts) == starts
    assert set((cre - q).starts) == set((q - cre).starts) == set(cre.starts.tolist()) - starts


def test_a_pair_filter_names_what_it_cannot_do(cell):
    cre, loops, path = cell
    cc = cre @ loops @ cre
    with pytest.raises(ValueError, match=r"the pairs 'pairs' has no column 'hic'; it has 'score', 'n', 'd'"):
        cc.where("pairs.hic > 1")
    with pytest.raises(ValueError, match="one True / False per pair"):
        cc.where("pairs.d + 1")
    with pytest.raises(SyntaxError):
        cc.where("pairs.d <")
    with pytest.raises(TypeError, match=r"where\(\) takes an expression string, not int"):
        cc.where(3)
    with pytest.raises(ValueError, match="names columns of the joined pairs"):
        cc.where("pairs.d < 1e5 and start > 0")


# ── the anchor window ────────────────────────────────────────────────────

def test_resized_loops_meet_rows_within_a_window_of_the_end_midpoints():
    cre = gb.Loci.from_records([("chr1", 100, 200), ("chr1", 3000, 3100), ("chr1", 9000, 9100), ("chr1", 9400, 9500),
                                ("chr1", 20000, 20100), ("chr2", 100, 200)])
    #   ends: [0, 1000) mid 500;  [8000, 10000) mid 9000;  [8900, 9100) mid 9000;  [19000, 21000) mid 20000
    loops = gb.Pairs.from_frame({"chrom1": ["chr1", "chr1", "chr1"], "start1": [0, 0, 8900], "end1": [1000, 1000, 9100],
                                 "chrom2": ["chr1", "chr1", "chr1"], "start2": [8000, 8900, 19000],
                                 "end2": [10000, 9100, 21000], "score": [1.0, 2.0, 4.0]})

    def edges(r):
        t = (cre @ (loops if r is None else loops.resize(r, on_duplicate="first")) @ cre).collect(once=True)
        return {(i, j): (s, n) for i, j, s, n in zip(t["loci"], t["loci_2"], t["score"], t["n"])}

    # by interval overlap: row 0 meets [0, 1000); rows 2 and 3 meet [8000, 10000), row 2 meets [8900, 9100)
    assert edges(None) == {(0, 2): (3.0, 2), (0, 3): (1.0, 1), (2, 4): (4.0, 1)}
    # r = 150: windows [350, 650), [8850, 9150), [19850, 20150); row 0 [100, 200) is outside the first
    assert edges(150) == {(2, 4): (4.0, 1)}
    # resized, loops 0 and 1 have the same two ends and are one loop: on_duplicate="first" keeps loop 0 (score 1)
    # r = 400: windows [100, 900), [8600, 9400), [19600, 20400); row 3 starts at 9400 and stays outside
    assert edges(400) == {(0, 2): (1.0, 1), (2, 4): (4.0, 1)}
    # r = 3000: windows [0, 3500), [6000, 12000), [17000, 23000); rows 0 and 1 meet the first, 2 and 3 the second
    assert edges(3000) == {(0, 2): (1.0, 1), (0, 3): (1.0, 1), (1, 2): (1.0, 1), (1, 3): (1.0, 1), (2, 4): (4.0, 1),
                           (3, 4): (4.0, 1)}
    with pytest.raises(ValueError, match="two loops that resize"):
        loops.resize(150)                                                   # loops 1 and 2 become one


# ── joins as tables and arrays ───────────────────────────────────────────

def test_a_join_is_a_table_and_an_array(cell):
    cre, loops, path = cell
    cc = cre @ loops @ cre
    t = cc.collect()
    n = len(cre)
    m = cc.array()
    assert m.shape == (n, n) and m.nnz == len(t) and (m != m.T).nnz == 0 and m.max() == 1
    w = cc.array("score").toarray()
    assert np.array_equal(w[t["loci"], t["loci_2"]], t["score"]) and np.array_equal(w, w.T)
    with pytest.raises(ValueError, match="'nope' is not a column of any step"):
        cc.array("nope")
    cc["half"] = t["score"].to_numpy() / 2                                  # one value per joined pair, as collect()
    assert np.array_equal(cc.collect()["half"], t["score"] / 2)
    assert len(cc.where("half > 20")) == int((t["score"] / 2 > 20).sum())
    cc["half"] = np.zeros(len(t))                                           # replacing it refreshes the filter
    assert len(cc.where("half > 20")) == 0
    with pytest.raises(ValueError, match="one value per joined pair"):
        cc["half"] = [1.0]
    with pytest.raises(ValueError, match="without '.' or '`', so that where"):
        cc["a.b"] = np.zeros(len(t))
    points = gb.Loci.from_records([("chr1", int(s), int(s) + 1) for s in cre.starts[:5]])
    ab, ba = (points @ cre).collect(), (cre @ points).collect()
    assert ab["loci_2"].tolist() == sorted(ba["loci"].tolist()) and len(ab) == 5
    assert (cre @ points).array().shape == (n, 5) and (points @ cre).array().shape == (5, n)


# ── functions on contact columns ─────────────────────────────────────────

def test_observed_over_expected_divides_by_the_fit_on_distance():
    rng = np.random.default_rng(3)
    d = rng.integers(5_000, 2_000_000, 400).astype(float)
    value = 3e6 * d ** -0.9
    ratio, found = observed_over_expected(value, d, fit=True)
    assert np.allclose(ratio, 1.0, rtol=1e-4) and abs(found["alpha"] - 0.9) < 1e-4
    both = observed_over_expected(np.r_[2 * value, 4.0, 8.0, np.nan], np.r_[d, np.inf, np.inf, np.inf])
    assert np.allclose(both[:400], 1.0, rtol=1e-4) and both[400:].tolist() == [4 / 6, 8 / 6, 0.0]
    with pytest.warns(UserWarning, match="the power-law fit on distance failed: 2 cis edges"):
        assert observed_over_expected([1.0, 2.0, 3.0], [10.0, 20.0, np.inf]).tolist() == [0.0, 0.0, 1.0]
    with pytest.raises(ValueError, match="two 1-D arrays of one length"):
        observed_over_expected([1.0], [1.0, 2.0])


def test_rank_cutoff_keeps_the_values_beyond_the_bend():
    # 20 points, so no smoothing. Scaled to [0, 1] the slope first reaches 1 at the value 10:
    # (20 - 2) / 159 over two steps of 1 / 19 is 1.08, and one point earlier (10 - 1.93) / 159 gives 0.48.
    values = np.r_[np.linspace(1, 2, 15), [10, 20, 40, 80, 160]]
    shuffled = np.random.default_rng(0).permutation(len(values))
    cutoff, order = rank_cutoff(values[shuffled])
    assert cutoff == 5 and sorted(values[shuffled][order[:cutoff]]) == [10, 20, 40, 80, 160]
    assert values[shuffled][order].tolist() == sorted(values, reverse=True)
    assert rank_cutoff(np.r_[values, 0, -3])[0] == 5                        # only positive values are ranked
    # a steeper slope is reached later: (80 - 20) / 159 over two steps is 3.6 at 40, (160 - 80) / 159 over one 9.6 at 160
    assert rank_cutoff(values, slope=2.0)[0] == 3 and rank_cutoff(values, slope=8.0)[0] == 1
    with pytest.warns(UserWarning, match="no cut-off: 2 positive values"):
        assert rank_cutoff([0, 3, 1])[0] == 2
    with pytest.warns(UserWarning, match="the curve is flat"):
        assert rank_cutoff([2, 2, 2, 2])[0] == 0
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        assert rank_cutoff([2, 2, 2, 2], verbose=False)[0] == 0
    with pytest.raises(ValueError, match="ties must be 'split', 'keep' or 'drop'"):
        rank_cutoff(values, ties="first")
    with pytest.raises(ValueError, match="slope must be a positive number"):
        rank_cutoff(values, slope=0)


def test_ties_say_what_happens_to_equal_values_at_the_cut():
    # three 8s straddle the cut: the slope is 1 or more first at the 8 next to 40, (40 - 8) / 159 over two steps of
    # 1 / 20 is 2.0, and 0 or 0.38 at the other two
    values = np.r_[np.linspace(1, 2, 15), [8, 8, 8], [40, 80, 160]]
    shuffled = values[np.random.default_rng(1).permutation(len(values))]
    eights = np.flatnonzero(shuffled == 8)
    cutoff, order = rank_cutoff(shuffled)                                  # the default keeps the group whole
    assert cutoff == 6 and sorted(order[:cutoff]) == np.flatnonzero(shuffled >= 8).tolist()
    split, order_s = rank_cutoff(shuffled, ties="split")
    drop, order_d = rank_cutoff(shuffled, ties="drop")
    assert order_s.tolist() == order_d.tolist() == order.tolist()
    assert split == 4 and order_s[:split].tolist()[-1] == eights[0]       # split: the first 8 by row order
    assert sorted(order_d[:drop]) == np.flatnonzero(shuffled > 8).tolist()    # no 8: a threshold
    assert rank_cutoff(values)[0] == rank_cutoff(values, ties="keep")[0] == 6

"""A join as a matrix: ``a @ loops.w @ b``, ``array()``, ``sum(1)`` and ``sum(0)``.

The example is small enough to check by hand. Five loops on two chromosomes, three promoters and
three AR sites. Loop L4 is short: the promoter of geneC and the site ar3 each overlap both of its
ends, so a plain product of overlap tables would count it twice.

    loop   end 1           end 2            w    joins
    L1     chr1:80-110     chr1:550-580     5    geneA - ar1
    L2     chr1:320-350    chr1:810-840     3    geneB - ar2
    L3     chr1:610-640    chr1:900-940     1    ar1 - ar2 (no promoter)
    L4     chr2:150-200    chr2:200-250     2    geneC - ar3, both ends under both
    L5     chr1:400-440    chr1:670-710     4    geneB - ar1
"""
import numpy as np
import pandas as pd
import pytest

import genomeblocks as gb

W = np.array([[5, 0, 0],
              [4, 3, 0],
              [0, 0, 2]], float)


def frame(rows, names=("chrom", "start", "end")):
    return pd.DataFrame(rows, columns=list(names))


@pytest.fixture
def toy():
    pro = gb.Loci.from_frame(frame([("chr1", 60, 140), ("chr1", 330, 430), ("chr2", 160, 240)]))
    ar = gb.Loci.from_frame(frame([("chr1", 560, 700), ("chr1", 820, 930), ("chr2", 155, 245)]))
    loops = gb.Pairs.from_frame(frame(
        [("chr1", 80, 110, "chr1", 550, 580, 5.0),
         ("chr1", 320, 350, "chr1", 810, 840, 3.0),
         ("chr1", 610, 640, "chr1", 900, 940, 1.0),
         ("chr2", 150, 200, "chr2", 200, 250, 2.0),
         ("chr1", 400, 440, "chr1", 670, 710, 4.0)],
        ("chrom1", "start1", "end1", "chrom2", "start2", "end2", "w")))
    return pro, ar, loops


def test_the_matrix_of_a_weighted_join_counts_each_loop_once_per_pair(toy):
    pro, ar, loops = toy
    m = (pro @ loops.w @ ar).array()
    assert m.shape == (3, 3)
    assert np.array_equal(m.toarray(), W)                   # geneC - ar3 is 2, not 4


def test_without_a_weight_the_matrix_is_one_where_two_rows_are_joined(toy):
    pro, ar, loops = toy
    assert np.array_equal((pro @ loops @ ar).array().toarray(), (W > 0).astype(int))


def test_sum_by_axis_is_the_row_and_column_sum_of_the_matrix(toy):
    pro, ar, loops = toy
    j = pro @ loops.w @ ar
    assert np.array_equal(j.sum(1), W.sum(1))               # per promoter
    assert np.array_equal(j.sum(0), W.sum(0))               # per AR site
    assert isinstance(j.sum(1), np.ndarray)


def test_sum_without_a_column_sums_the_weight(toy):
    pro, ar, loops = toy
    weighted = (pro @ loops.w @ ar).sum()
    assert np.array_equal(weighted, (pro @ loops @ ar).sum("w")) and weighted.tolist() == [5.0, 7.0, 2.0]


def test_the_weight_can_be_named_when_the_matrix_is_asked_for(toy):
    pro, ar, loops = toy
    j = pro @ loops @ ar
    assert np.array_equal(j.array("w").toarray(), W) and np.array_equal(j.array("pairs.w").toarray(), W)
    assert np.array_equal(j.array("n").toarray(), (W > 0).astype(float))      # one loop per pair here


def test_a_table_joined_to_itself_gives_a_symmetric_matrix_with_an_empty_diagonal(toy):
    pro, ar, loops = toy
    m = (ar @ loops.w @ ar).array().toarray()
    assert np.array_equal(m, [[0, 1, 0], [1, 0, 0], [0, 0, 0]])     # L3 joins ar1 and ar2; L4 lies inside ar3


def test_the_matrix_has_the_rows_the_join_was_written_with(toy):
    pro, ar, loops = toy
    one = pro.where("start == 330") @ loops.w @ ar
    assert np.array_equal(one.array().toarray(), W[[1]])


def test_past_the_matrix_it_is_linear_algebra(toy):
    pro, ar, loops = toy
    m = (pro @ loops.w @ ar).array()
    strength = np.array([10.0, 100.0, 1000.0])              # one value per AR site
    assert np.array_equal(m @ strength, [50.0, 340.0, 2000.0])
    assert np.array_equal(m.T.toarray(), W.T)


def test_what_cannot_be_a_matrix_or_a_weight_raises(toy):
    pro, ar, loops = toy
    with pytest.raises(ValueError, match=r"'start' is a column of 2 steps of the join"):
        (pro @ loops @ ar).array("start")
    with pytest.raises(ValueError, match=r"sum\(1\)"):
        (pro @ loops.w @ ar).sum(2)
    with pytest.raises(TypeError, match="needs a column"):
        (pro @ loops @ ar).sum()
    with pytest.raises(AttributeError, match="no attribute 'nope'"):
        loops.nope
    with pytest.raises(AttributeError, match="no attribute 'start'"):
        (pro @ loops @ ar).start


def test_a_weighted_join_shows_its_weight_and_an_open_one_takes_a_pair_filter(toy):
    pro, ar, loops = toy
    assert repr(pro @ loops.w @ ar).startswith("Chain(loci @ pairs.w @ loci_2)")
    assert repr(pro @ loops.w).startswith("Chain(loci @ pairs.w)")
    assert repr(pro @ loops @ ar).startswith("Chain(loci @ pairs @ loci_2)")
    sites = gb.Loci.from_frame(frame([("chr1", 560, 700), ("chr1", 820, 930)]))      # ar1 and ar2
    strong = (sites @ loops).where("w >= 4")
    assert (pro & strong).starts.tolist() == [60, 330]                               # L1 and L5; L2 has w = 3
    assert len(strong @ pro) == 2


# ── how @ counts loops: each loop once for a pair of rows ──────────────────

def _oracle(X, Y, P, w, same):
    """M[x, y] = sum of w over the loops with one end on x and the other on y, each loop once;
    the diagonal is empty when X and Y are one table. Written out loop by loop."""
    A = P.anchors

    def meets(L):                                            # (rows, anchors): the row overlaps the anchor
        return ((L.chroms[:, None] == A.chroms[None, :]) & (L.starts[:, None] < A.ends[None, :])
                & (A.starts[None, :] < L.ends[:, None]))
    mx, my = meets(X), meets(Y)
    M = np.zeros((len(X), len(Y)))
    for k, (a, b) in enumerate(zip(P.a, P.b)):
        joins = np.outer(mx[:, a], my[:, b]) | np.outer(mx[:, b], my[:, a])
        if same:
            np.fill_diagonal(joins, False)
        M[joins] += w[k]
    return M


def _random(seed):
    """Rows of two tables and loops among them: long and short loops, loops whose two ends are one
    interval, and loops whose two ends lie under one row."""
    rng = np.random.default_rng(seed)

    def loci(n, lo, hi):
        s = rng.integers(0, 20_000, n)
        return gb.Loci.from_frame(frame([("chr1", int(a), int(a + w)) for a, w in zip(s, rng.integers(lo, hi, n))]),
                                  on_duplicate="first")
    s1, s2 = rng.integers(0, 20_000, 120), rng.integers(0, 20_000, 120)
    rows = [("chr1", int(a), int(a) + 100, "chr1", int(b), int(b) + 100) for a, b in zip(s1, s2)]
    rows += [("chr1", int(a), int(a) + 40, "chr1", int(a) + 40, int(a) + 80) for a in rng.integers(0, 20_000, 30)]
    rows += [("chr1", int(a), int(a) + 60, "chr1", int(a), int(a) + 60) for a in rng.integers(0, 20_000, 10)]
    loops = frame(rows, ("chrom1", "start1", "end1", "chrom2", "start2", "end2"))
    loops["w"] = rng.uniform(0.1, 10.0, len(loops))
    return loci(40, 50, 2_000), loci(30, 50, 2_000), gb.Pairs.from_frame(loops, on_duplicate="first")


def test_a_short_loop_under_two_wide_rows_counts_once():
    wide = gb.Loci.from_frame(frame([("chr1", 0, 1_000), ("chr1", 100, 900)]))
    other = gb.Loci.from_frame(frame([("chr1", 50, 950)]))
    loops = gb.Pairs.from_frame(frame([("chr1", 200, 300, "chr1", 400, 500, 2.5)],
                                      ("chrom1", "start1", "end1", "chrom2", "start2", "end2", "w")))
    assert np.array_equal((wide @ loops.w @ other).array().toarray(), [[2.5], [2.5]])
    assert np.array_equal((wide @ loops.w @ wide).array().toarray(), [[0, 2.5], [2.5, 0]])
    assert (wide @ loops @ other).collect()["n"].tolist() == [1, 1]


def test_a_loop_whose_two_ends_are_one_interval_counts_once():
    a = gb.Loci.from_frame(frame([("chr1", 0, 150), ("chr1", 120, 300)]))
    b = gb.Loci.from_frame(frame([("chr1", 180, 400)]))
    P = gb.Pairs.from_frame(frame([("chr1", 100, 200, "chr1", 100, 200, 7.0)],
                                  ("chrom1", "start1", "end1", "chrom2", "start2", "end2", "w")))
    assert len(P.anchors) == 1 and P.a.tolist() == P.b.tolist() == [0]
    assert np.array_equal((a @ P.w @ b).array().toarray(), [[7.0], [7.0]])
    assert np.array_equal((a @ P.w @ a).array().toarray(), [[0, 7.0], [7.0, 0]])   # no row with itself


def test_one_table_on_both_sides_is_symmetric_with_an_empty_diagonal():
    x, _, loops = _random(1)
    j = x @ loops.w @ x
    m = j.array().toarray()
    assert not m.diagonal().any() and np.array_equal(m, m.T)
    np.testing.assert_allclose(m, _oracle(x, x, loops, loops["w"], True), rtol=1e-12)
    assert np.array_equal(j.sum(1), j.sum(0))


def test_a_loop_given_in_both_orders_is_one_loop(tmp_path):
    path = tmp_path / "both.bedpe"
    path.write_text("chr1\t100\t200\tchr1\t5000\t5100\tl1\t3\nchr1\t5000\t5100\tchr1\t100\t200\tl1r\t5\n")
    with pytest.raises(ValueError, match="1 loop\\(s\\) repeat an earlier loop; the first is row 1"):
        gb.Pairs.read(str(path))
    a = gb.Loci.from_frame(frame([("chr1", 150, 160)]))
    b = gb.Loci.from_frame(frame([("chr1", 5050, 5060)]))
    loops = gb.Pairs.read(str(path), on_duplicate="first")
    assert np.array_equal((a @ loops.score @ b).array().toarray(), [[3.0]])     # the first row, not 3 + 5
    assert (a @ loops @ b).collect()["n"].tolist() == [1]


def test_the_sum_is_the_product_loop_by_loop_and_the_same_bits_every_time():
    (x, y, P), (x2, y2, P2) = _random(2), _random(2)
    m = (x @ P.w @ y).array()
    np.testing.assert_allclose(m.toarray(), _oracle(x, y, P, P["w"], False), rtol=1e-12)
    other = (x2 @ P2.w @ y2).array()
    assert np.array_equal(m.indptr, other.indptr) and np.array_equal(m.indices, other.indices)
    assert m.data.tobytes() == other.data.tobytes()
    t = (x @ P.w @ y).sum()
    assert t.tobytes() == (x @ P @ y).array("w").sum(axis=1).tobytes() == (x2 @ P2.w @ y2).sum().tobytes()


def test_the_array_is_a_sparse_array_where_star_is_element_wise(toy):
    import scipy.sparse as sp
    pro, ar, loops = toy
    C, a = (pro @ loops.w @ ar).array(), np.array([10.0, 100.0, 1000.0])
    assert isinstance(C, sp.csr_array)
    assert np.array_equal((C * a).toarray(), C.multiply(a).toarray())
    assert np.array_equal((C * a).toarray(), W * a)                          # each entry times its column's value
    assert np.array_equal(C @ a, W @ a) and (C @ a).shape == (3,)           # the matrix product, one value per row
    assert not np.array_equal((C * a).toarray().ravel()[:3], C @ a)
    assert C.sum(axis=1).shape == (3,)


def _mixed(seed):
    """Regions with a column of negative values and NaN, loops with such a pair column, and sites:
    some regions are joined to nothing."""
    rng = np.random.default_rng(seed)
    s = np.sort(rng.choice(np.arange(0, 30_000, 100), 40, replace=False))
    x = rng.normal(-2, 3, 40)
    x[rng.random(40) < .15] = np.nan
    a1, a2 = rng.integers(0, 30_000, 30), rng.integers(0, 30_000, 30)
    score = rng.normal(-1, 2, 30)
    score[rng.random(30) < .15] = np.nan
    t = rng.integers(0, 30_000, 25)
    y = rng.normal(0, 5, 25)
    y[rng.random(25) < .15] = np.nan
    cre = gb.Loci.from_frame(pd.DataFrame({"chrom": "chr1", "start": s, "end": s + 60, "x": x}), keep=True)
    loops = gb.Pairs.from_frame(pd.DataFrame(
        {"chrom1": "chr1", "start1": a1, "end1": a1 + 400, "chrom2": "chr1", "start2": a2, "end2": a2 + 400,
         "s": score}).drop_duplicates(["start1", "start2"]))
    snps = gb.Loci.from_frame(pd.DataFrame({"chrom": "chr1", "start": t, "end": t + 300, "y": y})
                              .drop_duplicates(["start"]), keep=True)
    return cre, loops, snps


def _by_hand(op, routes, start, keys, values, n):
    """``op`` over the distinct ``keys`` each row of ``start`` reaches in the routes, NaN left out."""
    d = routes.drop_duplicates([start] + keys)
    v = np.asarray(values(d), float)
    out = np.full(n, np.nan)
    for row in np.unique(d[start]):
        kept = v[(d[start] == row).to_numpy()]
        kept = kept[~np.isnan(kept)]
        if len(kept):
            out[row] = {"max": kept.max(), "min": kept.min(), "mean": kept.sum() / len(kept)}[op]
    return out


@pytest.mark.parametrize("op", ["max", "min", "mean"])
@pytest.mark.parametrize("seed", [0, 1, 2])
def test_max_min_and_mean_reduce_what_sum_adds(op, seed):
    cre, loops, snps = _mixed(seed)
    x, y, n = cre["x"], snps["y"], len(cre)
    j = cre @ loops @ cre
    routes = j.collect()
    joined = np.isin(np.arange(n), routes["loci"])
    assert not joined.all()                                  # some regions are joined to nothing

    def check(got, want):
        assert got.dtype == np.float64
        np.testing.assert_allclose(got, want, rtol=1e-12, equal_nan=True)
        assert np.isnan(got[~joined]).all()

    end = getattr(j, op)("loci_2.x")
    check(end, _by_hand(op, routes, "loci", ["loci_2"], lambda d: x[d["loci_2"]], n))
    pair = getattr(j, op)("s")
    check(pair, _by_hand(op, routes, "loci", ["loci_2"], lambda d: d["s"], n))
    np.testing.assert_array_equal(getattr(cre @ loops.s @ cre, op)(), pair)    # the weight
    expr = getattr(j, op)("loci_2.x * s")
    check(expr, _by_hand(op, routes, "loci", ["loci_2"], lambda d: x[d["loci_2"]] * d["s"], n))
    if op == "max":
        assert (np.nan_to_num(end, nan=np.inf) < 0).any()   # a maximum below 0 stays below 0

    long = cre @ loops @ cre @ snps
    lr = long.collect()
    for got, start, keys, values in [
            (getattr(long, op)("y", by="loci_2"), "loci_2", ["loci_3"], lambda d: y[d["loci_3"]]),
            (getattr(long, op)("s", by="loci_2"), "loci_2", ["loci"], lambda d: d["s"]),
            (getattr(long, op)("loci_2.x"), "loci", ["loci_2"], lambda d: x[d["loci_2"]])]:
        np.testing.assert_allclose(got, _by_hand(op, lr, start, keys, values, n), rtol=1e-12, equal_nan=True)

    C = (cre @ loops.s @ cre).array().toarray()
    for axis, dense in ((1, C), (0, C.T)):
        want = np.full(len(dense), np.nan)
        for i, row in enumerate(dense):
            stored = row[row != 0]
            if len(stored):
                want[i] = {"max": stored.max(), "min": stored.min(), "mean": stored.sum() / len(stored)}[op]
        np.testing.assert_allclose(getattr(cre @ loops.s @ cre, op)(axis), want, rtol=1e-12, equal_nan=True)


def test_max_reduces_the_weight_as_sum_does(toy):
    pro, ar, loops = toy
    j = pro @ loops.w @ ar
    assert j.max().tolist() == [5.0, 4.0, 2.0] and pro.top(1, j.max()).starts.tolist() == [60]   # geneA's loop of 5
    assert j.mean("loci_2.start * w").tolist() == [560 * 5.0, (560 * 4.0 + 820 * 3.0) / 2, 155 * 2.0]
    with pytest.raises(ValueError, match=r"max\(1\)"):
        j.max(2)


def test_a_join_times_an_array_is_the_product_of_its_array():
    cre, loops, snps = _mixed(3)
    rng = np.random.default_rng(3)
    n, k = len(cre), len(snps)
    for j in (cre @ loops @ cre, cre @ loops.s @ cre, cre @ snps):
        C = j.array()
        right, left = rng.normal(size=C.shape[1]), rng.normal(size=C.shape[0])
        assert np.array_equal(j @ right, C @ right) and (j @ right).shape == (C.shape[0],)
        assert np.array_equal(left @ j, left @ C) and (left @ j).shape == (C.shape[1],)
        assert np.array_equal(j @ list(right), C @ right) and np.array_equal(j @ pd.Series(right), C @ right)
        two = rng.normal(size=(C.shape[1], 3))
        assert np.array_equal(j @ two, C @ two) and (j @ two).shape == (C.shape[0], 3)
    nan = np.zeros(n)
    nan[0] = np.nan
    j = cre @ loops @ cre
    assert np.isnan(j @ nan).sum() == (j.array()[:, [0]].toarray() != 0).sum()   # NaN stays where it is used
    pd.testing.assert_frame_equal(pd.DataFrame(np.asarray(j)), pd.DataFrame(j.to_pandas().to_numpy()))  # the table
    with pytest.raises(ValueError, match=r"'loci' is one object, so write the join: a @ b @ values"):
        cre @ np.ones(n)
    with pytest.raises(ValueError, match=r"one value per row of 'loci_2', the step the join ends on, which has "
                                         rf"{n} rows; got {n - 1}"):
        j @ np.ones(n - 1)
    with pytest.raises(ValueError, match=r"one value per row of 'loci'.* got 2"):
        np.ones(2) @ (snps @ cre)
    assert k > 2
    with pytest.raises(TypeError, match="values is a numeric array"):
        j @ np.array(["a"] * n)
    with pytest.raises(TypeError, match="@ takes a Loci, a Pairs, a Genes, a gb.Block, a Locus or a region string, "
                                        "not tuple"):
        j @ ("loops", "s > 1")

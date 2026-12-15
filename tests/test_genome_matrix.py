"""A join as a matrix: ``a @ genome.loops.w @ b``, ``array()``, ``sum(1)`` and ``sum(0)``.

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
def genome():
    c = gb.Genome("toy")
    c.add("promoters", gb.Loci.from_frame(frame([("chr1", 60, 140), ("chr1", 330, 430), ("chr2", 160, 240)])))
    c.add("ar", gb.Loci.from_frame(frame([("chr1", 560, 700), ("chr1", 820, 930), ("chr2", 155, 245)])))
    c.add("loops", gb.Pairs.from_frame(frame(
        [("chr1", 80, 110, "chr1", 550, 580, 5.0),
         ("chr1", 320, 350, "chr1", 810, 840, 3.0),
         ("chr1", 610, 640, "chr1", 900, 940, 1.0),
         ("chr2", 150, 200, "chr2", 200, 250, 2.0),
         ("chr1", 400, 440, "chr1", 670, 710, 4.0)],
        ("chrom1", "start1", "end1", "chrom2", "start2", "end2", "w"))))
    return c


def test_the_matrix_of_a_weighted_join_counts_each_loop_once_per_pair(genome):
    m = (genome.promoters @ genome.loops.w @ genome.ar).array()
    assert m.shape == (3, 3)
    assert np.array_equal(m.toarray(), W)                   # geneC - ar3 is 2, not 4


def test_without_a_weight_the_matrix_is_one_where_two_rows_are_joined(genome):
    m = (genome.promoters @ genome.loops @ genome.ar).array()
    assert np.array_equal(m.toarray(), (W > 0).astype(int))


def test_sum_by_axis_is_the_row_and_column_sum_of_the_matrix(genome):
    j = genome.promoters @ genome.loops.w @ genome.ar
    assert np.array_equal(j.sum(1), W.sum(1))               # per promoter
    assert np.array_equal(j.sum(0), W.sum(0))               # per AR site
    assert isinstance(j.sum(1), np.ndarray)


def test_sum_without_a_column_sums_the_weight_and_gives_rows_of_the_left_block(genome):
    j = genome.promoters @ genome.loops.w @ genome.ar
    weighted, named = j.sum().to_pandas(), (genome.promoters @ genome.loops @ genome.ar).sum("loops.w").to_pandas()
    assert weighted.equals(named)
    assert weighted["loops_w"].tolist() == [5.0, 7.0, 2.0]


def test_the_weight_can_be_named_when_the_matrix_is_asked_for(genome):
    j = genome.promoters @ genome.loops @ genome.ar
    assert np.array_equal(j.array("loops.w").toarray(), W)
    assert np.array_equal(j.array("loops.n").toarray(), (W > 0).astype(float))     # one loop per pair here


def test_a_block_joined_to_itself_gives_a_symmetric_matrix_with_an_empty_diagonal(genome):
    m = (genome.ar @ genome.loops.w @ genome.ar).array().toarray()
    assert np.array_equal(m, [[0, 1, 0], [1, 0, 0], [0, 0, 0]])     # L3 joins ar1 and ar2; L4 lies inside ar3


def test_the_matrix_keeps_the_rows_the_join_was_written_with(genome):
    one = genome.promoters.where("start == 330") @ genome.loops.w @ genome.ar
    assert np.array_equal(one.array().toarray(), W * np.array([[0], [1], [0]]))


def test_past_the_matrix_it_is_linear_algebra(genome):
    m = (genome.promoters @ genome.loops.w @ genome.ar).array()
    strength = np.array([10.0, 100.0, 1000.0])              # one value per AR site
    assert np.array_equal(m @ strength, [50.0, 340.0, 2000.0])
    assert np.array_equal(m.T.toarray(), W.T)


def test_what_cannot_be_a_matrix_or_a_weight_raises(genome):
    with pytest.raises(ValueError, match="names both ends"):
        (genome.promoters @ genome.loops.w).array()
    with pytest.raises(ValueError, match="Rows of one block"):
        genome.promoters.array()
    with pytest.raises(ValueError, match="column of the pairs"):
        (genome.promoters @ genome.loops @ genome.ar).array("start")
    with pytest.raises(ValueError, match=r"sum\(1\)"):
        (genome.promoters @ genome.loops.w @ genome.ar).sum(2)
    with pytest.raises(TypeError, match="needs a column"):
        (genome.promoters @ genome.loops @ genome.ar).sum()
    with pytest.raises(AttributeError, match="no attribute 'nope'"):
        genome.loops.nope
    with pytest.raises(AttributeError, match="weighs a join written on the block itself, genome.loops.w"):
        genome.loops.where("w > 3").w


def test_a_weighted_join_shows_its_weight_and_an_open_one_takes_a_pair_filter(genome):
    assert repr(genome.promoters @ genome.loops.w @ genome.ar).startswith("Chain(toy: promoters @ loops.w @ ar)")
    assert repr(genome.promoters @ genome.loops.w).startswith("Chain(toy: promoters @ loops.w)")
    assert repr(genome.promoters @ genome.loops @ genome.ar).startswith("Chain(toy: promoters @ loops @ ar)")
    sites = gb.Loci.from_frame(frame([("chr1", 560, 700), ("chr1", 820, 930)]))      # ar1 and ar2, not a block
    strong = (sites @ genome.loops).where("loops.w >= 4")
    assert (genome.promoters & strong).to_pandas()["start"].tolist() == [60, 330]    # L1 and L5; L2 has w = 3
    assert len(strong @ genome.promoters) == 2
    with pytest.raises(ValueError, match="names no column of the pairs"):
        (sites @ genome.loops).where("start > 600")
    with pytest.raises(AttributeError, match=r"named in array\('ar.start'\)"):
        (genome.promoters @ genome.loops @ genome.ar).start


# ── how @ counts loops: each loop once for a pair of rows ──────────────────

def _oracle(X, Y, P, w, same):
    """M[x, y] = sum of w over the loops with one end on x and the other on y, each loop once;
    the diagonal is empty when X and Y are one block. Written out loop by loop."""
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


def _random_genome(seed):
    """Rows of two blocks and loops among them: long and short loops, loops whose two ends are one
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
    c = gb.Genome("random")
    c.add("x", loci(40, 50, 2_000))
    c.add("y", loci(30, 50, 2_000))
    c.add("loops", gb.Pairs.from_frame(loops, on_duplicate="first"))
    return c


def test_a_short_loop_under_two_wide_rows_counts_once():
    c = gb.Genome("short")
    c.add("wide", gb.Loci.from_frame(frame([("chr1", 0, 1_000), ("chr1", 100, 900)])))
    c.add("other", gb.Loci.from_frame(frame([("chr1", 50, 950)])))
    c.add("loops", gb.Pairs.from_frame(frame([("chr1", 200, 300, "chr1", 400, 500, 2.5)],
                                             ("chrom1", "start1", "end1", "chrom2", "start2", "end2", "w"))))
    assert np.array_equal((c.wide @ c.loops.w @ c.other).array().toarray(), [[2.5], [2.5]])
    assert np.array_equal((c.wide @ c.loops.w @ c.wide).array().toarray(), [[0, 2.5], [2.5, 0]])
    assert c.edges("wide", "other", "loops")["n"].tolist() == [1, 1]


def test_a_loop_whose_two_ends_are_one_interval_counts_once():
    c = gb.Genome("self")
    c.add("a", gb.Loci.from_frame(frame([("chr1", 0, 150), ("chr1", 120, 300)])))
    c.add("b", gb.Loci.from_frame(frame([("chr1", 180, 400)])))
    P = gb.Pairs.from_frame(frame([("chr1", 100, 200, "chr1", 100, 200, 7.0)],
                                  ("chrom1", "start1", "end1", "chrom2", "start2", "end2", "w")))
    assert len(P.anchors) == 1 and P.a.tolist() == P.b.tolist() == [0]
    c.add("loops", P)
    assert np.array_equal((c.a @ c.loops.w @ c.b).array().toarray(), [[7.0], [7.0]])
    assert np.array_equal((c.a @ c.loops.w @ c.a).array().toarray(), [[0, 7.0], [7.0, 0]])   # no row with itself


def test_one_block_on_both_sides_is_symmetric_with_an_empty_diagonal():
    c = _random_genome(1)
    m = (c.x @ c.loops.w @ c.x).array().toarray()
    assert not m.diagonal().any() and np.array_equal(m, m.T)
    np.testing.assert_allclose(m, _oracle(c.data("x"), c.data("x"), c.data("loops"), c.data("loops")["w"], True),
                               rtol=1e-12)
    j = c.x @ c.loops.w @ c.x
    assert np.array_equal(j.sum(1), j.sum(0))


def test_a_loop_given_in_both_orders_is_one_loop(tmp_path):
    path = tmp_path / "both.bedpe"
    path.write_text("chr1\t100\t200\tchr1\t5000\t5100\tl1\t3\nchr1\t5000\t5100\tchr1\t100\t200\tl1r\t5\n")
    with pytest.raises(ValueError, match="1 loop\\(s\\) repeat an earlier loop; the first is row 1"):
        gb.Pairs.read(str(path))
    c = gb.Genome("both")
    c.add("a", gb.Loci.from_frame(frame([("chr1", 150, 160)])))
    c.add("b", gb.Loci.from_frame(frame([("chr1", 5050, 5060)])))
    c.add("loops", gb.Pairs.read(str(path), on_duplicate="first"))
    assert np.array_equal((c.a @ c.loops.score @ c.b).array().toarray(), [[3.0]])     # the first row, not 3 + 5
    assert c.edges("a", "b", "loops")["n"].tolist() == [1]


def test_the_sum_is_the_product_loop_by_loop_and_the_same_bits_every_time():
    c, again = _random_genome(2), _random_genome(2)
    P = c.data("loops")
    m = (c.x @ c.loops.w @ c.y).array()
    np.testing.assert_allclose(m.toarray(), _oracle(c.data("x"), c.data("y"), P, P["w"], False), rtol=1e-12)
    other = (again.x @ again.loops.w @ again.y).array()
    assert np.array_equal(m.indptr, other.indptr) and np.array_equal(m.indices, other.indices)
    assert m.data.tobytes() == other.data.tobytes()
    t = (c.x @ c.loops.w @ c.y).sum().to_pandas()
    rowsum = c.array("x", "y", "loops", weight="w").sum(axis=1)
    assert t["loops_w"].to_numpy().tobytes() == rowsum[t["row"].to_numpy()].tobytes()
    assert (again.x @ again.loops.w @ again.y).sum().to_pandas()["loops_w"].to_numpy().tobytes() == \
        t["loops_w"].to_numpy().tobytes()


def test_the_array_is_a_sparse_array_where_star_is_element_wise(genome):
    import scipy.sparse as sp
    j = genome.promoters @ genome.loops.w @ genome.ar
    C, a = j.array(), np.array([10.0, 100.0, 1000.0])
    assert isinstance(C, sp.csr_array) and isinstance(genome.array("promoters", "ar", "loops"), sp.csr_array)
    assert np.array_equal((C * a).toarray(), C.multiply(a).toarray())
    assert np.array_equal((C * a).toarray(), W * a)                          # each entry times its column's value
    assert np.array_equal(C @ a, W @ a) and (C @ a).shape == (3,)           # the matrix product, one value per row
    assert not np.array_equal((C * a).toarray().ravel()[:3], C @ a)
    assert C.sum(axis=1).shape == (3,)


def _mixed_genome(seed):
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
    g = gb.Genome("mixed")
    g.add("cre", gb.Loci.from_frame(pd.DataFrame({"chrom": "chr1", "start": s, "end": s + 60, "x": x}), keep=True))
    g.add("loops", gb.Pairs.from_frame(pd.DataFrame(
        {"chrom1": "chr1", "start1": a1, "end1": a1 + 400, "chrom2": "chr1", "start2": a2, "end2": a2 + 400,
         "s": score}).drop_duplicates(["start1", "start2"])))
    g.add("snps", gb.Loci.from_frame(pd.DataFrame({"chrom": "chr1", "start": t, "end": t + 300, "y": y})
                                     .drop_duplicates(["start"]), keep=True))
    return g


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
    g = _mixed_genome(seed)
    x, y, n = g.cre.column("x"), g.snps.column("y"), len(g.cre)
    j = g.cre @ g.loops @ g.cre
    routes = j.collect()
    joined = np.isin(np.arange(n), routes["cre"])
    assert not joined.all()                                  # some regions are joined to nothing

    def check(got, want):
        assert got.dtype == np.float64
        np.testing.assert_allclose(got, want, rtol=1e-12, equal_nan=True)
        assert np.isnan(got[~joined]).all()

    end = getattr(j, op)("x").column("x")
    check(end, _by_hand(op, routes, "cre", ["cre_2"], lambda d: x[d["cre_2"]], n))
    pair = getattr(j, op)("loops.s").column("loops_s")
    check(pair, _by_hand(op, routes, "cre", ["cre_2"], lambda d: d["loops.s"], n))
    np.testing.assert_array_equal(getattr(g.cre @ g.loops.s @ g.cre, op)().column("loops_s"), pair)   # the weight
    expr = getattr(j, op)("cre_2.x * loops.s", name="e").column("e")
    check(expr, _by_hand(op, routes, "cre", ["cre_2"], lambda d: x[d["cre_2"]] * d["loops.s"], n))
    if op == "max":
        assert (np.nan_to_num(end, nan=np.inf) < 0).any()   # a maximum below 0 stays below 0

    long = g.cre @ g.loops @ g.cre @ g.snps
    lr = long.collect()
    for got, column, start, keys, values in [
            (getattr(long, op)("y", by="cre_2"), "y", "cre_2", ["snps"], lambda d: y[d["snps"]]),
            (getattr(long, op)("loops.s", by="cre_2"), "loops_s", "cre_2", ["cre"], lambda d: d["loops.s"]),
            (getattr(long, op)("cre_2.x"), "cre_2_x", "cre", ["cre_2"], lambda d: x[d["cre_2"]])]:
        want = _by_hand(op, lr, start, keys, values, n)[got.rows()]        # the rows of the block it reduces on
        np.testing.assert_allclose(got.column(column), want, rtol=1e-12, equal_nan=True)

    C = (g.cre @ g.loops.s @ g.cre).array().toarray()
    for axis, dense in ((1, C), (0, C.T)):
        want = np.full(len(dense), np.nan)
        for i, row in enumerate(dense):
            stored = row[row != 0]
            if len(stored):
                want[i] = {"max": stored.max(), "min": stored.min(), "mean": stored.sum() / len(stored)}[op]
        np.testing.assert_allclose(getattr(g.cre @ g.loops.s @ g.cre, op)(axis), want, rtol=1e-12, equal_nan=True)


def test_max_names_its_column_as_sum_does_and_top_follows_it(genome):
    j = genome.promoters @ genome.loops.w @ genome.ar
    assert j.max().columns == j.sum().columns
    assert j.max().top(1).rows().tolist() == [0]             # geneA: its loop of 5 is the strongest
    with pytest.raises(ValueError, match="needs name="):
        j.mean("ar.start * loops.w")
    with pytest.raises(ValueError, match=r"max\(1\)"):
        j.max(2)
    with pytest.raises(ValueError, match="Rows of one block have nothing to count"):
        genome.promoters.min("start")


def test_a_join_times_an_array_is_the_product_of_its_array():
    g = _mixed_genome(3)
    rng = np.random.default_rng(3)
    n, k = len(g.cre), len(g.snps)
    for j in (g.cre @ g.loops @ g.cre, g.cre @ g.loops.s @ g.cre, g.cre @ g.loops @ g.cre.x, g.cre @ g.snps.y):
        C = j.array()
        right, left = rng.normal(size=C.shape[1]), rng.normal(size=C.shape[0])
        assert np.array_equal(j @ right, C @ right) and (j @ right).shape == (C.shape[0],)
        assert np.array_equal(left @ j, left @ C) and (left @ j).shape == (C.shape[1],)
        assert np.array_equal(j @ list(right), C @ right) and np.array_equal(j @ pd.Series(right), C @ right)
        two = rng.normal(size=(C.shape[1], 3))
        assert np.array_equal(j @ two, C @ two) and (j @ two).shape == (C.shape[0], 3)
    nan = np.zeros(n)
    nan[0] = np.nan
    j = g.cre @ g.loops @ g.cre
    assert np.isnan(j @ nan).sum() == (j.array()[:, [0]].toarray() != 0).sum()   # NaN stays where it is used
    pd.testing.assert_frame_equal(pd.DataFrame(np.asarray(j)), pd.DataFrame(j.to_pandas().to_numpy()))  # the table
    with pytest.raises(ValueError, match=r"'cre' is the rows of one block, so write the join: genome.a @ genome.b"):
        g.cre @ np.ones(n)
    with pytest.raises(ValueError, match=r"one value per row of 'cre_2', the block the join ends on, which has "
                                         rf"{n} rows; got {n - 1}"):
        j @ np.ones(n - 1)
    with pytest.raises(ValueError, match=r"one value per row of 'snps'.* got 2"):
        np.ones(2) @ (g.snps @ g.cre)
    assert k > 2
    with pytest.raises(TypeError, match="values is a numeric array"):
        j @ np.array(["a"] * n)
    with pytest.raises(TypeError, match="take a block of the genome, a chain or a Loci, not tuple"):
        j @ ("loops", "s > 1")

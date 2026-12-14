"""A join as a matrix: ``a @ genome.loops.w @ b``, ``matrix()``, ``sum(1)`` and ``sum(0)``.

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
    m = (genome.promoters @ genome.loops.w @ genome.ar).matrix()
    assert m.shape == (3, 3)
    assert np.array_equal(m.toarray(), W)                   # geneC - ar3 is 2, not 4


def test_without_a_weight_the_matrix_is_one_where_two_rows_are_joined(genome):
    m = (genome.promoters @ genome.loops @ genome.ar).matrix()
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
    assert np.array_equal(j.matrix("loops.w").toarray(), W)
    assert np.array_equal(j.matrix("loops.n").toarray(), (W > 0).astype(float))     # one loop per pair here


def test_a_block_joined_to_itself_gives_a_symmetric_matrix_with_an_empty_diagonal(genome):
    m = (genome.ar @ genome.loops.w @ genome.ar).matrix().toarray()
    assert np.array_equal(m, [[0, 1, 0], [1, 0, 0], [0, 0, 0]])     # L3 joins ar1 and ar2; L4 lies inside ar3


def test_the_matrix_keeps_the_rows_the_join_was_written_with(genome):
    one = genome.promoters.where("start == 330") @ genome.loops.w @ genome.ar
    assert np.array_equal(one.matrix().toarray(), W * np.array([[0], [1], [0]]))


def test_past_the_matrix_it_is_linear_algebra(genome):
    m = (genome.promoters @ genome.loops.w @ genome.ar).matrix()
    strength = np.array([10.0, 100.0, 1000.0])              # one value per AR site
    assert np.array_equal(m @ strength, [50.0, 340.0, 2000.0])
    assert np.array_equal(m.T.toarray(), W.T)


def test_what_cannot_be_a_matrix_or_a_weight_raises(genome):
    with pytest.raises(ValueError, match="names both ends"):
        (genome.promoters @ genome.loops.w).matrix()
    with pytest.raises(ValueError, match="Rows of one block"):
        genome.promoters.matrix()
    with pytest.raises(ValueError, match="column of the pairs"):
        (genome.promoters @ genome.loops @ genome.ar).matrix("start")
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
    with pytest.raises(AttributeError, match=r"named in matrix\('ar.start'\)"):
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
    assert np.array_equal((c.wide @ c.loops.w @ c.other).matrix().toarray(), [[2.5], [2.5]])
    assert np.array_equal((c.wide @ c.loops.w @ c.wide).matrix().toarray(), [[0, 2.5], [2.5, 0]])
    assert c.edges("wide", "other", "loops")["n"].tolist() == [1, 1]


def test_a_loop_whose_two_ends_are_one_interval_counts_once():
    c = gb.Genome("self")
    c.add("a", gb.Loci.from_frame(frame([("chr1", 0, 150), ("chr1", 120, 300)])))
    c.add("b", gb.Loci.from_frame(frame([("chr1", 180, 400)])))
    P = gb.Pairs.from_frame(frame([("chr1", 100, 200, "chr1", 100, 200, 7.0)],
                                  ("chrom1", "start1", "end1", "chrom2", "start2", "end2", "w")))
    assert len(P.anchors) == 1 and P.a.tolist() == P.b.tolist() == [0]
    c.add("loops", P)
    assert np.array_equal((c.a @ c.loops.w @ c.b).matrix().toarray(), [[7.0], [7.0]])
    assert np.array_equal((c.a @ c.loops.w @ c.a).matrix().toarray(), [[0, 7.0], [7.0, 0]])   # no row with itself


def test_one_block_on_both_sides_is_symmetric_with_an_empty_diagonal():
    c = _random_genome(1)
    m = (c.x @ c.loops.w @ c.x).matrix().toarray()
    assert not m.diagonal().any() and np.array_equal(m, m.T)
    np.testing.assert_allclose(m, _oracle(c.data("x"), c.data("x"), c.data("loops"), c.data("loops")["w"], True),
                               rtol=1e-12)
    j = c.x @ c.loops.w @ c.x
    assert np.array_equal(j.sum(1), j.sum(0))


def test_a_loop_given_in_both_orders_is_one_loop(tmp_path):
    path = tmp_path / "both.bedpe"
    path.write_text("chr1\t100\t200\tchr1\t5000\t5100\tl1\t3\nchr1\t5000\t5100\tchr1\t100\t200\tl1r\t5\n")
    with pytest.raises(ValueError, match="1 loop\\(s\\) repeat an earlier loop; the first is row 1"):
        gb.Pairs.make(str(path))
    c = gb.Genome("both")
    c.add("a", gb.Loci.from_frame(frame([("chr1", 150, 160)])))
    c.add("b", gb.Loci.from_frame(frame([("chr1", 5050, 5060)])))
    c.add("loops", gb.Pairs.make(str(path), on_duplicate="first"))
    assert np.array_equal((c.a @ c.loops.score @ c.b).matrix().toarray(), [[3.0]])     # the first row, not 3 + 5
    assert c.edges("a", "b", "loops")["n"].tolist() == [1]


def test_the_sum_is_the_product_loop_by_loop_and_the_same_bits_every_time():
    c, again = _random_genome(2), _random_genome(2)
    P = c.data("loops")
    m = (c.x @ c.loops.w @ c.y).matrix()
    np.testing.assert_allclose(m.toarray(), _oracle(c.data("x"), c.data("y"), P, P["w"], False), rtol=1e-12)
    other = (again.x @ again.loops.w @ again.y).matrix()
    assert np.array_equal(m.indptr, other.indptr) and np.array_equal(m.indices, other.indices)
    assert m.data.tobytes() == other.data.tobytes()
    t = (c.x @ c.loops.w @ c.y).sum().to_pandas()
    rowsum = np.asarray(c.matrix("x", "y", "loops", weight="w").sum(axis=1)).ravel()
    assert t["loops_w"].to_numpy().tobytes() == rowsum[t["row"].to_numpy()].tobytes()
    assert (again.x @ again.loops.w @ again.y).sum().to_pandas()["loops_w"].to_numpy().tobytes() == \
        t["loops_w"].to_numpy().tobytes()

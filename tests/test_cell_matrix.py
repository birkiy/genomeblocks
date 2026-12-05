"""A join as a matrix: ``a @ cell.loops.w @ b``, ``matrix()``, ``sum(1)`` and ``sum(0)``.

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
def cell():
    c = gb.Cell("toy")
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


def test_the_matrix_of_a_weighted_join_counts_each_loop_once_per_pair(cell):
    m = (cell.promoters @ cell.loops.w @ cell.ar).matrix()
    assert m.shape == (3, 3)
    assert np.array_equal(m.toarray(), W)                   # geneC - ar3 is 2, not 4


def test_without_a_weight_the_matrix_is_one_where_two_rows_are_joined(cell):
    m = (cell.promoters @ cell.loops @ cell.ar).matrix()
    assert np.array_equal(m.toarray(), (W > 0).astype(int))


def test_sum_by_axis_is_the_row_and_column_sum_of_the_matrix(cell):
    j = cell.promoters @ cell.loops.w @ cell.ar
    assert np.array_equal(j.sum(1), W.sum(1))               # per promoter
    assert np.array_equal(j.sum(0), W.sum(0))               # per AR site
    assert isinstance(j.sum(1), np.ndarray)


def test_sum_without_a_column_sums_the_weight_and_gives_rows_of_the_left_block(cell):
    j = cell.promoters @ cell.loops.w @ cell.ar
    weighted, named = j.sum().to_pandas(), (cell.promoters @ cell.loops @ cell.ar).sum("loops.w").to_pandas()
    assert weighted.equals(named)
    assert weighted["loops_w"].tolist() == [5.0, 7.0, 2.0]


def test_the_weight_can_be_named_when_the_matrix_is_asked_for(cell):
    j = cell.promoters @ cell.loops @ cell.ar
    assert np.array_equal(j.matrix("loops.w").toarray(), W)
    assert np.array_equal(j.matrix("loops.n").toarray(), (W > 0).astype(float))     # one loop per pair here


def test_a_block_joined_to_itself_gives_a_symmetric_matrix_with_an_empty_diagonal(cell):
    m = (cell.ar @ cell.loops.w @ cell.ar).matrix().toarray()
    assert np.array_equal(m, [[0, 1, 0], [1, 0, 0], [0, 0, 0]])     # L3 joins ar1 and ar2; L4 lies inside ar3


def test_the_matrix_keeps_the_rows_the_join_was_written_with(cell):
    one = cell.promoters.where("start == 330") @ cell.loops.w @ cell.ar
    assert np.array_equal(one.matrix().toarray(), W * np.array([[0], [1], [0]]))


def test_past_the_matrix_it_is_linear_algebra(cell):
    m = (cell.promoters @ cell.loops.w @ cell.ar).matrix()
    strength = np.array([10.0, 100.0, 1000.0])              # one value per AR site
    assert np.array_equal(m @ strength, [50.0, 340.0, 2000.0])
    assert np.array_equal(m.T.toarray(), W.T)


def test_what_cannot_be_a_matrix_or_a_weight_raises(cell):
    with pytest.raises(ValueError, match="names both ends"):
        (cell.promoters @ cell.loops.w).matrix()
    with pytest.raises(ValueError, match="Rows of one block"):
        cell.promoters.matrix()
    with pytest.raises(ValueError, match="column of the pairs"):
        (cell.promoters @ cell.loops @ cell.ar).matrix("start")
    with pytest.raises(ValueError, match=r"sum\(1\)"):
        (cell.promoters @ cell.loops.w @ cell.ar).sum(2)
    with pytest.raises(TypeError, match="needs a column"):
        (cell.promoters @ cell.loops @ cell.ar).sum()
    with pytest.raises(AttributeError, match="no attribute 'nope'"):
        cell.loops.nope
    with pytest.raises(AttributeError, match="weighs a join"):
        cell.promoters.start


def test_a_weighted_join_shows_its_weight_and_an_open_one_takes_a_pair_filter(cell):
    assert repr(cell.promoters @ cell.loops.w @ cell.ar).startswith("Chain(toy: promoters @ loops.w @ ar)")
    assert repr(cell.promoters @ cell.loops.w).startswith("Chain(toy: promoters @ loops.w)")
    assert repr(cell.promoters @ cell.loops @ cell.ar).startswith("Chain(toy: promoters @ loops @ ar)")
    sites = gb.Loci.from_frame(frame([("chr1", 560, 700), ("chr1", 820, 930)]))      # ar1 and ar2, not a block
    strong = (sites @ cell.loops).where("loops.w >= 4")
    assert (cell.promoters & strong).to_pandas()["start"].tolist() == [60, 330]      # L1 and L5; L2 has w = 3
    assert len(strong @ cell.promoters) == 2
    with pytest.raises(ValueError, match="names no column of the pairs"):
        (sites @ cell.loops).where("start > 600")
    with pytest.raises(AttributeError, match="Only a column of a pairs block weighs a join, as cell.loops.score"):
        cell.promoters.start

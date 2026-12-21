"""Joins between objects, set algebra through them, and measuring signal onto rows, checked against
joins written out by hand."""
import pickle
import warnings

import numpy as np
import pandas as pd
import pytest

import genomeblocks as gb


# One chromosome. CREs c0..c4; promoter windows p0..p2; gene records g0..g2 stand at the windows by row.
#   c0 [100, 200)   c1 [1000, 1100)   c2 [2000, 2100)   c3 [5000, 5100)   c4 [9000, 9100)
#   p0 [1050, 1250) overlaps c1        p1 [5000, 5200) overlaps c3        p2 [7000, 7200) overlaps none
# Loops (anchor, anchor, score): c0-c1 (2), c0-c3 (5), c2-c3 (1), c0-c1 again through wider anchors (4),
# and c4-p2's region (3). Through the loops: c0-p0 (2 + 4), c0-p1 (5), c2-p1 (1), c4-p2 (3).
@pytest.fixture
def toy():
    cre = gb.Loci.from_records([("chr1", 100, 200), ("chr1", 1000, 1100), ("chr1", 2000, 2100),
                                ("chr1", 5000, 5100), ("chr1", 9000, 9100)])
    cre["h3k27ac"] = np.array([12.0, 3.0, 20.0, 15.0, 1.0])
    prom = gb.Loci.from_records([("chr1", 1050, 1250), ("chr1", 5000, 5200), ("chr1", 7000, 7200)])
    anchors = gb.Loci.from_records([("chr1", 90, 210), ("chr1", 990, 1110), ("chr1", 4990, 5110),
                                    ("chr1", 1990, 2110), ("chr1", 50, 250), ("chr1", 950, 1300),
                                    ("chr1", 8990, 9110), ("chr1", 6990, 7210)])
    loops = gb.Pairs(anchors, [0, 0, 3, 4, 6], [1, 2, 2, 5, 7], {"score": np.array([2.0, 5.0, 1.0, 4.0, 3.0])})
    snps = gb.Loci.from_records([("chr1", 150, 151), ("chr1", 160, 161), ("chr1", 2050, 2051), ("chr1", 3000, 3001)])
    snps["id"] = np.array(["rs1", "rs2", "rs3", "rs4"], object)
    snps["p"] = np.array([1e-9, 1e-3, 1e-12, 1e-20])
    genes = gb.Block({"gene_id": np.array(["G0", "G1", "G2"], object), "name": np.array(["A", "B", "C"], object),
                      "tpm": np.array([10.0, 0.5, 3.0])}, at=prom)
    return cre, prom, loops, snps, genes


def _starts(x):
    return x.starts.tolist()


# ── joins ────────────────────────────────────────────────────────────────

def test_joins_follow_overlap_loops_and_record_positions(toy):
    cre, prom, loops, snps, genes = toy
    assert type(snps @ cre) is gb.Chain
    assert (snps @ cre).rows().tolist() == [0, 2]                            # rs1, rs2 in c0; rs3 in c2
    assert (snps.where("id == 'rs3'") @ cre).rows().tolist() == [2]
    # c0 loops to the anchors over c1 and c3: p0 lies on c1's anchors, p1 on c3's
    assert (cre.where("start == 100") @ loops @ prom).rows().tolist() == [0, 1]
    assert (cre @ prom).rows().tolist() == [0, 1] and (cre @ prom).rows("loci").tolist() == [1, 3]
    assert (cre @ loops @ prom).rows("loci").tolist() == [0, 2, 4]          # the expression says which relation
    assert (prom @ genes).rows().tolist() == [0, 1, 2]                       # each record at its own row


def test_a_route_walks_both_ways_and_gives_the_rows_of_any_step(toy):
    cre, prom, loops, snps, genes = toy
    fwd = snps @ cre @ loops @ prom @ genes
    assert fwd.rows().tolist() == [0, 1]                                     # genes A and B
    assert fwd.where(name="B").rows("loci").tolist() == [0, 1, 2]            # rs1, rs2 (c0-c3) and rs3 (c2-c3)
    assert fwd.where(name="A").rows("loci").tolist() == [0, 1]
    back = genes.where("name == 'A'") @ prom @ loops @ cre @ snps
    assert back.rows().tolist() == [0, 1]
    short = snps @ cre @ loops @ prom @ genes.where(name="A")
    assert short.rows("loci").tolist() == [0, 1]
    assert snps["id"][fwd.rows("loci")].tolist() == ["rs1", "rs2", "rs3"]


def test_and_minus_keep_the_rows_of_the_left_object(toy):
    cre, prom, loops, snps, genes = toy
    assert _starts(cre & snps) == [100, 2000] and _starts(cre - snps) == [1000, 5000, 9000]
    assert len(prom - cre @ loops) == 0 and _starts(prom - cre) == [7000]
    assert _starts(cre & snps.where("p < 5e-8")) == [100, 2000]
    assert _starts(cre & snps.where("id == 'rs2'")) == [100]
    assert (cre & snps)["h3k27ac"].tolist() == [12.0, 20.0]                 # the columns come along


def test_loop_edges_sum_each_loop_once(toy):
    cre, prom, loops, snps, genes = toy
    t = (cre @ loops @ cre).collect()
    edge = {(a, b): s for a, b, s in zip(t["loci"], t["loci_2"], t["score"])}
    # c0-c1 is joined by two loops (2 and 4), c0-c3 by one (5), c2-c3 by one (1); both directions are listed
    assert edge == {(0, 1): 6.0, (1, 0): 6.0, (0, 3): 5.0, (3, 0): 5.0, (2, 3): 1.0, (3, 2): 1.0}
    assert dict(zip(zip(t["loci"], t["loci_2"]), t["n"]))[(0, 1)] == 2


def test_count_and_sum_reduce_over_distinct_rows_and_pairs(toy):
    cre, prom, loops, snps, genes = toy
    gc = genes @ loops @ cre
    assert gc.count().tolist() == [1, 2, 1]
    assert gc.sum("score").tolist() == [6.0, 6.0, 3.0]                      # A: c0-p0; B: c0-p1 + c2-p1; C: c4-p2
    assert genes.top(1, gc.sum("score"))["name"].tolist() == ["A"]
    assert (cre @ loops @ cre).sum("score").tolist() == [11.0, 6.0, 1.0, 6.0, 0.0]
    assert gc.sum("h3k27ac").tolist() == [12.0, 32.0, 1.0]


def test_an_edge_inside_a_group_counts_once(toy):
    cre, prom, loops, snps, genes = toy
    groups = gb.Loci.from_records([("chr1", 0, 1200), ("chr1", 1900, 6000)])     # {c0, c1} and {c2, c3}
    # group 0: c0-c1 (6, inside, once) + c0-c3 (5); group 1: c2-c3 (1, inside) + c3-c0 (5)
    assert (groups @ cre @ loops @ cre).sum("score").tolist() == [11.0, 6.0]


def test_resize_meets_rows_within_a_window_of_the_end_midpoints(toy):
    cre, prom, loops, snps, genes = toy
    # with r = 10 the wide anchor [950, 1300) (mid 1125) misses c1, so the second c0-c1 loop (4) is lost
    w = loops.resize(10)
    assert w["score"].tolist() == loops["score"].tolist()
    assert w.anchors.to_records()[:2] == [("chr1", 140, 160, "."), ("chr1", 1040, 1060, ".")]
    t = (cre @ w @ cre).collect()
    assert {(i, j): (s, n) for i, j, s, n in zip(t["loci"], t["loci_2"], t["score"], t["n"]) if i < j} == \
        {(0, 1): (2.0, 1), (0, 3): (5.0, 1), (2, 3): (1.0, 1)}
    assert (cre @ w @ cre).sum("score").tolist() == [7.0, 2.0, 1.0, 6.0, 0.0]
    two = gb.Pairs(gb.Loci.from_records([("chr1", 0, 100), ("chr1", 40, 60), ("chr1", 1000, 1100), ("chr1", 1040, 1060)]),
                   [0, 1], [2, 3], {"score": np.array([1.0, 2.0])})
    with pytest.raises(ValueError, match=r"on_duplicate='first' to keep the first of two loops that resize\(10\)"):
        two.resize(10)
    assert two.resize(10, on_duplicate="first")["score"].tolist() == [1.0]
    for bad in (0, -5, 2.5, True):
        with pytest.raises(ValueError, match="r is a positive number of bases"):
            loops.resize(bad)


# ── the table of a join ──────────────────────────────────────────────────

def test_collect_lists_every_route_with_the_columns_of_every_step(toy):
    cre, prom, loops, snps, genes = toy
    chain = (snps.where("p < 5e-8") @ cre.where("h3k27ac > 10") @ loops @ prom @ genes.where("tpm > 1"))
    t = chain.collect()
    assert t[["loci", "loci_2", "loci_3", "records", "name", "score"]].values.tolist() == [[0, 0, 0, 0, "A", 6.0]]
    assert {"id", "p", "h3k27ac", "score", "n", "d", "gene_id", "tpm", "loci.start", "loci_3.start"} <= set(t.columns)
    assert len((snps @ cre @ loops @ prom @ genes).collect()) == 5           # rs1, rs2 x {p0, p1}; rs3 x p1


def test_collect_gives_chromosomes_and_strands_as_the_categories_of_the_table():
    a = gb.Loci.from_records([("chr10", 5, 9, "-"), ("chr2", 0, 4, "+"), ("chrX", 0, 4), ("chr2", 50, 60)])
    b = gb.Loci.from_records([("chr2", 2, 6), ("chr10", 0, 20, "+"), ("chr2", 55, 70, "-"), ("chr2", 0, 3)])
    t = (a @ b).collect()
    assert t[["loci", "loci_2"]].values.tolist() == [[0, 1], [1, 0], [1, 3], [3, 2]]
    for label, table in (("loci", a), ("loci_2", b)):                        # the rows of each step, as its own table has them
        own = table.to_pandas().iloc[t[label]].reset_index(drop=True)
        for c in ("chrom", "strand"):
            assert t[f"{label}.{c}"].dtype == own[c].dtype and t[f"{label}.{c}"].tolist() == own[c].tolist()
    assert t["loci.chrom"].cat.categories.tolist() == ["chr2", "chr10", "chrX"]      # genome order, rows or not
    assert t["loci_2.strand"].tolist() == ["+", ".", ".", "-"]
    kept = (a @ b).where("start > 0").collect()                              # a row of b off the route drops its pairs
    assert kept[["loci", "loci_2"]].values.tolist() == [[1, 0], [3, 2]] and kept["loci.chrom"].tolist() == ["chr2"] * 2


def test_collect_names_steps_and_chooses_columns(toy):
    cre, prom, loops, snps, genes = toy
    chain = snps @ cre @ loops @ prom @ genes
    full = chain.collect()
    # steps that are not next to each other: each combination once, no pair columns
    ends = chain.collect("loci", "records")
    assert "score" not in ends.columns and {"id", "name"} <= set(ends.columns)
    want = full[["loci", "records"]].drop_duplicates()
    assert sorted(map(tuple, ends[["loci", "records"]].values)) == sorted(map(tuple, want.values))
    assert chain.collect("records", "loci").equals(ends)                    # read along the route
    whole = chain.collect("loci_3", "records", loci="id", loci_2=["h3k27ac"])
    assert whole[["loci", "loci_2", "loci_3", "records"]].equals(full[["loci", "loci_2", "loci_3", "records"]])
    hop = chain.collect("loci_2", "loci_3")                                 # steps next to each other: pair columns
    assert {"score", "n", "d"} <= set(hop.columns)
    pairs = full[["loci_2", "loci_3", "score"]].drop_duplicates()
    assert sorted(map(tuple, hop[["loci_2", "loci_3", "score"]].values)) == sorted(map(tuple, pairs.values))
    assert chain.collect("loci_2")["loci_2"].tolist() == chain.rows("loci_2").tolist()
    t = chain.collect(loci="id", loci_2=["chrom", "start"])
    assert list(t.columns) == ["loci", "id", "loci_2", "chrom", "start"]
    assert len(t) == len(full[["loci", "loci_2"]].drop_duplicates())
    assert t["id"].tolist() == snps["id"][t["loci"]].tolist()
    assert list(chain.collect(records=[]).columns) == ["records"]
    twice = (cre @ loops @ cre).collect("loci", loci_2=["start"])
    assert {"loci.start", "loci_2.start", "h3k27ac", "score"} <= set(twice.columns)
    with pytest.raises(ValueError, match="not a step of the route"):
        chain.collect("pairs")
    with pytest.raises(ValueError, match="has no column 'nope'"):
        chain.collect(loci="nope")


def test_a_join_is_the_table_of_its_pairs(toy):
    cre, prom, loops, snps, genes = toy
    j = cre @ loops @ prom
    t = j.collect()
    assert len(j) == 4 and j.columns == list(t.columns) and j.shape == (4, len(t.columns))
    assert t[["loci", "loci_2"]].values.tolist() == [[0, 0], [0, 1], [2, 1], [4, 2]]
    assert t["score"].tolist() == [6.0, 5.0, 1.0, 3.0] and t["n"].tolist() == [2, 1, 1, 1]
    assert t["d"].tolist() == [1000.0, 4950.0, 3050.0, 1950.0]             # between the midpoints of the two rows
    assert t["loci_2.start"].tolist() == [1050, 5000, 5000, 7000]
    assert j.rows().tolist() == [0, 1, 2] and j.rows("loci").tolist() == [0, 2, 4]
    assert j.mask("loci").tolist() == [True, False, True, False, True]
    m = j.mask()
    m[:] = False                                                            # a new array each time
    assert j.mask().sum() == 3
    longer = snps @ cre @ loops @ prom                                      # rs1, rs2 -> p0, p1; rs3 -> p1
    assert len(longer) == 5
    ends = longer.collect("loci", "loci_3")
    assert "score" not in ends.columns and ends[["loci", "loci_3"]].values.tolist() == [[0, 0], [0, 1], [1, 0], [1, 1],
                                                                                      [2, 1]]


def test_a_join_goes_out_as_a_table(toy):
    import polars as pl
    import pyarrow as pa
    cre, prom, loops, snps, genes = toy
    j = cre @ loops @ prom
    frame = j.to_pandas()
    assert frame.equals(j.collect()) and j.head(2).equals(frame.head(2)) and j.tail(1).equals(frame.tail(1))
    assert j.to_polars().to_pandas().astype(frame.dtypes).equals(frame) and pl.DataFrame(j).shape == frame.shape
    assert pa.table(j).num_rows == 4 and j.to_arrow().column_names == j.columns
    assert np.asarray(j).shape == frame.shape
    assert not (cre.where("h3k27ac > 100") @ prom) and len(cre.where("h3k27ac > 100") @ prom) == 0
    with pytest.raises(TypeError, match="not iterable"):
        iter(j)


def test_printing_a_join_shows_its_plan_and_its_pairs(toy):
    cre, prom, loops, snps, genes = toy
    j = cre @ loops @ prom
    assert repr(j).splitlines()[:2] == ["Chain(loci @ pairs @ loci_2)", "4 pairs of loci and loci_2"]
    assert "4 pairs · loci and loci_2" in j._repr_html_()
    assert repr(j.where("score >= 6")).splitlines()[0] == "Chain(loci @ pairs[score >= 6] @ loci_2)"
    assert repr(j.where("start >= 5000")).splitlines()[0] == "Chain(loci @ pairs @ loci_2 [start >= 5000])"
    assert repr(cre @ loops).splitlines()[:2] == ["Chain(loci @ pairs)", "9 pairs of loci and anchors"]
    assert repr(genes @ loops @ cre).splitlines()[0] == "Chain(records @ positions @ pairs @ loci)"
    assert repr(cre.where("h3k27ac > 100") @ prom).splitlines()[1:] == ["0 pairs of loci and loci_2"]
    x = gb.Loci.from_records([("chr1", i, i + 1) for i in range(0, 300, 10)])     # a long table: first and last rows
    lines = repr(x @ gb.Loci.from_records(x.to_records())).splitlines()
    assert lines[1] == "30 pairs of loci and loci_2" and lines[8] == "..." and len(lines) == 14
    assert lines[3].split()[0] == "0" and lines[-1].split()[0] == "29"


# ── the pairs named in the expression ─────────────────────────────────────

def test_the_pairs_named_in_the_expression_pick_the_relation(toy):
    cre, prom, loops, snps, genes = toy
    # cre and prom meet by overlap and through loops; a join names the pairs to go through them
    by_loops, by_overlap = (cre @ loops @ prom).rows().tolist(), (cre @ prom).rows().tolist()
    assert by_loops == [0, 1, 2] and by_overlap == [0, 1]
    assert ((cre @ loops) @ prom).rows().tolist() == by_loops               # @ reads left to right
    p1 = prom.where("start == 5000")
    assert (cre @ loops @ p1).rows().tolist() == [0]
    assert cre["h3k27ac"][(cre @ loops @ p1).rows("loci")].tolist() == (cre & p1 @ loops)["h3k27ac"].tolist() == [12, 20]
    assert (cre @ loops @ prom).where("start == 5000").rows().tolist() == [1]
    assert len(prom - cre @ loops) == 0 and _starts(prom & cre @ loops) == [1050, 5000, 7000]
    assert _starts(prom & cre) == [1050, 5000]
    strong = cre.where("h3k27ac > 10")                                      # c0, c2, c3
    assert _starts(prom & strong @ loops) == prom.starts[(prom @ loops @ strong).rows("loci")].tolist() == [1050, 5000]
    kept = (cre @ loops @ prom).where("pairs.score >= 6")                   # c0-p0 only
    assert kept.rows().tolist() == [0] and kept.rows("loci").tolist() == [0]
    assert (cre @ loops @ prom).where("score >= 6").collect().equals(kept.collect())   # a bare name of the pairs
    with pytest.raises(TypeError, match="unsupported operand"):
        cre @ "loops"
    with pytest.raises(TypeError, match="@ takes a Loci, a Pairs, a Genes, a gb.Block, a Locus or a region string, "
                                        "not tuple"):
        cre @ ("loops", "score >= 6")


def test_and_and_minus_meet_through_the_pairs_named(toy):
    cre, prom, loops, snps, genes = toy
    assert _starts(prom & cre) == [1050, 5000] and _starts(prom & cre @ loops) == [1050, 5000, 7000]
    assert _starts((prom @ loops) & cre) == [1050, 5000, 7000]                # the pairs on either side
    assert _starts(prom - cre) == [7000]
    strong = cre.where("h3k27ac > 10")
    assert _starts(prom & strong @ loops) == [1050, 5000] and _starts(prom - strong @ loops) == [7000]
    # regions off every promoter that loop to one: - and & read left to right, @ binds first
    assert _starts(cre - prom & prom @ loops) == [100, 2000, 9000]
    assert _starts(cre & cre @ loops) == [100, 1000, 2000, 5000] and _starts(cre - cre @ loops) == [9000]
    assert strong.starts[(cre @ loops @ strong).rows()].tolist() == \
        cre.starts[(cre @ loops @ cre).where("h3k27ac > 10").rows()].tolist() == [100, 2000, 5000]
    # rs4 [3000, 3001) lies on no anchor: it has no loop at all, and - keeps it
    assert (snps @ loops & cre)["id"].tolist() == ["rs1", "rs2", "rs3"]
    assert ((snps @ loops) - cre)["id"].tolist() == (snps - cre @ loops)["id"].tolist() == ["rs4"]
    assert _starts((cre @ loops) - prom) == _starts(cre - prom @ loops) == [1000, 5000]


def test_a_join_on_the_left_of_and_answers_with_the_rows_it_starts_from(toy):
    cre, prom, loops, snps, genes = toy
    j = snps @ cre                                                          # rs1, rs2 -> c0 (12); rs3 -> c2 (20)
    hot = cre.where("h3k27ac > 15")
    assert (j & hot)["id"].tolist() == ["rs3"] and (j - hot)["id"].tolist() == ["rs1", "rs2", "rs4"]
    assert ((snps @ cre @ loops @ prom) & prom.where("start == 1050"))["id"].tolist() == ["rs1", "rs2"]
    # a join on the right is tested on the rows it ends on: c1 and c3, which overlap p0 and p1
    assert _starts(prom & (snps @ cre @ loops @ cre)) == [1050, 5000]
    assert _starts(prom - (snps @ cre @ loops @ cre)) == [7000]


def test_reductions_give_one_value_per_row_of_the_object_a_join_starts_from(toy):
    cre, prom, loops, snps, genes = toy
    j = cre @ loops @ prom                                 # c0-p0 (6), c0-p1 (5), c2-p1 (1), c4-p2 (3)
    assert j.count().tolist() == [2, 0, 1, 0, 1]
    assert j.sum("score").tolist() == [11.0, 0.0, 1.0, 0.0, 3.0]
    assert j.sum("loci_2.start").tolist() == [1050.0 + 5000.0, 0.0, 5000.0, 0.0, 7000.0]
    assert j.sum("h3k27ac * score").tolist() == [12.0 * 6 + 12.0 * 5, 0.0, 20.0 * 1, 0.0, 1.0 * 3]
    np.testing.assert_array_equal(j.max("score"), [6.0, np.nan, 1.0, np.nan, 3.0])
    np.testing.assert_array_equal(j.min("score"), [5.0, np.nan, 1.0, np.nan, 3.0])
    np.testing.assert_array_equal(j.mean("score"), [5.5, np.nan, 1.0, np.nan, 3.0])
    longer = snps @ cre @ loops @ prom
    assert longer.count().tolist() == [2, 2, 1, 0]
    assert longer.sum("score").tolist() == [11.0, 11.0, 1.0, 0.0]
    assert longer.count(by="loci_2").tolist() == [2, 0, 1, 0, 0]          # c4 lies on no route from a SNP
    assert longer.count(by="loci_3").tolist() == [2, 3, 0]
    with pytest.raises(ValueError, match="'cre' is not a step of the route"):
        longer.count(by="cre")


def test_where_on_a_join_filters_its_pairs_or_the_rows_it_ends_on(toy):
    cre, prom, loops, snps, genes = toy
    j = cre @ loops @ prom

    def pairs(q):
        return q.collect()[["loci", "loci_2"]].values.tolist()
    assert pairs(j.where("score >= 5")) == pairs(j.where("pairs.score >= 5")) == [[0, 0], [0, 1]]
    assert pairs(j.where("n > 1 or d < 2000")) == [[0, 0], [4, 2]]
    assert pairs(j.where("score >= 5").where("d < 2000")) == [[0, 0]]      # two filters: both hold
    assert pairs(j.where("start >= 5000")) == [[0, 1], [2, 1], [4, 2]]     # the step the join ends on
    assert pairs(j.where("score >= 5").where("start >= 5000")) == pairs(j.where("start >= 5000").where("score >= 5")) \
        == [[0, 1]]
    with pytest.raises(ValueError, match=r"names columns of the joined pairs \('pairs.score'\) and columns of a step "
                                         r"\('start'\); filter each in its own where\(\)"):
        j.where("score >= 5 and start >= 5000")
    with pytest.raises(ValueError, match="the pairs 'pairs' has no column 'nope'"):
        j.where("pairs.nope > 1")
    with pytest.raises(ValueError, match="'loci_2' has no column 'nope'"):
        j.where("nope > 1")
    open_ = (cre @ loops).where("score >= 5")                               # kept for the pairs it is closed with
    assert pairs(open_ @ prom) == pairs(j.where("score >= 5"))
    assert _starts(open_ & prom) == [100]                                   # the one region such a loop leaves from


def test_a_join_is_a_value(toy):
    cre, prom, loops, snps, genes = toy
    strong = (cre @ loops @ cre).where("score >= 5")
    seen = (strong.rows().tolist(), strong.collect()[["loci", "loci_2"]].values.tolist())
    cre["h3k27ac"] = np.zeros(5)
    loops["score"] = np.zeros(5)
    assert (strong.rows().tolist(), strong.collect()[["loci", "loci_2"]].values.tolist()) == seen
    assert len((cre @ loops @ cre).where("score >= 5")) == 0                # a join written now sees the new values


def test_what_a_join_refuses(toy):
    cre, prom, loops, snps, genes = toy
    loops2 = loops.take([0, 1])
    with pytest.raises(ValueError, match=r"two pairs in a row \('pairs', 'pairs_2'\): name the table between them"):
        cre @ loops @ loops2 @ cre
    with pytest.raises(TypeError, match="a join is not taken on the right of @"):
        cre @ (prom @ loops)
    with pytest.raises(ValueError, match="pairs on both sides of the test"):
        (cre @ loops) & prom @ loops
    with pytest.raises(TypeError, match="'x.bw' is a signal handle: it has no rows"):
        cre @ loops @ gb.Signal.read("x.bw")
    prom2 = prom.copy()
    prom2["h3k27ac"] = np.ones(3)
    with pytest.raises(ValueError, match=r"'h3k27ac' is a column of 2 steps of the join \('loci', 'loci_2'\); name the "
                                         r"step before it, as loci.h3k27ac"):
        (cre @ loops @ prom2).sum("h3k27ac")
    with pytest.raises(ValueError, match="a join has one weight, and pairs.score and records.tpm are two"):
        cre @ loops.score @ genes.tpm


# ── names in expressions ─────────────────────────────────────────────────

def _three():
    return gb.Loci.from_records([("chr1", 0, 100), ("chr1", 1000, 1100), ("chr1", 5000, 5100)])


def test_names_with_spaces_are_quoted_in_expressions(bw_path):
    cre = _three()
    cre["H3K27ac signal"] = v = cre.measure(bw_path)
    assert cre.where(f"`H3K27ac signal` > {v[1]}").starts.tolist() == cre.starts[v > v[1]].tolist()
    loops = gb.Pairs(cre, [0, 0], [1, 2], {"loop score": np.array([2.0, 5.0])})
    j = cre @ loops @ cre
    assert j.where("`loop score` > 3").collect()["loop score"].tolist() == [5.0, 5.0]
    assert j.sum("loop score").tolist() == [7.0, 2.0, 5.0]
    assert j.sum("`loci_2`.start * `loop score`").tolist() == [2.0 * 1000 + 5.0 * 5000, 2.0 * 0, 5.0 * 0]
    assert j.array("loop score").toarray()[0].tolist() == [0.0, 2.0, 5.0]
    cre["peak score"] = np.array([1.0, 2.0, 3.0])
    assert cre.where("`peak score` >= 2").starts.tolist() == [1000, 5000]


def test_a_string_in_an_expression_is_kept_as_it_is():
    cre = _three()
    cre["lab"] = np.array(["`x`", "_gbq0_", "y"], object)
    cre["peak score"] = np.array([1.0, 2.0, 3.0])
    assert cre.where("lab == '`x`'").starts.tolist() == [0]
    assert cre.where('lab == "`x`"').starts.tolist() == [0]
    assert cre.where("lab == '_gbq0_'").starts.tolist() == [1000]
    assert cre.where(r"`peak score` > 1 and lab != 'y\'s'").starts.tolist() == [1000, 5000]
    loops = gb.Pairs(cre, [0, 0], [1, 2], {"score": np.array([1.0, 2.0])})
    j = cre @ loops @ cre                                                   # a filter on the pairs is written back
    assert j.where("pairs.score > 1 and '`x`' != '_gbq0_'").collect()["loci_2"].tolist() == [2, 0]


def test_a_quoted_name_that_python_reads_otherwise():
    """Columns named class, None and nan: written in backticks they name the column, in a where()
    on the joined pairs and in sum()."""
    cre = _three()
    cre["class"] = np.array([10.0, 20.0, 30.0])
    loops = gb.Pairs(cre, [0, 0], [1, 2], {"class": np.array([1, 2]), "None": np.array([3, 4]),
                                           "nan": np.array([5.0, 6.0])})
    j = cre @ loops @ cre
    assert j.where("pairs.`class` == 2").collect()["loci_2"].tolist() == [2, 0]
    assert j.where("pairs.`None` == 3").collect()["loci_2"].tolist() == [1, 0]
    assert j.where("pairs.`nan` > 5").collect()["loci_2"].tolist() == [2, 0]
    assert cre.where("`class` > 10").starts.tolist() == [1000, 5000]
    assert j.sum("loci_2.`class`").tolist() == [50.0, 10.0, 10.0]
    assert j.sum("pairs.`class`").tolist() == [3.0, 1.0, 2.0]
    assert j.sum("loci_2.`class` * pairs.`nan`").tolist() == [20 * 5.0 + 30 * 6.0, 50.0, 60.0]


# ── gene records ─────────────────────────────────────────────────────────

def _annot():
    # Three genes on chr1 (0-based): A + [1000, 3000) and C + [1000, 1500) start at the same base;
    # B - [6000, 8000) starts at 7999. Promoters 1000 bases each side of the start:
    # q0 [0, 2001) for A and C, q1 [6999, 9000) for B.
    rows = [("chr1", "gene", 1001, 3000, "+", "GA", None, "A"), ("chr1", "transcript", 1001, 3000, "+", "GA", "TA", "A"),
            ("chr1", "gene", 1001, 1500, "+", "GC", None, "C"), ("chr1", "transcript", 1001, 1500, "+", "GC", "TC", "C"),
            ("chr1", "gene", 6001, 8000, "-", "GB", None, "B"), ("chr1", "transcript", 6001, 8000, "-", "GB", "TB", "B")]
    return gb.Genes.from_frame(pd.DataFrame(rows, columns=["chrom", "feature", "start", "end", "strand", "gene_id",
                                                           "transcript_id", "gene_name"]))


@pytest.fixture
def gcell():
    # regions r0 [1500, 1600) on q0, r1 [4000, 4100), r2 [12000, 12100);
    # loops: q0's [1900, 2000) - r1 (2), q1's [8000, 8100) - r2 (7)
    cre = gb.Loci.from_records([("chr1", 1500, 1600), ("chr1", 4000, 4100), ("chr1", 12000, 12100)])
    anchors = gb.Loci.from_records([("chr1", 1900, 2000), ("chr1", 4000, 4100), ("chr1", 8000, 8100),
                                    ("chr1", 12000, 12100)])
    return cre, _annot(), gb.Pairs(anchors, [0, 2], [1, 3], {"score": np.array([2.0, 7.0])})


def test_gene_records_stand_at_their_promoter(gcell):
    cre, genes, loops = gcell

    def names(g):
        return g.genes["gene_name"].tolist()
    assert names(genes) == ["A", "C", "B"]
    assert names(genes & cre) == ["A", "C"] and names(genes - cre) == ["B"]
    assert _starts(cre & genes) == [1500] and _starts(cre - genes) == [4000, 12000]
    assert _starts(cre & genes.where(gene_name="A")) == [1500] and len(cre & genes.where(gene_name="B")) == 0
    assert _starts(cre & genes.where(gene_name="A") @ loops) == [4000]       # through the loops
    assert _starts(cre & genes.where(gene_name="B") @ loops) == [12000]
    assert _starts(cre - genes @ loops) == [1500]
    assert names(genes & cre @ loops) == names((genes @ loops) & cre) == ["A", "C", "B"]
    assert len(genes - cre @ loops) == 0
    j = genes @ cre                                                          # a join walks through the promoters
    assert j.collect()[["genes", "loci"]].values.tolist() == [[0, 0], [1, 0]]
    gc = genes @ loops @ cre
    assert gc.collect()[["genes", "loci"]].values.tolist() == [[0, 1], [1, 1], [2, 2]]
    assert gc.count().tolist() == [1, 1, 1] and gc.sum("score").tolist() == [2.0, 2.0, 7.0]
    back = (cre @ loops @ genes).collect()
    assert back["genes"].tolist() == [0, 1, 2] and back["gene_name"].tolist() == ["A", "C", "B"]


def test_records_are_measured_through_their_positions(bw_path):
    genes = _annot()                                         # A and C start at promoter q0, B (-) at q1
    q = gb.Loci.from_records([("chr1", 0, 2001, "+"), ("chr1", 6999, 9000, "-")])
    p = q.measure(bw_path, r=200)
    assert genes.measure(gb.Signal.read(bw_path, r=200)).tolist() == [p[0], p[0], p[1]] and not np.isnan(p).any()
    cre = gb.Loci.from_records([("chr1", 1500, 1600), ("chr1", 4000, 4100), ("chr1", 7500, 7600)])
    hits = gb.Block(pd.DataFrame({"motif": ["AR", "FOXA1", "AR"]}), at=cre, rows=np.array([2, -1, 2]))
    ac = cre.measure(bw_path, missing=0)
    np.testing.assert_array_equal(hits.measure(bw_path, missing=0), [ac[2], np.nan, ac[2]])   # a record nowhere: NaN
    np.testing.assert_array_equal(hits.profile(bw_path, bins=4), cre.profile(bw_path, bins=4)[[2, 2]][[0, 0, 1]]
                                  * np.array([[1], [np.nan], [1]]))


# ── measuring signal ─────────────────────────────────────────────────────

def _stats(path, c, s, e, n_bins=1, stat="mean"):
    from genomeblocks.backends.bigwig import open_bigwig
    h = open_bigwig(path)
    try:
        return h.stats_array(c, s, e, n_bins=n_bins, stat=stat, missing=np.nan)
    finally:
        h.close()


def test_measure_reads_the_signal_of_every_row(toy, bw_path):
    cre = toy[0]
    want = [_stats(bw_path, c, s, e)[0] for c, s, e in zip(cre.chroms, cre.starts, cre.ends)]
    got = cre.measure(gb.Signal.read(bw_path), stat="mean")
    np.testing.assert_array_equal(got, want)
    assert got.flags.writeable and "h3k27ac" in cre.columns and len(cre.columns) == 5      # nothing is kept
    with pytest.raises(TypeError, match="signal.bw' is a signal handle: it has no rows"):
        len(gb.Signal.read(bw_path))
    with pytest.raises(TypeError, match="unexpected keyword argument 'name'"):
        cre.measure(bw_path, name="ac")


def test_measure_runs_the_naming_check_against_the_bigwig(bw_path):
    cre = gb.Loci.from_records([("chr1", 100, 200), ("chr2", 100, 200), ("chr2", 300, 400)])   # chr1 only in the file
    with pytest.warns(UserWarning, match=r"2 rows lie on chromosomes .* lacks \(chr2\): they get NaN"):
        v = cre.measure(bw_path)
    assert v[0] > 0 and np.isnan(v[1:]).all()
    with pytest.raises(ValueError, match="another naming style.*rename_chroms"):
        gb.Loci.from_records([("1", 100, 200)]).measure(bw_path)


def test_measure_reads_in_processes_and_gives_the_same_bits(bw2_path):
    tiles = [("chr1", s, s + 500) for s in range(0, 20_000, 500)] + [("chr2", s, s + 500) for s in range(0, 8_000, 500)]
    bins = gb.Loci.from_records(tiles + [("chr1", 130, 980), ("chr2", 7_990, 8_000)])
    for stat in ("mean", "max", "std", "coverage"):
        want = [_stats(bw2_path, *x, stat=stat)[0] for x in zip(bins.chroms, bins.starts, bins.ends)]
        np.testing.assert_array_equal(bins.measure(bw2_path, stat=stat), want)
        np.testing.assert_array_equal(bins.measure(bw2_path, stat=stat, workers=3), want)


def test_measure_over_a_window_around_the_midpoint(bw_path):
    cre = gb.Loci.from_records([("chr1", 900, 1100), ("chr1", 950, 1050), ("chr1", 0, 100)])   # two share a midpoint
    want = [_stats(bw_path, "chr1", 800, 1200, stat="sum")[0]] * 2 + [_stats(bw_path, "chr1", -150, 250, stat="sum")[0]]
    np.testing.assert_array_equal(cre.measure(bw_path, r=200, stat="sum"), want)
    with pytest.raises(ValueError, match="r= is a positive number of bases"):
        cre.measure(bw_path, r=0)


def test_a_profile_is_bins_of_each_row_read_5_to_3(bw_path):
    cre = gb.Loci.from_records([("chr1", 900, 1100, "+"), ("chr1", 900, 1100, "-"), ("chr1", 5000, 5300, ".")])
    p = cre.profile(bw_path, bins=4)
    plus, minus = _stats(bw_path, "chr1", 900, 1100, 4), _stats(bw_path, "chr1", 5000, 5300, 4)
    np.testing.assert_array_equal(p, [plus, plus[::-1], minus])
    w = cre.profile(bw_path, bins=8, r=1000, workers=2)
    np.testing.assert_array_equal(w[1], _stats(bw_path, "chr1", 0, 2000, 8)[::-1])
    np.testing.assert_array_equal(cre.profile(bw_path, bins=1)[:, 0], cre.measure(bw_path))
    with pytest.raises(ValueError, match="bins= is a positive number of bins"):
        cre.profile(bw_path, bins=0)


def test_a_minus_strand_profile_is_the_mirror_image_about_the_base(bw_path):
    """A 1-base row on each strand at base 49, the last base of the record [0, 50): with r=3 the
    `+` row reads bases 46..51 left to right, the `-` row bases 52..47 right to left, its mirror
    image about base 49."""
    tss = gb.Loci.from_records([("chr1", 49, 50, "+"), ("chr1", 49, 50, "-")])
    p = tss.profile(bw_path, bins=6, r=3)
    base = {b: _stats(bw_path, "chr1", b, b + 1)[0] for b in range(46, 53)}
    np.testing.assert_array_equal(p[0], [base[49 - 3 + k] for k in range(6)])
    np.testing.assert_array_equal(p[1], [base[49 + 3 - k] for k in range(6)])


def test_a_minus_strand_profile_reads_each_bin_mirrored(tmp_path):
    """Random rows of odd and even widths, with and without r, bins dividing the window and not:
    bin b of a `-` row is stats_array of [end - floor(n(b+1)/bins), end - floor(nb/bins)) of its
    window [start, end) of n bases, with r centred on (start + end + 1) // 2; a `+` or `.` row is
    stats_array of its window in bins. A bin of no bases is missing on either strand."""
    import pybigtools
    rng = np.random.default_rng(7)
    at = np.cumsum(rng.integers(1, 4, 1_500))                   # records of 1-3 bases with gaps between
    at = at[at < 2_990]
    recs = [("chr1", int(s), int(s) + int(w), float(v))
            for s, w, v in zip(at[::2], rng.integers(1, 3, len(at[::2])), rng.uniform(1, 10, len(at[::2])))]
    path = str(tmp_path / "s.bw")
    pybigtools.open(path, "w").write({"chr1": 3_000}, iter(recs))
    starts = rng.integers(0, 2_900, 300)
    rows = sorted({(int(s), int(s) + int(w), str(x))
                   for s, w, x in zip(starts, rng.integers(1, 40, 300), rng.choice(["+", "-", "."], 300))})
    table = gb.Loci.from_records([("chr1", s, e, x) for s, e, x in rows])
    empty = 0
    for r in (None, 6, 7):
        for bins in (1, 3, 4, 5, 7):
            for stat in ("mean", "coverage"):
                p = table.profile(path, bins=bins, r=r, stat=stat)
                for i, (s, e, x) in enumerate(rows):
                    if r is not None:
                        mid = (s + e + 1) // 2 if x == "-" else (s + e) // 2
                        s, e = mid - r, mid + r
                    n = e - s
                    if x == "-":
                        want = [_stats(path, "chr1", e - n * (b + 1) // bins, e - n * b // bins, stat=stat)[0]
                                for b in range(bins)]
                    else:
                        want = _stats(path, "chr1", s, e, bins, stat=stat)
                    np.testing.assert_array_equal(p[i], want, err_msg=f"row {i} {rows[i]} r={r} bins={bins}")
                    if n < bins:                                    # bins of no bases
                        empty += 1
                        assert np.isnan(p[i]).sum() >= bins - n
    assert empty


def test_measure_over_a_window_is_unstranded(bw_path):
    cre = gb.Loci.from_records([("chr1", 49, 50, "-"), ("chr1", 900, 1101, "-"), ("chr1", 900, 1101, "+")])
    want = [_stats(bw_path, "chr1", c0 - 30, c0 + 30, stat="sum")[0] for c0 in (49, 1000, 1000)]
    np.testing.assert_array_equal(cre.measure(bw_path, r=30, stat="sum"), want)


def test_the_warning_of_a_lacking_chromosome_points_at_the_call(bw_path):
    cre = gb.Loci.from_records([("chr1", 100, 200), ("chr2", 100, 200)])
    hits = gb.Block(pd.DataFrame({"motif": ["AR", "FOXA1"]}), at=cre, rows=np.array([0, 1]))
    genes = gb.Genes.from_frame(pd.DataFrame([("chr2", "gene", 5001, 6000, "+", "G", None, "A"),
                                              ("chr2", "transcript", 5001, 6000, "+", "G", "T", "A"),
                                              ("chr1", "gene", 5001, 6000, "+", "H", None, "B"),
                                              ("chr1", "transcript", 5001, 6000, "+", "H", "U", "B")],
                                             columns=["chrom", "feature", "start", "end", "strand", "gene_id",
                                                      "transcript_id", "gene_name"]))
    for call in (lambda: cre.measure(bw_path), lambda: cre.profile(bw_path, bins=2), lambda: hits.measure(bw_path),
                 lambda: genes.measure(bw_path)):
        with pytest.warns(UserWarning, match="lie on chromosomes") as got:
            call()
        assert [w.filename for w in got if "lie on chromosomes" in str(w.message)] == [__file__]


def test_missing_says_whether_a_file_without_data_counts(bw_path, bw2_path):
    cre = gb.Loci.from_records([("chr1", 0, 50), ("chr1", 60, 90), ("chr2", 0, 20)])   # signal.bw: no data on chr2
    a, b = _stats(bw_path, "chr1", 0, 50)[0], _stats(bw2_path, "chr1", 0, 50)[0]
    np.testing.assert_array_equal(cre.measure([bw_path, bw2_path], verbose=False), [np.nanmean([a, b]), np.nan, 2.0])
    np.testing.assert_array_equal(cre.measure([bw_path, bw2_path], missing=0, verbose=False),
                                  [np.mean([a, b]), 0.0, 1.0])


def test_verbose_false_leaves_the_warning_out(bw_path):
    cre = gb.Loci.from_records([("chr1", 100, 200), ("chr2", 100, 200)])
    with pytest.warns(UserWarning, match="1 rows lie on chromosomes .* lacks"):
        cre.measure(bw_path)
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        cre.measure(bw_path, verbose=False)
        cre.profile(bw_path, bins=2, verbose=False)


def test_a_signal_handle_states_its_rule_and_the_call_wins(bw_path):
    cre = gb.Loci.from_records([("chr1", 900, 1100), ("chr1", 5000, 5300), ("chr1", 0, 100)])
    ruled = gb.Signal.read(bw_path, stat="max", r=200)
    np.testing.assert_array_equal(cre.measure(ruled), cre.measure(bw_path, stat="max", r=200))
    np.testing.assert_array_equal(cre.measure(ruled, stat="sum"), cre.measure(bw_path, stat="sum", r=200))
    assert not np.array_equal(cre.measure(ruled), cre.measure(bw_path))      # the default: mean, whole row
    np.testing.assert_array_equal(cre.profile(ruled, bins=3), cre.profile(bw_path, bins=3, stat="max", r=200))
    assert ruled.rule == {"stat": "max", "r": 200} and gb.Signal.read(bw_path).rule == {}
    assert repr(ruled) == f"Signal.read({bw_path!r}, stat='max', r=200)" and ruled.kind == "signal"
    with pytest.raises(ValueError, match="unknown stat 'median'"):
        gb.Signal.read(bw_path, stat="median")
    with pytest.raises(ValueError, match=r"gb.Signal.read takes one bigWig path .* gb.Contacts.read\(path\)"):
        gb.Signal.read("x.mcool")
    with pytest.raises(TypeError, match=r"made with gb.Signal.read"):
        gb.Signal(bw_path)
    with pytest.raises(AttributeError, match="cannot be changed"):
        ruled.x = 1
    assert pickle.loads(pickle.dumps(ruled)) == ruled and hash(pickle.loads(pickle.dumps(ruled))) == hash(ruled)


def test_a_signal_handle_is_not_contacts(toy, bw_path):
    cre, prom, loops, snps, genes = toy
    with pytest.raises(TypeError, match="'signal.bw' is a signal handle: it is read on rows"):
        loops.measure(bw_path)
    with pytest.raises(TypeError, match="'signal.bw' is a signal handle: it is read on rows"):
        (cre @ loops @ cre).measure(gb.Signal.read(bw_path))

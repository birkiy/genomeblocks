"""Cell: blocks, relations and chains, checked against joins written out by hand."""
import numpy as np
import pandas as pd
import pytest

import genomeblocks as gb
from genomeblocks._props import Props


# One chromosome. CREs c0..c4; promoter windows p0..p2; genes g0..g2 point to windows by row.
#   c0 [100, 200)   c1 [1000, 1100)   c2 [2000, 2100)   c3 [5000, 5100)   c4 [9000, 9100)
#   p0 [1050, 1250) overlaps c1        p1 [5000, 5200) overlaps c3        p2 [7000, 7200) overlaps none
# Loops (anchor, anchor, score): c0-c1 (2), c0-c3 (5), c2-c3 (1), c0-c1 again through wider anchors (4),
# and c4-p2's region (3).
@pytest.fixture
def cell():
    cre = gb.Loci.from_records([("chr1", 100, 200), ("chr1", 1000, 1100), ("chr1", 2000, 2100),
                                ("chr1", 5000, 5100), ("chr1", 9000, 9100)])
    prom = gb.Loci.from_records([("chr1", 1050, 1250), ("chr1", 5000, 5200), ("chr1", 7000, 7200)])
    anchors = gb.Loci.from_records([("chr1", 90, 210), ("chr1", 990, 1110), ("chr1", 4990, 5110),
                                    ("chr1", 1990, 2110), ("chr1", 50, 250), ("chr1", 950, 1300),
                                    ("chr1", 8990, 9110), ("chr1", 6990, 7210)])
    loops = gb.Pairs(anchors, [0, 0, 3, 4, 6], [1, 2, 2, 5, 7], {"score": np.array([2.0, 5.0, 1.0, 4.0, 3.0])})
    snps = gb.Loci.from_records([("chr1", 150, 151), ("chr1", 160, 161), ("chr1", 2050, 2051), ("chr1", 3000, 3001)])
    snps["id"] = np.array(["rs1", "rs2", "rs3", "rs4"], object)
    snps["p"] = np.array([1e-9, 1e-3, 1e-12, 1e-20])
    genes = Props({"gene_id": np.array(["G0", "G1", "G2"], object), "name": np.array(["A", "B", "C"], object),
                   "tss": np.array([0, 1, 2]), "tpm": np.array([10.0, 0.5, 3.0])})
    c = gb.Cell("toy", genome="hg19")
    c["cre"], c["promoters"], c["snps"], c["loops"] = cre, prom, snps, loops
    c.add("genes", genes, key="name")
    c.relate("snps", "cre", by="overlap")
    c.relate("cre", "promoters", by="loops")
    c.relate("cre", "promoters", by="overlap")
    c.relate("cre", "cre", by="loops")
    c.relate("genes", "promoters", rows="tss")
    c.column("cre", "h3k27ac", [12.0, 3.0, 20.0, 15.0, 1.0])
    return c


def test_blocks_have_kinds_and_are_set_once(cell):
    assert cell.blocks == {"cre": "intervals", "promoters": "intervals", "snps": "points", "loops": "pairs",
                           "genes": "records"}
    with pytest.raises(ValueError, match="set once"):
        cell["cre"] = cell.data("cre")
    with pytest.raises(ValueError, match="'overlap'"):
        cell["overlap"] = cell.data("cre")
    with pytest.raises(TypeError, match="genes.genes"):
        cell["annot"] = type("Genes", (), {})()


def test_where_filters_by_expression_keyword_and_key(cell):
    assert cell["cre"].where("h3k27ac > 10").rows().tolist() == [0, 2, 3]
    assert cell["cre"].where("h3k27ac > 10 and start >= 2000").rows().tolist() == [2, 3]
    assert cell["snps"].where("id == 'rs3'").rows().tolist() == [2]
    assert cell["genes"].where(name="B").rows().tolist() == [1]
    assert cell.genes["C"].rows().tolist() == [2]
    assert cell.genes[["A", "C"]].rows().tolist() == [0, 2]
    with pytest.raises(ValueError, match="no column 'nope'"):
        cell["cre"].where("nope > 1").rows()
    with pytest.raises(ValueError, match="no key column"):
        cell["cre"]["x"]


def test_hops_follow_overlap_loops_and_row_pointers(cell):
    assert cell["snps"].to("cre").rows().tolist() == [0, 2]                       # rs1, rs2 in c0; rs3 in c2
    assert cell["snps"].where("id == 'rs3'").to("cre").rows().tolist() == [2]
    # c0 loops to the anchors over c1 and c3: p0 lies on c1's anchors, p1 on c3's
    assert cell["cre"].where("start == 100").to("promoters", via="loops").rows().tolist() == [0, 1]
    assert cell["cre"].to("promoters", via="overlap").rows().tolist() == [0, 1]
    assert cell["promoters"].to("genes").rows().tolist() == [0, 1, 2]
    with pytest.raises(ValueError, match="pick one with via="):
        cell["cre"].to("promoters")
    with pytest.raises(ValueError, match="not related"):
        cell["snps"].to("genes")


def test_a_path_walks_both_ways_and_collects_at_any_block(cell):
    fwd = cell.path("snps", "cre", ("promoters", "loops"), "genes")
    assert fwd.rows().tolist() == [0, 1]                                          # genes A and B
    assert fwd.where(name="B").rows("snps").tolist() == [0, 1, 2]                 # rs1, rs2 (c0-c3) and rs3 (c2-c3)
    assert fwd.where(name="A").rows("snps").tolist() == [0, 1]
    back = cell["genes"].where("name == 'A'").to("promoters").to("cre", via="loops").to("snps")
    assert back.rows().tolist() == [0, 1]
    short = cell.snps >> "cre" >> ("promoters", "loops") >> cell.genes["A"]
    assert short.rows("snps").tolist() == [0, 1]
    assert list(fwd.to_pandas("snps").id) == ["rs1", "rs2", "rs3"]


def test_having_and_lacking_keep_the_block(cell):
    assert cell["cre"].having("snps").rows().tolist() == [0, 2]
    assert cell["cre"].lacking("snps").rows().tolist() == [1, 3, 4]
    assert cell["promoters"].lacking("cre", via="loops").rows().tolist() == []
    assert cell["promoters"].lacking("cre", via="overlap").rows().tolist() == [2]
    strong = cell["snps"].where("p < 5e-8")
    assert cell["cre"].having(strong).rows().tolist() == [0, 2]
    assert cell["cre"].having(cell["snps"].where("id == 'rs2'")).rows().tolist() == [0]


def test_loop_edges_sum_each_loop_once(cell):
    t = cell["cre"].to("cre").paths()
    edge = {(a, b): s for a, b, s in zip(t["cre"], t["cre_2"], t["loops.score"])}
    # c0-c1 is joined by two loops (2 and 4), c0-c3 by one (5), c2-c3 by one (1); both directions are listed
    assert edge == {(0, 1): 6.0, (1, 0): 6.0, (0, 3): 5.0, (3, 0): 5.0, (2, 3): 1.0, (3, 2): 1.0}
    assert dict(zip(zip(t["cre"], t["cre_2"]), t["loops.n"]))[(0, 1)] == 2


def test_count_and_sum_aggregate_distinct_rows_and_edges(cell):
    per_gene = cell["genes"].to("promoters").to("cre", via="loops").count()
    assert per_gene.to_pandas()[["name", "count"]].values.tolist() == [["A", 1], ["B", 2], ["C", 1]]
    total = cell["genes"].to("promoters").to("cre", via="loops").sum("loops.score", by="genes")
    assert total.to_pandas().loops_score.tolist() == [6.0, 6.0, 3.0]                # A: c0-p0; B: c0-p1 + c2-p1; C: c4-p2
    assert total.top(1).to_pandas().name.tolist() == ["A"]
    assert total.where("loops_score > 5").top(2).rows().tolist() == [0, 1]
    strength = cell["cre"].to("cre").sum("loops.score")
    assert strength.to_pandas().loops_score.tolist() == [11.0, 6.0, 1.0, 6.0, 0.0]
    acetyl = cell["genes"].to("promoters").to("cre", via="loops").sum("h3k27ac")
    assert acetyl.to_pandas().h3k27ac.tolist() == [12.0, 32.0, 1.0]
    with pytest.raises(ValueError, match="hop first"):
        cell["genes"].count()


def test_an_edge_inside_a_group_counts_once(cell):
    groups = gb.Loci.from_records([("chr1", 0, 1200), ("chr1", 1900, 6000)])     # {c0, c1} and {c2, c3}
    cell["group"] = groups
    cell.relate("group", "cre", by="overlap")
    contacts = cell["group"].to("cre").to("cre").sum("loops.score", by="group")
    # group 0: c0-c1 (6, inside, once) + c0-c3 (5); group 1: c2-c3 (1, inside) + c3-c0 (5)
    assert contacts.to_pandas().loops_score.tolist() == [11.0, 6.0]


def test_set_operations_on_one_block_and_across_cells(cell):
    a, b = cell["cre"].where("h3k27ac > 10"), cell["cre"].having("snps")
    assert a.both(b).rows().tolist() == [0, 2]
    assert a.minus(b).rows().tolist() == [3]
    assert a.either(cell["cre"].where("start == 9000")).rows().tolist() == [0, 2, 3, 4]
    assert a.either(b).to("snps").rows().tolist() == [0, 1, 2]                    # the result keeps hopping
    other = gb.Cell("other", genome="hg19")
    other["cre"] = gb.Loci.from_records([("chr1", 150, 300), ("chr1", 7000, 7100)])
    assert cell["cre"].minus(other["cre"]).rows().tolist() == [1, 2, 3, 4]
    assert cell["cre"].both(other["cre"]).rows().tolist() == [0]
    union = cell["cre"].either(other["cre"]).to_pandas()
    assert sorted(union.start.tolist()) == [100, 1000, 2000, 5000, 7000, 9000]
    hg38 = gb.Cell("lifted", genome="hg38")
    hg38["cre"] = other.data("cre")
    with pytest.raises(ValueError, match="different genomes"):
        cell["cre"].minus(hg38["cre"])


def test_paths_list_every_route_with_keys_and_edge_columns(cell):
    t = (cell["snps"].where("p < 5e-8").to("cre").where("h3k27ac > 10")
         .to("promoters", via="loops").to("genes").where("tpm > 1").paths(cols={"snps": ["id"]}))
    assert t[["snps.id", "cre", "promoters", "genes.name", "loops.score"]].values.tolist() == [["rs1", 0, 0, "A", 6.0]]
    full = cell.path("snps", "cre", ("promoters", "loops"), "genes").paths()
    assert len(full) == 5                                                         # rs1, rs2 x {p0, p1}; rs3 x p1


def test_relation_on_a_shared_column(cell):
    cell["assoc"] = {"id": np.array(["rs1", "rs1", "rs3", "rs9"], object), "study": np.array([1, 2, 3, 4])}
    cell.relate("assoc", "snps", on="id")
    assert cell["snps"].to("assoc").count().to_pandas()["count"].tolist() == [2, 0, 1, 0]
    assert cell["assoc"].lacking("snps").to_pandas().study.tolist() == [4]
    with pytest.raises(ValueError, match="exactly one"):
        cell.relate("genes", "cre", rows="tss2")
    bad = gb.Cell("bad")
    bad["a"], bad["b"] = cell.data("cre"), {"ptr": np.array([0, 9])}
    with pytest.raises(ValueError, match="int rows of 'a'"):
        bad.relate("b", "a", rows="ptr")


def test_chains_are_lazy_and_accept_frames(cell):
    cell["calls"] = pd.DataFrame({"site": [0, 0, 3], "alt": ["T", "A", "G"]})
    cell.relate("calls", "snps", rows="site")
    plan = cell["snps"].where("no_such_column > 1").to("calls")                  # nothing runs yet
    assert "no_such_column" in repr(plan)
    with pytest.raises(ValueError, match="no column"):
        plan.to_pandas()
    assert cell["snps"].to("calls").count().to_pandas()["count"].tolist() == [2, 0, 0, 1]


def test_measure_turns_signal_into_a_column(cell, bw_path):
    cell["signal"] = str(bw_path)
    assert cell.blocks["signal"] == "signal"
    cell.measure("cre", "signal", stat="mean", name="track")
    from genomeblocks.backends.bigwig import open_bigwig
    h = open_bigwig(str(bw_path))
    L = cell.data("cre")
    want = [h.stats_array(c, s, e, n_bins=1, stat="mean", missing=np.nan)[0]
            for c, s, e in zip(L.chroms, L.starts, L.ends)]
    np.testing.assert_array_equal(cell["cre"].to_pandas().track.to_numpy(), np.asarray(want))
    with pytest.raises(TypeError, match="no rows"):
        cell["signal"]


def test_measure_runs_the_naming_check_against_the_bigwig(bw_path):
    c = gb.Cell("t")                                                              # signal.bw has chr1 only
    c["cre"] = gb.Loci.from_records([("chr1", 100, 200), ("chr2", 100, 200), ("chr2", 300, 400)])
    c["ens"] = gb.Loci.from_records([("1", 100, 200)])
    c["signal"] = str(bw_path)
    with pytest.warns(UserWarning, match=r"2 rows of 'cre' lie on chromosomes .* lacks \(chr2\): they get NaN"):
        c.measure("cre", "signal")
    v = c.cre.to_pandas()["signal"].to_numpy()
    assert v[0] > 0 and np.isnan(v[1:]).all()
    with pytest.raises(ValueError, match="another naming style.*rename_chroms"):
        c.measure("ens", "signal")


def test_what_is_not_a_block_names_the_reader_or_the_constructor(cell):
    for path, reader in (("peaks.bed", "Loci.make"), ("loops.bedpe", "Pairs.make"), ("genes.gtf", "Genes.make")):
        with pytest.raises(TypeError, match=f"read the file first.*{reader}"):
            cell["x"] = path
    table = pd.DataFrame({"chrom": ["chr1"], "start": [150], "end": [160]})
    cell["frame"] = table                                                        # a table of columns: records
    assert cell.blocks["frame"] == "records"
    with pytest.raises(TypeError, match="'frame' is records; a table with chrom, start and end.*Loci.from_frame"):
        cell.relate("frame", "cre", by="overlap")
    cell["sites"] = gb.Loci.from_frame(table)
    cell.relate("sites", "cre", by="overlap")
    assert cell.sites.to("cre").rows().tolist() == [0]


def test_a_block_on_another_named_genome_is_refused():
    hg38 = gb.Genome(["chr1"], name="hg38")
    c = gb.Cell("t", genome="hg19")
    with pytest.raises(ValueError, match="block 'cre' is on genome 'hg38'; cell 't' is on 'hg19'"):
        c["cre"] = gb.Loci.from_records([("chr1", 1, 5)], genome=hg38)
    c["cre"] = gb.Loci.from_records([("chr1", 1, 5)])                            # an unnamed Genome is taken
    gb.Cell("u", genome="hg38")["cre"] = gb.Loci.from_records([("chr1", 1, 5)], genome=hg38)
    gb.Cell("v")["cre"] = gb.Loci.from_records([("chr1", 1, 5)], genome=hg38)    # an unlabelled cell takes any


def test_chain_is_exported():
    assert gb.Chain is type(gb.Cell("t").add("a", {"x": np.arange(2)})["a"])


def test_set_operators_are_the_set_verbs(cell):
    a, b = cell.cre.where("h3k27ac > 10"), cell.cre.having("snps")           # rows 0 2 3 and rows 0 2
    c = cell.cre.where("start >= 2000")                                      # rows 2 3 4
    assert (a & c).rows().tolist() == a.both(c).rows().tolist() == [2, 3]
    assert (a | c).rows().tolist() == a.either(c).rows().tolist() == [0, 2, 3, 4]
    assert (a - b).rows().tolist() == a.minus(b).rows().tolist() == [3]
    assert (a ^ c).rows().tolist() == [0, 4]
    assert ((a | c) - b).rows().tolist() == [3, 4]
    # two blocks of one cell are compared by overlap, with no relation declared
    assert (cell.promoters & cell.snps).rows().tolist() == []
    assert (cell.cre & cell.promoters).rows().tolist() == [1, 3]
    assert (cell.cre - cell.promoters).rows().tolist() == [0, 2, 4]
    for op in (lambda: a & "cre", lambda: a | 3, lambda: a - None, lambda: a ^ [1]):
        with pytest.raises(TypeError, match="takes another chain"):
            op()


def test_a_chain_is_its_table(cell):
    import polars as pl
    import pyarrow as pa
    q = cell.cre.where("h3k27ac > 10")
    frame = q.to_pandas()
    assert frame.equals(q.collect()) and frame["row"].tolist() == [0, 2, 3]
    assert len(q) == 3 and q.shape == (3, 6) and q.columns == list(frame.columns)
    assert q.head(2).equals(frame.head(2)) and q.tail(1).equals(frame.tail(1))
    assert q.to_polars().to_pandas().equals(frame) and pl.DataFrame(q).shape == (3, 6)
    assert pa.table(q).num_rows == 3 and q.to_arrow().column_names == q.columns
    assert np.asarray(q).shape == (3, 6)
    assert not cell.cre.where("h3k27ac > 100") and len(cell.cre.where("h3k27ac > 100")) == 0
    with pytest.raises(TypeError, match="not iterable"):
        iter(q)
    # an aggregate and a route are tables too; to_pandas reads any block of the route
    n = cell.genes.to("promoters").to("cre", via="overlap").count()
    assert n.columns[-1] == "count" and n.to_pandas()["count"].tolist() == [1, 1, 0]
    route = cell.snps.to("cre")
    assert route.to_pandas(at="snps")["id"].tolist() == ["rs1", "rs2", "rs3"] and len(route) == 2


def test_printing_a_chain_shows_its_plan_and_its_rows(cell):
    q = cell.cre.where("h3k27ac > 10")
    text = repr(q)
    assert text.splitlines()[0] == "Chain(toy: cre [h3k27ac > 10])"
    assert text.splitlines()[1] == "3 rows of cre" and len(text.splitlines()) == 6
    assert "h3k27ac" in text.splitlines()[2] and text.splitlines()[-1].split()[:4] == ["3", "chr1", "5000", "5100"]
    assert repr(cell.cre.where("h3k27ac > 100")).splitlines()[1:] == ["0 rows of cre"]
    assert "cre · 3 rows" in q._repr_html_() and "h3k27ac &gt; 10" in q._repr_html_()
    # a chain that cannot run says why and does not raise from repr
    bad = repr(cell.cre.where("nope > 1"))
    assert "not run: ValueError" in bad and "no column 'nope'" in bad
    assert "not run" in cell.cre.where("nope > 1")._repr_html_()
    # a long table shows its first and its last rows
    big = gb.Cell("big")
    big["x"] = gb.Loci.from_records([("chr1", i, i + 1) for i in range(0, 300, 10)])
    lines = repr(big.x).splitlines()
    assert lines[1] == "30 rows of x" and lines[8] == "..." and len(lines) == 14
    assert lines[3].split()[0] == "0" and lines[-1].split()[0] == "29"

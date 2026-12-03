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


def test_a_chain_walks_both_ways_and_gives_the_rows_of_any_block(cell):
    fwd = cell.snps >> "cre" >> "promoters @ loops" >> "genes"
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
    t = cell["cre"].to("cre").collect()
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


def test_collect_lists_every_route_with_keys_and_edge_columns(cell):
    chain = (cell["snps"].where("p < 5e-8").to("cre").where("h3k27ac > 10")
             .to("promoters", via="loops").to("genes").where("tpm > 1"))
    t = chain.collect()
    assert list(t.columns) == ["snps", "cre", "loops.score", "loops.n", "loops.d", "promoters", "genes", "genes.name"]
    assert t[["snps", "cre", "promoters", "genes.name", "loops.score"]].values.tolist() == [[0, 0, 0, "A", 6.0]]
    full = (cell.snps >> "cre" >> "promoters @ loops" >> "genes").collect()
    assert len(full) == 5                                                         # rs1, rs2 x {p0, p1}; rs3 x p1
    # the two spellings that are gone
    assert not hasattr(chain, "paths")
    with pytest.raises(AttributeError, match="no attribute or block 'path'"):
        cell.path


def test_collect_names_blocks_and_chooses_columns(cell):
    chain = cell.snps >> "cre" >> "promoters @ loops" >> "genes"
    full = chain.collect()
    # blocks that are not next to each other: each combination once, no edge columns
    ends = chain.collect("snps", "genes")
    assert list(ends.columns) == ["snps", "genes", "genes.name"]
    want = full[["snps", "genes"]].drop_duplicates()
    assert sorted(map(tuple, ends[["snps", "genes"]].values)) == sorted(map(tuple, want.values))
    assert len(ends) == len(want) < len(full) or len(want) == len(full)
    # the table reads along the route, whatever the order the blocks are named in
    assert chain.collect("genes", "snps").equals(ends)
    whole = chain.collect("promoters", "genes", snps="id", cre=["start"])
    assert list(whole.columns) == ["snps", "snps.id", "cre", "cre.start", "loops.score", "loops.n", "loops.d",
                                   "promoters", "genes", "genes.name"]
    assert whole[["snps", "cre", "promoters", "genes"]].equals(full[["snps", "cre", "promoters", "genes"]])
    # blocks next to each other keep the edge columns of the hop between them
    hop = chain.collect("cre", "promoters")
    assert list(hop.columns) == ["cre", "loops.score", "loops.n", "loops.d", "promoters"]
    pairs = full[["cre", "promoters", "loops.score"]].drop_duplicates()
    assert sorted(map(tuple, hop[["cre", "promoters", "loops.score"]].values)) == sorted(map(tuple, pairs.values))
    # one block: its rows on a complete route
    assert chain.collect("cre")["cre"].tolist() == chain.rows("cre").tolist()
    # keywords choose the columns, and a block named with columns gives those only
    t = chain.collect(snps="id", cre=["chrom", "start"])
    assert list(t.columns) == ["snps", "snps.id", "cre", "cre.chrom", "cre.start"]
    assert len(t) == len(full[["snps", "cre"]].drop_duplicates())
    assert t["snps.id"].tolist() == cell.data("snps")["id"][t["snps"]].tolist()
    mixed = chain.collect("snps", genes=["tpm"])
    assert list(mixed.columns) == ["snps", "genes", "genes.tpm"] and len(mixed) == len(ends)
    assert list(chain.collect(genes=[]).columns) == ["genes"]
    # a computed column is a column of its block
    n = cell.genes.to("promoters").count().to("promoters")
    assert list(n.collect().columns) == ["genes", "genes.name", "genes.count", "promoters"]
    assert list(n.collect(genes="count").columns) == ["genes", "genes.count"]
    # a block walked twice
    twice = cell.cre.to("cre").collect("cre", cre_2=["start"])
    assert list(twice.columns) == ["cre", "loops.score", "loops.n", "loops.d", "cre_2", "cre_2.start"]
    with pytest.raises(ValueError, match="not a block of the route"):
        chain.collect("loops")
    with pytest.raises(ValueError, match="more than once"):
        chain.collect("snps", snps="id")
    with pytest.raises(ValueError, match="has no column 'nope'"):
        chain.collect(snps="nope")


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


def test_a_wrong_name_raises_on_its_own_line_and_frames_are_blocks(cell):
    cell["calls"] = pd.DataFrame({"site": [0, 0, 3], "alt": ["T", "A", "G"]})
    cell.relate("calls", "snps", rows="site")
    with pytest.raises(ValueError, match="no column 'no_such_column'"):
        cell["snps"].where("no_such_column > 1")
    with pytest.raises(ValueError, match="no column 'no_such_column'"):
        cell["snps"].where(no_such_column=1)
    with pytest.raises(KeyError, match="no block 'nope'"):
        cell["snps"].to("nope")
    with pytest.raises(ValueError, match="no relation named 'nope'"):
        cell.cre @ "nope"
    with pytest.raises(ValueError, match="has no edge column|has no column 'nope'"):
        cell.cre @ ("loops", "nope > 1")
    with pytest.raises(ValueError, match="has no column 'nope'"):
        cell.cre.to("cre", where="nope > 1")
    with pytest.raises(ValueError, match="has no column 'nope'"):
        cell.cre.having("cre", where="nope > 1")
    with pytest.raises(ValueError, match="has no column 'nope'"):
        cell.genes.to("promoters").sum("nope")
    with pytest.raises(ValueError, match="has no column 'nope'"):
        cell.cre.top(2, "nope")
    with pytest.raises(SyntaxError):
        cell.cre.where("start >")
    assert cell["snps"].to("calls").count().to_pandas()["count"].tolist() == [2, 0, 0, 1]


def test_a_chain_is_a_value(cell):
    old = cell.cre.where("h3k27ac > 10")
    hop = old >> "snps"
    agg = cell.genes.to("promoters").to("cre", via="loops").sum("h3k27ac")
    edge = cell.cre.to("cre", where="score >= 5")
    seen = (old.rows().tolist(), hop.rows().tolist(), agg.to_pandas()["h3k27ac"].tolist(),
            edge.rows().tolist(), edge.collect()[["cre", "cre_2"]].values.tolist())
    assert len(old) == 3 and repr(old).splitlines()[1] == "3 rows of cre"       # looked at, as in the report
    # the cell changes under them: a block column and an edge column are replaced
    cell.column("cre", "h3k27ac", np.zeros(5), overwrite=True)
    cell.column(("cre", "cre"), "score", np.zeros(len(cell.edges("cre", "cre"))), overwrite=True)
    assert (old.rows().tolist(), hop.rows().tolist(), agg.to_pandas()["h3k27ac"].tolist(),
            edge.rows().tolist(), edge.collect()[["cre", "cre_2"]].values.tolist()) == seen
    assert len(old) == 3 and old.rows("cre").tolist() == seen[0]
    # a chain written now sees the cell as it is now
    assert len(cell.cre.where("h3k27ac > 10")) == 0 and len(cell.cre.where("h3k27ac == 0")) == 5
    assert len(cell.cre.to("cre", where="score >= 5")) == 0
    assert cell.genes.to("promoters").to("cre", via="loops").sum("h3k27ac").to_pandas()["h3k27ac"].tolist() == [0, 0, 0]
    # a step added to an old chain is worked out when it is written, on the old chain's rows
    assert old.where("h3k27ac == 0").rows().tolist() == seen[0]
    # the values a table shows are the cell's own, read when the table is made
    assert old.to_pandas()["h3k27ac"].tolist() == [0, 0, 0]


def test_replacing_a_column_is_explicit(cell, bw_path):
    strong = cell.cre.where("h3k27ac > 10")
    n = len(cell.edges("cre", "cre"))
    # a column added through the cell, a column of the table, a coordinate, a records column
    for block, name, size in (("cre", "h3k27ac", 5), ("snps", "p", 4), ("cre", "start", 5), ("genes", "tpm", 3),
                              ("loops", "score", 5)):
        with pytest.raises(ValueError, match=rf"column '{name}' of block '{block}' exists; pass overwrite=True "
                                             rf"to replace it\. Chains written before keep their rows"):
            cell.column(block, name, np.zeros(size))
    # an edge column: one the relation came with, and one added
    cell.column(("cre", "cre"), "w", np.ones(n))
    for name in ("score", "d", "w"):
        with pytest.raises(ValueError, match=rf"column '{name}' of the relation 'loops' of 'cre' and 'cre' exists; "
                                             rf"pass overwrite=True"):
            cell.column(("cre", "cre"), name, np.zeros(n))
    # a refused call changes nothing
    assert cell.cre.to_pandas()["h3k27ac"].tolist() == [12.0, 3.0, 20.0, 15.0, 1.0]
    assert cell.edges("cre", "cre")["w"].tolist() == [1.0] * n and len(strong) == 3
    # a new name needs no flag, and the same name on another block or another relation is new
    cell.column("cre", "tpm", np.arange(5.0)).column("promoters", "h3k27ac", np.zeros(3))
    cell.column(("cre", "promoters", "loops"), "w", np.zeros(len(cell.edges("cre", "promoters", "loops"))))
    cell.column(("cre", "promoters", "overlap"), "w", np.zeros(len(cell.edges("cre", "promoters", "overlap"))))
    assert cell.edges("cre", "cre")["w"].tolist() == [1.0] * n
    # overwrite=True replaces: an old chain keeps its rows and shows the new values
    assert cell.column("cre", "h3k27ac", np.zeros(5), overwrite=True) is cell
    cell.column(("cre", "cre"), "w", np.full(n, 7.0), overwrite=True)
    assert strong.rows().tolist() == [0, 2, 3] and strong.to_pandas()["h3k27ac"].tolist() == [0, 0, 0]
    assert len(cell.cre.where("h3k27ac > 10")) == 0 and cell.edges("cre", "cre")["w"].tolist() == [7.0] * n
    # measure follows the same rule, and refuses before it opens a file
    cell["signal"] = str(bw_path)
    cell.measure("cre", "signal")
    first = cell.cre.to_pandas()["signal"].to_numpy()
    with pytest.raises(ValueError, match="column 'signal' of block 'cre' exists; pass overwrite=True"):
        cell.measure("cre", "signal", stat="max")
    with pytest.raises(ValueError, match="column 'h3k27ac' of block 'cre' exists"):
        cell.measure("cre", "signal", name="h3k27ac")
    np.testing.assert_array_equal(cell.cre.to_pandas()["signal"].to_numpy(), first)
    cell.measure("cre", "signal", stat="max", name="top").measure("promoters", "signal")
    cell.measure("cre", "signal", stat="max", overwrite=True)
    np.testing.assert_array_equal(cell.cre.to_pandas()["signal"].to_numpy(), cell.cre.to_pandas()["top"].to_numpy())
    cell["gone"] = str(bw_path) + ".missing.bw"
    cell.column("cre", "gone", np.zeros(5))
    with pytest.raises(ValueError, match="column 'gone' of block 'cre' exists"):
        cell.measure("cre", "gone")


def test_the_table_of_a_block_keeps_its_columns(cell):
    import copy, pickle
    snps, loops, genes = cell.data("snps"), cell.data("loops"), cell.data("genes")
    lead = cell.snps.where("p < 1e-8")
    says = r"column 'p' belongs to block 'snps' of cell 'toy': .* cell\.column\('snps', 'p', values, overwrite=True\)"
    for change in (lambda: snps.__setitem__("p", np.ones(4)), lambda: snps.cols.__setitem__("p", np.ones(4)),
                   lambda: setattr(snps.cols, "p", np.ones(4)), lambda: snps.cols.update(p=np.ones(4), q=np.ones(4)),
                   lambda: snps.cols.__delitem__("p"), lambda: snps.cols.pop("p"), lambda: snps.cols.popitem()):
        with pytest.raises(ValueError, match=says):
            change()
    with pytest.raises(ValueError, match="columns 'id', 'p' belong to block 'snps'"):
        snps.cols.clear()
    with pytest.raises(ValueError, match="these columns belong to block 'snps' of cell 'toy'"):
        snps.cols = {}
    with pytest.raises(ValueError, match="column 'score' belongs to block 'loops'"):
        loops.cols["score"] = np.zeros(5)
    with pytest.raises(ValueError, match="these columns belong to block 'loops'"):
        loops.cols = Props({})
    with pytest.raises(ValueError, match="column 'tpm' belongs to block 'genes'"):
        genes["tpm"] = np.zeros(3)
    # a refused change changes nothing
    assert list(snps.cols) == ["id", "p"] and "q" not in snps.cols and lead.rows().tolist() == [0, 2, 3]
    assert snps["p"].tolist() == [1e-9, 1e-3, 1e-12, 1e-20] and loops["score"].tolist() == [2.0, 5.0, 1.0, 4.0, 3.0]
    # a new column is added as before, the cell sees it, and from then on it is kept too
    snps["maf"] = np.array([0.1, 0.2, 0.3, 0.4])
    assert cell.snps.where("maf > 0.25").rows().tolist() == [2, 3]
    with pytest.raises(ValueError, match="column 'maf' belongs to block 'snps'"):
        snps["maf"] = np.zeros(4)
    # the cell is where a column is replaced
    cell.column("snps", "p", np.ones(4), overwrite=True)
    assert lead.rows().tolist() == [0, 2, 3] and len(cell.snps.where("p < 1e-8")) == 0
    # a copy is free of the cell, and so is a table that only stood in a chain
    other = snps.copy()
    other["p"] = np.zeros(4)
    loose = gb.Loci.from_records([("chr1", 150, 160)])
    loose["w"] = np.array([1.0])
    assert len(cell.cre & loose) == 1
    loose["w"] = np.array([2.0])
    # a copied cell holds its own tables, and a table read back alone is free
    twin = copy.deepcopy(cell)
    assert twin.data("snps") is not snps
    with pytest.raises(ValueError, match="column 'id' belongs to block 'snps'"):
        twin.data("snps")["id"] = np.zeros(4)
    pickle.loads(pickle.dumps(snps))["p"] = np.zeros(4)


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
    assert frame["row"].tolist() == [0, 2, 3] and q.collect()["cre"].tolist() == [0, 2, 3]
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
    # a long table shows its first and its last rows
    big = gb.Cell("big")
    big["x"] = gb.Loci.from_records([("chr1", i, i + 1) for i in range(0, 300, 10)])
    lines = repr(big.x).splitlines()
    assert lines[1] == "30 rows of x" and lines[8] == "..." and len(lines) == 14
    assert lines[3].split()[0] == "0" and lines[-1].split()[0] == "29"


def test_at_names_the_relation_of_a_hop(cell):
    # cre and promoters are related by loops and by overlap: a hop has to say which
    with pytest.raises(ValueError, match="pick one with via="):
        cell.cre >> cell.promoters
    by_loops = cell.cre.to("promoters", via="loops").rows().tolist()
    by_overlap = cell.cre.to("promoters", via="overlap").rows().tolist()
    assert by_loops != by_overlap
    assert (cell.cre >> cell.promoters @ "loops").rows().tolist() == by_loops          # @ binds tighter than >>
    assert (cell.cre >> cell.promoters @ "overlap").rows().tolist() == by_overlap
    assert (cell.cre >> "promoters @ loops").rows().tolist() == by_loops
    assert (cell.cre >> "promoters@overlap").rows().tolist() == by_overlap
    assert cell.cre.to(cell.promoters @ "loops").rows().tolist() == by_loops
    assert cell.cre.to("promoters @ loops").rows().tolist() == by_loops
    assert (cell.snps >> "cre" >> "promoters @ loops" >> "genes").rows().tolist() == \
        (cell.snps >> "cre" >> ("promoters", "loops") >> "genes").rows().tolist()
    # the chain after @ keeps its own rows: the hop lands on them only
    p1 = cell.promoters.where("start == 5000")
    assert (cell.cre >> p1 @ "loops").rows().tolist() == [1]
    assert (cell.cre >> p1 @ "loops").rows("cre").tolist() == cell.cre.to("promoters", via="loops").both(p1).rows("cre").tolist()
    assert (cell.cre >> (cell.promoters @ "loops").where("start == 5000")).rows().tolist() == [1]
    # having and lacking read the same tag
    assert cell.promoters.lacking(cell.cre @ "loops").rows().tolist() == cell.promoters.lacking("cre", via="loops").rows().tolist()
    assert cell.promoters.having(cell.cre @ "overlap").rows().tolist() == cell.promoters.having("cre", via="overlap").rows().tolist()
    assert cell.promoters.having("cre @ loops").rows().tolist() == cell.promoters.having("cre", via="loops").rows().tolist()
    strong = cell.cre.where("h3k27ac > 10")
    assert cell.promoters.having(strong @ "loops").rows().tolist() == cell.promoters.having(strong, via="loops").rows().tolist()
    # an edge filter rides along as (relation, expression)
    kept = cell.cre.to("promoters", via="loops", where="score >= 6").rows().tolist()
    assert (cell.cre >> cell.promoters @ ("loops", "score >= 6")).rows().tolist() == kept and kept != by_loops
    assert cell.cre.having(cell.promoters @ ("loops", "score >= 6")).rows().tolist() == \
        cell.cre.having("promoters", via="loops", where="score >= 6").rows().tolist()
    assert "@ loops[score >= 6]" in repr(cell.promoters @ ("loops", "score >= 6")).splitlines()[0]
    # what @ refuses
    with pytest.raises(ValueError, match="'promoters' has no relation named 'tss2'; its relations are 'loops', 'overlap', 'tss'"):
        cell.promoters @ "tss2"
    with pytest.raises(TypeError, match="takes the name of a relation"):
        cell.promoters @ 3
    with pytest.raises(ValueError, match="name two different things"):
        cell.cre.to(cell.promoters @ "loops", via="overlap")
    with pytest.raises(ValueError, match="name two different relations"):
        cell.cre.to("promoters @ loops", via="overlap")
    with pytest.raises(ValueError, match="not related by 'tss'"):
        cell.cre >> cell.promoters @ "tss"


def _fresh(cell):
    c = gb.Cell("again", genome="hg19")
    for name in ("cre", "promoters", "snps", "loops"):
        c[name] = cell.data(name)
    c.add("genes", cell.data("genes"), key="name")
    c["assoc"] = {"id": np.array(["rs1", "rs1", "rs3", "rs9"], object), "study": np.array([1, 2, 3, 4])}
    return c


def test_relations_written_as_strings_in_one_call(cell):
    c = _fresh(cell)
    assert c.relate("snps & cre", "cre > promoters @ loops", "cre & promoters", "cre>cre@loops",
                    "genes ~ promoters @ tss", "assoc ~ snps @ id") is c
    assert c.relations == [("snps", "cre", "overlap"), ("cre", "promoters", "loops"), ("cre", "promoters", "overlap"),
                           ("cre", "cre", "loops"), ("genes", "promoters", "tss"), ("assoc", "snps", "id")]
    # the same cell as the keyword form builds
    for a, b, name in cell.relations:
        assert c.edges(a, b, via=name).equals(cell.edges(a, b, via=name))
    assert c.snps.to("assoc").count().to_pandas()["count"].tolist() == [2, 0, 1, 0]          # on= : both hold id
    assert c.genes["B"].to("promoters").rows().tolist() == [1]                               # rows= : genes holds tss
    # r= reaches the > relations of the call
    w = _fresh(cell).relate("snps & cre", "cre > cre @ loops", r=150)
    k = _fresh(cell).relate("cre", "cre", by="loops", r=150)
    assert w.edges("cre", "cre").equals(k.edges("cre", "cre")) and w.relations[0] == ("snps", "cre", "overlap")


def test_a_call_declares_all_its_relations_or_none(cell):
    c = _fresh(cell)
    for bad, match in ((("snps & cre", "cre > promoters"), "name the pairs block after '@' \\('loops'\\)"),
                       (("snps & cre", "genes ~ promoters"), "name the column after '@'"),
                       (("snps & cre", "genes ~ promoters @ nope"), "neither 'genes' nor 'promoters' has a column 'nope'"),
                       (("snps & cre", "cre > promoters @ overlap"), "overlap is written 'cre & promoters'"),
                       (("snps & cre", "cre & promoters @ loops"), "takes no '@ loops'"),
                       (("snps & cre", "cre >> promoters @ loops"), "write 'a & b'"),
                       (("snps & cre", "cre > promoters @ loops", "cre > promoters @ loops"), "already related by 'loops'"),
                       (("snps & cre", "cre > promoters @ genes"), "'genes' is records")):
        with pytest.raises((ValueError, TypeError), match=match):
            c.relate(*bad)
        assert c.relations == []
    with pytest.raises(KeyError, match="no block 'nope'"):
        c.relate("snps & nope")
    with pytest.raises(ValueError, match="either two block names with by="):
        c.relate("snps & cre", by="overlap")
    with pytest.raises(ValueError, match="either two block names with by="):
        c.relate("snps & cre", "cre")
    with pytest.raises(TypeError, match="two block names and one of by=, on=, rows="):
        c.relate("snps")
    with pytest.raises(ValueError, match="give one of by=, on=, rows="):
        c.relate("snps", "cre")
    with pytest.raises(ValueError, match="no 'a > b @ pairs' relation in this call"):
        c.relate("snps & cre", r=100)
    assert c.relations == []
    for name in ("a b", "a@b", "a>b", "a~b", "a&b", "a|b"):
        with pytest.raises(ValueError, match="symbols that write a relation"):
            c[name] = cell.data("cre")


def test_the_plan_line_states_the_whole_question(cell):
    def plan(q):
        return repr(q).splitlines()[0]
    a = cell.cre.where("h3k27ac > 10")
    assert plan(cell.genes.to("promoters").to("cre", via="loops").sum("loops.score").top(2)) == \
        "Chain(toy: genes + loops_score (genes -tss-> promoters -loops-> cre) [top 2])"
    assert plan(cell.cre.lacking("promoters", via="overlap")) == "Chain(toy: cre [lacking promoters @ overlap])"
    assert plan(cell.cre.having(cell.snps.where("p < 1e-8"))) == "Chain(toy: cre [having (snps [p < 1e-8]) @ overlap])"
    assert plan(a - cell.cre.having("snps")) == "Chain(toy: cre [h3k27ac > 10] [minus (cre [having snps @ overlap])])"
    assert plan(a & cell.promoters) == "Chain(toy: cre [h3k27ac > 10] [both promoters])"
    assert plan(a | cell.cre.where("start >= 2000")) == "Chain(toy: (cre [h3k27ac > 10] | cre [start >= 2000]))"
    assert plan(a.top(2, "h3k27ac")) == "Chain(toy: cre [h3k27ac > 10] [top 2 by h3k27ac])"
    assert plan(cell.snps >> cell.cre >> cell.promoters @ "loops" >> cell.genes["A"]) == \
        "Chain(toy: snps -overlap-> cre -loops-> promoters -tss-> genes [both (genes [name='A'])])"
    other = gb.Cell("other", genome="hg19")
    other["cre"] = gb.Loci.from_records([("chr1", 150, 300)])
    assert plan(a - other.cre) == "Chain(toy: cre [h3k27ac > 10] [minus (other: cre)])"
    files = gb.Cell("files")
    files["a"], files["b"] = "x/y/m.cool", "m.mcool::resolutions/5000"
    assert "contacts   m.cool\n" in repr(files) + "\n" and "contacts   m.mcool::resolutions/5000" in repr(files)


def test_and_and_minus_test_the_relation_named_by_at(cell):
    # promoters and cre are related by overlap and by loops, and the two tests differ
    by_overlap = cell.promoters.having("cre", via="overlap").rows().tolist()
    by_loops = cell.promoters.having("cre", via="loops").rows().tolist()
    assert by_overlap == [0, 1] and by_loops == [0, 1, 2]
    assert (cell.promoters & cell.cre).rows().tolist() == by_overlap                     # no @: overlap, as before
    assert (cell.promoters & cell.cre @ "loops").rows().tolist() == by_loops
    assert (cell.promoters & cell.cre @ "overlap").rows().tolist() == by_overlap
    assert (cell.promoters - cell.cre @ "loops").rows().tolist() == cell.promoters.lacking(cell.cre @ "loops").rows().tolist() == []
    assert (cell.promoters - cell.cre @ "overlap").rows().tolist() == [2]
    assert cell.promoters.minus(cell.cre @ "overlap").rows().tolist() == [2]
    assert cell.promoters.both(cell.cre @ "loops").rows().tolist() == by_loops
    # the chain after @ keeps its rows, and an edge filter rides along
    strong = cell.cre.where("h3k27ac > 10")
    assert (cell.promoters & strong @ "loops").rows().tolist() == cell.promoters.having(strong, via="loops").rows().tolist()
    assert (cell.promoters - strong @ "loops").rows().tolist() == cell.promoters.lacking(strong, via="loops").rows().tolist()
    assert (cell.cre & cell.promoters @ ("loops", "score >= 6")).rows().tolist() == \
        cell.cre.having("promoters", via="loops", where="score >= 6").rows().tolist()
    # regions off every promoter that loop to one: - and & read left to right, @ binds first
    assert (cell.cre - cell.promoters & cell.promoters @ "loops").rows().tolist() == \
        cell.cre.lacking("promoters", via="overlap").having("promoters", via="loops").rows().tolist() == [0, 2, 4]
    # a block with itself: the rows a loop joins to another row
    assert (cell.cre & cell.cre @ "loops").rows().tolist() == cell.cre.having("cre").rows().tolist()
    assert (cell.cre - cell.cre @ "loops").rows().tolist() == cell.cre.lacking("cre").rows().tolist()
    # a relation the route also uses: >> keeps the rows of the chain it lands on
    assert (cell.cre >> strong @ "loops").rows().tolist() == cell.cre.to("cre", via="loops").both(strong).rows().tolist()
    assert repr(cell.promoters - cell.cre @ "loops").splitlines()[0] == "Chain(toy: promoters [lacking cre @ loops])"
    # | and ^ join rows and do not take a relation; a relation stays in its cell
    for op in (lambda: cell.promoters | cell.cre @ "loops", lambda: cell.promoters ^ cell.cre @ "loops",
               lambda: cell.promoters.either(cell.cre @ "loops")):
        with pytest.raises(ValueError, match="only tests for a link"):
            op()
    with pytest.raises(ValueError, match="not related by 'tss'"):
        cell.cre & cell.promoters @ "tss"
    other = gb.Cell("other", genome="hg19")
    other["cre"], other["loops"] = cell.data("cre"), cell.data("loops")
    other.relate("cre > cre @ loops")
    with pytest.raises(ValueError, match="a relation joins blocks of one cell"):
        cell.cre & other.cre @ "loops"
    with pytest.raises(ValueError, match="a relation joins blocks of one cell"):
        cell.cre.having(other.cre)
    assert len((cell.cre @ "loops") ^ cell.cre.where("start > 100")) == 1               # a mark on the left changes nothing


# ── tables that are not blocks ───────────────────────────────────────────

def _peaks():
    # overlaps c1 [1000, 1100) and c3 [5000, 5100); a second table overlaps c0 only
    return (gb.Loci.from_records([("chr1", 1050, 1060), ("chr1", 5090, 5200), ("chr1", 7000, 7010)]),
            gb.Loci.from_records([("chr1", 150, 160)]))


def test_a_loci_that_is_not_a_block_is_tested_by_overlap(cell):
    peaks, one = _peaks()
    by_hand = np.flatnonzero(cell.data("cre").overlap_any(peaks)).tolist()
    assert by_hand == [1, 3]
    assert (cell.cre & peaks).rows().tolist() == cell.cre.having(peaks).rows().tolist() == cell.cre.both(peaks).rows().tolist() == by_hand
    assert (cell.cre - peaks).rows().tolist() == cell.cre.lacking(peaks).rows().tolist() == cell.cre.minus(peaks).rows().tolist() == [0, 2, 4]
    assert (cell.cre.where("h3k27ac > 10") & peaks & cell.cre.having("snps")).rows().tolist() == []
    assert (cell.cre.where("h3k27ac > 10") & peaks).rows().tolist() == [3]
    assert (cell.cre & peaks & one).rows().tolist() == [] and (cell.cre - peaks - one).rows().tolist() == [2, 4]
    # the result is a chain of the cell: it hops along the declared relations and combines with its chains
    assert (cell.snps >> (cell.cre - peaks)).rows().tolist() == [0, 2]
    assert ((cell.cre & peaks) >> "snps").rows().tolist() == []
    assert ((cell.cre & one) >> "snps").to_pandas()["id"].tolist() == ["rs1", "rs2"]
    assert ((cell.cre & peaks) | (cell.cre & one)).rows().tolist() == [0, 1, 3]
    assert ((cell.cre & peaks) & cell.cre.where("start > 2000")).rows().tolist() == [3]
    # | and ^ make the union of the two tables, as for two cells
    assert sorted((cell.cre | peaks).to_pandas()["start"].tolist()) == [100, 1000, 2000, 5000, 7000, 9000]
    assert sorted((cell.cre ^ peaks).to_pandas()["start"].tolist()) == [100, 2000, 7000, 9000]
    # nothing is declared: the cell is as it was, and the plan says what was tested
    assert "loci" not in cell.blocks and len(cell.relations) == 5
    assert repr(cell.cre - peaks).splitlines()[0] == "Chain(toy: cre [lacking loci @ overlap])"
    # a table that is a block of the cell is used as that block
    assert (cell.cre & cell.data("promoters")).rows().tolist() == (cell.cre & cell.promoters).rows().tolist()
    with pytest.raises(ValueError, match="pick one with via="):
        cell.cre.having(cell.data("promoters"))                       # cre and promoters hold two relations
    assert cell.cre.having(cell.data("promoters"), via="overlap").rows().tolist() == [1, 3]


def test_a_loci_reached_through_a_pairs_block(cell):
    peaks, one = _peaks()
    extra = gb.Cell("with", genome="hg19")
    extra["cre"], extra["loops"], extra["peaks"], extra["one"] = cell.data("cre"), cell.data("loops"), peaks, one
    extra.relate("cre > peaks @ loops", "cre > one @ loops", "cre & peaks")
    declared = extra.cre.having("peaks", via="loops").rows().tolist()
    assert declared and declared != extra.cre.having("peaks", via="overlap").rows().tolist()
    assert (cell.cre & peaks @ "loops").rows().tolist() == cell.cre.having(peaks, via="loops").rows().tolist() == declared
    assert (cell.cre - peaks @ "loops").rows().tolist() == extra.cre.lacking("peaks", via="loops").rows().tolist()
    assert (cell.cre & one @ "loops").rows().tolist() == extra.cre.having("one").rows().tolist()
    # an edge filter after @, and the same with where=
    kept = extra.cre.having("peaks", via="loops", where="score >= 5").rows().tolist()
    assert (cell.cre & peaks @ ("loops", "score >= 5")).rows().tolist() == kept
    assert cell.cre.having(peaks, via="loops", where="score >= 5").rows().tolist() == kept
    # a hop lands on the table, called loci on the route
    hop = cell.cre.where("start == 100") >> peaks @ "loops"
    assert hop.block == "loci" and hop.rows().tolist() == extra.cre.where("start == 100").to("peaks", via="loops").rows().tolist()
    assert hop.to_pandas()[["chrom", "start", "end"]].values.tolist() == peaks.to_pandas().iloc[hop.rows()][["chrom", "start", "end"]].values.tolist()
    assert (cell.cre >> peaks).rows().tolist() == [0, 1] and cell.cre.to(peaks).rows("cre").tolist() == [1, 3]
    routes = (cell.snps >> "cre" >> peaks @ "loops").collect()
    assert list(routes.columns) == ["snps", "cre", "loops.score", "loops.n", "loops.d", "loci"] and len(routes)
    assert repr(hop).splitlines()[0] == "Chain(toy: cre [start == 100] -loops-> loci)"
    # two tables in one question get two names
    two = cell.cre.where("start == 100").to(peaks @ "loops").to(one @ "loops")
    assert [p.block for p in two._pos] == ["cre", "loci", "loci_2"]
    # the benchmark's shape: tests against tables that are not blocks, then a declared hop
    q = (cell.promoters & peaks & (one | peaks) @ "loops") >> "genes"
    assert q.rows().tolist() == cell.genes.having(cell.promoters.having(peaks).having((one | peaks) @ "loops")).rows().tolist()


def test_what_a_table_that_is_not_a_block_refuses(cell):
    peaks, _ = _peaks()
    with pytest.raises(ValueError, match="only tests for a link: use & or -"):
        cell.cre | peaks @ "loops"
    with pytest.raises(ValueError, match="reached by overlap or through a pairs block of the cell; 'tss' is not one \\('loops'\\)"):
        cell.cre & peaks @ "tss"
    with pytest.raises(ValueError, match="'nope' is not one"):
        cell.cre.having(peaks, via="nope")
    with pytest.raises(ValueError, match="name two different pairs blocks"):
        cell.cre.having(peaks @ "loops", via="overlap")
    with pytest.raises(ValueError, match="where= filters the edges of a pairs block"):
        cell.cre.having(peaks, where="score > 1")
    with pytest.raises(TypeError, match="takes the name of a pairs block"):
        peaks @ 3
    with pytest.raises(TypeError, match="needs interval blocks; 'genes' is records"):
        cell.genes & peaks
    hg38 = gb.Loci.from_records([("chr1", 1, 2)], genome=gb.Genome(name="hg38"))
    for op in (lambda: cell.cre & hg38, lambda: cell.cre | hg38, lambda: cell.cre >> hg38 @ "loops"):
        with pytest.raises(ValueError, match="on genome 'hg38'; cell 'toy' is on 'hg19'"):
            op()
    bare = gb.Loci.from_records([("1", 1050, 1060)])
    with pytest.raises(ValueError, match="another naming style"):
        (cell.cre & bare).rows()

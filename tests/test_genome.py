"""Genome: blocks, relations and chains, checked against joins written out by hand."""
import warnings

import numpy as np
import pandas as pd
import pytest

import genomeblocks as gb
from genomeblocks._props import Props


# One chromosome. CREs c0..c4; promoter windows p0..p2; genes g0..g2 point to windows by row.
#   c0 [100, 200)   c1 [1000, 1100)   c2 [2000, 2100)   c3 [5000, 5100)   c4 [9000, 9100)
#   p0 [1050, 1250) overlaps c1        p1 [5000, 5200) overlaps c3        p2 [7000, 7200) overlaps none
# Loops (anchor, anchor, score): c0-c1 (2), c0-c3 (5), c2-c3 (1), c0-c1 again through wider anchors (4),
# and c4-p2's region (3). Through the loops: c0-p0 (2 + 4), c0-p1 (5), c2-p1 (1), c4-p2 (3).
@pytest.fixture
def genome():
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
    c = gb.Genome("toy", assembly="hg19")
    c["cre"], c["promoters"], c["snps"], c["loops"] = cre, prom, snps, loops
    c.add("genes", genes, key="name")
    c.relate("snps", "cre", by="overlap")
    c.relate("cre", "promoters", by="loops")
    c.relate("cre", "promoters", by="overlap")
    c.relate("cre", "cre", by="loops")
    c.relate("genes", "promoters", rows="tss")
    c.column("cre", "h3k27ac", [12.0, 3.0, 20.0, 15.0, 1.0])
    return c


def test_blocks_have_kinds_and_are_set_once(genome):
    assert genome.blocks == {"cre": "loci", "promoters": "loci", "snps": "loci", "loops": "pairs",
                           "genes": "table"}
    with pytest.raises(ValueError, match="set once"):
        genome["cre"] = genome.data("cre")
    with pytest.raises(ValueError, match="'overlap'"):
        genome["overlap"] = genome.data("cre")
    with pytest.raises(TypeError, match=r"block 'annot': a Loci, a Pairs, a table of columns .* a handle on a file .* not object"):
        genome["annot"] = object()


def test_where_filters_by_expression_keyword_and_key(genome):
    assert genome["cre"].where("h3k27ac > 10").rows().tolist() == [0, 2, 3]
    assert genome["cre"].where("h3k27ac > 10 and start >= 2000").rows().tolist() == [2, 3]
    assert genome["snps"].where("id == 'rs3'").rows().tolist() == [2]
    assert genome["genes"].where(name="B").rows().tolist() == [1]
    assert genome.genes["C"].rows().tolist() == [2]
    assert genome.genes[["A", "C"]].rows().tolist() == [0, 2]
    with pytest.raises(ValueError, match="no column 'nope'"):
        genome["cre"].where("nope > 1").rows()
    with pytest.raises(ValueError, match="no key column"):
        genome["cre"]["x"]


def test_joins_follow_overlap_loops_and_row_pointers(genome):
    assert (genome.snps @ genome.cre).rows().tolist() == [0, 2]                   # rs1, rs2 in c0; rs3 in c2
    assert (genome.snps.where("id == 'rs3'") @ genome.cre).rows().tolist() == [2]
    # c0 loops to the anchors over c1 and c3: p0 lies on c1's anchors, p1 on c3's
    assert (genome.cre.where("start == 100") @ genome.loops @ genome.promoters).rows().tolist() == [0, 1]
    assert (genome.cre @ genome.promoters).rows().tolist() == [0, 1]              # their own relation: overlap
    assert (genome.promoters @ genome.genes).rows().tolist() == [0, 1, 2]
    # cre and promoters meet by overlap and through loops: the expression says which, there is nothing to pick
    assert (genome.cre @ genome.promoters).rows("cre").tolist() == [1, 3]
    assert (genome.cre @ genome.loops @ genome.promoters).rows("cre").tolist() == [0, 2, 4]
    with pytest.raises(ValueError, match=r"'snps' \(loci\) and 'genes' \(table\) do not meet by themselves"):
        genome.snps @ genome.genes


def test_a_chain_walks_both_ways_and_gives_the_rows_of_any_block(genome):
    fwd = genome.snps @ genome.cre @ genome.loops @ genome.promoters @ genome.genes
    assert fwd.rows().tolist() == [0, 1]                                          # genes A and B
    assert fwd.where(name="B").rows("snps").tolist() == [0, 1, 2]                 # rs1, rs2 (c0-c3) and rs3 (c2-c3)
    assert fwd.where(name="A").rows("snps").tolist() == [0, 1]
    back = genome.genes.where("name == 'A'") @ genome.promoters @ genome.loops @ genome.cre @ genome.snps
    assert back.rows().tolist() == [0, 1]
    short = genome.snps @ genome.cre @ genome.loops @ genome.promoters @ genome.genes["A"]
    assert short.rows("snps").tolist() == [0, 1]
    assert list(fwd.to_pandas("snps").id) == ["rs1", "rs2", "rs3"]


def test_having_and_lacking_keep_the_block(genome):
    assert (genome.cre & genome.snps).rows().tolist() == genome.cre.having(genome.snps).rows().tolist() == [0, 2]
    assert (genome.cre - genome.snps).rows().tolist() == genome.cre.lacking(genome.snps).rows().tolist() == [1, 3, 4]
    assert (genome.promoters - genome.cre @ genome.loops).rows().tolist() == []
    assert (genome.promoters - genome.cre).rows().tolist() == [2]
    strong = genome.snps.where("p < 5e-8")
    assert (genome.cre & strong).rows().tolist() == [0, 2]
    assert (genome.cre & genome.snps.where("id == 'rs2'")).rows().tolist() == [0]


def test_loop_edges_sum_each_loop_once(genome):
    t = (genome.cre @ genome.loops @ genome.cre).collect()
    edge = {(a, b): s for a, b, s in zip(t["cre"], t["cre_2"], t["loops.score"])}
    # c0-c1 is joined by two loops (2 and 4), c0-c3 by one (5), c2-c3 by one (1); both directions are listed
    assert edge == {(0, 1): 6.0, (1, 0): 6.0, (0, 3): 5.0, (3, 0): 5.0, (2, 3): 1.0, (3, 2): 1.0}
    assert dict(zip(zip(t["cre"], t["cre_2"]), t["loops.n"]))[(0, 1)] == 2


def test_count_and_sum_aggregate_distinct_rows_and_edges(genome):
    gc = genome.genes @ genome.promoters @ genome.loops @ genome.cre
    per_gene = gc.count()
    assert per_gene.to_pandas()[["name", "count"]].values.tolist() == [["A", 1], ["B", 2], ["C", 1]]
    total = gc.sum("loops.score", by="genes")
    assert total.to_pandas().loops_score.tolist() == [6.0, 6.0, 3.0]                # A: c0-p0; B: c0-p1 + c2-p1; C: c4-p2
    assert total.top(1).to_pandas().name.tolist() == ["A"]
    assert total.where("loops_score > 5").top(2).rows().tolist() == [0, 1]
    strength = (genome.cre @ genome.loops @ genome.cre).sum("loops.score")
    assert strength.to_pandas().loops_score.tolist() == [11.0, 6.0, 1.0, 6.0, 0.0]
    acetyl = gc.sum("h3k27ac")
    assert acetyl.to_pandas().h3k27ac.tolist() == [12.0, 32.0, 1.0]
    with pytest.raises(ValueError, match="Rows of one block have nothing to count"):
        genome.genes.count()


def test_an_edge_inside_a_group_counts_once(genome):
    groups = gb.Loci.from_records([("chr1", 0, 1200), ("chr1", 1900, 6000)])     # {c0, c1} and {c2, c3}
    genome["group"] = groups                                                     # overlap needs no declaration
    contacts = (genome.group @ genome.cre @ genome.loops @ genome.cre).sum("loops.score", by="group")
    # group 0: c0-c1 (6, inside, once) + c0-c3 (5); group 1: c2-c3 (1, inside) + c3-c0 (5)
    assert contacts.to_pandas().loops_score.tolist() == [11.0, 6.0]


def test_set_operations_on_one_block_and_across_genomes(genome):
    a, b = genome.cre.where("h3k27ac > 10"), genome.cre & genome.snps
    assert (a & b).rows().tolist() == [0, 2]
    assert (a - b).rows().tolist() == [3]
    assert a.either(genome.cre.where("start == 9000")).rows().tolist() == [0, 2, 3, 4]
    assert (a.either(b) @ genome.snps).rows().tolist() == [0, 1, 2]               # the result keeps joining
    other = gb.Genome("other", assembly="hg19")
    other["cre"] = gb.Loci.from_records([("chr1", 150, 300), ("chr1", 7000, 7100)])
    assert (genome.cre - other.cre).rows().tolist() == [1, 2, 3, 4]
    assert (genome.cre & other.cre).rows().tolist() == [0]
    union = genome.cre.either(other.cre).to_pandas()
    assert sorted(union.start.tolist()) == [100, 1000, 2000, 5000, 7000, 9000]
    hg38 = gb.Genome("lifted", assembly="hg38")
    hg38["cre"] = other.data("cre")
    with pytest.raises(ValueError, match="different assemblies"):
        genome.cre - hg38.cre
    # the verbs both and minus are gone: & is having, - is lacking
    assert not hasattr(a, "both") and not hasattr(a, "minus")


def test_collect_lists_every_route_with_keys_and_edge_columns(genome):
    chain = (genome.snps.where("p < 5e-8") @ genome.cre.where("h3k27ac > 10") @ genome.loops @ genome.promoters
             @ genome.genes.where("tpm > 1"))
    t = chain.collect()
    assert list(t.columns) == ["snps", "cre", "loops.score", "loops.n", "loops.d", "promoters", "genes", "genes.name"]
    assert t[["snps", "cre", "promoters", "genes.name", "loops.score"]].values.tolist() == [[0, 0, 0, "A", 6.0]]
    full = (genome.snps @ genome.cre @ genome.loops @ genome.promoters @ genome.genes).collect()
    assert len(full) == 5                                                         # rs1, rs2 x {p0, p1}; rs3 x p1
    # the spellings that are gone
    assert not hasattr(chain, "paths") and not hasattr(chain, "to")
    with pytest.raises(AttributeError, match="no attribute or block 'path'"):
        genome.path


def test_collect_names_blocks_and_chooses_columns(genome):
    chain = genome.snps @ genome.cre @ genome.loops @ genome.promoters @ genome.genes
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
    # blocks next to each other keep the edge columns of the join between them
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
    assert t["snps.id"].tolist() == genome.data("snps")["id"][t["snps"]].tolist()
    mixed = chain.collect("snps", genes=["tpm"])
    assert list(mixed.columns) == ["snps", "genes", "genes.tpm"] and len(mixed) == len(ends)
    assert list(chain.collect(genes=[]).columns) == ["genes"]
    # a computed column is a column of its block
    n = (genome.genes @ genome.promoters).count() @ genome.promoters
    assert list(n.collect().columns) == ["genes", "genes.name", "genes.count", "promoters"]
    assert list(n.collect(genes="count").columns) == ["genes", "genes.count"]
    # a block walked twice
    twice = (genome.cre @ genome.loops @ genome.cre).collect("cre", cre_2=["start"])
    assert list(twice.columns) == ["cre", "loops.score", "loops.n", "loops.d", "cre_2", "cre_2.start"]
    with pytest.raises(ValueError, match="not a block of the route"):
        chain.collect("loops")
    with pytest.raises(ValueError, match="more than once"):
        chain.collect("snps", snps="id")
    with pytest.raises(ValueError, match="has no column 'nope'"):
        chain.collect(snps="nope")


def test_relation_on_a_shared_column(genome):
    genome["assoc"] = {"id": np.array(["rs1", "rs1", "rs3", "rs9"], object), "study": np.array([1, 2, 3, 4])}
    genome.relate("assoc", "snps", by="id")
    assert (genome.snps @ genome.assoc).count().to_pandas()["count"].tolist() == [2, 0, 1, 0]
    assert (genome.assoc - genome.snps).to_pandas().study.tolist() == [4]
    with pytest.raises(TypeError, match="unexpected keyword argument 'on'"):
        genome.relate("assoc", "snps", on="id")                                  # on= is by= now
    with pytest.raises(ValueError, match="exactly one"):
        genome.relate("genes", "cre", rows="tss2")
    bad = gb.Genome("bad")
    bad["a"], bad["b"] = genome.data("cre"), {"ptr": np.array([0, 9])}
    with pytest.raises(ValueError, match="int rows of 'a'"):
        bad.relate("b", "a", rows="ptr")


def test_a_wrong_name_raises_on_its_own_line_and_frames_are_blocks(genome):
    genome["calls"] = pd.DataFrame({"site": [0, 0, 3], "alt": ["T", "A", "G"]})
    genome.relate("calls", "snps", rows="site")
    with pytest.raises(ValueError, match="no column 'no_such_column'"):
        genome["snps"].where("no_such_column > 1")
    with pytest.raises(ValueError, match="no column 'no_such_column'"):
        genome["snps"].where(no_such_column=1)
    with pytest.raises(KeyError, match="no block 'nope'"):
        genome["nope"]
    with pytest.raises(AttributeError, match="no attribute or block 'nope'"):
        genome.snps @ genome.nope
    with pytest.raises(TypeError, match="take a block, not its name: genome.nope"):
        genome.cre @ "nope"
    with pytest.raises(ValueError, match="has no column 'nope'"):
        (genome.cre @ genome.loops @ genome.cre).where("loops.nope > 1")
    with pytest.raises(ValueError, match="has no column 'nope'"):
        (genome.genes @ genome.promoters).sum("nope")
    with pytest.raises(ValueError, match="has no column 'nope'"):
        genome.cre.top(2, "nope")
    with pytest.raises(SyntaxError):
        genome.cre.where("start >")
    assert (genome.snps @ genome.calls).count().to_pandas()["count"].tolist() == [2, 0, 0, 1]


def test_a_chain_is_a_value(genome):
    old = genome.cre.where("h3k27ac > 10")
    hop = old @ genome.snps
    agg = (genome.genes @ genome.promoters @ genome.loops @ genome.cre).sum("h3k27ac")
    edge = (genome.cre @ genome.loops @ genome.cre).where("loops.score >= 5")
    seen = (old.rows().tolist(), hop.rows().tolist(), agg.to_pandas()["h3k27ac"].tolist(),
            edge.rows().tolist(), edge.collect()[["cre", "cre_2"]].values.tolist())
    assert len(old) == 3 and repr(old).splitlines()[1] == "3 rows of cre"       # looked at, as in the report
    # the genome changes under them: a block column and an edge column are replaced
    genome.column("cre", "h3k27ac", np.zeros(5), overwrite=True)
    genome.column(("cre", "cre", "loops"), "score", np.zeros(len(genome.edges("cre", "cre", "loops"))), overwrite=True)
    assert (old.rows().tolist(), hop.rows().tolist(), agg.to_pandas()["h3k27ac"].tolist(),
            edge.rows().tolist(), edge.collect()[["cre", "cre_2"]].values.tolist()) == seen
    assert len(old) == 3 and old.rows("cre").tolist() == seen[0]
    # a chain written now sees the genome as it is now
    assert len(genome.cre.where("h3k27ac > 10")) == 0 and len(genome.cre.where("h3k27ac == 0")) == 5
    assert len((genome.cre @ genome.loops @ genome.cre).where("loops.score >= 5")) == 0
    assert (genome.genes @ genome.promoters @ genome.loops @ genome.cre).sum("h3k27ac").to_pandas()["h3k27ac"].tolist() == [0, 0, 0]
    # a step added to an old chain is worked out when it is written, on the old chain's rows
    assert old.where("h3k27ac == 0").rows().tolist() == seen[0]
    # the values a table shows are the genome's own, read when the table is made
    assert old.to_pandas()["h3k27ac"].tolist() == [0, 0, 0]


def test_replacing_a_column_is_explicit(genome, bw_path):
    strong = genome.cre.where("h3k27ac > 10")
    n = len(genome.edges("cre", "cre", "loops"))
    # a column added through the genome, a column of the table, a coordinate, a records column
    for block, name, size in (("cre", "h3k27ac", 5), ("snps", "p", 4), ("cre", "start", 5), ("genes", "tpm", 3),
                              ("loops", "score", 5)):
        with pytest.raises(ValueError, match=rf"column '{name}' of block '{block}' exists; pass overwrite=True "
                                             rf"to replace it\. Chains written before keep their rows"):
            genome.column(block, name, np.zeros(size))
    # an edge column: one the relation came with, and one added
    genome.column(("cre", "cre", "loops"), "w", np.ones(n))
    for name in ("score", "d", "w"):
        with pytest.raises(ValueError, match=rf"column '{name}' of the relation 'loops' of 'cre' and 'cre' exists; "
                                             rf"pass overwrite=True"):
            genome.column(("cre", "cre", "loops"), name, np.zeros(n))
    # a refused call changes nothing
    assert genome.cre.to_pandas()["h3k27ac"].tolist() == [12.0, 3.0, 20.0, 15.0, 1.0]
    assert genome.edges("cre", "cre", "loops")["w"].tolist() == [1.0] * n and len(strong) == 3
    # a new name needs no flag, and the same name on another block or another relation is new
    genome.column("cre", "tpm", np.arange(5.0)).column("promoters", "h3k27ac", np.zeros(3))
    genome.column(("cre", "promoters", "loops"), "w", np.zeros(len(genome.edges("cre", "promoters", "loops"))))
    genome.column(("cre", "promoters"), "w", np.zeros(len(genome.edges("cre", "promoters"))))  # their own: overlap
    assert genome.edges("cre", "cre", "loops")["w"].tolist() == [1.0] * n
    # overwrite=True replaces: an old chain keeps its rows and shows the new values
    assert genome.column("cre", "h3k27ac", np.zeros(5), overwrite=True) is genome
    genome.column(("cre", "cre", "loops"), "w", np.full(n, 7.0), overwrite=True)
    assert strong.rows().tolist() == [0, 2, 3] and strong.to_pandas()["h3k27ac"].tolist() == [0, 0, 0]
    assert len(genome.cre.where("h3k27ac > 10")) == 0 and genome.edges("cre", "cre", "loops")["w"].tolist() == [7.0] * n
    # measure follows the same rule, and refuses before it opens a file
    genome["signal"] = str(bw_path)
    genome.measure("cre", "signal", name="ac")
    first = genome.cre.to_pandas()["ac"].to_numpy()
    with pytest.raises(ValueError, match="column 'ac' of block 'cre' exists; pass overwrite=True"):
        genome.measure("cre", "signal", stat="max", name="ac")
    with pytest.raises(ValueError, match="column 'h3k27ac' of block 'cre' exists"):
        genome.measure("cre", "signal", name="h3k27ac")
    np.testing.assert_array_equal(genome.cre.to_pandas()["ac"].to_numpy(), first)
    genome.measure("cre", "signal", stat="max", name="top")
    genome.measure("promoters", "signal", name="ac_promoters")
    genome.measure("cre", "signal", stat="max", overwrite=True, name="ac")
    np.testing.assert_array_equal(genome.cre.to_pandas()["ac"].to_numpy(), genome.cre.to_pandas()["top"].to_numpy())
    genome["gone"] = str(bw_path) + ".missing.bw"
    genome.column("cre", "gone", np.zeros(5))
    with pytest.raises(ValueError, match="column 'gone' of block 'cre' exists"):
        genome.measure("cre", "gone", name="gone")


def test_the_table_of_a_block_keeps_its_columns(genome):
    import copy, pickle
    snps, loops, genes = genome.data("snps"), genome.data("loops"), genome.data("genes")
    lead = genome.snps.where("p < 1e-8")
    says = r"column 'p' belongs to block 'snps' of genome 'toy': .* genome\.column\('snps', 'p', values, overwrite=True\)"
    for change in (lambda: snps.__setitem__("p", np.ones(4)), lambda: snps.cols.__setitem__("p", np.ones(4)),
                   lambda: setattr(snps.cols, "p", np.ones(4)), lambda: snps.cols.update(p=np.ones(4), q=np.ones(4)),
                   lambda: snps.cols.__delitem__("p"), lambda: snps.cols.pop("p"), lambda: snps.cols.popitem()):
        with pytest.raises(ValueError, match=says):
            change()
    with pytest.raises(ValueError, match="columns 'id', 'p' belong to block 'snps'"):
        snps.cols.clear()
    with pytest.raises(ValueError, match="these columns belong to block 'snps' of genome 'toy'"):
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
    # a new column is added as before, the genome sees it, and from then on it is kept too
    snps["maf"] = np.array([0.1, 0.2, 0.3, 0.4])
    assert genome.snps.where("maf > 0.25").rows().tolist() == [2, 3]
    with pytest.raises(ValueError, match="column 'maf' belongs to block 'snps'"):
        snps["maf"] = np.zeros(4)
    # the genome is where a column is replaced
    genome.column("snps", "p", np.ones(4), overwrite=True)
    assert lead.rows().tolist() == [0, 2, 3] and len(genome.snps.where("p < 1e-8")) == 0
    # a copy is free of the genome, and so is a table that only stood in a chain
    other = snps.copy()
    other["p"] = np.zeros(4)
    loose = gb.Loci.from_records([("chr1", 150, 160)])
    loose["w"] = np.array([1.0])
    assert len(genome.cre & loose) == 1
    loose["w"] = np.array([2.0])
    # a copied genome holds its own tables, and a table read back alone is free
    twin = copy.deepcopy(genome)
    assert twin.data("snps") is not snps
    with pytest.raises(ValueError, match="column 'id' belongs to block 'snps'"):
        twin.data("snps")["id"] = np.zeros(4)
    pickle.loads(pickle.dumps(snps))["p"] = np.zeros(4)


def test_measure_turns_signal_into_a_column(genome, bw_path):
    genome["signal"] = str(bw_path)
    assert genome.blocks["signal"] == "handle"
    genome.measure("cre", "signal", stat="mean", name="track")
    from genomeblocks.backends.bigwig import open_bigwig
    h = open_bigwig(str(bw_path))
    L = genome.data("cre")
    want = [h.stats_array(c, s, e, n_bins=1, stat="mean", missing=np.nan)[0]
            for c, s, e in zip(L.chroms, L.starts, L.ends)]
    np.testing.assert_array_equal(genome["cre"].to_pandas().track.to_numpy(), np.asarray(want))
    with pytest.raises(TypeError, match="no rows"):
        len(genome["signal"])


def test_measure_runs_the_naming_check_against_the_bigwig(bw_path):
    c = gb.Genome("t")                                                            # signal.bw has chr1 only
    c["cre"] = gb.Loci.from_records([("chr1", 100, 200), ("chr2", 100, 200), ("chr2", 300, 400)])
    c["ens"] = gb.Loci.from_records([("1", 100, 200)])
    c["signal"] = str(bw_path)
    with pytest.warns(UserWarning, match=r"2 rows of 'cre' lie on chromosomes .* lacks \(chr2\): they get NaN"):
        c.measure("cre", "signal", name="ac")
    v = c.cre.to_pandas()["ac"].to_numpy()
    assert v[0] > 0 and np.isnan(v[1:]).all()
    with pytest.raises(ValueError, match="another naming style.*rename_chroms"):
        c.measure("ens", "signal")


def _stats(path, c, s, e, n_bins=1, stat="mean"):
    from genomeblocks.backends.bigwig import open_bigwig
    h = open_bigwig(path)
    try:
        return h.stats_array(c, s, e, n_bins=n_bins, stat=stat, missing=np.nan)
    finally:
        h.close()


def test_measure_reads_in_processes_and_gives_the_same_bits(bw2_path):
    tiles = [("chr1", s, s + 500) for s in range(0, 20_000, 500)] + [("chr2", s, s + 500) for s in range(0, 8_000, 500)]
    c = gb.Genome("t")
    c["bins"] = gb.Loci.from_records(tiles + [("chr1", 130, 980), ("chr2", 7_990, 8_000)])
    c["sig"] = bw2_path
    L = c.data("bins")
    for stat in ("mean", "max", "std", "coverage"):
        want = [_stats(bw2_path, *x, stat=stat)[0] for x in zip(L.chroms, L.starts, L.ends)]
        c.measure("bins", "sig", stat=stat, name=f"{stat}1")
        c.measure("bins", "sig", stat=stat, name=f"{stat}3", workers=3)
        np.testing.assert_array_equal(c.bins.to_pandas()[f"{stat}1"], want)
        np.testing.assert_array_equal(c.bins.to_pandas()[f"{stat}3"], want)


def test_measure_over_a_window_around_the_midpoint(bw_path):
    c = gb.Genome("t")                                                            # two rows share a midpoint
    c["cre"] = gb.Loci.from_records([("chr1", 900, 1100), ("chr1", 950, 1050), ("chr1", 0, 100)])
    c["signal"] = bw_path
    c.measure("cre", "signal", r=200, stat="sum", name="ac")
    want = [_stats(bw_path, "chr1", 800, 1200, stat="sum")[0]] * 2 + [_stats(bw_path, "chr1", -150, 250, stat="sum")[0]]
    np.testing.assert_array_equal(c.cre.to_pandas()["ac"], want)
    with pytest.raises(ValueError, match="r= is a positive number of bases"):
        c.measure("cre", "signal", r=0, name="w")


def test_a_profile_is_bins_of_each_row_read_5_to_3(bw_path):
    c = gb.Genome("t")
    c["cre"] = gb.Loci.from_records([("chr1", 900, 1100, "+"), ("chr1", 900, 1100, "-"), ("chr1", 5000, 5300, ".")])
    c["signal"] = bw_path
    p = c.profile("cre", "signal", bins=4)
    plus, minus = _stats(bw_path, "chr1", 900, 1100, 4), _stats(bw_path, "chr1", 5000, 5300, 4)
    np.testing.assert_array_equal(p, [plus, plus[::-1], minus])
    w = c.profile("cre", "signal", bins=8, r=1000, workers=2)
    np.testing.assert_array_equal(w[1], _stats(bw_path, "chr1", 0, 2000, 8)[::-1])
    c.measure("cre", "signal", name="ac")
    np.testing.assert_array_equal(c.profile("cre", "signal", bins=1)[:, 0], c.cre.to_pandas()["ac"])
    assert c.cre.columns == ["row", "chrom", "start", "end", "strand", "ac"]       # a profile is not kept


def test_measure_returns_the_values_and_keeps_them_under_a_name(genome, bw_path):
    genome["signal"] = str(bw_path)
    columns, measured = genome.cre.columns, genome.measured
    v = genome.measure(genome.cre, genome.signal, r=500)
    assert v.shape == (5,) and v.flags.writeable                                  # an array, nothing kept
    assert genome.cre.columns == columns and genome.measured.equals(measured) and "ac" not in genome
    with pytest.raises(TypeError, match=r"overwrite=True\) replaces a kept measurement; give its name="):
        genome.measure("cre", "signal", overwrite=True)
    kept = genome.measure(genome.cre, genome.signal(r=500), name="ac")            # the name keeps it
    np.testing.assert_array_equal(kept, v)
    np.testing.assert_array_equal(genome.cre.column("ac"), v)
    assert "ac" in genome and "ac" not in genome.blocks
    np.testing.assert_array_equal(genome.ac.column("ac"), v)                     # genome.ac is genome.cre.ac
    for a, b in ((genome.ac, genome.cre.ac), (genome["ac"], genome.cre.ac)):
        np.testing.assert_array_equal((genome.promoters @ genome.loops @ a).sum().column("cre_ac"),
                                      (genome.promoters @ genome.loops @ b).sum().column("cre_ac"))
    assert len(genome.cre.where("ac > 0")) == int((v > 0).sum())
    genome.column("cre", "copy", genome.measure("cre", "signal", stat="max"))      # what column() takes
    np.testing.assert_array_equal(genome.cre.column("copy"), genome.measure("cre", "signal", stat="max"))
    with pytest.raises(ValueError, match="name 'ac' is kept on cre; a name of the genome is kept once"):
        genome.measure("promoters", "signal", name="ac", overwrite=True)           # another target


def test_a_chain_of_some_rows_reads_those_rows(genome, bw_path):
    genome["signal"] = str(bw_path)
    every, bins = genome.measure("cre", "signal", r=500), genome.profile(genome.cre, genome.signal, bins=3)
    for some in (genome.cre.where("h3k27ac > 10"), genome.cre & genome.snps):
        np.testing.assert_array_equal(genome.measure(some, genome.signal(r=500)), every[some.rows()])
    some = genome.cre.where("h3k27ac > 10")
    np.testing.assert_array_equal(genome.profile(some, "signal", bins=3), bins[some.rows()])
    for ask in (lambda: genome.measure(some, "signal", name="strong"), lambda: genome.profile(some, "signal", bins=3,
                                                                                             name="strong")):
        with pytest.raises(ValueError, match="the chain holds some rows of its block.* or leave name= out"):
            ask()


def test_measured_and_the_printed_genome_say_how_each_column_was_made(genome, bw_path, bw2_path):
    empty = gb.Genome("empty").measured
    assert empty.empty and list(empty.columns) == ["on", "column", "handle", "kind", "stat", "r", "missing", "files",
                                                   "bins", "resolution", "balance", "share", "flank", "min_distance",
                                                   "says"]
    genome["signal"] = str(bw_path)
    genome["two"] = [str(bw_path), str(bw2_path)]
    genome.measure("cre", "signal", name="ac")
    genome.measure("cre", "two", r=500, missing=0, name="wide")
    m = genome.measured.set_index("column")
    assert m.loc["h3k27ac", "kind"] == m.loc["h3k27ac", "says"] == "set by hand"     # the fixture's column
    assert m.loc["ac", ["on", "handle", "kind", "stat", "files", "bins"]].tolist() == ["cre", "signal", "signal",
                                                                                    "mean", 1, 1]
    assert np.isnan(m.loc["ac", "r"]) and np.isnan(m.loc["ac", "missing"])           # the whole row, NaN: defaults
    assert m.loc["ac", "says"] == "mean of signal (1 file) over each row"
    assert m.loc["wide", "says"] == "mean of two (2 files, averaged), 500 bases each side of the midpoint, 0 where a " \
                                    "file has no data"
    assert "    ac  mean of signal (1 file) over each row" in repr(genome).splitlines()
    genome.measure("cre", "signal", stat="max", overwrite=True, name="ac")         # replaced, in its place
    m = genome.measured
    assert m["column"].tolist() == ["h3k27ac", "ac", "wide"] and m["stat"].tolist()[1] == "max"
    assert "mean of signal" not in repr(genome) and "max of signal (1 file) over each row" in repr(genome)


def test_a_signal_handle_states_its_rule_and_the_call_wins(bw_path):
    c = gb.Genome("t")
    c["cre"] = gb.Loci.from_records([("chr1", 900, 1100), ("chr1", 5000, 5300), ("chr1", 0, 100)])
    c["plain"] = bw_path
    c.add("ruled", gb.Signal.read(bw_path, stat="max", r=200))
    np.testing.assert_array_equal(c.measure("cre", "ruled"), c.measure("cre", "plain", stat="max", r=200))
    np.testing.assert_array_equal(c.measure("cre", "ruled", stat="sum"), c.measure("cre", "plain", stat="sum", r=200))
    assert not np.array_equal(c.measure("cre", "ruled"), c.measure("cre", "plain"))   # the default: mean, whole row
    np.testing.assert_array_equal(c.profile("cre", "ruled", bins=3), c.profile("cre", "plain", bins=3, stat="max", r=200))
    np.testing.assert_array_equal(c.measure("cre", c.plain(stat="max", r=200)), c.measure("cre", "ruled"))
    assert c.plain.rule == {} and c.ruled.rule == {"stat": "max", "r": 200}         # the call changes no block
    c.measure("cre", "ruled", name="top")
    row = c.measured.iloc[0]
    assert (row.stat, row.r, row.files) == ("max", 200, 1)
    assert "  ruled          handle     signal, 1 file(s), stat max, r 200" in repr(c).splitlines()
    np.testing.assert_array_equal(c.measure("cre", gb.Signal.read(bw_path, stat="max", r=200)), c.cre.column("top"))
    c.measure("cre", gb.Signal.read(bw_path), name="given")
    assert c.measured.iloc[-1].handle == "signal.bw"
    with pytest.raises(ValueError, match="unknown stat 'median'"):
        gb.Signal.read(bw_path, stat="median")
    with pytest.raises(ValueError, match=r"gb.Signal.read takes one bigWig path .* gb.Contacts.read\(path\)"):
        gb.Signal.read("x.mcool")
    with pytest.raises(TypeError, match=r"made with gb.Signal.read"):
        gb.Signal(bw_path)
    import pickle
    assert pickle.loads(pickle.dumps(gb.Signal.read(bw_path, r=200))) == gb.Signal.read(bw_path, r=200)
    assert pickle.loads(pickle.dumps(c.ruled)) == c.ruled


def test_a_kept_profile_is_read_with_column_and_left_out_of_tables(bw_path):
    import pickle
    c = gb.Genome("t")
    c["cre"] = gb.Loci.from_records([("chr1", 900, 1100, "+"), ("chr1", 900, 1100, "-"), ("chr1", 5000, 5300, ".")])
    c["signal"] = bw_path
    p = c.profile(c.cre, c.signal(r=500), bins=4, name="trace")
    np.testing.assert_array_equal(c.cre.column("trace"), p)
    np.testing.assert_array_equal(c.trace, c.cre.column("trace"))
    assert not c.trace.flags.writeable and c.trace.shape == (3, 4)
    np.testing.assert_array_equal(c.cre.where(strand="-").column("trace"), p[[1]])
    assert "trace" not in c.cre.to_pandas().columns and "trace" not in c.cre.columns
    row = c.measured.iloc[0]
    assert (row.bins, row.r, row.stat) == (4, 500, "mean")
    assert "    trace  4 bins of mean of signal (1 file), 500 bases each side of the midpoint, - rows read 5' to 3'" \
        in repr(c).splitlines()
    c["peaks"] = gb.Loci.from_records([("chr1", 950, 1000)])
    for ask in (lambda: c.cre.where("trace > 1"), lambda: c.cre.top(1, "trace"), lambda: c.cre.trace,
                lambda: (c.peaks @ c.cre).sum("trace")):
        with pytest.raises(TypeError, match=r"column 'trace' of block 'cre' is a profile of 4 bins.*column\('trace'\)"):
            ask()
    with pytest.raises(ValueError, match="column 'trace' of block 'cre' exists"):
        c.profile("cre", "signal", bins=2, name="trace")
    with pytest.raises(ValueError, match=r"one value per row \(3\), got shape \(3, 4\)"):
        c.column("cre", "by_hand", p)                                             # a column set by hand stays 1-D
    back = pickle.loads(pickle.dumps(c))
    np.testing.assert_array_equal(back.trace, p)
    assert back.measured.equals(c.measured)


def test_a_minus_strand_profile_is_the_mirror_image_about_the_base(bw_path):
    """A 1-base row on each strand at base 49, the last base of the record [0, 50): with r=3 the
    `+` row reads bases 46..51 left to right, the `-` row bases 52..47 right to left, its mirror
    image about base 49 (it read 51..46, one base off)."""
    c = gb.Genome("t")
    c["tss"] = gb.Loci.from_records([("chr1", 49, 50, "+"), ("chr1", 49, 50, "-")])
    c["signal"] = bw_path
    p = c.profile("tss", "signal", bins=6, r=3)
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
    c = gb.Genome("t")
    c["rows"] = gb.Loci.from_records([("chr1", s, e, x) for s, e, x in rows])
    c["signal"] = path
    empty = 0
    for r in (None, 6, 7):
        for bins in (1, 3, 4, 5, 7):
            for stat in ("mean", "coverage"):
                p = c.profile("rows", "signal", bins=bins, r=r, stat=stat)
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
    c = gb.Genome("t")                                          # odd start + end on the - strand
    c["cre"] = gb.Loci.from_records([("chr1", 49, 50, "-"), ("chr1", 900, 1101, "-"), ("chr1", 900, 1101, "+")])
    c["signal"] = bw_path
    c.measure("cre", "signal", r=30, stat="sum", name="ac")
    want = [_stats(bw_path, "chr1", c0 - 30, c0 + 30, stat="sum")[0] for c0 in (49, 1000, 1000)]
    np.testing.assert_array_equal(c.cre.column("ac"), want)


def test_the_warning_of_a_lacking_chromosome_points_at_the_call(bw_path):
    c = gb.Genome("t")
    c["cre"] = gb.Loci.from_records([("chr1", 100, 200), ("chr2", 100, 200)])
    c["signal"] = bw_path
    c.add("hits", gb.Block(pd.DataFrame({"motif": ["AR", "FOXA1"]}), at="cre", rows=np.array([0, 1])))
    for call in (lambda: c.measure("cre", "signal"), lambda: c.profile("cre", "signal", bins=2),
                 lambda: c.measure("hits", "signal")):
        with pytest.warns(UserWarning, match="lie on chromosomes") as got:
            call()
        assert [w.filename for w in got if "lie on chromosomes" in str(w.message)] == [__file__]


def test_missing_says_whether_a_file_without_data_counts(bw_path, bw2_path):
    c = gb.Genome("t")                                                            # signal.bw: no data on chr2
    c["cre"] = gb.Loci.from_records([("chr1", 0, 50), ("chr1", 60, 90), ("chr2", 0, 20)])
    c["two"] = [bw_path, bw2_path]
    a, b = _stats(bw_path, "chr1", 0, 50)[0], _stats(bw2_path, "chr1", 0, 50)[0]
    c.measure("cre", "two", verbose=False, name="mean")
    c.measure("cre", "two", name="zero", missing=0, verbose=False)
    t = c.cre.to_pandas()
    np.testing.assert_array_equal(t["mean"], [np.nanmean([a, b]), np.nan, 2.0])    # without data: left out
    np.testing.assert_array_equal(t["zero"], [np.mean([a, b]), 0.0, 1.0])          # without data: 0


def test_verbose_false_leaves_the_warning_out(bw_path):
    c = gb.Genome("t")
    c["cre"] = gb.Loci.from_records([("chr1", 100, 200), ("chr2", 100, 200)])
    c["signal"] = bw_path
    with pytest.warns(UserWarning, match="1 rows of 'cre' lie on chromosomes .* lacks"):
        c.measure("cre", "signal")
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        c.measure("cre", "signal", name="quiet", verbose=False)
        c.profile("cre", "signal", bins=2, verbose=False)


def test_a_path_is_read_and_a_table_of_columns_is_records(genome):
    # a path is read by the reader its extension names, so a missing file raises when it is added
    for path in ("peaks.bed", "loops.bedpe", "genes.gtf", "table.tsv"):
        with pytest.raises(FileNotFoundError):
            genome["x"] = path
    assert "x" not in genome
    table = pd.DataFrame({"chrom": ["chr1"], "start": [150], "end": [160]})
    genome["frame"] = table                                                      # a table of columns: records
    assert genome.blocks["frame"] == "table"
    with pytest.raises(TypeError, match="'frame' is a table; a table with chrom, start and end.*Loci.from_frame"):
        genome.relate("frame", "cre", by="overlap")
    genome["sites"] = gb.Loci.from_frame(table)
    assert (genome.sites @ genome.cre).rows().tolist() == [0]                    # no declaration: overlap


def test_a_block_on_another_named_assembly_is_refused():
    hg38 = gb.Assembly(["chr1"], name="hg38")
    c = gb.Genome("t", assembly="hg19")
    with pytest.raises(ValueError, match="block 'cre' is on assembly 'hg38'; genome 't' is on 'hg19'"):
        c["cre"] = gb.Loci.from_records([("chr1", 1, 5)], assembly=hg38)
    c["cre"] = gb.Loci.from_records([("chr1", 1, 5)])                            # an unnamed Assembly is taken
    gb.Genome("u", assembly="hg38")["cre"] = gb.Loci.from_records([("chr1", 1, 5)], assembly=hg38)
    gb.Genome("v")["cre"] = gb.Loci.from_records([("chr1", 1, 5)], assembly=hg38)  # an unlabelled genome takes any


def test_a_column_comes_back_as_an_array_and_a_chain_as_a_mask(genome):
    assert genome.cre.column("h3k27ac").tolist() == [12.0, 3.0, 20.0, 15.0, 1.0]     # a column added through the genome
    top = genome.cre.top(2, "h3k27ac")
    assert top.rows().tolist() == [2, 3] and top.column("h3k27ac").tolist() == [20.0, 15.0]   # in the order of rows()
    assert genome.cre.column("start").tolist() == [100, 1000, 2000, 5000, 9000]
    counts = (genome.cre @ genome.snps).count()
    assert counts.column("count").tolist() == [2, 0, 1, 0, 0]                          # one per row of cre
    assert counts.where("count > 0").column("start").tolist() == [100, 2000]
    hit = genome.cre & genome.snps
    assert hit.mask().tolist() == [True, False, True, False, False]
    j = genome.snps @ genome.cre
    assert j.mask(at="snps").tolist() == [True, True, True, False] and j.column("p", at="snps").tolist() == [1e-9, 1e-3, 1e-12]
    m = hit.mask()
    m[:] = False                                                                    # a new array each time
    assert hit.mask().sum() == 2
    with pytest.raises(ValueError, match="block 'cre' has no column 'nope'"):
        genome.cre.column("nope")
    frame = genome.data("genes").to_pandas()
    assert list(frame.columns) == ["gene_id", "name", "tss", "tpm"] and frame["tpm"].tolist() == [10.0, 0.5, 3.0]


def test_chain_is_exported():
    assert gb.Chain is type(gb.Genome("t").add("a", {"x": np.arange(2)})["a"])


def test_set_operators_are_the_set_verbs(genome):
    a, b = genome.cre.where("h3k27ac > 10"), genome.cre & genome.snps        # rows 0 2 3 and rows 0 2
    c = genome.cre.where("start >= 2000")                                    # rows 2 3 4
    assert (a & c).rows().tolist() == a.having(c).rows().tolist() == [2, 3]
    assert (a | c).rows().tolist() == a.either(c).rows().tolist() == [0, 2, 3, 4]
    assert (a - b).rows().tolist() == a.lacking(b).rows().tolist() == [3]
    assert (a ^ c).rows().tolist() == [0, 4]
    assert ((a | c) - b).rows().tolist() == [3, 4]
    # two blocks of one genome are compared by overlap, with no relation declared
    assert (genome.promoters & genome.snps).rows().tolist() == []
    assert (genome.cre & genome.promoters).rows().tolist() == [1, 3]
    assert (genome.cre - genome.promoters).rows().tolist() == [0, 2, 4]
    for op in (lambda: a & "cre", lambda: a | 3, lambda: a - None, lambda: a ^ [1]):
        with pytest.raises(TypeError, match="take a block"):
            op()


def test_a_chain_is_its_table(genome):
    import polars as pl
    import pyarrow as pa
    q = genome.cre.where("h3k27ac > 10")
    frame = q.to_pandas()
    assert frame["row"].tolist() == [0, 2, 3] and q.collect()["cre"].tolist() == [0, 2, 3]
    assert len(q) == 3 and q.shape == (3, 6) and q.columns == list(frame.columns)
    assert q.head(2).equals(frame.head(2)) and q.tail(1).equals(frame.tail(1))
    assert q.to_polars().to_pandas().equals(frame) and pl.DataFrame(q).shape == (3, 6)
    assert pa.table(q).num_rows == 3 and q.to_arrow().column_names == q.columns
    assert np.asarray(q).shape == (3, 6)
    assert not genome.cre.where("h3k27ac > 100") and len(genome.cre.where("h3k27ac > 100")) == 0
    with pytest.raises(TypeError, match="not iterable"):
        iter(q)
    # an aggregate and a join are tables too; to_pandas reads any block of the route
    n = (genome.genes @ genome.promoters @ genome.cre).count()
    assert n.columns[-1] == "count" and n.to_pandas()["count"].tolist() == [1, 1, 0]
    route = genome.snps @ genome.cre
    assert route.to_pandas(at="snps")["id"].tolist() == ["rs1", "rs2", "rs3"]
    assert len(route) == 3 and route.rows().tolist() == [0, 2]                  # three pairs, two regions


def test_printing_a_chain_shows_its_plan_and_its_rows(genome):
    q = genome.cre.where("h3k27ac > 10")
    text = repr(q)
    assert text.splitlines()[0] == "Chain(toy: cre [h3k27ac > 10])"
    assert text.splitlines()[1] == "3 rows of cre" and len(text.splitlines()) == 6
    assert "h3k27ac" in text.splitlines()[2] and text.splitlines()[-1].split()[:4] == ["3", "chr1", "5000", "5100"]
    assert repr(genome.cre.where("h3k27ac > 100")).splitlines()[1:] == ["0 rows of cre"]
    assert "3 rows · cre" in q._repr_html_() and "h3k27ac &gt; 10" in q._repr_html_()
    # a join prints its pairs
    j = genome.cre @ genome.loops @ genome.promoters
    assert repr(j).splitlines()[:2] == ["Chain(toy: cre @ loops @ promoters)", "4 pairs of cre and promoters"]
    assert "4 pairs · cre and promoters" in j._repr_html_()
    # a long table shows its first and its last rows
    big = gb.Genome("big")
    big["x"] = gb.Loci.from_records([("chr1", i, i + 1) for i in range(0, 300, 10)])
    lines = repr(big.x).splitlines()
    assert lines[1] == "30 rows of x" and lines[8] == "..." and len(lines) == 14
    assert lines[3].split()[0] == "0" and lines[-1].split()[0] == "29"


def test_the_pairs_block_named_in_the_expression_picks_the_relation(genome):
    # cre and promoters meet by overlap and through loops; a join names the pairs block to go through it
    by_loops = (genome.cre @ genome.loops @ genome.promoters).rows().tolist()
    by_overlap = (genome.cre @ genome.promoters).rows().tolist()
    assert by_loops == [0, 1, 2] and by_overlap == [0, 1]
    assert genome.cre.join(genome.loops, genome.promoters).rows().tolist() == by_loops
    assert ((genome.cre @ genome.loops) @ genome.promoters).rows().tolist() == by_loops  # @ reads left to right
    assert genome.cre.join(genome.promoters).rows().tolist() == by_overlap
    # the chain after the pairs block keeps its own rows: the join lands on them only
    p1 = genome.promoters.where("start == 5000")
    assert (genome.cre @ genome.loops @ p1).rows().tolist() == [1]
    assert (genome.cre @ genome.loops @ p1).rows("cre").tolist() == (genome.cre & p1 @ genome.loops).rows().tolist() == [0, 2]
    assert (genome.cre @ genome.loops @ genome.promoters).where("start == 5000").rows().tolist() == [1]
    # & and - read the same pairs block
    assert (genome.promoters - genome.cre @ genome.loops).rows().tolist() == []
    assert (genome.promoters & genome.cre @ genome.loops).rows().tolist() == by_loops
    assert (genome.promoters & genome.cre).rows().tolist() == by_overlap
    strong = genome.cre.where("h3k27ac > 10")                                        # c0, c2, c3
    assert (genome.promoters & strong @ genome.loops).rows().tolist() == \
        (genome.promoters @ genome.loops @ strong).rows("promoters").tolist() == [0, 1]
    # a filter on the pairs: the join is filtered on the columns of its loops
    kept = (genome.cre @ genome.loops @ genome.promoters).where("loops.score >= 6")  # c0-p0 only
    assert kept.rows().tolist() == [0] and kept.rows("cre").tolist() == [0]
    assert (kept & genome.promoters).rows().tolist() == [0]
    assert "@ loops[score >= 6] @" in repr(kept).splitlines()[0]
    # the spellings that are gone
    with pytest.raises(TypeError, match="take a block, not its name: genome.loops"):
        genome.cre @ "loops"
    with pytest.raises(TypeError, match="take a block of the genome, a chain or a Loci, not tuple"):
        genome.cre @ ("loops", "score >= 6")
    with pytest.raises(TypeError, match="not the string 'cre @ loops'"):
        genome.promoters & "cre @ loops"
    with pytest.raises(TypeError, match="no longer hop with >>"):
        genome.cre >> genome.promoters
    with pytest.raises(TypeError, match="no longer hop with >>"):
        genome.cre >> "promoters @ loops"
    with pytest.raises(TypeError, match="unexpected keyword argument 'via'"):
        genome.promoters.having(genome.cre, via="loops")
    with pytest.raises(TypeError, match="unexpected keyword argument 'where'"):
        genome.cre.lacking(genome.promoters, where="score >= 6")


def _fresh(genome):
    c = gb.Genome("again", assembly="hg19")
    for name in ("cre", "promoters", "snps", "loops"):
        c[name] = genome.data(name)
    c.add("genes", genome.data("genes"), key="name")
    c["assoc"] = {"id": np.array(["rs1", "rs1", "rs3", "rs9"], object), "study": np.array([1, 2, 3, 4])}
    return c


def test_relations_are_read_from_the_blocks_and_declared_by_keyword(genome):
    c = _fresh(genome)
    # a relation written as a string is gone
    with pytest.raises(ValueError, match="a relation is declared with two block names and by="):
        c.relate("snps & cre", "cre > promoters @ loops")
    # overlap and pairs blocks need no declaration: the same edges as the genome that declared them
    for a, b, via in (("snps", "cre", None), ("cre", "promoters", None), ("cre", "promoters", "loops"),
                      ("cre", "cre", "loops")):
        assert c.edges(a, b, via).equals(genome.edges(a, b, via))
    # a column and a column of row numbers are declared
    assert c.relate("genes", "promoters", rows="tss").relate("assoc", "snps", by="id") is c
    assert c.edges("genes", "promoters").equals(genome.edges("genes", "promoters"))
    assert (c.snps @ c.assoc).count().to_pandas()["count"].tolist() == [2, 0, 1, 0]           # by= : both hold id
    assert (c.genes["B"] @ c.promoters).rows().tolist() == [1]                                # rows= : genes holds tss
    # r= declares the window around the ends of a pairs block. With r = 10 the wide anchor
    # [950, 1300) (mid 1125) misses c1, so the second c0-c1 loop (4) is lost
    w = _fresh(genome).relate("cre", "cre", by="loops", r=10)
    e = w.edges("cre", "cre", "loops")
    assert {(i, j): (s, n) for i, j, s, n in zip(e["cre"], e["cre_2"], e["score"], e["n"])} == \
        {(0, 1): (2.0, 1), (0, 3): (5.0, 1), (2, 3): (1.0, 1)}
    assert (w.cre @ w.loops @ w.cre).sum("loops.score").to_pandas()["loops_score"].tolist() == [7.0, 2.0, 1.0, 6.0, 0.0]


def test_what_relate_refuses(genome):
    c = _fresh(genome)
    for (a, b), kw, match in (
            (("snps", "cre"), dict(r=100), "r= is the window around the ends of a pairs block"),
            (("cre", "promoters"), dict(by="genes"), r"'genes' is a table, not a pairs block"),
            (("genes", "promoters"), dict(by="nope"), "block 'genes' has no column 'nope'"),
            (("genes", "promoters"), dict(by="tss", rows="tss"), "give by= or rows=, not both"),
            (("cre", "cre"), dict(by="overlap"), "meets itself only through a pairs block"),
            (("snps", "cre"), dict(by=3), "by= is 'overlap', a pairs block, a column both blocks hold"),
            (("cre", "loops"), dict(r=0), "r= is the window around the ends of a pairs block")):
        with pytest.raises((ValueError, TypeError), match=match):
            c.relate(a, b, **kw)
    with pytest.raises(KeyError, match="no block 'nope'"):
        c.relate("snps", "nope", by="overlap")
    with pytest.raises(TypeError, match="takes two blocks of the genome"):
        c.relate(3, "cre")
    assert c.relations == []                                                     # a refused call declares nothing
    c.relate("genes", "promoters", rows="tss")
    with pytest.raises(ValueError, match="already related by 'tss'"):
        c.relate("genes", "promoters", rows="tss")
    assert c.relations == [("genes", "promoters", "tss")]
    for name in ("a@b", "a>b", "a~b", "a&b", "a|b", "a.b", "a`b", " a", "a\tb", "_a"):
        with pytest.raises(ValueError, match=r"without '\.' or any of @>~&\|`|starts with '_'"):
            c[name] = genome.data("cre")


def test_names_with_spaces_are_blocks_and_columns_quoted_in_expressions(bw_path):
    c = gb.Genome("spaces")
    c["open chromatin"] = gb.Loci.from_records([("chr1", 0, 100), ("chr1", 1000, 1100), ("chr1", 5000, 5100)])
    anchors = gb.Loci.from_records([("chr1", 0, 100), ("chr1", 1000, 1100), ("chr1", 5000, 5100)])
    c["HiChIP loops"] = gb.Pairs(anchors, [0, 0], [1, 2], {"score": np.array([2.0, 5.0])})
    c["H3K27ac ChIP"] = bw_path
    c.measure("open chromatin", "H3K27ac ChIP", name="H3K27ac signal")    # a name with a space
    cre, loops = c["open chromatin"], c["HiChIP loops"]
    v = cre.column("H3K27ac signal")
    np.testing.assert_array_equal(c["H3K27ac signal"].column("H3K27ac signal"), v)
    assert cre.where(f"`H3K27ac signal` > {v[1]}").rows().tolist() == np.flatnonzero(v > v[1]).tolist()
    j = cre @ loops @ cre
    assert j.where("`HiChIP loops`.score > 3").collect()["HiChIP loops.score"].tolist() == [5.0, 5.0]
    assert j.sum("HiChIP loops.score").column("HiChIP loops_score").tolist() == [7.0, 2.0, 5.0]
    s = j.sum("`open chromatin_2`.start * `HiChIP loops`.score", name="far")
    assert s.column("far").tolist() == [2.0 * 1000 + 5.0 * 5000, 2.0 * 0, 5.0 * 0]
    assert (cre @ c["HiChIP loops"].score @ cre).matrix().toarray()[0].tolist() == [0.0, 2.0, 5.0]
    c.column("open chromatin", "peak score", np.array([1.0, 2.0, 3.0]))
    assert cre.where("`peak score` >= 2").rows().tolist() == [1, 2]
    c["edges"] = c.data("open chromatin")                     # a name Genome uses is a block of c["edges"]
    assert c["edges"].rows().tolist() == [0, 1, 2] and callable(c.edges)


def test_a_string_in_an_expression_is_kept_as_it_is():
    c = gb.Genome("t")
    c["cre"] = gb.Loci.from_records([("chr1", 0, 100), ("chr1", 1000, 1100), ("chr1", 5000, 5100)])
    c["loops"] = gb.Pairs(c.data("cre"), [0, 0], [1, 2], {"score": np.array([1.0, 2.0])})
    c.column("cre", "lab", np.array(["`x`", "_gbq0_", "y"], object))
    c.column("cre", "peak score", np.array([1.0, 2.0, 3.0]))
    assert c.cre.where("lab == '`x`'").rows().tolist() == [0]
    assert c.cre.where('lab == "`x`"').rows().tolist() == [0]
    assert c.cre.where("lab == '_gbq0_'").rows().tolist() == [1]
    assert c.cre.where(r"`peak score` > 1 and lab != 'y\'s'").rows().tolist() == [1, 2]
    j = c.cre @ c.loops @ c.cre                                 # a filter on the pairs is written back
    assert j.where("loops.score > 1 and '`x`' != '_gbq0_'").collect()["cre_2"].tolist() == [2, 0]


def test_a_quoted_name_that_python_reads_otherwise():
    """Columns named class, None and nan: written in backticks they name the column, in a where()
    on the joined pairs and in sum()."""
    c = gb.Genome("t")
    c["cre"] = gb.Loci.from_records([("chr1", 0, 100), ("chr1", 1000, 1100), ("chr1", 5000, 5100)])
    c["loops"] = gb.Pairs(c.data("cre"), [0, 0], [1, 2], {"class": np.array([1, 2]), "None": np.array([3, 4]),
                                                          "nan": np.array([5.0, 6.0])})
    c.column("cre", "class", np.array([10.0, 20.0, 30.0]))
    j = c.cre @ c.loops @ c.cre
    assert j.where("loops.`class` == 2").collect()["cre_2"].tolist() == [2, 0]
    assert j.where("loops.`None` == 3").collect()["cre_2"].tolist() == [1, 0]
    assert j.where("loops.`nan` > 5").collect()["cre_2"].tolist() == [2, 0]
    assert c.cre.where("`class` > 10").rows().tolist() == [1, 2]
    assert j.sum("`class`").column("class").tolist() == [50.0, 10.0, 10.0]
    assert j.sum("loops.`class`").column("loops_class").tolist() == [3.0, 1.0, 2.0]
    assert j.sum("`class` * loops.`nan`", name="w").column("w").tolist() == [20 * 5.0 + 30 * 6.0, 50.0, 60.0]


def test_the_plan_line_states_the_whole_question(genome):
    def plan(q):
        return repr(q).splitlines()[0]
    a = genome.cre.where("h3k27ac > 10")
    assert plan((genome.genes @ genome.promoters @ genome.loops @ genome.cre).sum("loops.score").top(2)) == \
        "Chain(toy: genes + loops_score (genes @ promoters @ loops @ cre) [top 2])"
    assert plan(genome.cre - genome.promoters) == "Chain(toy: cre [- promoters])"
    assert plan(genome.cre & genome.snps.where("p < 1e-8")) == "Chain(toy: cre [& (snps [p < 1e-8])])"
    assert plan(a - (genome.cre & genome.snps)) == "Chain(toy: cre [h3k27ac > 10] [- (cre [& snps])])"
    assert plan(a & genome.promoters) == "Chain(toy: cre [h3k27ac > 10] [& promoters])"
    assert plan(a | genome.cre.where("start >= 2000")) == "Chain(toy: (cre [h3k27ac > 10] | cre [start >= 2000]))"
    assert plan(a.top(2, "h3k27ac")) == "Chain(toy: cre [h3k27ac > 10] [top 2 by h3k27ac])"
    assert plan(genome.snps @ genome.cre @ genome.loops @ genome.promoters @ genome.genes["A"]) == \
        "Chain(toy: snps @ cre @ loops @ promoters @ genes [& (genes [name='A'])])"
    assert plan(genome.promoters - genome.cre @ genome.loops) == "Chain(toy: promoters [- cre @ loops])"
    assert plan((genome.cre @ genome.loops) & genome.promoters) == "Chain(toy: cre [& promoters @ loops])"
    assert plan((genome.cre @ genome.loops @ genome.promoters).where("loops.score >= 6")) == \
        "Chain(toy: cre @ loops[score >= 6] @ promoters)"
    assert plan(genome.cre @ genome.loops) == "Chain(toy: cre @ loops)"
    other = gb.Genome("other", assembly="hg19")
    other["cre"] = gb.Loci.from_records([("chr1", 150, 300)])
    assert plan(a - other.cre) == "Chain(toy: cre [h3k27ac > 10] [- (other: cre)])"
    files = gb.Genome("files")
    files["a"], files["b"] = "x/y/m.cool", "m.mcool::resolutions/5000"
    assert "handle     contacts (matrix), m.cool\n" in repr(files) + "\n" and \
        "contacts (matrix), m.mcool::resolutions/5000" in repr(files)


def test_and_and_minus_meet_through_the_pairs_block_named(genome):
    # promoters and cre meet by overlap and through loops, and the two tests differ
    by_overlap = (genome.promoters & genome.cre).rows().tolist()
    by_loops = (genome.promoters & genome.cre @ genome.loops).rows().tolist()
    assert by_overlap == [0, 1] and by_loops == [0, 1, 2]
    assert ((genome.promoters @ genome.loops) & genome.cre).rows().tolist() == by_loops  # the pairs block on either side
    assert genome.promoters.having(genome.cre.join(genome.loops)).rows().tolist() == by_loops
    assert (genome.promoters - genome.cre @ genome.loops).rows().tolist() == \
        genome.promoters.lacking(genome.cre @ genome.loops).rows().tolist() == []
    assert (genome.promoters - genome.cre).rows().tolist() == [2]
    # the chain after @ keeps its rows
    strong = genome.cre.where("h3k27ac > 10")
    assert (genome.promoters & strong @ genome.loops).rows().tolist() == [0, 1]       # p2 loops to c4 only
    assert (genome.promoters - strong @ genome.loops).rows().tolist() == [2]
    # regions off every promoter that loop to one: - and & read left to right, @ binds first
    assert (genome.cre - genome.promoters & genome.promoters @ genome.loops).rows().tolist() == \
        genome.cre.lacking(genome.promoters).having(genome.promoters.join(genome.loops)).rows().tolist() == [0, 2, 4]
    # a block with itself: the rows a loop joins to another row
    assert (genome.cre & genome.cre @ genome.loops).rows().tolist() == [0, 1, 2, 3]
    assert (genome.cre - genome.cre @ genome.loops).rows().tolist() == [4]
    # a join ends on the rows of the chain it lands on
    assert (genome.cre @ genome.loops @ strong).rows().tolist() == \
        (genome.cre @ genome.loops @ genome.cre).where("h3k27ac > 10").rows().tolist() == [0, 2, 3]
    assert repr(genome.promoters - genome.cre @ genome.loops).splitlines()[0] == "Chain(toy: promoters [- cre @ loops])"
    # | and ^ combine rows and take no join, open or not
    for op in (lambda: genome.promoters | genome.cre @ genome.loops, lambda: genome.promoters ^ genome.cre @ genome.loops,
               lambda: genome.promoters.either(genome.cre @ genome.loops), lambda: (genome.cre @ genome.loops) ^ genome.cre,
               lambda: (genome.cre @ genome.loops) | genome.cre):
        with pytest.raises(ValueError, match=r"combines the rows of two blocks; a join \(a @ b\) is tested with & or -"):
            op()
    # a pairs block joins the blocks of its own genome; two genomes are compared by overlap
    other = gb.Genome("other", assembly="hg19")
    other["cre"], other["loops"] = genome.data("cre"), genome.data("loops")
    with pytest.raises(ValueError, match="a pairs block joins blocks of one genome"):
        genome.cre & other.cre @ other.loops
    with pytest.raises(ValueError, match="@ joins blocks of one genome"):
        genome.cre @ genome.loops @ other.cre
    with pytest.raises(ValueError, match="@ joins blocks of one genome"):
        genome.cre @ other.cre
    assert (genome.cre & other.cre).rows().tolist() == [0, 1, 2, 3, 4]


# ── joins ────────────────────────────────────────────────────────────────

def test_a_join_through_loops_needs_no_declaration(genome):
    c = _fresh(genome)                                                           # the same blocks, nothing declared
    for a, b in (("cre", "promoters"), ("cre", "cre")):
        assert c.edges(a, b, "loops").equals(genome.edges(a, b, "loops"))
        assert (c[a] @ c.loops @ c[b]).collect().equals((genome[a] @ genome.loops @ genome[b]).collect())
    # open on the left or on the right: the rows of cre that a loop joins to a promoter
    assert ((c.cre @ c.loops) & c.promoters).rows().tolist() == (c.cre & c.promoters @ c.loops).rows().tolist() \
        == [0, 2, 4]
    assert ((c.cre @ c.loops) - c.promoters).rows().tolist() == (c.cre - c.promoters @ c.loops).rows().tolist() \
        == [1, 3]
    # rs4 [3000, 3001) lies on no anchor: it has no loop at all, and - keeps it
    assert ((c.snps @ c.loops) & c.cre).rows().tolist() == [0, 1, 2]
    assert ((c.snps @ c.loops) - c.cre).rows().tolist() == (c.snps - c.cre @ c.loops).rows().tolist() == [3]


def test_a_join_on_the_left_of_and_answers_with_the_rows_it_starts_from(genome):
    j = genome.snps @ genome.cre                                                 # rs1, rs2 -> c0 (12); rs3 -> c2 (20)
    hot = genome.cre.where("h3k27ac > 15")
    assert (j & hot).block == "snps" and (j & hot).rows().tolist() == [2]
    assert (j - hot).rows().tolist() == [0, 1, 3]                                # rs4 meets no region at all
    assert repr(j & hot).splitlines()[0] == "Chain(toy: snps @ cre & (cre [h3k27ac > 15]))"
    # a longer join answers with the rows of its first block too
    assert ((genome.snps @ genome.cre @ genome.loops @ genome.promoters) & genome.promoters.where("start == 1050")).rows().tolist() \
        == [0, 1]
    # a join on the right is tested on the rows it ends on: c1 and c3, which overlap p0 and p1
    assert (genome.promoters & (genome.snps @ genome.cre @ genome.loops @ genome.cre)).rows().tolist() == [0, 1]
    assert (genome.promoters - (genome.snps @ genome.cre @ genome.loops @ genome.cre)).rows().tolist() == [2]


def test_count_sum_and_top_reduce_a_join_to_the_rows_it_starts_from(genome):
    j = genome.cre @ genome.loops @ genome.promoters                             # c0-p0 (6), c0-p1 (5), c2-p1 (1), c4-p2 (3)
    n = j.count()
    assert n.block == "cre" and n.rows().tolist() == [0, 1, 2, 3, 4]
    assert n.to_pandas()["count"].tolist() == [2, 0, 1, 0, 1]
    s = j.sum("loops.score")
    assert s.block == "cre" and s.to_pandas()["loops_score"].tolist() == [11.0, 0.0, 1.0, 0.0, 3.0]
    assert s.top(2).rows().tolist() == [0, 4] and n.top(1).rows().tolist() == [0]
    # a column of the block the join ends on, summed over the distinct rows reached
    assert j.sum("start").to_pandas()["start"].tolist() == [1050.0 + 5000.0, 0.0, 5000.0, 0.0, 7000.0]
    # an expression, summed per route
    abc = j.sum("cre.h3k27ac * loops.score", name="abc")
    assert abc.to_pandas()["abc"].tolist() == [12.0 * 6 + 12.0 * 5, 0.0, 20.0 * 1, 0.0, 1.0 * 3]
    with pytest.raises(ValueError, match="the sum of an expression needs name="):
        j.sum("cre.h3k27ac * loops.score")
    # by= reduces to another block of the route: the regions reached from a SNP, per region
    longer = genome.snps @ genome.cre @ genome.loops @ genome.promoters
    per_cre = longer.count(by="cre")
    assert per_cre.rows().tolist() == [0, 2] and per_cre.to_pandas()["count"].tolist() == [2, 1]
    assert longer.count().to_pandas()["count"].tolist() == [2, 2, 1, 0]
    assert longer.sum("loops.score").to_pandas()["loops_score"].tolist() == [11.0, 11.0, 1.0, 0.0]
    with pytest.raises(ValueError, match="by='promoters' is the block the join ends on"):
        longer.count(by="promoters")


def test_a_join_is_the_table_of_its_pairs(genome):
    j = genome.cre @ genome.loops @ genome.promoters
    assert len(j) == 4 and j.shape == (4, 11) and np.asarray(j).shape == (4, 11)
    assert j.columns == ["cre", "cre.chrom", "cre.start", "cre.end", "loops.score", "loops.n", "loops.d",
                         "promoters", "promoters.chrom", "promoters.start", "promoters.end"]
    t = j.to_pandas()
    assert list(t.columns) == j.columns
    assert t[["cre", "promoters"]].values.tolist() == [[0, 0], [0, 1], [2, 1], [4, 2]]
    assert t["loops.score"].tolist() == [6.0, 5.0, 1.0, 3.0] and t["loops.n"].tolist() == [2, 1, 1, 1]
    assert t["loops.d"].tolist() == [1000.0, 4950.0, 3050.0, 1950.0]            # between the midpoints of the two rows
    assert t["promoters.start"].tolist() == [1050, 5000, 5000, 7000]
    assert j.rows().tolist() == [0, 1, 2] and j.rows("cre").tolist() == [0, 2, 4]
    assert j.to_pandas(at="cre")["row"].tolist() == [0, 2, 4]
    # a block with a key gives its key, and a block without positions no coordinates
    assert (genome.genes @ genome.promoters).columns == ["genes", "genes.name", "promoters", "promoters.chrom",
                                                     "promoters.start", "promoters.end"]
    # the two ends of a longer join, each pair once, and no pair columns: the ends are not joined directly
    longer = genome.snps @ genome.cre @ genome.loops @ genome.promoters
    assert len(longer) == 5 and "loops.score" not in longer.columns              # rs1, rs2 -> p0, p1; rs3 -> p1
    assert longer.to_pandas()[["snps", "promoters"]].values.tolist() == [[0, 0], [0, 1], [1, 0], [1, 1], [2, 1]]


def test_where_on_a_join_filters_its_pairs_or_the_rows_it_ends_on(genome):
    j = genome.cre @ genome.loops @ genome.promoters
    pairs = lambda q: q.to_pandas()[["cre", "promoters"]].values.tolist()    # noqa: E731
    assert pairs(j.where("loops.score >= 5")) == [[0, 0], [0, 1]]
    assert pairs(j.where("loops.n > 1 or loops.d < 2000")) == [[0, 0], [4, 2]]
    assert pairs(j.where("loops.score >= 5").where("loops.d < 2000")) == [[0, 0]]      # two filters: both hold
    # an expression over the block's own columns keeps rows of the block the join ends on
    assert pairs(j.where("start >= 5000")) == [[0, 1], [2, 1], [4, 2]]
    assert pairs(j.where("loops.score >= 5").where("start >= 5000")) == pairs(
        j.where("start >= 5000").where("loops.score >= 5")) == [[0, 1]]
    # one expression names the pairs or the block, not both
    with pytest.raises(ValueError, match=r"names columns of the joined pairs \('loops.score'\) and columns of the "
                                         r"block \('start'\); filter each in its own where\(\)"):
        j.where("loops.score >= 5 and start >= 5000")
    with pytest.raises(ValueError, match="the relation 'loops' of 'cre' and 'promoters' has no column 'nope'"):
        j.where("loops.nope > 1")
    # an open join keeps the filter for the pairs it is closed with
    open_ = (genome.cre @ genome.loops).where("loops.score >= 5")
    assert pairs(open_ @ genome.promoters) == pairs(j.where("loops.score >= 5"))
    assert (open_ & genome.promoters).to_pandas()["start"].tolist() == [100]       # the one region such a loop leaves from


# ── how two blocks meet ──────────────────────────────────────────────────

def _keyed():
    c = gb.Genome("keys", assembly="hg19")
    snps = gb.Loci.from_records([("chr1", 150, 151), ("chr1", 160, 161), ("chr1", 2050, 2051), ("chr1", 3000, 3001)])
    snps["id"] = np.array(["rs1", "rs2", "rs3", "rs4"], object)
    c.add("snps", snps, key="id")
    c.add("eqtl", {"id": np.array(["rs1", "rs1", "rs3", "rs9"], object), "gene": np.array(["A", "B", "B", "C"], object)})
    return c


def test_a_table_with_a_key_meets_a_table_that_holds_that_column():
    c = _keyed()                                                                 # eqtl.id holds the key of snps
    assert (c.eqtl & c.snps).rows().tolist() == [0, 1, 2] and (c.eqtl - c.snps).rows().tolist() == [3]
    assert (c.snps & c.eqtl).rows().tolist() == [0, 2] and (c.snps - c.eqtl).rows().tolist() == [1, 3]
    assert (c.snps @ c.eqtl).count().to_pandas()["count"].tolist() == [2, 0, 1, 0]
    assert c.edges("eqtl", "snps")[["eqtl", "snps"]].values.tolist() == [[0, 0], [1, 0], [2, 2]]
    # the key works whichever table holds it: here genes has the key and eqtl the column
    c.add("genes", {"gene": np.array(["A", "B", "C", "D"], object)}, key="gene")
    assert (c.genes & c.eqtl).rows().tolist() == [0, 1, 2] and (c.genes - c.eqtl).rows().tolist() == [3]


def test_two_tables_that_do_not_meet_or_meet_two_ways_say_so():
    c = _keyed()
    c.add("free", {"x": np.array([1, 2])})
    with pytest.raises(ValueError, match=r"'free' \(table\) and 'snps' \(loci\) do not meet by themselves.*"
                                         r"genome.relate\('free', 'snps', by=\.\.\.\)"):
        c.free & c.snps
    with pytest.raises(ValueError, match="'free' .* and 'eqtl' .* do not meet by themselves"):
        c.free @ c.eqtl
    # t1 holds the key of genes and genes holds the key of t1: two ways to meet
    c.add("genes", {"gene": np.array(["A", "B"], object), "id": np.array(["rs4", "rs1"], object)}, key="gene")
    c.add("t1", {"id": np.array(["rs1", "rs4"], object), "gene": np.array(["A", "A"], object)}, key="id")
    for op in (lambda: c.t1 & c.genes, lambda: c.t1 @ c.genes, lambda: c.edges("t1", "genes")):
        with pytest.raises(ValueError, match=r"'t1' and 'genes' can meet by 'gene', 'id'; say which: "
                                             r"genome.relate\('t1', 'genes', by=\.\.\.\)"):
            op()
    c.relate("t1", "genes", by="gene")
    assert (c.t1 & c.genes).rows().tolist() == [0, 1] and (c.genes - c.t1).rows().tolist() == [1]


def test_relate_by_a_column_of_each_table_and_one_own_relation_per_pair():
    c = _keyed()
    c.add("calls", {"variant": np.array(["rs3", "rs3", "rs4"], object), "alt": np.array(["T", "A", "G"], object)})
    with pytest.raises(ValueError, match="do not meet by themselves"):
        c.calls & c.snps
    c.relate("calls", "snps", by=("variant", "id"))
    assert (c.snps @ c.calls).count().to_pandas()["count"].tolist() == [0, 0, 2, 1]
    assert (c.calls & c.snps.where("id == 'rs4'")).to_pandas()["alt"].tolist() == ["G"]
    assert ("calls", "snps", "variant=id") in c.relations
    # two blocks have one relation of their own
    with pytest.raises(ValueError, match="'calls' and 'snps' are already related by 'variant=id'"):
        c.relate("calls", "snps", by=("variant", "id"))
    with pytest.raises(ValueError, match="'calls' and 'snps' already meet by 'variant=id': two blocks have one "
                                         "relation of their own, and one more for each pairs block"):
        c.relate("calls", "snps", by=("alt", "id"))
    # a relation read from the blocks gives way to one declared
    c.add("tags", {"id": np.array(["rs2", "rs3"], object), "other": np.array(["rs1", "rs1"], object)})
    assert (c.tags & c.snps.where("id == 'rs1'")).rows().tolist() == []           # by the key: tags.id
    c.relate("tags", "snps", by=("other", "id"))
    assert (c.tags & c.snps.where("id == 'rs1'")).rows().tolist() == [0, 1]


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
    c = gb.Genome("genes", assembly="hg19")
    c.add("cre", gb.Loci.from_records([("chr1", 1500, 1600), ("chr1", 4000, 4100), ("chr1", 12000, 12100)]))
    c.add("genes", _annot())
    anchors = gb.Loci.from_records([("chr1", 1900, 2000), ("chr1", 4000, 4100), ("chr1", 8000, 8100),
                                    ("chr1", 12000, 12100)])
    c.add("loops", gb.Pairs(anchors, [0, 2], [1, 3], {"score": np.array([2.0, 7.0])}))
    return c


def test_a_genome_of_every_kind_of_block_pickles_and_answers_the_same(bw_path):
    import pickle
    c = gb.Genome("all", assembly="hg19")
    c.add("cre", gb.Loci.from_records([("chr1", 1500, 1600), ("chr1", 4000, 4100), ("chr1", 7500, 7600),
                                       ("chr1", 12000, 12100)]))
    c.add("genes", _annot())                                                      # genes and promoters
    snps = gb.Loci.from_records([("chr1", 1550, 1551), ("chr1", 4050, 4051), ("chr1", 9000, 9001)])
    snps["id"] = np.array(["rs1", "rs2", "rs3"], object)
    c.add("snps", snps, key="id")
    c.add("eqtl", pd.DataFrame({"id": ["rs1", "rs3"], "gene_name": ["A", "B"]}))                 # a table
    c.add("expression", pd.DataFrame({"gene_name": ["A", "B", "C"], "tpm": [5.0, 0.0, 2.0]}), key="gene_name")
    anchors = gb.Loci.from_records([("chr1", 1900, 2000), ("chr1", 4000, 4100), ("chr1", 8000, 8100),
                                    ("chr1", 12000, 12100), ("chr1", 7500, 7600)])
    c.add("loops", gb.Pairs(anchors, [0, 2, 1], [1, 3, 4], {"score": np.array([2.0, 7.0, 4.0])}))
    c.add("hits", gb.Block(pd.DataFrame({"motif": ["AR", "FOXA1", "AR"]}), at="cre", rows=np.array([0, 1, 3]),
                           key="motif"))                                          # a block of your own
    c.add("h3k27ac", bw_path)                                                     # a handle
    c.measure("cre", "h3k27ac", name="ac")                                        # a kept measurement
    c.relate("eqtl", "snps", by="id")
    early = pickle.dumps(c)                                                       # relations not built yet
    c.column(("cre", "promoters", "loops"), "hic", np.arange(len(c.edges("cre", "promoters", "loops")), dtype=float))

    def answers(x):
        return [(x.cre & x.snps).rows().tolist(),
                (x.cre - x.hits["AR"]).rows().tolist(),
                (x.cre & x.genes["B"] @ x.loops).rows().tolist(),
                (x.genes @ x.loops @ x.cre).sum("loops.score").to_pandas()["loops_score"].tolist(),
                (x.cre @ x.loops @ x.cre).count().to_pandas()["count"].tolist(),
                (x.genes & x.expression.where("tpm > 1")).rows().tolist(),
                (x.snps & x.eqtl).rows().tolist(),
                (x.cre @ x.loops @ x.promoters).where("loops.hic >= 1").rows().tolist(),
                x.cre.to_pandas()["ac"].tolist(), x.ac.column("ac").tolist(), "ac" in x,
                x.edges("cre", "promoters", "loops").to_dict("list")]
    before = answers(c)                                                           # every relation is built
    back = pickle.loads(pickle.dumps(c))
    assert back.blocks == c.blocks and back.relations == c.relations
    np.testing.assert_equal(answers(back), before)
    young = pickle.loads(early)                                                   # relations built after the read
    young.column(("cre", "promoters", "loops"), "hic", c.edges("cre", "promoters", "loops")["hic"])
    np.testing.assert_equal(answers(young), before)
    with pytest.raises(ValueError, match="column 'ac' of block 'cre' exists"):
        back.measure("cre", "h3k27ac", name="ac")
    with pytest.raises(ValueError, match="belongs to block 'snps'"):
        back.data("snps")["id"] = np.zeros(3)                                     # the tables are held again


def test_records_are_measured_through_their_positions(bw_path):
    c = gb.Genome("g")
    c.add("genes", _annot())                                  # A and C start at promoter 0, B (-) at promoter 1
    c.add("signal", bw_path)
    c.measure("genes", "signal", r=200, name="ac_genes")
    c.measure(c.promoters, c.signal(r=200), name="ac_promoters")
    p = c.promoters.column("ac_promoters")
    assert c.genes.column("ac_genes").tolist() == [p[0], p[0], p[1]] and not np.isnan(p).any()
    np.testing.assert_array_equal(c.measure(c.genes, c.signal(r=200)), c.genes.column("ac_genes"))
    np.testing.assert_array_equal(c.profile("genes", "signal", bins=4),
                                  c.profile("promoters", "signal", bins=4)[[0, 0, 1]])     # B read 5' to 3'
    c.add("cre", gb.Loci.from_records([("chr1", 1500, 1600), ("chr1", 4000, 4100), ("chr1", 7500, 7600)]))
    c.add("hits", gb.Block(pd.DataFrame({"motif": ["AR", "FOXA1", "AR"]}), at="cre", rows=np.array([2, -1, 2])))
    c.measure("hits", "signal", missing=0, name="ac_hits")                 # a record at no position gets missing
    c.measure("cre", "signal", missing=0, name="ac_cre")
    assert c.hits.column("ac_hits").tolist() == [c.cre.column("ac_cre")[2], 0.0, c.cre.column("ac_cre")[2]]
    two = gb.Genome("two")                                    # promoters of the user's, A at two of them
    prom = gb.Loci.from_records([("chr1", 900, 1100), ("chr1", 1900, 2100), ("chr1", 7900, 8100)])
    prom["gene_name"] = np.array(["A", "A", "B"], object)
    two.add("promoters", prom)
    two.add("genes", _annot())
    two.add("signal", bw_path)
    with pytest.raises(ValueError, match=r"1 records of 'genes' stand at several positions of 'promoters' .*"
                                         r"genome.measure\('promoters', 'signal'\)"):
        two.measure("genes", "signal")
    with pytest.raises(TypeError, match="a loci block, or records that stand at positions"):
        two.measure("signal", "signal")


def test_genes_add_their_records_and_one_promoter_each(gcell):
    assert gcell.blocks == {"cre": "loci", "genes": "table", "promoters": "loci", "loops": "pairs"}
    assert gcell.relations == [("genes", "promoters", "promoter")]
    assert gcell.genes.to_pandas()["gene_name"].tolist() == ["A", "C", "B"] and gcell.genes["B"].rows().tolist() == [2]
    # A and C start at the same base and share one window
    p = gcell.promoters.to_pandas()
    assert p[["start", "end", "strand"]].values.tolist() == [[0, 2001, "+"], [6999, 9000, "-"]]
    assert gcell.edges("genes", "promoters")[["genes", "promoters"]].values.tolist() == [[0, 0], [1, 0], [2, 1]]
    # (upstream, downstream) follows the strand: B's upstream lies to its right
    c = gb.Genome("w")
    c.add("genes", _annot(), promoters=(500, 100))
    assert c.promoters.to_pandas()[["start", "end"]].values.tolist() == [[500, 1101], [7899, 8500]]
    # no promoters, another key, another name
    c = gb.Genome("n")
    c.add("genes", _annot(), promoters=None)
    assert c.blocks == {"genes": "table"} and c.relations == []
    c.add("annot", _annot(), key="gene_id", promoters=50)
    assert c.blocks["annot_promoters"] == "loci" and c.annot["GB"].rows().tolist() == [2]
    assert c.annot_promoters.to_pandas()[["start", "end"]].values.tolist() == [[950, 1051], [7949, 8050]]
    for bad, err in ((-1, ValueError), ((5, -1), ValueError), ("wide", TypeError)):
        with pytest.raises(err, match="promoters="):
            gb.Genome("b").add("genes", _annot(), promoters=bad)


def test_gene_records_stand_at_their_promoter(gcell):
    names = lambda q: q.to_pandas()["gene_name"].tolist()                    # noqa: E731
    assert names(gcell.genes & gcell.cre) == ["A", "C"] and names(gcell.genes - gcell.cre) == ["B"]
    assert (gcell.cre & gcell.genes).rows().tolist() == [0] and (gcell.cre - gcell.genes).rows().tolist() == [1, 2]
    assert (gcell.cre & gcell.genes["A"]).rows().tolist() == [0] and (gcell.cre & gcell.genes["B"]).rows().tolist() == []
    # through the loops
    assert (gcell.cre & gcell.genes["A"] @ gcell.loops).rows().tolist() == [1]
    assert (gcell.cre & gcell.genes["B"] @ gcell.loops).rows().tolist() == [2]
    assert (gcell.cre - gcell.genes @ gcell.loops).rows().tolist() == [0]
    assert names(gcell.genes & gcell.cre @ gcell.loops) == names((gcell.genes @ gcell.loops) & gcell.cre) == ["A", "C", "B"]
    assert names(gcell.genes - gcell.cre @ gcell.loops) == []
    # a join walks through the promoters
    j = gcell.genes @ gcell.cre
    assert j.to_pandas()[["genes", "cre"]].values.tolist() == [[0, 0], [1, 0]]
    assert list(j.collect().columns) == ["genes", "genes.gene_name", "promoters", "cre"]
    gc = gcell.genes @ gcell.loops @ gcell.cre
    assert gc.to_pandas()[["genes", "cre"]].values.tolist() == [[0, 1], [1, 1], [2, 2]]
    assert gc.count().to_pandas()["count"].tolist() == [1, 1, 1]
    assert gc.sum("loops.score").to_pandas()["loops_score"].tolist() == [2.0, 2.0, 7.0]
    back = (gcell.cre @ gcell.loops @ gcell.genes).collect()
    assert list(back.columns)[-3:] == ["promoters", "genes", "genes.gene_name"] and back["genes"].tolist() == [0, 1, 2]


def test_a_promoters_block_set_by_the_user_is_used(gcell):
    c = gb.Genome("mine", assembly="hg19")
    c.add("cre", gcell.data("cre"))
    mine = gb.Loci.from_records([("chr1", 4050, 4060), ("chr1", 11000, 13000)])  # A on r1, B on r2, C has none
    mine["gene_name"] = np.array(["A", "B"], object)
    c.add("promoters", mine)
    c.add("genes", _annot())
    assert c.blocks == {"cre": "loci", "promoters": "loci", "genes": "table"}
    assert c.relations == [("genes", "promoters", "gene_name")]
    names = lambda q: q.to_pandas()["gene_name"].tolist()                    # noqa: E731
    assert names(c.genes & c.cre) == ["A", "B"] and names(c.genes - c.cre) == ["C"]
    assert (c.cre & c.genes["B"]).rows().tolist() == [2]
    # a block named promoters without the key cannot stand for them
    d = gb.Genome("bare")
    d.add("promoters", gb.Loci.from_records([("chr1", 0, 10)]))
    with pytest.raises(ValueError, match="block 'promoters' is in the genome and cannot stand for the promoters of 'genes'"):
        d.add("genes", _annot())
    assert "genes" not in d


# ── files ────────────────────────────────────────────────────────────────

def test_add_reads_a_file_by_its_extension(tmp_path, bed_path, bedpe_path, gtf_path):
    c = gb.Genome("files", assembly="hg19")
    assert c.add("cre", bed_path, keep=["name"]) is c
    assert c.cre.to_pandas()["name"].tolist() == ["p1", "p2", "p3", "p4", "p5", "p6", "p7"]
    (tmp_path / "expression.tsv").write_text("gene_name\ttpm\nGENE_A\t5.0\nGENE_B\t0.5\nGENE_C\t2.0\n")
    c.add("expression", str(tmp_path / "expression.tsv"), key="gene_name")
    (tmp_path / "calls.csv").write_text("# called\nsite,alt\nrs1,T\n")
    c.add("calls", tmp_path / "calls.csv", comment="#")                          # a reader option, and a PathLike
    c.add("loops", bedpe_path)
    c.add("genes", gtf_path)
    assert c.blocks == {"cre": "loci", "expression": "table", "calls": "table", "loops": "pairs",
                        "genes": "table", "promoters": "loci"}
    assert c.calls.to_pandas()[["site", "alt"]].values.tolist() == [["rs1", "T"]]
    assert (c.genes & c.expression.where("tpm > 1")).to_pandas()["gene_name"].tolist() == ["GENE_A", "GENE_C"]
    # reader options belong to a file
    with pytest.raises(TypeError, match="add\\('more', ...\\): 'keep' is an option of a file reader, and the data "
                                        "given is not a file the genome reads"):
        c.add("more", gb.Loci.from_records([("chr1", 1, 5)]), keep=["name"])
    with pytest.raises(TypeError, match="'keep', 'sep' are options of a file reader"):
        c.add("more", {"a": np.arange(2)}, keep=True, sep=",")
    assert "more" not in c


def test_a_reader_option_sets_the_separator_of_a_text_table(tmp_path):
    (tmp_path / "calls.csv").write_text("site;alt\nrs1;T\n")
    c = gb.Genome("files").add("calls", str(tmp_path / "calls.csv"), sep=";")
    assert c.calls.to_pandas()[["site", "alt"]].values.tolist() == [["rs1", "T"]]


# ── the methods and what the operators refuse ────────────────────────────

def test_the_methods_are_the_operators(genome):
    strong, last = genome.cre.where("h3k27ac > 10"), genome.cre.where("start == 9000")
    for op, fn in ((genome.cre & genome.snps, genome.cre.having(genome.snps)),
                   (genome.cre - genome.snps, genome.cre.lacking(genome.snps)),
                   (strong | last, strong.either(last)),
                   (genome.promoters - genome.cre @ genome.loops, genome.promoters.lacking(genome.cre.join(genome.loops))),
                   ((genome.cre - genome.promoters) & (genome.promoters @ genome.loops),
                    genome.cre.lacking(genome.promoters).having(genome.promoters.join(genome.loops)))):
        assert op.block == fn.block and op.rows().tolist() == fn.rows().tolist() and repr(op) == repr(fn)
    for op, fn in ((genome.snps @ genome.cre, genome.snps.join(genome.cre)),
                   (genome.cre @ genome.loops @ genome.promoters, genome.cre.join(genome.loops, genome.promoters)),
                   (genome.cre @ genome.loops @ genome.promoters, genome.cre.join(genome.loops).join(genome.promoters)),
                   (genome.snps @ genome.cre @ genome.loops @ genome.promoters @ genome.genes,
                    genome.snps.join(genome.cre, genome.loops, genome.promoters, genome.genes))):
        assert op.to_pandas().equals(fn.to_pandas()) and op.collect().equals(fn.collect()) and repr(op) == repr(fn)


def test_what_the_operators_refuse(genome):
    for op in (lambda: genome.cre & "snps", lambda: genome.cre - "snps", lambda: genome.cre @ "snps",
               lambda: genome.cre.having("snps"), lambda: genome.cre.join("snps")):
        with pytest.raises(TypeError, match="not its name: genome.snps"):
            op()
    with pytest.raises(TypeError, match="not the string 'snps @ overlap'"):
        genome.cre & "snps @ overlap"
    with pytest.raises(TypeError, match="no longer hop with >>"):
        genome.snps >> genome.cre
    with pytest.raises(TypeError, match="join\\(\\) takes the block to join"):
        genome.cre.join()
    genome["loops2"] = genome.data("loops")
    with pytest.raises(ValueError, match=r"two pairs blocks in a row \('loops', 'loops2'\): name the block between them"):
        genome.cre @ genome.loops @ genome.loops2 @ genome.cre
    with pytest.raises(ValueError, match="the pairs block 'loops' joins as a whole; filter the joined pairs instead"):
        genome.cre @ genome.loops.where("score > 3") @ genome.cre
    with pytest.raises(ValueError, match="has no block after it on the right of @"):
        genome.cre @ (genome.promoters @ genome.loops)
    with pytest.raises(ValueError, match="a pairs block on both sides of the test"):
        (genome.cre @ genome.loops) & genome.promoters @ genome.loops
    with pytest.raises(TypeError, match="the pairs block 'loops' joins rows that have positions; 'genes' is a table"):
        genome.genes @ genome.loops
    with pytest.raises(ValueError, match="the pairs block 'loops' joins two blocks and has no rows to test by itself"):
        genome.cre & genome.loops                                                # a pairs block stands between two blocks
    # count and sum reduce a join
    for op in (lambda: genome.cre.count(), lambda: genome.cre.sum("h3k27ac")):
        with pytest.raises(ValueError, match="Rows of one block have nothing to count"):
            op()
    with pytest.raises(ValueError, match="the pairs block 'loops' has no block after it"):
        (genome.cre @ genome.loops).count()
    # | and ^ take no join
    for op in (lambda: (genome.snps @ genome.cre) | genome.cre, lambda: genome.cre | genome.snps @ genome.cre,
               lambda: genome.cre ^ (genome.snps @ genome.cre), lambda: genome.cre.either(genome.snps @ genome.cre)):
        with pytest.raises(ValueError, match=r"combines the rows of two blocks; a join \(a @ b\) is tested with & or -"):
            op()


def test_asking_a_question_does_not_change_the_genome(genome):
    asked, fresh = _fresh(genome), _fresh(genome)
    asked.snps @ asked.cre                                                       # builds the overlap of snps and cre
    asked.cre @ asked.loops @ asked.cre                                          # and the loops of cre with itself

    def named(c):
        try:
            return c.edges("snps", "cre", "overlap").values.tolist()
        except (KeyError, ValueError, TypeError) as e:
            return type(e)
    assert named(asked) == named(fresh)
    assert asked.relations == fresh.relations == []


# ── tables that are not blocks ───────────────────────────────────────────

def _peaks():
    # overlaps c1 [1000, 1100) and c3 [5000, 5100); a second table overlaps c0 only
    return (gb.Loci.from_records([("chr1", 1050, 1060), ("chr1", 5090, 5200), ("chr1", 7000, 7010)]),
            gb.Loci.from_records([("chr1", 150, 160)]))


def test_a_loci_that_is_not_a_block_is_tested_by_overlap(genome):
    peaks, one = _peaks()
    by_hand = np.flatnonzero(genome.data("cre").overlap_any(peaks)).tolist()
    assert by_hand == [1, 3]
    assert (genome.cre & peaks).rows().tolist() == genome.cre.having(peaks).rows().tolist() == by_hand
    assert (genome.cre - peaks).rows().tolist() == genome.cre.lacking(peaks).rows().tolist() == [0, 2, 4]
    assert (genome.cre.where("h3k27ac > 10") & peaks & (genome.cre & genome.snps)).rows().tolist() == []
    assert (genome.cre.where("h3k27ac > 10") & peaks).rows().tolist() == [3]
    assert (genome.cre & peaks & one).rows().tolist() == [] and (genome.cre - peaks - one).rows().tolist() == [2, 4]
    # the result is a chain of the genome: it joins the blocks of the genome and combines with its chains
    assert (genome.snps @ (genome.cre - peaks)).rows().tolist() == [0, 2]
    assert ((genome.cre & peaks) @ genome.snps).rows().tolist() == []
    assert ((genome.cre & one) @ genome.snps).to_pandas(at="snps")["id"].tolist() == ["rs1", "rs2"]
    assert ((genome.cre & peaks) | (genome.cre & one)).rows().tolist() == [0, 1, 3]
    assert ((genome.cre & peaks) & genome.cre.where("start > 2000")).rows().tolist() == [3]
    # | and ^ make the union of the two tables, as for two genomes
    assert sorted((genome.cre | peaks).to_pandas()["start"].tolist()) == [100, 1000, 2000, 5000, 7000, 9000]
    assert sorted((genome.cre ^ peaks).to_pandas()["start"].tolist()) == [100, 2000, 7000, 9000]
    # nothing is declared: the genome is as it was, and the plan says what was tested
    assert "loci" not in genome.blocks and len(genome.relations) == 5
    assert repr(genome.cre - peaks).splitlines()[0] == "Chain(toy: cre [- loci])"
    # a table that is a block of the genome is used as that block
    assert (genome.cre & genome.data("promoters")).rows().tolist() == (genome.cre & genome.promoters).rows().tolist()
    assert genome.cre.having(genome.data("promoters")).rows().tolist() == [1, 3]   # their own relation: overlap


def test_a_loci_joined_or_reached_through_a_pairs_block(genome):
    peaks, one = _peaks()
    extra = gb.Genome("with", assembly="hg19")
    extra["cre"], extra["loops"], extra["peaks"], extra["one"] = genome.data("cre"), genome.data("loops"), peaks, one
    declared = (extra.cre & extra.peaks @ extra.loops).rows().tolist()
    assert declared == [0, 2, 4] and declared != (extra.cre & extra.peaks).rows().tolist()
    assert (genome.cre & peaks @ genome.loops).rows().tolist() == genome.cre.having(peaks @ genome.loops).rows().tolist() \
        == ((genome.cre @ genome.loops) & peaks).rows().tolist() == declared
    assert (genome.cre - peaks @ genome.loops).rows().tolist() == (extra.cre - extra.peaks @ extra.loops).rows().tolist()
    assert (genome.cre & one @ genome.loops).rows().tolist() == (extra.cre & extra.one @ extra.loops).rows().tolist()
    # a filter on the pairs of the join, as for a block
    kept = (extra.cre @ extra.loops @ extra.peaks).where("loops.score >= 5").rows("cre").tolist()
    assert (genome.cre @ genome.loops @ peaks).where("loops.score >= 5").rows("cre").tolist() == kept == [0]
    # a join lands on the table, called loci on the route
    hop = genome.cre.where("start == 100") @ genome.loops @ peaks
    assert hop.block == "loci" and hop.rows().tolist() == \
        (extra.cre.where("start == 100") @ extra.loops @ extra.peaks).rows().tolist()
    assert hop.to_pandas(at="loci")[["chrom", "start", "end"]].values.tolist() == \
        peaks.to_pandas().iloc[hop.rows()][["chrom", "start", "end"]].values.tolist()
    assert (genome.cre @ peaks).rows().tolist() == [0, 1] and (genome.cre @ peaks).rows("cre").tolist() == [1, 3]
    assert (peaks @ genome.cre).rows().tolist() == [1, 3] and (peaks @ genome.cre).rows("loci").tolist() == [0, 1]
    assert (peaks @ genome.cre).to_pandas()[["loci", "cre"]].values.tolist() == [[0, 1], [1, 3]]
    routes = (genome.snps @ genome.cre @ genome.loops @ peaks).collect()
    assert list(routes.columns) == ["snps", "cre", "loops.score", "loops.n", "loops.d", "loci"] and len(routes)
    assert repr(hop).splitlines()[0] == "Chain(toy: cre [start == 100] @ loops @ loci)"
    # two tables in one question get two names
    two = genome.cre.where("start == 100").join(genome.loops, peaks, genome.loops, one)
    assert [p.block for p in two._pos] == ["cre", "loci", "loci_2"]
    # the benchmark's shape: tests against tables that are not blocks, then a declared join
    q = (genome.promoters & peaks & (one | peaks) @ genome.loops) @ genome.genes
    assert q.rows().tolist() == (genome.genes & (genome.promoters & peaks & (one | peaks) @ genome.loops)).rows().tolist()


def test_a_loci_joins_through_a_pairs_block_from_the_left(genome):
    peaks, _ = _peaks()
    there = (genome.cre @ genome.loops @ peaks).collect()
    back = (peaks @ genome.loops @ genome.cre).collect()
    assert sorted(zip(back["loci"], back["cre"])) == sorted(zip(there["loci"], there["cre"]))


def test_what_a_table_that_is_not_a_block_refuses(genome):
    peaks, _ = _peaks()
    assert not hasattr(gb.Loci, "__matmul__")                                     # loci @ "loops" is gone
    with pytest.raises(TypeError, match="unsupported operand"):
        peaks @ "loops"
    with pytest.raises(ValueError, match="combines the rows of two blocks"):
        genome.cre | peaks @ genome.loops
    with pytest.raises(TypeError, match="stands on the right of & or -; to join through the pairs block write "
                                        "a @ genome.loops @ loci"):
        genome.cre @ (peaks @ genome.loops)
    with pytest.raises(ValueError, match="a pairs block on both sides of the test"):
        (genome.cre @ genome.loops) & peaks @ genome.loops
    with pytest.raises(ValueError, match="the pairs block 'loops' joins as a whole"):
        peaks @ genome.loops.where("score > 1")
    with pytest.raises(ValueError, match=r"'genes' \(table\) and 'loci' \(loci\) do not meet by themselves"):
        genome.genes & peaks
    hg38 = gb.Loci.from_records([("chr1", 1, 2)], assembly=gb.Assembly(name="hg38"))
    for op in (lambda: genome.cre & hg38, lambda: genome.cre | hg38, lambda: genome.cre @ genome.loops @ hg38,
               lambda: genome.cre @ hg38, lambda: hg38 @ genome.cre):
        with pytest.raises(ValueError, match="on assembly 'hg38'; genome 'toy' is on 'hg19'"):
            op()
    bare = gb.Loci.from_records([("1", 1050, 1060)])
    with pytest.raises(ValueError, match="another naming style"):
        (genome.cre & bare).rows()

"""End to end: files become blocks, blocks are related once, questions are chains.

The cell below is the one of the README, built from the files of ``conftest``:

    peaks.bed      p1 chr1:850-1150   p2 chr1:1850-2150   p3 chr1:4850-5150   p4 chr1:9900-10100
                   p5 chr1:10850-11150   p6 chr2:450-650   p7 chr2:4950-5150      (after slop(50))
    genes.gtf      GENE_A + (starts: chr1:1000 gene and T1, chr1:2000 T1b)   GENE_B - (chr1:10999)   GENE_C + (chr2:20000)
    loops.bedpe    l1 p1 - p3 (5)   l2 p2 - p5 (3)   l3 p1 - p6 (1)   l4 p6 - p7 (2)
"""
import numpy as np
import pytest

import genomeblocks as gb


@pytest.fixture
def cell(bed_path, gtf_path, bedpe_path, bw_path):
    cre = gb.Loci.make(bed_path, keep=["name"]).slop(50)
    genes = gb.Genes.make(gtf_path)
    sites = gb.Loci.from_records([("chr1", 950, 951), ("chr1", 2000, 2001), ("chr1", 5000, 5001), ("chr2", 550, 551)])
    sites["id"] = np.array(["rs1", "rs2", "rs3", "rs4"], object)
    loops = gb.Pairs.make(bedpe_path)

    cell = gb.Cell("LNCaP", genome="hg19")
    cell["cre"] = cre
    cell["promoters"] = genes.promoters(500)
    cell["snps"] = sites
    cell.add("genes", genes.genes, key="gene_name")
    cell["loops"] = loops
    cell["h3k27ac"] = bw_path
    cell.relate("snps", "cre", by="overlap")
    cell.relate("cre", "promoters", by="loops")
    cell.relate("cre", "cre", by="loops")
    cell.relate("genes", "promoters", rows="tss")
    with pytest.warns(UserWarning, match="2 rows of 'cre' lie on chromosomes .* lacks \\(chr2\\)"):
        cell.measure("cre", "h3k27ac", stat="mean")               # the bigWig has data on chr1 only
    return cell


def test_the_blocks_have_the_five_kinds(cell):
    assert cell.blocks == {"cre": "intervals", "promoters": "intervals", "snps": "points", "genes": "records",
                           "loops": "pairs", "h3k27ac": "signal"}
    assert cell.relations == [("snps", "cre", "overlap"), ("cre", "promoters", "loops"), ("cre", "cre", "loops"),
                              ("genes", "promoters", "tss")]
    h = cell.cre.to_pandas()["h3k27ac"].to_numpy()
    assert (h[:5] > 0).all() and np.isnan(h[5:]).all()            # the bigWig has data on chr1 only


def test_one_question_three_spellings(cell):
    # GENE_A's start window chr1:500-1501 lies on the p1 anchor of l1 and l3: p3 and p6 loop to it
    path = (cell.snps @ cell.cre @ cell.loops @ cell.promoters @ cell.genes).where(gene_name="GENE_A")
    back = cell.genes["GENE_A"].join(cell.promoters, cell.loops, cell.cre, cell.snps)
    test = cell.snps & (cell.cre & (cell.promoters & cell.genes["GENE_A"]) @ cell.loops)
    assert back.to_pandas(at="snps")["id"].tolist() == test.to_pandas()["id"].tolist() == ["rs3", "rs4"]
    assert path.rows("snps").tolist() == back.rows().tolist() == test.rows().tolist()
    assert path.to_pandas(at="genes")["gene_name"].tolist() == ["GENE_A"]
    assert back.to_pandas("cre")["name"].tolist() == ["p3", "p6"]


def test_routes_carry_rows_keys_and_edge_columns(cell):
    t = (cell.snps @ cell.cre @ cell.loops @ cell.promoters @ cell.genes).collect("promoters", "genes", snps="id",
                                                                                cre="name")
    got = sorted(zip(t["snps.id"], t["cre.name"], t["genes.gene_name"], t["loops.score"]))
    # GENE_B's window chr1:10499-11500 lies on the p5 anchor of l2, so p2 (with rs2) loops to it
    assert got == [("rs2", "p2", "GENE_B", 3.0), ("rs3", "p3", "GENE_A", 5.0), ("rs4", "p6", "GENE_A", 1.0)]


def test_aggregates_filters_and_set_verbs(cell):
    per_gene = cell.genes @ cell.promoters @ cell.loops @ cell.cre
    n = per_gene.count().to_pandas()
    assert dict(zip(n["gene_name"], n["count"])) == {"GENE_A": 2, "GENE_B": 1, "GENE_C": 0}
    w = per_gene.sum("loops.score").top(1).to_pandas()
    assert w["gene_name"].tolist() == ["GENE_A"] and w["loops_score"].tolist() == [6.0]
    assert (cell.cre & cell.snps).to_pandas()["name"].tolist() == ["p1", "p2", "p3", "p6"]
    assert (cell.cre - cell.snps).to_pandas()["name"].tolist() == ["p4", "p5", "p7"]
    looped = cell.cre & cell.cre @ cell.loops
    assert (looped - (cell.cre & cell.snps)).to_pandas()["name"].tolist() == ["p5", "p7"]
    assert (looped & cell.cre.where("chrom == 'chr2'")).to_pandas()["name"].tolist() == ["p6", "p7"]
    assert cell.cre.where(name="p4").either(cell.cre.where(name="p1")).to_pandas()["name"].tolist() == ["p1", "p4"]

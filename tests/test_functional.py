"""End to end: files become objects, and questions are operators between them.

The objects below are built from the files of ``conftest``:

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
    cre = gb.Loci.read(bed_path, keep=["name"]).slop(50)
    genes = gb.Genes.read(gtf_path)
    snps = gb.Loci.from_records([("chr1", 950, 951), ("chr1", 2000, 2001), ("chr1", 5000, 5001), ("chr2", 550, 551)])
    snps["id"] = np.array(["rs1", "rs2", "rs3", "rs4"], object)
    loops = gb.Pairs.read(bedpe_path)
    # each gene record stands at the window of its own start: a column of row numbers of the windows
    records = gb.Block(genes.genes, at=genes.promoters(500), rows="tss")
    with pytest.warns(UserWarning, match="2 rows lie on chromosomes .* lacks \\(chr2\\)"):
        cre["ac"] = cre.measure(gb.Signal.read(bw_path), stat="mean")    # the bigWig has data on chr1 only
    return cre, snps, loops, records


def test_signal_is_measured_onto_the_rows(cell):
    h = cell[0]["ac"]
    assert (h[:5] > 0).all() and np.isnan(h[5:]).all()                  # the bigWig has data on chr1 only


def test_one_question_three_spellings(cell):
    cre, snps, loops, genes = cell
    # GENE_A's start window chr1:500-1501 lies on the p1 anchor of l1 and l3: p3 and p6 loop to it
    path = (snps @ cre @ loops @ genes).where(gene_name="GENE_A")
    back = genes.where(gene_name="GENE_A") @ loops @ cre @ snps
    test = snps & (cre & genes.where(gene_name="GENE_A") @ loops)
    assert test["id"].tolist() == ["rs3", "rs4"]
    assert path.rows("loci").tolist() == back.rows().tolist() == [2, 3]
    assert np.unique(path.collect()["records.gene_name"]).tolist() == ["GENE_A"]   # the windows carry it too
    assert cre["name"][back.rows("loci")].tolist() == ["p3", "p6"]


def test_routes_carry_rows_and_the_columns_of_every_step(cell):
    cre, snps, loops, genes = cell
    t = (snps @ cre @ loops @ genes).collect(loci="id", loci_2="name", positions=[], records="gene_name")
    got = sorted(zip(t["id"], t["name"], t["gene_name"], t["score"]))
    # GENE_B's window chr1:10499-11500 lies on the p5 anchor of l2, so p2 (with rs2) loops to it
    assert got == [("rs2", "p2", "GENE_B", 3.0), ("rs3", "p3", "GENE_A", 5.0), ("rs4", "p6", "GENE_A", 1.0)]


def test_aggregates_filters_and_set_algebra(cell):
    cre, snps, loops, genes = cell
    per_gene = genes @ loops @ cre
    assert dict(zip(genes["gene_name"], per_gene.count())) == {"GENE_A": 2, "GENE_B": 1, "GENE_C": 0}
    score = per_gene.sum("score")
    assert score.tolist() == [6.0, 3.0, 0.0] and genes.top(1, score)["gene_name"].tolist() == ["GENE_A"]
    assert (cre & snps)["name"].tolist() == ["p1", "p2", "p3", "p6"]
    assert (cre - snps)["name"].tolist() == ["p4", "p5", "p7"]
    looped = cre & cre @ loops
    assert (looped - (cre & snps))["name"].tolist() == ["p5", "p7"]
    assert (looped & cre.where("chrom == 'chr2'"))["name"].tolist() == ["p6", "p7"]
    assert (cre.where(name="p4") | cre.where(name="p1"))["name"].tolist() == ["p4", "p1"]

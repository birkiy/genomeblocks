"""Expression tables (page 03) and the quantification readers (page 09,
``genomeblocks.expression``): every reader gives the layers its format holds,
the id rules line rows up with a Genes / Loci table, transcripts summarise to
genes as tximport does, normalisation matches edgeR / DESeq2, held arrays are
read-only, and the table round-trips through save / load."""
from __future__ import annotations

import bz2
import gzip
import json
import os
import re
import warnings
import zipfile

import numpy as np
import pandas as pd
import pytest

from conftest import (RNASEQ_GENES, RNASEQ_SAMPLES, requires, rnaseq_gene_counts,
                      rnaseq_matrices)
import genomeblocks.expression as gx
from genomeblocks import Expression, Genes, Loci

# ── reference numbers computed in R on the fixture files ───────────────────────
# tximport 1.34.0: tximport(files, type="salmon", tx2gene, countsFromAbundance=..., ignoreTxVersion=TRUE,
# ignoreAfterBar=TRUE); columns WT_1, WT_2, WT_3, KO_1, KO_2, KO_3
TXI_LENGTH = [[1872.40793201, 1807.39795918, 1900.23360965, 2234.000832640, 2293.407968390, 2229.88888889],
              [620.0, 625.0, 630.0, 629.931016637, 629.931016637, 645.0],       # KO_1 / KO_2: geometric mean of the rest
              [9632.5] * 6]                                                     # nothing anywhere: plain mean
TXI_ABUNDANCE = [[136548.565197, 156753.156283, 149512.845307, 845421.215147, 871233.755131, 309956.721807],
                 [824756.827678, 793282.937333, 822351.946362, 0.0, 0.0, 623464.682166],
                 [0.0] * 6]
TXI_SCALED_TPM = [[63.920222225, 72.5987035945, 73.8437757624, 300.0, 310.0, 144.44834178],
                  [386.079777775, 367.4012964055, 406.1562242376, 0.0, 0.0, 290.55165822],
                  [0.0] * 6]
TXI_LENGTH_SCALED_TPM = [[157.866049144, 172.516506308, 178.762211502, 300.0, 310.0, 269.139551437],
                         [292.133950856, 267.483493692, 301.237788498, 0.0, 0.0, 165.860448563],
                         [0.0] * 6]

# a 20 x 6 count matrix (negative binomial, seeded; one all-zero row, zeros in some samples)
MATRIX20 = [
    [124, 219, 67, 132, 163, 176], [26, 41, 8, 18, 22, 31], [93, 360, 220, 235, 145, 583], [0, 0, 0, 0, 0, 0],
    [2, 13, 2, 3, 5, 15], [7, 14, 7, 14, 22, 18], [102, 52, 49, 141, 71, 184], [0, 0, 0, 52, 126, 343],
    [153, 104, 68, 113, 72, 114], [58, 69, 17, 59, 28, 108], [283, 682, 271, 497, 220, 752],
    [344, 190, 263, 286, 139, 565], [154, 0, 95, 84, 70, 169], [403, 224, 277, 606, 430, 1055],
    [150, 85, 100, 179, 131, 203], [22, 61, 15, 67, 23, 52], [154, 82, 75, 196, 162, 273], [25, 30, 28, 20, 10, 57],
    [254, 261, 159, 579, 279, 809], [55, 105, 73, 238, 42, 118],
]
# edgeR 4.4.0: calcNormFactors(DGEList(x))$samples$norm.factors
EDGER_TMM = [0.992391291459, 1.234910059062, 0.963966821255, 0.985796821890, 1.049536654095, 0.818153168846]
# edgeR: cpm(calcNormFactors(y), log=TRUE, prior.count=2) rows g1, g4, g8
EDGER_LOGCPM_TMM = {0: [15.67938415772, 16.07439852647, 15.26476396245, 15.23922837512, 16.14534005573, 15.24637043622],
                    3: [9.40645206712] * 6,
                    7: [9.40645206712, 9.40645206712, 9.40645206712, 13.93369987355, 15.77785279884, 16.19668789611]}
# edgeR: cpm(y)[1, ] (no normalisation factors)
EDGER_CPM_G1 = [51473.640514736, 84490.74074074, 37346.71125975, 37510.656436488, 75462.96296296, 31288.88888889]
# edgeR: filterByExpr(y, group=WT/KO) and filterByExpr(x) (no group)
EDGER_FILTER_GROUP = [1, 1, 1, 0, 0, 0, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1]
EDGER_FILTER_NOGROUP = [1, 1, 1, 0, 0, 0, 1, 0, 1, 1, 1, 1, 0, 1, 1, 1, 1, 1, 1, 1]
# DESeq2 1.46.0: estimateSizeFactorsForMatrix(x)
DESEQ2_SIZE_FACTORS = [0.924202879550, 1.179665237662, 0.560282189486, 1.230718449121, 0.802741783002, 1.922092948553]

# ── small hand-written inputs ──────────────────────────────────────────────────

#: versioned GENCODE-like annotation: a PAR_Y copy of ENSG2 with the same gene name, and a gene (ENSG3) whose
#: transcript no input below quantifies
VGTF = """\
chr1\tx\tgene\t1001\t2000\t.\t+\t.\tgene_id "ENSG1.4"; gene_name "Alpha";
chr1\tx\ttranscript\t1001\t2000\t.\t+\t.\tgene_id "ENSG1.4"; transcript_id "ENST1.1"; gene_name "Alpha";
chr1\tx\texon\t1001\t2000\t.\t+\t.\tgene_id "ENSG1.4"; transcript_id "ENST1.1";
chr1\tx\ttranscript\t1501\t2000\t.\t+\t.\tgene_id "ENSG1.4"; transcript_id "ENST1b.2"; gene_name "Alpha";
chr1\tx\texon\t1501\t2000\t.\t+\t.\tgene_id "ENSG1.4"; transcript_id "ENST1b.2";
chrX\tx\tgene\t5001\t6000\t.\t-\t.\tgene_id "ENSG2.2"; gene_name "Beta";
chrX\tx\ttranscript\t5001\t6000\t.\t-\t.\tgene_id "ENSG2.2"; transcript_id "ENST2.1"; gene_name "Beta";
chrX\tx\texon\t5001\t6000\t.\t-\t.\tgene_id "ENSG2.2"; transcript_id "ENST2.1";
chrY\tx\tgene\t5001\t6000\t.\t-\t.\tgene_id "ENSG2.2_PAR_Y"; gene_name "Beta";
chrY\tx\ttranscript\t5001\t6000\t.\t-\t.\tgene_id "ENSG2.2_PAR_Y"; transcript_id "ENST2.1_PAR_Y"; gene_name "Beta";
chrY\tx\texon\t5001\t6000\t.\t-\t.\tgene_id "ENSG2.2_PAR_Y"; transcript_id "ENST2.1_PAR_Y";
chr2\tx\tgene\t9001\t9500\t.\t+\t.\tgene_id "ENSG3.1"; gene_name "Gamma";
chr2\tx\ttranscript\t9001\t9500\t.\t+\t.\tgene_id "ENSG3.1"; transcript_id "ENST3.1"; gene_name "Gamma";
chr2\tx\texon\t9001\t9500\t.\t+\t.\tgene_id "ENSG3.1"; transcript_id "ENST3.1";
"""
VG_IDS = ["ENSG1.4", "ENSG2.2", "ENSG2.2_PAR_Y", "ENSG3.1"]
VG_NAMES = ["Alpha", "Beta", "Beta", "Gamma"]
VG_TX = ["ENST1.1", "ENST1b.2", "ENST2.1", "ENST2.1_PAR_Y", "ENST3.1"]

SALMON_HEAD = "Name\tLength\tEffectiveLength\tTPM\tNumReads\n"
#: sample s1: rates 40/800, 40/1600, 10/400 = .05, .025, .025 -> TPM 5e5, 2.5e5, 2.5e5
SALMON_S1 = SALMON_HEAD + ("ENST1.1\t1000\t800\t500000\t40\n"
                           "ENST1b.2\t2000\t1600\t250000\t40\n"
                           "ENST2.1\t500\t400\t250000\t10\n")
#: sample s2 lists the features in another order, lacks ENST2.1 and adds ENST9.1 (not in VGTF)
SALMON_S2 = SALMON_HEAD + ("ENST1b.2\t2000\t1000\t200000\t20\n"
                           "ENST9.1\t300\t200\t500000\t10\n"
                           "ENST1.1\t1000\t1000\t300000\t30\n")
KALLISTO = ("target_id\tlength\teff_length\test_counts\ttpm\n"
            "ENST1.1\t1000\t800\t40\t500000\n"
            "ENST1b.2\t2000\t1600\t40\t250000\n"
            "ENST2.1\t500\t400\t10\t250000\n")
RSEM_ISOFORMS = ("transcript_id\tgene_id\tlength\teffective_length\texpected_count\tTPM\tFPKM\tIsoPct\n"
                 "ENST1.1\tENSG1.4\t1000\t800\t40.00\t500000.00\t0\t100\n"
                 "ENST2.1\tENSG2.2\t500\t400\t10.00\t500000.00\t0\t100\n")
RSEM_GENES = ("gene_id\ttranscript_id(s)\tlength\teffective_length\texpected_count\tTPM\tFPKM\n"
              "ENSG1.4\tENST1.1\t1000\t800\t40.00\t500000.00\t0\n"
              "ENSG2.2\tENST2.1\t500\t400\t10.00\t500000.00\t0\n")
FEATURECOUNTS = ("# Program:featureCounts v2.0.6; Command:\"featureCounts\" \"-a\" \"genes.gtf\"\n"
                 "Geneid\tChr\tStart\tEnd\tStrand\tLength\tbam/A.sorted.bam\tB.bam\n"
                 "ENSG1.4\tchr1\t1001\t2000\t+\t1000\t5\t6\n"
                 "ENSG2.2\tchrX\t5001\t6000\t-\t1000\t7\t8\n")
#: reverse-stranded library: gene rows forward 7, reverse 143 (summary rows do not change the call)
STAR_REVERSE = ("N_unmapped\t10\t10\t10\nN_multimapping\t5\t5\t5\nN_noFeature\t3\t30\t4\nN_ambiguous\t1\t0\t1\n"
                "ENSG1.4\t100\t5\t95\nENSG2.2\t50\t2\t48\n")
#: unstranded library: neither strand has twice the reads of the other
STAR_UNSTRANDED = ("N_unmapped\t10\t10\t10\nN_multimapping\t5\t5\t5\nN_noFeature\t3\t3\t3\nN_ambiguous\t1\t1\t1\n"
                   "ENSG1.4\t100\t50\t50\nENSG2.2\t50\t25\t25\n")
HTSEQ = ("ENSG1.4\t12\nENSG2.2\t3\n__no_feature\t20\n__ambiguous\t5\n__too_low_aQual\t0\n__not_aligned\t1000\n"
         "__alignment_not_unique\t50\n")
HPA = ("Gene\tGene name\tTissue\tTPM\tpTPM\tnTPM\n"
       "ENSG1\tAlpha\tliver\t1.0\t1.1\t10.0\n"
       "ENSG1\tAlpha\tlung\t2.0\t2.1\t20.0\n"
       "ENSG2\tBeta\tliver\t3.0\t3.1\t30.0\n")
HPA_NCPM = ("Gene\tGene name\tCell type\tnCPM\n"
            "ENSG1\tAlpha\tB-cells\t4.0\n"
            "ENSG2\tBeta\tT-cells\t5.0\n")


def write(path, text):
    path.parent.mkdir(parents=True, exist_ok=True)
    if str(path).endswith(".gz"):
        with gzip.open(path, "wt") as f:
            f.write(text)
    else:
        path.write_text(text)
    return path


def in_order(E):
    """Samples in WT_1..KO_3 order whatever order the files were read in."""
    return E.take_samples(RNASEQ_SAMPLES)


def quiet(fn, *args, **kw):
    """Call ``fn`` with numpy's all-NaN RuntimeWarnings silenced (the page allows them)."""
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        return fn(*args, **kw)


@pytest.fixture
def vg(tmp_path):
    return Genes.make(str(write(tmp_path / "v.gtf", VGTF)))


@pytest.fixture
def vgE(vg):
    """Gene-level table on ``vg``: a PAR_Y id, a versioned id, a bare id and an unknown id."""
    df = pd.DataFrame({"id": ["ENSG2.5_PAR_Y", "ENSG2.7", "ENSG1", "ENSG9.1"],
                       "a": [1.0, 2.0, 3.0, 4.0], "b": [5.0, 6.0, 7.0, 8.0]})
    return Expression.from_frame(df, genes=vg, verbose=False)


@pytest.fixture
def matrix20():
    df = pd.DataFrame(np.array(MATRIX20), columns=RNASEQ_SAMPLES)
    df.insert(0, "gene", [f"g{i + 1}" for i in range(20)])
    return Expression.from_frame(df, verbose=False)


def small(**kw):
    """Unaligned 3 x 2 table built by hand."""
    layers = kw.pop("layers", None) or {"counts": np.array([[1.0, 2.0], [3.0, 4.0], [5.0, 6.0]])}
    return Expression(layers, kw.pop("samples", ["a", "b"]), ids=kw.pop("ids", ["x", "y", "z"]), **kw)


# ── genomeblocks.expression.sniff_format ───────────────────────────────────────

def test_sniff_format_fixture_layouts(rnaseq_dir):
    d = rnaseq_dir
    assert gx.sniff_format(d / "salmon/WT_1/quant.sf")["format"] == "salmon"
    assert gx.sniff_format(d / "kallisto/WT_1/abundance.tsv") == {"format": "kallisto", "header": True, "skip": 0,
                                                                 "sep": "\t", "level": "transcript"}
    assert gx.sniff_format(d / "rsem/WT_1.isoforms.results")["level"] == "transcript"
    assert gx.sniff_format(d / "rsem/WT_1.genes.results")["level"] == "gene"
    assert gx.sniff_format(d / "counts.featureCounts.txt") == {"format": "featurecounts", "header": True, "skip": 1,
                                                              "sep": "\t", "level": None}
    star = gx.sniff_format(d / "star/WT_1.ReadsPerGene.out.tab")
    assert star["format"] == "star" and star["header"] is False
    htseq = gx.sniff_format(d / "htseq/WT_1.counts.txt")
    assert htseq["format"] == "htseq" and htseq["header"] is False
    assert gx.sniff_format(d / "nfcore/salmon.merged.gene_counts.tsv") == {"format": "matrix", "header": True,
                                                                         "skip": 0, "sep": "\t", "level": "gene"}
    assert gx.sniff_format(d / "by_name.csv")["sep"] == ","


def test_sniff_format_header_variants(tmp_path):
    f = gx.sniff_format
    s = f(write(tmp_path / "g1/quant.genes.sf", SALMON_S1))
    assert s["format"] == "salmon" and s["level"] == "gene"
    assert f(write(tmp_path / "k/abundance.tsv.gz", KALLISTO))["format"] == "kallisto"
    fc = f(write(tmp_path / "fc.txt", FEATURECOUNTS.split("\n", 1)[1]))          # no '# Program' line
    assert fc["format"] == "featurecounts" and fc["skip"] == 0
    cut = f(write(tmp_path / "cut.txt", FEATURECOUNTS.split("\n", 1)[0] + "\nGeneid\tA\tB\nG1\t1\t2\nG2\t3\t4\n"))
    assert cut["format"] == "matrix" and cut["skip"] == 1                         # cut -f1,7- of a featureCounts table
    t = gx.read_table(tmp_path / "cut.txt")
    assert t.samples == ["A", "B"] and t.layers["counts"].tolist() == [[1.0, 2.0], [3.0, 4.0]]
    assert f(write(tmp_path / "x.ReadsPerGene.out.tab", STAR_UNSTRANDED))["format"] == "star"
    assert f(write(tmp_path / "h.counts.txt.gz", HTSEQ))["format"] == "htseq"
    assert f(write(tmp_path / "rsem/a.isoforms.results", RSEM_ISOFORMS))["format"] == "rsem"
    tx = f(write(tmp_path / "tx.tsv", "transcript_id\ta\tb\nENST1.1\t1\t2\n"))
    assert tx["format"] == "matrix" and tx["level"] == "transcript"
    # no header: the first line is all numbers after the id
    assert f(write(tmp_path / "nohead.tsv", "g1\t1\t2\ng2\t3\t4\n"))["header"] is False
    # separators: comma for .csv, else tab, else comma, else runs of whitespace (reported as " ")
    assert f(write(tmp_path / "m.csv", "gene_id,a,b\nG1,1,2\n"))["sep"] == ","
    assert f(write(tmp_path / "m.txt", "gene_id,a,b\nG1,1,2\n"))["sep"] == ","
    assert f(write(tmp_path / "w.txt", "gene_id  a   b\n  G1 1    2  \n"))["sep"] == " "
    # HPA long tables, by their header
    h = f(write(tmp_path / "rna_tissue_consensus.tsv", HPA))
    assert h["format"] == "hpa" and h["level"] == "gene"
    assert f(write(tmp_path / "rna_single_cell_type.tsv", HPA_NCPM))["format"] == "hpa"


def test_sniff_format_parquet_and_zip(tmp_path):
    import polars as pl
    p = tmp_path / "m.parquet"
    pl.DataFrame({"gene_id": ["G1", "G2"], "gene_name": ["A", "B"], "s1": [1, 2], "s2": [3, 4]}).write_parquet(p)
    s = gx.sniff_format(p)
    assert s["format"] == "matrix" and s["sep"] is None and s["level"] == "gene"
    z = tmp_path / "one.zip"
    with zipfile.ZipFile(z, "w") as zf:
        zf.writestr("abundance.tsv", KALLISTO)
    assert gx.sniff_format(z)["format"] == "kallisto"


def test_sniff_format_errors(tmp_path):
    with pytest.raises(ValueError):
        gx.sniff_format(write(tmp_path / "empty.tsv", ""))
    with pytest.raises(ValueError):
        gx.sniff_format(write(tmp_path / "blank.tsv", "\n\n"))
    with pytest.raises(ValueError):                              # a featureCounts program line and nothing else
        gx.sniff_format(write(tmp_path / "fc.txt", FEATURECOUNTS.split("\n", 1)[0] + "\n"))
    with pytest.raises(ValueError):
        gx.sniff_format(write(tmp_path / "one.tsv", "gene_id\nG1\nG2\n"))
    z = tmp_path / "two.zip"
    with zipfile.ZipFile(z, "w") as zf:
        zf.writestr("a.tsv", "gene_id\ta\nG1\t1\n")
        zf.writestr("b.tsv", "gene_id\ta\nG1\t1\n")
    with pytest.raises(ValueError):
        gx.sniff_format(z)
    b = tmp_path / "m.tsv.bz2"
    b.write_bytes(bz2.compress(b"gene_id\ta\tb\nG1\t1\t2\n"))
    with pytest.raises(ValueError):
        gx.sniff_format(b)


# ── genomeblocks.expression.sample_name ────────────────────────────────────────

def test_sample_name():
    sn = gx.sample_name
    assert sn("run/WT_1/quant.sf") == "WT_1"
    assert sn("run/WT_1/quant.genes.sf") == "WT_1"
    assert sn("x/KO_2/abundance.tsv") == "KO_2"
    assert sn("star/KO_3.ReadsPerGene.out.tab") == "KO_3"
    assert sn("rsem/WT_2.isoforms.results") == "WT_2"
    assert sn("rsem/WT_2.genes.results") == "WT_2"
    assert sn("htseq/WT_1.counts.txt.gz") == "WT_1"
    assert sn("m/sampleA.csv") == "sampleA"
    assert sn("d/.txt") == ".txt"                         # never empty: returned whole


# ── genomeblocks.expression.read_table ─────────────────────────────────────────

def test_read_table_layers_per_format(tmp_path, capsys):
    def check(t, layers, n, samples, fmt):
        assert sorted(t.layers) == sorted(layers) and t.samples == samples and t.fmt == fmt
        for v in t.layers.values():
            assert v.dtype == np.float64 and v.shape == (n, len(samples))
        assert isinstance(t.ids, np.ndarray) and t.ids.dtype == object and len(t.ids) == n
        assert isinstance(t.notes, list)

    t = gx.read_table(write(tmp_path / "s1/quant.sf", SALMON_S1))
    check(t, ["counts", "tpm", "length"], 3, ["s1"], "salmon")
    assert t.ids.tolist() == ["ENST1.1", "ENST1b.2", "ENST2.1"] and t.level == "transcript"
    assert t.layers["counts"][:, 0].tolist() == [40, 40, 10]
    assert t.layers["length"][:, 0].tolist() == [800, 1600, 400]           # effective length
    assert t.layers["tpm"][:, 0].tolist() == [500000, 250000, 250000]
    t = gx.read_table(write(tmp_path / "k1/abundance.tsv", KALLISTO), sample="other")
    check(t, ["counts", "tpm", "length"], 3, ["other"], "kallisto")
    assert t.layers["counts"][:, 0].tolist() == [40, 40, 10] and t.layers["length"][:, 0].tolist() == [800, 1600, 400]
    t = gx.read_table(write(tmp_path / "rsem/r1.genes.results", RSEM_GENES))
    check(t, ["counts", "tpm", "length"], 2, ["r1"], "rsem")
    assert t.level == "gene" and t.layers["counts"][:, 0].tolist() == [40, 10]
    t = gx.read_table(write(tmp_path / "fc.txt", FEATURECOUNTS))
    check(t, ["counts", "length"], 2, ["A", "B"], "featurecounts")               # BAM suffixes stripped
    assert t.layers["counts"].tolist() == [[5, 6], [7, 8]] and t.layers["length"].tolist() == [[1000, 1000]] * 2
    t = gx.read_table(write(tmp_path / "h1.counts.txt", HTSEQ))
    check(t, ["counts"], 2, ["h1"], "htseq")
    assert t.ids.tolist() == ["ENSG1.4", "ENSG2.2"] and t.layers["counts"][:, 0].tolist() == [12, 3]
    assert t.notes                                                              # the dropped __ rows, as a note
    assert capsys.readouterr().out == ""


def test_read_table_star_strand(tmp_path):
    rev = write(tmp_path / "r.ReadsPerGene.out.tab", STAR_REVERSE)
    t = gx.read_table(rev)
    assert t.fmt == "star" and t.samples == ["r"] and t.ids.tolist() == ["ENSG1.4", "ENSG2.2"]   # N_* rows dropped
    assert t.layers["counts"][:, 0].tolist() == [95, 48] and "reverse" in " ".join(t.notes)
    assert gx.read_table(rev, strand="none").layers["counts"][:, 0].tolist() == [100, 50]
    assert gx.read_table(rev, strand="unstranded").layers["counts"][:, 0].tolist() == [100, 50]
    assert gx.read_table(rev, strand="forward").layers["counts"][:, 0].tolist() == [5, 2]
    assert gx.read_table(rev, strand="yes").layers["counts"][:, 0].tolist() == [5, 2]
    assert gx.read_table(rev, strand="reverse").layers["counts"][:, 0].tolist() == [95, 48]
    uns = write(tmp_path / "u.ReadsPerGene.out.tab", STAR_UNSTRANDED)
    assert gx.read_table(uns).layers["counts"][:, 0].tolist() == [100, 50]
    with pytest.raises(ValueError):
        gx.read_table(rev, strand="sideways")


def test_read_table_hpa(tmp_path):
    t = gx.read_table(write(tmp_path / "rna_celline.tsv", HPA))
    assert t.fmt == "hpa" and t.level == "gene" and list(t.layers) == ["ntpm"]      # TPM, pTPM ignored
    assert t.ids.tolist() == ["ENSG1", "ENSG2"] and t.names.tolist() == ["Alpha", "Beta"]
    assert t.samples == ["liver", "lung"]
    np.testing.assert_array_equal(t.layers["ntpm"], [[10.0, 20.0], [30.0, np.nan]])
    t = gx.read_table(write(tmp_path / "rna_single_cell_type.tsv", HPA_NCPM))
    assert list(t.layers) == ["ncpm"] and t.samples == ["B-cells", "T-cells"]
    np.testing.assert_array_equal(t.layers["ncpm"], [[4.0, np.nan], [np.nan, 5.0]])
    rep = HPA + "ENSG1\tAlpha\tliver\t9.0\t9.0\t99.0\n"
    with pytest.raises(ValueError, match="ENSG1") as e:
        gx.read_table(write(tmp_path / "rep.tsv", rep))
    assert "liver" in str(e.value) and re.search(r"\b1\b", str(e.value))


def test_read_table_matrix_parsing_rules(tmp_path, capsys):
    # rows longer than the header are cut; missing trailing fields and unparseable numbers are NaN
    t = gx.read_table(write(tmp_path / "ragged.tsv", "gene_id\ta\tb\nG1\t1\t2\t99\nG2\t3\nG3\tNA\t6\n"))
    np.testing.assert_array_equal(t.layers["counts"], [[1, 2], [3, np.nan], [np.nan, 6]])
    # quotes are not interpreted: a quoted number is NaN, a quoted id keeps its quotes
    t = gx.read_table(write(tmp_path / "quoted.tsv", 'gene_id\ta\n"G1"\t"5"\nG2\t2\nG3\t3\n'))
    assert t.ids.tolist() == ['"G1"', "G2", "G3"]
    np.testing.assert_array_equal(t.layers["counts"][:, 0], [np.nan, 2, 3])
    # whitespace-separated: runs of spaces are one separator, ends stripped
    t = gx.read_table(write(tmp_path / "ws.txt", "gene_id  a   b\n  G1 1    2  \nG2 3 4\n"))
    assert t.samples == ["a", "b"] and t.layers["counts"].tolist() == [[1, 2], [3, 4]]
    # a length column becomes a length layer, known non-sample columns are ignored, a text column is a note
    with warnings.catch_warnings():
        warnings.simplefilter("error")                          # read_table never warns
        t = gx.read_table(write(tmp_path / "m.tsv", "gene_id\tchr\tstart\tlength\tnote\ta\tb\n"
                                                     "G1\tchr1\t10\t100\tx\t1\t2\nG2\tchr1\t20\t200\ty\t3\t4\n"))
    assert t.samples == ["a", "b"] and sorted(t.layers) == ["counts", "length"]
    assert t.layers["length"].tolist() == [[100, 100], [200, 200]] and t.notes
    assert capsys.readouterr().out == ""
    with pytest.raises(ValueError):
        gx.read_table(write(tmp_path / "text.tsv", "gene_id\tnote\nG1\tx\nG2\ty\n"))


@pytest.mark.parametrize("fname, layer", [("salmon.merged.gene_tpm.tsv", "tpm"),
                                          ("salmon.merged.gene_counts.tsv", "counts"),
                                          ("salmon.merged.gene_counts_length_scaled.tsv", "counts_length_scaled"),
                                          ("salmon.merged.gene_counts_scaled.tsv", "counts_scaled"),
                                          ("genes_fpkm.tsv", "fpkm"),
                                          ("matrix.tsv", "counts")])
def test_read_table_matrix_layer_named_from_file(tmp_path, fname, layer):
    t = gx.read_table(write(tmp_path / fname, "gene_id\tgene_name\ta\tb\nG1\tA\t1\t2\nG2\tB\t3\t4\n"))
    assert list(t.layers) == [layer] and t.names.tolist() == ["A", "B"] and t.level == "gene"


def test_read_table_parquet_and_zip(tmp_path):
    import polars as pl
    p = tmp_path / "salmon.merged.gene_tpm.parquet"
    pl.DataFrame({"gene_id": ["G1", "G2"], "gene_name": ["A", "B"], "s1": [1, 2], "s2": [3, 4]}).write_parquet(p)
    t = gx.read_table(p)
    assert list(t.layers) == ["tpm"] and t.samples == ["s1", "s2"] and t.layers["tpm"].tolist() == [[1, 3], [2, 4]]
    z = tmp_path / "bundle.zip"
    with zipfile.ZipFile(z, "w") as zf:                        # the member's name stands for the archive's
        zf.writestr("salmon.merged.gene_counts_scaled.tsv", "gene_id\ta\nG1\t7\n")
    t = gx.read_table(z)
    assert list(t.layers) == ["counts_scaled"] and t.layers["counts_scaled"].tolist() == [[7]]


# ── Expression.make ───────────────────────────────────────────────────────────

def test_make_every_format_holds_the_same_numbers(rnaseq_dir, genes):
    d = rnaseq_dir
    gc = rnaseq_gene_counts()
    tx_counts, eff, tpm = rnaseq_matrices()
    sources = {
        "salmon": (str(d / "salmon/*/quant.sf"), ["counts", "tpm", "length"]),
        "kallisto": (str(d / "kallisto/*/abundance.tsv"), ["counts", "tpm", "length"]),
        "rsem isoforms": (str(d / "rsem/*.isoforms.results"), ["counts", "tpm", "length"]),
        "rsem genes": (str(d / "rsem/*.genes.results"), ["counts", "tpm", "length"]),
        "featureCounts": (str(d / "counts.featureCounts.txt"), ["counts", "length"]),
        "STAR": (str(d / "star/*.ReadsPerGene.out.tab"), ["counts"]),
        "HTSeq": (str(d / "htseq/*.counts.txt"), ["counts"]),
        "nf-core": ([str(d / "nfcore/salmon.merged.gene_counts.tsv"), str(d / "nfcore/salmon.merged.gene_tpm.tsv")],
                    ["counts", "tpm"]),
    }
    for name, (src, layers) in sources.items():
        E = in_order(Expression.make(src, genes=genes, how="counts", verbose=False))
        assert E.level == "gene" and len(E) == 3 and E.n_samples == 6, name
        assert list(E.layers) == layers, name
        for k in layers:
            assert E.layers[k].dtype == np.float64 and not E.layers[k].flags.writeable, name
        assert E.ids.tolist() == list(RNASEQ_GENES) and E.names.tolist() == list(RNASEQ_GENES.values()), name
        np.testing.assert_allclose(E.counts, gc, rtol=1e-6, err_msg=name)
        assert not E.missing.any(), name
        assert E.sample_names == RNASEQ_SAMPLES
    # transcript level: the four GTF transcripts, the spike-in dropped; the pipe header of T2 cut
    E = in_order(Expression.make(str(d / "salmon/*/quant.sf"), genes=genes, level="transcript", verbose=False))
    assert E.level == "transcript" and E.ids.tolist() == ["T1", "T1b", "T2", "T3"]
    assert E.names.tolist() == ["GENE_A", "GENE_A", "GENE_B", "GENE_C"]
    np.testing.assert_allclose(E.counts, tx_counts[:4])
    np.testing.assert_allclose(E.tpm, tpm[:4], rtol=1e-6)
    np.testing.assert_allclose(E.length, eff[:4])
    assert E.unmatched.tolist() == ["ERCC-00002"]


def test_make_sources_names_and_provenance(rnaseq_dir):
    d = rnaseq_dir
    # a dict names the samples and fixes their order; a list keeps its order; a glob is sorted by path
    E = Expression.make({f"s{j}": str(d / f"salmon/{s}/quant.sf") for j, s in enumerate(RNASEQ_SAMPLES)},
                        verbose=False)
    assert E.sample_names == [f"s{j}" for j in range(6)] and E.rows is None and E.level == "transcript"
    assert len(E) == 5 and E.ids[-1] == "ERCC-00002"
    E = Expression.make([str(d / f"salmon/{s}/quant.sf") for s in RNASEQ_SAMPLES[::-1]], verbose=False)
    assert E.sample_names == RNASEQ_SAMPLES[::-1]
    E = Expression.make(str(d / "salmon/*/quant.sf"), verbose=False)
    assert E.sample_names == sorted(RNASEQ_SAMPLES)
    assert E.meta["format"] == "salmon" and "sources" in E.meta and E.filename == str(d / "salmon")
    one = d / "counts.featureCounts.txt"
    E = Expression.make(str(one), verbose=False)
    assert E.filename == str(one) and E.meta["format"] == "featurecounts"
    assert E.sample_names == RNASEQ_SAMPLES                      # bam/WT_1.sorted.bam -> WT_1
    assert E.layers["length"][:, 0].tolist() == [1800, 800, 9800] and E.rows is None and E.level is None
    assert isinstance(E.samples, pd.DataFrame) and E.samples.index.name == "sample" and E.samples.shape[1] == 0
    E = Expression.make(str(one), sample_names=list("abcdef"), verbose=False)
    assert E.sample_names == list("abcdef")
    with pytest.raises(ValueError):
        Expression.make(str(one), sample_names=["a"], verbose=False)
    E = Expression.make([str(d / f"htseq/{s}.counts.txt") for s in RNASEQ_SAMPLES[:2]], sample_names=["p", "q"],
                        verbose=False)
    assert E.sample_names == ["p", "q"] and E.counts[:, 0].tolist() == rnaseq_gene_counts()[:, 0].tolist()


def test_make_star_strand(rnaseq_dir, genes):
    gc = rnaseq_gene_counts()
    star = str(rnaseq_dir / "star/*.ReadsPerGene.out.tab")
    np.testing.assert_array_equal(in_order(Expression.make(star, genes=genes, verbose=False)).counts, gc)
    np.testing.assert_array_equal(in_order(Expression.make(star, genes=genes, strand="reverse", verbose=False)).counts,
                                  gc)
    np.testing.assert_array_equal(in_order(Expression.make(star, genes=genes, strand="none", verbose=False)).counts,
                                  gc + 7)
    np.testing.assert_array_equal(in_order(Expression.make(star, genes=genes, strand="forward", verbose=False)).counts,
                                  gc // 20)
    with pytest.raises(ValueError):
        Expression.make(star, strand="sideways", verbose=False)


def test_make_prints_one_line(rnaseq_dir, genes, capsys):
    d = rnaseq_dir
    Expression.make(str(d / "star/*.ReadsPerGene.out.tab"), verbose=True)
    out = capsys.readouterr().out.strip().splitlines()
    assert len(out) == 1 and out[0].startswith("[INFO]") and "reverse" in out[0]   # the STAR column picked
    Expression.make(str(d / "htseq/*.counts.txt"), verbose=True)
    out = capsys.readouterr().out.strip().splitlines()
    assert len(out) == 1 and out[0].startswith("[INFO]")
    Expression.make(str(d / "counts.featureCounts.txt"), genes=genes, verbose=True)   # align adds its own line
    out = capsys.readouterr().out.strip().splitlines()
    assert len(out) == 2 and all(line.startswith("[INFO]") for line in out)
    Expression.make(str(d / "counts.featureCounts.txt"), genes=genes, verbose=False)
    assert capsys.readouterr().out == ""


def test_make_union_of_per_sample_files(tmp_path, vg):
    a = write(tmp_path / "s1/quant.sf", SALMON_S1)
    b = write(tmp_path / "s2/quant.sf", SALMON_S2)
    with pytest.warns(UserWarning) as rec:
        E = Expression.make([str(a), str(b)], verbose=False)
    msg = " ".join(str(w.message) for w in rec if issubclass(w.category, UserWarning))
    assert re.search(r"\b4\b", msg) and re.search(r"\b2\b", msg)     # union of 4 ids, both files lack one
    assert E.sample_names == ["s1", "s2"]
    assert E.ids.tolist() == ["ENST1.1", "ENST1b.2", "ENST2.1", "ENST9.1"]        # first-seen order
    np.testing.assert_array_equal(E.counts, [[40, 30], [40, 20], [10, np.nan], [np.nan, 10]])
    np.testing.assert_array_equal(E.length, [[800, 1000], [1600, 1000], [400, np.nan], [np.nan, 200]])
    assert not E.missing.any()                                  # partial NaN rows are not missing
    # aligned to transcripts: rows in table order, the unknown id unmatched
    with pytest.warns(UserWarning):
        T = Expression.make({"s1": str(a), "s2": str(b)}, genes=vg, level="transcript", verbose=False)
    assert T.ids.tolist() == VG_TX and T.table is vg.transcripts and T.unmatched.tolist() == ["ENST9.1"]
    np.testing.assert_array_equal(T.counts, [[40, 30], [40, 20], [10, np.nan], [np.nan] * 2, [np.nan] * 2])
    assert T.missing.tolist() == [False, False, False, True, True]
    assert T.names.tolist() == ["Alpha", "Alpha", "Beta", "Beta", "Gamma"]


def test_make_new_readers(tmp_path):
    import polars as pl
    # whitespace-separated text
    E = Expression.make(str(write(tmp_path / "ws.txt", "gene_id  a   b\n  G1 1    2  \nG2 3 4\n")), verbose=False)
    assert E.sample_names == ["a", "b"] and E.counts.tolist() == [[1, 2], [3, 4]] and E.level == "gene"
    # parquet: column names recognised as a header line is
    p = tmp_path / "salmon.merged.gene_tpm.parquet"
    pl.DataFrame({"gene_id": ["G1", "G2"], "gene_name": ["A", "B"], "s1": [1, 2], "s2": [3, 4]}).write_parquet(p)
    E = Expression.make(str(p), verbose=False)
    assert list(E.layers) == ["tpm"] and E.tpm.tolist() == [[1, 3], [2, 4]] and E.names.tolist() == ["A", "B"]
    # a zip holding one per-sample file
    z = tmp_path / "k.zip"
    with zipfile.ZipFile(z, "w") as zf:
        zf.writestr("abundance.tsv", KALLISTO)
    E = Expression.make({"k": str(z)}, verbose=False)
    assert E.meta["format"] == "kallisto" and E.counts[:, 0].tolist() == [40, 40, 10]
    z2 = tmp_path / "two.zip"
    with zipfile.ZipFile(z2, "w") as zf:
        zf.writestr("first.tsv", "gene_id\ta\nG1\t1\n")
        zf.writestr("second.tsv", "gene_id\ta\nG1\t1\n")
    with pytest.raises(ValueError, match="second.tsv"):
        Expression.make(str(z2), verbose=False)
    # gzip text
    E = Expression.make({"h": str(write(tmp_path / "h.counts.txt.gz", HTSEQ))}, verbose=False)
    assert E.ids.tolist() == ["ENSG1.4", "ENSG2.2"] and E.counts[:, 0].tolist() == [12, 3]


def test_make_hpa(tmp_path, vg):
    E = Expression.make(str(write(tmp_path / "rna_tissue_consensus.tsv", HPA)), verbose=False)
    assert list(E.layers) == ["ntpm"] and E.level == "gene" and E.meta["format"] == "hpa"
    assert E.ids.tolist() == ["ENSG1", "ENSG2"] and E.names.tolist() == ["Alpha", "Beta"]
    assert E.sample_names == ["liver", "lung"] and E.default_layer == "ntpm"
    np.testing.assert_array_equal(E.X, [[10.0, 20.0], [30.0, np.nan]])
    A = Expression.make(str(tmp_path / "rna_tissue_consensus.tsv"), genes=vg, verbose=False)
    np.testing.assert_array_equal(A.X, [[10.0, 20.0], [30.0, np.nan], [np.nan] * 2, [np.nan] * 2])
    with pytest.raises(ValueError):
        Expression.make(str(write(tmp_path / "rep.tsv", HPA + "ENSG2\tBeta\tliver\t1\t1\t1\n")), verbose=False)


def test_make_several_matrices(rnaseq_dir, tmp_path):
    d = rnaseq_dir
    both = Expression.make([str(d / "nfcore/salmon.merged.gene_counts.tsv"),
                            str(d / "nfcore/salmon.merged.gene_tpm.tsv")], verbose=False)
    assert list(both.layers) == ["counts", "tpm"] and both.default_layer == "counts"
    np.testing.assert_allclose(both.counts, rnaseq_gene_counts(), rtol=1e-6)
    again = write(tmp_path / "copy/salmon.merged.gene_counts.tsv", (d / "nfcore/salmon.merged.gene_counts.tsv").read_text())
    twice = Expression.make([str(d / "nfcore/salmon.merged.gene_counts.tsv"), str(again)], verbose=False)
    keys = list(twice.layers)
    assert len(keys) == 2 and keys[0] == "counts" and keys[1].startswith("counts_")   # a repeated name: suffix _<k>
    write(tmp_path / "other.tsv", "gene_id\tgene_name\ta\tb\nG1\tx\t1\t2\nG2\ty\t3\t4\nG3\tz\t5\t6\n")
    with pytest.raises(ValueError):                              # other sample set
        Expression.make([str(d / "nfcore/salmon.merged.gene_counts.tsv"), str(tmp_path / "other.tsv")], verbose=False)
    write(tmp_path / "fewer.tsv", "gene_id\tgene_name\t" + "\t".join(RNASEQ_SAMPLES) + "\nG1\tx" + "\t1" * 6 + "\n")
    with pytest.raises(ValueError):                              # other features
        Expression.make([str(d / "nfcore/salmon.merged.gene_counts.tsv"), str(tmp_path / "fewer.tsv")], verbose=False)


def test_make_drops_text_columns_with_a_warning(rnaseq_dir, tmp_path):
    with warnings.catch_warnings():
        warnings.simplefilter("error", UserWarning)              # 'biotype' is a known column: no warning
        E = Expression.make(str(rnaseq_dir / "by_name.csv"), verbose=False)
    assert E.sample_names == RNASEQ_SAMPLES and E.ids.tolist() == ["GENE_A", "GENE_B"]
    with pytest.warns(UserWarning, match="note"):
        E = Expression.make(str(write(tmp_path / "m.tsv", "gene_id\tnote\ta\nG1\tx\t1\nG2\ty\t2\n")), verbose=False)
    assert E.sample_names == ["a"]


def test_make_errors(rnaseq_dir, tmp_path, vg, cre):
    d = rnaseq_dir
    with pytest.raises(FileNotFoundError):
        Expression.make(str(tmp_path / "nothing/*/quant.sf"), verbose=False)
    with pytest.raises(FileNotFoundError):
        Expression.make(str(tmp_path / "absent.tsv"), verbose=False)
    with pytest.raises(ValueError):
        Expression.make([], verbose=False)
    with pytest.raises(ValueError):                              # per-sample files mixed with matrices
        Expression.make([str(d / "nfcore/salmon.merged.gene_counts.tsv"), str(d / "salmon/WT_1/quant.sf")],
                        verbose=False)
    with pytest.raises(ValueError):                              # one column
        Expression.make(str(write(tmp_path / "one.tsv", "gene_id\nG1\nG2\n")), verbose=False)
    with pytest.raises(ValueError):                              # no numeric sample column
        Expression.make(str(write(tmp_path / "text.tsv", "gene_id\tnote\nG1\tx\n")), verbose=False)
    with pytest.raises(ValueError):                              # transcript input, gene level, no genes=
        Expression.make(str(d / "salmon/*/quant.sf"), level="gene", verbose=False)
    with pytest.raises(ValueError):                              # at most one of genes / loci
        Expression.make(str(d / "counts.featureCounts.txt"), genes=vg, loci=cre, verbose=False)
    with pytest.raises(TypeError):
        Expression.make(str(d / "counts.featureCounts.txt"), loci=cre.to_pandas(), verbose=False)
    with pytest.raises(TypeError):
        Expression.make(str(d / "counts.featureCounts.txt"), samples=42, verbose=False)
    with pytest.raises(KeyError):
        Expression.make(str(d / "counts.featureCounts.txt"),
                        samples=pd.DataFrame({"c": ["KO", "WT"]}, index=["KO_1", "WT_1"]), verbose=False)


def test_make_level_without_genes(rnaseq_dir):
    E = Expression.make(str(rnaseq_dir / "counts.featureCounts.txt"), level="gene", verbose=False)
    assert E.level == "gene" and E.rows is None
    E = Expression.make(str(rnaseq_dir / "salmon/*/quant.sf"), level="transcript", verbose=False)
    assert E.level == "transcript" and E.rows is None


def test_make_forwards_key_and_strict(tmp_path, vg):
    m = str(write(tmp_path / "m.tsv", "gene_id\ta\nAlpha\t1\nGamma\t2\n"))
    E = Expression.make(m, genes=vg, key="gene_name", verbose=False)
    np.testing.assert_array_equal(E.counts[:, 0], [1, np.nan, np.nan, 2])
    with pytest.raises(ValueError):                              # key forced to ids: nothing matches
        Expression.make(m, genes=vg, key="gene_id", verbose=False)
    s2 = str(write(tmp_path / "s2/quant.sf", SALMON_S2))
    T = Expression.make(s2, genes=vg, level="transcript", verbose=False)
    assert T.unmatched.tolist() == ["ENST9.1"]
    with pytest.raises(ValueError):                              # strict: ENST9.1 matches no transcript
        Expression.make(s2, genes=vg, level="transcript", strict=True, verbose=False)


def test_make_samples_sheet(rnaseq_dir, tmp_path):
    src = str(rnaseq_dir / "counts.featureCounts.txt")
    E = Expression.make(src, samples=str(rnaseq_dir / "samples.tsv"), verbose=False)
    assert E.samples.index.tolist() == RNASEQ_SAMPLES and E.samples.index.name == "sample"
    assert E.samples["condition"].tolist() == ["WT"] * 3 + ["KO"] * 3
    # a CSV sheet in another order with an extra row: reordered, extra row ignored; an integer column
    # with a missing value comes out float64
    rows = ["sample,dose"] + [f"{s},{j}" for j, s in enumerate(RNASEQ_SAMPLES[::-1])] + ["extra,9"]
    rows[1] = f"{RNASEQ_SAMPLES[-1]},"
    E = Expression.make(src, samples=str(write(tmp_path / "s.csv", "\n".join(rows) + "\n")), verbose=False)
    assert E.samples.index.tolist() == RNASEQ_SAMPLES and E.samples["dose"].dtype == np.float64
    np.testing.assert_array_equal(E.samples["dose"].to_numpy(), [5, 4, 3, 2, 1, np.nan])
    # a DataFrame: index = sample name, reordered
    meta = pd.DataFrame({"g": range(6)}, index=RNASEQ_SAMPLES[::-1])
    assert Expression.make(src, samples=meta, verbose=False).samples["g"].tolist() == [5, 4, 3, 2, 1, 0]


def test_samples_sheet_types_inferred_over_the_whole_file(tmp_path):
    names = [f"s{j}" for j in range(120)]
    df = pd.DataFrame({"gene": ["g1", "g2"], **{s: [1.0, 2.0] for s in names}})
    sheet = "sample\tdose\n" + "".join(f"{s}\t{j if j < 110 else j + 0.5}\n" for j, s in enumerate(names))
    E = Expression.from_frame(df, samples=str(write(tmp_path / "s.tsv", sheet)), verbose=False)
    assert E.samples["dose"].dtype == np.float64 and E.samples["dose"].iloc[-1] == 119.5


# ── Expression.from_frame ─────────────────────────────────────────────────────

def test_from_frame_column_roles():
    df = pd.DataFrame({"ID": ["G1", "G2", "G3"], "Gene_Symbol": ["A", "B", "C"], "chr": ["chr1"] * 3,
                       "start": [1, 2, 3], "end": [5, 6, 7], "strand": ["+"] * 3, "gene_type": ["pc"] * 3,
                       "eff_length": [100.0, 200.0, 300.0], "a": [1, 2, 3], "b": [4.0, 5.0, 6.0],
                       "c": ["1", "NA", "3"]})
    before = df.copy()
    with warnings.catch_warnings():
        warnings.simplefilter("error", UserWarning)               # known columns are ignored silently
        E = Expression.from_frame(df, verbose=False)
    pd.testing.assert_frame_equal(df, before)
    assert E.ids.tolist() == ["G1", "G2", "G3"] and E.names.tolist() == ["A", "B", "C"]
    assert E.sample_names == ["a", "b", "c"] and sorted(E.layers) == ["counts", "length"]
    np.testing.assert_array_equal(E.counts, [[1, 4, 1], [2, 5, np.nan], [3, 6, 3]])   # 'c': 2 of 3 numbers
    np.testing.assert_array_equal(E.length, [[100] * 3, [200] * 3, [300] * 3])
    assert E.meta["format"] == "frame" and E.rows is None and E.level is None
    with pytest.warns(UserWarning, match="notes"):
        E = Expression.from_frame({"id": ["g1", "g2"], "notes": ["x", "y"], "s": [1.0, 2.0]}, verbose=False)
    assert E.sample_names == ["s"]


def test_from_frame_arguments(vg):
    import polars as pl
    df = pl.DataFrame({"gene_id": ["ENSG1.4", "ENSG2.2", "ENSG3.1"], "label": ["Alpha", "Beta", "Gamma"],
                       "rank": [3.0, 2.0, 1.0], "s1": [1.0, 2.0, 3.0], "s2": [4.0, 5.0, 6.0]})
    E = Expression.from_frame(df, ids="label", names="label", layer="tpm", level="transcript", verbose=False)
    assert E.ids.tolist() == ["Alpha", "Beta", "Gamma"] and E.names.tolist() == ["Alpha", "Beta", "Gamma"]
    assert list(E.layers) == ["tpm"] and E.default_layer == "tpm" and E.level == "transcript"
    assert E.sample_names == ["rank", "s1", "s2"]                 # 'gene_id' is a known non-sample column
    E = Expression.from_frame(df.drop("label"), genes=vg, verbose=False)
    assert E.rows is vg and E.counts[:, 0].tolist()[:2] == [3.0, 2.0] and E.unmatched.tolist() == []
    E = Expression.from_frame({"symbol": ["Alpha", "Gamma"], "a": [1, 2]}, ids="symbol", genes=vg, verbose=False)
    np.testing.assert_array_equal(E.counts[:, 0], [1, np.nan, np.nan, 2])
    with pytest.raises(KeyError):
        Expression.from_frame(df, ids="nope", verbose=False)
    with pytest.raises(KeyError):
        Expression.from_frame(df, names="nope", verbose=False)
    with pytest.raises(TypeError):
        Expression.from_frame(42, verbose=False)
    with pytest.raises(ValueError):
        Expression.from_frame({"id": ["g1"], "note": ["x"]}, verbose=False)
    with pytest.raises(TypeError, match="Loci"):
        Expression.from_frame(df, loci="chr1:1-100", verbose=False)


def test_from_frame_prints_one_line(capsys):
    Expression.from_frame({"id": ["g1", "g2"], "s": [1.0, 2.0]}, verbose=True)
    out = capsys.readouterr().out.strip().splitlines()
    assert len(out) == 1 and out[0].startswith("[INFO]")


def test_from_frame_non_string_ids(tmp_path):
    import pyarrow as pa
    E = Expression.from_frame({"id": [1, 2], "s": [1.0, 2.0]}, verbose=False)
    assert not isinstance(E.ids[0], str) and E.ids[0] == 1
    with pytest.raises(pa.ArrowTypeError):
        E.to_arrow()
    with pytest.raises(pa.ArrowTypeError):
        E.to_polars()
    with pytest.raises(pa.ArrowTypeError):
        E.save(str(tmp_path / "e"))


# ── Expression.from_anndata ───────────────────────────────────────────────────

def _adata():
    import anndata as ad
    import scipy.sparse as sp
    X = np.array([[1.0, 2.0, 3.0, 4.0], [5.0, 6.0, 7.0, 8.0]])                  # 2 samples x 4 genes
    a = ad.AnnData(X=sp.csr_matrix(X), obs=pd.DataFrame({"cond": ["WT", "KO"]}, index=["s1", "s2"]),
                   var=pd.DataFrame({"gene_symbol": VG_NAMES}, index=VG_IDS))
    a.layers["tpm"] = X * 10
    a.layers["length"] = np.full((2, 4), 100.0)
    return a, X


@requires("anndata")
def test_from_anndata_layers_and_names():
    a, X = _adata()
    E = Expression.from_anndata(a, verbose=False)
    assert list(E.layers)[0] == "counts" and set(E.layers) == {"counts", "tpm", "length"}
    np.testing.assert_array_equal(E.counts, X.T)                  # sparse X densified, transposed
    np.testing.assert_array_equal(E.tpm, X.T * 10)
    assert E.ids.tolist() == VG_IDS and E.names.tolist() == VG_NAMES and E.sample_names == ["s1", "s2"]
    assert E.samples["cond"].tolist() == ["WT", "KO"] and E.rows is None and E.level is None
    assert not np.shares_memory(E.tpm, a.layers["tpm"]) and not E.tpm.flags.writeable
    E.samples["cond"] = ["x", "y"]                                 # obs was copied
    assert a.obs["cond"].tolist() == ["WT", "KO"] and a.layers["tpm"][0, 0] == 10.0
    assert Expression.from_anndata(a, level="gene", verbose=False).level == "gene"
    # layer=: the main matrix is that layer, under its own name; X is discarded
    T = Expression.from_anndata(a, layer="tpm", verbose=False)
    assert set(T.layers) == {"tpm", "length"} and T.default_layer == "tpm"
    np.testing.assert_array_equal(T.X, X.T * 10)
    with pytest.raises(KeyError):
        Expression.from_anndata(a, layer="nope", verbose=False)


@requires("anndata")
def test_from_anndata_naming_rules(vg):
    import anndata as ad
    foreign = ad.AnnData(X=np.ones((6, 3)), layers={"counts": np.full((6, 3), 2.0)})
    foreign.var_names = ["G1", "G2", "G3"]
    F = Expression.from_anndata(foreign, verbose=False)           # a 'counts' layer keeps its name, X becomes 'X'
    assert list(F.layers) == ["counts", "X"] and F.counts[0, 0] == 2.0 and F.layers["X"][0, 0] == 1.0
    assert F.names is None
    tagged = ad.AnnData(X=np.full((2, 3), 3.0), layers={"length": np.full((2, 3), 50.0)})
    tagged.var_names = ["G1", "G2", "G3"]
    tagged.uns["genomeblocks"] = {"X": "tpm", "level": "gene"}
    U = Expression.from_anndata(tagged, verbose=False)
    assert set(U.layers) == {"tpm", "length"} and U.level == "gene" and U.tpm[0, 0] == 3.0
    a, X = _adata()
    A = Expression.from_anndata(a, genes=vg, verbose=False)
    assert A.rows is vg and A.table is vg.genes and A.counts[:, 1].tolist() == [5, 6, 7, 8]
    with pytest.raises(TypeError, match="Loci"):
        Expression.from_anndata(a, loci=pd.DataFrame({"chrom": ["chr1"], "start": [0], "end": [1]}), verbose=False)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        dup = ad.AnnData(X=np.ones((2, 3)), obs=pd.DataFrame(index=["s", "s"]))
    with pytest.raises(ValueError):
        Expression.from_anndata(dup, verbose=False)


# ── Expression.__init__ and the class invariants ──────────────────────────────

def test_init_stores_read_only_arrays():
    from genomeblocks._props import Props
    w = np.array([[1.0, 2.0], [3.0, 4.0], [5.0, 6.0]])
    E = small(layers={"counts": w})
    assert isinstance(E.layers, Props) and E.layers["counts"].dtype == np.float64
    assert not np.shares_memory(E.counts, w) and w.flags.writeable    # a writable input is copied once
    w[0, 0] = 99.0
    assert E.counts[0, 0] == 1.0
    for write_into in (lambda: E.counts.__setitem__((0, 0), 7.0), lambda: E.X.__setitem__(slice(None), 0.0),
                       lambda: E.layers["counts"].__imul__(2)):
        with pytest.raises(ValueError):
            write_into()
    assert E.counts[0, 0] == 1.0
    r = np.array([[1.0, 2.0], [3.0, 4.0], [5.0, 6.0]])
    r.flags.writeable = False
    ids = np.array(["x", "y", "z"], dtype=object)
    ids.flags.writeable = False
    S = small(layers={"counts": r}, ids=ids, names=["A", "B", "C"])
    assert S.counts is r and S.ids is ids                          # read-only inputs of the target dtype are shared
    assert S.names.dtype == object and not S.names.flags.writeable and S.names.tolist() == ["A", "B", "C"]
    I = small(layers={"counts": np.array([[1, 2], [3, 4], [5, 6]])})
    assert I.counts.dtype == np.float64 and I.counts.tolist() == [[1, 2], [3, 4], [5, 6]]
    assert I.ids.dtype == object and not I.ids.flags.writeable
    assert len(I.unmatched) == 0 and not I.unmatched.flags.writeable
    with pytest.raises(ValueError):
        I.ids[0] = "q"
    U = small(unmatched=["u1", "u2"])
    assert U.unmatched.tolist() == ["u1", "u2"] and U.unmatched.dtype == object and not U.unmatched.flags.writeable


def test_layers_and_ids_are_replaced_not_edited():
    from genomeblocks._props import Props
    E = small()
    new = np.zeros((3, 2))
    E.layers["tpm"] = new                                          # writable: copied once and frozen
    assert E.layers["tpm"] is not new and new.flags.writeable and not E.layers["tpm"].flags.writeable
    new[0, 0] = 5.0
    assert E.layers["tpm"][0, 0] == 0.0
    r = np.ones((3, 2))
    r.flags.writeable = False
    E.layers["counts"] = r                                         # read-only float64: shared
    assert E.counts is r and E.X is r
    E.layers = {"counts": np.full((3, 2), 2.0)}
    assert isinstance(E.layers, Props) and not E.counts.flags.writeable and list(E.layers) == ["counts"]
    ids = np.array(["p", "q", "r"], dtype=object)
    E.ids = ids
    assert E.ids.tolist() == ["p", "q", "r"] and not E.ids.flags.writeable and ids.flags.writeable
    E.names = np.array(["P", "Q", "R"], dtype=object)
    assert not E.names.flags.writeable


def test_read_only_ids_and_names_are_shared_on_assignment():
    E = small()
    r = np.array(["p", "q", "r"], dtype=object)
    r.flags.writeable = False
    E.ids = r
    assert E.ids is r
    n = np.array(["P", "Q", "R"], dtype=object)
    n.flags.writeable = False
    E.names = n
    assert E.names is n
    E.names = None
    assert E.names is None


def test_derived_tables_hold_read_only_arrays(vgE, vg, rnaseq_dir, genes, tmp_path):
    """Every table a reader, constructor or method returns holds read-only layers, ids, names and unmatched."""
    tx = Expression.make(str(rnaseq_dir / "salmon/*/quant.sf"), genes=genes, level="transcript", verbose=False)
    vgE.save(str(tmp_path / "e"))
    tables = {"from_frame + align": vgE, "make": tx, "to_genes": tx.to_genes(verbose=False),
              "take": vgE.take([0, 2]), "take slice": vgE.take(slice(0, 2)), "take_samples": vgE.take_samples(["b"]),
              "E[mask]": vgE[[True, False, True, False]], "load": Expression.load(str(tmp_path / "e")),
              "load + align": Expression.load(str(tmp_path / "e"), genes=vg)}
    for what, T in tables.items():
        held = [*T.layers.values(), T.ids, T.unmatched] + ([T.names] if T.names is not None else [])
        for a in held:
            assert isinstance(a, np.ndarray) and not a.flags.writeable, what
        with pytest.raises(ValueError):
            T.X[0, 0] = -1.0
        with pytest.raises(ValueError):
            T.ids[0] = "q"


def test_init_samples_and_metadata():
    df = pd.DataFrame({"c": [1, 2]}, index=[10, 20])
    m = {"format": "x"}
    E = Expression({"counts": np.ones((1, 2))}, df, ids=["g"], meta=m, filename="f.tsv")
    assert E.samples is not df and E.sample_names == ["10", "20"] and E.samples.index.name == "sample"
    df.loc[10, "c"] = 9
    assert E.samples["c"].tolist() == [1, 2]
    assert E.meta == m and E.meta is not m and E.filename == "f.tsv"
    N = Expression({"counts": np.ones((1, 2))}, ["a", "b"], ids=["g"])
    assert N.samples.shape == (2, 0) and N.samples.index.tolist() == ["a", "b"]
    names = N.sample_names
    names.append("zzz")
    assert N.sample_names == ["a", "b"] and N.n_samples == 2 and N.shape == (1, 2) and N.columns == ["a", "b"]
    assert len(N) == 1 and N.names is None and N.level is None and N.rows is None and N.table is None


def test_init_default_layer_and_constants():
    assert gx.LEVELS == ("gene", "transcript", "loci")
    assert gx.HOW == ("counts", "scaled_tpm", "length_scaled_tpm")
    a, b = np.ones((1, 1)), np.full((1, 1), 2.0)
    E = Expression({"tpm": a, "counts": b}, ["s"], ids=["g"])
    assert E.default_layer == "counts" and E.X is E.counts
    E = Expression({"fpkm": a, "tpm": b}, ["s"], ids=["g"])
    assert E.default_layer == "fpkm" and E.X is E.layer("fpkm") and E.X[0, 0] == 1.0
    assert Expression.summary is Expression.describe


def test_init_rows(genes, cre):
    E = Expression({"counts": np.ones((3, 1))}, ["s"], ids=["G1", "G2", "G3"], rows=genes, level="gene")
    assert E.table is genes.genes and E.rows is genes
    E = Expression({"counts": np.ones((3, 1))}, ["s"], ids=["G1", "G2", "G3"], rows=genes)
    assert E.table is genes.genes
    T = Expression({"counts": np.ones((4, 1))}, ["s"], ids=["T1", "T1b", "T2", "T3"], rows=genes, level="transcript")
    assert T.table is genes.transcripts
    L = Expression({"counts": np.ones((len(cre), 1))}, ["s"], ids=cre.uid, rows=cre, level="loci")
    assert L.table is cre
    with pytest.raises(ValueError):
        Expression({"counts": np.ones((2, 1))}, ["s"], ids=["x", "y"], rows=genes, level="gene")
    with pytest.raises(ValueError):
        Expression({"counts": np.ones((3, 1))}, ["s"], ids=["T1", "T1b", "T2"], rows=genes, level="transcript")


@pytest.mark.parametrize("kw", [
    dict(layers={}),                                                            # no layer
    dict(layers={"counts": np.ones(3)}),                                        # default layer not 2-D
    dict(layers={"counts": np.ones((3, 2)), "tpm": np.ones((2, 2))}),           # shapes differ
    dict(ids=["x", "y"]),                                                       # len(ids) != n
    dict(names=["A"]),                                                          # len(names) != n
    dict(samples=["a"]),                                                        # len(samples) != m
    dict(samples=["a", "a"]),                                                   # duplicate sample names
    dict(samples=pd.DataFrame(index=["a", "a"])),
    dict(level="exon"),                                                         # not in LEVELS
])
def test_init_errors(kw):
    kw = dict(kw)
    layers = kw.pop("layers", {"counts": np.ones((3, 2))})
    args = dict(samples=["a", "b"], ids=["x", "y", "z"])
    args.update(kw)
    with pytest.raises(ValueError):
        Expression(layers, args.pop("samples"), **args)


# ── Expression.align ──────────────────────────────────────────────────────────

@pytest.fixture
def lc():
    """Four intervals; rows 0 and 1 differ only in strand."""
    return Loci.from_records([("chr1", 100, 200, "+"), ("chr1", 100, 200, "-"), ("chr1", 300, 400, "."),
                              ("chr2", 50, 80, ".")])


def test_align_version_rule_keeps_par_y(vgE, vg):
    E = vgE
    assert E.level == "gene" and E.rows is vg and E.table is vg.genes
    assert E.ids.tolist() == VG_IDS and E.names.tolist() == VG_NAMES
    # ENSG2.5_PAR_Y -> the PAR_Y row, ENSG2.7 -> the X row, bare ENSG1 -> ENSG1.4
    np.testing.assert_array_equal(E.counts, [[3, 7], [2, 6], [1, 5], [np.nan, np.nan]])
    assert E.unmatched.tolist() == ["ENSG9.1"] and E.missing.tolist() == [False, False, False, True]
    assert "key_rule" in E.meta and "rows" in E.meta


def test_align_rules(vg):
    # the rule matching most ids wins: exact gene_id matches one id, the version rule all three
    E = Expression.from_frame({"id": ["ENSG1.4", "ENSG2.9", "ENSG3.8"], "a": [1.0, 2.0, 3.0]}, genes=vg, verbose=False)
    np.testing.assert_array_equal(E.counts[:, 0], [1, 2, np.nan, 3])
    # several inputs on one row are summed
    E = Expression.from_frame({"id": ["ENSG1.5", "ENSG1.5", "ENSG2"], "a": [1.0, 2.0, 3.0], "b": [5.0, 6.0, 7.0]},
                              genes=vg, verbose=False)
    np.testing.assert_array_equal(E.counts, [[3, 11], [3, 7], [np.nan] * 2, [np.nan] * 2])
    # gene names: a repeated table name maps to its first row
    for key in ("auto", "gene_name"):
        E = Expression.from_frame({"sym": ["Beta", "Gamma"], "a": [1.0, 2.0]}, genes=vg, key=key, verbose=False)
        np.testing.assert_array_equal(E.counts[:, 0], [np.nan, 1, np.nan, 2])
    # GENCODE '|' headers, with and without a version, at transcript level
    T = Expression.from_frame({"id": ["ENST1.1|ENSG1.4|x|", "ENST2.9|ENSG2.2|y|"], "a": [1.0, 2.0]},
                              genes=vg, level="transcript", verbose=False)
    assert T.level == "transcript" and T.table is vg.transcripts and T.ids.tolist() == VG_TX
    np.testing.assert_array_equal(T.counts[:, 0], [1, np.nan, 2, np.nan, np.nan])
    assert T.names.tolist() == ["Alpha", "Alpha", "Beta", "Beta", "Gamma"]


def test_align_layers_on_one_row(vg):
    """Counts and TPM summed, length the TPM-weighted mean of the members (plain mean without abundance)."""
    U = Expression({"counts": [[1.0, 2.0], [3.0, 4.0]], "tpm": [[10.0, 0.0], [30.0, 0.0]],
                    "length": [[100.0, 100.0], [200.0, 300.0]]}, ["a", "b"], ids=["ENST1.1", "ENST1.7"])
    T = U.align(genes=vg, level="transcript", verbose=False)
    assert T.counts[0].tolist() == [4, 6] and T.tpm[0].tolist() == [40, 0]
    np.testing.assert_allclose(T.length[0], [(10 * 100 + 30 * 200) / 40, (100 + 300) / 2])
    assert np.isnan(T.length[1:]).all() and T.missing.tolist() == [False, True, True, True, True]


def test_align_transcripts_to_genes_by_hand(tmp_path, vg):
    """One salmon sample (rates .05, .025, .025): ENSG1.4 = ENST1.1 + ENST1b.2, ENSG2.2 = ENST2.1, the other two
    genes unquantified (NaN) -- their NaN must not zero the rescaled counts of the others."""
    U = Expression.make(str(write(tmp_path / "s1/quant.sf", SALMON_S1)), verbose=False)
    assert U.level == "transcript" and U.rows is None
    E = U.align(genes=vg, verbose=False)                         # default level gene, how length_scaled_tpm
    assert E.level == "gene" and E.table is vg.genes and E.meta["counts_from"] == "length_scaled_tpm"
    np.testing.assert_allclose(E.tpm[:, 0], [750000, 250000, np.nan, np.nan])
    np.testing.assert_allclose(E.length[:, 0], [(5e5 * 800 + 2.5e5 * 1600) / 7.5e5, 400, np.nan, np.nan])
    # length-scaled TPM: 7.5e5 * 1066.67 = 8e8 and 2.5e5 * 400 = 1e8, rescaled to the 90 summed counts
    np.testing.assert_allclose(E.counts[:, 0], [80, 10, np.nan, np.nan])
    # scaled TPM: 7.5e5 / 1e6 * 90 and 2.5e5 / 1e6 * 90
    np.testing.assert_allclose(U.align(genes=vg, how="scaled_tpm", verbose=False).counts[:, 0],
                               [67.5, 22.5, np.nan, np.nan])
    np.testing.assert_allclose(U.align(genes=vg, how="counts", verbose=False).counts[:, 0], [80, 10, np.nan, np.nan])
    assert E.missing.tolist() == [False, False, True, True]


def test_align_returns_a_new_table(vg, capsys):
    U = small(ids=["ENSG1", "ENSG2", "ENSG3"])
    A = U.align(genes=vg, verbose=True)
    out = capsys.readouterr().out.strip().splitlines()
    assert len(out) == 1 and out[0].startswith("[INFO]")
    assert U.rows is None and U.level is None and U.ids.tolist() == ["ENSG1", "ENSG2", "ENSG3"] and len(U) == 3
    assert not np.shares_memory(A.counts, U.counts) and A.samples is not U.samples
    np.testing.assert_array_equal(A.counts, [[1, 2], [3, 4], [np.nan] * 2, [5, 6]])
    B = A.align(genes=vg, how="magic", verbose=False)            # how is ignored when nothing is summarised
    np.testing.assert_array_equal(B.counts, A.counts)


def test_align_errors(vg, vgE, lc):
    U = small(ids=["ENSG1", "ENSG2", "ENSG3"])
    with pytest.raises(ValueError):
        U.align(verbose=False)
    with pytest.raises(ValueError):
        U.align(genes=vg, loci=lc, verbose=False)
    with pytest.raises(ValueError):
        U.align(genes=vg, level="exon", verbose=False)
    with pytest.raises(ValueError):
        vgE.align(genes=vg, level="transcript", verbose=False)    # gene-level table to transcripts
    with pytest.raises(ValueError):
        small(ids=["zzz", "yyy", "xxx"]).align(genes=vg, verbose=False)       # no id matches
    with pytest.raises(ValueError):
        small(ids=["ENSG1", "ENSG2", "ENSG9"]).align(genes=vg, strict=True, verbose=False)
    with pytest.raises(ValueError):
        U.align(genes=vg, key="uid", verbose=False)
    with pytest.raises(ValueError):
        small(ids=VG_TX[:3]).align(genes=vg, level="transcript", key="gene_name", verbose=False)
    with pytest.raises(TypeError):
        U.align(genes=vg.genes, verbose=False)
    with pytest.raises(TypeError, match="Loci"):
        U.align(loci=lc.to_pandas(), verbose=False)
    with pytest.raises(TypeError, match="Loci"):
        U.align(loci="chr1:100-200", verbose=False)
    P = small(ids=["chr1:300-400", "chr2:50-80", "chr9:1-2"]).align(loci=lc, verbose=False)
    with pytest.raises(ValueError):
        P.align(genes=vg, verbose=False)                          # Loci-level table to genes
    with pytest.raises(ValueError):
        U.align(loci=lc, level="gene", verbose=False)
    with pytest.raises(ValueError):
        P.align(loci=lc, key="gene_id", verbose=False)
    with pytest.raises(KeyError):
        P.align(loci=lc, key="name", verbose=False)               # no name column


def test_align_to_loci(lc):
    df = {"peak": ["chr1:100-200", "chr1_300_400", "chr2-50-80", "chr9:1-2"], "gene_name": list("abcd"),
          "x": [1, 2, 3, 4], "y": [5, 6, 7, 8]}
    P = Expression.from_frame(df, loci=lc, verbose=False)
    assert P.level == "loci" and P.rows is lc and P.table is lc and len(P) == len(lc)
    assert P.ids.tolist() == lc.uid.tolist() and P.names is None and P.sample_names == ["x", "y"]
    # region key: strand dropped, so rows 0 and 1 share it and the first takes the input
    np.testing.assert_array_equal(P.counts, [[1, 5], [np.nan] * 2, [2, 6], [3, 7]])
    L = Expression.from_frame(df, loci=lc, level="loci", verbose=False)       # the one level loci= accepts
    np.testing.assert_array_equal(L.counts, [[1, 5], [np.nan] * 2, [2, 6], [3, 7]])
    assert P.unmatched.tolist() == ["chr9:1-2"] and P.missing.tolist() == [False, True, False, False]
    for key in ("region", "auto"):
        R = Expression.from_frame({"id": ["chr1:100-200"], "x": [9]}, loci=lc, key=key, verbose=False)
        np.testing.assert_array_equal(R.counts[:, 0], [9, np.nan, np.nan, np.nan])
    # uid key keeps the strand
    for key in ("uid", "auto"):
        Q = Expression.from_frame({"id": ["chr1:100-200(-)", "chr2:50-80(.)"], "x": [1, 2]}, loci=lc, key=key,
                                  verbose=False)
        np.testing.assert_array_equal(Q.counts[:, 0], [np.nan, 1, np.nan, 2])


def test_align_to_loci_names(lc):
    named = lc.copy()
    named["name"] = np.array(["p", "p", "q", "r"], dtype=object)
    for key in ("auto", "name"):
        Q = Expression.from_frame({"GeneID": ["q", "p"], "a": [1, 2]}, loci=named, key=key, verbose=False)
        np.testing.assert_array_equal(Q.counts[:, 0], [2, np.nan, 1, np.nan])   # repeated name: first row
        assert Q.ids.tolist() == ["p", "p", "q", "r"] and Q.table is named
    assert Q.row(lc.uid[1]) == 1 and Q.row("q") == 2 and Q.get("q").tolist() == [1]
    assert Q[lc.uid[2]].tolist() == [1] and lc.uid[3] in Q
    t = Q.to_arrow()
    assert t.column_names[0] == "uid" and t.column("uid").to_pylist() == ["p", "p", "q", "r"]


# ── Expression.to_genes ───────────────────────────────────────────────────────

def test_to_genes_matches_tximport(rnaseq_dir, genes):
    tx = in_order(Expression.make(str(rnaseq_dir / "salmon/*/quant.sf"), genes=genes, level="transcript", verbose=False))
    E = tx.to_genes(how="counts", verbose=False)
    assert E.level == "gene" and E.table is genes.genes and E.rows is genes
    assert E.meta["counts_from"] == "counts" and E.meta["rows"] == "genes.genes"
    assert E.ids.tolist() == list(RNASEQ_GENES) and E.names.tolist() == list(RNASEQ_GENES.values())
    assert E.unmatched.tolist() == ["ERCC-00002"] and E.sample_names == RNASEQ_SAMPLES
    np.testing.assert_allclose(E.counts, rnaseq_gene_counts())
    np.testing.assert_allclose(E.length, TXI_LENGTH, rtol=1e-8)
    np.testing.assert_allclose(E.tpm, TXI_ABUNDANCE, rtol=1e-8)
    np.testing.assert_allclose(tx.to_genes(how="scaled_tpm", verbose=False).counts, TXI_SCALED_TPM, rtol=1e-8)
    E = tx.to_genes(how="length_scaled_tpm", verbose=False)
    np.testing.assert_allclose(E.counts, TXI_LENGTH_SCALED_TPM, rtol=1e-8)
    np.testing.assert_allclose(E.length, TXI_LENGTH, rtol=1e-8)
    assert tx.level == "transcript" and len(tx) == 4               # self unchanged
    # the default of make with genes=
    D = in_order(Expression.make(str(rnaseq_dir / "salmon/*/quant.sf"), genes=genes, verbose=False))
    np.testing.assert_allclose(D.counts, TXI_LENGTH_SCALED_TPM, rtol=1e-8)
    assert D.meta["counts_from"] == "length_scaled_tpm" and D.unmatched.tolist() == ["ERCC-00002"]


def test_to_genes_unquantified_gene_keeps_the_others(rnaseq_dir, genes):
    """T3 (GENE_C's only transcript, zero everywhere) left out of the input: GENE_C is NaN and, the rescaling
    totals being nansums, GENE_A / GENE_B keep their tximport counts (request 1.5)."""
    tx = in_order(Expression.make(str(rnaseq_dir / "salmon/*/quant.sf"), genes=genes, level="transcript", verbose=False))
    no_t3 = tx.take([0, 1, 2]).align(genes=genes, level="transcript", verbose=False)
    assert no_t3.missing.tolist() == [False, False, False, True]
    for how, ref in (("length_scaled_tpm", TXI_LENGTH_SCALED_TPM), ("scaled_tpm", TXI_SCALED_TPM)):
        E = no_t3.to_genes(how=how, verbose=False)
        np.testing.assert_allclose(E.counts[:2], np.array(ref)[:2], rtol=1e-8, err_msg=how)
        assert np.isnan(E.counts[2]).all() and E.missing.tolist() == [False, False, True]
        for k in E.layers:
            assert np.isnan(E.layers[k][2]).all(), k


def test_to_genes_by_hand(genes):
    ones = Expression({"counts": np.ones((4, 2))}, ["a", "b"], ids=["T1", "T1b", "T2", "T3"])
    tx = ones.align(genes=genes, level="transcript", verbose=False)
    np.testing.assert_array_equal(tx.to_genes(how="counts", verbose=False).counts, [[2, 2], [1, 1], [1, 1]])
    with pytest.raises(ValueError):                              # no tpm layer
        tx.to_genes(verbose=False)
    with pytest.raises(ValueError):
        tx.to_genes(how="scaled_tpm", verbose=False)
    tpm = np.array([[10.0] * 2, [30.0] * 2, [60.0] * 2, [0.0] * 2])
    tx2 = Expression({"counts": np.ones((4, 2)), "tpm": tpm}, ["a", "b"],
                     ids=["T1", "T1b", "T2", "T3"]).align(genes=genes, level="transcript", verbose=False)
    # scaled TPM: gene TPM 40, 60, 0 rescaled to the 4 summed counts
    np.testing.assert_allclose(tx2.to_genes(how="scaled_tpm", verbose=False).counts, [[1.6] * 2, [2.4] * 2, [0] * 2])
    with pytest.raises(ValueError):                              # no length layer
        tx2.to_genes(how="length_scaled_tpm", verbose=False)
    with pytest.raises(ValueError):
        tx2.to_genes(how="magic", verbose=False)


def test_to_genes_needs_aligned_transcripts(rnaseq_dir, genes, cre):
    U = Expression.make(str(rnaseq_dir / "salmon/*/quant.sf"), verbose=False)
    tx = U.align(genes=genes, level="transcript", verbose=False)
    for bad in (U, tx.take([0, 1]), tx.align(genes=genes, verbose=False),
                Expression({"counts": np.ones((len(cre), 1))}, ["s"], ids=cre.uid, rows=cre, level="loci")):
        with pytest.raises(ValueError):
            bad.to_genes(verbose=False)


def test_to_genes_prints_one_line(genes, capsys):
    tx = Expression({"counts": np.ones((4, 1))}, ["a"], ids=["T1", "T1b", "T2", "T3"]).align(
        genes=genes, level="transcript", verbose=False)
    tx.to_genes(how="counts", verbose=True)
    out = capsys.readouterr().out.strip().splitlines()
    assert len(out) == 1 and out[0].startswith("[INFO]")


# ── samples, counts / length, tpm, layer, missing, lib_size ───────────────────

def test_samples_property(rnaseq_dir):
    E = Expression.make(str(rnaseq_dir / "counts.featureCounts.txt"), verbose=False)
    before = E.counts.copy()
    assert E.samples is E.samples                                   # returned by reference
    E.samples["cond"] = list("aabbcc")
    assert E.samples["cond"].tolist() == list("aabbcc")
    df = pd.DataFrame({"g": range(6)}, index=RNASEQ_SAMPLES[::-1])
    E.samples = df                                                  # a permutation: put back in column order
    assert E.samples is not df and E.samples["g"].tolist() == [5, 4, 3, 2, 1, 0]
    assert E.sample_names == RNASEQ_SAMPLES and E.samples.index.name == "sample"
    np.testing.assert_array_equal(E.counts, before)                 # layers never reordered
    E.samples = pd.DataFrame({"h": range(6)}, index=list("uvwxyz"))   # not a permutation: renames
    assert E.sample_names == list("uvwxyz") and E.columns == list("uvwxyz")
    np.testing.assert_array_equal(E.counts, before)
    E.samples = pd.DataFrame({"h": range(6)})                       # index cast to str
    assert E.sample_names == [str(j) for j in range(6)]
    E.samples = pd.DataFrame(index=["d"] * 6)                       # duplicates are not checked here
    assert E.sample_names == ["d"] * 6
    with pytest.raises(ValueError):
        E.samples = df.iloc[:3]
    with pytest.raises(TypeError):
        E.samples = {"a": 1}


def test_counts_length_layer(rnaseq_dir):
    E = Expression.make(str(rnaseq_dir / "nfcore/salmon.merged.gene_tpm.tsv"), verbose=False)
    assert list(E.layers) == ["tpm"] and not hasattr(E, "counts") and not hasattr(E, "length")
    for get in (lambda: E.counts, lambda: E.length, lambda: E.layer("counts"), lambda: E.lib_size,
                lambda: E.cpm(), lambda: E.log_cpm(), lambda: E.tmm(), lambda: E.size_factors(),
                lambda: E.filter_by_expr()):
        with pytest.raises(AttributeError):
            get()
    assert E.tpm is E.layers["tpm"] and E.X is E.tpm and E.layer() is E.tpm and E.layer("tpm") is E.tpm
    with pytest.raises(KeyError):
        E.layer("nope")
    F = Expression.make(str(rnaseq_dir / "counts.featureCounts.txt"), verbose=False)
    assert F.counts is F.layers["counts"] and F.length is F.layers["length"] and F.layer("counts") is F.counts
    with pytest.raises(ValueError):
        F.length[0, 0] = 1.0


def test_tpm_computed_from_counts_and_length():
    L = Expression({"counts": [[10.0, 20.0], [30.0, 40.0], [np.nan, np.nan]],
                    "length": [[1000.0, 1000.0], [500.0, 500.0], [100.0, 100.0]]}, ["a", "b"], ids=["x", "y", "z"])
    # rates a: .01, .06 (sum .07); b: .02, .08 (sum .1)
    np.testing.assert_allclose(L.tpm[:2], [[1e6 / 7, 2e5], [6e6 / 7, 8e5]])
    assert np.isnan(L.tpm[2]).all()
    t = L.tpm
    assert t is not L.tpm and t.flags.writeable and "tpm" not in L.layers
    t[0, 0] = -1.0
    assert L.tpm[0, 0] == pytest.approx(1e6 / 7)
    for get in (lambda: L.layer("tpm"), lambda: L.get("x", "tpm"), lambda: L.to_pandas("tpm")):
        with pytest.raises(KeyError):
            get()
    with pytest.raises(AttributeError):
        small().tpm
    with pytest.raises(KeyError):
        small(layers={"fpkm": np.ones((3, 2)), "length": np.ones((3, 2))}).tpm


def test_missing_and_lib_size():
    M = Expression({"counts": [[np.nan, np.nan], [1.0, np.nan], [0.0, 0.0]],
                    "tpm": [[1.0, 1.0], [np.nan, np.nan], [np.nan, np.nan]]}, ["a", "b"], ids=["x", "y", "z"])
    m = M.missing
    assert m.dtype == bool and m.tolist() == [True, False, False]   # the default layer only; partial NaN kept
    assert m is not M.missing and m.flags.writeable
    assert M.lib_size.tolist() == [1.0, 0.0] and M.lib_size.flags.writeable and M.lib_size is not M.lib_size
    Z = Expression({"counts": np.empty((2, 0))}, [], ids=["x", "y"])
    assert Z.missing.tolist() == [False, False] and Z.n_samples == 0


# ── cpm, log_cpm, tmm, size_factors, filter_by_expr ───────────────────────────

def test_normalisation_matches_edger_and_deseq2(matrix20):
    E = matrix20
    np.testing.assert_allclose(E.tmm(), EDGER_TMM, rtol=1e-9)
    np.testing.assert_allclose(E.size_factors(), DESEQ2_SIZE_FACTORS, rtol=1e-9)
    np.testing.assert_allclose(E.cpm()[0], EDGER_CPM_G1, rtol=1e-9)
    lc = E.log_cpm(norm="tmm")
    for i, row in EDGER_LOGCPM_TMM.items():
        np.testing.assert_allclose(lc[i], row, rtol=1e-9)
    np.testing.assert_allclose(E.cpm(log=True, norm="tmm"), lc)
    np.testing.assert_allclose(E.log_cpm(factors=E.tmm()), lc)
    assert E.filter_by_expr(group=["WT"] * 3 + ["KO"] * 3).astype(int).tolist() == EDGER_FILTER_GROUP
    assert E.filter_by_expr(group=np.array(["WT"] * 3 + ["KO"] * 3)).astype(int).tolist() == EDGER_FILTER_GROUP
    E.samples["condition"] = ["WT"] * 3 + ["KO"] * 3
    assert E.filter_by_expr("condition").astype(int).tolist() == EDGER_FILTER_GROUP
    assert E.filter_by_expr().astype(int).tolist() == EDGER_FILTER_NOGROUP


def test_cpm_formula(matrix20):
    E = matrix20
    c = np.array(MATRIX20, float)
    lib = c.sum(axis=0)
    np.testing.assert_allclose(E.lib_size, lib)
    np.testing.assert_allclose(E.cpm(), c / lib * 1e6)
    for norm in ("size", "size_factors", "deseq2"):
        np.testing.assert_allclose(E.cpm(norm=norm), c / (lib * np.array(DESEQ2_SIZE_FACTORS)) * 1e6, rtol=1e-9)
    f = np.array([0.5, 1, 2, 1, 1, 1])
    np.testing.assert_allclose(E.cpm(factors=f), c / (lib * f) * 1e6)
    np.testing.assert_allclose(E.cpm(norm="none", factors=f), c / (lib * f) * 1e6)
    np.testing.assert_allclose(E.cpm(norm=None), E.cpm(norm="none"))
    for prior in (2.0, 0.5):
        ps = prior * lib / lib.mean()
        np.testing.assert_allclose(E.log_cpm(prior=prior), np.log2((c + ps) / (lib + 2 * ps) * 1e6))
    out = E.cpm()
    assert out.flags.writeable and not np.shares_memory(out, E.counts)
    with pytest.raises(ValueError):
        E.cpm(norm="quantile")
    with pytest.raises(ValueError):
        E.cpm(norm="tmm", factors=E.tmm())
    with pytest.raises(ValueError):
        E.log_cpm(norm="quantile")


def test_normalisation_with_nan_rows(matrix20):
    """A partly-NaN row takes no part in TMM / size factors; NaN cells stay NaN; lib_size skips them."""
    E = matrix20
    X = np.vstack([E.counts, [[np.nan, 1e6, 1e6, 1e6, 1e6, 1e6]]])
    N = Expression({"counts": X}, E.samples, ids=list(E.ids) + ["nan_row"])
    np.testing.assert_allclose(N.tmm(), EDGER_TMM, rtol=1e-9)
    np.testing.assert_allclose(N.size_factors(), DESEQ2_SIZE_FACTORS, rtol=1e-9)
    np.testing.assert_allclose(N.lib_size, E.lib_size + [0, 1e6, 1e6, 1e6, 1e6, 1e6])
    c = N.cpm()
    assert np.isnan(c[-1, 0]) and np.isfinite(c[-1, 1:]).all() and np.isfinite(c[:-1]).all()
    assert not N.filter_by_expr()[-1]


def test_tmm_and_size_factor_edges():
    P = small(layers={"counts": [[10.0, 20.0], [5.0, 10.0], [1.0, 2.0]]})        # proportional samples
    np.testing.assert_allclose(P.tmm(), [1.0, 1.0])
    np.testing.assert_allclose(P.tmm(ref=1), [1.0, 1.0])
    sf = P.size_factors()                                         # ratios to the geometric mean: 1/sqrt 2, sqrt 2
    np.testing.assert_allclose(sf, [2 ** -0.5, 2 ** 0.5])
    t = P.tmm()
    assert t.flags.writeable and t is not P.tmm()
    assert Expression({"counts": np.empty((3, 0))}, [], ids=["x", "y", "z"]).tmm().shape == (0,)
    with pytest.raises(ValueError):                               # a library size of 0
        small(layers={"counts": [[0.0, 1.0], [0.0, 2.0], [0.0, 3.0]]}).tmm()
    with pytest.raises(ValueError):                               # no row positive in every sample
        small(layers={"counts": [[0.0, 1.0], [1.0, 0.0], [0.0, 3.0]]}).size_factors()
    # TMM factors have geometric mean 1
    T = small(layers={"counts": [[10.0, 1.0], [5.0, 30.0], [8.0, 9.0]]})
    assert np.exp(np.log(T.tmm()).mean()) == pytest.approx(1.0)


def _edger_tmm(x, lib=None, ref=None, trim_lfc=0.3, trim_mag=0.05):
    """edgeR 4.4.0 calcNormFactors(method="TMM") written out (R/calcNormFactors.R, .calcFactorTMM): all-zero
    rows dropped; reference = the sample whose 0.75 quantile of counts / lib is closest to the mean; per sample
    the precision-weighted mean of the log ratios left after trimming trim_lfc of them by rank and trim_mag
    of the mean log expressions; factors scaled to geometric mean 1."""
    from scipy.stats import rankdata
    x = np.asarray(x, float)
    lib = x.sum(axis=0) if lib is None else np.asarray(lib, float)
    x = x[(x > 0).any(axis=1)]
    if ref is None:
        f75 = np.quantile(x, 0.75, axis=0) / lib
        ref = int(np.argmin(np.abs(f75 - f75.mean())))
    out = []
    for i in range(x.shape[1]):
        obs, rf, n_o, n_r = x[:, i], x[:, ref], lib[i], lib[ref]
        with np.errstate(divide="ignore", invalid="ignore"):
            log_r = np.log2((obs / n_o) / (rf / n_r))
            abs_e = (np.log2(obs / n_o) + np.log2(rf / n_r)) / 2
            v = (n_o - obs) / n_o / obs + (n_r - rf) / n_r / rf
        fin = np.isfinite(log_r) & np.isfinite(abs_e)
        log_r, abs_e, v = log_r[fin], abs_e[fin], v[fin]
        if np.abs(log_r).max() < 1e-6:
            out.append(1.0)
            continue
        n = len(log_r)
        lo_l, lo_s = np.floor(n * trim_lfc) + 1, np.floor(n * trim_mag) + 1
        r_l, r_s = rankdata(log_r), rankdata(abs_e)
        keep = (r_l >= lo_l) & (r_l <= n + 1 - lo_l) & (r_s >= lo_s) & (r_s <= n + 1 - lo_s)
        out.append(2 ** (np.sum(log_r[keep] / v[keep]) / np.sum(1 / v[keep])))
    f = np.array(out)
    return f / np.exp(np.log(f).mean())


def test_tmm_keywords(matrix20):
    """trim_lfc, trim_mag, ref and lib_size against edgeR's TMM written out (which reproduces EDGER_TMM)."""
    np.testing.assert_allclose(_edger_tmm(MATRIX20), EDGER_TMM, rtol=1e-9)
    E = matrix20
    np.testing.assert_allclose(E.tmm(trim_lfc=0.1, trim_mag=0.2), _edger_tmm(MATRIX20, trim_lfc=0.1, trim_mag=0.2),
                               rtol=1e-9)
    lib = np.array(MATRIX20, float).sum(axis=0) * [1, 2, 1, 1, 0.5, 1]
    np.testing.assert_allclose(E.tmm(lib_size=lib), _edger_tmm(MATRIX20, lib=lib), rtol=1e-9)
    ref0 = _edger_tmm(MATRIX20, ref=0)
    assert not np.allclose(ref0, EDGER_TMM)
    np.testing.assert_allclose(E.tmm(ref=0), ref0, rtol=1e-9)
    np.testing.assert_allclose(E.tmm(ref=2), EDGER_TMM, rtol=1e-9)    # the third sample is the default reference
    Z = small(layers={"counts": np.zeros((3, 2))})
    np.testing.assert_array_equal(Z.tmm(lib_size=[10.0, 10.0]), [1.0, 1.0])   # no positive count: all ones


def test_filter_by_expr_hand_case():
    # lib 100, 100: CPM cut-off 10 / median(lib) * 1e6 = 1e5, i.e. 10 counts; row total >= 15
    E = small(layers={"counts": [[10.0, 10.0], [9.0, 30.0], [81.0, 60.0]]})
    assert E.lib_size.tolist() == [100.0, 100.0]
    out = E.filter_by_expr()
    assert out.dtype == bool and out.tolist() == [True, False, True]          # both samples must pass
    assert E.filter_by_expr(group=["g1", "g2"]).tolist() == [True, True, True]   # smallest group: 1 sample
    assert E.filter_by_expr(min_total_count=25).tolist() == [False, False, True]
    assert E.filter_by_expr(min_count=5).tolist() == [True, True, True]      # cut-off 5e4: 9 counts pass
    with pytest.raises(KeyError):
        E.filter_by_expr("nope")


def test_filter_by_expr_keywords():
    """lib_size, large_n and min_prop as edgeR's filterByExpr uses them: CPM cut-off min_count / median(lib) * 1e6;
    a smallest group larger than large_n needs large_n + (size - large_n) * min_prop passing samples."""
    E = Expression({"counts": [[10.0] * 4, [10.0, 10.0, 0.0, 0.0], [80.0, 80.0, 90.0, 90.0]]}, list("abcd"),
                   ids=["r0", "r1", "r2"])
    assert E.lib_size.tolist() == [100.0] * 4
    assert E.filter_by_expr().tolist() == [True, False, True]
    lib = [100.0, 100.0, 100.0, 200.0]                           # cut-off 1e5; r0 in d: 10 / 200 * 1e6 = 5e4
    assert E.filter_by_expr(lib_size=lib).tolist() == [False, False, True]
    one = ["g"] * 4                                              # 4 > large_n 2: 2 + 2 * 0.5 = 3 samples
    assert E.filter_by_expr(one, lib_size=lib, large_n=2, min_prop=0.5).tolist() == [True, False, True]
    assert E.filter_by_expr(one, large_n=2, min_prop=0.0).tolist() == [True, True, True]


# ── row, get, lookup ──────────────────────────────────────────────────────────

def test_row_gene_lookup_rules(vgE):
    E = vgE                                     # ids ENSG1.4, ENSG2.2, ENSG2.2_PAR_Y, ENSG3.1; names Alpha, Beta, Beta, Gamma
    assert E.row("ENSG1.4") == 0                                  # exact gene_id
    assert E.row("alpha") == 0 and E.row("GAMMA") == 3            # gene_name ignoring case
    assert E.row("ENSG1") == 0 and E.row("ensg1.9") == 0          # gene_id ignoring case and version
    assert E.row("ENSG2") == 1 and E.row("ENSG2.2") == 1
    assert E.row("ENSG2_PAR_Y") == 2 and E.row("ensg2.9_par_y") == 2   # _PAR_Y kept: distinct from the X copy
    with pytest.raises(KeyError) as e:                            # two candidates: both listed
        E.row("beta")
    assert "ENSG2.2" in str(e.value) and "ENSG2.2_PAR_Y" in str(e.value)
    with pytest.raises(KeyError) as e:                            # nothing: close matches
        E.row("Alphx")
    assert re.search("alpha", str(e.value), re.I)
    with pytest.raises(KeyError):
        E.row("zzzzzz")


def test_row_own_index_and_transcripts(vg):
    U = Expression({"counts": np.ones((4, 1))}, ["s"], ids=["x", "y", "x", "w"], names=["y", "", "N", "N"])
    assert U.row("x") == 0                                        # first row with the id
    assert U.row("y") == 1                                        # an id before a name
    assert U.row("N") == 2                                        # first row with the name
    with pytest.raises(KeyError):
        U.row("")                                                 # empty names are not keys
    with pytest.raises(KeyError):
        U.row("X")                                                # own index: exact
    T = Expression.from_frame({"id": VG_TX, "a": [1.0, 2.0, 3.0, 4.0, 5.0]}, genes=vg, level="transcript",
                              verbose=False)
    assert T.row("ENST1b.2") == 1 and T.row("Beta") == 2          # transcript level: own index, first row
    for key in ("enst1b.2", "ENST1b", "alpha"):                   # the Genes rules are for gene level only
        with pytest.raises(KeyError):
            T.row(key)


def test_get(vgE):
    s = vgE.get("alpha")
    assert isinstance(s, pd.Series) and s.name == "alpha" and s.index.tolist() == ["a", "b"] and s.tolist() == [3, 7]
    s[:] = -1.0                                                   # a copy: writing never reaches E
    assert vgE.counts[0].tolist() == [3, 7]
    assert vgE.get("ENSG2", "counts").tolist() == [2, 6]
    E = small(layers={"counts": np.ones((3, 2)), "tpm": np.arange(6.0).reshape(3, 2)})
    assert E.get("y", "tpm").tolist() == [2, 3] and E.get("y").tolist() == [1, 1]
    with pytest.raises(KeyError):
        E.get("y", "nope")
    with pytest.raises(KeyError):
        E.get("nope")


def test_get_and_index_name_the_series_by_str_of_the_key():
    E = Expression.from_frame({"id": [7, 8], "s": [1.0, 2.0]}, verbose=False)
    s = E.get(8)
    assert s.name == "8" and s.tolist() == [2.0] and s.index.tolist() == ["s"]
    assert E[0].name == "7" and E[0].tolist() == [1.0]


def test_lookup(vgE):
    E = vgE                                                       # counts rows: [3, 7], [2, 6], [1, 5], [nan, nan]
    got = quiet(E.lookup, ["alpha", "ENSG1", "", None, "nope", "ENSG2_PAR_Y", "Gamma"])
    np.testing.assert_allclose(got, [5, 5, np.nan, np.nan, np.nan, 3, np.nan])
    assert got.dtype == np.float64 and got.flags.writeable
    assert E.lookup("ENSG2").tolist() == [4.0]                    # one str is one key
    assert E.lookup(["ENSG1"], agg="max").tolist() == [7.0]
    assert E.lookup(["ENSG1"], agg="sum").tolist() == [10.0]
    assert E.lookup(["ENSG1"], agg="median").tolist() == [5.0]
    assert E.lookup(["ENSG1", "nope"], missing=-1.0).tolist() == [5.0, -1.0]
    assert E.lookup(["ENSG1"], layer="counts").tolist() == [5.0]
    v = np.array([0.5, 1.5, 2.5, 3.5])
    assert E.lookup(["ensg2_par_y", "ENSG3"], v).tolist() == [2.5, 3.5]
    assert E.lookup(["ENSG1"], pd.Series(v)).tolist() == [0.5]
    o = E.lookup(["ENSG2", "x"], np.array(["b1", "b2", "b3", "b4"], dtype=object), missing="")
    assert o.dtype == object and o.tolist() == ["b2", ""]
    with pytest.raises(KeyError):
        E.lookup(["Beta"])                                        # two candidates raise, not missing
    with pytest.raises(KeyError):
        E.lookup(["ENSG1"], agg="mode")
    with pytest.raises(ValueError):
        E.lookup(["ENSG1"], [1.0])


def test_lookup_own_index_and_nan_rows():
    E = small(layers={"counts": [[1.0, np.nan], [np.nan, np.nan], [2.0, 4.0]]}, names=["A", "B", "C"])
    got = quiet(E.lookup, ["x", "B", "C", "c"])
    np.testing.assert_allclose(got, [1.0, np.nan, 3.0, np.nan])   # NaN-ignoring; own index exact


# ── take, take_samples ────────────────────────────────────────────────────────

def test_take(vgE):
    E = vgE
    E.layers["tpm"] = np.arange(8.0).reshape(4, 2)
    S = E.take(slice(1, 3))
    assert S.ids.tolist() == ["ENSG2.2", "ENSG2.2_PAR_Y"] and S.names.tolist() == ["Beta", "Beta"]
    assert S.rows is None and S.table is None and len(S.unmatched) == 0 and S.level == "gene"
    assert S.meta["rows"] is None and S.meta["key_rule"] == E.meta["key_rule"]
    assert np.shares_memory(S.counts, E.counts) and not S.counts.flags.writeable   # a slice: views
    assert np.shares_memory(S.layers["tpm"], E.layers["tpm"])
    assert S.samples is not E.samples
    S.samples["c"] = [1, 2]
    assert "c" not in E.samples
    for idx in ([2, 0], np.array([2, 0])):
        I = E.take(idx)
        assert I.ids.tolist() == ["ENSG2.2_PAR_Y", "ENSG1.4"] and I.counts.tolist() == [[1, 5], [3, 7]]
        assert not np.shares_memory(I.counts, E.counts) and not I.counts.flags.writeable
    M = E.take(np.array([True, False, False, True]))
    assert M.ids.tolist() == ["ENSG1.4", "ENSG3.1"] and not np.shares_memory(M.counts, E.counts)
    assert not M.counts.flags.writeable
    assert E.rows is not None and len(E) == 4 and len(E.unmatched) == 1          # self unchanged
    with pytest.raises(ValueError):
        E.take(0)
    assert E.take([1]).to_pandas().columns[0] == "id"


def test_take_samples(vgE):
    E = vgE
    E.samples["cond"] = ["WT", "KO"]
    for idx in ("b", ["b"], np.array(["b"]), pd.Index(["b"]), [False, True], np.array([1]), [1], slice(1, 2),
                E.samples["cond"] == "KO"):
        K = E.take_samples(idx)
        assert K.sample_names == ["b"] and K.counts[:, 0].tolist()[:3] == [7, 6, 5], idx
        assert K.samples["cond"].tolist() == ["KO"]
        assert K.rows is E.rows and K.level == "gene"
        assert K.ids is E.ids and K.names is E.names and K.unmatched is E.unmatched
    R = E.take_samples(["b", "a"])
    assert R.sample_names == ["b", "a"] and R.counts[0].tolist() == [7, 3]
    assert not np.shares_memory(R.counts, E.counts) and not R.counts.flags.writeable
    V = E.take_samples(slice(0, 1))
    assert np.shares_memory(V.counts, E.counts) and not V.counts.flags.writeable
    assert V.meta == E.meta and V.meta is not E.meta and V.samples is not E.samples
    with pytest.raises(KeyError):
        E.take_samples(["zzz"])
    with pytest.raises(ValueError):
        E.take_samples([0, 0])


# ── container protocol ────────────────────────────────────────────────────────

def test_container_protocol(vgE):
    E = vgE
    assert len(E) == 4 and list(E) == VG_IDS
    assert "alpha" in E and "ENSG2_PAR_Y" in E and "nope" not in E
    assert "Beta" in E                                            # two candidates: in, although E["Beta"] raises
    with pytest.raises(KeyError):
        E["Beta"]
    s = E["ENSG1"]
    assert isinstance(s, pd.Series) and s.tolist() == [3, 7] and s.name == "ENSG1"
    r = E[0]
    assert r.name == "ENSG1.4" and r.tolist() == [3, 7] and r.index.tolist() == ["a", "b"]
    r[:] = 0.0
    assert E.counts[0].tolist() == [3, 7]
    assert E[-1].name == "ENSG3.1"
    with pytest.raises(IndexError):
        E[4]
    with pytest.raises(IndexError):
        E[-5]
    df = E[["alpha", "ENSG2"]]
    assert isinstance(df, pd.DataFrame) and df.shape == (2, 2) and df.index.tolist() == ["alpha", "ENSG2"]
    assert df.values.tolist() == [[3, 7], [2, 6]] and df.columns.tolist() == ["a", "b"]
    assert E[np.array(["ENSG1"])].values.tolist() == [[3, 7]]
    assert E[[True, False, True, False]].ids.tolist() == ["ENSG1.4", "ENSG2.2_PAR_Y"]
    assert E[np.array([3, 1])].ids.tolist() == ["ENSG3.1", "ENSG2.2"]
    sl = E[1:3]
    assert sl.ids.tolist() == ["ENSG2.2", "ENSG2.2_PAR_Y"] and sl.rows is None
    both = E[1:, ["b"]]
    assert both.shape == (3, 1) and both.rows is None and both.counts[:, 0].tolist()[:2] == [6, 5]
    cols = E[:, ["b"]]
    assert cols.rows is E.rows and cols.sample_names == ["b"]
    assert E[:, :] is E
    with pytest.raises(IndexError):
        E[("alpha", "ENSG2")]
    with pytest.raises(IndexError):
        E[0, 1, 0]


# ── head / tail, describe, outputs ────────────────────────────────────────────

def test_head_tail(vgE):
    h = vgE.head(2)
    assert isinstance(h, pd.DataFrame) and h["gene_id"].tolist() == VG_IDS[:2]
    pd.testing.assert_frame_equal(h, vgE.to_pandas().head(2))
    t = vgE.tail(1)
    assert t["gene_id"].tolist() == ["ENSG3.1"] and len(vgE.head()) == 4


def test_describe(vgE):
    d = vgE.describe()
    assert d.columns.tolist() == ["value"]
    assert d.index.tolist()[:10] == ["rows", "level", "samples", "layers", "aligned to", "quantified rows",
                                     "rows not quantified", "input ids dropped", "id rule", "counts from"]
    assert d.index.tolist()[10].startswith("library size")
    v = d["value"]
    assert v["rows"] == 4 and v["level"] == "gene" and v["samples"] == 2 and v["quantified rows"] == 3
    assert v["rows not quantified"] == 1 and v["input ids dropped"] == 1
    pd.testing.assert_frame_equal(vgE.summary(), d)


def test_describe_min_value():
    E = small(layers={"counts": [[1.0, 9.0, 9.0], [np.nan, 9.0, 9.0], [0.0, 0.0, 9.0]]}, samples=["a", "b", "c"])
    d0, d1 = E.describe(), E.describe(min_value=5)
    pd.testing.assert_frame_equal(d1.iloc[:len(d0)], d0)
    extra = " ".join(str(x) for x in d1["value"].iloc[len(d0):])
    # rows >= 5 per sample: a 0 (NaN never counts), b 2, c 3 -> min 0, median 2, max 3
    assert [float(x) for x in re.findall(r"-?\d+(?:\.\d+)?", extra)] == [0, 2, 3]


def test_describe_library_size(vgE):
    def numbers(d):
        v = d["value"]
        rows = [k for k in v.index if str(k).startswith("library size")]
        return [float(x) for k in rows for x in re.findall(r"-?\d+(?:\.\d+)?", str(v[k]))]

    assert numbers(vgE.describe()) == [6, 12, 18]                 # nansums 6 and 18: min, median, max
    T = Expression({"tpm": np.ones((2, 3))}, ["a", "b", "c"], ids=["x", "y"])
    assert numbers(T.describe()) == [0, 0, 0]                     # zeros without counts


def test_to_arrow_pandas_polars(vgE, vg):
    import polars as pl
    import pyarrow as pa
    E = vgE
    t = E.to_arrow()
    assert isinstance(t, pa.Table) and t.column_names == ["gene_id", "gene_name", "a", "b"]
    assert t.schema.field("gene_name").type in (pa.string(), pa.large_string())
    assert t.schema.field("a").type == pa.float64() and t.column("a").null_count == 0
    assert np.isnan(t.column("a").to_pylist()[3]) and t.column("gene_id").to_pylist() == VG_IDS
    E.layers["tpm"] = np.arange(8.0).reshape(4, 2)
    assert E.to_arrow("tpm").column("b").to_pylist() == [1, 3, 5, 7]
    w = E.to_pandas()
    assert w.columns.tolist() == ["gene_id", "gene_name", "a", "b"] and w["a"].tolist()[:3] == [3, 2, 1]
    assert E.to_pandas("tpm")["b"].tolist() == [1, 3, 5, 7]
    E.samples["cond"] = ["WT", "KO"]
    long = E.to_pandas(long=True)
    assert long.columns.tolist() == ["gene_id", "gene_name", "sample", "counts", "cond"] and len(long) == 8
    assert long["sample"].tolist()[:4] == ["a", "b", "a", "b"] and long["gene_id"].tolist()[:3] == [VG_IDS[0]] * 2 + [VG_IDS[1]]
    assert long["counts"].tolist()[:2] == [3, 7] and long["cond"].tolist()[:2] == ["WT", "KO"]
    assert E.to_pandas("tpm", long=True).columns.tolist()[3] == "tpm"
    with pytest.raises(KeyError):
        E.to_pandas("nope")
    p = E.to_polars("tpm")
    assert isinstance(p, pl.DataFrame) and p.columns == ["gene_id", "gene_name", "a", "b"] and p["b"].to_list() == [1, 3, 5, 7]
    assert pl.DataFrame(E).shape == (4, 4)                        # Arrow stream: the default layer
    T = Expression.from_frame({"id": VG_TX, "a": [1.0] * 5}, genes=vg, level="transcript", verbose=False)
    assert T.to_arrow().column_names[0] == "transcript_id"
    U = small()
    assert U.to_arrow().column_names == ["id", "a", "b"] and U.to_pandas().columns.tolist() == ["id", "a", "b"]


def test_to_arrow_sample_named_like_the_id_column():
    t = small(samples=["id", "b"]).to_arrow()
    assert t.column("id").to_pylist() == [1.0, 3.0, 5.0] and t.column("b").to_pylist() == [2.0, 4.0, 6.0]


# ── save / load ───────────────────────────────────────────────────────────────

def test_save_load_round_trip(vgE, vg, tmp_path):
    import polars as pl
    E = vgE
    E.layers["tpm"] = np.arange(8.0).reshape(4, 2)
    E.samples["cond"] = ["WT", "KO"]
    out = tmp_path / "expr"
    out.mkdir()
    (out / "notes.txt").write_text("keep")
    E.save(str(out))
    assert sorted(os.listdir(out)) == ["counts.parquet", "features.parquet", "meta.json", "notes.txt",
                                       "samples.parquet", "tpm.parquet"]
    f = pl.read_parquet(out / "features.parquet")
    assert f.columns == ["id", "gene_name", "missing"] and f["missing"].to_list() == [False, False, False, True]
    assert "sample" in pl.read_parquet(out / "samples.parquet").columns
    assert pl.read_parquet(out / "tpm.parquet").columns == ["a", "b"]
    meta = json.loads((out / "meta.json").read_text())
    assert meta["format_version"] == "genomeblocks.Expression/1" and meta["level"] == "gene"
    assert meta["layers"] == ["counts", "tpm"] and meta["unmatched"] == ["ENSG9.1"]
    B = Expression.load(str(out))
    assert B.rows is None and B.level == "gene" and B.ids.tolist() == VG_IDS and B.names.tolist() == VG_NAMES
    assert list(B.layers) == ["counts", "tpm"] and not B.counts.flags.writeable
    np.testing.assert_array_equal(B.counts, E.counts)
    np.testing.assert_array_equal(B.tpm, E.tpm)
    assert B.samples.equals(E.samples) and B.unmatched.tolist() == ["ENSG9.1"]
    assert B.meta["key_rule"] == E.meta["key_rule"] and "rows" not in B.meta
    C = Expression.load(str(out), genes=vg)
    assert C.rows is vg and C.missing.tolist() == [False, False, False, True]
    np.testing.assert_array_equal(C.counts, E.counts)
    # overwrite: same-named files replaced, unrelated files stay
    E.take_samples(["a"]).take([0, 1]).save(str(out))
    D = Expression.load(str(out))
    assert list(D.layers) == ["counts", "tpm"] and D.shape == (2, 1) and (out / "notes.txt").read_text() == "keep"


def test_save_load_levels(vg, lc, rnaseq_dir, genes, tmp_path):
    P = small(ids=["chr1:300-400", "chr2:50-80", "chr9:1-2"]).align(loci=lc, verbose=False)
    P.save(str(tmp_path / "p"))
    Q = Expression.load(str(tmp_path / "p"), loci=lc)
    assert Q.rows is lc and Q.level == "loci"
    np.testing.assert_array_equal(Q.counts, P.counts)
    with pytest.raises(ValueError):
        Expression.load(str(tmp_path / "p"), genes=vg)
    G = small(ids=["ENSG1", "ENSG2", "ENSG3"]).align(genes=vg, verbose=False)
    G.save(str(tmp_path / "g"))
    with pytest.raises(ValueError):
        Expression.load(str(tmp_path / "g"), loci=lc)
    with pytest.raises(TypeError):
        Expression.load(str(tmp_path / "p"), loci=lc.to_pandas())
    T = Expression.make(str(rnaseq_dir / "salmon/*/quant.sf"), genes=genes, level="transcript", verbose=False)
    T.save(str(tmp_path / "tx"))
    T2 = Expression.load(str(tmp_path / "tx"), genes=genes)
    assert T2.level == "transcript" and T2.table is genes.transcripts
    np.testing.assert_allclose(T2.tpm, T.tpm)
    np.testing.assert_allclose(T2.to_genes(verbose=False).counts, T.to_genes(verbose=False).counts)


def test_load_key_and_verbose(vg, tmp_path, capsys):
    U = Expression.from_frame({"sym": ["Alpha", "Gamma"], "a": [1.0, 2.0]}, level="gene", verbose=False)
    U.save(str(tmp_path / "u"))
    capsys.readouterr()
    A = Expression.load(str(tmp_path / "u"), genes=vg)                    # verbose=False by default
    assert capsys.readouterr().out == ""
    assert A.rows is vg and A.level == "gene" and A.ids.tolist() == VG_IDS
    np.testing.assert_array_equal(A.counts[:, 0], [1, np.nan, np.nan, 2])    # auto: the gene_name rule wins
    B = Expression.load(str(tmp_path / "u"), genes=vg, key="gene_name", verbose=True)
    out = capsys.readouterr().out.strip().splitlines()
    assert len(out) == 1 and out[0].startswith("[INFO]")
    np.testing.assert_array_equal(B.counts, A.counts)
    with pytest.raises(ValueError):                              # no stored id is a gene id
        Expression.load(str(tmp_path / "u"), genes=vg, key="gene_id")


def test_save_errors_and_limits(tmp_path):
    many = [f"u{j}" for j in range(10_005)]
    E = small(unmatched=many, meta={"format": "x"})
    E.save(str(tmp_path / "u"))
    B = Expression.load(str(tmp_path / "u"))
    assert B.unmatched.tolist() == many[:10_000] and B.meta["format"] == "x"
    S = small(samples=pd.DataFrame({"sample": [1, 2]}, index=["a", "b"]))
    with pytest.raises(ValueError):
        S.save(str(tmp_path / "s"))
    M = small(meta={"bad": object()})
    with pytest.raises(TypeError):
        M.save(str(tmp_path / "m"))
    with pytest.raises(FileNotFoundError):
        Expression.load(str(tmp_path / "absent"))

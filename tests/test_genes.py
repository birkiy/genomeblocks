"""Genes / GeneView (reference/02-genes.md, version 3).

Every expected value below is worked out by hand from the small annotation texts
in this file (coordinates in the comments are 0-based half-open).
"""
import gzip
import json
import re

import numpy as np
import pandas as pd
import pytest

import genomeblocks.genes as gm
from genomeblocks import Genes, Assembly, Block, Loci, Locus, Pairs

SIZES = {"chr1": 20_000, "chr2": 8_000}
STRAND = ".+-"
R = 100                                  # promoter half-window used by most tests


# ── annotation texts ─────────────────────────────────────────────────────────

def _gene(c, s, e, st, gid, name=None, gtype=None, **extra):
    a = {"gene_id": gid}
    if name is not None:
        a["gene_name"] = name
    if gtype is not None:
        a["gene_type"] = gtype
    return (c, "gene", s, e, st, {**a, **extra})


def _tx(c, s, e, st, gid, tid, name=None, gtype=None):
    a = {"gene_id": gid, "transcript_id": tid}
    if name is not None:
        a["gene_name"] = name
    if gtype is not None:
        a["gene_type"] = gtype
    return (c, "transcript", s, e, st, a)


def _ft(c, kind, s, e, st, gid, tid, n=None):
    a = {"gene_id": gid, "transcript_id": tid}
    if n is not None:
        a["exon_number"] = str(n)
    return (c, kind, s, e, st, a)


def gtf_text(rows):
    return "".join(f"{c}\tsrc\t{f}\t{s}\t{e}\t.\t{st}\t.\t" + " ".join(f'{k} "{v}";' for k, v in a.items()) + "\n"
                   for c, f, s, e, st, a in rows)


A, B, C, D = "ENSG01.3", "ENSG02.1", "ENSG03.2", "ENSG04.1"
MAIN_ROWS = [
    # gene 0 ALPHA, chr1 +, body [1000, 5000); three transcripts with different starts sharing exon [2000, 2500)
    _gene("chr1", 1001, 5000, "+", A, "ALPHA", "protein_coding"),
    _tx("chr1", 1001, 5000, "+", A, "ENST11.1", "ALPHA", "protein_coding"),          # TA1 [1000, 5000)
    _ft("chr1", "exon", 1001, 1200, "+", A, "ENST11.1", 1),
    _ft("chr1", "exon", 2001, 2500, "+", A, "ENST11.1", 2),
    _ft("chr1", "exon", 4001, 5000, "+", A, "ENST11.1", 3),
    _ft("chr1", "CDS", 1101, 1200, "+", A, "ENST11.1", 1),
    _ft("chr1", "CDS", 2001, 2500, "+", A, "ENST11.1", 2),                          # same interval as an exon
    _ft("chr1", "CDS", 4001, 4300, "+", A, "ENST11.1", 3),
    _ft("chr1", "start_codon", 1101, 1103, "+", A, "ENST11.1", 1),                  # ignored feature type
    _ft("chr1", "five_prime_utr", 1001, 1100, "+", A, "ENST11.1", 1),
    _ft("chr1", "three_prime_utr", 4301, 5000, "+", A, "ENST11.1", 3),
    _tx("chr1", 2001, 5000, "+", A, "ENST12.1", "ALPHA", "protein_coding"),          # TA2 [2000, 5000), non-coding
    _ft("chr1", "exon", 2001, 2500, "+", A, "ENST12.1", 1),
    _ft("chr1", "exon", 4001, 4800, "+", A, "ENST12.1", 2),
    _ft("chr1", "UTR", 2001, 2100, "+", A, "ENST12.1"),                             # generic UTR, no CDS -> 5'UTR
    _tx("chr1", 1501, 4500, "+", A, "ENST10.2", "ALPHA", "protein_coding"),          # TA3 [1500, 4500)
    _ft("chr1", "exon", 1501, 2500, "+", A, "ENST10.2", 1),
    _ft("chr1", "exon", 4001, 4500, "+", A, "ENST10.2", 2),
    _ft("chr1", "CDS", 2001, 2500, "+", A, "ENST10.2"),
    _ft("chr1", "CDS", 4001, 4200, "+", A, "ENST10.2"),
    _ft("chr1", "UTR", 1501, 2000, "+", A, "ENST10.2"),                             # before the CDS -> 5'UTR
    _ft("chr1", "UTR", 4201, 4500, "+", A, "ENST10.2"),                             # after the CDS -> 3'UTR
    # gene 1 BETA, chr1 -, body [10000, 11000)
    _gene("chr1", 10001, 11000, "-", B, "BETA", "lncRNA"),
    _tx("chr1", 10001, 11000, "-", B, "ENST21.1", "BETA", "lncRNA"),                # TB1, start 10999
    _ft("chr1", "exon", 10601, 11000, "-", B, "ENST21.1", 1),
    _ft("chr1", "exon", 10001, 10400, "-", B, "ENST21.1", 2),
    _tx("chr1", 10001, 10800, "-", B, "ENST22.1", "BETA", "lncRNA"),                # TB2, start 10799
    _ft("chr1", "exon", 10601, 10800, "-", B, "ENST22.1", 1),
    _ft("chr1", "exon", 10001, 10400, "-", B, "ENST22.1", 2),
    # gene 2 GAMMA, chr2 +: the gene record [100, 3000) starts upstream of its one transcript [300, 3000)
    _gene("chr2", 101, 3000, "+", C, "GAMMA", "protein_coding"),
    _tx("chr2", 301, 3000, "+", C, "ENST31.1", "GAMMA", "protein_coding"),
    _ft("chr2", "exon", 301, 1000, "+", C, "ENST31.1", 1),
    _ft("chr2", "exon", 2001, 3000, "+", C, "ENST31.1", 2),
    _ft("chr2", "CDS", 501, 1000, "+", C, "ENST31.1", 1),
    _ft("chr2", "CDS", 2001, 2500, "+", C, "ENST31.1", 2),
    # gene 3 DELTA, chr2 -, near the chromosome end; one transcript without exons
    _gene("chr2", 7501, 7900, "-", D, "DELTA", "misc_RNA"),
    _tx("chr2", 7501, 7900, "-", D, "ENST41.1", "DELTA", "misc_RNA"),
    # genes 4 and 5: no transcripts, same start; gene 4 shares its name with gene 1
    _gene("chr1", 15001, 15500, "+", "ENSG05.1", "BETA", "pseudogene"),
    _gene("chr1", 15001, 16000, "+", "ENSG06.1", "ZETA", "lncRNA"),
]
MAIN_GTF = gtf_text(MAIN_ROWS)

EXP_GENES = [
    ("ENSG01.3", "ALPHA", "protein_coding", 1, "chr1:1000-5000(+)", "chr1:1000-1001(+)"),
    ("ENSG02.1", "BETA", "lncRNA", 2, "chr1:10000-11000(-)", "chr1:10999-11000(-)"),
    ("ENSG03.2", "GAMMA", "protein_coding", 1, "chr2:100-3000(+)", "chr2:100-101(+)"),
    ("ENSG04.1", "DELTA", "misc_RNA", 2, "chr2:7500-7900(-)", "chr2:7899-7900(-)"),
    ("ENSG05.1", "BETA", "pseudogene", 1, "chr1:15000-15500(+)", "chr1:15000-15001(+)"),
    ("ENSG06.1", "ZETA", "lncRNA", 1, "chr1:15000-16000(+)", "chr1:15000-15001(+)"),
]
EXP_TRANSCRIPTS = [
    ("ENST11.1", 0, "chr1:1000-5000(+)", "chr1:1000-1001(+)"),
    ("ENST12.1", 0, "chr1:2000-5000(+)", "chr1:2000-2001(+)"),
    ("ENST10.2", 0, "chr1:1500-4500(+)", "chr1:1500-1501(+)"),
    ("ENST21.1", 1, "chr1:10000-11000(-)", "chr1:10999-11000(-)"),
    ("ENST22.1", 1, "chr1:10000-10800(-)", "chr1:10799-10800(-)"),
    ("ENST31.1", 2, "chr2:300-3000(+)", "chr2:300-301(+)"),
    ("ENST41.1", 3, "chr2:7500-7900(-)", "chr2:7899-7900(-)"),
]
EXP_LINKS = [  # (transcript row, feature, kind, exon_number), file order
    (0, "chr1:1000-1200(+)", 0, 1), (0, "chr1:2000-2500(+)", 0, 2), (0, "chr1:4000-5000(+)", 0, 3),
    (0, "chr1:1100-1200(+)", 1, 1), (0, "chr1:2000-2500(+)", 1, 2), (0, "chr1:4000-4300(+)", 1, 3),
    (0, "chr1:1000-1100(+)", 2, 1), (0, "chr1:4300-5000(+)", 3, 3),
    (1, "chr1:2000-2500(+)", 0, 1), (1, "chr1:4000-4800(+)", 0, 2), (1, "chr1:2000-2100(+)", 2, 0),
    (2, "chr1:1500-2500(+)", 0, 1), (2, "chr1:4000-4500(+)", 0, 2), (2, "chr1:2000-2500(+)", 1, 0),
    (2, "chr1:4000-4200(+)", 1, 0), (2, "chr1:1500-2000(+)", 2, 0), (2, "chr1:4200-4500(+)", 3, 0),
    (3, "chr1:10600-11000(-)", 0, 1), (3, "chr1:10000-10400(-)", 0, 2),
    (4, "chr1:10600-10800(-)", 0, 1), (4, "chr1:10000-10400(-)", 0, 2),
    (5, "chr2:300-1000(+)", 0, 1), (5, "chr2:2000-3000(+)", 0, 2), (5, "chr2:500-1000(+)", 1, 1),
    (5, "chr2:2000-2500(+)", 1, 2),
]
EXP_SIZES = (10, 9, 21)    # distinct spans, tss, features
EXP_COUNTS = {"genes": 6, "transcripts": 7, "exons": 13, "CDS": 7, "UTR": 5}


# ── helpers ──────────────────────────────────────────────────────────────────

def uids(L, rows=None):
    ch, s, e, t = L.chroms, L.starts, L.ends, L.strands
    idx = range(len(L)) if rows is None else rows
    return [f"{ch[i]}:{int(s[i])}-{int(e[i])}({STRAND[int(t[i])]})" for i in idx]


def snap(G, sizes=True):
    """The records with every row pointer resolved to the interval it names."""
    sp, ts, ft = uids(G.spans), uids(G.tss), uids(G.features)
    g, t, k = G.genes, G.transcripts, G.links
    out = {
        "genes": [(a, b, c, int(d), sp[e], ts[f]) for a, b, c, d, e, f in
                  zip(g["gene_id"], g["gene_name"], g["gene_type"], g["strand"], g["span"], g["tss"])],
        "transcripts": [(a, int(b), sp[c], ts[d]) for a, b, c, d in
                        zip(t["transcript_id"], t["gene"], t["span"], t["tss"])],
        "links": [(int(a), ft[b], int(c), int(d)) for a, b, c, d in
                  zip(k["transcript"], k["feature"], k["kind"], k["exon_number"])],
    }
    if sizes:
        out["sizes"] = (len(G.spans), len(G.tss), len(G.features))
    return out


def loci(*rows):
    return Loci.from_records([r if len(r) == 4 else (*r, ".") for r in rows])


def write(tmp_path, name, text):
    p = tmp_path / name
    p.write_text(text)
    return str(p)


def write_bw(path, recs, chroms=None):
    import pybigtools
    pybigtools.open(str(path), "w").write(dict(chroms or SIZES), recs)
    return str(path)


@pytest.fixture
def main_gtf(tmp_path):
    return write(tmp_path, "main.gtf", MAIN_GTF)


@pytest.fixture
def G(main_gtf):
    return Genes.read(main_gtf, assembly=Assembly(sizes=SIZES))


# TSS windows at r = 100 (in brackets), and the values two bigWigs hold there:
#   TA1/ALPHA 1000 [900, 1101)    A: [990, 1010) = 1.0   B: [990, 1010) = 9.0
#   TA3 1500 [1400, 1601)         A: [1490, 1510) = 3.0
#   TA2 2000 [1900, 2101)         A: [1990, 2010) = 5.0  B: [1990, 2010) = 1.0
#   TB2 10799 [10699, 10900)      A: [10790, 10810) = 2.0  B: same = 2.0
#   TB1/BETA 10999 [10899, 11100) A: [10990, 11000) = 4.0  B: same = 2.0
#   GAMMA chr2 100 [0, 201)       A: [95, 105) = 8.0
#   TC1 chr2 300 [200, 401)       A: [295, 305) = 7.0
#   DELTA/TD1 chr2 7899 [7799, 8000)  A: [7850, 7860) = 1.5
#   genes 4, 5 at 15000 [14900, 15101)  A: [15000, 15010) = 6.0
BW_A = [("chr1", 990, 1010, 1.0), ("chr1", 1490, 1510, 3.0), ("chr1", 1990, 2010, 5.0),
        ("chr1", 10790, 10810, 2.0), ("chr1", 10990, 11000, 4.0), ("chr1", 15000, 15010, 6.0),
        ("chr2", 95, 105, 8.0), ("chr2", 295, 305, 7.0), ("chr2", 7850, 7860, 1.5)]
BW_B = [("chr1", 990, 1010, 9.0), ("chr1", 1990, 2010, 1.0), ("chr1", 10790, 10810, 2.0),
        ("chr1", 10990, 11000, 2.0)]


@pytest.fixture
def bw_a(tmp_path):
    return write_bw(tmp_path / "a.bw", BW_A)


@pytest.fixture
def bw_b(tmp_path):
    return write_bw(tmp_path / "b.bw", BW_B)


# peaks over the three ALPHA transcript starts, and over TA2's only
GA_PEAKS = [("chr1", 950, 1050), ("chr1", 1450, 1550), ("chr1", 1950, 2050)]
TA2_PEAK = [("chr1", 1950, 2050)]


# ── Genes.read ───────────────────────────────────────────────────────────────

def test_make_records_point_to_distinct_intervals(G, main_gtf):
    s = snap(G)
    assert s["genes"] == EXP_GENES
    assert s["transcripts"] == EXP_TRANSCRIPTS
    assert s["links"] == EXP_LINKS
    assert s["sizes"] == EXP_SIZES
    assert G.filename == main_gtf
    for L in (G.spans, G.tss, G.features):                        # intervals once
        assert len(set(uids(L))) == len(L)


def test_make_shares_rows_between_records(G):
    g, t, k = G.genes, G.transcripts, G.links
    assert g["span"][0] == t["span"][0]                           # ALPHA body == TA1 body: one spans row
    assert g["tss"][0] == t["tss"][0]                             # ALPHA starts where TA1 starts
    assert g["tss"][1] == t["tss"][3]                             # BETA (-) start 10999 == TB1's
    assert g["tss"][4] == g["tss"][5]                             # genes 4 and 5 share a start
    assert g["tss"][2] != t["tss"][5]                             # GAMMA: record start 100, transcript 300
    shared = {int(f) for f, (_, u, _, _) in zip(k["feature"], EXP_LINKS) if u == "chr1:2000-2500(+)"}
    assert len(shared) == 1                                       # exon of TA1/TA2 and CDS of TA1/TA3


def test_make_column_dtypes_and_read_only(G):
    g, t, k = G.genes, G.transcripts, G.links
    assert g["strand"].dtype == np.int8 and g["span"].dtype == np.int64 and g["tss"].dtype == np.int64
    assert all(t[c].dtype == np.int64 for c in ("gene", "span", "tss"))
    assert k["transcript"].dtype == np.int64 and k["feature"].dtype == np.int64
    assert k["kind"].dtype == np.int8 and k["exon_number"].dtype == np.int32
    for table in (g, t, k):
        for name, col in table.items():
            assert isinstance(col, np.ndarray) and not col.flags.writeable, name


def test_make_assembly_shared_and_extended(main_gtf):
    a = Assembly(["chrX"], sizes=SIZES)
    G = Genes.read(main_gtf, assembly=a)
    assert G.spans.assembly is a and G.tss.assembly is a and G.features.assembly is a
    assert {"chr1", "chr2", "chrX"} <= set(a.names)
    fresh = Genes.read(main_gtf)
    assert fresh.spans.assembly is fresh.tss.assembly is fresh.features.assembly


def test_make_chr_map_and_path_argument(tmp_path):
    p = tmp_path / "ens.gtf"
    p.write_text(MAIN_GTF.replace("chr1\t", "1\t"))
    G = Genes.read(p, chr_map={"1": "chr1"})                       # PathLike accepted, unmapped chr2 kept
    assert snap(G) == snap(Genes.read(write(tmp_path, "m.gtf", MAIN_GTF)))
    assert G.filename == str(p)


def test_make_gz_and_sniffed_names(tmp_path, G):
    p = tmp_path / "main.gtf.gz"
    with gzip.open(p, "wt") as f:
        f.write(MAIN_GTF)
    assert snap(Genes.read(str(p))) == snap(G)
    assert snap(Genes.read(write(tmp_path, "main.txt", MAIN_GTF))) == snap(G)     # sniffed as GTF


def test_make_record_rules(tmp_path):
    rows = [
        _gene("chr1", 101, 200, "+", "G1"),                                   # no gene_name / gene_type
        _gene("chr1", 151, 300, "+", "G1", "DUP", "x"),                       # repeated gene_id: first kept
        _tx("chr1", 101, 200, "+", "G1", "T1"),
        _ft("chr1", "exon", 101, 150, "+", "G1", "T1", "x"),                  # non-numeric exon_number -> 0
        _tx("chr1", 401, 500, ".", "G2", "T1"),                               # T1 again, other gene, no gene record
        _ft("chr1", "exon", 401, 450, ".", "G2", "T1", 1),                    # links to (G2, T1) only
        _ft("chr1", "exon", 601, 650, "+", "G1", "T9", 1),                    # no transcript record: dropped
        _tx("chr1", 701, 800, "+", "G1", "T5"),
        _tx("chr1", 701, 800, "+", "G1", "T5"),                               # pair repeated within the gene
        _ft("chr1", "exon", 701, 750, "+", "G1", "T5", 1),                    # one link per matching record
    ]
    G = Genes.read(write(tmp_path, "r.gtf", gtf_text(rows)))
    s = snap(G)
    assert s["genes"][0] == ("G1", "G1", "", 1, "chr1:100-200(+)", "chr1:100-101(+)")
    assert [x[:3] for x in s["genes"]] == [("G1", "G1", ""), ("G2", "G2", "")]   # transcript-only gene appended
    assert [x[:2] for x in s["transcripts"]] == [("T1", 0), ("T1", 1), ("T5", 0), ("T5", 0)]
    assert s["links"] == [(0, "chr1:100-150(+)", 0, 0), (1, "chr1:400-450(.)", 0, 1),
                          (2, "chr1:700-750(+)", 0, 1), (3, "chr1:700-750(+)", 0, 1)]
    assert len(G.features) == 3


def test_make_without_transcript_lines(tmp_path):
    rows = [r for r in MAIN_ROWS if r[1] != "transcript"]
    G = Genes.read(write(tmp_path, "nt.gtf", gtf_text(rows)))
    assert len(G) == 6 and len(G.transcripts["transcript_id"]) == 0 and len(G.links["feature"]) == 0
    assert G.counts() == {"genes": 6, "transcripts": 0, "exons": 0, "CDS": 0, "UTR": 0}


def test_make_gene_name_key_and_unstranded_tss(tmp_path):
    rows = [_gene("chr1", 101, 200, ".", "G1", gene_symbol="SYM", biotype="lnc")]
    G = Genes.read(write(tmp_path, "k.gtf", gtf_text(rows)), gene_name_key="gene_symbol", gene_type_key="biotype")
    assert snap(G)["genes"] == [("G1", "SYM", "lnc", 0, "chr1:100-200(.)", "chr1:100-101(.)")]


GFF3 = """##gff-version 3
chr1\t.\tgene\t1001\t5000\t.\t+\t.\tID=gene:ENSG01.3;Name=ALPHA;biotype=protein_coding
chr1\t.\ttranscript\t1001\t5000\t.\t+\t.\tID=transcript:ENST11.1;Parent=gene:ENSG01.3
chr1\t.\texon\t1001\t1200\t.\t+\t.\tParent=transcript:ENST11.1;rank=1
chr1\t.\tCDS\t1101\t1200\t.\t+\t.\tParent=transcript:ENST11.1
chr1\t.\tfive_prime_UTR\t1001\t1100\t.\t+\t.\tParent=transcript:ENST11.1
chr1\t.\ttranscript\t2001\t5000\t.\t+\t.\tID=transcript:ENST12.1;Parent=gene:ENSG01.3
chr1\t.\texon\t2001\t2500\t.\t+\t.\tParent=transcript:ENST11.1,transcript:ENST12.1;rank=2
chr1\t.\texon\t4001\t4800\t.\t+\t.\tParent=transcript:ENST12.1;rank=3
chr1\t.\tgene\t10001\t11000\t.\t-\t.\tID=gene:ENSG02.1;Name=BETA;gene_biotype=lncRNA
chr1\t.\ttranscript\t10001\t11000\t.\t-\t.\tID=transcript:ENST21.1;Parent=gene:ENSG02.1
chr1\t.\texon\t10001\t10400\t.\t-\t.\tParent=transcript:ENST21.1;rank=2
"""


def _gff3_check(G):
    s = snap(G)
    assert s["genes"] == [("ENSG01.3", "ALPHA", "protein_coding", 1, "chr1:1000-5000(+)", "chr1:1000-1001(+)"),
                          ("ENSG02.1", "BETA", "lncRNA", 2, "chr1:10000-11000(-)", "chr1:10999-11000(-)")]
    assert [x[:2] for x in s["transcripts"]] == [("ENST11.1", 0), ("ENST12.1", 0), ("ENST21.1", 1)]
    tid = list(G.transcripts["transcript_id"])
    links = sorted((tid[a], u, kd, n) for a, u, kd, n in s["links"])
    assert links == sorted([
        ("ENST11.1", "chr1:1000-1200(+)", 0, 1), ("ENST11.1", "chr1:1100-1200(+)", 1, 0),
        ("ENST11.1", "chr1:1000-1100(+)", 2, 0), ("ENST11.1", "chr1:2000-2500(+)", 0, 2),
        ("ENST12.1", "chr1:2000-2500(+)", 0, 2), ("ENST12.1", "chr1:4000-4800(+)", 0, 3),
        ("ENST21.1", "chr1:10000-10400(-)", 0, 2)])               # the two-parent exon is exploded


@pytest.mark.parametrize("name", ["a.gff3", "a.gff", "a.txt", "a.gff3.gz"])
def test_make_gff3(tmp_path, name):
    p = tmp_path / name
    if name.endswith(".gz"):
        with gzip.open(p, "wt") as f:
            f.write(GFF3)
    else:
        p.write_text(GFF3)
    _gff3_check(Genes.read(str(p)))


# ── Genes.read_ucsc ──────────────────────────────────────────────────────────

REFFLAT = "\n".join("\t".join(map(str, r)) for r in [
    ("#geneName", "name", "chrom", "strand", "txStart", "txEnd", "cdsStart", "cdsEnd", "exonCount",
     "exonStarts", "exonEnds"),
    ("GENE_U", "NM_1", "chr1", "+", 1000, 5000, 1100, 4300, 3, "1000,2000,4000,", "1200,2500,5000,"),
    ("GENE_U", "NM_2", "chr1", "+", 2000, 6000, 6000, 6000, 2, "2000,5500,", "2500,6000,"),
    ("GENE_U", "NM_1", "chr1", "+", 3000, 5000, 5000, 5000, 1, "3000,", "5000,"),
    ("GENE_M", "NM_3", "chr1", "-", 8000, 9000, 8200, 8800, 2, "8000,8500,", "8300,9000,"),
    ("GENE_U", "NM_4", "chr5", "+", 100, 200, 100, 100, 1, "100,", "200,"),
    ("GENE#X", "NM_5", "chr1", "+", 12000, 13000, 13000, 13000, 1, "12000,", "13000,"),
]) + "\n"

UCSC_LINKS = sorted([  # (transcript_id, feature, kind); NM_1: exon [2000, 2500) is wholly CDS
    ("NM_1", "chr1:1000-1200(+)", 0), ("NM_1", "chr1:2000-2500(+)", 0), ("NM_1", "chr1:4000-5000(+)", 0),
    ("NM_1", "chr1:1100-1200(+)", 1), ("NM_1", "chr1:2000-2500(+)", 1), ("NM_1", "chr1:4000-4300(+)", 1),
    ("NM_1", "chr1:1000-1100(+)", 2), ("NM_1", "chr1:4300-5000(+)", 3),
    ("NM_2", "chr1:2000-2500(+)", 0), ("NM_2", "chr1:5500-6000(+)", 0),
    ("NM_1__2", "chr1:3000-5000(+)", 0),
    ("NM_3", "chr1:8000-8300(-)", 0), ("NM_3", "chr1:8500-9000(-)", 0),
    ("NM_3", "chr1:8200-8300(-)", 1), ("NM_3", "chr1:8500-8800(-)", 1),
    ("NM_3", "chr1:8800-9000(-)", 2), ("NM_3", "chr1:8000-8200(-)", 3),          # '-': 5' end is the high end
    ("NM_5", "chr1:12000-13000(+)", 0),
])


def _ucsc_links(G):
    s = snap(G)
    tid = list(G.transcripts["transcript_id"])
    return s, sorted((tid[a], u, kd) for a, u, kd, _ in s["links"])


def test_make_ucsc_refflat(tmp_path):
    path = write(tmp_path, "refFlat.txt", REFFLAT)
    a = Assembly()
    G = Genes.read_ucsc(path, assembly=a)
    assert G.spans.assembly is a and "chr1" in a.names
    s, links = _ucsc_links(G)
    assert G.filename == path
    assert s["genes"] == [("GENE_U", "GENE_U", "", 1, "chr1:1000-6000(+)", "chr1:1000-1001(+)"),
                          ("GENE_M", "GENE_M", "", 2, "chr1:8000-9000(-)", "chr1:8999-9000(-)"),
                          ("GENE#X", "GENE#X", "", 1, "chr1:12000-13000(+)", "chr1:12000-12001(+)")]
    assert s["transcripts"] == [("NM_1", 0, "chr1:1000-5000(+)", "chr1:1000-1001(+)"),
                                ("NM_2", 0, "chr1:2000-6000(+)", "chr1:2000-2001(+)"),
                                ("NM_1__2", 0, "chr1:3000-5000(+)", "chr1:3000-3001(+)"),
                                ("NM_3", 1, "chr1:8000-9000(-)", "chr1:8999-9000(-)"),
                                ("NM_5", 2, "chr1:12000-13000(+)", "chr1:12000-12001(+)")]
    assert links == UCSC_LINKS
    assert len(G.features) == 16 and len(set(uids(G.features))) == 16
    exon_no = {(G.transcripts["transcript_id"][a], u): n for a, u, kd, n in s["links"] if kd == 0}
    assert exon_no[("NM_1", "chr1:1000-1200(+)")] == 1 and exon_no[("NM_1", "chr1:4000-5000(+)")] == 3
    assert exon_no[("NM_3", "chr1:8500-9000(-)")] == 1 and exon_no[("NM_3", "chr1:8000-8300(-)")] == 2
    assert G.counts() == {"genes": 3, "transcripts": 5, "exons": 9, "CDS": 5, "UTR": 4}
    assert 4 not in set(G.links["kind"].tolist())


def test_make_ucsc_keep_alt_contigs(tmp_path):
    G = Genes.read_ucsc(write(tmp_path, "refFlat.txt", REFFLAT), keep_alt_contigs=True)
    s = snap(G)
    assert [x[0] for x in s["genes"]] == ["GENE_U", "GENE_M", "GENE_U__chr5", "GENE#X"]
    assert s["genes"][2][4] == "chr5:100-200(+)"                  # gene_name of the copy: page leaves it open
    assert [x[:2] for x in s["transcripts"]] == [("NM_1", 0), ("NM_2", 0), ("NM_1__2", 0), ("NM_3", 1),
                                                 ("NM_4", 2), ("NM_5", 3)]


GP_ROW = ("NM_1", "chr1", "+", 1000, 5000, 1100, 4300, 3, "1000,2000,4000,", "1200,2500,5000,")


@pytest.mark.parametrize("row, symbol", [
    (("585",) + GP_ROW + ("0", "GENE_U", "cmpl", "cmpl", "0,0,0,"), "GENE_U"),      # refGene with bin + name2
    (GP_ROW + ("0", "GENE_U", "cmpl", "cmpl", "0,0,0,"), "GENE_U"),                 # genePredExt, no bin
    (("ENST1",) + GP_ROW[1:] + ("P1", "uc001.1"), "ENST1"),                         # knownGene: symbol = name
    (GP_ROW, "NM_1"),                                                               # plain genePred
])
def test_make_ucsc_genepred_layouts(tmp_path, row, symbol):
    G = Genes.read_ucsc(write(tmp_path, "gp.txt", "\t".join(map(str, row)) + "\n"))
    s, links = _ucsc_links(G)
    assert s["genes"] == [(symbol, symbol, "", 1, "chr1:1000-5000(+)", "chr1:1000-1001(+)")]
    assert [u for _, u, _ in links] == sorted(u for t, u, _ in UCSC_LINKS if t == "NM_1")


def test_make_ucsc_chr_map_and_rejects_gtf(tmp_path):
    G = Genes.read_ucsc(write(tmp_path, "refFlat.txt", REFFLAT), chr_map={"chr1": "1"})
    assert snap(G)["genes"][0][4] == "1:1000-6000(+)"
    with pytest.raises(ValueError):
        Genes.read_ucsc(write(tmp_path, "x.gtf", MAIN_GTF))


def test_make_ucsc_with_peaks_selects(tmp_path):
    G = Genes.read_ucsc(write(tmp_path, "refFlat.txt", REFFLAT), cre=loci(("chr1", 1950, 2050)), r=R,
                        kw={"verbose": False})
    assert G.genes["canonical"].tolist() == [1, 3, 4]              # NM_2 starts at 2000; others fall back


# ── Genes.from_frame ─────────────────────────────────────────────────────────

def gtf_frame(rows):
    recs = [dict(seqname=c, feature=f, start=s, end=e, strand=st, gene_id=a.get("gene_id"),
                 transcript_id=a.get("transcript_id"), gene_name=a.get("gene_name"), gene_type=a.get("gene_type"),
                 exon_number=int(a["exon_number"]) if "exon_number" in a else None)
            for c, f, s, e, st, a in rows]
    df = pd.DataFrame(recs)
    df["exon_number"] = df["exon_number"].astype("Int64")
    return df


def test_from_frame_matches_make(G):
    df = gtf_frame(MAIN_ROWS)
    F = Genes.from_frame(df)                                       # 1-based by default
    assert snap(F) == snap(G) and F.filename is None
    assert snap(Genes.from_frame(df.assign(start=df.start - 1), one_based=False)) == snap(G)
    assert snap(Genes.from_frame(df.rename(columns={"start": "Start"}).assign(Start=df.start - 1))) == snap(G)
    up = df.rename(columns={"seqname": "CHROM", "feature": "Type", "start": "START", "end": "END"})
    assert snap(Genes.from_frame(up)) == snap(G)                    # case-insensitive names
    import polars as pl
    assert snap(Genes.from_frame(pl.from_pandas(df))) == snap(G)
    a = Assembly(["chrZ"])
    assert Genes.from_frame(df, assembly=a).spans.assembly is a and "chr2" in a.names


def test_from_frame_missing_strand_and_errors():
    df = gtf_frame(MAIN_ROWS[:5])
    G = Genes.from_frame(df.drop(columns=["strand"]))
    assert snap(G)["genes"][0][3:] == (0, "chr1:1000-5000(.)", "chr1:1000-1001(.)")
    for col in ("seqname", "feature", "start", "end", "gene_id", "transcript_id"):
        with pytest.raises(ValueError):
            Genes.from_frame(df.drop(columns=[col]))
    with pytest.raises(ValueError):
        Genes.from_frame(df.assign(transcript_id=None))


def test_from_frame_transcript_id_repeated_across_genes():
    rows = [_gene("chr1", 101, 200, "+", "G1", "A"), _tx("chr1", 101, 200, "+", "G1", "T1"),
            _ft("chr1", "exon", 101, 150, "+", "G1", "T1", 1),
            _gene("chr1", 301, 400, "+", "G2", "B"), _tx("chr1", 301, 400, "+", "G2", "T1"),
            _ft("chr1", "exon", 301, 350, "+", "G2", "T1", 1)]
    s = snap(Genes.from_frame(gtf_frame(rows)))
    assert [x[:2] for x in s["transcripts"]] == [("T1", 0), ("T1", 1)]
    assert [x[:2] for x in s["links"]] == [(0, "chr1:100-150(+)"), (1, "chr1:300-350(+)")]


# ── Genes.__init__ ───────────────────────────────────────────────────────────

def _parts(**over):
    a = Assembly(["chr1"])
    spans = Loci([0, 0], [100, 100], [500, 300], [1, 1], assembly=a)      # gene/t0 body, t1 body
    tss = Loci([0], [100], [101], [1], assembly=a)
    feats = Loci([0, 0], [100, 200], [200, 300], [1, 1], assembly=a)
    genes = {"gene_id": np.array(["g1"], object), "gene_name": np.array(["N1"], object),
             "gene_type": np.array(["t"], object), "strand": np.array([1], np.int8),
             "span": np.array([0]), "tss": np.array([0])}
    transcripts = {"transcript_id": np.array(["t0", "t1"], object), "gene": np.array([0, 0]),
                   "span": np.array([0, 1]), "tss": np.array([0, 0])}
    links = {"transcript": np.array([0, 1, 1]), "feature": np.array([0, 1, 0]),
             "kind": np.array([0, 4, 0], np.int8), "exon_number": np.array([1, 0, 1], np.int32)}
    parts = dict(genes=genes, transcripts=transcripts, links=links, spans=spans, tss=tss, features=feats)
    parts.update(over)
    return parts


def _build(p, **kw):
    return Genes(p["genes"], p["transcripts"], p["links"], p["spans"], p["tss"], p["features"], **kw)


def test_init_stores_frozen_read_only_tables():
    p = _parts()
    shared = np.array([0], np.int64)
    shared.flags.writeable = False
    p["genes"]["span"] = shared
    G = _build(p, filename="x.gtf")
    assert G.filename == "x.gtf" and len(G) == 1
    assert G.spans is p["spans"] and G.tss is p["tss"] and G.features is p["features"]
    assert G.genes.frozen == {"span", "tss"}
    assert G.transcripts.frozen == {"gene", "span", "tss"}
    assert G.links.frozen == {"transcript", "feature"}
    assert np.shares_memory(G.genes["span"], shared)               # read-only int64 input is shared
    p["links"]["exon_number"][0] = 99                              # a writable input is copied
    p["genes"]["gene_name"][0] = "CHANGED"
    assert G.links["exon_number"].tolist() == [1, 0, 1] and G.genes["gene_name"][0] == "N1"
    assert p["links"]["exon_number"].flags.writeable               # the caller's array stays writable
    assert all(not c.flags.writeable for t in (G.genes, G.transcripts, G.links) for c in t.values())


def test_init_kind_4_links():
    G = _build(_parts())
    assert G.counts() == {"genes": 1, "transcripts": 2, "exons": 2, "CDS": 0, "UTR": 1}
    assert len(G.annot["utr5"]) == 0 and len(G.annot["utr3"]) == 0      # kind 4 is in no class
    assert uids(G.annot["exon"]) == ["chr1:100-200(+)"]
    assert G.to_pandas("links")["kind"].astype(str).tolist() == ["exon", "UTR", "exon"]


def test_init_errors():
    p = _parts()
    with pytest.raises(TypeError):
        _build({**p, "genes": pd.DataFrame(p["genes"])})
    with pytest.raises(TypeError):
        _build({**p, "spans": [("chr1", 100, 500)]})
    g = dict(p["genes"])
    del g["gene_type"]
    with pytest.raises(ValueError, match="gene_type"):
        _build({**p, "genes": g})
    with pytest.raises(ValueError, match="exon_number"):
        _build({**p, "links": {k: v for k, v in p["links"].items() if k != "exon_number"}})
    with pytest.raises(ValueError):                                # columns of one table differ in length
        _build({**p, "transcripts": {**p["transcripts"], "gene": np.array([0])}})
    with pytest.raises(ValueError, match="span"):                  # row out of range of spans
        _build({**p, "genes": {**p["genes"], "span": np.array([2])}})
    with pytest.raises(ValueError, match="feature"):
        _build({**p, "links": {**p["links"], "feature": np.array([0, 1, 2])}})
    with pytest.raises(ValueError, match="gene"):                  # transcripts.gene >= number of genes
        _build({**p, "transcripts": {**p["transcripts"], "gene": np.array([0, 1])}})
    with pytest.raises(ValueError):                                # Loci on another Assembly object
        _build({**p, "tss": Loci([0], [100], [101], [1], assembly=Assembly(["chr1"]))})


# ── class invariants: read-only columns, frozen keys, no setters ─────────────

INDEX_KEYS = [("genes", "span"), ("genes", "tss"), ("transcripts", "gene"), ("transcripts", "span"),
              ("transcripts", "tss"), ("links", "transcript"), ("links", "feature")]


def test_index_keys_frozen(G):
    for tname, key in INDEX_KEYS:
        table = getattr(G, tname)
        before = table[key]
        with pytest.raises(ValueError):
            before[0] = 0                                          # read-only array
        with pytest.raises(ValueError, match=key):
            table[key] = np.zeros_like(before)
        with pytest.raises(ValueError, match=key):
            setattr(table, key, np.zeros_like(before))
        with pytest.raises(ValueError, match=key):
            del table[key]
        with pytest.raises(ValueError, match=key):
            table.pop(key)
        with pytest.raises(ValueError, match=key):
            table.update({key: np.zeros_like(before)})
        assert table[key] is before
    assert snap(G)["genes"] == EXP_GENES


def test_record_columns_replaced_not_edited(G):
    with pytest.raises(ValueError):
        G.genes["gene_name"][0] = "X"
    with pytest.raises(ValueError):
        G.links["kind"][0] = 1
    with pytest.raises(ValueError):
        G.spans.starts[0] = 0
    arr = np.arange(6.0)
    G.genes["score"] = arr                                         # adding a column is allowed
    assert not G.genes["score"].flags.writeable and arr.flags.writeable
    arr[0] = 99.0
    assert G.genes["score"][0] == 0.0


@pytest.mark.parametrize("name", ["genes", "transcripts", "links", "spans", "tss", "features"])
def test_table_attributes_have_no_setter(G, name):
    with pytest.raises(AttributeError):
        setattr(G, name, getattr(G, name))


# ── container protocol ───────────────────────────────────────────────────────

def test_len_iter_and_integer_keys(G):
    assert len(G) == 6
    views = list(G)
    assert all(isinstance(v, gm.GeneView) for v in views) and [v.row for v in views] == list(range(6))
    assert [v.gene_name for v in views] == ["ALPHA", "BETA", "GAMMA", "DELTA", "BETA", "ZETA"]
    assert G[-1].row == 5 and G[-6].row == 0 and G[np.int64(2)].gene_name == "GAMMA"
    for key in (6, -7, 100):
        with pytest.raises(IndexError):
            G[key]
    assert 0 not in G and 2 not in G                               # int in G is always False


def test_string_keys_ignore_case_and_version(G):
    assert G["ENSG01.3"].row == 0
    for key in ("ensg01.3", "ENSG01", "ENSG01.99", "Alpha", "alpha"):
        assert G[key].row == 0, key
    assert G["ENSG05"].row == 4 and G["zeta"].row == 5 and G["ensg02"].row == 1
    with pytest.raises(KeyError) as err:                           # two genes are named BETA
        G["beta"]
    assert "ENSG02.1" in str(err.value) and "ENSG05.1" in str(err.value)
    assert "beta" in G and "BETA" in G and "ENSG02" in G and "nothing" not in G
    with pytest.raises(KeyError, match="(?i)alpha"):               # close match offered
        G["ALPH"]
    with pytest.raises(KeyError):
        G["qqqqqqqq"]


LOOKUP_GTF = gtf_text([
    _gene("chr1", 101, 200, "+", "ENSG07.3", "X7"),
    _gene("chr1", 301, 400, "+", "ENSG07.4_PAR_Y", "Y7"),
    _gene("chr1", 501, 600, "+", "MYC", "MYC1"),
    _gene("chr1", 701, 800, "+", "ENSG08.1", "myc"),
])


def test_string_keys_par_y_and_exact_id(tmp_path):
    G = Genes.read(write(tmp_path, "l.gtf", LOOKUP_GTF))
    assert G["ENSG07.9_PAR_Y"].row == 1 and G["ENSG07_PAR_Y"].row == 1
    assert G["ENSG07.1"].row == 0 and G["ENSG07"].row == 0           # the X copy, not the PAR_Y one
    assert G["MYC"].row == 2                                       # exact gene_id beats the name 'myc'
    with pytest.raises(KeyError):                                  # name 'myc' and id 'MYC' ignoring case
        G["myc"]
    assert "myc" in G


# ── Genes.find / Genes.rows ──────────────────────────────────────────────────

def test_find(G):
    hits = G.find("ta")
    assert all(isinstance(v, gm.GeneView) for v in hits)
    assert [v.row for v in hits] == [1, 3, 4, 5]                   # BETA, DELTA, BETA, ZETA
    assert [v.row for v in G.find("TA")] == [1, 3, 4, 5]
    assert G.find("ENSG") == []                                    # gene_name only
    assert G.find("a.p") == []                                     # plain substring, not a regex
    assert G.find("zzz") == []


def test_rows(G):
    r = G.rows(["alpha", "ENSG03.2", "zeta", "ENSG04"])
    assert r.dtype == np.int64 and r.tolist() == [0, 2, 5, 3]
    assert G.rows("alpha").tolist() == [0]
    assert G.rows(["alpha", "nothing"], missing=-1).tolist() == [0, -1]
    with pytest.raises(KeyError):
        G.rows(["beta"], missing=-1)                               # ambiguity is not 'missing'
    with pytest.raises(KeyError, match="(?i)alpha"):
        G.rows(["zeta", "ALPH"])


# ── Genes.take / Genes.overlaps ──────────────────────────────────────────────

def _in_order(sub, full):
    pos = [full.index(u) for u in sub]
    return pos == sorted(pos)


def test_take_rows_renumbers_and_keeps_intervals_in_order(G):
    T = G.take([2, 0])
    s = snap(T)
    assert s["genes"] == [EXP_GENES[2], EXP_GENES[0]]
    assert s["transcripts"] == [(t, 1, sp, ts) for t, _, sp, ts in EXP_TRANSCRIPTS[:3]] + [
        (t, 0, sp, ts) for t, _, sp, ts in EXP_TRANSCRIPTS[5:6]]
    assert s["links"] == [x for x in EXP_LINKS if x[0] < 3] + [(3, u, k, n) for t, u, k, n in EXP_LINKS if t == 5]
    assert s["sizes"] == (5, 5, 18)
    for name in ("spans", "tss", "features"):
        assert _in_order(uids(getattr(T, name)), uids(getattr(G, name))), name
    assert T.spans.assembly is G.spans.assembly and T.filename == G.filename
    assert snap(G)["genes"] == EXP_GENES                           # source unchanged


def test_take_mask_and_errors(G):
    m = G.genes["gene_type"] == "protein_coding"
    assert list(G.take(m).genes["gene_id"]) == ["ENSG01.3", "ENSG03.2"]
    assert snap(G.take(m.tolist())) == snap(G.take(m))             # list of bools = mask
    assert len(G.take(np.zeros(6, bool))) == 0
    with pytest.raises(ValueError):
        G.take([0, 0])
    with pytest.raises(ValueError):
        G.take(np.ones(5, bool))
    with pytest.raises(IndexError):
        G.take([6])


def test_take_renumbers_canonical(G):
    S = G.select_isoforms(loci(*TA2_PEAK), r=R, verbose=False)
    assert S.take([2, 0, 4]).genes["canonical"].tolist() == [3, 1, -1]   # TC1 is row 3, TA2 row 1 in the result


@pytest.mark.parametrize("region, rows", [
    ("chr1:1,500-2,000", [0]),
    ("chr1:10,000-15,001", [1, 4, 5]),
    ("chr1:11,000-15,000", []),                                    # half-open: touches BETA's end, gene 4's start
    (Locus("chr1", 4900, 5000), [0]),
])
def test_overlaps_region(G, region, rows):
    O = G.overlaps(region)
    mask = np.isin(np.arange(6), rows)
    assert snap(O) == snap(G.take(mask))
    assert list(O.genes["gene_id"]) == [EXP_GENES[i][0] for i in rows]


def test_overlaps_loci_and_whole_transcripts(G):
    O = G.overlaps(loci(("chr2", 7000, 7600), ("chr1", 15400, 15401)))
    assert list(O.genes["gene_id"]) == ["ENSG04.1", "ENSG05.1", "ENSG06.1"]
    O = G.overlaps("chr1:4,900-5,000")
    assert list(O.transcripts["transcript_id"]) == ["ENST11.1", "ENST12.1", "ENST10.2"]   # kept whole
    with pytest.raises(ValueError, match="rename_chroms"):
        G.overlaps(loci(("1", 100, 200)))


def test_overlaps_tests_the_winner_body_after_collapse(G):
    S = G.select_isoforms(loci(*TA2_PEAK), r=R, verbose=False)     # ALPHA's body becomes [2000, 5000)
    assert len(G.overlaps("chr1:1,000-1,500")) == 1
    assert len(S.overlaps("chr1:1,000-1,500")) == 0                # TA1 reaches in, the body does not


# ── Genes.promoters ──────────────────────────────────────────────────────────

def test_promoters_aligned_to_tss_and_clipped(G):
    for r in (R, 1000):
        P = G.promoters(r)
        t = G.tss.starts
        size = np.array([SIZES[c] for c in G.tss.chroms])
        assert len(P) == len(G.tss) and P.assembly is G.tss.assembly
        assert list(P.cols) == ["gene_id", "gene_name", "gene_type", "transcript_id"]
        assert P.starts.tolist() == np.maximum(0, t - r).tolist()
        assert P.ends.tolist() == np.minimum(t + r + 1, size).tolist()
        assert P.strands.tolist() == G.tss.strands.tolist() and list(P.chroms) == list(G.tss.chroms)
    P = G.promoters(1000)
    assert uids(P, [G.genes["tss"][2]]) == ["chr2:0-1101(+)"]              # clipped at 0
    assert uids(P, [G.genes["tss"][3]]) == ["chr2:6899-8000(-)"]           # clipped at the chromosome end
    assert uids(P, [G.transcripts["tss"][4]]) == ["chr1:9799-11800(-)"]
    assert uids(G.promoters()) == uids(P)                                  # default r = 1000
    assert uids(G.promoters(R), [G.genes["tss"][0]]) == ["chr1:900-1101(+)"]  # nothing stored between calls


def test_promoters_unclipped_without_sizes_and_collision(G, main_gtf):
    P = Genes.read(main_gtf).promoters(1000)                               # Assembly without sizes
    assert "chr2:6899-8900(-)" in uids(P)
    with pytest.raises(ValueError):                                        # chr2 starts 100 and 300 both
        G.promoters(9000)                                                  # become [0, 8000)


# per start (a row of G.tss): (gene_id, gene_name, transcript_id) of the gene and transcript there
START_OF = {
    "chr1:1000-1001(+)": ("ENSG01.3", "ALPHA", "ENST11.1"),     # the gene record and TA1, its longest
    "chr1:1500-1501(+)": ("ENSG01.3", "ALPHA", "ENST10.2"),
    "chr1:2000-2001(+)": ("ENSG01.3", "ALPHA", "ENST12.1"),
    "chr1:10799-10800(-)": ("ENSG02.1", "BETA", "ENST22.1"),
    "chr1:10999-11000(-)": ("ENSG02.1", "BETA", "ENST21.1"),
    "chr1:15000-15001(+)": ("ENSG05.1", "BETA", None),          # genes 4 and 5, no transcript: the lower row
    "chr2:100-101(+)": ("ENSG03.2", "GAMMA", None),             # the gene record's own start
    "chr2:300-301(+)": ("ENSG03.2", "GAMMA", "ENST31.1"),
    "chr2:7899-7900(-)": ("ENSG04.1", "DELTA", "ENST41.1"),
}


def test_promoters_carry_the_gene_and_the_transcript_that_start_there(G):
    P = G.promoters(R)
    starts = uids(G.tss)
    assert [(a, b, c) for a, b, c in zip(P["gene_id"], P["gene_name"], P["transcript_id"])] == \
        [START_OF[u] for u in starts]
    gtype = dict(zip(G.genes["gene_id"], G.genes["gene_type"]))
    assert P["gene_type"].tolist() == [gtype[START_OF[u][0]] for u in starts]
    G["tpm"] = np.arange(6.0)
    assert G.promoters(R)["tpm"].tolist() == [float(G.rows(START_OF[u][0])[0]) for u in starts]
    near = G.promoters(R) & loci(("chr1", 1450, 1460), ("chr1", 10950, 10960), ("chr2", 7000, 7001))
    assert sorted(zip(near["gene_name"], near["transcript_id"])) == [("ALPHA", "ENST10.2"), ("BETA", "ENST21.1")]


def test_gene_columns_read_back_as_cols(G):
    assert list(G.cols) == ["gene_id", "gene_name", "gene_type"]
    assert G.cols["gene_name"].tolist() == [x[1] for x in EXP_GENES]
    G["tpm"] = [1.0, 2.0, 3.0, 4.0, 5.0, 6.0]
    assert list(G.cols) == ["gene_id", "gene_name", "gene_type", "tpm"]
    assert G.cols.tpm.tolist() == [1.0, 2.0, 3.0, 4.0, 5.0, 6.0] and not G.cols["tpm"].flags.writeable
    with pytest.raises(ValueError):
        G.cols.tpm[0] = 9.0
    with pytest.raises(ValueError):
        G.cols["tpm"] = np.zeros(6)                                        # set a column with G["tpm"] = ...
    assert G["ZETA"].gene_id == "ENSG06.1"                                 # [] stays a gene lookup
    with pytest.raises(KeyError, match="no gene named 'tpm'"):
        G["tpm"]
    S = G.where("tpm > 4")
    assert S.cols["tpm"].tolist() == [5.0, 6.0] and S.cols["gene_name"].tolist() == ["BETA", "ZETA"]


# the promoter a gene stands at in an operator: 1,000 bases each side of the start of its canonical,
# else longest, transcript (else its own start), clipped at the chromosome ends
WINDOW = {"ENSG01.3": ("chr1", 0, 2001), "ENSG02.1": ("chr1", 9999, 12000), "ENSG03.2": ("chr2", 0, 1301),
          "ENSG04.1": ("chr2", 6899, 8000), "ENSG05.1": ("chr1", 14000, 16001), "ENSG06.1": ("chr1", 14000, 16001)}


def _hits(L, window):
    c, s, e = window
    return (L.chroms == c) & (L.starts < e) & (L.ends > s)


@pytest.mark.parametrize("key", ["ALPHA", "ENSG02.1", "GAMMA", "DELTA", "ENSG05.1", "ZETA"])
def test_one_gene_in_an_operator_is_the_one_gene_genes(G, key):
    cre = loci(("chr1", 1500, 1600), ("chr1", 4000, 4100), ("chr1", 10500, 10600), ("chr1", 11500, 11600),
               ("chr1", 12500, 12600), ("chr2", 200, 250), ("chr2", 7000, 7100), ("chr1", 15200, 15300))
    loops = Pairs.from_frame(pd.DataFrame({"chrom1": ["chr1", "chr1", "chr2", "chr1"],
                                           "start1": [1500, 11500, 200, 15200], "end1": [1600, 11600, 250, 15300],
                                           "chrom2": ["chr1", "chr2", "chr1", "chr1"],
                                           "start2": [12500, 7000, 4000, 1500], "end2": [12600, 7100, 4100, 1600]}))
    calls = Block(pd.DataFrame({"sample": ["P1", "P2", "P3"], "chrom": ["chr1", "chr2", "chr1"],
                                "start": [1550, 7050, 15250], "end": [1551, 7051, 15251]}),
                  at=("chrom", "start", "end"))
    one = G[key]
    ref = G.where(gene_id=one.gene_id)
    if key in ("ALPHA", "GAMMA", "DELTA", "ZETA"):
        assert G.where(gene_name=key).genes["gene_id"].tolist() == [one.gene_id]
    w = _hits(cre, WINDOW[one.gene_id])                                    # the rows of cre in its promoter
    assert uids(cre & one) == uids(cre & ref) == uids(cre, np.flatnonzero(w))
    assert uids(cre - one) == uids(cre - ref) == uids(cre, np.flatnonzero(~w))
    for out, want in ((one & cre, ref & cre), (one - cre, ref - cre)):
        assert isinstance(out, Genes) and out.genes["gene_id"].tolist() == want.genes["gene_id"].tolist()
    assert (one & cre).genes["gene_id"].tolist() == ([one.gene_id] if w.any() else [])
    assert np.array_equal((one @ cre).array().toarray(), w[None, :].astype(int))
    assert np.array_equal((cre @ one).array().toarray(), w[:, None].astype(int))
    A = loops.anchors
    on = _hits(A, WINDOW[one.gene_id])
    far = np.zeros(len(cre), int)                                          # loops from the promoter to cre
    for i, j in zip(loops.a, loops.b):
        for x, y in ((i, j), (j, i)):
            if on[x]:
                far += cre.overlap_any(A.take([y])).astype(int)
    assert np.array_equal((one @ loops @ cre).array().toarray(), far[None, :])
    assert np.array_equal((cre @ loops @ one).array().toarray(), far[:, None])
    assert np.array_equal((one @ loops @ cre).array().toarray(), (ref @ loops @ cre).array().toarray())
    assert uids(cre & one @ loops) == uids(cre & ref @ loops) == uids(cre, np.flatnonzero(far > 0))
    assert uids((cre @ loops) & one) == uids((cre @ loops) & ref)
    hit = loops & one
    assert isinstance(hit, Pairs) and len(hit) == len(loops & ref) == (on[loops.a] | on[loops.b]).sum()
    assert len(loops - one) == len(loops) - len(hit)
    assert (calls & one)["sample"].tolist() == (calls & ref)["sample"].tolist() == \
        calls["sample"][_hits(Loci.from_frame(calls.to_pandas()), WINDOW[one.gene_id])].tolist()
    assert len(calls - one) == len(calls) - len(calls & one)


def test_one_gene_meets_at_its_promoter_not_its_body(G):
    cre = loci(("chr1", 4000, 4100), ("chr1", 11500, 11600))              # ALPHA's body; BETA's promoter only
    assert uids(cre & G["ALPHA"]) == [] and uids(cre & G["ENSG02.1"]) == ["chr1:11500-11600(.)"]
    with pytest.raises(KeyError, match="'BETA' names 2 genes"):            # a name two gene records share
        G["BETA"]
    both = G.where(gene_name="BETA")
    each = cre.overlap_any(Loci.from_records([WINDOW["ENSG02.1"], WINDOW["ENSG05.1"]]))
    assert uids(cre & both) == uids(cre, np.flatnonzero(each))
    assert uids(cre & both) == uids((cre & G["ENSG02.1"]) | (cre & G["ENSG05.1"]))


# ── Genes.annot ──────────────────────────────────────────────────────────────

def _cse(L):
    return list(zip(L.chroms, L.starts.tolist(), L.ends.tolist()))


def test_annot(G):
    a = G.annot
    assert set(a) == {"body", "exon", "utr5", "utr3"}                       # no 'prom'
    assert a is G.annot
    assert uids(a["body"]) == uids(G.spans, np.unique(G.genes["span"]))
    assert set(uids(a["body"])) == {x[4] for x in EXP_GENES}
    assert _cse(a["exon"]) == [("chr1", 1000, 1200), ("chr1", 1500, 2500), ("chr1", 4000, 5000),
                               ("chr1", 10000, 10400), ("chr1", 10600, 11000), ("chr2", 300, 1000),
                               ("chr2", 2000, 3000)]
    assert _cse(a["utr5"]) == [("chr1", 1000, 1100), ("chr1", 1500, 2100)]   # book-ended blocks fuse
    assert _cse(a["utr3"]) == [("chr1", 4200, 5000)]
    for k in ("exon", "utr5", "utr3"):
        assert len(a[k].cols) == 0


def test_annot_body_follows_the_winner_after_collapse(G):
    S = G.select_isoforms(loci(*TA2_PEAK), r=R, verbose=False)
    assert set(uids(S.annot["body"])) == {"chr1:2000-5000(+)", "chr1:10000-11000(-)", "chr2:300-3000(+)",
                                          "chr2:7500-7900(-)", "chr1:15000-15500(+)", "chr1:15000-16000(+)"}


# ── Genes.labels / Genes.annotations ─────────────────────────────────────────

# gene-start windows at r = 100: chr1 [900, 1101), [10899, 11100), [14900, 15101); chr2 [0, 201), [7799, 8000)
LQ = [("chr1", 1050, 1060, "+"),      # ALPHA's start window                       -> Promoter-TSS
      ("chr1", 1600, 1700, "-"),      # TA3 5'UTR [1500, 2000)                     -> 5UTR
      ("chr1", 4600, 4700, "."),      # 3'UTR [4200, 5000)                         -> 3UTR
      ("chr2", 7950, 7990, "."),      # DELTA's window                             -> Promoter-TSS
      ("chr1", 2100, 2200, "."),      # exon; TA2's start 2000 is not a gene start -> Exonic
      ("chr1", 3000, 3100, "."),      # ALPHA intron                               -> Intronic
      ("chr1", 12000, 12100, "."),    #                                            -> Intergenic
      ("chr1", 11100, 11200, "."),    # book-ended to BETA's window                -> Intergenic
      ("chr2", 150, 160, "."),        # GAMMA's record start window                -> Promoter-TSS
      ("chr1", 10300, 10350, "."),    # BETA exon, no UTR                          -> Exonic
      ("chr1", 5000, 5100, "."),      # book-ended to ALPHA's body                 -> Intergenic
      ("chr2", 1500, 1600, "."),      # GAMMA intron                               -> Intronic
      ("chr2", 2600, 2700, "."),      # GAMMA exon, no UTR annotated               -> Exonic
      ("chr1", 15400, 15450, ".")]    # body of genes 4/5 without exons            -> Intronic
EXP_LABELS_100 = [5, 4, 3, 5, 2, 1, 0, 0, 5, 2, 0, 1, 2, 1]
EXP_LABELS_1000 = [5, 5, 3, 5, 2, 1, 0, 5, 5, 5, 0, 1, 2, 5]


def test_labels_constant():
    assert list(gm.LABELS) == ["Intergenic", "Intronic", "Exonic", "3UTR", "5UTR", "Promoter-TSS"]
    assert gm.LABELS.dtype == object
    assert tuple(gm.KINDS) == ("exon", "CDS", "5UTR", "3UTR", "UTR")


def test_labels(G):
    L = loci(*LQ)
    lab = G.labels(L, r=R)
    assert lab.dtype == np.int8 and lab.flags.writeable and lab.tolist() == EXP_LABELS_100
    assert G.labels(L, r=1000).tolist() == EXP_LABELS_1000                 # window given per call
    assert G.labels(L).tolist() == EXP_LABELS_1000
    assert G.labels(L, r=R).tolist() == EXP_LABELS_100


def test_labels_follow_the_winner_start(G):
    L = loci(*LQ)
    S = G.select_isoforms(loci(*TA2_PEAK), r=R, collapse=False, verbose=False)
    exp = list(EXP_LABELS_100)
    exp[0] = 4          # ALPHA's start moved to 2000: [1050, 1060) is TA1's 5'UTR
    exp[4] = 5          # [2100, 2200) touches the window [1900, 2101)
    exp[8] = 1          # GAMMA's start moved to TC1's 300: [150, 160) is in the body, outside exons
    assert S.labels(L, r=R).tolist() == exp
    S2 = G.select_isoforms(loci(*TA2_PEAK), r=R, collapse=True, verbose=False)
    exp[8] = 0          # GAMMA's body is now TC1's [300, 3000)
    assert S2.labels(L, r=R).tolist() == exp


def test_labels_window_clipped_at_chromosome_end(G, main_gtf):
    L = loci(("chr2", 8100, 8200))
    assert G.labels(L, r=1000).tolist() == [0]                            # DELTA's window ends at 8000
    assert Genes.read(main_gtf).labels(L, r=1000).tolist() == [5]          # no sizes: [6899, 8900)


def test_labels_inputs_and_naming(G):
    with pytest.raises(TypeError, match="Loci.read"):
        G.labels([("chr1", 100, 200)])
    with pytest.raises(TypeError, match="Loci.read"):
        G.labels(loci(*LQ).to_pandas())
    with pytest.raises(ValueError, match="rename_chroms"):
        G.labels(loci(("1", 1050, 1060)))
    with pytest.warns(UserWarning):
        lab = G.labels(loci(("chr1", 1050, 1060), ("chr3", 100, 200)), r=R)
    assert lab.tolist() == [5, 0]
    assert "chr3" in G.spans.assembly.names


def test_annotations(G):
    L = loci(*LQ)
    df = G.annotations(L, r=R)
    assert isinstance(df, pd.DataFrame) and list(df.columns) == ["uid", "annotation"]
    assert df["uid"].tolist() == uids(L)
    assert df["annotation"].tolist() == list(gm.LABELS[EXP_LABELS_100])
    assert G.annotations(L)["annotation"].tolist() == list(gm.LABELS[EXP_LABELS_1000])
    with pytest.raises(TypeError):
        G.annotations([("chr1", 100, 200)])
    with pytest.raises(ValueError, match="rename_chroms"):
        G.annotations(loci(("1", 1050, 1060)))


# ── Genes.nearest ────────────────────────────────────────────────────────────

# starts searched: chr1 1000(+, ALPHA), 10999(-, BETA), 15000(+, genes 4 and 5); chr2 100(+, GAMMA), 7899(-, DELTA)
NQ = [(("chr1", 500, 600, "."), (0, "ALPHA", -400)),         # upstream of a + start
      (("chr1", 990, 1010, "-"), (0, "ALPHA", 0)),           # start inside; strand of L ignored
      (("chr1", 1001, 1100, "."), (0, "ALPHA", 0)),          # book-ended start: neighbour at 0
      (("chr1", 6000, 6100, "."), (1, "BETA", 4899)),        # right is closer; below a - start = downstream
      (("chr1", 12000, 12100, "."), (1, "BETA", -1000)),     # above a - start = upstream
      (("chr1", 5999, 6001, "."), (0, "ALPHA", 4998)),       # equal gaps: the left neighbour
      (("chr1", 15200, 15300, "."), (4, "BETA", 199)),       # two genes share the start: lowest gene row
      (("chr2", 3000, 3500, "."), (2, "GAMMA", 2899)),       # GAMMA's record start 100, not TC1's 300
      (("chr1", 900, 11100, "."), (0, "ALPHA", 0)),          # two starts inside: the lowest start
      (("chr1", 1001, 10999, "."), (0, "ALPHA", 0)),         # book-ended on both sides: the left one
      (("chr1", 1001, 11000, "."), (1, "BETA", 0)),          # a start inside beats a book-ended one
      (("chr2", 7950, 7960, "."), (3, "DELTA", -50))]


def _nearest_rows(df):
    return [(int(g), n, float(d)) for g, n, d in zip(df["gene"], df["gene_name"], df["distance"])]


def test_nearest(G):
    L = loci(*[q for q, _ in NQ])
    df = G.nearest(L)
    assert isinstance(df, pd.DataFrame) and len(df) == len(NQ)
    assert df["gene"].dtype == np.int64 and df["distance"].dtype == np.float64
    assert _nearest_rows(df) == [(g, n, float(d)) for _, (g, n, d) in NQ]


def test_nearest_max_distance(G):
    L = loci(*[q for q, _ in NQ])
    df = G.nearest(L, max_distance=1000)
    kept = [abs(d) <= 1000 for _, (_, _, d) in NQ]
    assert df["gene"].tolist() == [g if k else -1 for (_, (g, _, _)), k in zip(NQ, kept)]
    assert all(pd.isna(n) for n, k in zip(df["gene_name"], kept) if not k)      # None on pandas 2, NaN on pandas 3
    assert [n for n, k in zip(df["gene_name"], kept) if k] == [n for (_, (_, n, _)), k in zip(NQ, kept) if k]
    assert df["distance"][[not k for k in kept]].isna().all()
    assert df["distance"][kept].tolist() == [float(d) for (_, (_, _, d)), k in zip(NQ, kept) if k]


def test_nearest_unstranded_gene_sign(tmp_path):
    G = Genes.read(write(tmp_path, "u.gtf", gtf_text([_gene("chr1", 1001, 2000, ".", "G1", "U")])))
    df = G.nearest(loci(("chr1", 500, 600), ("chr1", 2500, 2600)))
    assert _nearest_rows(df) == [(0, "U", -400.0), (0, "U", 1499.0)]      # as on '+'


def test_nearest_missing_chromosome_and_inputs(G):
    with pytest.warns(UserWarning):
        df = G.nearest(loci(("chr3", 0, 10), ("chr1", 500, 600)))
    assert df["gene"].tolist() == [-1, 0] and pd.isna(df["gene_name"][0]) and np.isnan(df["distance"][0])
    assert "chr3" in G.spans.assembly.names
    with pytest.raises(TypeError, match="Loci.read"):
        G.nearest([("chr1", 500, 600)])
    with pytest.raises(ValueError, match="rename_chroms"):
        G.nearest(loci(("1", 500, 600)))


# ── Genes.select_isoforms ────────────────────────────────────────────────────

WIN = [1, 3, 5, 6]          # winner transcript rows of the genes 0-3 when only TA2's start has a peak


def test_select_isoforms_returns_new_object(G):
    S = G.select_isoforms(loci(*TA2_PEAK), r=R, verbose=False)
    assert isinstance(S, Genes) and S is not G
    assert S.genes["canonical"].dtype == np.int64 and S.genes["canonical"].tolist() == WIN + [-1, -1]
    t = S.transcripts
    assert t["tss_support"].dtype == bool
    assert t["tss_support"].tolist() == [False, True, False, False, False, False, False]   # fallbacks unsupported
    assert t["tss_score"].dtype == np.float64 and np.isnan(t["tss_score"]).all()           # no bigWig: not scored
    assert S.genes["tss"].tolist() == G.transcripts["tss"][WIN].tolist() + G.genes["tss"][4:].tolist()
    assert S.genes["span"].tolist() == G.transcripts["span"][WIN].tolist() + G.genes["span"][4:].tolist()
    assert S.spans is G.spans and S.tss is G.tss and S.features is G.features and S.links is G.links
    assert S.genes["gene_id"] is G.genes["gene_id"] and S.transcripts["span"] is G.transcripts["span"]
    assert S.genes.frozen == {"span", "tss"} and S.filename == G.filename
    assert snap(G) == {"genes": EXP_GENES, "transcripts": EXP_TRANSCRIPTS, "links": EXP_LINKS, "sizes": EXP_SIZES}
    assert "canonical" not in G.genes and "tss_score" not in G.transcripts
    assert S[0].tss == Locus("chr1", 2000, 2001, "+") and (S[0].start, S[0].end) == (2000, 5000)


def test_select_isoforms_collapse_false_moves_the_start_only(G):
    S = G.select_isoforms(loci(*TA2_PEAK), r=R, collapse=False, verbose=False)
    assert S.genes["span"].tolist() == G.genes["span"].tolist()
    assert S.genes["tss"].tolist() == G.transcripts["tss"][WIN].tolist() + G.genes["tss"][4:].tolist()
    assert S[0].tss == Locus("chr1", 2000, 2001, "+") and (S[0].start, S[0].end) == (1000, 5000)
    assert S[2].tss == Locus("chr2", 300, 301, "+")


def test_select_isoforms_rank_and_ties(G):
    both = loci(("chr1", 1450, 1550), ("chr1", 1950, 2050))       # TA3 and TA2: both 3000 bp
    assert G.select_isoforms(both, r=R, verbose=False).genes["canonical"][0] == 2     # 'ENST10.2' < 'ENST12.1'
    assert G.select_isoforms(loci(*GA_PEAKS), r=R, verbose=False).genes["canonical"][0] == 0  # longest TA1
    S = G.select_isoforms(loci(*TA2_PEAK), r=R, verbose=False)
    again = S.select_isoforms(loci(*TA2_PEAK), r=R, verbose=False)
    assert again.genes["canonical"].tolist() == S.genes["canonical"].tolist()
    assert again.genes["tss"].tolist() == S.genes["tss"].tolist()


def test_select_isoforms_cre_list_is_merged(G):
    one = G.select_isoforms(loci(*GA_PEAKS), r=R, verbose=False)
    for cre in ([loci(GA_PEAKS[0]), loci(GA_PEAKS[1], GA_PEAKS[2])],
                (loci(GA_PEAKS[0], GA_PEAKS[1]), loci(("chr1", 960, 1040), GA_PEAKS[2]))):
        S = G.select_isoforms(cre, r=R, verbose=False)
        assert S.genes["canonical"].tolist() == one.genes["canonical"].tolist()
        assert S.transcripts["tss_support"].tolist() == one.transcripts["tss_support"].tolist()


def test_select_isoforms_bigwig_thresholds(G, bw_a):
    cre = loci(*GA_PEAKS)                                          # scores TA1 1.0, TA2 5.0, TA3 3.0
    S = G.select_isoforms(cre, bw_a, r=R, verbose=False)
    sc = S.transcripts["tss_score"]
    assert sc[:3].tolist() == [1.0, 5.0, 3.0] and np.isnan(sc[3:]).all()      # only candidates are scored
    assert S.transcripts["tss_support"].tolist() == [False, True, True, False, False, False, False]
    assert S.genes["canonical"].tolist() == WIN + [-1, -1]         # TA2 and TA3 tie on length; TA2 scores more
    S = G.select_isoforms(cre, bw_a, r=R, min_frac=0.0, verbose=False)
    assert S.genes["canonical"][0] == 0                            # all supported: longest
    S = G.select_isoforms(cre, bw_a, r=R, min_frac=0.0, rank="signal", verbose=False)
    assert S.genes["canonical"][0] == 1                            # highest score
    assert G.select_isoforms(cre, bw_a, r=R, min_frac=0.6, verbose=False).transcripts["tss_support"][2]   # 3 >= 3
    assert not G.select_isoforms(cre, bw_a, r=R, min_frac=0.61, verbose=False).transcripts["tss_support"][2]
    with pytest.warns(UserWarning):                                # 5 > 5 fails: nothing supported anywhere
        S = G.select_isoforms(cre, bw_a, r=R, min_signal=5.0, verbose=False)
    assert not S.transcripts["tss_support"].any() and S.genes["canonical"][0] == 0


def test_select_isoforms_bigwig_inputs(G, bw_a, bw_b):
    import pybigtools
    cre = loci(*GA_PEAKS)
    S = G.select_isoforms(cre, [bw_a, bw_b], r=R, rank="signal", verbose=False)
    assert S.transcripts["tss_score"][:3].tolist() == [9.0, 5.0, 3.0]          # max across tracks
    assert S.genes["canonical"][0] == 0
    D = G.select_isoforms(cre, {"b": bw_b, "a": bw_a}, r=R, rank="signal", verbose=False)
    assert D.transcripts["tss_score"][:3].tolist() == [9.0, 5.0, 3.0]
    h = pybigtools.open(bw_a)
    H = G.select_isoforms(cre, h, r=R, verbose=False)
    assert H.transcripts["tss_score"][:3].tolist() == [1.0, 5.0, 3.0]


def test_select_isoforms_bigwig_without_peaks(G, bw_a):
    S = G.select_isoforms(None, bw_a, r=R, verbose=False)          # every transcript is a candidate
    assert S.transcripts["tss_score"].tolist() == [1.0, 5.0, 3.0, 4.0, 2.0, 7.0, 1.5]
    assert S.transcripts["tss_support"].tolist() == [False, True, True, True, True, True, True]
    assert S.genes["canonical"].tolist() == WIN + [-1, -1]
    M = G.select_isoforms(None, bw_a, r=R, agg="mean", verbose=False)
    # mean over the covered bases only: each window holds one constant run of BW_A, so the mean is its value
    assert M.transcripts["tss_score"] == pytest.approx([1.0, 5.0, 3.0, 4.0, 2.0, 7.0, 1.5], rel=1e-6)


def test_select_isoforms_and_promoter_signal_read_in_processes_with_the_same_bits(G, bw_a, bw_b):
    one = G.select_isoforms(None, [bw_a, bw_b], r=R, agg="mean", rank="signal", verbose=False)
    two = G.select_isoforms(None, [bw_a, bw_b], r=R, agg="mean", rank="signal", workers=2, verbose=False)
    assert one.genes["canonical"].tolist() == two.genes["canonical"].tolist()
    assert one.transcripts["tss_score"].tobytes() == two.transcripts["tss_score"].tobytes()
    for pick in ("max", "gene"):
        (v1, t1), (v2, t2) = (G.promoter_signal([bw_a, bw_b], r=R, pick=pick, workers=w) for w in (1, 2))
        assert v1.tobytes() == v2.tobytes() and np.array_equal(t1, t2)


def test_select_isoforms_errors_and_warnings(G, tmp_path):
    cre = loci(*TA2_PEAK)
    with pytest.raises(ValueError):
        G.select_isoforms(cre, rank="shortest", verbose=False)
    with pytest.raises(ValueError):
        G.select_isoforms(None, None, verbose=False)
    with pytest.raises(ValueError):
        G.select_isoforms(None, [], verbose=False)
    for bad in ([("chr1", 1950, 2050)], "peaks.bed", cre.to_pandas()):
        with pytest.raises(TypeError, match="Loci.read"):
            G.select_isoforms(bad, verbose=False)
    with pytest.raises(ValueError, match="rename_chroms"):
        G.select_isoforms(loci(("1", 1950, 2050)), r=R, verbose=False)
    bw_other = write_bw(tmp_path / "ens.bw", [("1", 990, 1010, 1.0)], chroms={"1": 20_000, "2": 8_000})
    with pytest.raises(ValueError, match="rename_chroms"):
        G.select_isoforms(None, bw_other, r=R, verbose=False)
    with pytest.warns(UserWarning):                                # no isoform of any gene supported
        S = G.select_isoforms(loci(("chr1", 18000, 18100)), r=R, verbose=False)
    assert S.genes["canonical"].tolist() == [0, 3, 5, 6, -1, -1]   # longest everywhere
    with pytest.warns(UserWarning):                                # peaks on a chromosome the annotation lacks
        S = G.select_isoforms(loci(TA2_PEAK[0], ("chr3", 100, 200)), r=R, verbose=False)
    assert S.genes["canonical"][0] == 1


def test_select_isoforms_verbose(G, capsys):
    G.select_isoforms(loci(*TA2_PEAK), r=R)
    lines = capsys.readouterr().out.strip().splitlines()
    assert len(lines) == 1 and "[INFO]" in lines[0]
    G.select_isoforms(loci(*TA2_PEAK), r=R, verbose=False)
    assert capsys.readouterr().out == ""


def test_make_with_cre_or_bw(G, main_gtf, bw_a):
    M = Genes.read(main_gtf, assembly=Assembly(sizes=SIZES), cre=loci(*TA2_PEAK), r=R, kw={"verbose": False})
    S = G.select_isoforms(loci(*TA2_PEAK), r=R, verbose=False)
    assert snap(M) == snap(S) and M.genes["canonical"].tolist() == S.genes["canonical"].tolist()
    W = Genes.read(main_gtf, bw=bw_a, r=R, kw={"verbose": False})
    assert W.genes["canonical"].tolist() == WIN + [-1, -1]
    assert W.transcripts["tss_score"].tolist() == [1.0, 5.0, 3.0, 4.0, 2.0, 7.0, 1.5]


# ── Genes.promoter_signal ────────────────────────────────────────────────────

def test_promoter_signal_pick_max(G, bw_a, bw_b):
    v, tr = G.promoter_signal([bw_a, bw_b], r=R, agg="max")
    assert v.shape == tr.shape == (6, 2) and v.dtype == np.float64 and tr.dtype == np.int64
    assert v.tolist() == [[5.0, 9.0], [4.0, 2.0], [7.0, 0.0], [1.5, 0.0], [6.0, 0.0], [6.0, 0.0]]
    # per track: ALPHA reads TA2 on A and TA1 on B; BETA's tie on B goes to the lower row TB1;
    # genes without transcripts read their own start (-1)
    assert tr.tolist() == [[1, 0], [3, 3], [5, 5], [6, 6], [-1, -1], [-1, -1]]
    v2, tr2 = G.promoter_signal({"b": bw_b, "a": bw_a}, r=R, agg="max")      # dict: tracks in its order
    assert v2.tolist() == v[:, ::-1].tolist() and tr2.tolist() == tr[:, ::-1].tolist()


def test_promoter_signal_pick_gene(G, bw_a, bw_b):
    v, tr = G.promoter_signal([bw_a, bw_b], r=R, agg="max", pick="gene")
    assert v.tolist() == [[1.0, 9.0], [4.0, 2.0], [8.0, 0.0], [1.5, 0.0], [6.0, 0.0], [6.0, 0.0]]
    assert (tr == -1).all()
    S = G.select_isoforms(loci(*TA2_PEAK), r=R, verbose=False)
    v, tr = S.promoter_signal([bw_a, bw_b], r=R, agg="max", pick="gene")
    assert v.tolist() == [[5.0, 1.0], [4.0, 2.0], [7.0, 0.0], [1.5, 0.0], [6.0, 0.0], [6.0, 0.0]]
    assert tr.tolist() == [[c, c] for c in WIN + [-1, -1]]        # the canonical transcript
    assert np.isnan(S.transcripts["tss_score"]).all() and "tss_score" not in G.transcripts


def test_promoter_signal_mean_default(G, bw_a):
    v, tr = G.promoter_signal(bw_a, r=R)                            # agg='mean' over the covered bases
    assert v.shape == (6, 1)
    assert v[:, 0] == pytest.approx([5.0, 4.0, 7.0, 1.5, 6.0, 6.0], rel=1e-6)
    assert tr[:, 0].tolist() == [1, 3, 5, 6, -1, -1]                # BETA: TB1 (4.0) beats TB2 (2.0)


def test_promoter_signal_errors_and_missing_chromosome(G, bw_a, tmp_path):
    with pytest.raises(ValueError):
        G.promoter_signal(bw_a, r=R, pick="best")
    bw_other = write_bw(tmp_path / "ens.bw", [("1", 990, 1010, 1.0)], chroms={"1": 20_000, "2": 8_000})
    with pytest.raises(ValueError, match="rename_chroms"):
        G.promoter_signal(bw_other, r=R)
    bw_chr1 = write_bw(tmp_path / "c1.bw", [r for r in BW_A if r[0] == "chr1"], chroms={"chr1": 20_000})
    with pytest.warns(UserWarning):
        v, tr = G.promoter_signal(bw_chr1, r=R, agg="max", pick="gene")
    assert v[:, 0].tolist() == [1.0, 4.0, 0.0, 0.0, 6.0, 6.0]       # chr2 windows read 0


# ── Genes.representative ─────────────────────────────────────────────────────

def test_representative(G, tmp_path):
    rep = G.representative()
    assert rep.dtype == np.int64 and rep.flags.writeable and rep.tolist() == [0, 3, 5, 6, -1, -1]
    assert G.representative(canonical=False).tolist() == [0, 3, 5, 6, -1, -1]
    S = G.select_isoforms(loci(*TA2_PEAK), r=R, verbose=False)
    assert S.representative().tolist() == WIN + [-1, -1]
    assert S.representative(canonical=False).tolist() == [0, 3, 5, 6, -1, -1]
    U = Genes.read_ucsc(write(tmp_path, "refFlat.txt", REFFLAT))
    assert U.representative().tolist() == [0, 3, 4]                 # NM_1 and NM_2 tie at 4000 bp: lower row


# ── Genes.to_pandas / to_polars / to_arrow, table protocols, head / tail ────

KIND_NAMES = ["exon", "CDS", "five_prime_UTR", "three_prime_UTR", "UTR"]


def _frame_uids(df):
    return [f"{c}:{s}-{e}({t})" for c, s, e, t in zip(df["chrom"].astype(str), df["start"], df["end"],
                                                       df["strand"].astype(str))]


def test_to_pandas_genes(G):
    df = G.to_pandas()
    assert isinstance(df, pd.DataFrame) and len(df) == 6
    assert set(df.columns[:4]) == {"chrom", "start", "end", "strand"}
    assert list(df.columns[4:]) == ["tss_start", "gene_id", "gene_name", "gene_type", "span", "tss"]
    assert isinstance(df["chrom"].dtype, pd.CategoricalDtype) and isinstance(df["strand"].dtype, pd.CategoricalDtype)
    assert df["start"].dtype == np.int64 and df["end"].dtype == np.int64 and df["tss_start"].dtype == np.int64
    assert _frame_uids(df) == [x[4] for x in EXP_GENES]
    assert df["tss_start"].tolist() == [1000, 10999, 100, 7899, 15000, 15000]
    assert df["gene_id"].tolist() == [x[0] for x in EXP_GENES]
    assert df["span"].tolist() == G.genes["span"].tolist() and df["tss"].tolist() == G.genes["tss"].tolist()
    S = G.select_isoforms(loci(*TA2_PEAK), r=R, verbose=False)
    sdf = S.to_pandas("genes")
    assert sdf["canonical"].tolist()[:4] == ["ENST12.1", "ENST21.1", "ENST31.1", "ENST41.1"]
    assert sdf["canonical"].isna().tolist() == [False] * 4 + [True] * 2         # None on pandas 2, NaN on pandas 3
    assert _frame_uids(sdf)[0] == "chr1:2000-5000(+)" and sdf["tss_start"].tolist()[:3] == [2000, 10999, 300]


def test_to_pandas_transcripts(G):
    df = G.to_pandas("transcripts")
    assert list(df.columns[4:]) == ["tss_start", "transcript_id", "gene", "gene_id", "gene_name", "span", "tss"]
    assert _frame_uids(df) == [x[2] for x in EXP_TRANSCRIPTS]
    assert df["tss_start"].tolist() == [1000, 2000, 1500, 10999, 10799, 300, 7899]
    assert df["gene"].tolist() == [0, 0, 0, 1, 1, 2, 3]
    assert df["gene_id"].tolist() == [A, A, A, B, B, C, D]
    assert df["gene_name"].tolist() == ["ALPHA"] * 3 + ["BETA"] * 2 + ["GAMMA", "DELTA"]
    S = G.select_isoforms(loci(*TA2_PEAK), r=R, verbose=False)
    assert list(S.to_pandas("transcripts").columns[-2:]) == ["tss_score", "tss_support"]


def test_to_pandas_links(G):
    df = G.to_pandas("links")
    assert len(df) == len(EXP_LINKS)
    assert list(df.columns[4:]) == ["kind", "exon_number", "transcript", "transcript_id", "gene_id", "feature"]
    assert _frame_uids(df) == [x[1] for x in EXP_LINKS]
    assert df["kind"].astype(str).tolist() == [KIND_NAMES[x[2]] for x in EXP_LINKS]
    assert df["exon_number"].tolist() == [x[3] for x in EXP_LINKS]
    assert df["transcript"].tolist() == [x[0] for x in EXP_LINKS]
    assert df["transcript_id"].tolist() == [EXP_TRANSCRIPTS[x[0]][0] for x in EXP_LINKS]
    assert df["gene_id"].tolist() == [[A, A, A, B, B, C, D][x[0]] for x in EXP_LINKS]
    assert df["feature"].tolist() == G.links["feature"].tolist()
    with pytest.raises(ValueError, match="links"):
        G.to_pandas("features")
    with pytest.raises(ValueError):
        G.to_pandas("nope")


@pytest.mark.parametrize("table", ["genes", "transcripts", "links"])
def test_to_polars_and_to_arrow(G, table):
    import polars as pl
    import pyarrow as pa
    pdf = G.to_pandas(table)
    assert G.to_polars(table).equals(pl.from_pandas(pdf))
    at = G.to_arrow(table)
    assert isinstance(at, pa.Table) and at.num_rows == len(pdf) and at.column_names == list(pdf.columns)
    with pytest.raises(ValueError):
        G.to_polars("features")
    with pytest.raises(ValueError):
        G.to_arrow("features")


def test_table_protocols_follow_the_genes_frame(G):
    import polars as pl
    import pyarrow as pa
    cols = list(G.to_pandas("genes").columns)
    assert G.columns == cols and G.shape == (6, 10)
    assert G.to_polars().shape == (6, 10) and G.to_arrow().column_names == cols
    assert pa.table(G).column_names == cols and pl.DataFrame(G).shape == (6, 10)
    S = G.select_isoforms(loci(*TA2_PEAK), r=R, verbose=False)
    assert S.shape == (6, 11) and S.columns[-1] == "canonical"
    pd.testing.assert_frame_equal(G.head(2), G.to_pandas().head(2))
    pd.testing.assert_frame_equal(G.tail(2), G.to_pandas().tail(2))
    assert len(G.head()) == 5 and G.tail(2)["gene_name"].tolist() == ["BETA", "ZETA"]


# ── Genes.to_gtf ─────────────────────────────────────────────────────────────

def _attr(field, key):
    m = re.search(key + r' "([^"]*)"', field)
    return m.group(1) if m else None


def test_to_gtf_layout(G, tmp_path):
    out = str(tmp_path / "o.gtf")
    assert G.to_gtf(out) == out
    lines = [ln.split("\t") for ln in open(out).read().splitlines() if ln and not ln.startswith("#")]
    assert len(lines) == 6 + 7 + 25
    assert lines[0][:8] == ["chr1", "genomeblocks", "gene", "1001", "5000", ".", "+", "."]
    assert [_attr(f[8], k) for f in lines[:1] for k in ("gene_id", "gene_name", "gene_type")] == \
        ["ENSG01.3", "ALPHA", "protein_coding"]
    assert [_attr(f[8], "gene_id") for f in lines[:6]] == [x[0] for x in EXP_GENES]
    assert [f[2] for f in lines[6:13]] == ["transcript"] * 7
    assert [_attr(f[8], "transcript_id") for f in lines[6:13]] == [x[0] for x in EXP_TRANSCRIPTS]
    assert lines[9][3:5] == ["10001", "11000"] and lines[9][6] == "-"
    assert [f[2] for f in lines[13:]] == [KIND_NAMES[x[2]] for x in EXP_LINKS]
    first = lines[13]
    assert first[3:5] == ["1001", "1200"]
    assert [_attr(first[8], k) for k in ("gene_id", "transcript_id", "gene_name", "exon_number")] == \
        ["ENSG01.3", "ENST11.1", "ALPHA", "1"]


def test_to_gtf_round_trip(G, tmp_path):
    assert snap(Genes.read(G.to_gtf(str(tmp_path / "o.gtf")))) == snap(G)
    S = G.select_isoforms(loci(*TA2_PEAK), r=R, verbose=False)
    out = S.to_gtf(str(tmp_path / "s.gtf"))
    text = open(out).read()
    assert "canonical" not in text and "tss_score" not in text and "tss_support" not in text
    assert text.splitlines()[0].split("\t")[3:5] == ["2001", "5000"]      # the winner's body
    assert snap(Genes.read(out), sizes=False) == snap(S, sizes=False)


def test_to_gtf_writes_kind_4_as_utr(tmp_path):
    out = _build(_parts()).to_gtf(str(tmp_path / "k.gtf"))
    feats = [ln.split("\t")[2] for ln in open(out).read().splitlines() if ln and not ln.startswith("#")]
    assert feats == ["gene", "transcript", "transcript", "exon", "UTR", "exon"]


# ── Genes.to_bed12 ───────────────────────────────────────────────────────────

def _bed(line):
    f = line.split("\t")
    assert len(f) == 12
    ints = lambda s: [int(x) for x in s.strip(",").split(",")]     # noqa: E731
    return f[:10] + [ints(f[10]), ints(f[11])]


EXP_BED = [
    ["chr1", "1000", "5000", "ALPHA", "0", "+", "1100", "4300", "0", "3", [200, 500, 1000], [0, 1000, 3000]],
    ["chr1", "10000", "11000", "BETA", "0", "-", "11000", "11000", "0", "2", [400, 400], [0, 600]],
    ["chr2", "300", "3000", "GAMMA", "0", "+", "500", "2500", "0", "2", [700, 1000], [0, 1700]],
    ["chr2", "7500", "7900", "DELTA", "0", "-", "7900", "7900", "0", "1", [400], [0]],   # no exons: one block
]


def test_to_bed12(G, tmp_path):
    txt = G.to_bed12()
    assert not txt.endswith("\n")
    assert [_bed(ln) for ln in txt.split("\n")] == EXP_BED            # genes without transcripts absent
    p = str(tmp_path / "g.bed")
    assert G.to_bed12(p) == p and open(p).read() == txt + "\n"
    S = G.select_isoforms(loci(*TA2_PEAK), r=R, verbose=False)
    lines = S.to_bed12().split("\n")
    assert _bed(lines[0]) == ["chr1", "2000", "5000", "ALPHA", "0", "+", "5000", "5000", "0", "2",
                              [500, 800], [0, 2000]]                    # canonical TA2, non-coding
    assert [_bed(ln) for ln in S.to_bed12(canonical=False).split("\n")] == EXP_BED


# ── Genes.save / Genes.load ──────────────────────────────────────────────────

FILES = ["genes.parquet", "transcripts.parquet", "links.parquet", "spans.parquet", "tss.parquet",
         "features.parquet", "meta.json"]


def _assert_same_records(X, Y):
    for name in ("genes", "transcripts", "links"):
        a, b = getattr(X, name), getattr(Y, name)
        assert list(a) == list(b), name
        for k in a:
            assert a[k].dtype == b[k].dtype, (name, k)
            np.testing.assert_array_equal(a[k], b[k])
    for name in ("spans", "tss", "features"):
        assert uids(getattr(X, name)) == uids(getattr(Y, name)), name


def test_save_load_round_trip(G, tmp_path):
    S = G.select_isoforms(loci(*TA2_PEAK), r=R, verbose=False)
    d = tmp_path / "saved"
    assert S.save(str(d)) is None
    assert sorted(p.name for p in d.iterdir()) == sorted(FILES)
    meta = json.loads((d / "meta.json").read_text())
    assert meta["format"] == "genomeblocks.Genes/3" and meta["filename"] == S.filename and "coordinates" in meta
    assert not any("promoter" in k for k in meta)
    back = Genes.load(str(d))
    _assert_same_records(back, S)
    assert back.filename == S.filename and back.spans.filename.endswith("spans.parquet")
    a = Assembly()
    shared = Genes.load(str(d), assembly=a)
    assert shared.spans.assembly is a and shared.tss.assembly is a and shared.features.assembly is a
    G.save(str(d))                                                 # overwrites
    plain = Genes.load(str(d))
    _assert_same_records(plain, G)
    assert "canonical" not in plain.genes and "tss_score" not in plain.transcripts


def test_load_refuses_old_format_and_missing_files(G, tmp_path):
    d = tmp_path / "saved"
    G.save(str(d))
    meta = json.loads((d / "meta.json").read_text())
    (d / "meta.json").write_text(json.dumps({**meta, "format": "genomeblocks.Genes/2"}))
    with pytest.raises(ValueError):
        Genes.load(str(d))
    (d / "meta.json").write_text(json.dumps(meta))
    (d / "links.parquet").unlink()
    with pytest.raises(FileNotFoundError):
        Genes.load(str(d))


# ── Genes.describe / Genes.counts ────────────────────────────────────────────

def test_describe(G):
    d = G.describe()
    assert isinstance(d, pd.DataFrame) and list(d.columns) == ["value"]
    pd.testing.assert_frame_equal(G.summary(), d)
    assert not any("promoter" in str(i).lower() for i in d.index)
    S = G.select_isoforms(loci(*TA2_PEAK), r=R, verbose=False)
    assert not S.describe().equals(d)                              # only 'canonical selected' differs


def test_counts(G):
    assert G.counts() == EXP_COUNTS
    assert G.select_isoforms(loci(*TA2_PEAK), r=R, verbose=False).counts() == EXP_COUNTS


# ── GeneView ─────────────────────────────────────────────────────────────────

def test_geneview_fields(G):
    v = G[0]
    assert isinstance(v, gm.GeneView) and isinstance(v, Locus)
    assert (v.chrom, v.start, v.end, v.strand) == ("chr1", 1000, 5000, "+")
    assert (v.gene_id, v.gene_name, v.gene_type, v.row) == ("ENSG01.3", "ALPHA", "protein_coding", 0)
    assert (v.uid, v.length, v.center) == ("chr1:1000-5000(+)", 4000, 3000)
    assert repr(v) == "Gene(ALPHA, chr1:1,000-5,000(+), protein_coding)"
    assert v == Locus("chr1", 1000, 5000, "+") and hash(v) == hash(Locus("chr1", 1000, 5000, "+"))
    c = v.copy()
    assert type(c) is Locus and c == v
    for field in ("chrom", "start", "end", "strand", "gene_id", "gene_name", "gene_type", "row"):
        with pytest.raises(AttributeError):
            setattr(v, field, 1)
    assert gm.GeneView(G, 2).gene_name == "GAMMA" and G[-1].row == 5
    S = G.select_isoforms(loci(*TA2_PEAK), r=R, verbose=False)
    assert (S[2].start, S[2].end) == (300, 3000) and (G[2].start, G[2].end) == (100, 3000)


def test_geneview_tss(G):
    assert G[0].tss == Locus("chr1", 1000, 1001, "+") and type(G[0].tss) is Locus
    assert G[1].tss == Locus("chr1", 10999, 11000, "-")
    assert G[2].tss == Locus("chr2", 100, 101, "+")                # the gene record's start, not TC1's 300
    assert G[3].tss == Locus("chr2", 7899, 7900, "-")
    assert G[5].tss == Locus("chr1", 15000, 15001, "+")


def test_geneview_transcripts_and_canonical(G):
    t = G[0].transcripts
    assert t.dtype == np.int64 and t.tolist() == [0, 1, 2]
    assert G[1].transcripts.tolist() == [3, 4] and G[3].transcripts.tolist() == [6]
    e = G[4].transcripts
    assert e.dtype == np.int64 and len(e) == 0
    assert G[0].canonical is None
    S = G.select_isoforms(loci(*TA2_PEAK), r=R, verbose=False)
    assert [S[i].canonical for i in range(6)] == ["ENST12.1", "ENST21.1", "ENST31.1", "ENST41.1", None, None]


def test_geneview_exons(G):
    ex = G[0].exons
    assert isinstance(ex, Loci) and len(ex.cols) == 0
    assert sorted(uids(ex)) == sorted(["chr1:1000-1200(+)", "chr1:2000-2500(+)", "chr1:4000-5000(+)",
                                       "chr1:4000-4800(+)", "chr1:1500-2500(+)", "chr1:4000-4500(+)"])
    assert _in_order(uids(ex), uids(G.features))                   # features row order
    assert sorted(uids(G[1].exons)) == sorted(["chr1:10600-11000(-)", "chr1:10000-10400(-)",
                                               "chr1:10600-10800(-)"])
    assert len(G[3].exons) == 0 and len(G[4].exons) == 0


# ── the shared fixture annotation (cases kept from 2.0.1) ────────────────────

def test_fixture_annotation(gtf_path):
    F = Genes.read(gtf_path)
    assert F.counts() == {"genes": 3, "transcripts": 4, "exons": 7, "CDS": 4, "UTR": 2}   # lower-case UTR types
    assert (F[0].start, F[0].end) == (1000, 5000)                  # GTF 1001-5000 -> [1000, 5000)
    assert F["GENE_A"].tss.start == 1000 and F["GENE_B"].tss.start == 10_999
    assert F["G2"].row == 1 and "GENE_C" in F
    assert set(F.links["exon_number"].tolist()) == {1, 2, 3}
    assert F.representative(canonical=False).tolist() == [0, 2, 3]
    assert F.shape == (3, 10)
    assert len(F["GENE_A"].transcripts) == 2 and len(F["GENE_A"].exons) == 4
    bed = F.to_bed12().split("\n")
    assert bed[0].split("\t")[:3] == ["chr1", "1000", "5000"] and bed[0].split("\t")[6:8] == ["1100", "4300"]
    assert bed[1].split("\t")[6:8] == ["11000", "11000"]


def test_fixture_select_isoforms(gtf_path, bw_path, tmp_path):
    F = Genes.read(gtf_path)
    peaks = loci(("chr1", 1900, 2100))                             # over T1b's start, not T1's
    S = F.select_isoforms(peaks, r=200, verbose=False)
    c = S.genes["canonical"]
    assert S.transcripts["transcript_id"][c[0]] == "T1b" and c[2] == 3
    S2 = F.select_isoforms(peaks, {"s": bw_path}, r=200, verbose=False)
    assert S2.transcripts["transcript_id"][S2.genes["canonical"][0]] == "T1b"
    tss_bw = write_bw(tmp_path / "tss.bw", [("chr1", 990, 1010, 9.0), ("chr1", 1990, 2010, 0.5)])
    both = loci(("chr1", 900, 1100), ("chr1", 1900, 2100))
    for kw in ({"rank": "signal"}, {"rank": "longest"}, {"rank": "signal", "min_signal": 1.0}):
        S3 = F.select_isoforms(both, tss_bw, r=200, verbose=False, **kw)
        assert S3.transcripts["transcript_id"][S3.genes["canonical"][0]] == "T1", kw

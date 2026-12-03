"""Loci.make on bedGraph and VCF files."""
import gzip

import numpy as np
import pytest

import genomeblocks as gb

VCF = """##fileformat=VCFv4.2
##INFO=<ID=P,Number=1,Type=Float,Description="p-value">
##INFO=<ID=N,Number=1,Type=Integer,Description="samples">
##INFO=<ID=AF,Number=A,Type=Float,Description="allele frequency">
##INFO=<ID=DB,Number=0,Type=Flag,Description="in dbSNP">
##INFO=<ID=GENE,Number=1,Type=String,Description="gene">
##contig=<ID=chr1>
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1
chr2\t50\trs9\tA\tG\t.\tPASS\tP=1.2340e-09;N=5;AF=0.1;DB\tGT\t0/1
chr1\t100\trs1\tA\tG,T\t50\tPASS\tP=5e-8;N=7;AF=0.1,0.2;GENE=KLK3;X=3\tGT\t0/1
chr1\t200\t.\tACGT\tA\t10.5\tq10\tN=9;P=0.5;DB;X=4.5\tGT\t1/1
chr1\t10\trs3\tC\t.\t.\t.\t.\tGT\t0/0
"""


@pytest.fixture
def vcf(tmp_path):
    p = tmp_path / "gwas.vcf"
    p.write_text(VCF)
    return str(p)


# ── VCF ──────────────────────────────────────────────────────────────────────

def test_vcf_records_are_one_base_rows_at_pos(vcf):
    L = gb.Loci.make(vcf)
    assert L.to_records() == [("chr1", 9, 10, "."), ("chr1", 99, 100, "."), ("chr1", 199, 200, "."),
                              ("chr2", 49, 50, ".")]                # sorted; the 4-base REF at 200 is one base
    assert dict(L.cols) == {} and (L.lengths == 1).all()
    assert gb.Loci.make(vcf, sort=False).starts.tolist() == [49, 99, 199, 9]


def test_vcf_keep_names_fixed_columns_and_info_keys(vcf):
    L = gb.Loci.make(vcf, keep=["id", "P"])
    assert list(L.cols) == ["id", "P"]
    assert L.cols["id"].tolist() == ["rs3", "rs1", None, "rs9"]                   # '.' is missing
    assert L.cols["P"].dtype == np.float64
    np.testing.assert_array_equal(L.cols["P"], [np.nan, 5e-8, 0.5, 1.234e-9])


def test_vcf_info_keys_are_typed_by_the_header(vcf):
    L = gb.Loci.make(vcf, keep=True)
    assert list(L.cols) == ["id", "ref", "alt", "qual", "filter", "P", "N", "AF", "DB", "GENE"]
    assert L.cols["ref"].tolist() == ["C", "A", "ACGT", "A"]
    assert L.cols["alt"].tolist() == [None, "G,T", "A", "G"]                      # multi-allelic: one row
    np.testing.assert_array_equal(L.cols["qual"], [np.nan, 50.0, 10.5, np.nan])
    assert L.cols["filter"].tolist() == [None, "PASS", "q10", "PASS"]
    np.testing.assert_array_equal(L.cols["N"], [np.nan, 7, 9, 5])                 # a record lacks it: float64
    assert L.cols["AF"].tolist() == [None, "0.1,0.2", None, "0.1"]                # Number=A stays text
    assert L.cols["DB"].dtype == bool and L.cols["DB"].tolist() == [False, False, True, True]
    assert L.cols["GENE"].tolist() == [None, "KLK3", None, None]
    full = gb.Loci.make(vcf, keep=["N"]).take([1, 2, 3])
    assert full.cols["N"].tolist() == [7.0, 9.0, 5.0]


def test_vcf_integer_key_present_everywhere_is_int64(tmp_path):
    p = tmp_path / "n.vcf"
    p.write_text("##INFO=<ID=N,Number=1,Type=Integer,Description=\"n\">\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
                 "chr1\t5\ta\tA\tG\t.\t.\tN=3\nchr1\t9\tb\tA\tT\t.\t.\tN=4\n")
    L = gb.Loci.make(str(p), keep=["N"])
    assert L.cols["N"].dtype == np.int64 and L.cols["N"].tolist() == [3, 4]


def test_vcf_undeclared_keys_are_typed_by_their_values(vcf, tmp_path):
    L = gb.Loci.make(vcf, keep=["X"])
    np.testing.assert_array_equal(L.cols["X"], [np.nan, 3.0, 4.5, np.nan])
    with pytest.raises(ValueError, match="no record has the INFO key 'nope'.*declares: P, N, AF, DB, GENE"):
        gb.Loci.make(vcf, keep=["nope"])
    p = tmp_path / "bare.vcf"
    p.write_text("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\nchr1\t5\ta\tA\tG\t.\t.\tK=1;F\nchr1\t9\tb\tA\tT\t.\t.\tK=x\n")
    L = gb.Loci.make(str(p), keep=True)                                           # no declarations: the keys used
    assert list(L.cols) == ["id", "ref", "alt", "qual", "filter", "K", "F"]
    assert L.cols["K"].tolist() == ["1", "x"] and L.cols["F"].tolist() == [True, False]


@pytest.mark.parametrize("members", [1, 2], ids=["gzip", "bgzip-like"])
def test_vcf_gz(vcf, tmp_path, members):
    text = VCF.encode()
    cut = len(text) // 2 if members == 2 else len(text)
    p = tmp_path / "gwas.vcf.gz"
    p.write_bytes(gzip.compress(text[:cut]) + (gzip.compress(text[cut:]) if members == 2 else b""))
    assert gb.Loci.make(str(p), keep=True).equals(gb.Loci.make(vcf, keep=True), cols=True)


def test_vcf_repeated_position_and_short_files(tmp_path):
    p = tmp_path / "dup.vcf"
    p.write_text("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\nchr1\t5\ta\tA\tG\t.\t.\t.\nchr1\t5\tb\tA\tT\t.\t.\t.\n")
    with pytest.raises(ValueError, match="dup.vcf: 1 row repeats an earlier interval.*on_duplicate='first'"):
        gb.Loci.make(str(p))
    assert gb.Loci.make(str(p), keep=["id"], on_duplicate="first").cols["id"].tolist() == ["a"]
    q = tmp_path / "pos.vcf"
    q.write_text("#CHROM\tPOS\nchr1\t5\nchr1\t7\n")
    assert gb.Loci.make(str(q)).starts.tolist() == [4, 6]
    with pytest.raises(ValueError, match="cannot read as VCF.*no ID column"):
        gb.Loci.make(str(q), keep=["id"])
    e = tmp_path / "empty.vcf"
    e.write_text("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
    E = gb.Loci.make(str(e), keep=["id", "qual"])
    assert len(E) == 0 and list(E.cols) == ["id", "qual"]
    bad = tmp_path / "bad.vcf"
    bad.write_text("#CHROM\tPOS\nchr1\tfive\n")
    with pytest.raises(ValueError, match="cannot read as VCF.*POS is not an integer"):
        gb.Loci.make(str(bad))


def test_vcf_is_a_points_block_with_typed_columns(vcf):
    cell = gb.Cell("t")
    cell["snps"] = gb.Loci.make(vcf, keep=["id", "P"])
    assert cell.blocks == {"snps": "points"}
    assert cell.snps.where("P < 1e-7").to_pandas()["id"].tolist() == ["rs1", "rs9"]


# ── bedGraph ─────────────────────────────────────────────────────────────────

@pytest.mark.parametrize("name", ["cpgs.bedGraph", "cpgs.bedgraph", "cpgs.bdg", "cpgs.bedGraph.gz"])
def test_bedgraph_column_4_is_the_float_column_value(tmp_path, name):
    text = "track type=bedGraph name=meth\nchr1\t0\t10\t0.25\nchr1\t10\t20\t1e-3\nchr2\t5\t6\t7\n"
    p = tmp_path / name
    if name.endswith(".gz"):
        with gzip.open(p, "wt") as f:
            f.write(text)
    else:
        p.write_text(text)
    assert dict(gb.Loci.make(str(p)).cols) == {}                                  # keep=False: coordinates
    for keep in (True, ["value"]):
        L = gb.Loci.make(str(p), keep=keep)
        assert list(L.cols) == ["value"] and L.cols["value"].dtype == np.float64
        assert L.cols["value"].tolist() == [0.25, 0.001, 7.0]
    assert L.to_records() == [("chr1", 0, 10, "."), ("chr1", 10, 20, "."), ("chr2", 5, 6, ".")]


def test_bedgraph_extra_columns_are_text_and_never_a_strand(tmp_path):
    p = tmp_path / "x.bdg"
    p.write_text("chr1\t0\t10\t0.5\ta\tb\n")
    L = gb.Loci.make(str(p), keep=True)
    assert list(L.cols) == ["value", "col5", "col6"] and L.cols["col6"].tolist() == ["b"] and L.strand.tolist() == ["."]


def test_bedgraph_values_filter_a_chain(tmp_path):
    p = tmp_path / "cpgs.bedGraph"
    p.write_text("chr1\t100\t101\t0.9\nchr1\t300\t301\t0.2\n")
    cell = gb.Cell("t")
    cell["cpgs"] = gb.Loci.make(str(p), keep=True)
    assert cell.cpgs.where("value > 0.8").to_pandas()["start"].tolist() == [100]


# ── gzip by any of its names ─────────────────────────────────────────────────

@pytest.mark.parametrize("name", ["p.bed.gz", "p.bed.bgz", "p.BED.GZ", "p.bedGraph.bgz", "p.narrowPeak.gz"])
def test_gzip_is_read_whatever_the_suffix_spelling(tmp_path, name):
    p = tmp_path / name
    with gzip.open(p, "wt") as f:
        f.write("chr1\t0\t5\t0.5\nchr1\t9\t12\t2\n")
    L = gb.Loci.make(str(p), keep=True)
    assert L.to_records() == [("chr1", 0, 5, "."), ("chr1", 9, 12, ".")]
    assert len(L.cols) == 1

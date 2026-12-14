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
    genome = gb.Genome("t")
    genome["snps"] = gb.Loci.make(vcf, keep=["id", "P"])
    assert genome.blocks == {"snps": "loci"}
    assert genome.snps.where("P < 1e-7").to_pandas()["id"].tolist() == ["rs1", "rs9"]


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
    genome = gb.Genome("t")
    genome["cpgs"] = gb.Loci.make(str(p), keep=True)
    assert genome.cpgs.where("value > 0.8").to_pandas()["start"].tolist() == [100]


# ── gzip by any of its names ─────────────────────────────────────────────────

@pytest.mark.parametrize("name", ["p.bed.gz", "p.bed.bgz", "p.BED.GZ", "p.bedGraph.bgz", "p.narrowPeak.gz"])
def test_gzip_is_read_whatever_the_suffix_spelling(tmp_path, name):
    p = tmp_path / name
    with gzip.open(p, "wt") as f:
        f.write("chr1\t0\t5\t0.5\nchr1\t9\t12\t2\n")
    L = gb.Loci.make(str(p), keep=True)
    assert L.to_records() == [("chr1", 0, 5, "."), ("chr1", 9, 12, ".")]
    assert len(L.cols) == 1


# ── keep= as a mapping renames the columns it keeps ──────────────────────────

NARROWPEAK = ("chr1\t100\t200\tp1\t500\t.\t12.5\t4.0\t3.0\t40\n"
              "chr1\t300\t450\tp2\t900\t+\t30.0\t9.0\t8.0\t75\n"
              "chr2\t10\t90\tp3\t100\t-\t2.5\t1.0\t0.5\t20\n")


@pytest.fixture
def peaks(tmp_path):
    p = tmp_path / "atac.narrowPeak"
    p.write_text(NARROWPEAK)
    return str(p)


def test_keep_as_a_mapping_names_the_columns_by_its_values(peaks, tmp_path):
    L = gb.Loci.make(peaks, keep={"signalValue": "signal"})
    assert list(L.cols) == ["signal"] and L.columns == ["chrom", "start", "end", "strand", "signal"]
    assert L["signal"].dtype == np.float64 and L["signal"].tolist() == [12.5, 30.0, 2.5]
    # the column is the one a list keeps, read with the type of the file's column
    M = gb.Loci.make(peaks, keep={"peak": "summit", "name": "id", "signalValue": "signal"})
    plain = gb.Loci.make(peaks, keep=["peak", "name", "signalValue"])
    assert list(M.cols) == ["summit", "id", "signal"] and list(plain.cols) == ["peak", "name", "signalValue"]
    for new, old in (("summit", "peak"), ("id", "name"), ("signal", "signalValue")):
        assert M[new].dtype == plain[old].dtype and M[new].tolist() == plain[old].tolist()
    assert M["summit"].dtype == np.int64 and M.strands.tolist() == plain.strands.tolist() == [0, 1, 2]
    # a name may stay, and two columns may trade names
    S = gb.Loci.make(peaks, keep={"name": "score", "score": "name", "qValue": "qValue"})
    assert S["score"].tolist() == ["p1", "p2", "p3"] and S["name"].tolist() == [500.0, 900.0, 100.0]
    assert list(S.cols) == ["score", "name", "qValue"]
    # an empty mapping keeps nothing, like an empty list
    assert dict(gb.Loci.make(peaks, keep={}).cols) == {}
    # bedGraph and plain BED
    g = tmp_path / "cpgs.bedGraph"
    g.write_text("chr1\t0\t1\t0.25\nchr1\t5\t6\t0.75\n")
    assert gb.Loci.make(str(g), keep={"value": "beta"})["beta"].tolist() == [0.25, 0.75]
    b = tmp_path / "p.bed"
    b.write_text("chr1\t0\t5\ta\t1\t+\nchr1\t9\t12\tb\t2\t-\n")
    B = gb.Loci.make(str(b), keep={"name": "peak_id"})
    assert list(B.cols) == ["peak_id"] and B["peak_id"].tolist() == ["a", "b"]


def test_a_list_and_true_keep_the_file_names(peaks):
    assert list(gb.Loci.make(peaks, keep=["signalValue"]).cols) == ["signalValue"]
    assert list(gb.Loci.make(peaks, keep=["name"]).cols) == ["name"]
    assert list(gb.Loci.make(peaks, keep=True).cols) == ["name", "score", "signalValue", "pValue", "qValue", "peak"]
    assert dict(gb.Loci.make(peaks).cols) == {} and dict(gb.Loci.make(peaks, keep=False).cols) == {}


def test_keep_as_a_mapping_raises_instead_of_dropping(peaks, tmp_path):
    with pytest.raises(ValueError, match=r"atac\.narrowPeak: keep= names 'signal', not a column this file can "
                                         r"keep; it has 'name', 'score', 'signalValue', 'pValue', 'qValue', 'peak'"):
        gb.Loci.make(peaks, keep={"signal": "s"})
    with pytest.raises(ValueError, match=r"keep= names 'strand', 'chrom', not columns this file can keep; "
                                         r".*chrom, start, end and strand are always read"):
        gb.Loci.make(peaks, keep={"strand": "s", "name": "id", "chrom": "c"})
    with pytest.raises(ValueError, match=r"keep= renames 'name' and 'score' to 'x'; each kept column needs its own"):
        gb.Loci.make(peaks, keep={"name": "x", "score": "x"})
    for fixed in ("chrom", "start", "end", "strand"):
        with pytest.raises(ValueError, match=rf"keep= renames 'name' to '{fixed}', the name of a column every "
                                             rf"table has \(chrom, start, end, strand\)"):
            gb.Loci.make(peaks, keep={"name": fixed})
    for bad in ("", None, 3, ["a"]):
        with pytest.raises(ValueError, match="keep= renames 'name' to .*; a new name is a non-empty string"):
            gb.Loci.make(peaks, keep={"name": bad})
    three = tmp_path / "three.bed"
    three.write_text("chr1\t0\t5\n")
    with pytest.raises(ValueError, match=r"three\.bed: keep= names 'name', not a column this file can keep; "
                                         r"it has none"):
        gb.Loci.make(str(three), keep={"name": "id"})


def test_vcf_keep_as_a_mapping_renames_fixed_columns_and_info_keys(vcf, tmp_path):
    L = gb.Loci.make(vcf, keep={"id": "rsid", "P": "pvalue", "N": "n", "DB": "known"})
    plain = gb.Loci.make(vcf, keep=["id", "P", "N", "DB"])
    assert list(L.cols) == ["rsid", "pvalue", "n", "known"] and list(plain.cols) == ["id", "P", "N", "DB"]
    assert L["rsid"].tolist() == ["rs3", "rs1", None, "rs9"]
    for new, old in (("pvalue", "P"), ("n", "N"), ("known", "DB")):
        assert L[new].dtype == plain[old].dtype
        np.testing.assert_array_equal(L[new], plain[old])
    # the backend reader takes the mapping too
    from genomeblocks.backends.tables import read_vcf
    assert list(read_vcf(vcf, {"qual": "quality", "GENE": "gene"})[2]) == ["quality", "gene"]
    # errors name the column
    with pytest.raises(ValueError, match="no record has the INFO key 'NOPE'"):
        gb.Loci.make(vcf, keep={"NOPE": "x"})
    with pytest.raises(ValueError, match="keep= renames 'id' and 'P' to 'x'"):
        gb.Loci.make(vcf, keep={"id": "x", "P": "x"})
    with pytest.raises(ValueError, match="keep= renames 'P' to 'end', the name of a column every table has"):
        gb.Loci.make(vcf, keep={"P": "end"})
    with pytest.raises(ValueError, match="keep= renames 'id' and 'P' to 'x'"):
        read_vcf(vcf, {"id": "x", "P": "x"})
    empty = tmp_path / "empty.vcf"
    empty.write_text("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
    assert list(gb.Loci.make(str(empty), keep={"id": "rsid"}).cols) == ["rsid"]


def test_from_frame_keep_as_a_mapping(peaks):
    import pandas as pd
    df = pd.DataFrame({"Chromosome": ["chr1", "chr1"], "Start": [0, 10], "End": [5, 20],
                       "signalValue": [1.5, 2.5], "name": ["a", "b"]})
    L = gb.Loci.from_frame(df, keep={"signalValue": "signal"})
    assert list(L.cols) == ["signal"] and L["signal"].tolist() == [1.5, 2.5]
    assert list(gb.Loci.from_frame(df, keep=["signalValue"]).cols) == ["signalValue"]
    assert list(gb.Loci.from_frame(df).cols) == ["signalValue", "name"]
    assert list(gb.Loci.from_polars(__import__("polars").from_pandas(df), keep={"name": "id"}).cols) == ["id"]
    with pytest.raises(ValueError, match="keep= names 'signal', not a column of the table; it has "):
        gb.Loci.from_frame(df, keep={"signal": "s"})
    with pytest.raises(ValueError, match="keep= renames 'signalValue' and 'name' to 'x'"):
        gb.Loci.from_frame(df, keep={"signalValue": "x", "name": "x"})
    with pytest.raises(ValueError, match="keep= renames 'name' to 'strand', the name of a column every table has"):
        gb.Loci.from_frame(df, keep={"name": "strand"})


def test_from_anndata_and_from_bedtool_keep_as_a_mapping(peaks):
    anndata = pytest.importorskip("anndata")
    import pandas as pd
    var = pd.DataFrame({"gc": [0.4, 0.6]}, index=["chr1:100-200", "chr1:300-450"])
    adata = anndata.AnnData(np.zeros((1, 2)), var=var)
    assert gb.Loci.from_anndata(adata, keep={"gc": "gc_content"})["gc_content"].tolist() == [0.4, 0.6]
    assert list(gb.Loci.from_anndata(adata).cols) == ["gc"]
    with pytest.raises(ValueError, match=r"keep= names 'nope', not a column of \.var; it has \['gc'\]"):
        gb.Loci.from_anndata(adata, keep={"nope": "x"})
    pybedtools = pytest.importorskip("pybedtools")
    L = gb.Loci.from_bedtool(pybedtools.BedTool(peaks), keep={"signalValue": "signal"})
    assert list(L.cols) == ["signal"] and L["signal"].tolist() == [12.5, 30.0, 2.5]


# ── a name that is absent raises, and a string is one column ────────────────

def test_a_list_raises_on_a_name_the_file_lacks(peaks, vcf, tmp_path):
    with pytest.raises(ValueError, match=r"atac\.narrowPeak: keep= names 'nope', not a column this file can keep; "
                                         r"it has 'name', 'score', 'signalValue', 'pValue', 'qValue', 'peak' "
                                         r"\(chrom, start, end and strand are always read\)"):
        gb.Loci.make(peaks, keep=["signalValue", "nope"])
    with pytest.raises(ValueError, match="keep= names 'a', 'b', not columns this file can keep"):
        gb.Loci.make(peaks, keep=["a", "name", "b"])
    g = tmp_path / "cpgs.bedGraph"
    g.write_text("chr1\t0\t1\t0.25\nchr1\t5\t6\t0.75\n")
    with pytest.raises(ValueError, match=r"cpgs\.bedGraph: keep= names 'score', not a column this file can keep; "
                                         r"it has 'value'"):
        gb.Loci.make(str(g), keep=["score"])
    three = tmp_path / "three.bed"
    three.write_text("chr1\t0\t5\n")
    with pytest.raises(ValueError, match=r"three\.bed: keep= names 'name', not a column this file can keep; it has none"):
        gb.Loci.make(str(three), keep=["name"])
    with pytest.raises(ValueError, match="no record has the INFO key 'nope'"):
        gb.Loci.make(vcf, keep=["id", "nope"])
    # a coordinate or the strand in a list is in the table anyway, as before
    L = gb.Loci.make(peaks, keep=["chrom", "strand", "name"])
    assert list(L.cols) == ["name"] and L.columns == ["chrom", "start", "end", "strand", "name"]
    assert dict(gb.Loci.make(str(three), keep=["strand"]).cols) == {}
    # a list of names the file has reads as it did
    assert list(gb.Loci.make(peaks, keep=["peak", "name"]).cols) == ["peak", "name"]
    assert list(gb.Loci.make(peaks, keep=("name",)).cols) == ["name"] and dict(gb.Loci.make(peaks, keep=[]).cols) == {}


def test_a_string_keeps_the_one_column_of_that_name(peaks, vcf):
    L = gb.Loci.make(peaks, keep="signalValue")
    assert list(L.cols) == ["signalValue"] and L["signalValue"].tolist() == [12.5, 30.0, 2.5]
    assert gb.Loci.make(peaks, keep="name").equals(gb.Loci.make(peaks, keep=["name"]), cols=True)
    V = gb.Loci.make(vcf, keep="P")
    assert list(V.cols) == ["P"] and V.equals(gb.Loci.make(vcf, keep=["P"]), cols=True)
    from genomeblocks.backends.tables import read_vcf
    assert list(read_vcf(vcf, "id")[2]) == ["id"]
    with pytest.raises(ValueError, match="keep= names 'signal', not a column this file can keep"):
        gb.Loci.make(peaks, keep="signal")
    with pytest.raises(ValueError, match="no record has the INFO key 'pvalue'"):
        gb.Loci.make(vcf, keep="pvalue")


def test_the_converters_raise_on_an_absent_name_too(peaks):
    import pandas as pd
    df = pd.DataFrame({"chrom": ["chr1", "chr1"], "start": [0, 10], "end": [5, 20], "gc": [0.4, 0.6]})
    assert list(gb.Loci.from_frame(df, keep="gc").cols) == ["gc"]
    with pytest.raises(ValueError, match=r"keep= names 'nope', not a column of the table; it has \['chrom', 'start', "
                                         r"'end', 'gc'\]"):
        gb.Loci.from_frame(df, keep=["gc", "nope"])
    with pytest.raises(ValueError, match="keep= names 'g', not a column of the table"):
        gb.Loci.from_polars(__import__("polars").from_pandas(df), keep="g")
    anndata = pytest.importorskip("anndata")
    var = pd.DataFrame({"gc": [0.4, 0.6]}, index=["chr1:100-200", "chr1:300-450"])
    adata = anndata.AnnData(np.zeros((1, 2)), var=var)
    assert gb.Loci.from_anndata(adata, keep="gc")["gc"].tolist() == [0.4, 0.6]
    with pytest.raises(ValueError, match=r"keep= names 'nope', not a column of \.var; it has \['gc'\]"):
        gb.Loci.from_anndata(adata, keep=["gc", "nope"])
    pybedtools = pytest.importorskip("pybedtools")
    with pytest.raises(ValueError, match="keep= names 'nope', not a column this file can keep"):
        gb.Loci.from_bedtool(pybedtools.BedTool(peaks), keep=["name", "nope"])
    assert list(gb.Loci.from_bedtool(pybedtools.BedTool(peaks), keep="name").cols) == ["name"]

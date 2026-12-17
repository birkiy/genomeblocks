"""Variants.read: the alleles of a VCF as records, one per alternate allele a sample carries, and the
missing genotypes, one record per line and sample."""
import gzip

import numpy as np
import pandas as pd
import pytest

import genomeblocks as gb
from genomeblocks.backends.tables import read_vcf_records, vcf_samples

FIXED = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO"
COLUMNS = ["sample", "chrom", "start", "end", "pos", "ref", "alt", "type", "dosage", "phased"]


def vcf(path, lines, samples=(), meta=()):
    head = ["##fileformat=VCFv4.2", *meta, "\t".join([FIXED, *(["FORMAT", *samples] if samples else [])])]
    path.write_text("\n".join(head + ["\t".join(x.split()) for x in lines]) + "\n")
    return path


def rows(block, cols=COLUMNS):
    d = block.data if isinstance(block, gb.Block) else block
    return list(zip(*(np.asarray(d[c]).tolist() for c in cols)))


def test_a_multi_sample_file_gives_one_record_per_allele_a_sample_carries(tmp_path):
    p = vcf(tmp_path / "cohort.vcf", ["chr1 100 . A T . PASS . GT 0/1 1/1 0/0 ./.",
                                      "chr1 200 . G C . PASS . GT ./1 0|1 1|0 .",
                                      "chrX 300 . T G . PASS . GT 1 0 . 1/1/0"], ["S1", "S2", "S3", "S4"])
    b = gb.Variants.read(p)
    assert isinstance(b.at, gb.Loci)                                           # the distinct positions, in order met
    assert b.at.to_records() == [("chr1", 99, 100, "."), ("chr1", 199, 200, "."), ("chrX", 299, 300, ".")]
    assert b.rows.tolist() == [0, 0, 1, 1, 1, 2, 2]
    assert list(b.data) == COLUMNS
    assert rows(b) == [("S1", "chr1", 99, 100, 100, "A", "T", "snv", 1, False),
                       ("S2", "chr1", 99, 100, 100, "A", "T", "snv", 2, False),
                       ("S1", "chr1", 199, 200, 200, "G", "C", "snv", 1, False),      # ./1
                       ("S2", "chr1", 199, 200, 200, "G", "C", "snv", 1, True),
                       ("S3", "chr1", 199, 200, 200, "G", "C", "snv", 1, True),
                       ("S1", "chrX", 299, 300, 300, "T", "G", "snv", 1, False),      # haploid
                       ("S4", "chrX", 299, 300, 300, "T", "G", "snv", 2, False)]      # triploid
    assert b.data["dosage"].dtype == np.int8 and b.data["phased"].dtype == bool
    assert b.data["start"].dtype == np.int64 and b.data["pos"].dtype == np.int64


def test_a_multi_allelic_line_is_split_and_per_allele_keys_follow_the_allele(tmp_path):
    meta = ['##INFO=<ID=AF,Number=A,Type=Float,Description="">', '##INFO=<ID=AC,Number=A,Type=Integer,Description="">',
            '##INFO=<ID=RD,Number=R,Type=Integer,Description="">', '##FORMAT=<ID=GT,Number=1,Type=String,Description="">',
            '##FORMAT=<ID=AD,Number=R,Type=Integer,Description="">', '##FORMAT=<ID=VAF,Number=A,Type=Float,Description="">']
    p = vcf(tmp_path / "m.vcf", ["chr1 100 . C A,G . PASS AF=0.1,0.2;AC=1,3;RD=5,6,7 GT:AD:VAF "
                                 "1/2:10,4,6:0.2,0.3 0/2:8,0,2:0.0,0.2 2/2:0,0,9:0.0,1.0"], ["S1", "S2", "S3"], meta)
    d = gb.Variants.read(p, keep=["AF", "AC", "RD"], fields=["AD", "VAF"]).data
    assert rows(d, ["sample", "alt", "dosage"]) == [("S1", "A", 1), ("S1", "G", 1), ("S2", "G", 1), ("S3", "G", 2)]
    assert d["AF"].tolist() == [0.1, 0.2, 0.2, 0.2]
    assert d["AC"].tolist() == [1, 3, 3, 3] and d["AC"].dtype == np.int64
    assert d["RD_ref"].tolist() == [5, 5, 5, 5] and d["RD_alt"].tolist() == [6, 7, 7, 7]
    assert d["AD_ref"].tolist() == [10, 10, 8, 0] and d["AD_alt"].tolist() == [4, 6, 2, 9]
    assert d["VAF"].tolist() == [0.2, 0.3, 0.2, 1.0]
    assert list(d)[len(COLUMNS):] == ["AF", "AC", "RD_ref", "RD_alt", "AD_ref", "AD_alt", "VAF"]


def test_star_and_non_ref_alleles_give_no_record(tmp_path):
    p = vcf(tmp_path / "g.vcf", ["chr1 100 . A T,* . PASS . GT 1/2 2/2",
                                 "chr1 200 . G <NON_REF> . PASS . GT 0/1 1/1",
                                 "chr1 300 . G C,<NON_REF> . PASS . GT 1/2 0/2"], ["S1", "S2"])
    assert rows(gb.Variants.read(p), ["sample", "pos", "alt"]) == [("S1", 100, "T"), ("S1", 300, "C")]


def test_where_a_record_stands_is_the_reference_bases_its_allele_changes(tmp_path):
    p = vcf(tmp_path / "t.vcf", ["chr1 100 . A T . PASS . GT 1",
                                 "chr1 100 . ACGT A,ATGT . PASS . GT 1/2",
                                 "chr1 100 . A ACG . PASS . GT 1",
                                 "chr1 100 . CAA CA . PASS . GT 1",
                                 "chr1 100 . CA CAA . PASS . GT 1",
                                 "chr1 100 . ACG TCA . PASS . GT 1",
                                 "chr1 100 . ACG TT . PASS . GT 1",
                                 "chr1 100 . A <DEL> . PASS END=600 GT 1",
                                 "chr1 100 . A <INS> . PASS . GT 1",
                                 "chr1 100 . G G]17:198982] . PASS END=900 GT 1",
                                 "chr1 100 . cAA Ca . PASS . GT 1"], ["S1"])
    assert rows(gb.Variants.read(p), ["ref", "alt", "type", "start", "end"]) == [
        ("A", "T", "snv", 99, 100),
        ("ACGT", "A", "deletion", 100, 103),
        ("ACGT", "ATGT", "snv", 100, 101),
        ("A", "ACG", "insertion", 99, 100),
        ("CAA", "CA", "deletion", 100, 101),          # the equal last bases go first
        ("CA", "CAA", "insertion", 99, 100),
        ("ACG", "TCA", "mnv", 99, 102),
        ("ACG", "TT", "delins", 99, 102),
        ("A", "<DEL>", "symbolic", 100, 600),
        ("A", "<INS>", "symbolic", 99, 100),
        ("G", "G]17:198982]", "symbolic", 99, 100),   # END goes with an allele in angle brackets only
        ("cAA", "Ca", "deletion", 100, 101)]          # cases compare equal, and the spelling is kept


def test_the_format_may_change_from_line_to_line(tmp_path):
    meta = ['##FORMAT=<ID=GT,Number=1,Type=String,Description="">', '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="">',
            '##FORMAT=<ID=AD,Number=R,Type=Integer,Description="">']
    p = vcf(tmp_path / "f.vcf", ["chr1 100 . A T . PASS . GT:DP:AD 0/1:12:6,6",
                                 "chr1 200 . A T . PASS . GT:AD 1/1:0,9",
                                 "chr1 300 . A T . PASS . GT 0/1"], ["S1"], meta)
    d = gb.Variants.read(p, fields=["DP", "AD"]).data
    assert np.allclose(d["DP"], [12, np.nan, np.nan], equal_nan=True)     # a missing Integer makes it float64
    assert np.allclose(d["AD_ref"], [6, 0, np.nan], equal_nan=True)
    assert np.allclose(d["AD_alt"], [6, 9, np.nan], equal_nan=True)


def test_records_at_one_position_are_all_read_where_loci_make_raises(tmp_path):
    p = vcf(tmp_path / "two.vcf", ["chr1 100 . A T . PASS . GT 0/1", "chr1 100 . A G . PASS . GT 1/1"], ["S1"])
    assert rows(gb.Variants.read(p), ["pos", "alt", "dosage"]) == [(100, "T", 1), (100, "G", 2)]
    with pytest.raises(ValueError, match="repeats an earlier interval.*Variants.read reads every record"):
        gb.Loci.read(p)


def test_samples_chooses_the_sample_columns_read(tmp_path):
    p = vcf(tmp_path / "s.vcf", ["chr1 100 . A T . PASS . GT 0/1 1/1 0/1"], ["S1", "S2", "S3"])
    assert rows(gb.Variants.read(p, samples="S2"), ["sample", "dosage"]) == [("S2", 2)]
    assert gb.Variants.read(p, samples=["S3", "S1"]).data["sample"].tolist() == ["S1", "S3"]    # in file order
    with pytest.raises(ValueError, match="samples= names 'S9'; the sample columns of the file are S1, S2, S3"):
        gb.Variants.read(p, samples=["S1", "S9"])


def test_a_mapping_names_the_sample_of_each_file(tmp_path):
    a = vcf(tmp_path / "a.vcf", ["chr1 100 . A T . PASS . GT 0/1", "chr1 200 . G C . PASS . GT 0/0"], ["SAMPLE"])
    b = vcf(tmp_path / "b.vcf", ["chr1 150 . A T . PASS . GT 1|1"], ["SAMPLE"])
    assert rows(gb.Variants.read({"P2": b, "P1": a}), ["sample", "pos", "dosage", "phased"]) == [
        ("P2", 150, 2, True), ("P1", 100, 1, False)]


def test_a_mapping_of_sites_files_gives_every_alternate_allele_to_its_sample(tmp_path):
    a = vcf(tmp_path / "a.vcf", ["chr1 100 . A T,G . PASS .", "chr1 200 . G . . PASS ."])
    b = vcf(tmp_path / "b.vcf", ["chr2 50 . C A . PASS ."])
    d = gb.Variants.read({"P1": a, "P2": b}).data
    assert list(d) == ["sample", "chrom", "start", "end", "pos", "ref", "alt", "type"]
    assert rows(d, ["sample", "chrom", "pos", "alt"]) == [("P1", "chr1", 100, "T"), ("P1", "chr1", 100, "G"),
                                                          ("P2", "chr2", 50, "A")]
    with pytest.raises(ValueError, match="no sample columns.*Loci.read.*mapping"):
        gb.Variants.read(a)


def test_a_mapping_of_tumour_normal_files_reads_the_column_samples_names(tmp_path):
    one = vcf(tmp_path / "p1.vcf", ["chr1 100 . A T . PASS . GT 0/0 0/1", "chr1 200 . G C . PASS . GT 0/1 0/0"],
              ["NORMAL", "TUMOR"])
    two = vcf(tmp_path / "p2.vcf", ["chr1 300 . A T . PASS . GT 0/0 1/1"], ["NORMAL", "TUMOR"])
    b = gb.Variants.read({"P1": one, "P2": two}, samples="TUMOR")
    assert rows(b, ["sample", "pos", "dosage"]) == [("P1", 100, 1), ("P2", 300, 2)]
    with pytest.raises(ValueError, match=r"2 sample columns \(NORMAL, TUMOR\).*choose one with samples="):
        gb.Variants.read({"P1": one})


def test_the_files_of_a_mapping_are_all_calls_or_all_sites(tmp_path):
    calls = vcf(tmp_path / "c.vcf", ["chr1 100 . A T . PASS . GT 0/1"], ["S"])
    sites = vcf(tmp_path / "s.vcf", ["chr1 100 . A T . PASS ."])
    with pytest.raises(ValueError, match="c.vcf has a sample column and .*s.vcf has none"):
        gb.Variants.read({"P1": calls, "P2": sites})


def test_keep_and_fields_name_and_rename_columns(tmp_path):
    meta = ['##INFO=<ID=AF,Number=A,Type=Float,Description="">', '##FORMAT=<ID=GT,Number=1,Type=String,Description="">',
            '##FORMAT=<ID=AD,Number=R,Type=Integer,Description="">', '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="">']
    p = vcf(tmp_path / "k.vcf", ["chr1 100 rs1 A T 30 PASS AF=0.5 GT:AD:DP 0/1:3,4:7",
                                 "chr1 200 . G C . q10 AF=0.1 GT:AD:DP 1/1:0,5:5"], ["S1"], meta)
    d = gb.Variants.read(p, keep=["id", "qual", "filter"], fields=["DP"]).data
    assert list(d)[len(COLUMNS):] == ["id", "qual", "filter", "DP"]
    assert d["id"].tolist() == ["rs1", None] and np.allclose(d["qual"], [30, np.nan], equal_nan=True)
    assert d["filter"].tolist() == ["PASS", "q10"] and d["DP"].tolist() == [7, 5]
    d = gb.Variants.read(p, keep={"id": "rsid", "AF": "freq"}, fields={"AD": "depth", "DP": "dp"}).data
    assert list(d)[len(COLUMNS):] == ["rsid", "freq", "depth_ref", "depth_alt", "dp"]
    assert d["freq"].tolist() == [0.5, 0.1] and d["depth_alt"].tolist() == [4, 5]
    with pytest.raises(ValueError, match="no record has the FORMAT key 'XX'"):
        gb.Variants.read(p, fields="XX")


def test_gzip_and_bgzip_files_read_the_same(tmp_path):
    lines = ["chr1 100 . A T . PASS . GT 0/1", "chr1 200 . G C,A . PASS . GT 1/2"]
    p = vcf(tmp_path / "x.vcf", lines, ["S1"])
    text = p.read_bytes()
    (tmp_path / "x.vcf.gz").write_bytes(gzip.compress(text))
    cut = text.index(b"chr1 200".replace(b" ", b"\t"))
    (tmp_path / "x.vcf.bgz").write_bytes(gzip.compress(text[:cut]) + gzip.compress(text[cut:]))     # two members
    want = rows(gb.Variants.read(p))
    assert len(want) == 3
    assert rows(gb.Variants.read(tmp_path / "x.vcf.gz")) == want == rows(gb.Variants.read(tmp_path / "x.vcf.bgz"))


def test_within_keeps_the_records_that_overlap_its_rows(tmp_path):
    p = vcf(tmp_path / "w.vcf", ["chr1 100 . A T . PASS . GT 0/1",
                                 "chr1 100 . ACGT A . PASS . GT 0/1",          # deletes 100-103
                                 "chr1 500 . A T . PASS . GT 1/1",
                                 "chr2 100 . A T . PASS . GT 0/1"], ["S1"])
    rows_ = gb.Loci.from_frame(pd.DataFrame({"chrom": ["chr1", "chr1"], "start": [102, 400], "end": [200, 499]}))
    assert rows(gb.Variants.read(p, within=rows_), ["pos", "alt", "start"]) == [(100, "A", 100)]
    other = gb.Loci.from_frame(pd.DataFrame({"chrom": ["1"], "start": [0], "end": [1000]}))
    with pytest.raises(ValueError, match="naming style"):
        gb.Variants.read(p, within=other)


def test_the_records_do_not_depend_on_the_piece_size(tmp_path):
    gts = ["0/0", "0/1", "1/1", "./.", "1|2", "0/2", ".", "2"]
    lines = [f"chr{1 + k // 40} {100 + 7 * k} . {'AC'[k % 2]} G,{'TTA'[k % 3:]} . PASS . GT:DP "
             + " ".join(f"{gts[(k * 3 + s) % 8]}:{k + s}" for s in range(5)) for k in range(120)]
    p = vcf(tmp_path / "big.vcf", lines, [f"S{s}" for s in range(5)])
    small = read_vcf_records(p, fields="DP", block_size=97)        # less than one line: lines span pieces
    large = read_vcf_records(p, fields="DP")
    assert list(small) == list(large) and len(large["sample"]) > 200
    for k in large:
        assert small[k].tolist() == large[k].tolist(), k


def test_a_file_with_a_header_and_no_record_gives_no_record(tmp_path):
    p = vcf(tmp_path / "e.vcf", [], ["S1", "S2"])
    d = gb.Variants.read(p, keep=["id", "qual"]).data
    assert list(d) == COLUMNS + ["id", "qual"]
    assert all(len(v) == 0 for v in d.values())
    assert d["start"].dtype == np.int64 and d["dosage"].dtype == np.int8 and d["qual"].dtype == np.float64
    calls = gb.Variants.read(p)
    assert len(calls) == 0 and len(calls.at) == 0
    cre = gb.Loci.from_records([("chr1", 0, 100)])
    assert len(cre & calls) == 0 and (cre @ calls).count().tolist() == [0]


def test_a_line_without_gt_and_a_file_that_is_not_vcf_raise(tmp_path):
    p = vcf(tmp_path / "n.vcf", ["chr1 100 . A T . PASS . GT 0/1", "chr1 200 . A T . PASS . DP:GT 9:0/1"], ["S1"])
    with pytest.raises(ValueError, match="chr1:200 has the FORMAT 'DP:GT', which does not start with GT"):
        gb.Variants.read(p)
    bed = tmp_path / "peaks.bed"
    bed.write_text("chr1\t1\t2\n")
    with pytest.raises(ValueError, match=r"Variants.read reads VCF \(.vcf, .vcf.gz, .vcf.bgz\); .*peaks.bed is read with "
                                         r"Loci.read"):
        gb.Variants.read(bed)


def test_the_calls_of_a_cohort_meet_the_other_objects(tmp_path):
    p = vcf(tmp_path / "cohort.vcf", ["chr1 100 . A T . PASS . GT 0/1 1/1 0/0",
                                      "chr1 120 . C G,A . PASS . GT 1/2 0/0 2/2",
                                      "chr1 200 . ACGT A . PASS . GT ./. 0/1 0|1",
                                      "chr1 300 . G C . PASS . GT 1/1 0/0 ./."], ["P1", "P2", "P3"])
    cre = gb.Loci.from_frame(pd.DataFrame({"chrom": ["chr1"] * 3, "start": [50, 202, 400], "end": [150, 250, 500],
                                           "name": ["e1", "e2", "e3"]}))
    calls = gb.Variants.read(p)
    assert (cre & calls)["name"].tolist() == ["e1", "e2"]                 # the deletion 200-203 reaches e2
    assert (calls & cre)["pos"].tolist() == [100, 100, 120, 120, 120, 200, 200]
    assert (cre @ calls).count().tolist() == [5, 2, 0]
    assert sorted(set((calls - cre)["sample"])) == ["P1"]
    assert calls.where(sample="P3")["pos"].tolist() == [120, 200]
    routes = (cre @ calls).collect()
    m = (pd.DataFrame({"cre": routes["loci"], "sample": routes["sample"], "dosage": routes["dosage"]})
         .pivot_table(index="cre", columns="sample", values="dosage", aggfunc="sum", fill_value=0)
         .reindex(index=range(3), columns=["P1", "P2", "P3"], fill_value=0))
    assert m.values.tolist() == [[3, 2, 2], [0, 1, 1], [0, 0, 0]]
    M, samples = calls.indicator("sample")                              # records x patients
    assert samples.tolist() == ["P1", "P2", "P3"]
    np.testing.assert_array_equal(((cre @ calls.dosage).array() @ M).toarray(), m.values)
    np.testing.assert_array_equal(((cre @ calls).array() @ M).toarray(), [[3, 1, 1], [0, 1, 1], [0, 0, 0]])
    np.testing.assert_array_equal((cre @ calls.where(sample="P1")).sum("dosage"), [3, 0, 0])


def test_the_alleles_are_a_kind_of_block_of_their_own(tmp_path):
    p = vcf(tmp_path / "v.vcf", ["chr1 100 . A T . PASS . GT 0/1 1/1"], ["P1", "P2"])
    v = gb.Variants.read(p)
    assert type(v) is gb.Variants and isinstance(v, gb.Block)
    assert repr(v) == f"Variants(2 records, at=Loci[1], columns=[{', '.join(COLUMNS)}])"
    assert not hasattr(gb.Block, "read")
    sub = v.where(sample="P2")                                          # a subset of the alleles is alleles
    assert type(sub) is gb.Variants and sub["sample"].tolist() == ["P2"] and sub["dosage"].tolist() == [2]
    both = v + gb.Variants.read(vcf(tmp_path / "w.vcf", ["chr1 100 . A T . PASS . GT 0/1",
                                                       "chr2 5 . C G . PASS . GT 1/1"], ["P3"]))
    assert type(both) is gb.Variants and both["sample"].tolist() == ["P1", "P2", "P3", "P3"]   # two cohorts
    assert both.at.to_records() == [("chr1", 99, 100, "."), ("chr2", 4, 5, ".")] and both.rows.tolist() == [0, 0, 0, 1]


# ── genotypes="missing" ──────────────────────────────────────────────────────

MISSING = ["sample", "chrom", "start", "end", "pos", "ref"]


def _uncalled(tmp_path, name="u.vcf"):
    return vcf(tmp_path / name, ["chr1 100 . A T . PASS . GT ./. .|. 0/1 ./1 ./0",
                                 "chr1 200 . ACGT A,AC . PASS . GT . ./././. 1/2 0/0 ./.",
                                 "chrX 300 . G C . PASS . GT . 1 . 0 0"], ["S1", "S2", "S3", "S4", "S5"])


def test_a_missing_genotype_is_one_record_at_the_reference_bases_of_its_line(tmp_path):
    d = read_vcf_records(_uncalled(tmp_path), genotypes="missing")
    assert list(d) == MISSING
    assert rows(d, MISSING) == [("S1", "chr1", 99, 100, 100, "A"),           # ./. and .|.; ./1 and ./0 are called
                                ("S2", "chr1", 99, 100, 100, "A"),
                                ("S1", "chr1", 199, 203, 200, "ACGT"),       # ., ./././. and ./.: the four bases of REF
                                ("S2", "chr1", 199, 203, 200, "ACGT"),
                                ("S5", "chr1", 199, 203, 200, "ACGT"),
                                ("S1", "chrX", 299, 300, 300, "G"),          # haploid .
                                ("S3", "chrX", 299, 300, 300, "G")]
    assert d["start"].dtype == np.int64 and d["end"].dtype == np.int64 and d["pos"].dtype == np.int64


def test_missing_records_keep_keys_as_a_line_types_them(tmp_path):
    meta = ['##INFO=<ID=DP,Number=1,Type=Integer,Description="">', '##INFO=<ID=AF,Number=A,Type=Float,Description="">',
            '##FORMAT=<ID=GT,Number=1,Type=String,Description="">', '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="">',
            '##FORMAT=<ID=AD,Number=R,Type=Integer,Description="">']
    p = vcf(tmp_path / "k.vcf", ["chr1 100 rs1 A T,G 30 PASS DP=40;AF=0.1,0.2 GT:DP:AD ./.:7:4,3,0 ./. 0/1:9:5,4,0",
                                 "chr1 200 . C T . PASS DP=12;AF=0.5 GT:DP:AD .:3:3,0 0/0:5:5,0 ./.:.:."],
            ["S1", "S2", "S3"], meta)
    d = read_vcf_records(p, genotypes="missing", keep=["id", "alt", "DP", "AF"], fields={"DP": "depth", "AD": "AD"})
    assert list(d) == MISSING + ["id", "alt", "DP", "AF", "depth", "AD"]
    assert rows(d, ["sample", "pos"]) == [("S1", 100), ("S2", 100), ("S1", 200), ("S3", 200)]
    assert d["id"].tolist() == ["rs1", "rs1", None, None]
    assert d["alt"].tolist() == ["T,G", "T,G", "T", "T"]                     # the whole ALT field
    assert d["DP"].tolist() == [40, 40, 12, 12] and d["DP"].dtype == np.int64
    assert d["AF"].tolist() == ["0.1,0.2", "0.1,0.2", "0.5", "0.5"]           # Number=A: no allele, so text
    assert np.allclose(d["depth"], [7, np.nan, 3, np.nan], equal_nan=True)    # S2's cell is cut after GT
    assert d["AD"].tolist() == ["4,3,0", None, "3,0", None]
    with pytest.raises(ValueError, match="two columns are named 'DP'"):
        read_vcf_records(p, genotypes="missing", keep="DP", fields="DP")


def test_missing_records_take_samples_name_and_within(tmp_path):
    p = _uncalled(tmp_path)
    assert rows(read_vcf_records(p, genotypes="missing", samples=["S5", "S2"]), ["sample", "pos"]) == [
        ("S2", 100), ("S2", 200), ("S5", 200)]
    assert rows(read_vcf_records(p, genotypes="missing", samples="S3", name="P9"), ["sample", "pos"]) == [("P9", 300)]
    within = gb.Loci.from_frame(pd.DataFrame({"chrom": ["chr1"], "start": [201], "end": [202]}))
    assert rows(read_vcf_records(p, genotypes="missing", within=within), ["sample", "start", "end"]) == [
        ("S1", 199, 203), ("S2", 199, 203), ("S5", 199, 203)]                 # REF ACGT reaches 201


def test_missing_records_do_not_depend_on_the_piece_size_or_gzip(tmp_path):
    gts = [".", "./.", ".|.", "./1", "0/0", "./././.", "1|.", "0", "./0", "2/."]
    lines = [f"chr{1 + k // 50} {100 + 9 * k} . {'ACG'[:1 + k % 3]} T,TT . PASS . GT:DP "
             + " ".join(f"{gts[(k * 7 + s) % 10]}:{k}" if (k + s) % 4 else gts[(k + 3 * s) % 10] for s in range(6))
             for k in range(150)]
    p = vcf(tmp_path / "many.vcf", lines, [f"S{s}" for s in range(6)])
    (tmp_path / "many.vcf.gz").write_bytes(gzip.compress(p.read_bytes()))
    large = read_vcf_records(p, genotypes="missing", fields="DP")
    assert len(large["sample"]) > 200
    for other in (read_vcf_records(p, genotypes="missing", fields="DP", block_size=61),
                  read_vcf_records(tmp_path / "many.vcf.gz", genotypes="missing", fields="DP")):
        assert list(other) == list(large)
        for k in large:
            assert pd.Series(other[k]).fillna(-1).tolist() == pd.Series(large[k]).fillna(-1).tolist(), k


def test_each_genotype_is_an_allele_a_missing_call_or_a_reference_call(tmp_path):
    rng = np.random.default_rng(3)
    alleles = np.array([".", ".", "0", "0", "0", "1", "2", "3"])
    cells, lines = {}, []
    for k in range(300):
        gts = []
        for s in range(7):
            gt = rng.choice(["/", "|"]).join(rng.choice(alleles, rng.choice([1, 2, 2, 2, 3])))
            cells[(100 + k, f"S{s}")] = gt
            gts.append(gt)
        lines.append(f"chr1 {100 + k} . A C,G,T . PASS . GT " + " ".join(gts))
    p = vcf(tmp_path / "all.vcf", lines, [f"S{s}" for s in range(7)])
    a = read_vcf_records(p)
    m = read_vcf_records(p, genotypes="missing")
    carries = set(zip(a["pos"].tolist(), a["sample"]))
    missing = list(zip(m["pos"].tolist(), m["sample"]))
    assert len(missing) == len(set(missing))                                  # one record per genotype
    slow = {"alt": set(), "missing": set(), "ref": set()}
    for cell, gt in cells.items():
        called = [x for x in gt.replace("|", "/").split("/") if x != "."]
        slow["missing" if not called else "alt" if any(x != "0" for x in called) else "ref"].add(cell)
    assert carries == slow["alt"] and set(missing) == slow["missing"]
    assert not carries & set(missing) and len(slow["ref"]) + len(carries) + len(missing) == len(cells)
    assert all(len(v) > 100 for v in slow.values())


def test_missing_genotypes_need_sample_columns_and_genotypes_takes_two_values(tmp_path):
    sites = vcf(tmp_path / "s.vcf", ["chr1 100 . A T . PASS ."])
    with pytest.raises(ValueError, match="no sample columns, so no genotype to be missing"):
        read_vcf_records(sites, name="P1", genotypes="missing")
    with pytest.raises(ValueError, match="genotypes= is 'alt' .* or 'missing' .*, not 'uncalled'"):
        read_vcf_records(_uncalled(tmp_path), genotypes="uncalled")


def test_vcf_samples_lists_the_sample_columns_of_a_file(tmp_path):
    p = _uncalled(tmp_path)
    (tmp_path / "u.vcf.gz").write_bytes(gzip.compress(p.read_bytes()))
    assert vcf_samples(p) == vcf_samples(tmp_path / "u.vcf.gz") == ["S1", "S2", "S3", "S4", "S5"]
    assert vcf_samples(vcf(tmp_path / "s.vcf", ["chr1 100 . A T . PASS ."])) == []
    assert vcf_samples(vcf(tmp_path / "e.vcf", [], ["P2", "P1"])) == ["P2", "P1"]       # no record: still named

"""Records of the user's own: gb.Block, its subclasses, and plain tables (gb.Table)."""
import numpy as np
import pandas as pd
import pytest

import genomeblocks as gb


def frame(rows, names=("chrom", "start", "end")):
    return pd.DataFrame(rows, columns=list(names))


def _peaks():
    return gb.Loci.from_frame(frame([("chr1", 100, 200), ("chr1", 500, 600), ("chr1", 900, 1000), ("chr1", 2000, 2100)]))


def _hits():
    # two motif hits in peak 0, one in peak 2, one in peak 3, and one that is in no peak
    return pd.DataFrame({"motif": ["A", "B", "A", "C", "D"], "peak": [0, 0, 2, 3, -1], "score": [1.0, 2.0, 3.0, 4.0, 5.0]})


@pytest.fixture
def toy():
    peaks = _peaks()
    snps = gb.Loci.from_frame(frame([("chr1", 150, 151), ("chr1", 950, 951)]))
    hits = gb.Block(_hits(), at=peaks, rows="peak")
    loops = gb.Pairs.from_frame(frame([("chr1", 100, 200, "chr1", 2000, 2100, 9.0)],
                                      ("chrom1", "start1", "end1", "chrom2", "start2", "end2", "w")))
    return peaks, snps, hits, loops


def test_a_block_stands_its_records_at_the_rows_its_column_names(toy):
    peaks, snps, hits, loops = toy
    assert hits.at is peaks and hits.rows == "peak" and len(hits) == 5
    np.testing.assert_array_equal((hits @ peaks).array().toarray(),            # a record to the row it names
                                  [[1, 0, 0, 0], [1, 0, 0, 0], [0, 0, 1, 0], [0, 0, 0, 1], [0, 0, 0, 0]])
    more = gb.Block(_hits(), at=peaks, rows=np.array([3, 3, 3, -1, 0]))       # rows as an array
    np.testing.assert_array_equal((more @ peaks).array().toarray(),
                                  [[0, 0, 0, 1], [0, 0, 0, 1], [0, 0, 0, 1], [0, 0, 0, 0], [1, 0, 0, 0]])


def test_records_meet_other_objects_where_they_stand(toy):
    peaks, snps, hits, loops = toy
    assert (hits & snps)["motif"].tolist() == ["A", "B", "A"]
    assert (hits - snps)["motif"].tolist() == ["C", "D"]                       # the record in no peak meets nothing
    assert (peaks & hits).starts.tolist() == [100, 900, 2000]
    assert (snps & hits.where(motif="B")).starts.tolist() == [150]
    t = (snps @ hits).collect()
    assert t[["loci", "records"]].values.tolist() == [[0, 0], [0, 1], [1, 2]]
    assert (hits.where("score > 1") & snps)["motif"].tolist() == ["B", "A"]


def test_records_are_joined_through_pairs_at_either_end(toy):
    peaks, snps, hits, loops = toy
    t = (hits @ loops @ hits).collect()
    assert sorted(t[["records", "records_2"]].values.tolist()) == [[0, 3], [1, 3], [3, 0], [3, 1]]
    m = (hits @ loops.w @ hits).array()
    assert m.shape == (5, 5) and m[0, 3] == 9.0 and m[3, 1] == 9.0 and m.sum() == 36.0
    t = (peaks @ loops @ hits).collect()
    assert sorted(t[["loci", "records"]].values.tolist()) == [[0, 3], [3, 0], [3, 1]]
    assert (hits & (hits.where(motif="C") @ loops))["motif"].tolist() == ["A", "B"]


def test_without_rows_each_record_stands_at_the_position_of_its_row():
    snps = gb.Loci.from_frame(frame([("chr1", 950, 951)]))
    signal = gb.Block(pd.DataFrame({"v": [1.0, 2.0, 3.0, 4.0]}), at=_peaks())
    assert (signal & snps)["v"].tolist() == [3.0]


def test_position_columns_of_the_table_make_the_positions_once_each():
    calls = gb.Block(pd.DataFrame({"chrom": ["chr1", "chr1", "chr1"], "start": [900, 100, 900], "end": [1000, 200, 1000],
                                   "sample": ["s1", "s2", "s2"]}), at=("chrom", "start", "end"))
    snps = gb.Loci.from_frame(frame([("chr1", 950, 951)]))
    assert calls.at.to_pandas()[["start", "end"]].values.tolist() == [[900, 1000], [100, 200]]
    assert calls.rows.tolist() == [0, 1, 0]
    assert (calls & snps)["sample"].tolist() == ["s1", "s2"]
    assert (calls.where(sample="s2") - snps)["start"].tolist() == [100]
    assert len(calls) == 3                                  # a Loci would have refused the repeated position
    with pytest.raises(KeyError, match="'start' places the records"):
        calls["start"] = [1, 2, 3]


def test_a_kind_of_records_of_ones_own_is_a_subclass(toy):
    peaks, snps, hits, loops = toy

    class Hits(gb.Block):
        __slots__ = ()

        def best(self):
            return self.top(1, "score")

    h = Hits(_hits(), at=peaks, rows="peak")
    for sub in (h.where(motif="A"), h & snps, h - snps, h.take([0, 2]), h[1:3], h.head(2), h.sample(2, seed=1),
                h.top(2, "score"), h.attach(pd.DataFrame({"motif": ["A", "B"], "family": ["x", "y"]}), on="motif"),
                h + h.where(motif="C")):
        assert type(sub) is Hits and sub.at is peaks or type(sub) is Hits and isinstance(sub.at, gb.Loci)
    assert (h & snps).best()["motif"].tolist() == ["A"] and h.best()["motif"].tolist() == ["D"]
    np.testing.assert_array_equal((snps @ h).count(), (snps @ hits).count())
    assert repr(h.head(2)) == "Hits(2 records, at=Loci[4], columns=[motif, peak, score])"
    with pytest.raises(TypeError, match=r"Hits \+ Block: \+ stacks two blocks of one kind"):
        h + hits


def test_two_blocks_of_one_kind_stack(toy):
    peaks, snps, hits, loops = toy
    a = gb.Block(pd.DataFrame({"sample": ["P1", "P1"], "chrom": "chr1", "start": [100, 900], "end": [200, 1000],
                               "cn": [3, 1]}), at=("chrom", "start", "end"))
    b = gb.Block(pd.DataFrame({"sample": ["P2", "P2"], "chrom": "chr1", "start": [900, 5000], "end": [1000, 5100],
                               "vaf": [0.5, 0.25]}), at=("chrom", "start", "end"))
    ab = a + b
    assert type(ab) is gb.Block and len(ab) == 4 and ab.columns == ["sample", "chrom", "start", "end", "cn", "vaf"]
    assert ab["sample"].tolist() == ["P1", "P1", "P2", "P2"]
    np.testing.assert_array_equal(ab["cn"], [3, 1, np.nan, np.nan])          # a column one side lacks is NaN there
    np.testing.assert_array_equal(ab["vaf"], [np.nan, np.nan, 0.5, 0.25])
    assert ab.at.to_records() == [("chr1", 100, 200, "."), ("chr1", 900, 1000, "."), ("chr1", 5000, 5100, ".")]
    assert ab.rows.tolist() == [0, 1, 1, 2]                                  # the position both hold is one
    np.testing.assert_array_equal((peaks @ ab).count(), (peaks @ a).count() + (peaks @ b).count())
    two = hits + hits                                                        # rows= a column: it follows them
    assert two.rows == "peak" and two["peak"].tolist() == [0, 0, 2, 3, -1] * 2 and two.at.to_records() == peaks.to_records()


def test_gene_records_are_joined_to_gene_records_through_loops():
    from test_joins import _annot
    genes = _annot()                                         # A and C share the promoter [0, 2001), B has [6999, 9000)
    loops = gb.Pairs(gb.Loci.from_records([("chr1", 1900, 2000), ("chr1", 8000, 8100)]), [0], [1],
                     {"score": np.array([3.0])})
    t = (genes @ loops @ genes).collect()
    assert sorted(zip(t["genes.gene_name"], t["genes_2.gene_name"])) == [("A", "B"), ("B", "A"), ("B", "C"), ("C", "B")]
    assert (genes.where(gene_name="B") @ loops @ genes).collect()["genes_2.gene_name"].tolist() == ["A", "C"]
    assert np.array_equal((genes @ loops.score @ genes).array().toarray(), [[0, 0, 3], [0, 0, 3], [3, 3, 0]])


@pytest.mark.parametrize("make, error, message", [
    (lambda: gb.Block(_hits(), at=gb.Pairs.from_frame(frame(
        [("chr1", 1, 2, "chr1", 5, 6)], ("chrom1", "start1", "end1", "chrom2", "start2", "end2")))),
     TypeError, "A Pairs carries its own columns"),
    (lambda: gb.Block(_hits(), rows="peak"), TypeError, "missing 1 required positional argument: 'at'"),
    (lambda: gb.Block(_hits(), at=_peaks(), rows="nope"), KeyError, r"Block has no column 'nope'; it has 'motif'"),
    (lambda: gb.Block(_hits(), at=_peaks(), rows=[0, 1, 2, 3, 9]), ValueError,
     r"one row number of the positions per record \(5 records, rows 0 to 3"),
    (lambda: gb.Block(_hits(), at=_peaks(), rows=[0, 1]), ValueError, "one row number of the positions per record"),
    (lambda: gb.Block(_hits(), at=_peaks(), rows="score"), ValueError, "one row number of the positions per record"),
    (lambda: gb.Block(_hits(), at=_peaks()), ValueError, "5 records and 4 positions; without rows="),
    (lambda: gb.Block(_hits(), at="peaks", rows="peak"), TypeError, "at is a Loci or the position columns of the "
                                                                    "table, not str"),
    (lambda: gb.Block(_hits(), at=("chrom", "start", "end")), ValueError, "it has no column 'chrom', 'start', 'end'"),
    (lambda: gb.Block(_hits(), at=("motif", "peak")), ValueError, "at names the chrom, start and end columns"),
    (lambda: gb.Block(_hits(), at=("motif", "peak", "score"), rows="peak"), TypeError, "rows= goes with a Loci"),
    (lambda: gb.Block(_hits(), at=7, rows="peak"), TypeError, "not int"),
    (lambda: gb.Block(gb.Block(_hits(), at=_peaks(), rows="peak"), at=_peaks()), TypeError, "not Block"),
])
def test_a_block_says_what_is_wrong_with_it(make, error, message):
    with pytest.raises(error, match=message):
        make()


def test_block_is_public():
    assert "Block" in gb.__all__ and gb.Block.__module__ == "genomeblocks.records"


def _vcf(path, samples, lines):
    path.write_text("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + "\t".join(samples)
                    + "\n" + "".join("\t".join(line) + "\n" for line in lines))
    return path


def test_make_reads_the_genotypes_with_no_called_allele_as_a_block_of_their_own(tmp_path):
    from genomeblocks.backends.tables import vcf_samples
    p = _vcf(tmp_path / "c.vcf", ["P1", "P2", "P3"], [
        ("chr1", "100", ".", "AC", "A", ".", "PASS", ".", "GT", "./.", "0/1", "0/0"),
        ("chr1", "200", ".", "G", "T", ".", "PASS", ".", "GT", "0/0", ".", "./1")])
    uncalled = gb.Variants.read(p, genotypes="missing")
    assert uncalled.at.to_records() == [("chr1", 99, 101, "."), ("chr1", 199, 200, ".")]
    assert list(uncalled.data) == ["sample", "chrom", "start", "end", "pos", "ref"]
    assert pd.DataFrame(uncalled.data)[["sample", "start", "end"]].values.tolist() == [["P1", 99, 101], ["P2", 199, 200]]
    cre = gb.Loci.from_frame(frame([("chr1", 90, 150), ("chr1", 190, 250)]))
    calls = gb.Variants.read(p)
    first = cre.where("start == 90")
    assert (calls & first)["sample"].tolist() == ["P2"]
    assert (uncalled & first)["sample"].tolist() == ["P1"]
    assert sorted(set(vcf_samples(p)) - set((calls & first)["sample"]) - set((uncalled & first)["sample"])) == ["P3"]
    M, samples = uncalled.indicator("sample")
    assert samples.tolist() == ["P1", "P2"]
    assert np.array_equal(((cre @ uncalled).array() @ M).toarray(), [[1, 0], [0, 1]])


def test_make_reads_the_missing_genotypes_of_a_mapping_of_files(tmp_path):
    p1 = _vcf(tmp_path / "p1.vcf", ["NORMAL", "TUMOR"], [("chr1", "100", ".", "A", "G", ".", "PASS", ".", "GT", "0/0", "./.")])
    p2 = _vcf(tmp_path / "p2.vcf", ["NORMAL", "TUMOR"], [("chr1", "100", ".", "A", "G", ".", "PASS", ".", "GT", "./.", "0/1")])
    files = {"P1": p1, "P2": p2}
    assert gb.Variants.read(files, samples="TUMOR", genotypes="missing").data["sample"].tolist() == ["P1"]
    assert gb.Variants.read(files, samples="TUMOR").data["sample"].tolist() == ["P2"]
    with pytest.raises(ValueError, match="genotypes="):
        gb.Variants.read(p1, genotypes="x")


# ── two blocks of records meet where they stand ────────────────────────────
#
#   gene  window          calls in it (sample, dosage)
#   G1    chr1:100-200    c0 (P1, 1), c1 (P2, 2), c2 (P1, 1, deletion)
#   G2    chr1:150-250    c0 (P1, 1): one call in two windows
#   G3    chr1:1000-1100  c4 (P2, 2)
#   G4    chr1:3000-3100  none; c3 (P3) lies in no window

@pytest.fixture
def records():
    genes = gb.Block(pd.DataFrame({"gene_name": ["G1", "G2", "G3", "G4"], "chrom": "chr1",
                                   "start": [100, 150, 1000, 3000], "end": [200, 250, 1100, 3100]}),
                     at=("chrom", "start", "end"))
    calls = gb.Block(pd.DataFrame({"sample": ["P1", "P2", "P1", "P3", "P2"], "chrom": "chr1",
                                   "start": [160, 120, 130, 5000, 1050], "end": [161, 121, 132, 5001, 1051],
                                   "type": ["snv", "snv", "deletion", "snv", "snv"],
                                   "dosage": np.array([1, 2, 1, 1, 2], np.int8)}), at=("chrom", "start", "end"))
    return genes, calls


def test_two_blocks_of_records_meet_where_their_positions_overlap(records):
    genes, calls = records
    assert (genes & calls)["gene_name"].tolist() == ["G1", "G2", "G3"] and (genes - calls)["gene_name"].tolist() == ["G4"]
    assert (calls & genes)["start"].tolist() == [160, 120, 130, 1050] and (calls - genes)["start"].tolist() == [5000]
    assert (genes & calls.where("type == 'deletion'"))["gene_name"].tolist() == ["G1"]
    j = genes @ calls
    assert repr(j).startswith("Chain(records @ positions @ positions_2 @ records_2)")
    assert np.array_equal(j.array().toarray(), [[1, 1, 1, 0, 0], [1, 0, 0, 0, 0], [0, 0, 0, 0, 1], [0, 0, 0, 0, 0]])
    assert np.array_equal((calls @ genes).array().toarray(), j.array().toarray().T)
    assert j.count().tolist() == [3, 1, 1, 0]
    assert j.sum("dosage").tolist() == [4.0, 1.0, 2.0, 0.0]
    assert j.collect("records", "records_2")[["records", "records_2"]].values.tolist() == \
        [[0, 0], [0, 1], [0, 2], [1, 0], [2, 4]]


def test_the_gene_by_patient_matrix_of_the_calls_in_the_windows(records):
    genes, calls = records
    M, samples = calls.indicator("sample")
    assert samples.tolist() == ["P1", "P2", "P3"]
    assert np.array_equal(((genes @ calls.dosage).array() @ M).toarray(), [[2, 2, 0], [1, 0, 0], [0, 2, 0], [0, 0, 0]])
    assert np.array_equal(((genes @ calls).array() @ M).toarray(), [[2, 1, 0], [1, 0, 0], [0, 1, 0], [0, 0, 0]])
    some = genes.where(gene_name=["G2", "G3"])
    assert (some & calls)["gene_name"].tolist() == ["G2", "G3"]
    assert np.array_equal(((some @ calls.dosage).array() @ M).toarray(), [[1, 0, 0], [0, 2, 0]])


def test_records_at_one_table_join_at_its_rows_not_by_overlap(records):
    genes, _ = records
    marks = gb.Block({"mark": np.array(["m0", "m1"], object), "window": np.array([0, 3])}, at=genes.at, rows="window")
    j = marks @ genes                                       # G2 overlaps G1's window: not its row
    assert repr(j).startswith("Chain(records @ positions @ records_2)")
    assert np.array_equal(j.array().toarray(), [[1, 0, 0, 0], [0, 0, 0, 1]])


def test_two_blocks_of_records_meet_through_pairs(records):
    genes, calls = records
    loops = gb.Pairs.from_frame(frame([("chr1", 120, 130, "chr1", 5000, 5010, 2.0)],
                                      ("chrom1", "start1", "end1", "chrom2", "start2", "end2", "w")))
    j = genes @ loops @ calls
    assert repr(j).startswith("Chain(records @ positions @ pairs @ positions_2 @ records_2)")
    assert np.array_equal(j.array().toarray(), [[0, 0, 0, 1, 0]] + [[0] * 5] * 3)   # G1's window to c3
    assert (genes & calls @ loops)["gene_name"].tolist() == ["G1"]


def test_a_table_read_from_a_file_is_the_table_pandas_reads(tmp_path):
    expr = tmp_path / "expr.tsv"
    expr.write_text("gene_name\ttpm\tgroup\nKLK3\t12.5\ta\nAR\t3.0\tb\nTMPRSS2\t0.5\ta\n")
    groups = tmp_path / "groups.csv"
    groups.write_text("# groups\ngroup;label\na;up\nb;down\n")
    for path, table, options in ((expr, pd.read_csv(expr, sep="\t"), {}),
                                 (groups, pd.read_csv(groups, sep=";", comment="#"), {"sep": ";", "comment": "#"})):
        t = gb.Table.read(path, **options)
        assert type(t) is gb.Table and list(t) == list(table.columns)
        for c in table.columns:
            assert t[c].dtype == table[c].to_numpy().dtype and t[c].tolist() == table[c].tolist()
    genes = gb.Loci.from_frame(pd.DataFrame({"chrom": ["chr1", "chr1"], "start": [0, 100], "end": [10, 110],
                                             "gene_name": ["AR", "MYC"]}))
    assert genes.attach(gb.Table.read(expr), on="gene_name")["tpm"].tolist()[0] == 3.0


def test_a_table_reads_tables_only_and_holds_columns_of_one_length(tmp_path):
    bed = tmp_path / "peaks.bed"
    bed.write_text("chr1\t1\t2\n")
    with pytest.raises(ValueError, match=r"Table.read reads .tsv, .txt and .csv \(.gz too\); .*peaks.bed is read with "
                                         r"Loci.read, not Table.read"):
        gb.Table.read(bed)
    with pytest.raises(ValueError, match=r"Table\(data\): its columns have different lengths \(\[1, 2\]\)"):
        gb.Table({"a": [1, 2], "b": [1]})
    with pytest.raises(TypeError, match="Table\\(data\\): a table of columns"):
        gb.Table([1, 2])


def test_a_table_stands_at_positions_as_a_frame_does(tmp_path):
    seg = tmp_path / "segments.tsv"
    seg.write_text("sample\tchrom\tstart\tend\tcn\nP1\tchr1\t100\t300\t3\nP2\tchr1\t250\t900\t1\n")
    from_table = gb.Block(gb.Table.read(seg), at=("chrom", "start", "end"))
    from_frame = gb.Block(pd.read_csv(seg, sep="\t"), at=("chrom", "start", "end"))
    assert from_table.to_pandas().equals(from_frame.to_pandas())
    assert from_table.at.to_pandas().equals(from_frame.at.to_pandas())
    cre = _peaks()
    assert (cre & from_table).to_records() == (cre & from_frame).to_records() == [("chr1", 100, 200, "."),
                                                                                  ("chr1", 500, 600, ".")]

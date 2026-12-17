"""A block of the user's own: gb.Block and __genomeblock__."""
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
def genome():
    c = gb.Genome("toy")
    c.add("peaks", _peaks())
    c.add("snps", gb.Loci.from_frame(frame([("chr1", 150, 151), ("chr1", 950, 951)])))
    c.add("hits", gb.Block(_hits(), at=c.peaks, rows="peak", key="motif"))
    c.add("loops", gb.Pairs.from_frame(frame([("chr1", 100, 200, "chr1", 2000, 2100, 9.0)],
                                             ("chrom1", "start1", "end1", "chrom2", "start2", "end2", "w"))))
    return c


def test_a_block_adds_its_records_as_a_table_that_stands_at_its_positions(genome):
    assert genome.blocks == {"peaks": "loci", "snps": "loci", "hits": "table", "loops": "pairs"}
    assert genome.relations == [("hits", "peaks", "position")]
    assert genome.edges("hits", "peaks")[["hits", "peaks"]].values.tolist() == [[0, 0], [1, 0], [2, 2], [3, 3]]
    assert genome.hits["A"].rows().tolist() == [0, 2]       # key= is the column a value looks up
    assert "hits -- peaks  by position" in repr(genome)


def test_records_meet_other_blocks_where_they_stand(genome):
    assert (genome.hits & genome.snps).rows().tolist() == [0, 1, 2]
    assert (genome.hits - genome.snps).rows().tolist() == [3, 4]  # the record in no peak meets nothing
    assert (genome.peaks & genome.hits).rows().tolist() == [0, 2, 3]
    assert (genome.snps & genome.hits["B"]).rows().tolist() == [0]
    j = (genome.snps @ genome.hits).to_pandas()
    assert j[["snps", "hits"]].values.tolist() == [[0, 0], [0, 1], [1, 2]]
    assert (genome.hits.where("score > 1") & genome.snps).rows().tolist() == [1, 2]


def test_records_are_joined_through_a_pairs_block_at_either_end(genome):
    j = (genome.hits @ genome.loops @ genome.hits).to_pandas()
    assert sorted(j[["hits", "hits_2"]].values.tolist()) == [[0, 3], [1, 3], [3, 0], [3, 1]]
    m = (genome.hits @ genome.loops.w @ genome.hits).array()
    assert m.shape == (5, 5) and m[0, 3] == 9.0 and m[3, 1] == 9.0 and m.sum() == 36.0
    assert (genome.peaks @ genome.loops @ genome.hits).to_pandas()[["peaks", "hits"]].values.tolist() == [[0, 3], [3, 0], [3, 1]]
    assert (genome.hits & (genome.hits["C"] @ genome.loops)).rows().tolist() == [0, 1]


def test_positions_that_are_not_in_the_genome_come_in_with_the_block():
    c = gb.Genome("toy")
    c.add("hits", gb.Block(_hits(), at=_peaks(), rows="peak"))
    assert c.blocks == {"hits": "table", "hits_loci": "loci"} and len(c.hits_loci) == 4
    c = gb.Genome("toy")
    c.add("hits", gb.Block(_hits(), at=_peaks(), rows="peak", place="sites"))
    assert c.blocks == {"hits": "table", "sites": "loci"} and c.relations == [("hits", "sites", "position")]
    P = _peaks()                                            # a Loci the genome holds is used under its own name
    c = gb.Genome("toy")
    c.add("cre", P)
    c.add("hits", gb.Block(_hits(), at=P, rows="peak"))
    assert c.blocks == {"cre": "loci", "hits": "table"}
    c.add("more", gb.Block(_hits(), at="cre", rows=np.array([3, 3, 3, -1, 0])))      # rows as an array
    assert c.edges("more", "cre")[["more", "cre"]].values.tolist() == [[0, 3], [1, 3], [2, 3], [4, 0]]


def test_without_rows_each_record_stands_at_the_position_of_its_row():
    c = gb.Genome("toy")
    c.add("snps", gb.Loci.from_frame(frame([("chr1", 950, 951)])))
    c.add("signal", gb.Block(pd.DataFrame({"v": [1.0, 2.0, 3.0, 4.0]}), at=_peaks()))
    assert (c.signal & c.snps).to_pandas()["v"].tolist() == [3.0]


def test_position_columns_of_the_table_make_the_positions_once_each():
    calls = pd.DataFrame({"chrom": ["chr1", "chr1", "chr1"], "start": [900, 100, 900], "end": [1000, 200, 1000],
                          "sample": ["s1", "s2", "s2"]})
    c = gb.Genome("toy")
    c.add("snps", gb.Loci.from_frame(frame([("chr1", 950, 951)])))
    c.add("calls", gb.Block(calls, at=("chrom", "start", "end"), key="sample"))
    assert c.blocks == {"snps": "loci", "calls": "table", "calls_loci": "loci"}
    assert c.calls_loci.to_pandas()[["start", "end"]].values.tolist() == [[900, 1000], [100, 200]]
    assert (c.calls & c.snps).to_pandas()["sample"].tolist() == ["s1", "s2"]
    assert (c.calls["s2"] - c.snps).to_pandas()["start"].tolist() == [100]
    assert len(c.calls) == 3                                # a Loci would have refused the repeated position


def test_a_class_says_what_block_it_is():
    class Hits:
        def __init__(self):
            self.records, self.peaks = _hits(), _peaks()

        def __genomeblock__(self):
            return gb.Block(self.records, at=self.peaks, rows="peak", key="motif")

    class Sites:                                            # a class may also give a Loci or a Pairs as it is
        def __genomeblock__(self):
            return _peaks()

    c = gb.Genome("toy")
    c.add("hits", Hits())
    c.add("sites", Sites())
    assert c.blocks == {"hits": "table", "hits_loci": "loci", "sites": "loci"}
    assert c.hits["A"].rows().tolist() == [0, 2]
    c.add("named", Hits(), key="score")                     # add(key=) wins over the key of the block
    assert c.named[3.0].rows().tolist() == [2]

    class Loop:
        def __genomeblock__(self):
            return self

    with pytest.raises(TypeError, match=r"Loop.__genomeblock__\(\) gives a gb.Block, a Loci, a Pairs or a table"):
        c.add("loop", Loop())


def test_a_block_without_at_is_its_data():
    c = gb.Genome("toy")
    c.add("peaks", gb.Block(_peaks()))
    c.add("meta", gb.Block(pd.DataFrame({"motif": ["A", "B"], "family": ["x", "y"]}), key="motif"))
    assert c.blocks == {"peaks": "loci", "meta": "table"} and c.meta["B"].rows().tolist() == [1]
    assert repr(gb.Block(_hits(), at=_peaks(), key="motif")) == \
        "Block(5 records, at=Loci[4], key='motif', columns=[motif, peak, score])"
    assert repr(gb.Block(_hits(), at="cre")) == "Block(5 records, at='cre', columns=[motif, peak, score])"
    assert repr(gb.Block(_peaks())) == "Block(Loci)"


def test_a_gene_model_is_a_block_of_the_same_kind():
    from test_genome import _annot
    B = _annot().__genomeblock__()
    assert isinstance(B, gb.Block) and B.key == "gene_name" and isinstance(B.at, gb.Loci)
    c, d = gb.Genome("a", assembly="hg19"), gb.Genome("b", assembly="hg19")
    c.add("genes", _annot())
    d.add("tx", B)
    assert d.blocks == {"tx": "table", "tx_promoters": "loci"} and d.relations == [("tx", "tx_promoters", "promoter")]
    assert d.tx_promoters.to_pandas().equals(c.promoters.to_pandas())
    assert d.edges("tx", "tx_promoters").values.tolist() == c.edges("genes", "promoters").values.tolist()


def test_gene_records_are_joined_to_gene_records_through_loops():
    from test_genome import _annot
    c = gb.Genome("g", assembly="hg19")
    c.add("genes", _annot())                                # A and C share the promoter [0, 2001), B has [6999, 9000)
    c.add("loops", gb.Pairs(gb.Loci.from_records([("chr1", 1900, 2000), ("chr1", 8000, 8100)]), [0], [1],
                            {"score": np.array([3.0])}))
    j = (c.genes @ c.loops @ c.genes).to_pandas()
    assert sorted(zip(j["genes.gene_name"], j["genes_2.gene_name"])) == [("A", "B"), ("B", "A"), ("B", "C"), ("C", "B")]
    assert (c.genes["B"] @ c.loops @ c.genes).to_pandas()["genes_2.gene_name"].tolist() == ["A", "C"]
    assert (c.promoters @ c.loops @ c.genes).to_pandas()["genes.gene_name"].tolist() == ["B", "A", "C"]
    assert np.array_equal((c.genes @ c.loops.score @ c.genes).array().toarray(), [[0, 0, 3], [0, 0, 3], [3, 3, 0]])


@pytest.mark.parametrize("make, error, message", [
    (lambda: gb.Block(_hits(), at=gb.Pairs.from_frame(frame(
        [("chr1", 1, 2, "chr1", 5, 6)], ("chrom1", "start1", "end1", "chrom2", "start2", "end2")))),
     TypeError, "A Pairs carries its own columns"),
    (lambda: gb.Block(_hits(), rows="peak"), TypeError, "rows and place describe at="),
    (lambda: gb.Block(_hits(), place="sites"), TypeError, "rows and place describe at="),
])
def test_a_block_refuses_what_it_cannot_stand_at(make, error, message):
    with pytest.raises(error, match=message):
        make()


@pytest.mark.parametrize("block, error, message", [
    (lambda: gb.Block(_hits(), at=_peaks(), rows="nope"), ValueError, r"rows='nope'\) is not a column of the table; it has 'motif'"),
    (lambda: gb.Block(_hits(), at=_peaks(), rows=[0, 1, 2, 3, 9]), ValueError, r"one row number of the positions per record \(5 records, rows 0 to 3"),
    (lambda: gb.Block(_hits(), at=_peaks(), rows=[0, 1]), ValueError, "one row number of the positions per record"),
    (lambda: gb.Block(_hits(), at=_peaks(), rows="score"), ValueError, "one row number of the positions per record"),
    (lambda: gb.Block(_hits(), at=_peaks()), ValueError, "5 records and 4 positions; without rows="),
    (lambda: gb.Block(_hits(), at="cre", rows="peak"), ValueError, "'cre' is not a block of the genome"),
    (lambda: gb.Block(_hits(), at="loops", rows="peak"), ValueError, "'loops' is pairs"),
    (lambda: gb.Block(_hits(), at="peaks", rows="peak", place="sites"), ValueError, "the positions are the block 'peaks', which keeps its name"),
    (lambda: gb.Block(_peaks(), at=_peaks()), TypeError, "Loci already sits on the genome, so add it as it is"),
    (lambda: gb.Block(_hits(), at=("chrom", "start", "end")), ValueError, "it has no column 'chrom', 'start', 'end'"),
    (lambda: gb.Block(_hits(), at=("motif", "peak")), ValueError, "at names the chrom, start and end columns"),
    (lambda: gb.Block(_hits(), at=("motif", "peak", "score"), rows="peak"), TypeError, "rows= goes with a Loci or the name of a block"),
    (lambda: gb.Block(_hits(), at=7, rows="peak"), TypeError, "not int"),
    (lambda: gb.Block(gb.Block(_hits())), TypeError, "not Block"),
])
def test_adding_a_block_says_what_is_wrong_with_it(genome, block, error, message):
    before = genome.blocks
    with pytest.raises(error, match=message):
        genome.add("h", block())
    assert genome.blocks == before and genome.relations == [("hits", "peaks", "position")]  # nothing is half added


def test_block_is_public():
    assert "Block" in gb.__all__ and gb.Block.__module__ == "genomeblocks.genome"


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
    assert uncalled.key == "sample" and uncalled.at.to_records() == [("chr1", 99, 101, "."), ("chr1", 199, 200, ".")]
    assert list(uncalled.data) == ["sample", "chrom", "start", "end", "pos", "ref"]
    assert pd.DataFrame(uncalled.data)[["sample", "start", "end"]].values.tolist() == [["P1", 99, 101], ["P2", 199, 200]]
    g = gb.Genome("c")
    g.add("cre", gb.Loci.from_frame(frame([("chr1", 90, 150), ("chr1", 190, 250)])))
    g.add("calls", gb.Variants.read(p))
    g.add("uncalled", uncalled)
    g.add("patients", {"sample": vcf_samples(p)}, key="sample")
    first = g.cre.where("start == 90")
    assert (g.patients & (g.calls & first)).column("sample").tolist() == ["P2"]
    assert (g.patients & (g.uncalled & first)).column("sample").tolist() == ["P1"]
    assert (g.patients - (g.calls & first) - (g.uncalled & first)).column("sample").tolist() == ["P3"]
    assert np.array_equal((g.cre @ g.uncalled @ g.patients).array().toarray(), [[1, 0, 0], [0, 1, 0]])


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
    g = gb.Genome("records")
    genes = pd.DataFrame({"gene_name": ["G1", "G2", "G3", "G4"], "chrom": "chr1",
                          "start": [100, 150, 1000, 3000], "end": [200, 250, 1100, 3100]})
    g.add("genes", gb.Block(genes, at=("chrom", "start", "end"), key="gene_name"))
    calls = pd.DataFrame({"sample": ["P1", "P2", "P1", "P3", "P2"], "chrom": "chr1",
                          "start": [160, 120, 130, 5000, 1050], "end": [161, 121, 132, 5001, 1051],
                          "type": ["snv", "snv", "deletion", "snv", "snv"],
                          "dosage": np.array([1, 2, 1, 1, 2], np.int8)})
    g.add("calls", gb.Block(calls, at=("chrom", "start", "end"), key="sample"))
    g.add("patients", {"sample": np.array(["P1", "P2", "P3", "P4"], object)}, key="sample")
    return g


def test_two_blocks_of_records_meet_where_their_positions_overlap(records):
    g = records
    assert (g.genes & g.calls).rows().tolist() == [0, 1, 2] and (g.genes - g.calls).rows().tolist() == [3]
    assert (g.calls & g.genes).rows().tolist() == [0, 1, 2, 4] and (g.calls - g.genes).rows().tolist() == [3]
    assert (g.genes & g.calls.where("type == 'deletion'")).rows().tolist() == [0]
    j = g.genes @ g.calls
    assert repr(j).startswith("Chain(records: genes @ genes_loci @ calls_loci @ calls)")
    assert np.array_equal(j.array().toarray(), [[1, 1, 1, 0, 0], [1, 0, 0, 0, 0], [0, 0, 0, 0, 1], [0, 0, 0, 0, 0]])
    assert np.array_equal((g.calls @ g.genes).array().toarray(), j.array().toarray().T)
    assert j.count().to_pandas()["count"].tolist() == [3, 1, 1, 0]
    assert j.sum("calls.dosage").to_pandas()["calls_dosage"].tolist() == [4.0, 1.0, 2.0, 0.0]
    assert j.collect("genes", "calls")[["genes", "calls"]].values.tolist() == [[0, 0], [0, 1], [0, 2], [1, 0], [2, 4]]


def test_the_gene_by_patient_matrix_of_the_calls_in_the_windows(records):
    g = records
    m = (g.genes @ g.calls.dosage @ g.patients).array()
    assert np.array_equal(m.toarray(), [[2, 2, 0, 0], [1, 0, 0, 0], [0, 2, 0, 0], [0, 0, 0, 0]])
    assert np.array_equal((g.genes @ g.calls @ g.patients).array("calls").toarray(),
                          [[2, 1, 0, 0], [1, 0, 0, 0], [0, 1, 0, 0], [0, 0, 0, 0]])
    some = g.genes.where(gene_name=["G2", "G3"])
    assert (some & g.calls).rows().tolist() == [1, 2]
    assert np.array_equal((some @ g.calls.dosage @ g.patients).array().toarray()[1:3], [[1, 0, 0, 0], [0, 2, 0, 0]])


def test_records_at_one_loci_block_meet_at_its_rows_not_by_overlap(records):
    g = records
    g.add("marks", gb.Block({"mark": np.array(["m0", "m1"], object), "window": np.array([0, 3])},
                            at="genes_loci", rows="window"))
    assert (g.genes & g.marks).rows().tolist() == [0, 3]                    # G2 overlaps G1's window: not its row
    j = g.marks @ g.genes
    assert repr(j).startswith("Chain(records: marks @ genes_loci @ genes)")
    assert np.array_equal(j.array().toarray(), [[1, 0, 0, 0], [0, 0, 0, 1]])


def test_a_shared_key_wins_over_the_positions(records):
    g = records
    # notes hold gene_name, the key of genes: genes and notes meet by that column, as two tables do,
    # so the note on G3 meets G3 although it stands in the window of G1
    notes = pd.DataFrame({"gene_name": ["G3"], "chrom": ["chr1"], "start": [110], "end": [111]})
    g.add("notes", gb.Block(notes, at=("chrom", "start", "end")))
    assert (g.genes & g.notes).rows().tolist() == [2]
    assert (g.genes @ g.notes).rows("genes").tolist() == [2]


def test_two_blocks_of_records_meet_through_a_pairs_block(records):
    g = records
    g.add("loops", gb.Pairs.from_frame(frame([("chr1", 120, 130, "chr1", 5000, 5010, 2.0)],
                                             ("chrom1", "start1", "end1", "chrom2", "start2", "end2", "w"))))
    j = g.genes @ g.loops @ g.calls
    assert repr(j).startswith("Chain(records: genes @ genes_loci @ loops @ calls_loci @ calls)")
    assert np.array_equal(j.array().toarray(), [[0, 0, 0, 1, 0]] + [[0] * 5] * 3)   # G1's window to c3
    assert (g.genes & g.calls @ g.loops).rows().tolist() == [0]


def test_a_table_read_from_a_file_is_the_table_the_path_gives(tmp_path):
    expr = tmp_path / "expr.tsv"
    expr.write_text("gene_name\ttpm\tgroup\nKLK3\t12.5\ta\nAR\t3.0\tb\nTMPRSS2\t0.5\ta\n")
    groups = tmp_path / "groups.csv"
    groups.write_text("group,label\na,up\nb,down\n")
    by_path, by_table = gb.Genome("p"), gb.Genome("t")
    by_path.add("expr", str(expr), key="gene_name")
    by_path.add("groups", str(groups), key="group")
    by_table.add("expr", gb.Table.read(expr), key="gene_name")
    by_table.add("groups", gb.Table.read(groups), key="group")
    a, b = by_path.data("expr"), by_table.data("expr")
    assert type(b) is gb.Table and list(a) == list(b)
    for c in a:
        assert a[c].dtype == b[c].dtype and a[c].tolist() == b[c].tolist()
    assert by_table.expr["AR"].rows().tolist() == by_path.expr["AR"].rows().tolist() == [1]
    assert ((by_table.expr @ by_table.groups).collect().equals((by_path.expr @ by_path.groups).collect()))
    assert by_table.blocks == by_path.blocks


def test_a_table_reads_tables_only_and_holds_columns_of_one_length(tmp_path):
    bed = tmp_path / "peaks.bed"
    bed.write_text("chr1\t1\t2\n")
    with pytest.raises(ValueError, match=r"Table.read reads .tsv, .txt and .csv \(.gz too\); .*peaks.bed is read with "
                                         r"Loci.read not Table.read"):
        gb.Table.read(bed)
    with pytest.raises(ValueError, match=r"Table\(data\): its columns have different lengths \(\[1, 2\]\)"):
        gb.Table({"a": [1, 2], "b": [1]})
    with pytest.raises(TypeError, match="Table\\(data\\): a table of columns"):
        gb.Table([1, 2])


def test_a_table_stands_at_positions_as_a_frame_does(tmp_path):
    seg = tmp_path / "segments.tsv"
    seg.write_text("sample\tchrom\tstart\tend\tcn\nP1\tchr1\t100\t300\t3\nP2\tchr1\t250\t900\t1\n")
    from_table, from_frame = gb.Genome("t"), gb.Genome("f")
    from_table.add("segments", gb.Block(gb.Table.read(seg), at=("chrom", "start", "end"), key="sample"))
    from_frame.add("segments", gb.Block(pd.read_csv(seg, sep="\t"), at=("chrom", "start", "end"), key="sample"))
    assert from_table.blocks == from_frame.blocks == {"segments": "table", "segments_loci": "loci"}
    assert from_table.segments.to_pandas().equals(from_frame.segments.to_pandas())
    assert from_table.segments_loci.to_pandas().equals(from_frame.segments_loci.to_pandas())
    for g in (from_table, from_frame):
        g.add("cre", _peaks())
    assert (from_table.cre & from_table.segments).rows().tolist() == (from_frame.cre & from_frame.segments).rows().tolist()

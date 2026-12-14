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
    m = (genome.hits @ genome.loops.w @ genome.hits).matrix()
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
    assert repr(gb.Block(_hits(), at=_peaks(), key="motif")) == "Block(DataFrame, at=Loci[4], key='motif')"
    assert repr(gb.Block(_hits(), at="cre")) == "Block(DataFrame, at='cre')"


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
    assert np.array_equal((c.genes @ c.loops.score @ c.genes).matrix().toarray(), [[0, 0, 3], [0, 0, 3], [3, 3, 0]])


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

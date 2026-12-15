"""Read pairs in a Genome: the .pairs / .allValidPairs reader and the count of read pairs between rows.

Every expected count is worked out by hand from the reads below; positions in a file are 1-based."""
import gzip
import warnings

import numpy as np
import pytest

import genomeblocks as gb
from genomeblocks.backends.cooler import write_cool
from genomeblocks.backends.readpairs import is_read_pairs, open_read_pairs

ROWS = [("chr1", 1000, 1100),       # R0
        ("chr1", 5000, 5200),       # R1
        ("chr1", 5250, 5300),       # R2: in no pair, still competes for ends
        ("chr1", 20000, 20100),     # R3
        ("chr1", 20201, 20300),     # R4: base 20150 is 51 bases from R3 and from R4, a tie
        ("chr2", 1000, 1100),       # R5
        ("chr2", 50000, 50100),     # R6
        ("chrX", 100, 200)]         # R7: no read lies on chrX
PAIRS = [(0, 1), (1, 3), (1, 4), (3, 4), (0, 5), (5, 6), (5, 7)]
READS = [("chr1", 1001, "chr1", 5001),     # the first bases of R0 and R1
         ("chr1", 1100, "chr1", 5200),     # their last bases
         ("chr1", 1200, "chr1", 4901),     # 100 bases right of R0, 100 bases left of R1
         ("chr1", 1201, "chr1", 5001),     # 101 bases right of R0
         ("chr1", 4900, "chr1", 1001),     # 101 bases left of R1
         ("chr1", 20151, "chr1", 5001),    # the tie goes to the left row, R3
         ("chr1", 20152, "chr1", 5001),    # one base further: R4 is nearer
         ("chr1", 20001, "chr1", 20250),   # R3 and R4, 249 bases apart
         ("chr1", 1050, "chr2", 1050),     # trans: R0 and R5
         ("chr1", 1050, "chr1", 5231),     # R2 (in no pair) is nearer than R1: no pair of rows
         ("chr2", 1001, "chr2", 50001),    # R5 and R6
         ("chr1", 1050, "chr1", 200001),   # far past the last row of chr1: no row
         ("chr3", 10, "chr1", 1050)]       # a chromosome without rows


def _write(path, reads, layout):
    lines = []
    if layout == "4DN":
        lines += ["## pairs format v1.0", "#chromsize: chr1 300000", "#chromsize: chr2 60000",
                  "#chromsize: chr3 1000", "#columns: readID chr1 pos1 chr2 pos2 strand1 strand2 pair_type"]
    for k, (c1, p1, c2, p2) in enumerate(reads):
        lines.append({"HiC-Pro": f"r{k}\t{c1}\t{p1}\t+\t{c2}\t{p2}\t-\t300\tHIC_{c1}_1\tHIC_{c2}_2\t42\t42",
                      "juicer": f"r{k}\t+\t{c1}\t{p1}\t0\t-\t{c2}\t{p2}\t1",
                      "4DN": f"r{k}\t{c1}\t{p1}\t{c2}\t{p2}\t+\t-\tUU",
                      "bare 4DN": f"r{k}\t{c1}\t{p1}\t{c2}\t{p2}\t+\t-"}[layout])
    text = "\n".join(lines) + "\n"
    with (gzip.open(path, "wt") if str(path).endswith(".gz") else open(path, "w")) as f:
        f.write(text)
    return str(path)


@pytest.fixture
def rows():
    return gb.Loci.from_records(ROWS)


@pytest.fixture
def pairs_file(tmp_path):
    return _write(tmp_path / "t.allValidPairs", READS, "HiC-Pro")


def _count(path, rows, **kw):
    i, j = np.array(PAIRS).T
    return open_read_pairs(path).count(rows, i, j, **kw)[0].tolist()


# ── the rule ─────────────────────────────────────────────────────────────

def test_an_end_belongs_to_the_row_that_holds_it_else_to_the_nearest_within_flank(pairs_file, rows):
    #      (0,1) (1,3) (1,4) (3,4) (0,5) (5,6) (5,7)
    assert _count(pairs_file, rows, flank=100) == [3, 1, 1, 0, 1, 1, 0]   # first, last base, exactly flank away; the tie
    assert _count(pairs_file, rows, flank=99) == [2, 1, 1, 0, 1, 1, 0]    # 100 bases away is one too far
    assert _count(pairs_file, rows, flank=0) == [2, 0, 0, 0, 1, 1, 0]     # inside the rows only
    i, j = np.array(PAIRS).T
    values, lacking = open_read_pairs(pairs_file).count(rows, i, j, flank=100)
    assert values.dtype == np.float64 and lacking == ["chrX"]


def test_min_distance_leaves_out_cis_read_pairs_closer_than_it(pairs_file, rows):
    assert _count(pairs_file, rows, flank=100, min_distance=0) == [3, 1, 1, 1, 1, 1, 0]   # R3-R4, 249 apart
    assert _count(pairs_file, rows, flank=100, min_distance=249) == [3, 1, 1, 1, 1, 1, 0]
    assert _count(pairs_file, rows, flank=100, min_distance=250) == [3, 1, 1, 0, 1, 1, 0]
    assert _count(pairs_file, rows, flank=100, min_distance=4000) == [2, 1, 1, 0, 1, 1, 0]   # 4,000 apart stays
    assert _count(pairs_file, rows, flank=100, min_distance=4001) == [1, 1, 1, 0, 1, 1, 0]
    assert _count(pairs_file, rows, flank=100, min_distance=10**9) == [0, 0, 0, 0, 1, 0, 0]  # trans counts


def test_a_read_pair_counts_for_at_most_one_pair_of_rows(tmp_path, rows):
    path = _write(tmp_path / "t.pairs", [("chr1", 1050, "chr1", 5100)] * 3, "4DN")
    h = open_read_pairs(path)
    got, _ = h.count(rows, [0, 1, 0, 0, 2], [1, 0, 1, 0, 1], flank=100)
    assert got.tolist() == [3, 3, 3, 0, 0]      # a pair listed twice or turned round gets the count; a row with itself 0
    assert h.count(rows, [], [], flank=100)[0].shape == (0,)


def test_two_blocks_place_each_end_in_each_and_count_a_read_pair_once(tmp_path):
    a = gb.Loci.from_records([("chr1", 1000, 3000), ("chr1", 10000, 10100)])
    b = gb.Loci.from_records([("chr1", 1000, 3000), ("chr1", 30000, 30100)])
    path = _write(tmp_path / "t.allValidPairs", [("chr1", 1001, "chr1", 2501),       # both ends in a0 and in b0
                                                 ("chr1", 30050, "chr1", 10050),     # b1, a1: either order
                                                 ("chr1", 10050, "chr1", 30050),
                                                 ("chr1", 1500, "chr1", 30001)], "juicer")
    got, _ = open_read_pairs(path).count(a, [0, 1, 0, 1], [0, 1, 1, 0], flank=0, b=b)
    assert got.tolist() == [1, 2, 1, 0]
    # on one block the first read pair has both ends in one row: no pair of rows
    assert open_read_pairs(path).count(a, [0], [1], flank=0, b=a)[0].tolist() == [0]


def test_overlapping_rows_raise(pairs_file):
    rows = gb.Loci.from_records([("chr1", 1000, 1100), ("chr1", 5000, 5200), ("chr1", 1050, 1150)])
    with pytest.raises(ValueError, match=r"rows 0 and 2 overlap \(chr1:1000-1100 and chr1:1050-1150\): an end in "
                                         r"both has no single owner"):
        open_read_pairs(pairs_file).count(rows, [0], [1], flank=0)
    ok = gb.Loci.from_records([("chr1", 1000, 1100), ("chr1", 1100, 1200)])            # book-ended rows are fine
    assert open_read_pairs(pairs_file).count(ok, [0], [1], flank=0, min_distance=0)[0].tolist() == [0]
    with pytest.raises(ValueError, match="rows 0 and 2 of b overlap"):
        open_read_pairs(pairs_file).count(ok, [0], [1], flank=0, b=rows)


def test_flank_and_min_distance_are_numbers_of_bases(pairs_file, rows):
    h = open_read_pairs(pairs_file)
    for bad in (-1, 2.5, True, None):
        with pytest.raises(ValueError, match="flank= is a number of bases"):
            h.count(rows, [0], [1], flank=bad)
    with pytest.raises(ValueError, match="min_distance= is a number of bases"):
        h.count(rows, [0], [1], flank=0, min_distance=-5)


def test_another_naming_style_raises(pairs_file):
    bare = gb.Loci.from_records([("1", 1000, 1100), ("1", 5000, 5200)])
    with pytest.raises(ValueError, match="naming style"):
        open_read_pairs(pairs_file).count(bare, [0], [1], flank=0)


# ── the file ─────────────────────────────────────────────────────────────

@pytest.mark.parametrize("gz", ["", ".gz"])
@pytest.mark.parametrize("layout, name", [("HiC-Pro", "t.allValidPairs"), ("juicer", "t.allValidPairs"),
                                          ("4DN", "t.pairs"), ("bare 4DN", "t.pairs")])
def test_every_layout_gives_the_same_counts(tmp_path, rows, layout, name, gz):
    path = _write(tmp_path / (name + gz), READS, layout)
    h = open_read_pairs(path)
    assert h.layout == {"bare 4DN": "4DN", "4DN": "#columns"}.get(layout, layout)
    assert _count(path, rows, flank=100) == [3, 1, 1, 0, 1, 1, 0]
    assert _count(path, rows, flank=100, block_size=128) == _count(path, rows, flank=100, block_size=1 << 20)


def test_a_layout_that_is_not_known_raises_or_is_named(tmp_path, rows):
    path = tmp_path / "t.pairs"
    path.write_text("".join(f"{c1}\t{p1}\t{c2}\t{p2}\n" for c1, p1, c2, p2 in READS))
    with pytest.raises(ValueError, match="fits none of the layouts read without columns="):
        open_read_pairs(path)
    h = open_read_pairs(path, columns=(0, 1, 2, 3))
    assert h.layout == "given"
    i, j = np.array(PAIRS).T
    assert h.count(rows, i, j, flank=100)[0].tolist() == [3, 1, 1, 0, 1, 1, 0]
    with pytest.raises(ValueError, match="no position in columns 0 and 2"):
        open_read_pairs(path, columns=(1, 0, 3, 2))
    head = tmp_path / "h.pairs"
    head.write_text("#columns: readID chrom1 start chrom2 end\nr\tchr1\t1\tchr1\t5\n")
    with pytest.raises(ValueError, match="lacks chr1, pos1, chr2 or pos2"):
        open_read_pairs(head)
    empty = tmp_path / "e.pairs"
    empty.write_text("## pairs format v1.0\n")
    with pytest.raises(ValueError, match="no read pairs"):
        open_read_pairs(empty)
    with pytest.raises(FileNotFoundError):
        open_read_pairs(tmp_path / "none.pairs")


@pytest.mark.parametrize("line", ["r9\t+\tchr1\tx\t0\t-\tchr1\t5001\t1",          # not a position
                                  "r9\t+\tchr1\t1001\t0\t-\tchr1\t5001\t1\textra"])  # one field more
def test_a_line_that_does_not_fit_the_layout_raises(tmp_path, rows, line):
    path = _write(tmp_path / "t.allValidPairs", READS, "juicer")
    with open(path, "a") as f:
        f.write(line + "\n")
    with pytest.raises(ValueError):
        _count(path, rows, flank=100)


def test_is_read_pairs():
    assert is_read_pairs("a.allValidPairs") and is_read_pairs("a.pairs.gz") and is_read_pairs("A.ALLVALIDPAIRS.GZ")
    assert not is_read_pairs("a.mcool") and not is_read_pairs("a.pairs.bz2") and not is_read_pairs(3)


# ── a genome with read pairs ───────────────────────────────────────────────

@pytest.fixture
def genome(rows, pairs_file):
    c = gb.Genome("toy")
    c["cre"] = rows
    i, j = np.array(PAIRS).T
    c["loops"] = gb.Pairs(rows, i, j)
    c.add("hichip", pairs_file)
    return c


def test_a_read_pairs_path_is_a_contacts_block(genome, tmp_path):
    assert genome.blocks["hichip"] == "handle"
    assert "handle     contacts (read pairs), t.allValidPairs" in repr(genome)
    with pytest.raises(TypeError, match="'hichip' is a contacts handle: it has no rows"):
        len(genome["hichip"])


def test_measure_on_a_pairs_block_and_on_a_relation(genome):
    with pytest.warns(UserWarning, match=r"1 rows of 'loops' have an end on chromosomes no read of .*t\.allValidPairs "
                                         r"lies on \(chrX\): they get 0"):
        values = genome.measure("loops", "hichip", flank=100, name="reads")
    assert genome.loops.to_pandas()["reads"].tolist() == values.tolist() == [3, 1, 1, 0, 1, 1, 0]
    row = genome.measured.iloc[0]
    assert (row.on, row.kind, row.flank, row.min_distance) == ("loops", "contacts (read pairs)", 100, 1000)
    assert row.says == "read pairs of hichip between the two ends of each pair, flank 100, cis pairs under 1,000 bases " \
                       "left out, raw"
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        genome.measure("loops", "hichip", flank=0, min_distance=0, name="inside", verbose=False)
    assert genome.loops.to_pandas()["inside"].tolist() == [2, 0, 0, 1, 1, 1, 0]
    genome.relate("cre", "cre", by="loops")
    with pytest.raises(ValueError, match="'loops' has a column 'reads'.* A name means one thing per pairs block"):
        genome.measure(("cre", "cre", "loops"), "hichip", flank=100, verbose=False, name="reads", overwrite=True)
    genome.measure(("cre", "cre", "loops"), "hichip", flank=100, verbose=False, name="between")
    e = genome.edges("cre", "cre", "loops")
    got = dict(zip(zip(e["cre"], e["cre_2"]), e["between"]))
    assert got == dict(zip(PAIRS, [3.0, 1, 1, 0, 1, 1, 0]))
    assert e["reads"].tolist() == e["between"].tolist()       # one pair per pair of rows: the sum of the pairs


def test_rows_in_no_pair_on_a_chromosome_without_reads_give_no_warning(rows, pairs_file):
    """chrX holds a row, no read, and no pair once (5, 7) is left out: nothing is measured there."""
    c = gb.Genome("toy")
    c["cre"] = rows
    i, j = np.array(PAIRS[:-1]).T
    c["loops"] = gb.Pairs(rows, i, j)
    c.add("H3K27ac HiChIP read pairs", pairs_file)
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        c.measure("loops", "H3K27ac HiChIP read pairs", flank=100, name="n")
    assert c.loops.to_pandas()["n"].tolist() == [3, 1, 1, 0, 1, 1]
    lines = [line for line in repr(c).splitlines()[1:] if not line.startswith("    ")]   # blocks, not their columns
    assert len({line.index(word) for line, word in zip(lines, ("loci", "pairs", "handle"))}) == 1   # one column


def test_measure_on_a_relation_of_two_blocks(tmp_path):
    c = gb.Genome("two")
    c["a"] = gb.Loci.from_records([("chr1", 1000, 3000), ("chr1", 10000, 10100)])
    c["b"] = gb.Loci.from_records([("chr1", 1000, 3000), ("chr1", 30000, 30100)])
    c["links"] = gb.Pairs.from_frame({"chrom1": ["chr1"] * 3, "start1": [1000, 10000, 1000], "end1": [2000, 10100, 2000],
                                      "chrom2": ["chr1"] * 3, "start2": [2000, 30000, 30000],
                                      "end2": [3000, 30100, 30100]})
    c["hichip"] = _write(tmp_path / "t.allValidPairs.gz", [("chr1", 1001, "chr1", 2501), ("chr1", 30050, "chr1", 10050),
                                                           ("chr1", 10050, "chr1", 30050), ("chr1", 1500, "chr1", 30001)],
                         "HiC-Pro")
    c.measure(("a", "b", "links"), "hichip", flank=0, name="reads")
    e = c.edges("a", "b", "links")
    assert dict(zip(zip(e["a"], e["b"]), e["reads"])) == {(0, 0): 1, (1, 1): 2, (0, 1): 1}


def test_measure_names_the_options_of_each_kind_of_file(genome, tmp_path):
    with pytest.raises(TypeError, match=r"read pairs need flank=, since an end of a read pair belongs to the row that "
                                        r"holds it, else to the nearest row within flank bases, else to no row; "
                                        r"flank=0 counts inside the rows only"):
        genome.measure("loops", "hichip")
    with pytest.raises(TypeError, match=r"resolution=, share= are options of a contact matrix; 'hichip' is a contacts "
                                        r"handle on read pairs \(its options are flank= and min_distance=\)"):
        genome.measure("loops", "hichip", flank=0, resolution=5000, share=True)
    with pytest.raises(TypeError, match="balance= is an option of a contact matrix"):
        genome.measure("loops", "hichip", flank=0, balance=True)
    with pytest.raises(TypeError, match="stat= is an option of a signal handle; 'hichip' is a contacts handle on read"):
        genome.measure("loops", "hichip", flank=0, stat="mean")
    write_cool(tmp_path / "m.cool", {"chr1": 300_000, "chr2": 60_000, "chrX": 1000}, 5000, [0], [1], [4])
    genome["hic"] = str(tmp_path / "m.cool")
    assert "handle     contacts (matrix), m.cool" in repr(genome)
    with pytest.raises(TypeError, match=r"flank=, min_distance= are options of read pairs; 'hic' is a contacts handle "
                                        r"on a contact matrix \(its options are resolution=, balance= and share=\)"):
        genome.measure("loops", "hic", flank=100, min_distance=0)

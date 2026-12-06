"""Genome: codes, natural rank, sizes, naming-style verdicts (reference/01-intervals.md, ## Genome)."""
import contextlib
import gc
import gzip
import os
import shutil
import warnings
from types import SimpleNamespace

import numpy as np
import pytest

from genomeblocks import Genome, Locus


def _held(path):
    """True when this process holds ``path`` open (a file descriptor) or mapped (mmap)."""
    real = os.path.realpath(path)
    for fd in os.listdir("/proc/self/fd"):
        try:
            if os.readlink(f"/proc/self/fd/{fd}") == real:
                return True
        except OSError:
            pass
    with open("/proc/self/maps") as f:
        return any(line.rstrip("\n").endswith(real) for line in f)


@contextlib.contextmanager
def _no_warnings():
    """Fail on any warning raised inside the block, an unclosed file found by the collector included."""
    gc.collect()
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        yield
        gc.collect()
    assert [f"{w.category.__name__}: {w.message}" for w in caught] == []


needs_proc = pytest.mark.skipif(not os.path.isdir("/proc/self/fd"), reason="reads /proc/self")


def _codes_consistent(g):
    """Class invariant: codes run 0..len-1 and names[code[n]] == n."""
    assert sorted(g.code.values()) == list(range(len(g)))
    assert all(g.names[g.code[n]] == n for n in g.names)


# ── __init__ ────────────────────────────────────────────────────────────────

def test_init_codes_names_in_order_and_ignores_duplicates():
    g = Genome(["chr2", "chr1", "chr2", "chrX"], name="hg38")
    assert g.names == ["chr2", "chr1", "chrX"]
    assert g.code == {"chr2": 0, "chr1": 1, "chrX": 2}
    assert len(g) == 3 and g.name == "hg38"
    _codes_consistent(g)


def test_init_appends_unseen_size_keys_after_names_in_dict_order():
    g = Genome(["chr2"], sizes={"chr3": 5, "chr1": 9, "chr2": 4})
    assert g.names == ["chr2", "chr3", "chr1"]
    assert g.sizes == {"chr3": 5, "chr1": 9, "chr2": 4}
    _codes_consistent(g)


def test_init_copies_the_sizes_dict():
    given = {"chr1": 100}
    g = Genome(sizes=given)
    given["chr1"] = 1
    given["chr2"] = 7
    assert g.sizes == {"chr1": 100} and g.names == ["chr1"]


def test_init_stores_size_values_as_given():
    g = Genome(sizes={"chr1": 1.5})
    assert g.size("chr1") == 1.5 and isinstance(g.size("chr1"), float)


def test_empty_genome():
    g = Genome()
    assert len(g) == 0 and g.names == [] and g.sizes == {} and g.name is None


def test_name_is_settable():
    g = Genome(["chr1"], name="hg19")
    g.name = "hg38"
    assert g.name == "hg38"


# ── rank: natural order, independent of insertion order ─────────────────────

def test_rank_is_natural_order_whatever_the_insertion_order():
    natural = ["chr1", "chr2", "chr10", "chr22", "chrX", "chrY"]
    shuffled = ["chrX", "chr10", "chrY", "chr2", "chr22", "chr1"]
    g = Genome(shuffled)
    rank = g.rank
    assert rank.dtype == np.int64
    assert rank.tolist() == [natural.index(n) for n in shuffled]
    by_rank = [g.names[c] for c in np.argsort(rank)]
    assert by_rank == natural                                   # lexicographic would put chr10 before chr2
    assert Genome(natural).rank.tolist() == list(range(6))


def test_rank_is_rebuilt_when_names_are_added():
    g = Genome(["chr1", "chr10"])
    assert g.rank.tolist() == [0, 1]
    g.encode(["chr2"])                                          # chr2 sorts between chr1 and chr10
    assert g.rank.tolist() == [0, 2, 1]
    g.set_sizes({"chr3": 5})
    assert g.rank.tolist() == [0, 3, 1, 2]


def test_rank_and_sizes_are_read_only_properties():
    g = Genome(["chr1"], sizes={"chr1": 10})
    with pytest.raises(AttributeError):
        g.rank = np.array([0])
    with pytest.raises(AttributeError):
        g.sizes = {}


def test_rank_array_is_read_only():
    g = Genome(["chr2", "chr1"])
    with pytest.raises(ValueError):
        g.rank[0] = 5                                           # README: every array a genomeblocks object holds
    assert g.rank.tolist() == [1, 0]


# ── sizes / size ────────────────────────────────────────────────────────────

def test_sizes_returns_a_copy():
    g = Genome(sizes={"chr1": 100, "chr2": 50})
    s = g.sizes
    s["chr1"] = 1
    s["chr3"] = 3
    del s["chr2"]
    assert g.sizes == {"chr1": 100, "chr2": 50}
    assert g.sizes is not g.sizes
    assert "chr3" not in g


def test_size_known_unknown_and_pure():
    g = Genome(["chr1", "chr2"], sizes={"chr1": 100})
    assert g.size("chr1") == 100
    assert g.size("chr2") is None                               # coded, no size
    assert g.size("chrZ") is None                               # not coded: no raise
    assert "chrZ" not in g and len(g) == 2


# ── from_sizes ──────────────────────────────────────────────────────────────

def test_from_sizes_path_fixture(sizes_path):
    g = Genome.from_sizes(sizes_path, name="tiny")
    assert g.names == ["chr1", "chr2"]
    assert g.sizes == {"chr1": 20_000, "chr2": 8_000}
    assert g.name == "tiny"
    assert all(type(v) is int for v in g.sizes.values())


def test_from_sizes_path_skips_blank_and_comment_lines_and_keeps_file_order(tmp_path):
    p = tmp_path / "x.chrom.sizes"
    p.write_text("# assembly x\n\nchr10\t300\n\n#chr9\t9\nchr2\t200\nchr1\t100\n")
    g = Genome.from_sizes(str(p))
    assert g.names == ["chr10", "chr2", "chr1"]
    assert g.sizes == {"chr10": 300, "chr2": 200, "chr1": 100}
    assert "chr9" not in g


def test_from_sizes_dict_casts_values_to_int_and_keeps_order():
    g = Genome.from_sizes({"chr2": 200.0, "chr1": np.int64(100)})
    assert g.names == ["chr2", "chr1"]
    assert g.sizes == {"chr2": 200, "chr1": 100}
    assert all(type(v) is int for v in g.sizes.values())


def test_from_sizes_series_genome_and_chromsizes_object():
    import pandas as pd
    want = {"chr2": 200, "chr1": 100}
    from_series = Genome.from_sizes(pd.Series(want))
    assert from_series.names == ["chr2", "chr1"] and from_series.sizes == want
    assert all(type(v) is int for v in from_series.sizes.values())

    src = Genome(sizes=want)
    from_genome = Genome.from_sizes(src)
    assert from_genome is not src and from_genome.names == ["chr2", "chr1"] and from_genome.sizes == want

    from_obj = Genome.from_sizes(SimpleNamespace(chromsizes=want))
    assert from_obj.names == ["chr2", "chr1"] and from_obj.sizes == want


def test_from_sizes_cooler(tmp_path):
    cooler = pytest.importorskip("cooler")                 # not a requirement: contact files are read with h5py
    import pandas as pd
    bins = pd.DataFrame({"chrom": ["chr2", "chr2", "chr1"], "start": [0, 500, 0], "end": [500, 1000, 300]})
    pixels = pd.DataFrame({"bin1_id": [0], "bin2_id": [1], "count": [1]})
    path = str(tmp_path / "t.cool")
    cooler.create_cooler(path, bins, pixels)
    c = cooler.Cooler(path)
    g = Genome.from_sizes(c)
    assert g.sizes == {k: int(v) for k, v in c.chromsizes.items()} == {"chr2": 1000, "chr1": 300}
    assert g.names == list(c.chromnames)


def test_from_sizes_errors(tmp_path):
    with pytest.raises(TypeError):
        Genome.from_sizes(42)
    with pytest.raises(OSError):
        Genome.from_sizes(str(tmp_path / "missing.chrom.sizes"))


# ── from_fasta ──────────────────────────────────────────────────────────────

def test_from_fasta_path(fasta_path, tmp_path):
    fa = tmp_path / "genome.fa"
    shutil.copy(fasta_path, fa)
    g = Genome.from_fasta(str(fa), name="toy")
    assert g.names == ["chr1", "chr2"]
    assert g.sizes == {"chr1": 20_000, "chr2": 8_000}
    assert g.name == "toy"
    assert (tmp_path / "genome.fa.fai").exists()                # built next to the FASTA


def test_from_fasta_gz_path(fasta_path, tmp_path):
    gz = tmp_path / "genome.fa.gz"
    with open(fasta_path, "rb") as src, gzip.open(gz, "wb") as dst:
        dst.write(src.read())
    g = Genome.from_fasta(str(gz))
    assert g.names == ["chr1", "chr2"]
    assert g.sizes == {"chr1": 20_000, "chr2": 8_000}


def test_from_fasta_dict_keeps_dict_order():
    g = Genome.from_fasta({"chrB": "ACGTA", "chrA": "AC"})
    assert g.names == ["chrB", "chrA"]
    assert g.sizes == {"chrB": 5, "chrA": 2}


def test_from_fasta_rebuilds_an_index_older_than_the_fasta(tmp_path):
    fa = tmp_path / "g.fa"
    fa.write_text(">chr1\n" + "A" * 60 + "\n" + "C" * 40 + "\n")
    assert Genome.from_fasta(str(fa)).sizes == {"chr1": 100}
    fai = tmp_path / "g.fa.fai"
    assert fai.exists()
    new = tmp_path / "g.new.fa"
    new.write_text(">chr1\n" + "A" * 60 + "\n" + "G" * 60 + "\n" + "T" * 30 + "\n>chr9\nACGTACGTAC\n")
    os.replace(new, fa)
    t = os.stat(fai).st_mtime + 10
    os.utime(fa, (t, t))
    g = Genome.from_fasta(str(fa))
    assert g.names == ["chr1", "chr9"]
    assert g.sizes == {"chr1": 150, "chr9": 10}


@needs_proc
def test_from_fasta_closes_a_source_it_opens_from_a_path(fasta_path, tmp_path):
    fa = tmp_path / "genome.fa"
    shutil.copy(fasta_path, fa)
    for _ in range(2):                                          # builds the .fai, then reads it
        with _no_warnings():
            g = Genome.from_fasta(str(fa))
            assert not _held(fa)
        assert g.sizes == {"chr1": 20_000, "chr2": 8_000}


def test_from_fasta_leaves_a_passed_source_open(fasta_path, tmp_path):
    from genomeblocks.backends.fasta import IndexedSource
    fa = tmp_path / "genome.fa"
    shutil.copy(fasta_path, fa)
    src = IndexedSource(str(fa))
    try:
        g = Genome.from_fasta(src)
        assert g.names == ["chr1", "chr2"] and g.sizes == {"chr1": 20_000, "chr2": 8_000}
        assert src.fetch("chr1", 1000, 1012) == "ACGT" * 3
    finally:
        src.close()


def test_from_fasta_rejects_other_inputs():
    with pytest.raises(TypeError):
        Genome.from_fasta(42)


# ── set_sizes ───────────────────────────────────────────────────────────────

def test_set_sizes_adds_overwrites_casts_and_returns_self():
    g = Genome(["chr1", "chr2"], sizes={"chr1": 10})
    out = g.set_sizes({"chr2": 20.0, "chr10": np.int64(30), "chr1": 11})
    assert out is g
    assert g.code == {"chr1": 0, "chr2": 1, "chr10": 2}       # existing codes unchanged, new one appended
    assert g.sizes == {"chr1": 11, "chr2": 20, "chr10": 30}
    assert all(type(v) is int for v in g.sizes.values())
    _codes_consistent(g)


def test_set_sizes_from_path(sizes_path):
    g = Genome(["chr2", "chr3"])
    g.set_sizes(sizes_path)
    assert g.code == {"chr2": 0, "chr3": 1, "chr1": 2}
    assert g.sizes == {"chr2": 8_000, "chr1": 20_000}
    assert g.size("chr3") is None


def test_set_sizes_rejects_unreadable_input():
    g = Genome(["chr1"])
    with pytest.raises(TypeError):
        g.set_sizes(42)


# ── encode / decode ─────────────────────────────────────────────────────────

def test_encode_appends_unseen_names_in_first_appearance_order():
    g = Genome(["chr1"])
    codes = g.encode(np.array(["chrB", "chr1", "chrA", "chrB", "chrA"]))
    assert codes.dtype == np.int32
    assert codes.tolist() == [1, 0, 2, 1, 2]
    assert g.names == ["chr1", "chrB", "chrA"]
    _codes_consistent(g)


def test_encode_known_names_adds_nothing_and_returns_a_new_writable_array():
    g = Genome(["chr1", "chr2"])
    codes = g.encode(["chr2", "chr2", "chr1"])
    assert codes.tolist() == [1, 1, 0] and len(g) == 2
    codes[0] = 7                                                # the caller's array
    assert g.encode(["chr2"]).tolist() == [1]


def test_encode_str_converts_values():
    g = Genome(["1"])
    codes = g.encode([1, "1", 2])
    assert codes.tolist() == [0, 0, 1]
    assert g.names == ["1", "2"]


def test_encode_empty():
    g = Genome(["chr1"])
    out = g.encode([])
    assert out.dtype == np.int32 and out.shape == (0,)
    assert len(g) == 1


@pytest.mark.parametrize("bad", [None, float("nan")])
def test_encode_rejects_missing_before_adding_any_name(bad):
    g = Genome(["chr1"])
    with pytest.raises(ValueError):
        g.encode(np.array(["chrNew", bad, "chrOther"], dtype=object))
    assert g.names == ["chr1"] and "chrNew" not in g


def test_encode_decode_round_trip():
    g = Genome()
    values = ["chr2", "chr10", "chr2", "chrX", "chr1", "chr10"]
    codes = g.encode(values)
    back = g.decode(codes)
    assert back.dtype == object and back.tolist() == values


def test_decode_keeps_shape_and_is_pure():
    g = Genome(["chr1", "chr2", "chr3"])
    out = g.decode(np.array([[0, 2], [1, 0]]))
    assert out.dtype == object and out.shape == (2, 2)
    assert out.tolist() == [["chr1", "chr3"], ["chr2", "chr1"]]
    assert len(g) == 3


def test_decode_negative_wraps_and_out_of_range_raises():
    g = Genome(["chr1", "chr2", "chr3"])
    assert g.decode([-1]).tolist() == ["chr3"]
    with pytest.raises(IndexError):
        g.decode([3])


# ── match_names ─────────────────────────────────────────────────────────────

def test_match_names_same_style():
    g = Genome(["chr1", "chr2", "chrX", "chrM"])
    assert g.match_names(["chr1", "chrX", "chrM"]) == ("same", {})
    # names with no counterpart at all may remain under "same"
    assert g.match_names(["chr1", "chrUn_KI270302v1", "chr7"]) == ("same", {})
    assert g.match_names(["chr2", "GL000220.1"]) == ("same", {})


def test_match_names_rename_ensembl_against_ucsc_in_input_order():
    g = Genome(["chr1", "chr2", "chrX", "chrM"])
    verdict, mapping = g.match_names(["MT", "chr2", "1", "chrUn_x", "X"])
    assert verdict == "rename"
    assert list(mapping.items()) == [("MT", "chrM"), ("1", "chr1"), ("X", "chrX")]


def test_match_names_rename_ucsc_against_ensembl():
    g = Genome(["1", "2", "X", "MT"])
    verdict, mapping = g.match_names(["chrM", "chr1", "chrX", "chrUn_KI270302v1"])
    assert verdict == "rename"
    assert list(mapping.items()) == [("chrM", "MT"), ("chr1", "1"), ("chrX", "X")]


def test_match_names_str_converts_and_is_pure():
    g = Genome(["chr1", "chr2"])
    assert g.match_names([1, 2]) == ("rename", {"1": "chr1", "2": "chr2"})
    assert g.names == ["chr1", "chr2"]


def test_match_names_empty_inputs():
    assert Genome(["chr1"]).match_names([]) == ("same", {})
    g = Genome()
    assert g.match_names(["1", "chr2", "MT"]) == ("same", {})
    assert len(g) == 0


@pytest.mark.parametrize("bad", [None, float("nan")])
def test_match_names_rejects_missing(bad):
    with pytest.raises(ValueError):
        Genome(["chr1"]).match_names(["1", bad])


# ── is_primary ──────────────────────────────────────────────────────────────

PRIMARY = ["chr1", "chr22", "1", "22", "X", "Y", "M", "MT", "chrX", "chrY", "chrM", "chrMT"]
NOT_PRIMARY = ["chr1_KI270706v1_random", "chrUn_KI270302v1", "GL000220.1", "KI270728.1", "chrEBV",
               "chr1a", "chr", "", "HLA-A*01:01:01:01"]


def test_is_primary_rule():
    names = PRIMARY + NOT_PRIMARY
    out = Genome().is_primary(names)
    assert out.dtype == np.bool_ and out.shape == (len(names),)
    assert out.tolist() == [True] * len(PRIMARY) + [False] * len(NOT_PRIMARY)


def test_is_primary_independent_of_the_genome_and_str_converts():
    names = ["chr2", "chrUn_x", "2", 7]
    a = Genome().is_primary(names)
    b = Genome(["chrUn_x"], sizes={"chr2": 5}).is_primary(names)
    assert a.tolist() == b.tolist() == [True, False, True, True]


def test_is_primary_per_row_mask_idiom():
    g = Genome(["chr1", "chr1_KI270706v1_random", "chrX"])
    codes = np.array([2, 1, 0, 1])
    assert g.is_primary(g.names)[codes].tolist() == [True, False, True, False]
    assert g.is_primary([]).shape == (0,)


@pytest.mark.parametrize("bad", [None, float("nan")])
def test_is_primary_rejects_missing(bad):
    with pytest.raises(ValueError):
        Genome().is_primary(["chr1", bad])


# ── Naming check (FASTA reads are the place it reaches a Locus) ─────────────

def test_naming_check_style_mismatch_raises_naming_the_fix(fasta_path):
    with pytest.raises(ValueError, match="rename_chroms"):
        Locus("1", 0, 10).sequence(fasta_path)
    with pytest.raises(ValueError, match="rename_chroms"):
        Locus("MT", 0, 2).sequence({"chrM": "ACGT", "chr1": "AAAA"})


def test_naming_check_same_style_missing_chromosome_is_a_key_error(fasta_path):
    with _no_warnings():                                        # no rule-2 UserWarning, no unclosed file
        with pytest.raises(KeyError):
            Locus("chr3", 0, 10).sequence(fasta_path)


# ── Container protocol ──────────────────────────────────────────────────────

def test_getitem_contains_len():
    g = Genome(["chr2", "chr1"])
    assert g["chr2"] == 0 and g["chr1"] == 1
    assert "chr1" in g and "chr3" not in g
    assert len(g) == 2
    with pytest.raises(KeyError):
        g["chr3"]
    assert "chr3" not in g and len(g) == 2                      # lookup does not add


def test_from_bigwig_reads_the_header_sizes_and_joins_several_files(bw_path, bw2_path, tmp_path):
    import pybigtools
    import genomeblocks as gb
    assert Genome.from_bigwig(bw_path, name="toy").sizes == {"chr1": 20_000}      # signal.bw holds chr1 only
    c = gb.Cell("t")
    c.add("signal", [bw_path, bw2_path])
    g = Genome.from_bigwig(c.data("signal"))                      # a signal handle of a cell
    assert g.sizes == {"chr1": 20_000, "chr2": 8_000}
    assert len(gb.Loci.tile_genome(g, 5_000)) == 4 + 2
    reader = pybigtools.open(bw_path, "r")
    assert Genome.from_bigwig(reader).sizes == {"chr1": 20_000}  # an open reader stays open
    reader.close()
    other = tmp_path / "other.bw"
    pybigtools.open(str(other), "w").write({"chr1": 30_000}, [("chr1", 0, 10, 1.0)])
    with pytest.raises(ValueError, match="chr1 is 30,000 bp here and 20,000 bp in an earlier file"):
        Genome.from_bigwig([bw_path, str(other)])

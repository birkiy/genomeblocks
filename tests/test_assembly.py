"""Assembly: codes, natural rank, sizes, naming-style verdicts (reference/01-intervals.md, ## Assembly)."""
import contextlib
import gc
import gzip
import os
import shutil
import warnings
from types import SimpleNamespace

import numpy as np
import pytest

from genomeblocks import Assembly, Locus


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


def _codes_consistent(a):
    """Class invariant: codes run 0..len-1 and names[code[n]] == n."""
    assert sorted(a.code.values()) == list(range(len(a)))
    assert all(a.names[a.code[n]] == n for n in a.names)


# ── __init__ ────────────────────────────────────────────────────────────────

def test_init_codes_names_in_order_and_ignores_duplicates():
    a = Assembly(["chr2", "chr1", "chr2", "chrX"], name="hg38")
    assert a.names == ["chr2", "chr1", "chrX"]
    assert a.code == {"chr2": 0, "chr1": 1, "chrX": 2}
    assert len(a) == 3 and a.name == "hg38"
    _codes_consistent(a)


def test_init_appends_unseen_size_keys_after_names_in_dict_order():
    a = Assembly(["chr2"], sizes={"chr3": 5, "chr1": 9, "chr2": 4})
    assert a.names == ["chr2", "chr3", "chr1"]
    assert a.sizes == {"chr3": 5, "chr1": 9, "chr2": 4}
    _codes_consistent(a)


def test_init_copies_the_sizes_dict():
    given = {"chr1": 100}
    a = Assembly(sizes=given)
    given["chr1"] = 1
    given["chr2"] = 7
    assert a.sizes == {"chr1": 100} and a.names == ["chr1"]


def test_init_stores_size_values_as_given():
    a = Assembly(sizes={"chr1": 1.5})
    assert a.size("chr1") == 1.5 and isinstance(a.size("chr1"), float)


def test_empty_assembly():
    a = Assembly()
    assert len(a) == 0 and a.names == [] and a.sizes == {} and a.name is None


def test_name_is_settable():
    a = Assembly(["chr1"], name="hg19")
    a.name = "hg38"
    assert a.name == "hg38"


# ── rank: natural order, independent of insertion order ─────────────────────

def test_rank_is_natural_order_whatever_the_insertion_order():
    natural = ["chr1", "chr2", "chr10", "chr22", "chrX", "chrY"]
    shuffled = ["chrX", "chr10", "chrY", "chr2", "chr22", "chr1"]
    a = Assembly(shuffled)
    rank = a.rank
    assert rank.dtype == np.int64
    assert rank.tolist() == [natural.index(n) for n in shuffled]
    by_rank = [a.names[c] for c in np.argsort(rank)]
    assert by_rank == natural                                   # lexicographic would put chr10 before chr2
    assert Assembly(natural).rank.tolist() == list(range(6))


def test_rank_is_rebuilt_when_names_are_added():
    a = Assembly(["chr1", "chr10"])
    assert a.rank.tolist() == [0, 1]
    a.encode(["chr2"])                                          # chr2 sorts between chr1 and chr10
    assert a.rank.tolist() == [0, 2, 1]
    a.set_sizes({"chr3": 5})
    assert a.rank.tolist() == [0, 3, 1, 2]


def test_rank_and_sizes_are_read_only_properties():
    a = Assembly(["chr1"], sizes={"chr1": 10})
    with pytest.raises(AttributeError):
        a.rank = np.array([0])
    with pytest.raises(AttributeError):
        a.sizes = {}


def test_rank_array_is_read_only():
    a = Assembly(["chr2", "chr1"])
    with pytest.raises(ValueError):
        a.rank[0] = 5                                           # README: every array a genomeblocks object holds
    assert a.rank.tolist() == [1, 0]


# ── sizes / size ────────────────────────────────────────────────────────────

def test_sizes_returns_a_copy():
    a = Assembly(sizes={"chr1": 100, "chr2": 50})
    s = a.sizes
    s["chr1"] = 1
    s["chr3"] = 3
    del s["chr2"]
    assert a.sizes == {"chr1": 100, "chr2": 50}
    assert a.sizes is not a.sizes
    assert "chr3" not in a


def test_size_known_unknown_and_pure():
    a = Assembly(["chr1", "chr2"], sizes={"chr1": 100})
    assert a.size("chr1") == 100
    assert a.size("chr2") is None                               # coded, no size
    assert a.size("chrZ") is None                               # not coded: no raise
    assert "chrZ" not in a and len(a) == 2


# ── from_sizes ──────────────────────────────────────────────────────────────

def test_from_sizes_path_fixture(sizes_path):
    a = Assembly.from_sizes(sizes_path, name="tiny")
    assert a.names == ["chr1", "chr2"]
    assert a.sizes == {"chr1": 20_000, "chr2": 8_000}
    assert a.name == "tiny"
    assert all(type(v) is int for v in a.sizes.values())


def test_from_sizes_path_skips_blank_and_comment_lines_and_keeps_file_order(tmp_path):
    p = tmp_path / "x.chrom.sizes"
    p.write_text("# assembly x\n\nchr10\t300\n\n#chr9\t9\nchr2\t200\nchr1\t100\n")
    a = Assembly.from_sizes(str(p))
    assert a.names == ["chr10", "chr2", "chr1"]
    assert a.sizes == {"chr10": 300, "chr2": 200, "chr1": 100}
    assert "chr9" not in a


def test_from_sizes_dict_casts_values_to_int_and_keeps_order():
    a = Assembly.from_sizes({"chr2": 200.0, "chr1": np.int64(100)})
    assert a.names == ["chr2", "chr1"]
    assert a.sizes == {"chr2": 200, "chr1": 100}
    assert all(type(v) is int for v in a.sizes.values())


def test_from_sizes_series_assembly_and_chromsizes_object():
    import pandas as pd
    want = {"chr2": 200, "chr1": 100}
    from_series = Assembly.from_sizes(pd.Series(want))
    assert from_series.names == ["chr2", "chr1"] and from_series.sizes == want
    assert all(type(v) is int for v in from_series.sizes.values())

    src = Assembly(sizes=want)
    from_assembly = Assembly.from_sizes(src)
    assert from_assembly is not src and from_assembly.names == ["chr2", "chr1"] and from_assembly.sizes == want

    from_obj = Assembly.from_sizes(SimpleNamespace(chromsizes=want))
    assert from_obj.names == ["chr2", "chr1"] and from_obj.sizes == want


def test_from_sizes_cooler(tmp_path):
    cooler = pytest.importorskip("cooler")                 # not a requirement: contact files are read with h5py
    import pandas as pd
    bins = pd.DataFrame({"chrom": ["chr2", "chr2", "chr1"], "start": [0, 500, 0], "end": [500, 1000, 300]})
    pixels = pd.DataFrame({"bin1_id": [0], "bin2_id": [1], "count": [1]})
    path = str(tmp_path / "t.cool")
    cooler.create_cooler(path, bins, pixels)
    c = cooler.Cooler(path)
    a = Assembly.from_sizes(c)
    assert a.sizes == {k: int(v) for k, v in c.chromsizes.items()} == {"chr2": 1000, "chr1": 300}
    assert a.names == list(c.chromnames)


def test_from_sizes_errors(tmp_path):
    with pytest.raises(TypeError):
        Assembly.from_sizes(42)
    with pytest.raises(OSError):
        Assembly.from_sizes(str(tmp_path / "missing.chrom.sizes"))


# ── from_fasta ──────────────────────────────────────────────────────────────

def test_from_fasta_path(fasta_path, tmp_path):
    fa = tmp_path / "genome.fa"
    shutil.copy(fasta_path, fa)
    a = Assembly.from_fasta(str(fa), name="toy")
    assert a.names == ["chr1", "chr2"]
    assert a.sizes == {"chr1": 20_000, "chr2": 8_000}
    assert a.name == "toy"
    assert (tmp_path / "genome.fa.fai").exists()                # built next to the FASTA


def test_from_fasta_gz_path(fasta_path, tmp_path):
    gz = tmp_path / "genome.fa.gz"
    with open(fasta_path, "rb") as src, gzip.open(gz, "wb") as dst:
        dst.write(src.read())
    a = Assembly.from_fasta(str(gz))
    assert a.names == ["chr1", "chr2"]
    assert a.sizes == {"chr1": 20_000, "chr2": 8_000}


def test_from_fasta_dict_keeps_dict_order():
    a = Assembly.from_fasta({"chrB": "ACGTA", "chrA": "AC"})
    assert a.names == ["chrB", "chrA"]
    assert a.sizes == {"chrB": 5, "chrA": 2}


def test_from_fasta_rebuilds_an_index_older_than_the_fasta(tmp_path):
    fa = tmp_path / "g.fa"
    fa.write_text(">chr1\n" + "A" * 60 + "\n" + "C" * 40 + "\n")
    assert Assembly.from_fasta(str(fa)).sizes == {"chr1": 100}
    fai = tmp_path / "g.fa.fai"
    assert fai.exists()
    new = tmp_path / "g.new.fa"
    new.write_text(">chr1\n" + "A" * 60 + "\n" + "G" * 60 + "\n" + "T" * 30 + "\n>chr9\nACGTACGTAC\n")
    os.replace(new, fa)
    t = os.stat(fai).st_mtime + 10
    os.utime(fa, (t, t))
    a = Assembly.from_fasta(str(fa))
    assert a.names == ["chr1", "chr9"]
    assert a.sizes == {"chr1": 150, "chr9": 10}


@needs_proc
def test_from_fasta_closes_a_source_it_opens_from_a_path(fasta_path, tmp_path):
    fa = tmp_path / "genome.fa"
    shutil.copy(fasta_path, fa)
    for _ in range(2):                                          # builds the .fai, then reads it
        with _no_warnings():
            a = Assembly.from_fasta(str(fa))
            assert not _held(fa)
        assert a.sizes == {"chr1": 20_000, "chr2": 8_000}


def test_from_fasta_leaves_a_passed_source_open(fasta_path, tmp_path):
    from genomeblocks.backends.fasta import IndexedSource
    fa = tmp_path / "genome.fa"
    shutil.copy(fasta_path, fa)
    src = IndexedSource(str(fa))
    try:
        a = Assembly.from_fasta(src)
        assert a.names == ["chr1", "chr2"] and a.sizes == {"chr1": 20_000, "chr2": 8_000}
        assert src.fetch("chr1", 1000, 1012) == "ACGT" * 3
    finally:
        src.close()


def test_from_fasta_rejects_other_inputs():
    with pytest.raises(TypeError):
        Assembly.from_fasta(42)


# ── set_sizes ───────────────────────────────────────────────────────────────

def test_set_sizes_adds_overwrites_casts_and_returns_self():
    a = Assembly(["chr1", "chr2"], sizes={"chr1": 10})
    out = a.set_sizes({"chr2": 20.0, "chr10": np.int64(30), "chr1": 11})
    assert out is a
    assert a.code == {"chr1": 0, "chr2": 1, "chr10": 2}       # existing codes unchanged, new one appended
    assert a.sizes == {"chr1": 11, "chr2": 20, "chr10": 30}
    assert all(type(v) is int for v in a.sizes.values())
    _codes_consistent(a)


def test_set_sizes_from_path(sizes_path):
    a = Assembly(["chr2", "chr3"])
    a.set_sizes(sizes_path)
    assert a.code == {"chr2": 0, "chr3": 1, "chr1": 2}
    assert a.sizes == {"chr2": 8_000, "chr1": 20_000}
    assert a.size("chr3") is None


def test_set_sizes_rejects_unreadable_input():
    a = Assembly(["chr1"])
    with pytest.raises(TypeError):
        a.set_sizes(42)


# ── encode / decode ─────────────────────────────────────────────────────────

def test_encode_appends_unseen_names_in_first_appearance_order():
    a = Assembly(["chr1"])
    codes = a.encode(np.array(["chrB", "chr1", "chrA", "chrB", "chrA"]))
    assert codes.dtype == np.int32
    assert codes.tolist() == [1, 0, 2, 1, 2]
    assert a.names == ["chr1", "chrB", "chrA"]
    _codes_consistent(a)


def test_encode_known_names_adds_nothing_and_returns_a_new_writable_array():
    a = Assembly(["chr1", "chr2"])
    codes = a.encode(["chr2", "chr2", "chr1"])
    assert codes.tolist() == [1, 1, 0] and len(a) == 2
    codes[0] = 7                                                # the caller's array
    assert a.encode(["chr2"]).tolist() == [1]


def test_encode_str_converts_values():
    a = Assembly(["1"])
    codes = a.encode([1, "1", 2])
    assert codes.tolist() == [0, 0, 1]
    assert a.names == ["1", "2"]


def test_encode_empty():
    a = Assembly(["chr1"])
    out = a.encode([])
    assert out.dtype == np.int32 and out.shape == (0,)
    assert len(a) == 1


@pytest.mark.parametrize("bad", [None, float("nan")])
def test_encode_rejects_missing_before_adding_any_name(bad):
    a = Assembly(["chr1"])
    with pytest.raises(ValueError):
        a.encode(np.array(["chrNew", bad, "chrOther"], dtype=object))
    assert a.names == ["chr1"] and "chrNew" not in a


def test_encode_numbers_names_held_in_arrow_and_rejects_a_missing_one():
    pl = pytest.importorskip("polars")
    pa = pytest.importorskip("pyarrow")
    a = Assembly(["chr1"])
    assert a.encode(pl.Series(["chr2", "chr1", "chr2", "chr10"])).tolist() == [1, 0, 1, 2]
    assert a.encode(pa.chunked_array([["chr10"], ["chrX", "chr10"]])).tolist() == [2, 3, 2]
    assert a.encode(pl.Series([], dtype=pl.String)).tolist() == [] and a.names == ["chr1", "chr2", "chr10", "chrX"]
    for missing in (pl.Series(["chrNew", None, "chrOther"]), pa.array(["chrNew", None, "chrOther"])):
        with pytest.raises(ValueError, match="1 of 3 chromosome names are missing"):
            a.encode(missing)
    assert "chrNew" not in a


def test_encode_decode_round_trip():
    a = Assembly()
    values = ["chr2", "chr10", "chr2", "chrX", "chr1", "chr10"]
    codes = a.encode(values)
    back = a.decode(codes)
    assert back.dtype == object and back.tolist() == values


def test_decode_keeps_shape_and_is_pure():
    a = Assembly(["chr1", "chr2", "chr3"])
    out = a.decode(np.array([[0, 2], [1, 0]]))
    assert out.dtype == object and out.shape == (2, 2)
    assert out.tolist() == [["chr1", "chr3"], ["chr2", "chr1"]]
    assert len(a) == 3


def test_decode_negative_wraps_and_out_of_range_raises():
    a = Assembly(["chr1", "chr2", "chr3"])
    assert a.decode([-1]).tolist() == ["chr3"]
    with pytest.raises(IndexError):
        a.decode([3])


# ── match_names ─────────────────────────────────────────────────────────────

def test_match_names_same_style():
    a = Assembly(["chr1", "chr2", "chrX", "chrM"])
    assert a.match_names(["chr1", "chrX", "chrM"]) == ("same", {})
    # names with no counterpart at all may remain under "same"
    assert a.match_names(["chr1", "chrUn_KI270302v1", "chr7"]) == ("same", {})
    assert a.match_names(["chr2", "GL000220.1"]) == ("same", {})


def test_match_names_rename_ensembl_against_ucsc_in_input_order():
    a = Assembly(["chr1", "chr2", "chrX", "chrM"])
    verdict, mapping = a.match_names(["MT", "chr2", "1", "chrUn_x", "X"])
    assert verdict == "rename"
    assert list(mapping.items()) == [("MT", "chrM"), ("1", "chr1"), ("X", "chrX")]


def test_match_names_rename_ucsc_against_ensembl():
    a = Assembly(["1", "2", "X", "MT"])
    verdict, mapping = a.match_names(["chrM", "chr1", "chrX", "chrUn_KI270302v1"])
    assert verdict == "rename"
    assert list(mapping.items()) == [("chrM", "MT"), ("chr1", "1"), ("chrX", "X")]


def test_match_names_str_converts_and_is_pure():
    a = Assembly(["chr1", "chr2"])
    assert a.match_names([1, 2]) == ("rename", {"1": "chr1", "2": "chr2"})
    assert a.names == ["chr1", "chr2"]


def test_match_names_empty_inputs():
    assert Assembly(["chr1"]).match_names([]) == ("same", {})
    a = Assembly()
    assert a.match_names(["1", "chr2", "MT"]) == ("same", {})
    assert len(a) == 0


@pytest.mark.parametrize("bad", [None, float("nan")])
def test_match_names_rejects_missing(bad):
    with pytest.raises(ValueError):
        Assembly(["chr1"]).match_names(["1", bad])


# ── is_primary ──────────────────────────────────────────────────────────────

PRIMARY = ["chr1", "chr22", "1", "22", "X", "Y", "M", "MT", "chrX", "chrY", "chrM", "chrMT"]
NOT_PRIMARY = ["chr1_KI270706v1_random", "chrUn_KI270302v1", "GL000220.1", "KI270728.1", "chrEBV",
               "chr1a", "chr", "", "HLA-A*01:01:01:01"]


def test_is_primary_rule():
    names = PRIMARY + NOT_PRIMARY
    out = Assembly().is_primary(names)
    assert out.dtype == np.bool_ and out.shape == (len(names),)
    assert out.tolist() == [True] * len(PRIMARY) + [False] * len(NOT_PRIMARY)


def test_is_primary_independent_of_the_assembly_and_str_converts():
    names = ["chr2", "chrUn_x", "2", 7]
    a = Assembly().is_primary(names)
    b = Assembly(["chrUn_x"], sizes={"chr2": 5}).is_primary(names)
    assert a.tolist() == b.tolist() == [True, False, True, True]


def test_is_primary_per_row_mask_idiom():
    a = Assembly(["chr1", "chr1_KI270706v1_random", "chrX"])
    codes = np.array([2, 1, 0, 1])
    assert a.is_primary(a.names)[codes].tolist() == [True, False, True, False]
    assert a.is_primary([]).shape == (0,)


@pytest.mark.parametrize("bad", [None, float("nan")])
def test_is_primary_rejects_missing(bad):
    with pytest.raises(ValueError):
        Assembly().is_primary(["chr1", bad])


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
    a = Assembly(["chr2", "chr1"])
    assert a["chr2"] == 0 and a["chr1"] == 1
    assert "chr1" in a and "chr3" not in a
    assert len(a) == 2
    with pytest.raises(KeyError):
        a["chr3"]
    assert "chr3" not in a and len(a) == 2                      # lookup does not add


def test_from_bigwig_reads_the_header_sizes_and_joins_several_files(bw_path, bw2_path, tmp_path):
    import pybigtools
    import genomeblocks as gb
    assert Assembly.from_bigwig(bw_path, name="toy").sizes == {"chr1": 20_000}    # signal.bw holds chr1 only
    a = Assembly.from_bigwig(gb.Signal.read([bw_path, bw2_path]).path)     # the files of a signal handle
    assert a.sizes == {"chr1": 20_000, "chr2": 8_000}
    assert len(gb.Loci.tile_genome(a, 5_000)) == 4 + 2
    reader = pybigtools.open(bw_path, "r")
    assert Assembly.from_bigwig(reader).sizes == {"chr1": 20_000}  # an open reader stays open
    reader.close()
    other = tmp_path / "other.bw"
    pybigtools.open(str(other), "w").write({"chr1": 30_000}, [("chr1", 0, 10, 1.0)])
    with pytest.raises(ValueError, match="chr1 is 30,000 bp here and 20,000 bp in an earlier file"):
        Assembly.from_bigwig([bw_path, str(other)])

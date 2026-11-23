"""Locus: one interval (reference/01-intervals.md, ## Locus)."""
import contextlib
import gc
import gzip
import os
import shutil
import warnings
from types import SimpleNamespace

import pytest

from genomeblocks import Locus


def _plain_fasta(path):
    """Independent FASTA reader: {name: sequence}."""
    seqs, name = {}, None
    with open(path) as f:
        for line in f:
            line = line.rstrip("\n")
            if line.startswith(">"):
                name = line[1:].split()[0]
                seqs[name] = []
            elif name is not None:
                seqs[name].append(line)
    return {k: "".join(v) for k, v in seqs.items()}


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


# ── fields and derived properties ───────────────────────────────────────────

def test_locus_basics():
    a, b = Locus("chr1", 100, 200, "+"), Locus("chr1", 150, 250)
    assert b.strand == "."
    assert a.uid == "chr1:100-200(+)" and b.uid == "chr1:150-250(.)"
    assert Locus.from_uid(a.uid) == a
    assert a.overlaps(b) and not a.overlaps(Locus("chr1", 200, 300))      # half-open
    assert a.length == 100 and a.center == 150
    assert a.distance_to(Locus("chr1", 300, 400)) == 200                  # centre to centre
    assert hash(a) == hash(Locus("chr1", 100, 200, "+")) and a != b
    assert a.copy() == a and a.copy() is not a


def test_center_floors_and_length_may_be_negative():
    assert Locus("chr1", 1, 4).center == 2
    assert Locus("chr1", 0, 0).length == 0
    inverted = Locus("chr1", 10, 5)                             # the constructor does not validate
    assert inverted.length == -5 and inverted.center == 7


def test_constructor_does_not_validate():
    x = Locus("chr1", -5, 10, "x")
    assert (x.chrom, x.start, x.end, x.strand) == ("chr1", -5, 10, "x")
    assert x.uid == "chr1:-5-10(x)"


def test_derived_properties_are_read_only():
    a = Locus("chr1", 1, 2)
    for attr in ("uid", "length", "center"):
        with pytest.raises(AttributeError):
            setattr(a, attr, 0)


def test_fields_are_settable_and_uid_follows():
    a = Locus("chr1", 100, 200, "+")
    a.chrom, a.start, a.end, a.strand = "chr2", 5, 9, "-"
    assert a.uid == "chr2:5-9(-)" and a.length == 4 and a.center == 7


# ── equality and hashing by uid ─────────────────────────────────────────────

def test_equality_is_by_uid_and_strand_counts():
    assert Locus("chr1", 1, 2, "+") == Locus("chr1", 1, 2, "+")
    assert Locus("chr1", 1, 2, "+") != Locus("chr1", 1, 2, "-")
    assert Locus("chr1", 1, 2) != Locus("chr1", 1, 2, "+")
    assert Locus("chr1", 1, 2) != Locus("chr2", 1, 2)
    s = {Locus("chr1", 1, 2, "+"), Locus("chr1", 1, 2, "+"), Locus("chr1", 1, 2, "-")}
    assert len(s) == 2


def test_hash_follows_mutation():
    a = Locus("chr1", 100, 200, "+")
    a.start = 150
    assert a == Locus("chr1", 150, 200, "+")
    assert hash(a) == hash(Locus("chr1", 150, 200, "+"))
    assert a in {Locus("chr1", 150, 200, "+")}


# ── ordering: natural chromosome, start, end, strand (. < + < -) ────────────

ORDERED = [
    Locus("chr1", 5, 10, "."),
    Locus("chr1", 5, 10, "+"),
    Locus("chr1", 5, 10, "-"),
    Locus("chr1", 5, 11, "."),
    Locus("chr1", 6, 7, "-"),
    Locus("chr2", 0, 1),
    Locus("chr10", 0, 1),
    Locus("chr22", 0, 1),
    Locus("chrX", 0, 1),
]


def test_sorted_follows_the_sort_key():
    shuffled = [ORDERED[i] for i in (6, 3, 8, 0, 5, 2, 7, 1, 4)]
    assert [x.uid for x in sorted(shuffled)] == [x.uid for x in ORDERED]
    assert [x.uid for x in sorted(reversed(ORDERED))] == [x.uid for x in ORDERED]


def test_pairwise_comparisons_agree_with_the_key():
    for i, x in enumerate(ORDERED):
        for j, y in enumerate(ORDERED):
            assert (x < y) == (i < j)
            assert (x <= y) == (i <= j)
            assert (x > y) == (i > j)
            assert (x >= y) == (i >= j)
            assert (x == y) == (i == j)


def test_natural_not_lexicographic_chromosome_order():
    assert Locus("chr2", 500, 600) < Locus("chr10", 0, 1)
    assert Locus("chr10", 0, 1) < Locus("chrX", 0, 1)
    assert Locus("chr9", 0, 1) < Locus("chr10", 0, 1)


def test_end_and_strand_break_start_ties():
    assert Locus("chr1", 5, 10) < Locus("chr1", 5, 20)
    assert Locus("chr1", 5, 20) > Locus("chr1", 5, 10)
    assert Locus("chr1", 5, 10, ".") < Locus("chr1", 5, 10, "+") < Locus("chr1", 5, 10, "-")


def test_equal_uids_tie():
    a, b = Locus("chr1", 1, 2, "+"), Locus("chr1", 1, 2, "+")
    assert a <= b and a >= b and not a < b and not a > b and a == b


def test_ordering_with_a_non_locus_is_not_implemented():
    a = Locus("chr1", 1, 2)
    for op in ("__lt__", "__le__", "__gt__", "__ge__"):
        assert getattr(a, op)(5) is NotImplemented
    with pytest.raises(TypeError):
        a < 5
    with pytest.raises(TypeError):
        a >= "chr1:1-2(.)"


# ── from_uid ────────────────────────────────────────────────────────────────

@pytest.mark.parametrize("uid, want", [
    ("chr1:100-200(+)", ("chr1", 100, 200, "+")),
    ("chr1:100-200(-)", ("chr1", 100, 200, "-")),
    ("chr1:100-200(.)", ("chr1", 100, 200, ".")),
    ("chr1:100-200", ("chr1", 100, 200, ".")),
    ("HLA:A:5-10(+)", ("HLA:A", 5, 10, "+")),                   # chromosome split on the last ':'
    ("chr1:10-5", ("chr1", 10, 5, ".")),                        # not validated
])
def test_from_uid(uid, want):
    x = Locus.from_uid(uid)
    assert type(x) is Locus
    assert (x.chrom, x.start, x.end, x.strand) == want


def test_from_uid_does_not_validate_the_strand_symbol():
    assert Locus.from_uid("chr1:1-2(x)").strand == "x"


def test_from_uid_round_trip():
    for x in ORDERED:
        assert Locus.from_uid(x.uid) == x


@pytest.mark.parametrize("uid", [":100-200(+)", "chr1:100", "chr1:100(+)"])
def test_from_uid_missing_chrom_or_end(uid):
    with pytest.raises(ValueError, match="not a locus uid"):
        Locus.from_uid(uid)


@pytest.mark.parametrize("uid", ["chr1:1.5-2", "chr1:1,000-2,000", "chr1:5kb-10kb"])
def test_from_uid_rejects_non_integers(uid):
    with pytest.raises(ValueError):
        Locus.from_uid(uid)


# ── parse ───────────────────────────────────────────────────────────────────

@pytest.mark.parametrize("text, want", [
    ("chr1:1,000-2,000", ("chr1", 1000, 2000)),
    ("chr8:127.7-128.1 Mb", ("chr8", 127_700_000, 128_100_000)),  # unit after the end scales the start
    ("chr1:5kb-10kb", ("chr1", 5000, 10000)),
    ("chr1:1-2kb", ("chr1", 1000, 2000)),
    ("chr1:0.5Mb-600kb", ("chr1", 500_000, 600_000)),             # unit applied per number
    ("chr1:1000–2000", ("chr1", 1000, 2000)),                     # en dash
    ("chr1:1-2", ("chr1", 1, 2)),                                 # no 1-based conversion
    ("chrX:100-100", ("chrX", 100, 100)),                         # zero length accepted
])
def test_parse_strings(text, want):
    x = Locus.parse(text)
    assert type(x) is Locus
    assert (x.chrom, x.start, x.end, x.strand) == (*want, ".")
    assert isinstance(x.start, int) and isinstance(x.end, int)


def test_parse_locus_returns_a_new_locus_with_its_strand():
    a = Locus("chr2", 10, 20, "-")
    x = Locus.parse(a)
    assert x == a and x is not a and type(x) is Locus
    a.start = 0
    assert x.start == 10


def test_parse_object_with_chrom_start_end():
    x = Locus.parse(SimpleNamespace(chrom="chr3", start=5, end=9))
    assert (x.chrom, x.start, x.end, x.strand) == ("chr3", 5, 9, ".")
    y = Locus.parse(SimpleNamespace(chrom="chr3", start=5, end=9, strand="+"))
    assert y.uid == "chr3:5-9(+)"


@pytest.mark.parametrize("region", [("chr1", 5, 9), ["chr1", 5, 9]])
def test_parse_rejects_tuples_and_lists(region):
    with pytest.raises(TypeError, match=r"Locus\(chrom, start, end\)"):
        Locus.parse(region)


@pytest.mark.parametrize("text", ["kb", "chr1", "chr1:abc-def", ""])
def test_parse_rejects_unparseable_strings(text):
    with pytest.raises(ValueError, match="cannot parse region"):
        Locus.parse(text)


@pytest.mark.parametrize("region", [42, None, {"chrom": "chr1", "start": 1, "end": 2}])
def test_parse_rejects_other_types(region):
    with pytest.raises(ValueError, match="cannot parse region"):
        Locus.parse(region)


def test_parse_rejects_inverted_regions():
    with pytest.raises(ValueError, match="chr1:2000-1000"):
        Locus.parse("chr1:2000-1000")
    with pytest.raises(ValueError):
        Locus.parse(Locus("chr1", 20, 10))                       # the dataclass allows it, parse does not


def test_parse_rejects_negative_start():
    with pytest.raises(ValueError):
        Locus.parse(SimpleNamespace(chrom="chr1", start=-5, end=10))


def test_parse_region_is_the_parser_behind_parse():
    from genomeblocks.locus import parse_region
    assert parse_region("chr8:127.7-128.1 Mb") == ("chr8", 127_700_000, 128_100_000)
    assert parse_region(Locus("chr3", 5, 9, "-")) == ("chr3", 5, 9)
    with pytest.raises(TypeError, match=r"Locus\(chrom, start, end\)"):
        parse_region(("chr3", 5, 9))
    with pytest.raises(ValueError, match="cannot parse region"):
        parse_region("chr3")


# ── distance_to ─────────────────────────────────────────────────────────────

def test_distance_to_same_chromosome():
    a = Locus("chr1", 1, 4)                                     # centre 2
    b = Locus("chr1", 10, 20)                                   # centre 15
    assert a.distance_to(b) == 13 and b.distance_to(a) == 13
    assert Locus("chr1", 0, 100).distance_to(Locus("chr1", 40, 60, "-")) == 0


def test_distance_to_other_chromosome_returns_not_implemented():
    assert Locus("chr1", 0, 10).distance_to(Locus("chr2", 0, 10)) is NotImplemented


# ── overlaps ────────────────────────────────────────────────────────────────

@pytest.mark.parametrize("a, b, want", [
    (("chr1", 100, 200), ("chr1", 150, 250), True),
    (("chr1", 100, 200), ("chr1", 199, 300), True),             # one shared base
    (("chr1", 100, 200), ("chr1", 120, 130), True),             # contained
    (("chr1", 100, 200), ("chr1", 200, 300), False),            # book-ended
    (("chr1", 100, 200), ("chr1", 0, 100), False),              # book-ended on the left
    (("chr1", 100, 200), ("chr2", 100, 200), False),            # other chromosome
    (("chr1", 100, 200), ("chr1", 100, 100), False),            # zero-length at the start
    (("chr1", 100, 200), ("chr1", 200, 200), False),            # zero-length at the end
    (("chr1", 100, 100), ("chr1", 100, 100), False),            # zero-length against itself
    (("chr1", 100, 200), ("chr1", 150, 150), True),             # zero-length strictly inside
])
def test_overlaps_half_open(a, b, want):
    x, y = Locus(*a), Locus(*b)
    assert x.overlaps(y) is want and y.overlaps(x) is want


def test_overlaps_ignores_strand():
    assert Locus("chr1", 0, 10, "+").overlaps(Locus("chr1", 5, 15, "-"))


# ── sequence ────────────────────────────────────────────────────────────────

def test_sequence_from_path(fasta_path):
    ref = _plain_fasta(fasta_path)
    assert Locus("chr1", 1000, 1012).sequence(fasta_path) == "ACGT" * 3 == ref["chr1"][1000:1012]
    assert Locus("chr1", 5000, 5012).sequence(fasta_path) == "GGAA" * 3
    assert Locus("chr2", 123, 456).sequence(fasta_path) == ref["chr2"][123:456]
    assert Locus("chr1", 59, 121).sequence(fasta_path) == ref["chr1"][59:121]   # crosses line breaks
    assert Locus("chr1", 77, 77).sequence(fasta_path) == ""


def test_sequence_window_r(fasta_path):
    ref = _plain_fasta(fasta_path)["chr1"]
    x = Locus("chr1", 1000, 1013)                               # centre 1006
    assert x.sequence(fasta_path, r=3) == ref[1003:1009]
    assert x.sequence(fasta_path, r=0) == ""


def test_sequence_clips_at_both_chromosome_edges(fasta_path):
    ref = _plain_fasta(fasta_path)
    assert Locus("chr2", 7990, 8010).sequence(fasta_path) == ref["chr2"][7990:8000]
    assert Locus("chr1", 0, 10).sequence(fasta_path, r=20) == ref["chr1"][0:25]          # centre 5
    assert Locus("chr2", 7998, 8000).sequence(fasta_path, r=10) == ref["chr2"][7989:8000]  # centre 7999
    src = {"chrA": "ACGTACGTAC"}
    assert Locus("chrA", 8, 30).sequence(src) == "AC"


@pytest.mark.parametrize("kind", ["mapping", "path"])
def test_sequence_windows_off_the_chromosome(kind, tmp_path):
    seqs = {"chrA": "ACGTACGTAC", "chrB": "GGGGCCCCTTTTAAAA"}
    if kind == "mapping":
        src = seqs
    else:
        fa = tmp_path / "small.fa"
        fa.write_text("".join(f">{k}\n{v}\n" for k, v in seqs.items()))
        src = str(fa)
    assert Locus("chrA", -20, -5).sequence(src) == ""                   # wholly before 0
    assert Locus("chrA", 15, 30).sequence(src) == ""                    # wholly past the end (size 10)
    assert Locus("chrA", 10, 12).sequence(src) == ""                    # starts at the end
    assert Locus("chrA", -3, 4).sequence(src) == "ACGT"                 # over the start: bases from 0
    assert Locus("chrA", 4, 6).sequence(src, r=100) == seqs["chrA"]     # centre 5: [-95, 105) clipped to [0, 10)
    assert Locus("chrB", 0, 2).sequence(src, r=3) == "GGGG"             # centre 1: [-2, 4) clipped to [0, 4)


def test_sequence_keeps_case_and_ignores_strand():
    src = {"chrA": "acgtNNACGT"}
    assert Locus("chrA", 0, 6).sequence(src) == "acgtNN"
    assert Locus("chrA", 2, 8, "-").sequence(src) == "gtNNAC"


def test_sequence_gz_path(fasta_path, tmp_path):
    gz = tmp_path / "genome.fa.gz"
    with open(fasta_path, "rb") as src, gzip.open(gz, "wb") as dst:
        dst.write(src.read())
    ref = _plain_fasta(fasta_path)["chr2"]
    assert Locus("chr2", 300, 420).sequence(str(gz)) == ref[300:420]


def test_sequence_opens_the_fasta_on_every_call(tmp_path):
    fa = tmp_path / "g.fa"
    fa.write_text(">chr1\nAAAACCCC\n")
    x = Locus("chr1", 2, 6)
    assert x.sequence(str(fa)) == "AACC"
    new = tmp_path / "g.new.fa"
    new.write_text(">chr1\nGGGGTTTT\n")
    os.replace(new, fa)
    t = os.stat(fa).st_mtime + 10
    os.utime(fa, (t, t))
    assert x.sequence(str(fa)) == "GGTT"


def test_sequence_naming_style_and_missing_chromosome(fasta_path):
    with pytest.raises(ValueError, match="rename_chroms"):
        Locus("1", 0, 10).sequence(fasta_path)
    with _no_warnings():                                        # no rule-2 UserWarning, no unclosed file
        with pytest.raises(KeyError):
            Locus("chr3", 0, 10).sequence(fasta_path)


@pytest.mark.skipif(not os.path.isdir("/proc/self/fd"), reason="reads /proc/self")
def test_sequence_closes_a_source_it_opens_from_a_path(fasta_path, tmp_path):
    fa = tmp_path / "genome.fa"
    shutil.copy(fasta_path, fa)
    with _no_warnings():
        assert Locus("chr1", 1000, 1012).sequence(str(fa)) == "ACGT" * 3
        assert not _held(fa)
        with pytest.raises(KeyError):
            Locus("chr3", 0, 10).sequence(str(fa))
        assert not _held(fa)
        with pytest.raises(ValueError, match="rename_chroms"):
            Locus("1", 0, 10).sequence(str(fa))
        assert not _held(fa)


def test_sequence_leaves_a_passed_source_open(fasta_path, tmp_path):
    from genomeblocks.backends.fasta import IndexedSource
    fa = tmp_path / "genome.fa"
    shutil.copy(fasta_path, fa)
    src = IndexedSource(str(fa))
    try:
        assert Locus("chr1", 1000, 1012).sequence(src) == "ACGT" * 3
        with pytest.raises(KeyError):
            Locus("chr3", 0, 10).sequence(src)
        assert src.fetch("chr1", 5000, 5012) == "GGAA" * 3
    finally:
        src.close()


# ── copy ────────────────────────────────────────────────────────────────────

def test_copy_is_a_detached_plain_locus():
    a = Locus("chr1", 100, 200, "-")
    c = a.copy()
    assert type(c) is Locus and c is not a
    assert (c.chrom, c.start, c.end, c.strand) == ("chr1", 100, 200, "-")
    c.start, c.strand = 150, "+"
    assert a.start == 100 and a.strand == "-"

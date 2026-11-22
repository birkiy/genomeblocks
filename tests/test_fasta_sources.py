"""FASTA sources: open_fasta, IndexedSource, MemorySource, read_fasta
(reference/06-backend-objects.md, `## FASTA sources`, `## IndexedSource`, `## MemorySource`).

The session FASTA (tests/conftest.py, `data_dir`) holds chr1 (20 000 bp, ACGT x 3 planted at
1000, GGAA x 3 at 5000) and chr2 (8 000 bp) in 60-column lines; the oracle below parses it with
plain string operations. Tests that make an index copy the FASTA into `tmp_path` first, so no
`.fai` is ever written next to the session fixture.
"""
from __future__ import annotations

import gzip
import os
import shutil
import types
from pathlib import Path

import numpy as np
import pytest

import genomeblocks as gb
from genomeblocks.backends.fasta import IndexedSource, MemorySource, open_fasta, read_fasta

SIZES = {"chr1": 20_000, "chr2": 8_000}


def _parse(text):
    """Brute-force FASTA parse: {first header token: joined lines}, later duplicates win."""
    out, name, parts = {}, None, []
    for line in text.replace("\r", "").split("\n"):
        if line.startswith(">"):
            if name is not None:
                out[name] = "".join(parts)
            name, parts = line[1:].split()[0], []
        elif name is not None:
            parts.append(line)
    if name is not None:
        out[name] = "".join(parts)
    return out


@pytest.fixture
def genome(fasta_path):
    return _parse(Path(fasta_path).read_text())


@pytest.fixture
def fasta_copy(fasta_path, tmp_path):
    """The session FASTA copied into tmp_path (no .fai beside it)."""
    dst = tmp_path / "genome.fa"
    shutil.copyfile(fasta_path, dst)
    return dst


def _gzip_copy(src, dst):
    with open(src, "rb") as fi, gzip.open(dst, "wb") as fo:
        shutil.copyfileobj(fi, fo)
    return dst


def _sources(path):
    """Both sources over one uncompressed FASTA."""
    return [IndexedSource(path), MemorySource(path)]


WINDOWS = [
    ("chr1", 0, 1),
    ("chr1", 0, 60),          # exactly one line
    ("chr1", 55, 125),        # across two line breaks
    ("chr1", 59, 61),
    ("chr1", 1_000, 1_012),   # planted ACGT x 3
    ("chr1", 4_990, 5_030),   # planted GGAA x 3 and flanks
    ("chr1", 19_970, 20_000), # the short last line
    ("chr1", 0, 20_000),      # whole record
    ("chr2", 7_999, 8_000),
    ("chr2", 1_234, 4_321),
    ("chr1", 10, 10),         # empty
]


# ── open_fasta dispatch ───────────────────────────────────────────────────────

@pytest.mark.parametrize("as_path", [str, Path])
def test_open_fasta_plain_path_gives_indexed_source(fasta_copy, as_path):
    src = open_fasta(as_path(fasta_copy))
    try:
        assert type(src) is IndexedSource
        assert src.fetch("chr1", 1_000, 1_012) == "ACGT" * 3
    finally:
        src.close()


@pytest.mark.parametrize("suffix", [".gz", ".bgz", ".GZ", ".BGZ", ".Gz", ".bGz"])
@pytest.mark.parametrize("as_path", [str, Path])
def test_open_fasta_gzip_suffix_any_case_gives_memory_source(fasta_path, genome, tmp_path, suffix, as_path):
    p = _gzip_copy(fasta_path, tmp_path / f"genome.fa{suffix}")
    src = open_fasta(as_path(p))
    assert type(src) is MemorySource
    assert src.sizes() == SIZES
    assert src.fetch("chr1", 4_990, 5_030) == genome["chr1"][4_990:5_030]
    assert src.fetch("chr2", 0, 8_000) == genome["chr2"]


def test_open_fasta_real_bgzip_file(fasta_path, genome, tmp_path):
    """bgzip output (multi-member BGZF) is valid gzip."""
    pysam = pytest.importorskip("pysam")
    p = tmp_path / "genome.fa.bgz"
    pysam.tabix_compress(fasta_path, str(p), force=True)
    src = open_fasta(p)
    assert type(src) is MemorySource
    assert src.d == genome


@pytest.mark.parametrize("make", [IndexedSource, MemorySource])
def test_open_fasta_returns_source_unchanged(fasta_copy, make):
    src = make(fasta_copy)
    try:
        assert open_fasta(src) is src
    finally:
        src.close()


def test_open_fasta_dict_is_shared_not_copied():
    d = {"a": "ACGTN", "b": "gg"}
    src = open_fasta(d)
    assert type(src) is MemorySource
    assert src.d is d
    d["c"] = "TTTT"
    assert src.fetch("c", 1, 3) == "TT"


def test_open_fasta_any_mapping():
    m = types.MappingProxyType({"a": "ACGTacgt"})
    src = open_fasta(m)
    assert type(src) is MemorySource
    assert src.fetch("a", 2, 6) == "GTac"


def test_memory_source_str_mapping_shared_not_copied():
    d = {"a": "ACGTN"}
    src = MemorySource(d)
    assert src.d is d
    d["a"] = "ttttt"
    assert src.fetch("a", 0, 3) == "ttt"


class _SeqLike:
    """Stands in for a Biopython SeqRecord when Biopython is not installed."""

    def __init__(self, seq):
        self.seq = seq

    def __len__(self):
        return len(self.seq)

    def __str__(self):
        return self.seq


def _seq_record(seq):
    try:
        from Bio.Seq import Seq
        from Bio.SeqRecord import SeqRecord
    except ImportError:
        return _SeqLike(seq)
    return SeqRecord(Seq(seq), id="rec1")


@pytest.mark.parametrize("make", [open_fasta, MemorySource], ids=["open_fasta", "MemorySource"])
@pytest.mark.parametrize("bad", [lambda: b"ACGT", lambda: list("ACGT"), lambda: _seq_record("ACGT"),
                                 lambda: _SeqLike("ACGT")],
                         ids=["bytes", "list", "seqrecord", "str-like-object"])
def test_mapping_with_non_str_value_raises_naming_key(make, bad):
    """Every value of a mapping must be a str; the first other value raises TypeError at construction."""
    d = {"chr1": "ACGT", "chrBad": bad()}
    with pytest.raises(TypeError, match="chrBad"):
        make(d)


@pytest.mark.parametrize("src", [None, 42, 1.5, [("chr1", "ACGT")], ("chr1", "ACGT")],
                         ids=["none", "int", "float", "list", "tuple"])
def test_open_fasta_rejects_other_types(src):
    with pytest.raises(TypeError):
        open_fasta(src)


# ── sizes ─────────────────────────────────────────────────────────────────────

def test_indexed_sizes_record_order_new_dict(fasta_copy):
    src = IndexedSource(fasta_copy)
    try:
        s = src.sizes()
        assert s == SIZES and list(s) == ["chr1", "chr2"]
        assert src.sizes() is not s
    finally:
        src.close()


def test_memory_sizes_record_order_cached(fasta_path):
    src = MemorySource(fasta_path)
    s = src.sizes()
    assert s == SIZES and list(s) == ["chr1", "chr2"]
    assert src.sizes() is s


def test_memory_sizes_not_refreshed_after_mapping_changes():
    d = {"z": "ACGT", "a": "AC"}
    src = MemorySource(d)
    s = src.sizes()
    assert s == {"z": 4, "a": 2} and list(s) == ["z", "a"]
    d["new"] = "ACGTACGT"
    d["z"] = "A"
    assert src.sizes() is s
    assert src.sizes() == {"z": 4, "a": 2}


# ── fetch ─────────────────────────────────────────────────────────────────────

@pytest.mark.parametrize("chrom,start,end", WINDOWS)
def test_fetch_matches_file_on_both_sources(fasta_copy, genome, chrom, start, end):
    expected = genome[chrom][start:end]
    for src in _sources(fasta_copy):
        try:
            got = src.fetch(chrom, start, end)
            assert type(got) is str
            assert got == expected, type(src).__name__
        finally:
            src.close()


def test_fetch_planted_sites(fasta_copy):
    for src in _sources(fasta_copy):
        try:
            assert src.fetch("chr1", 1_000, 1_012) == "ACGTACGTACGT"
            assert src.fetch("chr1", 5_000, 5_012) == "GGAAGGAAGGAA"
        finally:
            src.close()


def test_both_sources_agree_on_random_windows(fasta_copy):
    rng = np.random.default_rng(7)
    idx, mem = _sources(fasta_copy)
    try:
        for _ in range(200):
            chrom = ("chr1", "chr2")[rng.integers(2)]
            a, b = sorted(int(x) for x in rng.integers(0, SIZES[chrom] + 1, 2))
            assert idx.fetch(chrom, a, b) == mem.fetch(chrom, a, b)
    finally:
        idx.close()


@pytest.mark.parametrize("chrom,start,end,n", [("chr1", 19_990, 25_000, 10), ("chr2", 7_000, 10**9, 1_000),
                                                ("chr2", 8_000, 9_000, 0), ("chr2", 9_000, 9_500, 0)])
def test_fetch_clips_end_to_record(fasta_copy, genome, chrom, start, end, n):
    for src in _sources(fasta_copy):
        try:
            got = src.fetch(chrom, start, end)
            assert got == genome[chrom][start:start + n] and len(got) == n, type(src).__name__
        finally:
            src.close()


@pytest.mark.parametrize("start,end", [(-1, 10), (-100, -50), (10, 9), (500, 0)])
def test_fetch_bad_window_raises_value_error(fasta_copy, start, end):
    for src in _sources(fasta_copy):
        try:
            with pytest.raises(ValueError):
                src.fetch("chr1", start, end)
        finally:
            src.close()


def test_fetch_unknown_chromosome_raises_key_error(fasta_copy):
    for src in _sources(fasta_copy):
        try:
            with pytest.raises(KeyError):
                src.fetch("chrX", 0, 10)
            with pytest.raises(KeyError):
                src.fetch("1", 0, 10)       # names as stored in the file
        finally:
            src.close()


def test_case_kept_and_crlf_stripped(tmp_path):
    """Bases come back as stored; CRLF line ends and the first header token as name."""
    text = ">s1 first record\r\nacgtNN\r\nACGTac\r\ngg\r\n>s2\tdesc\r\nNNNNnnnn\r\n"
    p = tmp_path / "mixed_case.fa"
    p.write_bytes(text.encode())
    for src in _sources(p):
        try:
            assert src.sizes() == {"s1": 14, "s2": 8}
            assert src.fetch("s1", 0, 14) == "acgtNNACGTacgg"
            assert src.fetch("s1", 4, 9) == "NNACG"
            assert src.fetch("s2", 2, 6) == "NNnn"
        finally:
            src.close()


def test_duplicate_record_name_keeps_later(tmp_path):
    p = tmp_path / "dup.fa"
    p.write_text(">a\nAAAA\n>b\nCC\n>a\nGGG\n")
    for src in _sources(p):
        try:
            assert src.sizes()["a"] == 3
            assert src.fetch("a", 0, 3) == "GGG"
            assert src.fetch("b", 0, 2) == "CC"
        finally:
            src.close()


# ── fetch_many ────────────────────────────────────────────────────────────────

def test_fetch_many_aligned_with_inputs(fasta_copy, genome):
    chroms = ["chr2", "chr1", "chr1", "chr1"]
    starts = [10, 1_000, 55, 7]
    ends = [70, 1_012, 125, 7]
    expected = [genome[c][s:e] for c, s, e in zip(chroms, starts, ends)]
    for src in _sources(fasta_copy):
        try:
            got = src.fetch_many(chroms, starts, ends)
            assert type(got) is list and got == expected, type(src).__name__
        finally:
            src.close()


def test_fetch_many_accepts_numpy_arrays(fasta_copy, genome):
    chroms = np.array(["chr1", "chr2", "chr1"])
    starts = np.array([0, 100, 19_995], dtype=np.int64)
    ends = np.array([5, 160, 20_005], dtype=np.int64)
    expected = [genome["chr1"][0:5], genome["chr2"][100:160], genome["chr1"][19_995:]]
    for src in _sources(fasta_copy):
        try:
            got = src.fetch_many(chroms, starts, ends)
            assert got == expected, type(src).__name__
            assert all(type(s) is str for s in got)
        finally:
            src.close()


def test_fetch_many_zips_to_shortest(fasta_copy, genome):
    for src in _sources(fasta_copy):
        try:
            got = src.fetch_many(["chr1", "chr2", "chr1"], [0, 10], [5, 20, 30])
            assert got == [genome["chr1"][0:5], genome["chr2"][10:20]], type(src).__name__
        finally:
            src.close()


def test_fetch_many_start_past_record_end_is_empty(fasta_copy, genome):
    """The start / end check uses the arguments as given; `end` is clipped afterwards."""
    for src in _sources(fasta_copy):
        try:
            got = src.fetch_many(["chr2", "chr2", "chr1"], [8_000, 9_000, 19_990], [9_000, 9_500, 30_000])
            assert got == ["", "", genome["chr1"][19_990:]], type(src).__name__
        finally:
            src.close()


@pytest.mark.parametrize("starts,ends,err", [([0, -1], [5, 5], ValueError), ([0, 9], [5, 5], ValueError),
                                             ([0, 0], [5, 5], KeyError)], ids=["negative", "reversed", "unknown"])
def test_fetch_many_raises_as_fetch(fasta_copy, starts, ends, err):
    chroms = ["chr1", "chrX" if err is KeyError else "chr2"]
    for src in _sources(fasta_copy):
        try:
            with pytest.raises(err):
                src.fetch_many(chroms, starts, ends)
        finally:
            src.close()


# ── close ─────────────────────────────────────────────────────────────────────

def test_indexed_close_releases_file_keeps_sizes(fasta_copy):
    src = IndexedSource(fasta_copy)
    assert src.fetch("chr1", 1_000, 1_004) == "ACGT"
    src.close()
    with pytest.raises(ValueError):
        src.fetch("chr1", 1_000, 1_004)
    assert src.sizes() == SIZES
    src.close()
    with pytest.raises(ValueError):
        src.fetch("chr1", 1_000, 1_004)


def test_memory_close_keeps_working(fasta_path):
    src = MemorySource(fasta_path)
    src.close()
    src.close()
    assert src.fetch("chr1", 5_000, 5_004) == "GGAA"
    assert src.sizes() == SIZES


def test_sources_are_not_context_managers(fasta_copy):
    for src in _sources(fasta_copy):
        try:
            assert not hasattr(src, "__enter__") and not hasattr(src, "__exit__")
        finally:
            src.close()


# ── IndexedSource index ───────────────────────────────────────────────────────

# genome.fa: ">chr1\n" (6 bytes), 333 lines of 60 bases + one of 20 (333 * 61 + 21 = 20 334 bytes),
# ">chr2\n" at byte 20 340, chr2 bases from byte 20 346.
FAI = {"chr1": (20_000, 6, 60, 61), "chr2": (8_000, 20_346, 60, 61)}


def test_fai_written_next_to_file(fasta_copy):
    fai = Path(str(fasta_copy) + ".fai")
    assert not fai.exists()
    src = IndexedSource(fasta_copy)
    src.close()
    rows = [line.split("\t") for line in fai.read_text().splitlines() if line]
    assert [r[0] for r in rows] == ["chr1", "chr2"]
    assert {r[0]: tuple(int(x) for x in r[1:5]) for r in rows} == FAI


def test_index_attribute(fasta_copy):
    src = IndexedSource(fasta_copy)
    try:
        assert {k: tuple(int(x) for x in v) for k, v in src.index.items()} == FAI
    finally:
        src.close()


def test_fresh_fai_is_read_not_rebuilt(fasta_copy, genome):
    """A .fai not older than the FASTA is trusted: one naming chr1 only, 100 bp long, is what the source sees."""
    fai = Path(str(fasta_copy) + ".fai")
    fai.write_text("chr1\t100\t6\t60\t61\n")
    st = os.stat(fasta_copy)
    os.utime(fai, ns=(st.st_atime_ns, st.st_mtime_ns + 10**9))
    src = IndexedSource(fasta_copy)
    try:
        assert src.sizes() == {"chr1": 100}
        assert src.fetch("chr1", 50, 500) == genome["chr1"][50:100]
        with pytest.raises(KeyError):
            src.fetch("chr2", 0, 10)
    finally:
        src.close()


def test_stale_fai_is_rebuilt_and_rewritten(fasta_copy):
    fai = Path(str(fasta_copy) + ".fai")
    fai.write_text("chr1\t100\t6\t60\t61\n")
    st = os.stat(fasta_copy)
    os.utime(fai, ns=(st.st_atime_ns, st.st_mtime_ns - 10**10))
    src = IndexedSource(fasta_copy)
    try:
        assert src.sizes() == SIZES
    finally:
        src.close()
    rows = [line.split("\t") for line in fai.read_text().splitlines() if line]
    assert {r[0]: tuple(int(x) for x in r[1:5]) for r in rows} == FAI


def test_fai_write_failure_keeps_index_in_memory(fasta_path, genome, tmp_path):
    d = tmp_path / "readonly"
    d.mkdir()
    p = d / "genome.fa"
    shutil.copyfile(fasta_path, p)
    d.chmod(0o555)
    try:
        if os.access(d, os.W_OK):
            pytest.skip("directory permissions are not enforced for this user")
        src = IndexedSource(p)
        try:
            assert src.sizes() == SIZES
            assert src.fetch("chr2", 100, 200) == genome["chr2"][100:200]
        finally:
            src.close()
        assert not Path(str(p) + ".fai").exists()
    finally:
        d.chmod(0o755)


def test_index_is_settable_and_drives_fetch(fasta_copy, genome):
    src = IndexedSource(fasta_copy)
    try:
        src.index = {"alias": (20_000, 6, 60, 61)}
        assert src.fetch("alias", 55, 125) == genome["chr1"][55:125]
        with pytest.raises(KeyError):
            src.fetch("chr1", 0, 10)
    finally:
        src.close()


def test_uneven_line_lengths_raise_and_point_to_memory_source(tmp_path):
    p = tmp_path / "ragged.fa"
    p.write_text(">r\nACGTACGT\nACG\nACGTACGT\nAC\n")
    with pytest.raises(ValueError, match="MemorySource"):
        IndexedSource(p)
    mem = MemorySource(p)
    assert mem.fetch("r", 0, 21) == "ACGTACGTACGACGTACGTAC"
    assert mem.fetch("r", 7, 13) == "TACGAC"


def test_short_last_line_is_allowed(tmp_path):
    p = tmp_path / "ok.fa"
    p.write_text(">r\nACGTA\nCGTAC\nGT\n>s\nTT\n")
    src = IndexedSource(p)
    try:
        assert src.fetch("r", 3, 12) == "TACGTACGT"
        assert src.fetch("s", 0, 2) == "TT"
    finally:
        src.close()


@pytest.mark.parametrize("suffix", [".gz", ".bgz", ".GZ", ".Gz", ".BGZ", ".Bgz"])
def test_indexed_rejects_gzip_paths(fasta_path, tmp_path, suffix):
    p = _gzip_copy(fasta_path, tmp_path / f"genome.fa{suffix}")
    with pytest.raises(ValueError, match="cannot be indexed"):
        IndexedSource(p)


def test_indexed_non_ascii_bytes_raise_unicode_error(tmp_path):
    p = tmp_path / "latin.fa"
    p.write_bytes(b">r\nACGT\xe9ACGT\n")
    src = IndexedSource(p)
    try:
        assert src.fetch("r", 0, 4) == "ACGT"
        with pytest.raises(UnicodeDecodeError):
            src.fetch("r", 2, 7)
    finally:
        src.close()


# ── read_fasta ────────────────────────────────────────────────────────────────

def test_read_fasta_plain(fasta_path, genome):
    d = gb.read_fasta(fasta_path)
    assert type(d) is dict
    assert d == genome and list(d) == ["chr1", "chr2"]
    assert d["chr1"][1_000:1_012] == "ACGT" * 3
    assert gb.read_fasta(Path(fasta_path)) is not d


def test_read_fasta_backends_name_gives_same_result(fasta_path, genome):
    assert read_fasta(fasta_path) == genome


@pytest.mark.parametrize("suffix", [".gz", ".bgz", ".GZ", ".BGZ", ".bGz"])
def test_read_fasta_gzip_any_case(fasta_path, genome, tmp_path, suffix):
    p = _gzip_copy(fasta_path, tmp_path / f"genome.fa{suffix}")
    assert gb.read_fasta(str(p)) == genome
    assert gb.read_fasta(p) == genome


def test_read_fasta_names_case_crlf_and_duplicates(tmp_path):
    p = tmp_path / "small.fa"
    p.write_bytes(b">x  description here\r\nCCCC\r\n>z\r\nacGT\r\nNn\r\n>y\tother\nAAA\n>x\nTTTT\n")
    d = gb.read_fasta(p)
    assert d == {"x": "TTTT", "z": "acGTNn", "y": "AAA"}


def test_read_fasta_missing_path(tmp_path):
    with pytest.raises(FileNotFoundError):
        gb.read_fasta(tmp_path / "absent.fa")
    with pytest.raises(FileNotFoundError):
        gb.read_fasta(str(tmp_path / "absent.fa.gz"))


def test_memory_source_from_path_matches_read_fasta(tmp_path):
    p = tmp_path / "small.fa"
    p.write_text(">x desc\nacGT\nNn\n>y\nAAA\n")
    src = MemorySource(p)
    assert src.d == {"x": "acGTNn", "y": "AAA"}
    assert src.fetch("x", 1, 5) == "cGTN"

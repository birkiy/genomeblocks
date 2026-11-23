"""genomeblocks.hichip (page 09): short-range ends of a small pairs text, extended fragments,
per-base depth against a brute force, the writers read back, and the MACS3 call."""
import gzip
import os
import re
from collections import Counter

import numpy as np
import pandas as pd
import pytest

from genomeblocks import Genome, Loci
from genomeblocks import hichip

SIZES = {"chr1": 10_000, "chr2": 8_000}

#: (chr1, pos1, strand1, chr2, pos2, strand2), 1-based positions
PAIRS = [
    ("chr1", 100, "+", "chr1", 300, "-"),
    ("chr1", 100, "+", "chr1", 300, "-"),      # the same read ends again
    ("chr1", 150, "-", "chr1", 900, "+"),
    ("chr1", 5000, "+", "chr1", 6001, "-"),    # 1001 apart: dropped at max_dist=1000
    ("chr1", 5000, "+", "chr1", 6000, "-"),    # 1000 apart: kept
    ("chr1", 2000, "+", "chr2", 2000, "+"),    # trans: dropped
    ("chr2", 50, "-", "chr2", 10, "*"),        # pos2 < pos1; "*" reads as "+"
    ("chr1", 300, "+", "chr1", 100, "-"),      # same bases as the first pair, other strands
    ("chr2", 7990, "+", "chr2", 7995, "-"),    # near the end of chr2
    ("chr1", 400, "+", "chr1", 246, "-"),      # its "-" end extends onto the "+" fragment at 99
]

#: the distinct 5' ends at max_dist=1000, by hand: (chrom, start, strand, n_reads)
ENDS_1000 = [("chr1", 99, "+", 2), ("chr1", 99, "-", 1), ("chr1", 149, "-", 1), ("chr1", 245, "-", 1),
             ("chr1", 299, "+", 1), ("chr1", 299, "-", 2), ("chr1", 399, "+", 1), ("chr1", 899, "+", 1),
             ("chr1", 4999, "+", 1), ("chr1", 5999, "-", 1),
             ("chr2", 9, "+", 1), ("chr2", 49, "-", 1), ("chr2", 7989, "+", 1), ("chr2", 7994, "-", 1)]

STRAND_CODE = {".": 0, "+": 1, "-": 2}


def _write_hicpro(path, pairs=PAIRS, comment=True):
    """HiC-Pro allValidPairs: id chr1 pos1 strand1 chr2 pos2 strand2, then extra columns."""
    lines = ["# a comment line"] if comment else []
    for i, (c1, p1, s1, c2, p2, s2) in enumerate(pairs):
        lines.append(f"r{i}\t{c1}\t{p1}\t{s1}\t{c2}\t{p2}\t{s2}\t250\tHIC_{c1}_1\tHIC_{c2}_2\t42\t42")
    text = "\n".join(lines) + "\n"
    if str(path).endswith(".gz"):
        with gzip.open(path, "wt") as f:
            f.write(text)
    else:
        path.write_text(text)
    return str(path)


def _write_4dn(path, pairs=PAIRS):
    lines = ["## pairs format v1.0", "#columns: readID chrom1 pos1 chrom2 pos2 strand1 strand2"]
    for i, (c1, p1, s1, c2, p2, s2) in enumerate(pairs):
        lines.append(f"r{i}\t{c1}\t{p1}\t{c2}\t{p2}\t{s1}\t{s2}")
    path.write_text("\n".join(lines) + "\n")
    return str(path)


def _ends_ref(pairs, max_dist):
    """Brute force: both ends of every cis pair within max_dist, [pos - 1, pos), '-' or '+'."""
    cnt = Counter()
    for c1, p1, s1, c2, p2, s2 in pairs:
        if c1 == c2 and abs(p2 - p1) <= max_dist:
            cnt[(c1, p1 - 1, "-" if s1 == "-" else "+")] += 1
            cnt[(c2, p2 - 1, "-" if s2 == "-" else "+")] += 1
    return sorted(((c, s, st, n) for (c, s, st), n in cnt.items()),
                  key=lambda r: (len(r[0]), r[0], r[1], STRAND_CODE[r[2]]))


def _ends_tuples(L):
    return list(zip(L.chroms.tolist(), L.starts.tolist(), L.strand.tolist(), L["n_reads"].tolist()))


def _loci(rows, n_reads=None, genome=None):
    L = Loci.from_records(rows, genome=genome)
    if n_reads is not None:
        L["n_reads"] = np.asarray(n_reads, dtype=np.int64)
    return L


def _ends_loci():
    return _loci([(c, s, s + 1, st) for c, s, st, _ in ENDS_1000], [n for *_, n in ENDS_1000])


# ── shortrange_ends ───────────────────────────────────────────────────────────

def test_shortrange_ends_hand_computed(tmp_path):
    ends = hichip.shortrange_ends(_write_hicpro(tmp_path / "p.allValidPairs"))
    assert isinstance(ends, Loci)
    assert _ends_tuples(ends) == ENDS_1000
    assert _ends_tuples(ends) == _ends_ref(PAIRS, 1000)
    np.testing.assert_array_equal(ends.ends - ends.starts, 1)
    assert ends["n_reads"].dtype == np.int64
    assert int(ends["n_reads"].sum()) == 2 * sum(
        1 for c1, p1, _, c2, p2, _ in PAIRS if c1 == c2 and abs(p2 - p1) <= 1000)


@pytest.mark.parametrize("max_dist", [0, 5, 200, 1000, 1001, 100_000])
def test_shortrange_ends_max_dist_matches_brute_force(tmp_path, max_dist):
    ends = hichip.shortrange_ends(_write_hicpro(tmp_path / "p.txt"), max_dist)
    assert _ends_tuples(ends) == _ends_ref(PAIRS, max_dist)


def test_shortrange_ends_4dn_columns_and_gzip(tmp_path):
    want = _ends_tuples(hichip.shortrange_ends(_write_hicpro(tmp_path / "p.txt")))
    fourdn = hichip.shortrange_ends(
        _write_4dn(tmp_path / "p.pairs"),
        columns={"chr1": 1, "pos1": 2, "chr2": 3, "pos2": 4, "strand1": 5, "strand2": 6})
    assert _ends_tuples(fourdn) == want
    gz = hichip.shortrange_ends(_write_hicpro(tmp_path / "p.txt.gz"))
    assert _ends_tuples(gz) == want


def test_shortrange_ends_shares_the_genome(tmp_path):
    g = Genome(["chrX"])
    ends = hichip.shortrange_ends(_write_hicpro(tmp_path / "p.txt"), genome=g)
    assert ends.genome is g
    assert "chr1" in g and "chr2" in g
    assert _ends_tuples(ends) == ENDS_1000


@pytest.mark.parametrize("bad_row", [
    "rX\tchr1\t100\t+",                               # too few fields
    "rX\tchr1\tabc\t+\tchr1\t300\t-\t250\ta\tb\t42\t42",  # position not an integer
])
def test_shortrange_ends_malformed_rows(tmp_path, bad_row):
    path = tmp_path / "bad_pairs.txt"
    _write_hicpro(path)
    path.write_text(path.read_text() + bad_row + "\n")
    with pytest.raises(ValueError, match="bad_pairs"):
        hichip.shortrange_ends(str(path))


# ── write_bed ─────────────────────────────────────────────────────────────────

def _bed_lines(path):
    return [ln.split() for ln in open(path).read().splitlines() if ln.strip()]


def test_write_bed_repeats_each_row_n_reads_times(tmp_path):
    L = _ends_loci()
    out = hichip.write_bed(L, str(tmp_path / "e.bed"))
    assert out == str(tmp_path / "e.bed")
    got = _bed_lines(out)
    want = Counter()
    for c, s, st, n in ENDS_1000:
        want[(c, str(s), str(s + 1), ".", "0", st)] += n
    assert Counter(tuple(r) for r in got) == want
    assert len(got) == sum(n for *_, n in ENDS_1000)


def test_write_bed_count_none_and_other_column(tmp_path):
    L = _loci([("chr1", 10, 11, "+"), ("chr1", 20, 21, "-"), ("chr2", 5, 6, ".")])
    got = _bed_lines(hichip.write_bed(L, str(tmp_path / "a.bed"), count=None))
    assert Counter(tuple(r) for r in got) == Counter([("chr1", "10", "11", ".", "0", "+"),
                                                      ("chr1", "20", "21", ".", "0", "-"),
                                                      ("chr2", "5", "6", ".", "0", ".")])
    L["k"] = np.array([3, 0, 1])
    got = _bed_lines(hichip.write_bed(L, str(tmp_path / "b.bed"), count="k"))
    assert Counter(tuple(r) for r in got) == Counter({("chr1", "10", "11", ".", "0", "+"): 3,
                                                      ("chr2", "5", "6", ".", "0", "."): 1})
    # overwrites
    got = _bed_lines(hichip.write_bed(L, str(tmp_path / "b.bed"), count=None))
    assert len(got) == 3


def test_write_bed_errors(tmp_path):
    plain = _loci([("chr1", 10, 11, "+")])
    with pytest.raises(KeyError):
        hichip.write_bed(plain, str(tmp_path / "x.bed"))
    neg = _loci([("chr1", 10, 11, "+"), ("chr1", 12, 13, "+")], [2, -1])
    with pytest.raises(ValueError):
        hichip.write_bed(neg, str(tmp_path / "y.bed"))


# ── fragments ─────────────────────────────────────────────────────────────────

def _frag_ref(rows, extsize, sizes):
    out = []
    for c, s, e, st in rows:
        a, b = (e - extsize, e) if st == "-" else (s, s + extsize)
        a = max(a, 0)
        if sizes is not None and c in sizes:
            b = min(b, sizes[c])
        out.append((c, a, b, st))
    return out


def _rows(L):
    return list(zip(L.chroms.tolist(), L.starts.tolist(), L.ends.tolist(), L.strand.tolist()))


def test_fragments_extend_by_strand_and_clip(tmp_path):
    L = _ends_loci()
    L["tag"] = np.arange(len(L)) * 10
    rows = _rows(L)
    (tmp_path / "g.sizes").write_text("".join(f"{c}\t{n}\n" for c, n in SIZES.items()))
    for sizes in (SIZES, str(tmp_path / "g.sizes"), Genome.from_sizes(SIZES)):
        F = hichip.fragments(L, 147, sizes)
        assert isinstance(F, Loci)
        assert _rows(F) == _frag_ref(rows, 147, SIZES)
        assert F.genome is L.genome
        np.testing.assert_array_equal(F["n_reads"], L["n_reads"])
        np.testing.assert_array_equal(F["tag"], L["tag"])
    # spot checks by hand: "-" end at base 99 clips at 0; "+" end at 7989 clips at chr2's end;
    # the "-" end at 245 and the "+" end at 99 cover the same bases on two strands
    F = hichip.fragments(L, 147, SIZES)
    got = _rows(F)
    assert ("chr1", 0, 100, "-") in got
    assert ("chr2", 7989, 8000, "+") in got
    assert ("chr1", 99, 246, "+") in got and ("chr1", 99, 246, "-") in got


def test_fragments_default_extsize_unstranded_and_no_sizes():
    L = _loci([("chr1", 50, 51, "."), ("chr1", 9990, 9991, "+"), ("chr1", 20, 21, "-")], [1, 2, 3])
    F = hichip.fragments(L)                                  # extsize 147, clip at 0 only
    assert _rows(F) == [("chr1", 50, 197, "."), ("chr1", 9990, 10137, "+"), ("chr1", 0, 21, "-")]
    F = hichip.fragments(L, 30)
    assert _rows(F) == [("chr1", 50, 80, "."), ("chr1", 9990, 10020, "+"), ("chr1", 0, 21, "-")]


def test_fragments_warns_on_chromosomes_without_size():
    L = _ends_loci()
    with pytest.warns(UserWarning, match=r"\b4\b"):        # the four chr2 rows
        F = hichip.fragments(L, 147, {"chr1": SIZES["chr1"]})
    got = _rows(F)
    assert ("chr2", 7989, 8136, "+") in got                  # left unclipped
    assert ("chr1", 0, 100, "-") in got


def test_fragments_errors():
    L = _ends_loci()
    with pytest.raises(ValueError):
        hichip.fragments(L, 0)
    with pytest.raises(ValueError):
        hichip.fragments(L, -5, SIZES)
    with pytest.raises(ValueError, match="rename_chroms"):
        hichip.fragments(L, 147, {"1": 10_000, "2": 8_000})


# ── coverage ──────────────────────────────────────────────────────────────────

def _depth_ref(rows, weights):
    """{chrom: per-base depth} for rows (chrom, start, end, ...), strand ignored."""
    size = {}
    for c, s, e, *_ in rows:
        size[c] = max(size.get(c, 0), e)
    d = {c: np.zeros(n + 1, np.int64) for c, n in size.items()}
    for (c, s, e, *_), w in zip(rows, weights):
        d[c][s:e] += w
    return d


def _runs(depth):
    """Maximal runs of equal depth > 0: (starts, ends, values)."""
    s, e, v = [], [], []
    i, n = 0, len(depth)
    while i < n:
        if depth[i] == 0:
            i += 1
            continue
        j = i
        while j < n and depth[j] == depth[i]:
            j += 1
        s.append(i), e.append(j), v.append(int(depth[i]))
        i = j
    return s, e, v


def _cov_ref(rows, weights):
    d = _depth_ref(rows, weights)
    return [(c, *_runs(d[c])) for c in sorted(d)]


def _cov(gen):
    return [(c, np.asarray(s).tolist(), np.asarray(e).tolist(), np.asarray(v).astype(float).tolist())
            for c, s, e, v in gen]


def _cov_floats(ref):
    return [(c, s, e, [float(x) for x in v]) for c, s, e, v in ref]


def test_coverage_weights_by_n_reads():
    F = hichip.fragments(_ends_loci(), 147, SIZES)
    rows = _rows(F)
    got = _cov(hichip.coverage(F))
    assert got == _cov_floats(_cov_ref(rows, F["n_reads"].tolist()))
    assert [c for c, *_ in got] == ["chr1", "chr2"]
    # count=None: one per row
    got = _cov(hichip.coverage(F, count=None))
    assert got == _cov_floats(_cov_ref(rows, [1] * len(F)))


def test_coverage_hand_computed_runs_and_name_order():
    # chr2 is coded first; the generator still goes by chromosome name.
    L = _loci([("chr2", 0, 10, "+"), ("chr1", 5, 15, "+"), ("chr1", 10, 20, "-"),
               ("chr1", 20, 30, "."), ("chr1", 40, 50, "+")], [1, 2, 1, 3, 1])
    assert L.genome.names[:2] == ["chr2", "chr1"]
    got = _cov(hichip.coverage(L))
    # chr1: [5,10) 2, [10,15) 3, [15,20) 1, [20,30) 3, [40,50) 1; chr2: [0,10) 1
    assert got == [("chr1", [5, 10, 15, 20, 40], [10, 15, 20, 30, 50], [2.0, 3.0, 1.0, 3.0, 1.0]),
                   ("chr2", [0], [10], [1.0])]
    # touching runs of equal depth merge: [0,5) 2, then [5,10) 2+1 and [10,20) 3 are one run
    T = _loci([("chr1", 0, 10, "+"), ("chr1", 5, 10, "-"), ("chr1", 10, 20, "+")], [2, 1, 3])
    assert _cov(hichip.coverage(T)) == [("chr1", [0, 5], [5, 20], [2.0, 3.0])]
    U = _loci([("chr1", 0, 10, "+"), ("chr1", 10, 20, "-")])
    assert _cov(hichip.coverage(U, count=None)) == [("chr1", [0], [20], [1.0])]


def test_coverage_random_against_brute_force():
    rng = np.random.default_rng(11)
    starts = np.unique(rng.integers(0, 3_000, 150))
    rows = [("chr1" if i % 4 else "chr2", int(s), int(s + rng.integers(1, 300)), "+-."[i % 3])
            for i, s in enumerate(starts)]
    w = rng.integers(0, 5, len(rows))
    L = _loci(rows, w)
    L["w"] = w * 2
    assert _cov(hichip.coverage(L)) == _cov_floats(_cov_ref(rows, w.tolist()))
    assert _cov(hichip.coverage(L, count="w")) == _cov_floats(_cov_ref(rows, (w * 2).tolist()))


def test_coverage_empty_and_errors():
    assert list(hichip.coverage(Loci(genome=Genome(["chr1"])), count=None)) == []
    plain = _loci([("chr1", 0, 10, "+")])
    with pytest.raises(KeyError):
        list(hichip.coverage(plain))
    with pytest.raises(KeyError):
        list(hichip.coverage(plain, count="nope"))
    neg = _loci([("chr1", 0, 10, "+"), ("chr1", 5, 15, "+")], [1, -2])
    with pytest.raises(ValueError):
        list(hichip.coverage(neg))


# ── to_bedgraph / to_bigwig ──────────────────────────────────────────────────

def _bigwig_dense(path, chrom, size):
    import pybigtools
    bw = pybigtools.open(str(path), "r")
    try:
        out = np.full(size, np.nan)
        if chrom in bw.chroms():
            for s, e, v in bw.records(chrom):
                out[s:e] = v
        return out
    finally:
        bw.close()


def test_to_bedgraph_reads_back(tmp_path):
    F = hichip.fragments(_ends_loci(), 147, SIZES)
    out = hichip.to_bedgraph(F, str(tmp_path / "f.bedGraph"))
    assert out == str(tmp_path / "f.bedGraph")
    lines = open(out).read().splitlines()
    rec = [ln.split("\t") for ln in lines if ln]
    assert all(len(r) == 4 for r in rec)
    got = [(c, int(s), int(e), float(v)) for c, s, e, v in rec]
    want = [(c, s, e, float(v)) for c, ss, ee, vv in _cov_ref(_rows(F), F["n_reads"].tolist())
            for s, e, v in zip(ss, ee, vv)]
    assert got == want
    got = [ln.split("\t") for ln in open(hichip.to_bedgraph(F, out, count=None)).read().splitlines() if ln]
    want = [(c, s, e, float(v)) for c, ss, ee, vv in _cov_ref(_rows(F), [1] * len(F))
            for s, e, v in zip(ss, ee, vv)]
    assert [(c, int(s), int(e), float(v)) for c, s, e, v in got] == want


def test_to_bigwig_reads_back(tmp_path):
    F = hichip.fragments(_ends_loci(), 147, SIZES)
    depth = _depth_ref(_rows(F), F["n_reads"].tolist())
    (tmp_path / "g.sizes").write_text("".join(f"{c}\t{n}\n" for c, n in SIZES.items()))
    for i, sizes in enumerate((SIZES, str(tmp_path / "g.sizes"), Genome.from_sizes(SIZES))):
        path = str(tmp_path / f"f{i}.bw")
        assert hichip.to_bigwig(F, path, sizes) == path
        for c, n in SIZES.items():
            want = np.zeros(n)
            want[:len(depth[c]) - 1] = depth[c][:-1][:n]
            got = _bigwig_dense(path, c, n)
            np.testing.assert_array_equal(np.nan_to_num(got), want)
            assert not np.any(got == 0)                       # bases without fragments hold no data
            assert np.all(np.isnan(got[want == 0]))
    path = hichip.to_bigwig(F, str(tmp_path / "n.bw"), SIZES, count=None)
    one = _depth_ref(_rows(F), [1] * len(F))
    np.testing.assert_array_equal(np.nan_to_num(_bigwig_dense(path, "chr1", SIZES["chr1"]))[:len(one["chr1"]) - 1],
                                  one["chr1"][:-1])


def test_to_bigwig_errors(tmp_path):
    F = hichip.fragments(_ends_loci(), 147, SIZES)
    with pytest.raises(ValueError):
        hichip.to_bigwig(F, str(tmp_path / "a.bw"), {})
    with pytest.raises(ValueError):
        hichip.to_bigwig(F, str(tmp_path / "b.bw"), Genome(["chr1", "chr2"]))   # no sizes
    with pytest.raises(ValueError):
        hichip.to_bigwig(F, str(tmp_path / "c.bw"), {"chr1": SIZES["chr1"]})   # chr2 has no size
    with pytest.raises(ValueError, match="rename_chroms"):
        hichip.to_bigwig(F, str(tmp_path / "d.bw"), {"1": 10_000, "2": 8_000})
    plain = _loci([("chr1", 0, 10, "+")])
    with pytest.raises(KeyError):
        hichip.to_bigwig(plain, str(tmp_path / "e.bw"), SIZES)
    with pytest.raises(KeyError):
        hichip.to_bedgraph(plain, str(tmp_path / "e.bedGraph"))
    neg = _loci([("chr1", 0, 10, "+"), ("chr1", 5, 15, "+")], [1, -2])
    with pytest.raises(ValueError):
        hichip.to_bigwig(neg, str(tmp_path / "f.bw"), SIZES)
    with pytest.raises(ValueError):
        hichip.to_bedgraph(neg, str(tmp_path / "f.bedGraph"))


@pytest.mark.parametrize("call", [
    lambda L, d: hichip.write_bed(L, str(d / "x.bed")),
    lambda L, d: hichip.fragments(L, 147, SIZES),
    lambda L, d: list(hichip.coverage(L)),
    lambda L, d: hichip.to_bigwig(L, str(d / "x.bw"), SIZES),
    lambda L, d: hichip.to_bedgraph(L, str(d / "x.bg")),
])
def test_interval_arguments_must_be_loci(tmp_path, call):
    df = pd.DataFrame({"chrom": ["chr1"], "start": [10], "end": [11], "strand": ["+"], "n_reads": [1]})
    with pytest.raises(TypeError, match="Loci"):
        call(df, tmp_path)


# ── shortrange_track ──────────────────────────────────────────────────────────

def test_shortrange_track_end_to_end(tmp_path):
    pairs = _write_hicpro(tmp_path / "p.txt")
    prefix = str(tmp_path / "out" / "s")
    os.makedirs(tmp_path / "out")
    res = hichip.shortrange_track(pairs, prefix, SIZES, max_dist=1000, extsize=100)
    assert set(res) == {"ends", "bed", "bigwig"}
    assert res["bed"] == prefix + "_shortrange_ends.bed"
    assert res["bigwig"] == prefix + "_shortrange.bw"
    assert _ends_tuples(res["ends"]) == ENDS_1000
    want_bed = Counter()
    for c, s, st, n in ENDS_1000:
        want_bed[(c, str(s), str(s + 1), ".", "0", st)] += n
    assert Counter(tuple(r) for r in _bed_lines(res["bed"])) == want_bed
    rows = _frag_ref([(c, s, s + 1, st) for c, s, st, _ in ENDS_1000], 100, SIZES)
    depth = _depth_ref(rows, [n for *_, n in ENDS_1000])
    for c, n in SIZES.items():
        want = np.zeros(n)
        want[:len(depth[c]) - 1] = depth[c][:-1][:n]
        np.testing.assert_array_equal(np.nan_to_num(_bigwig_dense(res["bigwig"], c, n)), want)


def test_shortrange_track_max_dist_and_genome(tmp_path):
    g = Genome(["chr2"])
    res = hichip.shortrange_track(_write_hicpro(tmp_path / "p.txt"), str(tmp_path / "t"), SIZES,
                                  max_dist=200, genome=g)
    assert res["ends"].genome is g
    assert _ends_tuples(res["ends"]) == _ends_ref(PAIRS, 200)


# ── macs3 ─────────────────────────────────────────────────────────────────────

def _fake_macs3(bindir, log, exit_code=0, stderr=""):
    bindir.mkdir(exist_ok=True)
    exe = bindir / "fakemacs3"
    exe.write_text("#!/bin/sh\n"
                   f"printf '%s\\n' \"$@\" > '{log}'\n"
                   + (f"echo '{stderr}' >&2\n" if stderr else "")
                   + f"exit {exit_code}\n")
    exe.chmod(0o755)
    return exe.name


def _value(argv, *flags):
    for f in flags:
        if f in argv:
            return argv[argv.index(f) + 1]
    raise AssertionError(f"none of {flags} in {argv}")


def test_macs3_command_line(tmp_path, monkeypatch):
    bed = hichip.write_bed(_ends_loci(), str(tmp_path / "e.bed"))
    log = tmp_path / "argv.txt"
    exe = _fake_macs3(tmp_path / "bin", log)
    monkeypatch.setenv("PATH", str(tmp_path / "bin") + os.pathsep + os.environ.get("PATH", ""))
    outdir = tmp_path / "new" / "macs"
    out = hichip.macs3(bed, "smp", str(outdir), gsize="mm", extsize=120, q=0.05, exe=exe)
    assert out == os.path.join(str(outdir), "smp_peaks.narrowPeak")
    assert outdir.is_dir()                                     # created when missing
    argv = log.read_text().splitlines()
    assert argv[0] == "callpeak"
    assert _value(argv, "-f", "--format") == "BED"
    assert "--nomodel" in argv
    assert _value(argv, "--keep-dup") == "all"
    assert _value(argv, "-n", "--name") == "smp"
    assert os.path.realpath(_value(argv, "--outdir")) == os.path.realpath(outdir)
    assert _value(argv, "-g", "--gsize") == "mm"
    assert int(_value(argv, "--extsize")) == 120
    assert float(_value(argv, "-q", "--qvalue")) == 0.05
    assert bed in argv
    # defaults: -g hs, --extsize 147, -q 0.01
    hichip.macs3(bed, "d", str(outdir), exe=exe)
    argv = log.read_text().splitlines()
    assert _value(argv, "-g", "--gsize") == "hs"
    assert int(_value(argv, "--extsize")) == 147
    assert float(_value(argv, "-q", "--qvalue")) == 0.01


def test_macs3_errors(tmp_path, monkeypatch):
    bed = hichip.write_bed(_ends_loci(), str(tmp_path / "e.bed"))
    with pytest.raises(RuntimeError):
        hichip.macs3(bed, "x", str(tmp_path / "o"), exe="no-such-macs3-program-here")
    exe = _fake_macs3(tmp_path / "bin", tmp_path / "argv.txt", exit_code=3, stderr="boom-from-macs3")
    monkeypatch.setenv("PATH", str(tmp_path / "bin") + os.pathsep + os.environ.get("PATH", ""))
    with pytest.raises(RuntimeError, match=re.escape("boom-from-macs3")):
        hichip.macs3(bed, "x", str(tmp_path / "o"), exe=exe)

"""genomeblocks.bam (page 09): pileups and BAM -> bigWig on a small BAM written with pysam,
against a brute-force walk of each read's CIGAR under the page's flag, extension and pair rules."""
import pathlib
import sys
import types

import numpy as np
import pytest

pysam = pytest.importorskip("pysam")

from genomeblocks import Locus, Loci  # noqa: E402
from genomeblocks import bam  # noqa: E402

LENGTHS = {"chr1": 1000, "chr2": 300, "chr3": 200}          # chr3 holds no read
BASES = "ACGT"

#: name, chrom, 0-based pos, CIGAR, flag; optional mapq, low-quality query positions, mate pos, tlen
READS = [
    dict(name="f1", chrom="chr1", pos=10, cigar="20M", flag=0, n_at=3),        # an N base at query 3
    dict(name="f2", chrom="chr1", pos=15, cigar="10M5D10M", flag=0),            # deletion
    dict(name="f3", chrom="chr1", pos=40, cigar="10M30N10M", flag=16),          # intron, reverse
    dict(name="f4", chrom="chr1", pos=50, cigar="3S17M", flag=0, low={5: 14, 6: 15, 7: 2}),
    dict(name="f5", chrom="chr1", pos=60, cigar="10M3I7M", flag=16),            # insertion, reverse
    dict(name="dup", chrom="chr1", pos=100, cigar="20M", flag=0x400),
    dict(name="sec", chrom="chr1", pos=100, cigar="20M", flag=0x100),
    dict(name="qcf", chrom="chr1", pos=100, cigar="20M", flag=0x200),
    dict(name="sup", chrom="chr1", pos=110, cigar="20M", flag=0x800),
    dict(name="lowmq", chrom="chr1", pos=120, cigar="20M", flag=0, mapq=5),
    dict(name="unm", chrom="chr1", pos=130, cigar=None, flag=0x4, qlen=20),
    dict(name="pp", chrom="chr1", pos=200, cigar="20M", flag=99, mpos=330, tlen=150),    # proper pair
    dict(name="pp", chrom="chr1", pos=330, cigar="20M", flag=147, mpos=200, tlen=-150),
    dict(name="np", chrom="chr1", pos=400, cigar="20M", flag=73, mpos=400, tlen=0),      # mate unmapped
    dict(name="long", chrom="chr1", pos=500, cigar="80M", flag=0),
    dict(name="r700", chrom="chr1", pos=700, cigar="20M", flag=16),
    dict(name="c2a", chrom="chr2", pos=5, cigar="20M", flag=0),
    dict(name="c2b", chrom="chr2", pos=275, cigar="20M", flag=16),
]
EXCLUDE = 0x4 | 0x100 | 0x200 | 0x800
PILEUP_SKIP = 0x4 | 0x100 | 0x200 | 0x400                   # pysam count_coverage read_callback="all"


def _cigar_ops(cigar):
    ops, num = [], ""
    for ch in cigar:
        if ch.isdigit():
            num += ch
        else:
            ops.append((ch, int(num)))
            num = ""
    return ops


def _qlen(r):
    if r["cigar"] is None:
        return r["qlen"]
    return sum(n for op, n in _cigar_ops(r["cigar"]) if op in "MIS=X")


def _seq(i, r):
    s = [BASES[(i + k * 3 + k // 4) % 4] for k in range(_qlen(r))]
    if "n_at" in r:
        s[r["n_at"]] = "N"
    return "".join(s)


def _quals(r):
    q = [30] * _qlen(r)
    for k, v in r.get("low", {}).items():
        q[k] = v
    return q


def _aligned(r):
    """(query pos, reference pos) of every aligned base (M, =, X)."""
    out, q, p = [], 0, r["pos"]
    for op, n in _cigar_ops(r["cigar"]):
        if op in "M=X":
            out += [(q + k, p + k) for k in range(n)]
            q, p = q + n, p + n
        elif op in "IS":
            q += n
        elif op in "DN":
            p += n
    return out


def _blocks(r):
    """Reference blocks of the read, split at D and N."""
    out, p = [], r["pos"]
    for op, n in _cigar_ops(r["cigar"]):
        if op in "M=X":
            if out and out[-1][1] == p:
                out[-1] = (out[-1][0], p + n)
            else:
                out.append((p, p + n))
            p += n
        elif op in "DN":
            p += n
    return out


def _ref_end(r):
    return _blocks(r)[-1][1]


@pytest.fixture(scope="module")
def bams(tmp_path_factory):
    d = tmp_path_factory.mktemp("bam")
    header = {"HD": {"VN": "1.6", "SO": "coordinate"},
              "SQ": [{"SN": c, "LN": n} for c, n in LENGTHS.items()]}
    tid = {c: i for i, c in enumerate(LENGTHS)}
    paths = {}
    for name in ("reads.bam", "noindex.bam"):
        path = str(d / name)
        with pysam.AlignmentFile(path, "wb", header=header) as out:
            for i, r in enumerate(READS):
                a = pysam.AlignedSegment(out.header)
                a.query_name = r["name"]
                a.query_sequence = _seq(i, r)
                a.flag = r["flag"]
                a.reference_id = tid[r["chrom"]]
                a.reference_start = r["pos"]
                a.mapping_quality = r.get("mapq", 30)
                if r["cigar"] is not None:
                    a.cigarstring = r["cigar"]
                if "mpos" in r:
                    a.next_reference_id = tid[r["chrom"]]
                    a.next_reference_start = r["mpos"]
                    a.template_length = r["tlen"]
                else:
                    a.next_reference_id = -1
                    a.next_reference_start = -1
                a.query_qualities = pysam.qualitystring_to_array("".join(chr(q + 33) for q in _quals(r)))
                out.write(a)
        paths[name] = path
    pysam.index(paths["reads.bam"])
    fa = d / "ref.fa"
    fa.write_text(">chr1\n" + "acgtACGTnn" * 6 + "\n>chr2\nGGGCCC\n")
    return {"bam": paths["reads.bam"], "noindex": paths["noindex.bam"], "fasta": str(fa)}


# ── brute force ───────────────────────────────────────────────────────────────

def _pileup_ref(chrom, start, end, min_baseq=15):
    out = np.zeros((4, end - start), np.int64)
    for i, r in enumerate(READS):
        if r["chrom"] != chrom or r["flag"] & PILEUP_SKIP:
            continue
        seq, qual = _seq(i, r), _quals(r)
        for q, p in _aligned(r):
            if start <= p < end and qual[q] >= min_baseq and seq[q] in BASES:
                out[BASES.index(seq[q]), p - start] += 1
    return out


def _kept(min_mapq=0, ignore_duplicates=False, exclude=EXCLUDE, chroms=None):
    keep = []
    for r in READS:
        if r["flag"] & exclude or r.get("mapq", 30) < min_mapq:
            continue
        if ignore_duplicates and r["flag"] & 0x400:
            continue
        if chroms is not None and r["chrom"] not in chroms:
            continue
        keep.append(r)
    return keep


def _intervals(r, extend):
    """The reference intervals one read (or fragment) covers; None for the second mate of a
    proper pair under extend="pairs" (the pair counts once)."""
    rs, re_ = r["pos"], _ref_end(r)
    if extend is None:
        return _blocks(r)
    if extend == "pairs":
        if r["flag"] & 0x1 and r["flag"] & 0x2:
            if r["tlen"] <= 0:
                return None
            a = min(rs, r["mpos"])
            return [(a, a + abs(r["tlen"]))]
        return [(rs, re_)]
    if re_ - rs >= extend:
        return [(rs, re_)]
    return [(re_ - extend, re_)] if r["flag"] & 0x10 else [(rs, rs + extend)]


def _depth_ref(extend=None, bin_size=1, **filters):
    """{chrom: per-base expected value (0 without reads)} for the chromosomes written."""
    chroms = filters.get("chroms") or list(LENGTHS)
    out = {}
    for c in chroms:
        n = LENGTHS[c]
        per_read = []
        for r in _kept(**filters):
            if r["chrom"] != c:
                continue
            iv = _intervals(r, extend)
            if iv is not None:
                per_read.append(iv)
        if bin_size == 1:
            d = np.zeros(n)
            for iv in per_read:
                for a, b in iv:
                    d[max(a, 0):min(b, n)] += 1
        else:
            nb = -(-n // bin_size)
            counts = np.zeros(nb)
            for iv in per_read:
                hit = set()
                for a, b in iv:
                    hit.update(range(a // bin_size, (b - 1) // bin_size + 1))
                for k in hit:
                    counts[k] += 1
            d = np.repeat(counts, bin_size)[:n]
        out[c] = d
    return out


def _read_bigwig(path, chroms):
    import pybigtools
    bw = pybigtools.open(str(path), "r")
    try:
        have = bw.chroms()
        out = {}
        for c in chroms:
            v = np.full(LENGTHS[c], np.nan)
            if c in have:
                for s, e, x in bw.records(c):
                    v[s:e] = x
            out[c] = v
        return out
    finally:
        bw.close()


def _assert_track(got, want, rtol=1e-6):
    assert set(got) == set(want)
    for c in want:
        np.testing.assert_allclose(np.nan_to_num(got[c]), want[c], rtol=rtol, err_msg=c)
        assert np.all(np.isnan(got[c][want[c] == 0])), f"{c}: bases without reads must hold no data"


# ── constants ─────────────────────────────────────────────────────────────────

def test_module_constants():
    assert tuple(bam.BASES) == ("A", "C", "G", "T")
    assert bam.EXCLUDE == 0x4 | 0x100 | 0x200 | 0x800
    assert tuple(bam.NORMALIZE) == (None, "CPM", "RPKM", "BPM", "RPGC")


# ── pileup_counts / coverage ─────────────────────────────────────────────────

@pytest.mark.parametrize("min_baseq", [0, 15, 16, 31])
def test_pileup_counts_matches_brute_force(bams, min_baseq):
    got = bam.pileup_counts(bams["bam"], "chr1", 0, 1000, min_baseq=min_baseq)
    assert got.shape == (4, 1000) and got.dtype == np.int64
    np.testing.assert_array_equal(got, _pileup_ref("chr1", 0, 1000, min_baseq))


def test_pileup_counts_default_and_hand_checks(bams):
    got = bam.pileup_counts(bams["bam"], "chr1", 0, 1000)
    np.testing.assert_array_equal(got, _pileup_ref("chr1", 0, 1000, 15))
    depth = got.sum(axis=0)
    # deletion of f2 at [25, 30): only f1 covers it; f1's N base at 13 is not counted, and f2
    # does not start until 15
    assert depth[25:30].tolist() == [1] * 5
    assert depth[12] == 1 and depth[13] == 0
    # duplicate, secondary and QC-fail reads are out; the supplementary read and low mapq are in
    assert depth[100:110].tolist() == [0] * 10
    assert depth[110:120].tolist() == [1] * 10
    assert depth[120:130].tolist() == [2] * 10
    assert depth[130:140].tolist() == [1] * 10
    # f4 alone covers 51-54 (f3 is in its intron): query 5 (quality 14) at 52 and query 7
    # (quality 2) at 54 are skipped at the default threshold; query 6 (quality 15) at 53 counts
    assert depth[51:55].tolist() == [1, 0, 1, 0]


def test_pileup_counts_window_off_the_contig(bams):
    got = bam.pileup_counts(bams["bam"], "chr2", 250, 320)
    assert got.shape == (4, 70)
    np.testing.assert_array_equal(got, _pileup_ref("chr2", 250, 320))
    assert got[:, 50:].sum() == 0 and got[:, 25:45].sum() == 20
    np.testing.assert_array_equal(bam.pileup_counts(bams["bam"], "chr2", 400, 420), np.zeros((4, 20)))


def test_pileup_counts_path_kinds_and_open_file(bams):
    want = _pileup_ref("chr1", 0, 200)
    np.testing.assert_array_equal(bam.pileup_counts(pathlib.Path(bams["bam"]), "chr1", 0, 200), want)
    af = pysam.AlignmentFile(bams["bam"])
    try:
        np.testing.assert_array_equal(bam.pileup_counts(af, "chr1", 0, 200), want)
        assert af.is_open                                         # an open file is left open
        np.testing.assert_array_equal(bam.coverage(af, "chr1:0-200"), want.sum(axis=0))
        assert af.is_open
    finally:
        af.close()


def test_pileup_counts_contig_errors(bams):
    with pytest.raises(ValueError):
        bam.pileup_counts(bams["bam"], "chrX", 0, 10)
    with pytest.raises(ValueError, match="rename_chroms"):
        bam.pileup_counts(bams["bam"], "1", 0, 10)               # Ensembl name, UCSC BAM


def test_coverage_is_the_column_sum(bams):
    want = _pileup_ref("chr1", 10, 90).sum(axis=0)
    loci = Loci.from_records([("chr1", 10, 90)])
    for region in ("chr1:10-90", Locus("chr1", 10, 90), loci[0]):
        got = bam.coverage(bams["bam"], region)
        assert got.dtype == np.int64 and got.shape == (80,)
        np.testing.assert_array_equal(got, want)
    np.testing.assert_array_equal(bam.coverage(bams["bam"], "chr1:0-1000", min_baseq=0),
                                  _pileup_ref("chr1", 0, 1000, 0).sum(axis=0))
    np.testing.assert_array_equal(bam.coverage(bams["bam"], "chr2:250-320"),
                                  _pileup_ref("chr2", 250, 320).sum(axis=0))


def test_coverage_region_errors(bams):
    with pytest.raises(ValueError):
        bam.coverage(bams["bam"], "chr1:abc-def")
    with pytest.raises((TypeError, ValueError)):
        bam.coverage(bams["bam"], ("chr1", 10, 90))
    with pytest.raises((TypeError, ValueError)):
        bam.coverage(bams["bam"], ["chr1", 10, 90])
    with pytest.raises((TypeError, ValueError)):
        bam.coverage(bams["bam"], types.SimpleNamespace(chrom="chr1", start=10, end=90))
    with pytest.raises(ValueError):
        bam.coverage(bams["bam"], "chrX:0-10")
    with pytest.raises(ValueError, match="rename_chroms"):
        bam.coverage(bams["bam"], "1:0-10")


def test_pysam_missing_raises_import_error_with_install_hint(bams, monkeypatch):
    monkeypatch.setitem(sys.modules, "pysam", None)
    with pytest.raises(ImportError, match="install"):
        bam.pileup_counts(bams["bam"], "chr1", 0, 10)


# ── reference_seq ─────────────────────────────────────────────────────────────

def test_reference_seq_dict_path_and_source(bams):
    from genomeblocks.backends.fasta import open_fasta
    ref = {"chr1": "acgtACGTnn" * 6, "chr2": "GGGCCC"}
    src = open_fasta(bams["fasta"])
    try:
        for fasta in (ref, bams["fasta"], pathlib.Path(bams["fasta"]), src):
            assert bam.reference_seq(fasta, "chr1", 2, 6) == "GTAC"
            assert bam.reference_seq(fasta, "chr1", 0, 10) == "ACGTACGTNN"
            assert bam.reference_seq(fasta, "chr2", 4, 9) == "CCNNN"          # padded past the end
            assert bam.reference_seq(fasta, "chr2", 6, 8) == ""               # wholly off the contig
            assert bam.reference_seq(fasta, "chr2", 20, 25) == ""
        # a given source is left open
        assert bam.reference_seq(src, "chr2", 0, 3) == "GGG"
    finally:
        src.close()


def test_reference_seq_contig_errors(bams):
    ref = {"chr1": "ACGT" * 5}
    with pytest.raises(ValueError):
        bam.reference_seq(ref, "chrX", 0, 4)
    with pytest.raises(ValueError, match="rename_chroms"):
        bam.reference_seq(ref, "1", 0, 4)
    with pytest.raises(ValueError, match="rename_chroms"):
        bam.reference_seq(bams["fasta"], "2", 0, 4)


# ── bam_to_bigwig ─────────────────────────────────────────────────────────────

def test_bam_to_bigwig_per_base_depth_over_aligned_blocks(bams, tmp_path):
    path = str(tmp_path / "d.bw")
    assert bam.bam_to_bigwig(bams["bam"], path) == path
    got = _read_bigwig(path, LENGTHS)
    want = _depth_ref()
    _assert_track(got, want)
    # hand checks: f2's deletion [25, 30) and f3's intron [50, 80) hold only other reads;
    # the supplementary read (110) is out, the duplicate (100) and the low-mapq read (120) are in
    assert want["chr1"][25:30].tolist() == [1] * 5
    assert want["chr1"][100:110].tolist() == [1] * 10 and want["chr1"][110:120].tolist() == [1] * 10
    np.testing.assert_array_equal(np.nan_to_num(got["chr1"][25:30]), [1] * 5)


def test_bam_to_bigwig_filters(bams, tmp_path):
    for kw in (dict(min_mapq=10), dict(ignore_duplicates=True), dict(exclude=EXCLUDE & ~0x800),
               dict(chroms="chr2"), dict(chroms=["chr1", "chr3"])):
        path = str(tmp_path / "f.bw")
        bam.bam_to_bigwig(bams["bam"], path, **kw)
        filt = dict(kw)
        if isinstance(filt.get("chroms"), str):
            filt["chroms"] = [filt["chroms"]]
        want = _depth_ref(**filt)
        got = _read_bigwig(path, want)
        _assert_track(got, want)
    # chromosomes not written hold nothing
    path = str(tmp_path / "c2.bw")
    bam.bam_to_bigwig(bams["bam"], path, chroms="chr2")
    assert np.all(np.isnan(_read_bigwig(path, ["chr1"])["chr1"]))


def test_bam_to_bigwig_bins_count_each_read_once(bams, tmp_path):
    for b in (50, 7, 1000):
        path = str(tmp_path / f"b{b}.bw")
        bam.bam_to_bigwig(bams["bam"], path, bin_size=b)
        _assert_track(_read_bigwig(path, LENGTHS), _depth_ref(bin_size=b))
    # hand check, bin 50: bin [0, 50) holds f1, f2 and f3 once each (f2's two blocks, one read)
    assert _depth_ref(bin_size=50)["chr1"][0] == 3


def test_bam_to_bigwig_extend_int(bams, tmp_path):
    path = str(tmp_path / "e.bw")
    bam.bam_to_bigwig(bams["bam"], path, extend=60)
    want = _depth_ref(extend=60)
    _assert_track(_read_bigwig(path, LENGTHS), want)
    # forward f1 covers [10, 70); reverse f3 covers [30, 90); the 80-bp read keeps its span
    assert want["chr1"][575:580].tolist() == [1] * 5 and want["chr1"][580] == 0


def test_bam_to_bigwig_extend_pairs(bams, tmp_path):
    path = str(tmp_path / "p.bw")
    bam.bam_to_bigwig(bams["bam"], path, extend="pairs")
    want = _depth_ref(extend="pairs")
    _assert_track(_read_bigwig(path, LENGTHS), want)
    # the proper pair once over [200, 350); f3's span [40, 90) includes its intron
    assert want["chr1"][200:350].tolist() == [1] * 150
    assert want["chr1"][55] >= 1 and want["chr1"][77:80].tolist() == [1, 1, 1]


def test_bam_to_bigwig_normalisations(bams, tmp_path):
    depth = _depth_ref()
    n_reads = len(_kept())                                        # 14 reads pass the default filters
    assert n_reads == 14
    total = sum(d.sum() for d in depth.values())
    cases = {
        "CPM": {c: d * 1e6 / n_reads for c, d in depth.items()},
        "RPKM": {c: d * 1e6 / n_reads / (1 / 1000) for c, d in depth.items()},
        "BPM": {c: d * 1e6 / total for c, d in depth.items()},
    }
    for norm, want in cases.items():
        path = str(tmp_path / f"{norm}.bw")
        bam.bam_to_bigwig(bams["bam"], path, normalize=norm)
        _assert_track(_read_bigwig(path, LENGTHS), want)
    # per bin of 50: RPKM divides by 0.05 kb
    path = str(tmp_path / "rpkm50.bw")
    bam.bam_to_bigwig(bams["bam"], path, normalize="RPKM", bin_size=50)
    want = {c: d * 1e6 / n_reads / 0.05 for c, d in _depth_ref(bin_size=50).items()}
    _assert_track(_read_bigwig(path, LENGTHS), want)
    # reads counted are those on the chromosomes written
    path = str(tmp_path / "cpm1.bw")
    bam.bam_to_bigwig(bams["bam"], path, normalize="CPM", chroms=["chr1"])
    n1 = len(_kept(chroms=["chr1"]))
    assert n1 == 12
    want = {"chr1": _depth_ref(chroms=["chr1"])["chr1"] * 1e6 / n1}
    _assert_track(_read_bigwig(path, ["chr1"]), want)
    # RPGC with every read extended to 60 bp: 1x coverage = egs / (reads x 60)
    path = str(tmp_path / "rpgc.bw")
    bam.bam_to_bigwig(bams["bam"], path, normalize="RPGC", effective_genome_size=1500, extend=60)
    want = {c: d * 1500 / (n_reads * 60) for c, d in _depth_ref(extend=60).items()}
    _assert_track(_read_bigwig(path, LENGTHS), want)


def test_bam_to_bigwig_workers_and_progress(bams, tmp_path):
    one, two = str(tmp_path / "w1.bw"), str(tmp_path / "w2.bw")
    calls = []
    bam.bam_to_bigwig(bams["bam"], one, workers=1, progress=lambda done, total: calls.append((done, total)))
    bam.bam_to_bigwig(bams["bam"], two, workers=2)
    a, b = _read_bigwig(one, LENGTHS), _read_bigwig(two, LENGTHS)
    for c in LENGTHS:
        np.testing.assert_array_equal(a[c], b[c])
    _assert_track(a, _depth_ref())
    assert calls and calls[-1] == (3, 3)
    assert all(t == 3 for _, t in calls)
    assert [d for d, _ in calls] == sorted(d for d, _ in calls)
    calls.clear()
    bam.bam_to_bigwig(bams["bam"], one, chroms=["chr1", "chr2"], workers=1,
                      progress=lambda done, total: calls.append((done, total)))
    assert calls[-1] == (2, 2)


def test_bam_to_bigwig_errors(bams, tmp_path):
    out = str(tmp_path / "x.bw")
    for kw in (dict(normalize="TPM"), dict(normalize="RPGC"), dict(extend=0), dict(extend=-10),
               dict(extend="fragments"), dict(bin_size=0), dict(chroms="chrX"),
               dict(chroms="chr3", normalize="CPM"), dict(chroms=["chr3"], normalize="RPKM"),
               dict(chroms="chr3", normalize="RPGC", effective_genome_size=1000)):
        with pytest.raises(ValueError):
            bam.bam_to_bigwig(bams["bam"], out, **kw)
    with pytest.raises(ValueError):
        bam.bam_to_bigwig(bams["noindex"], out)
    with pytest.raises(ValueError, match="chr1"):
        bam.bam_to_bigwig(bams["bam"], out, chroms="1")           # the BAM's style is named

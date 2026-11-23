"""genomeblocks.se (page 09): the knee of ranked scores, stitching by the gap rule, and
ROSE-style super-enhancers scored against a brute-force sum of the fixture bigWigs."""
import warnings

import numpy as np
import pandas as pd
import pytest

from genomeblocks import Genes, Genome, Loci
from genomeblocks import se

from conftest import CHROM_SIZES


# ── knee ──────────────────────────────────────────────────────────────────────

#: a curve with one sharp knee: 17 slowly rising values, then three far above them
KNEE_A = np.r_[np.linspace(1.0, 1.16, 17), 100.0, 200.0, 300.0]
#: 120 values (smoothed: 50 or more points), ten of them far above the rest
KNEE_B = np.r_[np.linspace(1, 2, 110), np.linspace(50, 100, 10)]


def _desc_order(v):
    """Indices of the positive values, descending by value, stable."""
    pos = [i for i in range(len(v)) if v[i] > 0]
    return np.array(sorted(pos, key=lambda i: -v[i]), dtype=np.int64)


def _asc_order(v):
    pos = [i for i in range(len(v)) if v[i] > 0]
    return np.array(sorted(pos, key=lambda i: v[i]), dtype=np.int64)


def test_knee_clear_curve_reference_values():
    # Literal cutoffs from the reference implementation the page names (se.py:22-41 of 2.0.1):
    #   scratch/gbpy scratch/v2src -c "import numpy as np, genomeblocks.se as se;
    #       print(se.knee(np.r_[np.linspace(1.0,1.16,17),100.,200.,300.])[0],
    #             se.knee(np.r_[np.linspace(1,2,110),np.linspace(50,100,10)])[0])"   ->  4 16
    # (both unchanged under 1e-6 relative noise on the values).
    with warnings.catch_warnings():
        warnings.simplefilter("error", UserWarning)        # a curve with a knee does not warn
        cut_a, order_a = se.knee(KNEE_A)
        cut_b, order_b = se.knee(KNEE_B)
    assert cut_a == 4
    assert cut_b == 16
    assert order_a.dtype == np.int64 and order_b.dtype == np.int64
    np.testing.assert_array_equal(order_a, _desc_order(KNEE_A))
    np.testing.assert_array_equal(order_b, _desc_order(KNEE_B))


def test_knee_only_positive_values_take_part_and_order_is_stable():
    # The positive values of `v` are KNEE_A shuffled; zeros, negatives and a tie are mixed in.
    rng = np.random.default_rng(3)
    a = KNEE_A[rng.permutation(len(KNEE_A))]
    v = np.r_[0.0, a[:7], -5.0, a[7:12], 0.0, a[12:], -1.0, a[3]]   # a[3] again: a tie
    cut, order = se.knee(v)
    pos = np.flatnonzero(v > 0)
    ref_cut, _ = se.knee(np.r_[KNEE_A, a[3]])                      # same positive multiset
    assert cut == ref_cut
    np.testing.assert_array_equal(order, _desc_order(v))
    assert set(order.tolist()) == set(pos.tolist())
    # ties keep index order: the repeated value's two indices are in ascending order
    tie = np.flatnonzero(v == a[3])
    where = [int(np.flatnonzero(order == i)[0]) for i in tie]
    assert where == sorted(where)


def test_knee_descending_false_is_the_reflected_rule():
    # c = min + max of the positive values; knee(v, descending=False) runs the rule on c - v.
    # v = 101 - KNEE_B, shuffled: min + max = 101, so c - v is KNEE_B (literal cutoff 16 above).
    perm = np.random.default_rng(5).permutation(len(KNEE_B))
    v = (101.0 - KNEE_B)[perm]
    c = v.min() + v.max()
    with warnings.catch_warnings():
        warnings.simplefilter("error", UserWarning)
        cut, order = se.knee(v, descending=False)
    ref_cut, _ = se.knee(c - v)
    assert cut == ref_cut == 16
    np.testing.assert_array_equal(order, _asc_order(v))
    # the 16 values below the knee are the 16 smallest
    assert set(order[:16].tolist()) == set(np.argsort(v, kind="stable")[:16].tolist())
    # mirrored KNEE_A: 301 - KNEE_A reflects back onto KNEE_A, so its low-end knee holds the
    # three smallest values plus the knee point, as the high-end knee of KNEE_A (literal 4 above)
    low = 301.0 - KNEE_A
    with warnings.catch_warnings():
        warnings.simplefilter("error", UserWarning)
        cut_low, order_low = se.knee(low, descending=False)
    assert cut_low == 4
    np.testing.assert_array_equal(order_low, _asc_order(low))
    assert set(order_low[:4].tolist()) == {19, 18, 17, 16}


@pytest.mark.parametrize("values, n_pos", [([5, 3], 2), ([0, -1, 4], 1), ([], 0), ([0.0, -2.0], 0)])
def test_knee_fewer_than_three_positive_values_warns(values, n_pos):
    with pytest.warns(UserWarning):
        cut, order = se.knee(values)
    assert cut == n_pos == len(order)
    assert order.dtype == np.int64
    np.testing.assert_array_equal(order, _desc_order(np.asarray(values, float)))


def test_knee_flat_curve_warns_and_returns_zero():
    with pytest.warns(UserWarning):
        cut, order = se.knee([2.0] * 5 + [0.0])
    assert cut == 0
    np.testing.assert_array_equal(order, np.arange(5))


def test_knee_curve_on_the_diagonal_warns():
    # max(xn - yn_s) < 0.05 for a straight line; the cutoff is what the rule gives:
    # 94 (change log 09, se.knee, "[run] knee(np.arange(1, 101)) -> (94, ...)").
    with pytest.warns(UserWarning):
        cut, order = se.knee(np.arange(1, 101))
    assert cut == 94
    np.testing.assert_array_equal(order, np.arange(99, -1, -1))


def test_knee_descending_false_warns_like_descending_true():
    with pytest.warns(UserWarning):
        cut, order = se.knee([5, 3], descending=False)
    assert cut == 2
    np.testing.assert_array_equal(order, [1, 0])


# ── stitch_peaks ──────────────────────────────────────────────────────────────

def _stitch_ref(rows, stitch):
    """Clusters of peaks whose gap (next start - running end) is at most `stitch`, per chromosome:
    (chrom, first start, max end, n_peaks), chromosomes in natural order."""
    out = []
    for chrom in sorted({r[0] for r in rows}, key=lambda c: (len(c), c)):
        iv = sorted((r[1], r[2]) for r in rows if r[0] == chrom)
        s, e, n = iv[0][0], iv[0][1], 1
        for a, b in iv[1:]:
            if a - e <= stitch:
                e, n = max(e, b), n + 1
            else:
                out.append((chrom, s, e, n))
                s, e, n = a, b, 1
        out.append((chrom, s, e, n))
    return out


def _as_tuples(L):
    return list(zip(L.chroms.tolist(), L.starts.tolist(), L.ends.tolist(), L["n_peaks"].tolist()))


def test_stitch_peaks_gap_rule_hand_computed():
    rows = [("chr1", 5000, 5100, "+"), ("chr1", 100, 200, "-"), ("chr1", 400, 500, "+"),
            ("chr1", 701, 800, "."), ("chr2", 50, 60, "+"), ("chr1", 1000, 1100, "-"),
            ("chr1", 1300, 1400, "+")]
    # stitch 200: gaps 200 (merged: at most stitch), 201 (split), 200, 200, 3600
    L = Loci.from_records(rows)
    out = se.stitch_peaks(L, stitch=200)
    assert _as_tuples(out) == [("chr1", 100, 500, 2), ("chr1", 701, 1400, 3),
                               ("chr1", 5000, 5100, 1), ("chr2", 50, 60, 1)]
    assert _as_tuples(out) == _stitch_ref(rows, 200)
    assert out["n_peaks"].dtype == np.int64
    assert out.genome is L.genome
    assert out.is_sorted
    assert (out.strands == 0).all()                       # unstranded result
    assert list(out.cols) == ["n_peaks"]


def test_stitch_peaks_at_a_chromosome_start_and_sharing_an_end():
    # Two peaks near position 0 that share an end; two more that share an end at the
    # chromosome's last base (the Genome holds sizes, so ends clip there).
    g = Genome(sizes={"chr1": 3000})
    rows = [("chr1", 10, 100), ("chr1", 30, 100), ("chr1", 2500, 3000), ("chr1", 2600, 3000)]
    L = Loci.from_records(rows, genome=g)
    out = se.stitch_peaks(L, stitch=1000)
    assert _as_tuples(out) == [("chr1", 10, 100, 2), ("chr1", 2500, 3000, 2)]
    # sharing an end away from the edges, with a gap small enough to keep them apart from the rest
    rows = [("chr1", 100, 200), ("chr1", 150, 200), ("chr1", 400, 450)]
    out = se.stitch_peaks(Loci.from_records(rows), stitch=20)
    assert _as_tuples(out) == [("chr1", 100, 200, 2), ("chr1", 400, 450, 1)]
    # a peak at position 0 and one book-ended to it
    out = se.stitch_peaks(Loci.from_records([("chr1", 0, 50), ("chr1", 50, 80)]), stitch=0)
    assert _as_tuples(out) == [("chr1", 0, 80, 2)]


def test_stitch_peaks_single_peak_and_default_stitch():
    out = se.stitch_peaks(Loci.from_records([("chr1", 300, 400, "-")]))
    assert _as_tuples(out) == [("chr1", 300, 400, 1)]
    assert out.strands.tolist() == [0]
    # default stitch 12_500: gap 12_500 merges, 12_501 does not
    rows = [("chr1", 0, 100), ("chr1", 12_600, 12_700), ("chr1", 25_201, 25_300)]
    assert _as_tuples(se.stitch_peaks(Loci.from_records(rows))) == [("chr1", 0, 12_700, 2),
                                                                     ("chr1", 25_201, 25_300, 1)]


def test_stitch_peaks_random_tables_match_the_gap_rule():
    # Peaks overlap and touch but none lies inside another, so "its last peak's end" is the
    # largest end of the cluster under every reading of the page.
    rng = np.random.default_rng(7)
    for _ in range(5):
        rows = []
        for chrom in ("chr1", "chr2"):
            last_end = -1
            for s in np.unique(rng.integers(0, 50_000, 40)).tolist():
                e = s + int(rng.integers(1, 400))
                if e > last_end:
                    rows.append((chrom, s, e))
                    last_end = e
        L = Loci.from_records(rows[::-1])
        for stitch in (0, 500, 2_000):
            assert _as_tuples(se.stitch_peaks(L, stitch=stitch)) == _stitch_ref(rows, stitch)


def test_stitch_peaks_empty_table():
    out = se.stitch_peaks(Loci(genome=Genome(["chr1"])))
    assert isinstance(out, Loci) and len(out) == 0


def test_stitch_peaks_leaves_peaks_unchanged():
    L = Loci.from_records([("chr1", 100, 200, "+"), ("chr1", 250, 300, "-")])
    L["score"] = np.array([1.0, 2.0])
    before = (L.starts.copy(), L.ends.copy(), L.strands.copy(), list(L.cols))
    se.stitch_peaks(L, stitch=100)
    np.testing.assert_array_equal(L.starts, before[0])
    np.testing.assert_array_equal(L.ends, before[1])
    np.testing.assert_array_equal(L.strands, before[2])
    assert list(L.cols) == before[3]


@pytest.mark.parametrize("bad", [
    pd.DataFrame({"chrom": ["chr1"], "start": [0], "end": [10]}),
    [("chr1", 0, 10)],
    "chr1:0-10",
])
def test_stitch_peaks_needs_a_loci(bad):
    with pytest.raises(TypeError, match="Loci"):
        se.stitch_peaks(bad)


# ── call_se: brute-force scores over the fixture bigWigs ─────────────────────

def _fixture_tracks():
    """{chrom: per-base float64 values, 0 without data} of signal.bw and signal2.bw, rebuilt from
    conftest's records (one default_rng(0), signal.bw first; bigWigs store float32). signal.bw
    has no record on chr2, so pybigtools writes no chr2 entry: its chr2 bases read 0."""
    rng = np.random.default_rng(0)
    v1 = rng.uniform(1, 10, 199)
    v2 = rng.uniform(1, 10, 199)
    t1 = {"chr1": np.zeros(CHROM_SIZES["chr1"])}
    t2 = {c: np.zeros(n) for c, n in CHROM_SIZES.items()}
    for s, a, b in zip(range(0, 19_900, 100), v1, v2):
        t1["chr1"][s:s + 50] = np.float32(a)
        t2["chr1"][s:s + 50] = np.float32(b)
    for s in range(0, 7_900, 100):
        t2["chr2"][s:s + 20] = 2.0
    return t1, t2


TRACK1, TRACK2 = _fixture_tracks()


def _sum(track, chrom, a, b):
    v = track.get(chrom)
    return 0.0 if v is None else float(v[a:b].sum())


def _score(chrom, a, b, tracks):
    return float(np.mean([_sum(t, chrom, a, b) for t in tracks]))


def _ranks(scores):
    """1 for the strongest, 0 for a score <= 0 (scores here have no ties)."""
    order = np.argsort(-np.asarray(scores), kind="stable")
    rank = np.zeros(len(scores), np.int64)
    rank[order] = np.arange(1, len(scores) + 1)
    rank[np.asarray(scores) <= 0] = 0
    return rank


#: stitched with stitch=200 into the 14 regions of REGIONS (peaks list, gap rule by hand)
PEAKS = [("chr1", 100, 400), ("chr1", 500, 900),                       # gap 100
         ("chr1", 1500, 1550),
         ("chr1", 2000, 2300), ("chr1", 2500, 2800), ("chr1", 3000, 4500),  # gaps 200, 200
         ("chr1", 4701, 4800),                                           # gap 201: apart
         ("chr1", 5500, 5560), ("chr1", 6000, 6040), ("chr1", 7000, 9500),
         ("chr1", 10000, 10070), ("chr1", 11000, 11030),
         ("chr1", 12000, 13000), ("chr1", 13100, 15000),
         ("chr1", 16000, 16050), ("chr1", 17000, 17020),
         ("chr1", 19900, 19950),                                         # no data on either track
         ("chr2", 100, 180)]                                             # signal2.bw only
REGIONS = [("chr1", 100, 900, 2), ("chr1", 1500, 1550, 1), ("chr1", 2000, 4500, 3),
           ("chr1", 4701, 4800, 1), ("chr1", 5500, 5560, 1), ("chr1", 6000, 6040, 1),
           ("chr1", 7000, 9500, 1), ("chr1", 10000, 10070, 1), ("chr1", 11000, 11030, 1),
           ("chr1", 12000, 15000, 2), ("chr1", 16000, 16050, 1), ("chr1", 17000, 17020, 1),
           ("chr1", 19900, 19950, 1), ("chr2", 100, 180, 1)]
#: Literal from the reference knee (se.py:22-41 of 2.0.1) on the brute-force two-track scores:
#:   scratch/gbpy scratch/v2src -c "import genomeblocks.se as se; print(se.knee(scores)[0])"  -> 5
#: (scores rounded: 2092.56 109.27 7234.04 330.87 193.06 254.87 8367.71 343.35 160.27 8292.04
#:  189.44 60.66 0 20; unchanged under 1e-5 relative noise)
N_SE_TWO_TRACKS = 5


def _call(*args, **kw):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return se.call_se(*args, **kw)


def _cols(L):
    return (list(zip(L.chroms.tolist(), L.starts.tolist(), L.ends.tolist(), L["n_peaks"].tolist())),
            np.asarray(L["score"]), np.asarray(L["rank"]))


def test_call_se_scores_ranks_and_super_enhancers(bw_path, bw2_path):
    peaks = Loci.from_records(PEAKS)
    sel, every = _call(peaks, [bw_path, bw2_path], stitch=200, return_all=True)
    regions, score, rank = _cols(every)
    assert regions == REGIONS
    want = np.array([_score(c, a, b, (TRACK1, TRACK2)) for c, a, b, _ in REGIONS])
    np.testing.assert_allclose(score, want, rtol=1e-6)
    assert score.dtype == np.float64
    assert every["n_peaks"].dtype == np.int64 and every["rank"].dtype == np.int64
    np.testing.assert_array_equal(rank, _ranks(want))
    assert rank[12] == 0                                   # the region without data
    # SEs: the N_SE strongest regions, in genome order, with the same columns
    top = sorted(np.argsort(-want, kind="stable")[:N_SE_TWO_TRACKS].tolist())
    s_regions, s_score, s_rank = _cols(sel)
    assert s_regions == [REGIONS[i] for i in top]
    np.testing.assert_allclose(s_score, want[top], rtol=1e-6)
    np.testing.assert_array_equal(s_rank, _ranks(want)[top])
    assert sorted(s_rank.tolist()) == list(range(1, N_SE_TWO_TRACKS + 1))
    assert sel.genome is peaks.genome and every.genome is peaks.genome
    assert sel.is_sorted and every.is_sorted
    # return_all=False gives the first table alone
    alone = _call(peaks, [bw_path, bw2_path], stitch=200)
    assert isinstance(alone, Loci)
    assert _cols(alone)[0] == s_regions


def test_call_se_single_track_and_dict_tracks(bw_path, bw2_path):
    peaks = Loci.from_records(PEAKS[:16])                 # chr1 only
    _, every = _call(peaks, bw_path, stitch=200, return_all=True)
    want = np.array([_score(c, a, b, (TRACK1,)) for c, a, b, _ in REGIONS[:12]])
    np.testing.assert_allclose(np.asarray(every["score"]), want, rtol=1e-6)
    _, every2 = _call(peaks, {"x": bw_path, "y": bw2_path}, stitch=200, return_all=True)
    want2 = np.array([_score(c, a, b, (TRACK1, TRACK2)) for c, a, b, _ in REGIONS[:12]])
    np.testing.assert_allclose(np.asarray(every2["score"]), want2, rtol=1e-6)


def test_call_se_passes_the_no_knee_warning_on(bw_path):
    # three regions, one without data: two positive scores, so knee warns and keeps both
    peaks = Loci.from_records([("chr1", 0, 50), ("chr1", 1000, 1300), ("chr1", 19_900, 19_950)])
    with pytest.warns(UserWarning):
        sel, every = se.call_se(peaks, bw_path, stitch=100, return_all=True)
    want = np.array([_score("chr1", 0, 50, (TRACK1,)), _score("chr1", 1000, 1300, (TRACK1,)), 0.0])
    np.testing.assert_allclose(np.asarray(every["score"]), want, rtol=1e-6)
    np.testing.assert_array_equal(np.asarray(every["rank"]), [2, 1, 0])
    assert _cols(sel)[0] == [("chr1", 0, 50, 1), ("chr1", 1000, 1300, 1)]


def test_call_se_workers_two_equals_one(bw_path, bw2_path):
    peaks = Loci.from_records(PEAKS)
    one = _call(peaks, [bw_path, bw2_path], stitch=200, return_all=True, workers=1)[1]
    two = _call(peaks, [bw_path, bw2_path], stitch=200, return_all=True, workers=2)[1]
    assert _cols(one)[0] == _cols(two)[0]
    np.testing.assert_allclose(_cols(one)[1], _cols(two)[1], rtol=1e-12)
    np.testing.assert_array_equal(_cols(one)[2], _cols(two)[2])


def test_call_se_verbose_prints_one_line(bw_path, capsys):
    peaks = Loci.from_records(PEAKS[:16])
    _call(peaks, bw_path, stitch=200, workers=1)
    assert capsys.readouterr().out.strip() == ""           # signal's verbose defaults to False
    _call(peaks, bw_path, stitch=200, workers=1, verbose=True)
    lines = [ln for ln in capsys.readouterr().out.splitlines() if ln.strip()]
    assert len(lines) == 1


def test_call_se_empty_input(bw_path):
    empty = Loci(genome=Genome(["chr1"]))
    out = _call(empty, bw_path)
    assert isinstance(out, Loci) and len(out) == 0
    a, b = _call(empty, bw_path, return_all=True)
    assert isinstance(a, Loci) and isinstance(b, Loci) and len(a) == len(b) == 0


def test_call_se_leaves_peaks_unchanged(bw_path):
    peaks = Loci.from_records(PEAKS[:16])
    cols_before = list(peaks.cols)
    starts, ends = peaks.starts.copy(), peaks.ends.copy()
    _call(peaks, bw_path, stitch=200, exclude_tss=0)
    assert list(peaks.cols) == cols_before
    np.testing.assert_array_equal(peaks.starts, starts)
    np.testing.assert_array_equal(peaks.ends, ends)


# ── call_se: ROSE's TSS exclusion on a small Genes ───────────────────────────

def _gtf(genes, chrom="chr1"):
    """GTF text: per gene (id, strand, gene start, gene end, [(transcript id, start, end)...]),
    1-based closed coordinates; one exon per transcript, spanning it."""
    out = []
    for gid, strand, gs, ge, txs in genes:
        attr = f'gene_id "{gid}"; gene_name "{gid}"; gene_type "protein_coding";'
        out.append(f"{chrom}\tx\tgene\t{gs}\t{ge}\t.\t{strand}\t.\t{attr}")
        for tid, ts, te in txs:
            tattr = f'gene_id "{gid}"; transcript_id "{tid}"; gene_name "{gid}"; gene_type "protein_coding";'
            out.append(f"{chrom}\tx\ttranscript\t{ts}\t{te}\t.\t{strand}\t.\t{tattr}")
            out.append(f"{chrom}\tx\texon\t{ts}\t{te}\t.\t{strand}\t.\t{tattr} exon_number \"1\";")
    return "\n".join(out) + "\n"


#: TSSs (0-based): GA 3000 (gene and transcript share it), GB 3100, GC 3149 (- strand);
#: GD 6000 and its second transcript 6200; GE 6300; GG and GH share 11200; GI 11249 (- strand)
TSS_GENES = [("GA", "+", 3001, 3500, [("TA", 3001, 3500)]),
             ("GB", "+", 3101, 3600, [("TB", 3101, 3600)]),
             ("GC", "-", 2501, 3150, [("TC", 2501, 3150)]),
             ("GD", "+", 6001, 7000, [("TD1", 6001, 7000), ("TD2", 6201, 7000)]),
             ("GE", "+", 6301, 6800, [("TE", 6301, 6800)]),
             ("GG", "+", 11201, 11500, [("TG", 11201, 11500)]),
             ("GH", "+", 11201, 11600, [("TH", 11201, 11600)]),
             ("GI", "-", 10801, 11250, [("TI", 10801, 11250)])]
TSS_PEAKS = [("chr1", 2800, 2900), ("chr1", 3200, 3300),        # one region near GA, GB, GC
             ("chr1", 5900, 5950), ("chr1", 6400, 6500),        # one region near GD (two TSSs), GE
             ("chr1", 11000, 11100), ("chr1", 11300, 11400)]    # one region near GG, GH (one TSS), GI


def test_call_se_region_over_tss_of_more_than_two_genes_is_replaced_by_its_peaks(tmp_path, bw_path):
    (tmp_path / "g.gtf").write_text(_gtf(TSS_GENES))
    G = Genes.make(str(tmp_path / "g.gtf"))
    peaks = Loci.from_records(TSS_PEAKS)
    # exclude_tss=20: windows of 41 bp contain no peak, so nothing is dropped before stitching.
    # Region [2800, 3300) overlaps the TSS +/- 50 windows of GA, GB, GC: 3 genes -> its peaks.
    # Region [5900, 6500) overlaps three windows but of two genes (GD twice, GE): kept.
    # Region [11000, 11400) overlaps two windows, one shared by GG and GH, plus GI: 3 genes.
    _, every = _call(peaks, bw_path, stitch=1000, exclude_tss=20, tss=G, return_all=True)
    regions, score, rank = _cols(every)
    assert regions == [("chr1", 2800, 2900, 1), ("chr1", 3200, 3300, 1), ("chr1", 5900, 6500, 2),
                       ("chr1", 11000, 11100, 1), ("chr1", 11300, 11400, 1)]
    want = np.array([_score(c, a, b, (TRACK1,)) for c, a, b, _ in regions])
    np.testing.assert_allclose(score, want, rtol=1e-6)
    np.testing.assert_array_equal(rank, _ranks(want))
    # exclude_tss=0 (the default) ignores tss
    _, plain = _call(peaks, bw_path, stitch=1000, return_all=True)
    _, zero = _call(peaks, bw_path, stitch=1000, exclude_tss=0, tss=G, return_all=True)
    expected = [("chr1", 2800, 3300, 2), ("chr1", 5900, 6500, 2), ("chr1", 11000, 11400, 2)]
    assert _cols(plain)[0] == expected
    assert _cols(zero)[0] == expected


def test_call_se_peaks_inside_tss_windows_are_dropped_before_stitching(tmp_path, bw_path):
    (tmp_path / "g.gtf").write_text(_gtf([("GF", "+", 9001, 9500, [("TF", 9001, 9500)])]))
    G = Genes.make(str(tmp_path / "g.gtf"))
    # GF's TSS is [9000, 9001); exclude_tss=200 gives the window [8800, 9201).
    peaks = Loci.from_records([("chr1", 8000, 8100),
                               ("chr1", 8800, 8850),     # contained (starts at the window start)
                               ("chr1", 9150, 9201),     # contained (ends at the window end)
                               ("chr1", 9100, 9250),     # overlaps but not contained: kept
                               ("chr1", 9800, 9900)])
    _, every = _call(peaks, bw_path, stitch=800, exclude_tss=200, tss=G, return_all=True)
    # without the two dropped peaks the gap 8100 -> 9100 is 1000 > 800: the cluster splits
    assert _cols(every)[0] == [("chr1", 8000, 8100, 1), ("chr1", 9100, 9900, 2)]
    _, plain = _call(peaks, bw_path, stitch=800, return_all=True)
    assert _cols(plain)[0] == [("chr1", 8000, 9900, 5)]


def test_call_se_errors(tmp_path, bw_path):
    peaks = Loci.from_records(PEAKS[:4])
    (tmp_path / "g.gtf").write_text(_gtf(TSS_GENES[:1]))
    G = Genes.make(str(tmp_path / "g.gtf"))
    with pytest.raises(TypeError, match="Loci"):
        se.call_se(peaks.to_pandas(), bw_path)
    with pytest.raises(TypeError, match="Loci"):
        se.call_se([("chr1", 0, 10)], bw_path)
    with pytest.raises(TypeError):
        se.call_se(peaks, bw_path, exclude_tss=100, tss=G.tss)          # a Loci, not a Genes
    with pytest.raises(ValueError):
        se.call_se(peaks, bw_path, exclude_tss=100)                     # no tss
    with pytest.raises(ValueError):
        se.call_se(peaks, bw_path, exclude_tss=-1, tss=G)
    with pytest.raises(TypeError):
        se.call_se(peaks, bw_path, agg="sum")
    with pytest.raises(TypeError):
        se.call_se(peaks, bw_path, agg="mean")


def test_call_se_naming_check(tmp_path, bw_path):
    ens = Loci.from_records([("1", 100, 400), ("1", 500, 900)])
    with pytest.raises(ValueError, match="rename_chroms"):
        se.call_se(ens, bw_path)
    (tmp_path / "g.gtf").write_text(_gtf(TSS_GENES[:1], chrom="1"))
    G = Genes.make(str(tmp_path / "g.gtf"))
    with pytest.raises(ValueError, match="rename_chroms"):
        se.call_se(Loci.from_records(PEAKS[:4]), bw_path, exclude_tss=100, tss=G)

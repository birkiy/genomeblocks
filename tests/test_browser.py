"""The region figure (`browserview.browser`), its numeric twin (`browserview.browser_data`) and the
shareable IGV page (`igv.igv_html`), tested from page 10 of the reference.

Expected values come from the inputs: intervals clipped by hand, gene parts read from the documented
`Genes` tables, arcs from the anchor centres, bigWig bins by brute force from the fixture records under
the bin rule of page 06, BAM counts by walking the reads written in the test.
"""
import base64
import gzip
import re
import shutil
import subprocess
import sys
import warnings

import numpy as np
import pandas as pd
import pytest

import genomeblocks as gb
from genomeblocks import Genes, Locus, Loci, Pairs
from genomeblocks.browserview import browser, browser_data

BASE_COLORS = {"A": "#009600", "C": "#0000ff", "G": "#d17105", "T": "#ff0000", "N": "#b0b0b0"}
LOCI_COLS = ["row", "start", "end"]
PAIRS_COLS = ["pair", "mid_a", "mid_b", "score"]
GENES_COLS = ["gene", "transcript", "lane", "part", "start", "end"]
BW_COLS = ["start", "end", "value"]
BAM_COLS = ["pos", "A", "C", "G", "T", "depth", "ref", "mismatch"]


@pytest.fixture(autouse=True)
def _close_figures():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    yield
    plt.close("all")


@pytest.fixture
def G(gtf_path):
    return Genes.make(gtf_path)


# ── brute-force references ────────────────────────────────────────────────────

def _bw_bins(path, chrom, start, end, n_bins):
    """Bin edges and per-bin means of the file's records under the bin rule of page 06: bin b covers
    [start + floor(n*b/n_bins), start + floor(n*(b+1)/n_bins)); the mean is over bases with data, 0 without."""
    import pybigtools
    r = pybigtools.open(path)
    try:
        recs = list(r.records(chrom)) if chrom in r.chroms() else []
    finally:
        r.close()
    vals = np.full(end - start, np.nan)
    for s, e, v in recs:
        lo, hi = max(s, start), min(e, end)
        if lo < hi:
            vals[lo - start:hi - start] = v
    n = end - start
    edges = start + (n * np.arange(n_bins + 1)) // n_bins
    means = np.zeros(n_bins)
    for b in range(n_bins):
        seg = vals[edges[b] - start:edges[b + 1] - start]
        seg = seg[~np.isnan(seg)]
        means[b] = seg.mean() if seg.size else 0.0
    return edges[:-1], edges[1:], means


def _clipped_rows(L, chrom, start, end):
    """Rows of `L` overlapping [start, end) on `chrom` (no zero-length rows in the inputs), clipped."""
    ch = L.chroms
    rows = np.flatnonzero((ch == chrom) & (L.starts < end) & (L.ends > start))
    return rows, np.maximum(L.starts[rows], start), np.minimum(L.ends[rows], end)


def _gene_parts(G, transcripts):
    """{(transcript row, part, start, end)} of the given transcript rows from the documented tables:
    body = G.spans row G.transcripts.span[k]; exon / cds = G.features rows of links kind 0 / 1."""
    out = set()
    for k in transcripts:
        sp = G.spans[int(G.transcripts.span[k])]
        out.add((k, "body", sp.start, sp.end))
        for kind, part in ((0, "exon"), (1, "cds")):
            for f in G.links.feature[(G.links.transcript == k) & (G.links.kind == kind)]:
                ft = G.features[int(f)]
                out.add((k, part, ft.start, ft.end))
    return out


def _tx(G, tid):
    return int(np.flatnonzero(G.transcripts.transcript_id == tid)[0])


def _gene(G, gid):
    return int(np.flatnonzero(G.genes.gene_id == gid)[0])


def _pairs(records, a, b, cols=None):
    return Pairs(Loci.from_records(records), a, b, cols)


# ── drawn artists read back in data coordinates ──────────────────────────────

class _Shape:
    __slots__ = ("x0", "x1", "y0", "y1", "filled", "fc", "ec", "lw", "path", "trans", "to_data")

    def __init__(self, **kw):
        for k, v in kw.items():
            setattr(self, k, v)

    def contains(self, ax, x, y):
        return self.filled and self.path.contains_point(ax.transData.transform((x, y)), transform=self.trans)

    def top_at(self, x):
        """Highest y (data) where the outline crosses the vertical line at `x`; None when it does not."""
        best = None
        for poly in self.path.to_polygons(self.trans + self.to_data, closed_only=self.filled):
            a, b = poly[:-1], poly[1:]
            m = (np.minimum(a[:, 0], b[:, 0]) <= x) & (x <= np.maximum(a[:, 0], b[:, 0])) & (a[:, 0] != b[:, 0])
            if m.any():
                y = a[m, 1] + (x - a[m, 0]) * (b[m, 1] - a[m, 1]) / (b[m, 0] - a[m, 0])
                best = y.max() if best is None else max(best, y.max())
        return best


def _top_at(shapes, x):
    """Highest outline of `shapes` at `x` (0 when nothing is drawn there)."""
    tops = [t for t in (s.top_at(x) for s in shapes) if t is not None]
    return max(tops) if tops else 0.0


def _shapes(ax):
    """Every path drawn on `ax` (patches, collections, lines) with its extent in data coordinates,
    whether it is filled, its face / edge colour and line width."""
    from matplotlib.collections import LineCollection
    from matplotlib.colors import to_rgba
    from matplotlib.lines import Line2D
    from matplotlib.patches import Patch
    ax.figure.canvas.draw()
    to_data = ax.transData.inverted()
    out = []
    for art in [*ax.patches, *ax.collections, *ax.lines]:
        if not art.get_visible():
            continue
        trans = art.get_transform()
        if isinstance(art, Line2D):
            items = [(art.get_path(), False, None, to_rgba(art.get_color()), art.get_linewidth())]
        elif isinstance(art, Patch):
            fc = to_rgba(art.get_facecolor())
            items = [(art.get_path(), bool(art.get_fill()) and fc[3] > 0, fc, to_rgba(art.get_edgecolor()),
                      art.get_linewidth())]
        else:
            fcs, ecs, lws = art.get_facecolor(), art.get_edgecolor(), np.atleast_1d(art.get_linewidth())
            items = []
            for i, p in enumerate(art.get_paths()):
                fc = tuple(fcs[i % len(fcs)]) if len(fcs) else None
                ec = tuple(ecs[i % len(ecs)]) if len(ecs) else None
                lw = float(lws[i % len(lws)]) if len(lws) else 0.0
                filled = not isinstance(art, LineCollection) and fc is not None and fc[3] > 0
                items.append((p, filled, fc, ec, lw))
        for p, filled, fc, ec, lw in items:
            if len(p.vertices) == 0:
                continue
            ext = p.get_extents(trans + to_data)
            out.append(_Shape(x0=ext.x0, x1=ext.x1, y0=ext.y0, y1=ext.y1, filled=filled, fc=fc, ec=ec,
                              lw=lw, path=p, trans=trans, to_data=to_data))
    return out


def _same_color(a, b):
    """`a` (a colour spec or an RGBA tuple, possibly None) has the RGB of `b`."""
    from matplotlib.colors import to_rgb
    return a is not None and np.allclose(to_rgb(a), to_rgb(b), atol=2e-3)


def _display_y(ax, y):
    return ax.transData.transform((0.0, y))[1]


def _texts(ax):
    """(string, x in data coordinates, colour) of every text drawn inside `ax`."""
    ax.figure.canvas.draw()
    to_data = ax.transData.inverted()
    out = []
    for t in ax.texts:
        x = to_data.transform(t.get_transform().transform(t.get_position()))[0]
        out.append((t.get_text(), x, t.get_color()))
    return out


# ── browser_data: return form ────────────────────────────────────────────────

def test_browser_data_keys_follow_tracks_order_with_sequence_last(cre, pairs, G, bw_path):
    ref = {"chr1": "ACGT" * 5000}
    tracks = {"genes": G, "ATAC": bw_path, "loops": pairs, "CRE": cre}
    D = browser_data("chr1:0-12,000", tracks, bw_n_bins=60, reference=ref)
    assert type(D) is dict and list(D) == ["genes", "ATAC", "loops", "CRE", "_sequence"]
    assert all(isinstance(v, pd.DataFrame) for v in D.values())
    D = browser_data("chr1:0-12,000", tracks, bw_n_bins=60, reference=ref, show_sequence=False)
    assert list(D) == ["genes", "ATAC", "loops", "CRE"]           # no sequence when it is not shown
    D = browser_data("chr1:0-12,000", tracks, bw_n_bins=60)
    assert "_sequence" not in D                                     # nor without a reference


def test_browser_data_region_string_locus_and_locusview_agree(cre, pairs, G, bw_path):
    tracks = {"CRE": cre, "loops": pairs, "genes": G, "ATAC": bw_path}
    a = browser_data("chr1:0-12 kb", tracks, bw_n_bins=24)
    b = browser_data(Locus("chr1", 0, 12_000), tracks, bw_n_bins=24)
    assert list(a) == list(b)
    for k in a:
        pd.testing.assert_frame_equal(a[k].reset_index(drop=True), b[k].reset_index(drop=True))
    v = cre[0]                                                      # a LocusView is a Locus
    c = browser_data(v, {"CRE": cre})["CRE"]
    assert c["row"].tolist() == [0] and c["start"].tolist() == [900] and c["end"].tolist() == [1100]


# ── browser_data: Loci tracks ────────────────────────────────────────────────

@pytest.mark.parametrize("region", ["chr1:0-12000", "chr1:1,000-5,000", "chr1:1050-1060", "chr2:550-5050",
                                    "chr1:5200-9900"])
def test_browser_data_loci_rows_clipped_to_region(cre, region):
    loc = Locus.parse(region)
    df = browser_data(region, {"CRE": cre})["CRE"]
    assert list(df.columns) == LOCI_COLS
    assert all(df[c].dtype == np.int64 for c in LOCI_COLS)
    rows, s, e = _clipped_rows(cre, loc.chrom, loc.start, loc.end)
    got = sorted(zip(df["row"], df["start"], df["end"]))
    assert got == sorted(zip(rows.tolist(), s.tolist(), e.tolist()))


def test_browser_data_loci_row_numbers_point_into_an_unsorted_table():
    L = Loci.from_records([("chr1", 5000, 5100), ("chr1", 100, 300), ("chr1", 250, 400), ("chr1", 9000, 9100)])
    df = browser_data("chr1:200-5050", {"x": L})["x"]
    got = sorted(zip(df["row"], df["start"], df["end"]))
    assert got == [(0, 5000, 5050), (1, 200, 300), (2, 250, 400)]


# ── browser_data: Pairs tracks ───────────────────────────────────────────────

def test_browser_data_pairs_cis_arcs_in_view(pairs):
    # fixture loops: l1 chr1 1000↔5000 score 5, l2 chr1 2000↔11000 score 3, l3 chr1↔chr2 (trans), l4 chr2 550↔5050
    df = browser_data("chr1:0-12000", {"loops": pairs})["loops"]
    assert list(df.columns) == PAIRS_COLS
    assert df["pair"].dtype == np.int64 and all(df[c].dtype == np.float64 for c in PAIRS_COLS[1:])
    assert sorted(map(tuple, df[PAIRS_COLS].to_numpy().tolist())) == [(0, 1000.0, 5000.0, 5.0),
                                                                     (1, 2000.0, 11000.0, 3.0)]
    df = browser_data("chr2:0-8000", {"loops": pairs})["loops"]
    assert df[PAIRS_COLS].to_numpy().tolist() == [[3, 550.0, 5050.0, 2.0]]     # the trans loop is never drawn
    df = browser_data("chr1:6000-9000", {"loops": pairs})["loops"]
    assert df["pair"].tolist() == [1]                               # an arc spanning the view is in view
    df = browser_data("chr1:12000-15000", {"loops": pairs})["loops"]
    assert len(df) == 0 and list(df.columns) == PAIRS_COLS


def test_browser_data_pairs_left_right_centres_and_score_rules():
    recs = [("chr1", 100, 300), ("chr1", 1000, 1200), ("chr1", 3000, 3400), ("chr2", 0, 100)]
    # loop 0 runs right to left; loop 2 is trans; loop 1 has a NaN score
    P = _pairs(recs, [2, 0, 0], [0, 1, 3], {"score": np.array([4.0, np.nan, 1.0])})
    df = browser_data("chr1:0-5000", {"P": P})["P"].sort_values("pair")
    assert df[PAIRS_COLS].to_numpy().tolist() == [[0, 200.0, 3200.0, 4.0], [1, 200.0, 1100.0, 0.0]]
    Q = _pairs(recs, [0, 1], [1, 2])                                # no score column: 1 for every arc
    df = browser_data("chr1:0-5000", {"Q": Q})["Q"].sort_values("pair")
    assert df["score"].tolist() == [1.0, 1.0] and df["pair"].tolist() == [0, 1]


# ── browser_data: Genes tracks ───────────────────────────────────────────────

def test_browser_data_genes_parts_of_every_transcript_in_view(G):
    df = browser_data("chr1:0-12000", {"genes": G})["genes"]
    assert list(df.columns) == GENES_COLS
    assert all(df[c].dtype == np.int64 for c in ("gene", "transcript", "lane", "start", "end"))
    assert set(df["part"]) <= {"body", "exon", "cds"}
    txs = [_tx(G, t) for t in ("T1", "T1b", "T2")]
    got = set(zip(df["transcript"], df["part"], df["start"], df["end"]))
    assert got == _gene_parts(G, txs) and len(df) == len(got)
    # hand-written: T1 exons 1000-1200, 2000-2500, 4000-5000, CDS 1100-1200, 2000-2500, 4000-4300; T1b one exon
    assert sorted((s, e) for t, p, s, e in got if p == "cds") == [(1100, 1200), (2000, 2500), (4000, 4300)]
    assert (df["part"] == "exon").sum() == 6 and (df["part"] == "body").sum() == 3
    gene_of = dict(zip(df["transcript"], df["gene"]))
    assert gene_of == {txs[0]: _gene(G, "G1"), txs[1]: _gene(G, "G1"), txs[2]: _gene(G, "G2")}


def test_browser_data_genes_lanes_stack_overlapping_transcripts(G):
    df = browser_data("chr1:0-12000", {"genes": G})["genes"]
    lane = df.groupby("transcript")["lane"].unique()
    assert all(len(v) == 1 for v in lane)                           # one lane per transcript
    lane = {k: int(v[0]) for k, v in lane.items()}
    assert min(lane.values()) == 0                                  # 0 is the top lane
    t1, t1b = _tx(G, "T1"), _tx(G, "T1b")
    assert lane[t1] != lane[t1b]                                    # overlapping bodies never share a lane
    assert lane[t1] < lane[t1b]                                     # no canonical: the longest first


def test_browser_data_genes_overlap_selects_genes_by_body(G):
    df = browser_data("chr1:4500-10200", {"genes": G})["genes"]
    assert set(df["gene"]) == {_gene(G, "G1"), _gene(G, "G2")}
    df = browser_data("chr1:5500-9500", {"genes": G})["genes"]
    assert len(df) == 0 and list(df.columns) == GENES_COLS
    df = browser_data("chr2:0-40000", {"genes": G})["genes"]
    assert set(df["transcript"]) == {_tx(G, "T3")}


def test_browser_data_genes_max_transcripts_canonical_then_longest(G):
    df = browser_data("chr1:0-12000", {"genes": G}, genes_max_transcripts=1)["genes"]
    assert set(df["transcript"]) == {_tx(G, "T1"), _tx(G, "T2")}  # the longest of G1 (4 kb against 3 kb)
    # T1b's start (2000) is the only one near a peak, so select_isoforms makes it G1's canonical
    S = G.select_isoforms(Loci.from_records([("chr1", 1950, 2050)]), r=100, verbose=False)
    assert S.transcripts.transcript_id[S.genes.canonical[_gene(S, "G1")]] == "T1b"
    df = browser_data("chr1:0-12000", {"genes": S}, genes_max_transcripts=1)["genes"]
    assert set(df["transcript"]) == {_tx(S, "T1b"), _tx(S, "T2")}
    df = browser_data("chr1:0-12000", {"genes": S})["genes"]
    lane = df.groupby("transcript")["lane"].first()
    assert lane[_tx(S, "T1b")] < lane[_tx(S, "T1")]                 # canonical first


# ── browser_data: bigWig tracks ──────────────────────────────────────────────

@pytest.mark.parametrize("region,n_bins", [("chr1:0-12000", 120), ("chr1:1,037-2,960", 50),
                                           ("chr1:19,830-19,990", 7), ("chr1:333-345", 5)])
def test_browser_data_bigwig_bins_by_brute_force(bw_path, region, n_bins):
    loc = Locus.parse(region)
    df = browser_data(region, {"ATAC": bw_path}, bw_n_bins=n_bins)["ATAC"]
    assert list(df.columns) == BW_COLS and len(df) == n_bins
    assert df["start"].dtype == np.int64 and df["end"].dtype == np.int64 and df["value"].dtype == np.float64
    s, e, m = _bw_bins(bw_path, loc.chrom, loc.start, loc.end, n_bins)
    assert df["start"].tolist() == s.tolist() and df["end"].tolist() == e.tolist()
    np.testing.assert_allclose(df["value"].to_numpy(), m, rtol=1e-6, atol=1e-9)


def test_browser_data_bigwig_list_is_averaged_bin_by_bin(bw_path, bw2_path):
    df = browser_data("chr1:1,037-2,960", {"rep": [bw_path, bw2_path]}, bw_n_bins=50)["rep"]
    s, e, m1 = _bw_bins(bw_path, "chr1", 1037, 2960, 50)
    _, _, m2 = _bw_bins(bw2_path, "chr1", 1037, 2960, 50)
    assert df["start"].tolist() == s.tolist() and df["end"].tolist() == e.tolist()
    np.testing.assert_allclose(df["value"].to_numpy(), (m1 + m2) / 2, rtol=1e-6, atol=1e-9)


def test_browser_data_bigwig_sources_recognised_and_left_open(bw_path, tmp_path):
    import pybigtools
    from genomeblocks.backends.bigwig import open_bigwig
    other = tmp_path / "copy.bigwig"
    shutil.copy(bw_path, other)
    h, r = open_bigwig(bw_path), pybigtools.open(bw_path)
    try:
        D = browser_data("chr1:1000-1960", {"path": bw_path, "bigwig": str(other), "handle": h, "reader": r},
                         bw_n_bins=48)
        _, _, m = _bw_bins(bw_path, "chr1", 1000, 1960, 48)
        for k in ("path", "bigwig", "handle", "reader"):
            np.testing.assert_allclose(D[k]["value"].to_numpy(), m, rtol=1e-6, atol=1e-9)
        assert h.stats_array("chr1", 0, 50)[0] > 0                  # a handle passed in stays open
        assert len(list(r.records("chr1", 0, 50))) == 1             # and so does a pybigtools reader
    finally:
        h.close()
        r.close()


# ── browser_data: BAM tracks and the sequence ────────────────────────────────

REF = ("ACGT" * 500)                                                # chr1, 2,000 bp
BAM_READS = [  # (name, start, alterations {pos: base}, flag, low-quality positions)
    *[(f"r{i}", 110, {120: "C"} if i < 3 else {}, 0, {140} if i == 0 else set()) for i in range(10)],
    ("t1", 110, {130: "T"}, 0, set()),
    ("dup", 110, {125: "T"}, 1024, set()),
    ("sec", 110, {125: "T"}, 256, set()),
    ("qc", 110, {125: "T"}, 512, set()),
    ("late", 1985, {}, 0, set()),
]


def _write_bam(tmp_path, chrom="chr1"):
    pysam = pytest.importorskip("pysam")
    path = str(tmp_path / f"reads_{chrom}.bam")
    hdr = {"HD": {"VN": "1.0", "SO": "coordinate"}, "SQ": [{"LN": len(REF), "SN": chrom}]}
    with pysam.AlignmentFile(path, "wb", header=hdr) as f:
        for name, start, alt, flag, lowq in BAM_READS:
            n = min(40, len(REF) - start)
            seq = list(REF[start:start + n])
            for p, base in alt.items():
                seq[p - start] = base
            a = pysam.AlignedSegment()
            a.query_name, a.query_sequence, a.flag, a.reference_id = name, "".join(seq), flag, 0
            a.reference_start, a.mapping_quality, a.cigar = start, 60, [(0, n)]
            a.query_qualities = pysam.qualitystring_to_array("".join("&" if start + k in lowq else "I"
                                                                     for k in range(n)))
            f.write(a)
    pysam.index(path)
    return path


def _bam_counts(start, end, min_baseq=15):
    """(4, n) A C G T counts by walking BAM_READS: flags 256 / 512 / 1024 left out, quality '&' = 5."""
    c = np.zeros((4, end - start), dtype=np.int64)
    for _name, rs, alt, flag, lowq in BAM_READS:
        if flag & (256 | 512 | 1024):
            continue
        for p in range(rs, min(rs + 40, len(REF))):
            q = 5 if p in lowq else 40
            if start <= p < end and q >= min_baseq:
                c["ACGT".index(alt.get(p, REF[p])), p - start] += 1
    return c


def test_browser_data_bam_counts_depth_reference_and_mismatch(tmp_path):
    bam = _write_bam(tmp_path)
    df = browser_data("chr1:100-160", {"bam": bam}, reference={"chr1": REF}, show_sequence=False)["bam"]
    assert list(df.columns) == BAM_COLS
    assert all(df[c].dtype == np.int64 for c in ("pos", "A", "C", "G", "T", "depth"))
    assert df["mismatch"].dtype == bool
    c = _bam_counts(100, 160)
    assert df["pos"].tolist() == list(range(100, 160))
    assert np.array_equal(df[["A", "C", "G", "T"]].to_numpy().T, c)
    assert df["depth"].tolist() == c.sum(axis=0).tolist()
    assert "".join(df["ref"]) == REF[100:160]
    mism = df.set_index("pos")["mismatch"]
    assert mism[120] and mism.sum() == 1                            # 3 of 11 non-reference; 1 of 11 at 130 is not
    assert df.set_index("pos").loc[140, "depth"] == 10              # the quality-5 base is left out


def test_browser_data_bam_keywords_change_the_values(tmp_path):
    bam = _write_bam(tmp_path)
    df = browser_data("chr1:100-160", {"bam": bam}, reference={"chr1": REF}, bam_min_baseq=0)["bam"]
    assert np.array_equal(df[["A", "C", "G", "T"]].to_numpy().T, _bam_counts(100, 160, min_baseq=0))
    assert df.set_index("pos").loc[140, "depth"] == 11
    df = browser_data("chr1:100-160", {"bam": bam}, reference={"chr1": REF}, bam_allele_freq=0.35)["bam"]
    assert not df["mismatch"].any()                                 # 0.3 does not reach 0.35
    df = browser_data("chr1:100-160", {"bam": bam}, reference={"chr1": REF}, bam_allele_freq=0.05)["bam"]
    assert sorted(df.loc[df["mismatch"], "pos"]) == [120, 130]


def test_browser_data_bam_reference_is_N_past_the_record(tmp_path):
    bam = _write_bam(tmp_path)
    df = browser_data("chr1:1990-2010", {"bam": bam}, reference={"chr1": REF})["bam"]
    assert df["pos"].tolist() == list(range(1990, 2010))
    assert "".join(df["ref"]) == REF[1990:2000] + "N" * 10
    assert df["depth"].tolist() == _bam_counts(1990, 2010).sum(axis=0).tolist()
    assert not df["mismatch"].iloc[10:].any()                       # no depth, no mismatch


def test_browser_data_sequence_rows(tmp_path):
    seq = "".join(np.random.default_rng(1).choice(list("ACGT"), 7000))
    D = browser_data("chr1:100-160", {}, reference={"chr1": seq})
    s = D["_sequence"]
    assert list(s.columns) == ["pos", "base"] and s["pos"].dtype == np.int64
    assert s["pos"].tolist() == list(range(100, 160)) and "".join(s["base"]) == seq[100:160]
    D = browser_data("chr1:200-6200", {}, reference={"chr1": seq})  # over 5 kb: still one row per base
    assert len(D["_sequence"]) == 6000 and "".join(D["_sequence"]["base"]) == seq[200:6200]
    fa = tmp_path / "ref.fa"
    fa.write_text(">chr1\n" + "\n".join(seq[k:k + 60] for k in range(0, len(seq), 60)) + "\n")
    D = browser_data("chr1:100-160", {}, reference=str(fa))         # a FASTA path
    assert "".join(D["_sequence"]["base"]) == seq[100:160]
    from genomeblocks.backends.fasta import open_fasta
    src = open_fasta(str(fa))
    try:
        D = browser_data("chr1:100-160", {}, reference=src)         # a FASTA source, left open
        assert "".join(D["_sequence"]["base"]) == seq[100:160]
        assert src.fetch("chr1", 0, 4) == seq[:4]
    finally:
        src.close()


# ── browser_data / browser: chromosomes, naming check, errors ────────────────

def test_browser_data_track_lacking_the_chromosome_is_an_empty_frame(cre, pairs, G, bw_path):
    import pybigtools
    r = pybigtools.open(bw_path)
    assert "chr2" not in r.chroms()                                 # the fixture bigWig has chr1 only
    r.close()
    with pytest.warns(UserWarning, match="ATAC"):
        D = browser_data("chr2:0-1000", {"ATAC": bw_path, "CRE": cre, "loops": pairs, "genes": G}, bw_n_bins=10)
    assert len(D["ATAC"]) == 0 and list(D["ATAC"].columns) == BW_COLS
    assert D["CRE"][LOCI_COLS].to_numpy().tolist() == [[5, 500, 600]]   # the other tracks are read as usual
    assert D["loops"]["pair"].tolist() == [3]                       # l4 (550↔5050) passes over the view
    assert len(D["genes"]) == 0 and list(D["genes"].columns) == GENES_COLS


def test_browser_data_bam_lacking_the_chromosome_is_an_empty_frame(tmp_path):
    bam = _write_bam(tmp_path)
    with pytest.warns(UserWarning, match="bam"):
        D = browser_data("chr2:0-50", {"bam": bam}, reference={"chr1": REF, "chr2": REF})
    assert len(D["bam"]) == 0 and list(D["bam"].columns) == BAM_COLS


@pytest.mark.parametrize("fn", [browser_data, browser])
def test_naming_style_mismatch_raises(fn, bw_path, tmp_path):
    with pytest.raises(ValueError, match="rename_chroms"):
        fn("1:1000-2000", {"ATAC": bw_path})                       # Ensembl region, UCSC bigWig
    with pytest.raises(ValueError, match="rename_chroms"):
        fn("chr1:100-160", {}, reference={"1": REF})                # UCSC region, Ensembl reference
    bam = _write_bam(tmp_path, chrom="1")
    with pytest.raises(ValueError, match="rename_chroms"):
        fn("chr1:100-160", {"bam": bam}, reference={"chr1": REF})   # UCSC region, Ensembl BAM


@pytest.mark.parametrize("fn", [browser_data, browser])
def test_region_errors(fn, cre):
    with pytest.raises(ValueError):
        fn("chr1:100-50", {"CRE": cre})
    with pytest.raises(ValueError):
        fn("chr1:100-100", {"CRE": cre})                            # end ≤ start
    with pytest.raises(TypeError, match="Locus"):
        fn(("chr1", 0, 1000), {"CRE": cre})                         # tuples are not regions
    with pytest.raises(TypeError, match="Locus"):
        fn(12, {"CRE": cre})
    with pytest.raises(ValueError):
        fn("chr1:abc", {"CRE": cre})


@pytest.mark.parametrize("fn", [browser_data, browser])
def test_bam_track_needs_a_reference(fn, tmp_path):
    bam = _write_bam(tmp_path)
    with pytest.raises(ValueError, match="reference"):
        fn("chr1:100-160", {"bam": bam})


@pytest.mark.parametrize("fn", [browser_data, browser])
def test_other_track_sources_raise_type_error(fn, tmp_path, cre, pairs, bed_path, bedpe_path, gtf_path):
    peak = tmp_path / "peaks.narrowPeak"
    peak.write_text("chr1\t900\t1100\tp1\t10\t+\t5.0\t-1\t-1\t100\n")
    for src in (bed_path, bedpe_path, gtf_path, str(peak), cre.to_pandas(), pairs.to_pandas(),
                ["chr1:500-700", "chr1:3000-3500"], cre.to_records()):
        with pytest.raises(TypeError, match=r"Loci\.make|Pairs\.make"):
            fn("chr1:0-12000", {"x": src})


@pytest.mark.parametrize("fn", [browser_data, browser])
def test_pysam_fasta_reference_raises_type_error(fn, tmp_path):
    pysam = pytest.importorskip("pysam")
    fa = tmp_path / "ref.fa"
    fa.write_text(">chr1\n" + REF + "\n")
    pysam.faidx(str(fa))
    with pysam.FastaFile(str(fa)) as f, pytest.raises(TypeError):
        fn("chr1:100-160", {}, reference=f)


def test_browser_data_does_not_import_matplotlib(tmp_path, bw_path):
    code = ("import sys\n"
            "from genomeblocks import Loci\n"
            "from genomeblocks.browserview import browser_data\n"
            "L = Loci.from_records([('chr1', 10, 20)])\n"
            f"D = browser_data('chr1:0-100', {{'a': L, 'b': {bw_path!r}}}, bw_n_bins=4, reference={{'chr1': 'A' * 200}})\n"
            "assert len(D['a']) == 1 and len(D['b']) == 4\n"
            "print('matplotlib' in sys.modules)\n")
    import os
    from pathlib import Path

    import genomeblocks
    root = str(Path(genomeblocks.__file__).parents[1])
    env = {**os.environ, "PYTHONPATH": os.pathsep.join(p for p in (root, os.environ.get("PYTHONPATH")) if p)}
    out = subprocess.run([sys.executable, "-c", code], capture_output=True, text=True, env=env, cwd=tmp_path)
    assert out.returncode == 0, out.stderr
    assert out.stdout.strip() == "False"


# ── browser: figure, axes, layout ────────────────────────────────────────────

def test_browser_returns_figure_and_one_axes_per_track_top_to_bottom(cre, pairs, G, bw_path):
    from matplotlib.axes import Axes
    from matplotlib.figure import Figure
    labels = ["genes", "ATAC", "loops", "CRE"]
    tracks = {"genes": G, "ATAC": bw_path, "loops": pairs, "CRE": cre}
    fig, axes = browser("chr1:0-12000", tracks, bw_n_bins=60, reference={"chr1": REF * 10})
    assert isinstance(fig, Figure) and set(axes) == {*labels, "_sequence", "_axis"}
    assert all(isinstance(a, Axes) and a.figure is fig for a in axes.values())
    order = labels + ["_sequence", "_axis"]
    tops = [axes[k].get_position().y0 for k in order]
    assert tops == sorted(tops, reverse=True) and len(set(tops)) == len(tops)   # tracks order, ruler last
    xl = {tuple(np.round(axes[k].get_xlim(), 6)) for k in order}
    assert len(xl) == 1                                             # one shared x axis
    fig, axes = browser("chr1:0-12000", tracks, bw_n_bins=60)
    assert set(axes) == {*labels, "_axis"}                          # no reference: no sequence track
    fig, axes = browser("chr1:0-12000", tracks, bw_n_bins=60, reference={"chr1": REF * 10}, show_sequence=False)
    assert set(axes) == {*labels, "_axis"}


def test_browser_draws_on_given_axes(cre, bw_path):
    import matplotlib.pyplot as plt
    fig, axs = plt.subplots(4, 1)
    n_figs = len(plt.get_fignums())
    out, axes = browser("chr1:0-2000", {"CRE": cre, "ATAC": bw_path}, ax=list(axs), bw_n_bins=20,
                        reference={"chr1": REF})
    assert out is fig and len(plt.get_fignums()) == n_figs          # no new figure
    assert axes["CRE"] is axs[0] and axes["ATAC"] is axs[1]
    assert axes["_sequence"] is axs[2] and axes["_axis"] is axs[3]
    rects = [s for s in _shapes(axs[0]) if s.filled]
    assert sorted((round(s.x0), round(s.x1)) for s in rects) == [(900, 1100), (1900, 2000)]
    with pytest.raises(ValueError):
        browser("chr1:0-2000", {"CRE": cre, "ATAC": bw_path}, ax=list(axs[:3]), reference={"chr1": REF})
    with pytest.raises(ValueError):
        browser("chr1:0-2000", {"CRE": cre, "ATAC": bw_path}, ax=list(axs))   # no sequence: 3 panels, 4 axes


def test_browser_new_figure_size_and_dpi(cre):
    fig, _ = browser("chr1:0-12000", {"CRE": cre})
    np.testing.assert_allclose(fig.get_size_inches(), (10, 2))      # max(2, 0.2 + 0.25 + 0.4)
    fig, _ = browser("chr1:0-12000", {"CRE": cre}, figsize=(6, 3), dpi=72)
    np.testing.assert_allclose(fig.get_size_inches(), (6, 3))
    assert fig.dpi == 72


def test_browser_track_heights_are_ratios(cre, pairs, G, bw_path):
    tracks = {"CRE": cre, "ATAC": bw_path, "loops": pairs, "genes": G}
    _, axes = browser("chr1:0-12000", tracks, bw_n_bins=60)
    h = {k: a.get_position().height for k, a in axes.items()}
    expect = {"CRE": 0.2, "ATAC": 0.5, "loops": 1.5, "genes": 1.5, "_axis": 0.25}
    for k, v in expect.items():
        assert h[k] / h["genes"] == pytest.approx(v / 1.5, rel=1e-6), k
    _, axes = browser("chr1:0-12000", tracks, bw_n_bins=60, track_heights={"CRE": 3.0, "ATAC": 0.75})
    h = {k: a.get_position().height for k, a in axes.items()}
    assert h["CRE"] / h["genes"] == pytest.approx(2.0, rel=1e-6)
    assert h["ATAC"] / h["loops"] == pytest.approx(0.5, rel=1e-6)


# ── browser: what is drawn equals browser_data ───────────────────────────────

@pytest.mark.parametrize("region", ["chr1:0-12000", "chr1:1,000-5,000", "chr2:550-5050"])
def test_browser_draws_the_interval_rectangles(cre, region):
    D = browser_data(region, {"CRE": cre})["CRE"]
    _, axes = browser(region, {"CRE": cre})
    rects = [s for s in _shapes(axes["CRE"]) if s.filled]
    got = np.array(sorted((s.x0, s.x1) for s in rects), dtype=float).reshape(-1, 2)
    want = np.array(sorted(zip(D["start"], D["end"])), dtype=float).reshape(-1, 2)
    assert got.shape == want.shape
    np.testing.assert_allclose(got, want, atol=1e-6)
    assert all(_same_color(s.fc, "#444444") for s in rects)
    _, axes = browser(region, {"CRE": cre}, colors={"CRE": "#ff00ff"})
    assert all(_same_color(s.fc, "#ff00ff") for s in _shapes(axes["CRE"]) if s.filled)


def _arcs(ax):
    return [s for s in _shapes(ax) if s.x1 - s.x0 > 1e-6 and s.y1 - s.y0 > 1e-9]


def test_browser_draws_the_arcs(pairs):
    D = browser_data("chr1:0-12000", {"loops": pairs})["loops"]
    _, axes = browser("chr1:0-12000", {"loops": pairs})
    arcs = sorted(_arcs(axes["loops"]), key=lambda s: s.x0)
    assert len(arcs) == len(D) == 2
    D = D.sort_values("mid_a")
    for s, (_, r) in zip(arcs, D.iterrows()):
        assert s.x0 == pytest.approx(r["mid_a"], abs=0.5) and s.x1 == pytest.approx(r["mid_b"], abs=0.5)
        assert s.lw == pytest.approx(0.5 + 1.5 * r["score"] / D["score"].max())
        assert _same_color(s.ec, "#888888")
    # half circles: heights follow the radii (1000→5000: 2000; 2000→11000: 4500), under the cap of 6000
    h = [s.y1 - s.y0 for s in arcs]
    assert h[0] / h[1] == pytest.approx(2000 / 4500, rel=1e-2)


def test_browser_arc_height_capped_at_half_the_span(pairs):
    # 4 kb view: radius 2000 (l1) equals the cap, radius 4500 (l2) is capped to 2000
    D = browser_data("chr1:4000-8000", {"loops": pairs})["loops"]
    assert sorted(D["pair"]) == [0, 1]
    _, axes = browser("chr1:4000-8000", {"loops": pairs})
    arcs = _arcs(axes["loops"])
    assert len(arcs) == 2
    assert (arcs[0].y1 - arcs[0].y0) == pytest.approx(arcs[1].y1 - arcs[1].y0, rel=1e-2)


def test_browser_arc_widths_without_score_and_with_nan():
    recs = [("chr1", 100, 300), ("chr1", 1000, 1200), ("chr1", 3000, 3400)]
    _, axes = browser("chr1:0-5000", {"P": _pairs(recs, [0, 1], [1, 2])})
    assert [s.lw for s in _arcs(axes["P"])] == pytest.approx([2.0, 2.0])
    P = _pairs(recs, [0, 1], [1, 2], {"score": np.array([np.nan, 3.0])})
    _, axes = browser("chr1:0-5000", {"P": P})
    assert sorted(s.lw for s in _arcs(axes["P"])) == pytest.approx([0.5, 2.0])


def test_browser_draws_gene_parts_on_their_lanes(G):
    D = browser_data("chr1:0-12000", {"genes": G})["genes"]
    _, axes = browser("chr1:0-12000", {"genes": G})
    ax = axes["genes"]
    shapes = _shapes(ax)
    lines = [s for s in shapes if not s.filled and s.y1 - s.y0 < 1e-9 and s.x1 - s.x0 > 0]
    lane_y = {}
    for _, r in D[D["part"] == "body"].iterrows():                  # one body line per transcript
        hit = [s for s in lines if s.x0 == pytest.approx(r["start"]) and s.x1 == pytest.approx(r["end"])]
        assert hit, f"no body line for transcript {r['transcript']}"
        y = _display_y(ax, hit[0].y0)
        assert lane_y.setdefault(r["lane"], y) == pytest.approx(y, abs=0.5)   # one lane, one height
    lanes = sorted(lane_y)
    assert [lane_y[k] for k in lanes] == sorted(lane_y.values(), reverse=True)   # lane 0 on top
    assert len(set(np.round(list(lane_y.values()), 1))) == len(lanes)

    def lane_of(s):
        y = _display_y(ax, (s.y0 + s.y1) / 2)
        k = min(lanes, key=lambda k: abs(lane_y[k] - y))
        assert abs(lane_y[k] - y) < 1.0, "a box off every lane"
        return k

    boxes = [s for s in shapes if s.filled]
    assert len(boxes) == int(D["part"].isin(["exon", "cds"]).sum())
    heights = sorted({round(s.y1 - s.y0, 9) for s in boxes})
    assert len(heights) == 2                                        # exon boxes and taller CDS boxes
    for part, hgt in (("exon", heights[0]), ("cds", heights[1])):
        got = sorted((round(s.x0), round(s.x1), lane_of(s)) for s in boxes if round(s.y1 - s.y0, 9) == hgt)
        rows = D[D["part"] == part]
        assert got == sorted(zip(rows["start"].tolist(), rows["end"].tolist(), rows["lane"].tolist())), part
    assert all(_same_color(s.fc, "#000000") for s in boxes)
    labels = [t for t, _x, _c in _texts(ax) if "GENE_" in t]
    assert len(labels) == 2
    assert any("GENE_A" in t and "→" in t for t in labels) and any("GENE_B" in t and "←" in t for t in labels)


def test_browser_draws_the_bigwig_bins(bw_path, bw2_path):
    D = browser_data("chr1:0-12000", {"ATAC": bw_path, "rep": [bw_path, bw2_path]}, bw_n_bins=60)
    _, axes = browser("chr1:0-12000", {"ATAC": bw_path, "rep": [bw_path, bw2_path]}, bw_n_bins=60)
    for k in ("ATAC", "rep"):
        ax, df = axes[k], D[k]
        shapes = [s for s in _shapes(ax) if s.filled]               # a filled step
        assert shapes and all(_same_color(s.fc, "#4c78a8") for s in shapes)
        tops = [_top_at(shapes, (s0 + e0) / 2) for s0, e0 in zip(df["start"], df["end"])]
        np.testing.assert_allclose(tops, df["value"].to_numpy(), rtol=1e-6, atol=1e-9)
        assert ax.get_ylim()[1] == pytest.approx(1.05 * df["value"].max())


def test_browser_bigwig_y_scales(bw_path, bw2_path):
    tracks = {"a": bw_path, "b": bw2_path}
    D = browser_data("chr1:0-6000", tracks, bw_n_bins=30)
    ma, mb = D["a"]["value"].max(), D["b"]["value"].max()
    _, axes = browser("chr1:0-6000", tracks, bw_n_bins=30, bw_share=[["a", "b"]])
    assert axes["a"].get_ylim()[1] == pytest.approx(1.05 * max(ma, mb))
    assert axes["b"].get_ylim()[1] == pytest.approx(1.05 * max(ma, mb))
    _, axes = browser("chr1:0-6000", tracks, bw_n_bins=30, bw_ymax=20.0)
    assert axes["a"].get_ylim()[1] == pytest.approx(20.0) and axes["b"].get_ylim()[1] == pytest.approx(20.0)
    _, axes = browser("chr1:0-6000", tracks, bw_n_bins=30, bw_ymax={"a": 7.0}, bw_share=[["a", "b"]])
    assert axes["a"].get_ylim()[1] == pytest.approx(7.0)            # an explicit maximum wins over the group
    _, axes = browser("chr1:0-6000", tracks, bw_n_bins=30, bw_ymax={"a": 7.0})
    assert axes["a"].get_ylim()[1] == pytest.approx(7.0)            # per label; the other keeps its default
    assert axes["b"].get_ylim()[1] == pytest.approx(1.05 * mb)


def test_browser_draws_the_bam_depth_and_mismatch_bars(tmp_path):
    bam = _write_bam(tmp_path)
    colors = {"A": "#111111", "C": "#00aa55", "G": "#222222", "T": "#aa0055", "N": "#333333"}
    for base_colors in (None, colors):
        bc = base_colors or BASE_COLORS
        kw = dict(reference={"chr1": REF}, show_sequence=False, bam_allele_freq=0.05)
        df = browser_data("chr1:100-160", {"bam": bam}, **kw)["bam"]
        _, axes = browser("chr1:100-160", {"bam": bam}, base_colors=base_colors, **kw)
        ax = axes["bam"]
        shapes = _shapes(ax)
        grey = [s for s in shapes if _same_color(s.fc, "#a6a6a6") or (not s.filled and _same_color(s.ec, "#a6a6a6"))]
        tops = [_top_at(grey, p + 0.5) for p in df["pos"]]           # the grey depth step
        np.testing.assert_allclose(tops, df["depth"].to_numpy(), atol=1e-9)
        assert all(_top_at(shapes, p + 0.5) <= d + 1e-9 for p, d in zip(df["pos"], df["depth"]))
        shapes = [s for s in shapes if s.filled]
        bars = [s for s in shapes if any(_same_color(s.fc, c) for c in bc.values())]
        at = {int(np.floor((s.x0 + s.x1) / 2)) for s in bars}
        assert at == {120, 130}                                     # bars only where `mismatch` is set
        for p, base, n in ((120, "C", 3), (130, "T", 1)):
            hit = [s for s in bars if p < (s.x0 + s.x1) / 2 < p + 1 and _same_color(s.fc, bc[base])]
            assert len(hit) == 1 and hit[0].y1 - hit[0].y0 == pytest.approx(n), (p, base)


def _base_texts(ax):
    return sorted((x, t, c) for t, x, c in _texts(ax) if t in set("ACGTN"))


@pytest.mark.parametrize("base_colors", [None, {"A": "#101010", "C": "#202020", "G": "#303030", "T": "#404040",
                                                "N": "#505050"}])
def test_browser_sequence_track_letters_strip_and_blank(base_colors):
    seq = "".join(np.random.default_rng(2).choice(list("ACGT"), 7000))
    bc = base_colors or BASE_COLORS
    _, axes = browser("chr1:100-160", {}, reference={"chr1": seq}, base_colors=base_colors)
    letters = _base_texts(axes["_sequence"])                        # ≤ 200 bp: one letter per base
    assert "".join(t for _x, t, _c in letters) == seq[100:160]
    assert all(_same_color(c, bc[t]) for _x, t, c in letters)
    _, axes = browser("chr1:100-400", {}, reference={"chr1": seq}, base_colors=base_colors)
    ax = axes["_sequence"]                                          # ≤ 5 kb: a colour strip, no letters
    assert not _base_texts(ax)
    strip = [s for s in _shapes(ax) if s.filled]
    x0 = np.array([s.x0 for s in strip])
    x1 = np.array([s.x1 for s in strip])
    for p in range(100, 400):
        cover = np.flatnonzero((x0 <= p + 0.5) & (x1 >= p + 0.5))
        assert cover.size and all(_same_color(strip[i].fc, bc[seq[p]]) for i in cover), p
    _, axes = browser("chr1:200-6200", {}, reference={"chr1": seq})
    ax = axes["_sequence"]                                          # over 5 kb: blank
    assert not _base_texts(ax) and not [s for s in _shapes(ax) if s.filled]


def test_browser_track_lacking_the_chromosome_is_drawn_empty(bw_path, cre):
    with pytest.warns(UserWarning, match="ATAC"):
        _, axes = browser("chr2:0-1000", {"ATAC": bw_path, "CRE": cre}, bw_n_bins=10)
    assert not [s for s in _shapes(axes["ATAC"]) if s.filled]
    assert [(round(s.x0), round(s.x1)) for s in _shapes(axes["CRE"]) if s.filled] == [(500, 600)]


# ── igv_html ──────────────────────────────────────────────────────────────────

URI = re.compile(r"data:[\w.+/-]+;base64,[A-Za-z0-9+/=]+")


def _uris(page):
    """The data URIs of the page in order, with their gunzipped text."""
    out = []
    for m in URI.finditer(page):
        payload = m.group(0).split(",", 1)[1]
        out.append((m.group(0), gzip.decompress(base64.b64decode(payload)).decode()))
    return out


def _lines(text):
    return [ln.split("\t") for ln in text.splitlines() if ln.strip() and not ln.startswith(("track", "#", "browser"))]


def _is_loop_line(f):
    return len(f) == 18 or (len(f) >= 6 and not f[3].lstrip("-").replace(".", "").isdigit()
                            and f[4].isdigit() and f[5].isdigit())


def _kind(text):
    rows = _lines(text)
    if rows and all(_is_loop_line(f) for f in rows):
        return "loops"
    n = {len(f) for f in rows}
    return {4: "bedgraph", 12: "bed12"}.get(n.pop(), "bed") if len(n) == 1 else "mixed"


def _loop(f):
    """((chrom, start, end) of both ends, score) of one loop line: UCSC interact (18 columns: ends in
    columns 9-11 and 14-16, value in column 6) or BEDPE (ends in columns 1-6, score in column 8);
    the page names the track type `interact`, not the line format."""
    if len(f) == 18:
        return frozenset([(f[8], int(f[9]), int(f[10])), (f[13], int(f[14]), int(f[15]))]), float(f[5])
    return frozenset([(f[0], int(f[1]), int(f[2])), (f[3], int(f[4]), int(f[5]))]), float(f[7])


def _no_commas(page):
    return re.sub(r"(?<=\d),(?=\d{3})", "", page)


def _first(page, locus):
    m = re.search(r"(?<![\w:])" + re.escape(locus) + r"(?!\d)", _no_commas(page))
    return m.start() if m else -1


def _sizes_in_page(page, chrom):
    """Numbers written right after a chromosome name (tab, escaped tab or a JSON key) in the page."""
    pat = r"(?:(?<![\w.])|(?<=\\n))" + re.escape(chrom) + r"""(?:\\t|\t|["']\s*:\s*|["']\s*,\s*)(\d+)"""
    return {int(x) for x in re.findall(pat, page)}


@pytest.fixture
def A(cre):
    from genomeblocks import Architecture
    # edges by cre row: 0–2 (chr1 900-1100 ↔ 4900-5100), 1–4, 5–6 (chr2), 0–5 (trans)
    return Architecture.from_edges(cre, [0, 1, 5, 0], [2, 4, 6, 5], w=[5.0, 3.0, 1.0, 2.0], n=[0.5, 0.3, 0.1, 0.2])


def _cre_iv(cre, i):
    return (cre.chroms[i], int(cre.starts[i]), int(cre.ends[i]))


def test_igv_html_tracks_in_order_with_their_data(tmp_path, cre, G, A, bw_path):
    out = tmp_path / "share.html"
    out.write_text("old content " * 100)                            # overwritten
    sizes = gb.igv_html(str(out), regions=["chr1:800-1200"], loci={"CRE": cre}, genes=G, signal={"ATAC": bw_path},
                        architecture=A, flank=0, bin_size=50)
    page = out.read_text()
    assert "old content" not in page
    assert type(sizes) is dict and set(sizes) == {"ATAC", "CRE", "loops (w)", "genes", "total"}
    assert sizes["total"] == len(page)
    uris = _uris(page)
    order = ["ATAC", "CRE", "loops (w)", "genes"]                   # signal, loci, loops, genes
    assert len(uris) == 4
    assert [_kind(t) for _u, t in uris] == ["bedgraph", "bed", "loops", "bed12"]
    assert re.search(r"""["']type["']\s*:\s*["']interact["']""", page)
    assert [len(u) for u, _t in uris] == [sizes[k] for k in order]
    # signal: mean per 50 bp bin over [800, 1200), zero bins left out, %.3g
    s, e, m = _bw_bins(bw_path, "chr1", 800, 1200, 8)
    want = {("chr1", int(a), int(b), f"{v:.3g}") for a, b, v in zip(s, e, m) if v != 0}
    got = {(f[0], int(f[1]), int(f[2]), f[3]) for f in _lines(uris[0][1])}
    assert got == want and len(want) == 4
    # loci: genome-wide BED, name = uid, strand last
    rows = _lines(uris[1][1])
    assert len(rows) == len(cre)
    assert {(f[0], int(f[1]), int(f[2]), f[3], f[-1]) for f in rows} == {
        (*_cre_iv(cre, i), cre.uid[i], cre.strand[i]) for i in range(len(cre))}
    # loops: edges with an end in the region (0–2 and the trans 0–5), arc height = w
    got = {_loop(f) for f in _lines(uris[2][1])}
    assert got == {(frozenset([_cre_iv(cre, 0), _cre_iv(cre, 2)]), 5.0),
                   (frozenset([_cre_iv(cre, 0), _cre_iv(cre, 5)]), 2.0)}
    # genes: Genes.to_bed12, genome-wide
    assert sorted("\t".join(f) for f in _lines(uris[3][1])) == sorted(G.to_bed12().split("\n"))


def test_igv_html_flank_widens_the_windows(tmp_path, cre, A, bw_path):
    out = tmp_path / "p.html"
    gb.igv_html(str(out), regions=["chr1:2200-2300"], architecture=A, signal={"ATAC": bw_path}, flank=200,
                bin_size=50)
    tracks = {_kind(t): t for _u, t in _uris(out.read_text())}
    got = [_loop(f)[0] for f in _lines(tracks["loops"])]            # [2000, 2500) reaches cre row 1 (1900-2100)
    assert got == [frozenset([_cre_iv(cre, 1), _cre_iv(cre, 4)])]
    s, e, m = _bw_bins(bw_path, "chr1", 2000, 2500, 10)
    got = {(int(f[1]), int(f[2]), f[3]) for f in _lines(tracks["bedgraph"])}
    assert got == {(int(a), int(b), f"{v:.3g}") for a, b, v in zip(s, e, m) if v != 0}


def test_igv_html_score_column(tmp_path, A):
    out = tmp_path / "p.html"
    sizes = gb.igv_html(str(out), regions=["chr1:800-1200"], architecture=A, score="n", flank=0)
    assert set(sizes) == {"loops (n)", "total"}
    (_u, text), = _uris(out.read_text())
    assert sorted(_loop(f)[1] for f in _lines(text)) == pytest.approx([0.2, 0.5])   # edges 0–5 and 0–2
    with pytest.raises(KeyError):
        gb.igv_html(str(out), regions=["chr1:800-1200"], architecture=A, score="zzz")


def test_igv_html_regions_written_one_based_in_order(tmp_path, cre):
    out = tmp_path / "p.html"
    gb.igv_html(str(out), regions=[Locus("chr1", 1000, 2000), "chr1:0.0-0.012 Mb chr2:1-6 kb", "chr2:500-600"],
                loci={"CRE": cre}, notes={"chr2:500-600": "NOTE_FOR_THE_THIRD"}, title="TITLE_X",
                subtitle="SUBTITLE_Y")
    page = out.read_text()
    pos = [_first(page, s) for s in ("chr1:1001-2000", "chr1:1-12000", "chr2:501-600")]
    assert all(p >= 0 for p in pos) and pos == sorted(pos)          # one button each, in order
    assert _first(page, "chr2:1001-6000") > _first(page, "chr1:1-12000")   # split view, units parsed
    for text in ("NOTE_FOR_THE_THIRD", "TITLE_X", "SUBTITLE_Y"):
        assert text in page


def test_igv_html_genome_description(tmp_path, cre, bw2_path):
    out = tmp_path / "p.html"
    gb.igv_html(str(out), regions=["chr1:0-12 kb", "chr3:100-500"], loci={"CRE": cre}, flank=0)
    page = out.read_text()                                          # extents of the loci and the regions
    assert 12_000 in _sizes_in_page(page, "chr1") and 5_100 in _sizes_in_page(page, "chr2")
    assert 500 in _sizes_in_page(page, "chr3")
    with pytest.warns(UserWarning):                                 # the bigWig lacks chr3
        gb.igv_html(str(out), regions=["chr1:0-12 kb", "chr3:100-500"], loci={"CRE": cre}, flank=0,
                    signal={"S": bw2_path})
    page = out.read_text()                                          # the bigWig's declared sizes win
    assert 20_000 in _sizes_in_page(page, "chr1") and 12_000 not in _sizes_in_page(page, "chr1")
    assert 8_000 in _sizes_in_page(page, "chr2") and 5_100 not in _sizes_in_page(page, "chr2")
    gb.igv_html(str(out), regions=["chr1:0-12 kb"], loci={"CRE": cre}, chrom_sizes={"chr1": 31_000, "chr2": 9_100})
    page = out.read_text()
    assert 31_000 in _sizes_in_page(page, "chr1") and 9_100 in _sizes_in_page(page, "chr2")
    gb.igv_html(str(out), regions=["chr1:0-12 kb"], loci={"CRE": cre}, genome_id="hg38",
                chrom_sizes={"chr1": 31_000})
    page = out.read_text()
    assert "hg38" in page and 31_000 not in _sizes_in_page(page, "chr1")   # a hosted genome: sizes unused


def test_igv_html_script_and_standalone(tmp_path, cre):
    out = tmp_path / "p.html"
    gb.igv_html(str(out), regions=["chr1:800-1200"], loci={"CRE": cre})
    page = out.read_text()
    assert "jsdelivr" in page and "3.8.9" in page and "<html" in page.lower()
    js = tmp_path / "igv.min.js"
    js.write_text("/* EMBEDDED_IGV_MARKER */ var igv = {};")
    gb.igv_html(str(out), regions=["chr1:800-1200"], loci={"CRE": cre}, igv_js=str(js))
    page = out.read_text()
    assert "EMBEDDED_IGV_MARKER" in page and "jsdelivr" not in page
    gb.igv_html(str(out), regions=["chr1:800-1200"], loci={"CRE": cre}, igv_js="https://example.org/x/igv.js")
    page = out.read_text()
    assert "https://example.org/x/igv.js" in page and "jsdelivr" not in page
    gb.igv_html(str(out), regions=["chr1:800-1200"], loci={"CRE": cre}, standalone=False)
    page = out.read_text()
    assert not any(tag in page.lower() for tag in ("<html", "<head", "<body", "<meta"))
    assert len(_uris(page)) == 1                                    # the track is still there


def test_igv_html_signal_sources_and_missing_chromosomes(tmp_path, bw_path):
    import pybigtools
    from genomeblocks.backends.bigwig import open_bigwig
    out = tmp_path / "p.html"
    h, r = open_bigwig(bw_path), pybigtools.open(bw_path)
    try:
        with warnings.catch_warnings(record=True) as rec:
            warnings.simplefilter("always")
            sizes = gb.igv_html(str(out), regions=["chr1:800-1200", "chr2:100-200"], flank=0,
                                signal={"path": bw_path, "handle": h, "reader": r})
        assert sum(issubclass(w.category, UserWarning) for w in rec) == 3   # chr2 lacked: one per track
        assert set(sizes) == {"path", "handle", "reader", "total"}
        texts = [t for _u, t in _uris(out.read_text())]
        assert len(texts) == 3 and len(set(texts)) == 1             # one engine, the same bins
        assert {f[0] for f in _lines(texts[0])} == {"chr1"}
        assert h.stats_array("chr1", 0, 50)[0] > 0 and len(list(r.records("chr1", 0, 50))) == 1   # left open
    finally:
        h.close()
        r.close()


def test_igv_html_errors(tmp_path, cre, pairs, G, A, bw_path, gtf_path):
    out = str(tmp_path / "p.html")
    with pytest.raises(TypeError):
        gb.igv_html(out, regions=[("chr1", 800, 1200)])               # tuples are not regions
    with pytest.raises(ValueError):
        gb.igv_html(out, regions=["chr1:abc"])
    with pytest.raises(TypeError, match=r"Loci\.make|Loci\.from_frame"):
        gb.igv_html(out, regions=["chr1:800-1200"], loci={"CRE": cre.to_pandas()})
    with pytest.raises(TypeError):
        gb.igv_html(out, regions=["chr1:800-1200"], genes=gtf_path)
    with pytest.raises(TypeError):
        gb.igv_html(out, regions=["chr1:800-1200"], architecture=pairs)
    with pytest.raises(ValueError, match="rename_chroms"):
        gb.igv_html(out, regions=["1:800-1200"], signal={"ATAC": bw_path})
    ens = Loci.from_records([("1", 900, 1100), ("2", 500, 600)])
    with pytest.raises(ValueError, match="rename_chroms"):
        gb.igv_html(out, regions=["chr1:800-1200"], loci={"E": ens}, signal={"ATAC": bw_path})

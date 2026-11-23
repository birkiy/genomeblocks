"""IGV-like region figure in matplotlib, and its numeric twin.

:func:`browser_data` computes what is drawn, one ``DataFrame`` per track;
:func:`browser` draws exactly those frames, one axes per track (shared x),
then a reference-sequence track and a coordinate ruler. Track sources:

    - bigWig path (``.bw`` / ``.bigwig``), handle or pybigtools reader, or a list
      of them (averaged bin by bin)  → mean per bin, base-exact bins, as a filled step
    - ``.bam`` path (needs ``reference``)  → per-base depth, IGV-style mismatch bars
    - ``Loci``   → rectangles of the rows overlapping the region, clipped to it
    - ``Pairs``  → half-circle arcs between anchor centres
    - ``Genes``  → stacked gene models: body line, exon boxes, taller CDS boxes

Vector output only (no rasterised patches). matplotlib is imported by
``browser`` alone, so ``browser_data`` runs without it.
"""
from __future__ import annotations

import os
import warnings

import numpy as np

from .bedpe import Pairs
from .genes import Genes
from .loci import Loci
from .locus import Locus

_HEIGHTS = {"intervals": 0.2, "bigwig": 0.5, "bam": 0.6, "loops": 1.5, "genes": 1.5}
_SEQ_HEIGHT, _RULER_HEIGHT = 0.2, 0.25
_COLORS = {"intervals": "#444444", "bigwig": "#4c78a8", "bam": "#a6a6a6", "loops": "#888888",
           "genes": "#000000"}
# IGV's nucleotide colours: BAM mismatch bars and the sequence track.
_NUC_COLORS = {"A": "#009600", "C": "#0000ff", "G": "#d17105", "T": "#ff0000", "N": "#b0b0b0"}
_OTHER_BASE = "#888888"
_SEQ_LETTERS, _SEQ_STRIP = 200, 5_000          # letters up to 200 bp, a colour strip up to 5 kb

_I8, _F8 = np.int64, np.float64
_COLUMNS = {
    "bigwig": {"start": _I8, "end": _I8, "value": _F8},
    "bam": {"pos": _I8, "A": _I8, "C": _I8, "G": _I8, "T": _I8, "depth": _I8, "ref": object,
            "mismatch": bool},
    "intervals": {"row": _I8, "start": _I8, "end": _I8},
    "loops": {"pair": _I8, "mid_a": _F8, "mid_b": _F8, "score": _F8},
    "genes": {"gene": _I8, "transcript": _I8, "lane": _I8, "part": object, "start": _I8, "end": _I8},
    "_sequence": {"pos": _I8, "base": object},
}
_BASE_INDEX = np.full(256, -1, np.int64)
for _i, _b in enumerate(b"ACGT"):
    _BASE_INDEX[_b] = _i
_PARTS = np.array(["body", "exon", "cds"], dtype=object)


# ── inputs ───────────────────────────────────────────────────────────────────

def _region(region) -> Locus:
    """A region string or a Locus, as a Locus with ``end > start``."""
    if not isinstance(region, (str, Locus)):
        raise TypeError(f"a region is a string ('chr1:1,000-2,000', 'chr8:127.7-128.1 Mb') or a Locus, "
                        f"not {type(region).__name__}; build Locus(chrom, start, end)")
    loc = Locus.parse(region)
    if loc.end <= loc.start:
        raise ValueError(f"region {loc.chrom}:{loc.start}-{loc.end}: end must be > start")
    return loc


def _is_bigwig(x) -> bool:
    from .backends.bigwig import PyBigToolsHandle
    if isinstance(x, (str, os.PathLike)):
        return str(x).lower().endswith((".bw", ".bigwig"))
    return isinstance(x, PyBigToolsHandle) or (type(x).__module__ or "").startswith("pybigtools")


def _kind(label, track) -> str:
    """The kind of one track source; any other source raises ``TypeError``."""
    if isinstance(track, Loci):
        return "intervals"
    if isinstance(track, Pairs):
        return "loops"
    if isinstance(track, Genes):
        return "genes"
    if isinstance(track, (str, os.PathLike)) and str(track).lower().endswith(".bam"):
        return "bam"
    if _is_bigwig(track) or (isinstance(track, (list, tuple)) and track
                             and all(_is_bigwig(t) for t in track)):
        return "bigwig"
    what = f"the path {str(track)!r}" if isinstance(track, (str, os.PathLike)) else type(track).__name__
    raise TypeError(f"track {label!r}: a track is a bigWig (.bw / .bigwig path, handle, or a list of them), "
                    f"a .bam path, a Loci, a Pairs or a Genes, not {what}; read intervals with "
                    f"Loci.make(path) (a frame with Loci.from_frame) and loops with Pairs.make(path)")


def _kinds(tracks: dict, reference) -> dict:
    kinds = {label: _kind(label, track) for label, track in tracks.items()}
    if reference is None and "bam" in kinds.values():
        raise ValueError("BAM tracks need a reference for mismatch colouring: pass reference= "
                         "(a FASTA path, a {chrom: str} dict or a FASTA source)")
    return kinds


def _warn(message: str):
    warnings.warn(message, UserWarning, stacklevel=4)


def _frame(kind: str, **cols):
    """A frame with the columns of ``kind`` (empty when no column is given)."""
    import pandas as pd
    spec = _COLUMNS[kind]
    if not cols:
        return pd.DataFrame({k: np.zeros(0, dtype=t) for k, t in spec.items()})
    return pd.DataFrame({k: np.asarray(cols[k], dtype=t) for k, t in spec.items()})


# ── values per track ─────────────────────────────────────────────────────────

def _reference(reference, chrom, start, end):
    """The uppercased bases of ``[start, end)``, ``N`` past the record; ``None`` (one warning)
    when the FASTA lacks the chromosome."""
    from .backends.fasta import open_fasta
    from .genome import _check_names
    src = open_fasta(reference)
    try:
        sizes = src.sizes()
        if _check_names([chrom], sizes):
            _warn(f"the reference lacks {chrom}: the sequence track is empty and BAM reference bases are N")
            return None
        size = sizes[chrom]
        bases = src.fetch(chrom, start, min(end, size)).upper() if start < size else ""
        return bases + "N" * (end - start - len(bases))
    finally:
        if src is not reference:
            src.close()


def _bigwig_frame(label, track, chrom, start, end, n_bins):
    from .backends.bigwig import open_bigwig
    from .genome import _check_names
    n_bins = int(n_bins)
    if n_bins < 1:
        raise ValueError(f"bw_n_bins must be at least 1, got {n_bins}")
    srcs = track if isinstance(track, (list, tuple)) else [track]
    total, lacking = np.zeros(n_bins, np.float64), 0
    for src in srcs:
        h = open_bigwig(src)
        try:
            if _check_names([chrom], h.chroms()):
                lacking += 1
            elif not lacking:
                total += h.stats_array(chrom, start, end, n_bins=n_bins, stat="mean", missing=0.0)
        finally:
            if h is not src:
                h.close()
    if lacking:
        _warn(f"track {label!r}: {lacking} of its {len(srcs)} bigWig file{'s' if len(srcs) > 1 else ''} "
              f"lack{'s' if lacking == 1 else ''} {chrom}; the track is drawn empty")
        return _frame("bigwig")
    edges = start + (np.arange(n_bins + 1, dtype=np.int64) * (end - start)) // n_bins
    return _frame("bigwig", start=edges[:-1], end=edges[1:], value=total / len(srcs))


def _bam_frame(label, path, chrom, start, end, ref, min_baseq, allele_freq):
    import pysam
    from .bam import pileup_counts
    from .genome import _check_names
    h = pysam.AlignmentFile(str(path), "rb")
    try:
        if _check_names([chrom], h.references):
            _warn(f"track {label!r}: the BAM lacks {chrom}; the track is drawn empty")
            return _frame("bam")
        counts = pileup_counts(h, chrom, start, end, min_baseq=min_baseq)
    finally:
        h.close()
    n = end - start
    ref = ref if ref is not None else "N" * n
    depth = counts.sum(axis=0)
    code = _BASE_INDEX[np.frombuffer(ref.encode("ascii", "replace"), np.uint8)]
    known = np.flatnonzero(code >= 0)
    matched = np.zeros(n, np.int64)
    matched[known] = counts[code[known], known]
    frac = (depth - matched) / np.maximum(depth, 1)
    mismatch = (depth > 0) & (frac >= allele_freq)
    return _frame("bam", pos=np.arange(start, end, dtype=np.int64), A=counts[0], C=counts[1],
                  G=counts[2], T=counts[3], depth=depth, ref=np.array(list(ref), dtype=object),
                  mismatch=mismatch)


def _intervals_frame(L: Loci, loc: Locus):
    rows = np.asarray(L.overlap_rows(loc), np.int64)
    return _frame("intervals", row=rows, start=np.maximum(L.starts[rows], loc.start),
                  end=np.minimum(L.ends[rows], loc.end))


def _loops_frame(P: Pairs, chrom, start, end):
    """Cis loops on ``chrom`` whose arc is in view: both centres ordered, ``m2 > m1``."""
    from .genome import _check_names
    code = P.genome.code.get(chrom)
    if code is None:
        _check_names([chrom], P.genome)                   # another naming style raises
        return _frame("loops")
    idx = np.flatnonzero(P.is_cis & (P.anchors.codes[P.a] == code))
    m1 = np.minimum(P.mids1[idx], P.mids2[idx]).astype(np.float64)
    m2 = np.maximum(P.mids1[idx], P.mids2[idx]).astype(np.float64)
    keep = (m2 >= start) & (m1 <= end) & (m2 > m1)
    idx, m1, m2 = idx[keep], m1[keep], m2[keep]
    if "score" in P.cols:
        score = np.asarray(P.cols["score"], np.float64)[idx]
        score = np.where(np.isnan(score), 0.0, score)
    else:
        score = np.ones(len(idx))
    return _frame("loops", pair=idx, mid_a=m1, mid_b=m2, score=score)


def _genes_frame(G: Genes, loc: Locus, max_transcripts):
    """Gene parts in view: genes whose body overlaps the region, ordered by start (longest first
    on ties); per gene its transcripts, canonical first then longest; transcripts stacked greedily
    into lanes (gap 10 % of the span)."""
    start, end = loc.start, loc.end
    S, genes, tr, links, F = G.spans, G.genes, G.transcripts, G.links, G.features
    hit = np.zeros(len(S), bool)
    hit[S.overlap_rows(loc)] = True
    gi = np.flatnonzero(hit[genes.span])
    if not len(gi):
        return _frame("genes")
    g_s, g_e = S.starts[genes.span[gi]], S.ends[genes.span[gi]]
    gi = gi[np.lexsort((-g_e, g_s))]
    gene_rank = np.full(len(genes.span), -1, np.int64)
    gene_rank[gi] = np.arange(len(gi))
    t_gene = tr.gene
    tx = np.flatnonzero(gene_rank[t_gene] >= 0)
    if not len(tx):
        return _frame("genes")
    t_s, t_e = S.starts[tr.span], S.ends[tr.span]
    canonical = np.zeros(len(t_gene), bool)
    if "canonical" in genes:
        c = np.asarray(genes["canonical"])
        canonical[c[c >= 0]] = True
    tx = tx[np.lexsort((-(t_e - t_s)[tx], ~canonical[tx], gene_rank[t_gene[tx]]))]
    if max_transcripts is not None:
        g_of = t_gene[tx]
        first = np.r_[True, g_of[1:] != g_of[:-1]]
        k = np.arange(len(tx))
        tx = tx[k - np.maximum.accumulate(np.where(first, k, 0)) < max_transcripts]
    if not len(tx):
        return _frame("genes")

    gap = (end - start) * 0.1                             # greedy: first lane leaving a gap
    lane = np.empty(len(tx), np.int64)
    lane_end: list = []
    for k, (ts, te) in enumerate(zip(t_s[tx].tolist(), t_e[tx].tolist())):
        for i, last in enumerate(lane_end):
            if ts > last + gap:
                lane_end[i], lane[k] = te, i
                break
        else:
            lane[k] = len(lane_end)
            lane_end.append(te)

    order_of = np.full(len(t_gene), -1, np.int64)        # transcript row -> position in tx
    order_of[tx] = np.arange(len(tx))
    sel = np.flatnonzero((order_of[links.transcript] >= 0) & (links.kind <= 1))
    pos = np.r_[np.arange(len(tx)), order_of[links.transcript[sel]]]
    part = np.r_[np.zeros(len(tx), np.int64), np.asarray(links.kind[sel], np.int64) + 1]
    s = np.maximum(np.r_[t_s[tx], F.starts[links.feature[sel]]], start)
    e = np.minimum(np.r_[t_e[tx], F.ends[links.feature[sel]]], end)
    o = np.lexsort((s, part, pos))
    o = o[e[o] > s[o]]
    return _frame("genes", gene=t_gene[tx[pos[o]]], transcript=tx[pos[o]], lane=lane[pos[o]],
                  part=_PARTS[part[o]], start=s[o], end=e[o])


# ── public: the values ───────────────────────────────────────────────────────

def browser_data(region, tracks: dict, *, bw_n_bins: int = 1000, reference=None, show_sequence: bool = True,
                 bam_min_baseq: int = 15, bam_allele_freq: float = 0.2,
                 genes_max_transcripts: int | None = None) -> dict:
    """The values :func:`browser` draws: ``{label: DataFrame}`` in ``tracks`` order, plus
    ``"_sequence"`` when ``reference`` is given and ``show_sequence`` is true.

    bigWig: ``start, end, value`` (``bw_n_bins`` integer-edged bins, mean per bin, a list
    averaged bin by bin). BAM: ``pos, A, C, G, T, depth, ref, mismatch`` per base. ``Loci``:
    ``row, start, end`` of the rows overlapping the region, clipped. ``Pairs``: ``pair, mid_a,
    mid_b, score`` per arc. ``Genes``: ``gene, transcript, lane, part, start, end`` per part.
    ``"_sequence"``: ``pos, base``. A file lacking the region's chromosome gives one warning
    and an empty frame; another naming style raises ``ValueError``.
    """
    loc = _region(region)
    kinds = _kinds(tracks, reference)
    chrom, start, end = loc.chrom, loc.start, loc.end
    ref = None
    if reference is not None and (show_sequence or "bam" in kinds.values()):
        ref = _reference(reference, chrom, start, end)
    out = {}
    for label, track in tracks.items():
        kind = kinds[label]
        if kind == "bigwig":
            out[label] = _bigwig_frame(label, track, chrom, start, end, bw_n_bins)
        elif kind == "bam":
            out[label] = _bam_frame(label, track, chrom, start, end, ref, bam_min_baseq, bam_allele_freq)
        elif kind == "intervals":
            out[label] = _intervals_frame(track, loc)
        elif kind == "loops":
            out[label] = _loops_frame(track, chrom, start, end)
        else:
            out[label] = _genes_frame(track, loc, genes_max_transcripts)
    if reference is not None and show_sequence:
        out["_sequence"] = (_frame("_sequence") if ref is None else
                            _frame("_sequence", pos=np.arange(start, end, dtype=np.int64),
                                   base=np.array(list(ref), dtype=object)))
    return out


# ── drawing ──────────────────────────────────────────────────────────────────

def _y_scale(ax, peak):
    from matplotlib.ticker import FuncFormatter
    ax.set_ylim(0, peak)
    ax.set_yticks([0, peak])
    ax.tick_params(axis="y", labelsize=6, length=2, pad=1)
    ax.yaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:g}"))


def _peaks(frames, names, column, explicit, share) -> dict:
    """y maximum per track: an explicit value wins, then the shared group's maximum, then the
    track's own; ``1.05 ×`` the maximum, 1 when flat."""
    def top(m):
        return m * 1.05 if m > 0 else 1.0

    def own(n):
        v = frames[n][column].to_numpy()
        return float(v.max()) if len(v) else 0.0
    out = {n: top(own(n)) for n in names}
    for group in share or ():
        members = [n for n in group if n in out]
        if members:
            g = top(max(own(n) for n in members))
            out.update(dict.fromkeys(members, g))
    if isinstance(explicit, dict):
        out.update({n: float(v) for n, v in explicit.items() if n in out})
    elif explicit is not None:
        out = dict.fromkeys(out, float(explicit))
    return out


def _draw_bigwig(ax, f, color, peak):
    v = f["value"].to_numpy()
    if len(v):
        x = np.r_[f["start"].to_numpy(), f["end"].to_numpy()[-1]]
        y = np.r_[v, v[-1]]
        ax.fill_between(x, 0.0, y, facecolor=color, linewidth=0, step="post")
        ax.plot(x, y, color=color, linewidth=0.4, drawstyle="steps-post")
    _y_scale(ax, peak)


def _draw_bam(ax, f, color, peak, base_colors):
    from matplotlib.collections import PatchCollection
    from matplotlib.patches import Rectangle
    if len(f):
        pos = f["pos"].to_numpy()
        ax.fill_between(pos + 0.5, 0.0, f["depth"].to_numpy(), facecolor=color, linewidth=0, step="mid")
        counts = f[["A", "C", "G", "T"]].to_numpy().T.copy()
        counts[:, ~f["mismatch"].to_numpy()] = 0
        code = _BASE_INDEX[np.frombuffer("".join(f["ref"]).encode("ascii", "replace"), np.uint8)]
        known = np.flatnonzero(code >= 0)
        counts[code[known], known] = 0                    # the reference base stays grey
        bottom = np.cumsum(counts, axis=0) - counts       # mismatching bases stacked A, C, G, T
        for b, base in enumerate("ACGT"):
            at = np.flatnonzero(counts[b] > 0)
            if len(at):
                ax.add_collection(PatchCollection(
                    [Rectangle((x, y), 1.0, c) for x, y, c in
                     zip(pos[at].tolist(), bottom[b, at].tolist(), counts[b, at].tolist())],
                    facecolor=base_colors.get(base, _OTHER_BASE), edgecolor="none", zorder=3))
    _y_scale(ax, peak)


def _draw_intervals(ax, f, color):
    from matplotlib.collections import PatchCollection
    from matplotlib.patches import Rectangle
    if len(f):
        ax.add_collection(PatchCollection(
            [Rectangle((a, 0.15), b - a, 0.7) for a, b in zip(f["start"].tolist(), f["end"].tolist())],
            facecolor=color, edgecolor="none"))
    ax.set_ylim(0, 1)
    ax.set_yticks([])


def _draw_loops(ax, f, color, span, arc_points=40):
    """Half-circle arcs, their height capped at half the span: long loops run flat along the
    top of the panel and keep their take-off angle."""
    from matplotlib.collections import LineCollection
    cap = max(1, span) * 0.5
    if len(f):
        m1, m2, sc = f["mid_a"].to_numpy(), f["mid_b"].to_numpy(), f["score"].to_numpy()
        theta = np.linspace(0.0, np.pi, arc_points)
        cx, r = 0.5 * (m1 + m2), 0.5 * (m2 - m1)
        segs = np.stack([cx[:, None] + r[:, None] * np.cos(theta),
                         np.minimum(r[:, None] * np.sin(theta), cap)], axis=2)
        smax = sc.max()
        lw = 0.5 + 1.5 * (sc / smax if smax > 0 else np.zeros_like(sc))
        ax.add_collection(LineCollection(segs, colors=color, linewidths=lw, capstyle="round"))
    ax.set_ylim(0, cap * 1.05)
    ax.set_yticks([])


def _draw_genes(ax, f, G: Genes, color, start):
    from matplotlib.collections import PatchCollection
    from matplotlib.patches import Rectangle
    ax.set_yticks([])
    if not len(f):
        ax.set_ylim(0, 1)
        return
    lane = f["lane"].to_numpy()
    n_lanes = int(lane.max()) + 1
    y = (n_lanes - 1 - lane) + 0.5                       # lane 0 on top
    part, s, e = f["part"].to_numpy(), f["start"].to_numpy(), f["end"].to_numpy()
    for k in np.flatnonzero(part == "body").tolist():
        ax.plot([s[k], e[k]], [y[k], y[k]], color=color, linewidth=1, zorder=1)
    for name, half, z in (("exon", 0.12, 2), ("cds", 0.24, 3)):
        at = np.flatnonzero(part == name)
        if len(at):
            ax.add_collection(PatchCollection(
                [Rectangle((a, c - half), b - a, 2 * half)
                 for a, b, c in zip(s[at].tolist(), e[at].tolist(), y[at].tolist())],
                facecolor=color, edgecolor="none", zorder=z))
    gene = f["gene"].to_numpy()
    _, first = np.unique(gene, return_index=True)
    body_start = G.spans.starts[G.genes.span]
    for k in np.sort(first).tolist():
        g = int(gene[k])
        arrow = {1: "→", 2: "←"}.get(int(G.genes.strand[g]), "")
        ax.text(max(int(body_start[g]), start) - 100, y[k] + 0.14, f"{arrow} {G.genes.gene_name[g]}".strip(),
                fontsize=7, color="#222", ha="left", va="bottom", clip_on=True)
    ax.set_ylim(0, n_lanes + 1)


def _draw_sequence(ax, f, start, end, base_colors):
    """Letters up to 200 bp, a colour strip up to 5 kb, blank beyond."""
    from matplotlib.collections import PatchCollection
    from matplotlib.patches import Rectangle
    ax.set_ylim(0, 1)
    ax.set_yticks([])
    span = end - start
    if not len(f) or span > _SEQ_STRIP:
        return
    pos, base = f["pos"].tolist(), f["base"].tolist()
    if span <= _SEQ_LETTERS:
        fs = min(8.0, max(3.0, 900.0 / span))
        for p, b in zip(pos, base):
            ax.text(p + 0.5, 0.5, b, ha="center", va="center", fontsize=fs, family="monospace",
                    clip_on=True, color=base_colors.get(b, _OTHER_BASE))
        return
    boxes: dict = {}
    for p, b in zip(pos, base):
        boxes.setdefault(b, []).append(Rectangle((p, 0.15), 1.0, 0.7))
    for b, patches in boxes.items():
        ax.add_collection(PatchCollection(patches, facecolor=base_colors.get(b, _OTHER_BASE), edgecolor="none"))


def _format_ruler(ax, start, end):
    from matplotlib.ticker import FuncFormatter
    span = end - start
    unit, div = ("Mb", 1_000_000) if span >= 1_000_000 else ("kb", 1_000) if span >= 1_000 else ("bp", 1)
    ax.xaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{v / div:,.2f} {unit}"))


def _panel_axes(ax, n_panels):
    from matplotlib.axes import Axes
    axes = [ax] if isinstance(ax, Axes) else list(np.ravel(np.asarray(ax, dtype=object)))
    if len(axes) != n_panels or not all(isinstance(a, Axes) for a in axes):
        raise ValueError(f"ax must hold one matplotlib Axes per panel ({n_panels}: one per track, then the "
                         f"sequence track when drawn, then the ruler), got {len(axes)} item(s)")
    return axes


# ── public: the figure ───────────────────────────────────────────────────────

def browser(region, tracks: dict, *, ax=None, figsize=(10, None), dpi: int = 100, track_heights=None,
            colors=None, base_colors=None, bw_n_bins: int = 1000, bw_ymax=None, bw_share=None,
            reference=None, show_sequence: bool = True, bam_min_baseq: int = 15,
            bam_allele_freq: float = 0.2, bam_ymax=None, bam_share=None, label_fontsize: int = 8,
            hspace: float = 0.15, genes_max_transcripts: int | None = None):
    """Draw an IGV-like view of ``region`` (a region string or a Locus) with one panel per track.

    ``tracks`` is an ordered ``{label: source}``: bigWig paths / handles (a list is averaged),
    ``.bam`` paths (``reference`` required), ``Loci``, ``Pairs``, ``Genes``. With ``reference``
    and ``show_sequence`` a sequence track is added; the ruler comes last. ``ax`` takes one axes
    per panel in that order; ``None`` builds a figure with a shared x axis. ``bw_ymax`` /
    ``bam_ymax`` (scalar or per label) win over the groups of ``bw_share`` / ``bam_share``,
    which win over each track's own ``1.05 ×`` maximum. The values drawn are those of
    :func:`browser_data` with the same data keywords.

    Returns ``(fig, {label: Axes})`` plus ``"_axis"`` (the ruler) and, when drawn, ``"_sequence"``.
    """
    loc = _region(region)
    kinds = _kinds(tracks, reference)
    seq_on = reference is not None and show_sequence
    n_panels = len(tracks) + int(seq_on) + 1
    axes = _panel_axes(ax, n_panels) if ax is not None else None
    data = browser_data(loc, tracks, bw_n_bins=bw_n_bins, reference=reference, show_sequence=show_sequence,
                        bam_min_baseq=bam_min_baseq, bam_allele_freq=bam_allele_freq,
                        genes_max_transcripts=genes_max_transcripts)
    chrom, start, end = loc.chrom, loc.start, loc.end

    if axes is None:
        import matplotlib.pyplot as plt
        from matplotlib import gridspec
        sizes = track_heights or {}
        heights = [sizes.get(n, _HEIGHTS[kinds[n]]) for n in tracks]
        heights += ([sizes.get("_sequence", _SEQ_HEIGHT)] if seq_on else []) + [_RULER_HEIGHT]
        w, h = figsize
        fig = plt.figure(figsize=(w, max(2.0, sum(heights) + 0.4) if h is None else h), dpi=dpi)
        gs = gridspec.GridSpec(n_panels, 1, height_ratios=heights, hspace=hspace)
        first = fig.add_subplot(gs[0])
        axes = [first] + [fig.add_subplot(gs[i], sharex=first) for i in range(1, n_panels)]
    else:
        fig = axes[0].figure

    color = colors or {}
    bases = {**_NUC_COLORS, **(base_colors or {})}
    bw_peak = _peaks(data, [n for n in tracks if kinds[n] == "bigwig"], "value", bw_ymax, bw_share)
    bam_peak = _peaks(data, [n for n in tracks if kinds[n] == "bam"], "depth", bam_ymax, bam_share)
    by_name = {}
    for a, (name, kind) in zip(axes, kinds.items()):
        by_name[name] = a
        f, col = data[name], color.get(name, _COLORS[kind])
        if kind == "bigwig":
            _draw_bigwig(a, f, col, bw_peak[name])
        elif kind == "bam":
            _draw_bam(a, f, col, bam_peak[name], bases)
        elif kind == "intervals":
            _draw_intervals(a, f, col)
        elif kind == "loops":
            _draw_loops(a, f, col, end - start)
        else:
            _draw_genes(a, f, tracks[name], col, start)
        a.set_xlim(start, end)
        a.set_ylabel(name, rotation=0, ha="right", va="center", fontsize=label_fontsize, labelpad=10)
        for side in ("top", "right", "bottom") if kind in ("bigwig", "bam") else ("top", "right", "bottom", "left"):
            a.spines[side].set_visible(False)
        a.tick_params(axis="x", which="both", bottom=False, labelbottom=False)

    if seq_on:
        a = axes[len(tracks)]
        by_name["_sequence"] = a
        _draw_sequence(a, data["_sequence"], start, end, bases)
        a.set_xlim(start, end)
        a.set_ylabel("sequence", rotation=0, ha="right", va="center", fontsize=label_fontsize, labelpad=10)
        for side in ("top", "right", "bottom", "left"):
            a.spines[side].set_visible(False)
        a.tick_params(axis="x", which="both", bottom=False, labelbottom=False)

    ruler = axes[-1]
    by_name["_axis"] = ruler
    ruler.set_xlim(start, end)
    ruler.set_ylim(0, 1)
    ruler.set_yticks([])
    for side in ("top", "right", "left"):
        ruler.spines[side].set_visible(False)
    ruler.tick_params(axis="x", labelsize=7, length=3)
    _format_ruler(ruler, start, end)
    ruler.set_xlabel(f"{chrom}:{start:,}-{end:,}", fontsize=label_fontsize)
    return fig, by_name

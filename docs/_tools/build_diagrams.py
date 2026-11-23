#!/usr/bin/env python3
"""Build the design diagrams for the docs site.

    python docs/_tools/build_diagrams.py      # writes docs/_includes/diagrams/*.svg

Pages pull them in with ``{% include diagrams/<name>.svg %}`` inside a
``<figure class="gb-fig">``. Each function below draws one figure on explicit
coordinates (one claim per figure; the caption lives in the page).
"""
from __future__ import annotations

import math
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from svg import Diagram  # noqa: E402

OUT = Path(__file__).resolve().parent.parent / "_includes" / "diagrams"
FIGS = {}


def fig(fn):
    FIGS[fn.__name__.replace("_", "-")] = fn
    return fn


def row_label(d, y, title, sub=None, x=88):
    d.text(x, y, title.upper(), "cap", "end")
    if sub:
        d.text(x, y + 14, sub, "s", "end")


# ════════════════════════════════════════════════════════════════════════
# Overview
# ════════════════════════════════════════════════════════════════════════

@fig
def overview():
    d = Diagram("overview", 960, 652,
                "Package map: drawing and viewer modules read results; analyses take tables; every table "
                "is built on Genome, Loci and Locus; whole-set work runs on one library per family; readers "
                "turn each kind of input into a table once, and tables leave through to_* methods and the "
                "Arrow and dataframe protocols.")
    X0, X1, LX = 110, 940, 98
    # ── plot row: five modules over the five analyses
    W5 = (X1 - X0 - 4 * 10) / 5
    xs5 = [X0 + i * (W5 + 10) for i in range(5)]
    row_label(d, 34, "Plot", "reads results", x=LX)
    plots = (("signal_draw", "heatmaps · profiles"), ("motifs_draw", "logos · archetypes"),
             ("architecture_draw", "graph layouts"), ("browserview · igv", "region figures · IGV"),
             ("View", "one-file HTML browser"))
    for x, (t, s) in zip(xs5, plots):
        d.node(x, 14, W5, 46, t, s, mono=True)
        d.arrow([(x + W5 / 2, 62), (x + W5 / 2, 84)])
    # ── analyses row
    row_label(d, 112, "Analyses", "functions", x=LX)
    ana = (("signal", "bigWig → cube", "rows × tracks × bins", "green"),
           ("motifs", "FASTA + Library", "count matrices", "navy"),
           ("loops", "fithichip · maps", "mustache · hiccups", "purple"),
           ("se · stats", "super-enhancers", "tests · backgrounds", ""),
           ("hichip · bam", "short-range tracks", "BAM coverage", ""))
    for x, (t, s, s2, k) in zip(xs5, ana):
        d.node(x, 86, W5, 62, t, s, kind=k, mono=True, sub2=s2)
        d.line([(x + W5 / 2, 150), (x + W5 / 2, 160)])
    d.line([(xs5[0] + W5 / 2, 160), (xs5[4] + W5 / 2, 160)])
    d.arrow([(525, 160), (525, 176)])
    d.text(533, 172, "take tables as objects", "lbl", "start")
    # ── tables row
    W6 = (X1 - X0 - 5 * 8) / 6
    row_label(d, 206, "Tables", "records → rows", x=LX)
    tabs = (("Genes", "3 record tables", "→ 3 interval tables", None, "navy"),
            ("Expression", "features × samples", "layers", None, "navy"),
            ("Pairs", "loops → rows of", "one anchor table", None, "purple"),
            ("Contacts", ".cool · .mcool", "one resolution", None, "purple"),
            ("Architecture", "vertex = Loci row", "edges: src · tgt", None, "purple"),
            ("Atlas", "interval index", "per chromosome:", "4 layers, remainder", "navy"))
    for i, (t, s, s2, s3, k) in enumerate(tabs):
        x = X0 + i * (W6 + 8)
        d.rect(x, 178, W6, 72, f"bx {k}")
        y = 200 if s3 else 206
        d.text(x + W6 / 2, y, t, "t")
        for j, line in enumerate(l for l in (s, s2, s3) if l):
            d.text(x + W6 / 2, y + 16 + 14 * j, line, "s")
        d.line([(x + W6 / 2, 252), (x + W6 / 2, 262)])
    d.line([(X0 + W6 / 2, 262), (X1 - W6 / 2, 262)])
    d.arrow([(525, 262), (525, 290)])
    d.text(533, 281, "built on Genome · Loci · Locus", "lbl", "start")
    # ── core row
    row_label(d, 336, "Core", "numpy columns", x=LX)
    d.rect(X0, 292, 190, 100, "bx")
    d.text(X0 + 95, 316, "Genome", "t")
    d.text(X0 + 95, 332, "names ↔ int codes · sizes", "s")
    d.chip(X0 + 20, 342, 150, 22, "codes[i] → names", "white")
    d.text(X0 + 95, 380, "one per family of tables", "s")
    lx = X0 + 204
    d.rect(lx, 292, 430, 100, "bx green")
    d.text(lx + 16, 316, "Loci", "t", "start")
    d.text(lx + 56, 316, "each interval once · row number = the join key", "s", "start")
    cx = lx + 16
    for w, s in ((80, "codes int32"), (86, "starts int64"), (74, "ends int64"), (86, "strands int8"),
                 (44, "cols")):
        d.chip(cx, 326, w, 22, s, "white", "ms")
        cx += w + 6
    d.text(lx + 16, 366, "every array read-only: columns are replaced, never edited", "s", "start")
    d.text(lx + 16, 382, "kept on first use: start order, axis positions, layers", "s", "start")
    ux = lx + 444
    d.rect(ux, 292, X1 - ux, 100, "bx green")
    d.text((ux + X1) / 2, 316, "Locus", "t")
    d.text((ux + X1) / 2, 332, "one interval", "s")
    d.chip(ux + 16, 342, X1 - ux - 32, 22, "L[i] → LocusView", "white", "ms")
    d.text((ux + X1) / 2, 380, "read-only view of row i", "s")
    # ── engines band
    d.arrow([(525, 394), (525, 422)])
    d.text(533, 413, "whole-set work runs on", "lbl", "start")
    row_label(d, 466, "Engines", "one per family", x=LX)
    ex0, ex1 = 140, 910
    d.rect(ex0, 424, ex1 - ex0, 92, "bx page")
    d.text(ex0 + 16, 443, "one library per family · no call takes an engine argument · each imported on first use",
           "s", "start")
    fams = (("intervals", "numpy kernels", "green"), ("bigWig", "pybigtools", "green"),
            ("motifs", "lightmotif", "navy"), ("FASTA", ".fai + mmap", "navy"),
            ("text files", "polars", ""), ("contacts", "cooler", "purple"), ("graphs", "graph-tool", "purple"))
    WE = (ex1 - ex0 - 32 - 6 * 8) / 7
    for j, (fam, eng, k) in enumerate(fams):
        x = ex0 + 16 + j * (WE + 8)
        d.rect(x, 454, WE, 50, f"bx {k}" if k else "bx")
        d.text(x + WE / 2, 474, fam, "t")
        d.text(x + WE / 2, 492, eng, "m")
    # ── in / out band
    row_label(d, 580, "In · out", "objects inside", x=LX)
    by = 536
    d.rect(X0, by, X1 - X0, 106, "bx page")
    d.text(X0 + 16, by + 20, "IN", "cap", "start")
    d.text(X0 + 62, by + 20, "Loci.make · Loci.from_frame · Loci.from_records · Genes.make · Pairs.make · "
                             "Expression.make", "ms", "start")
    d.text(X0 + 62, by + 36, "Atlas.make · Contacts.open · gb.load_motifs · gb.read_fasta   (one reader per "
                             "kind of input)", "ms", "start")
    d.text(X0 + 16, by + 58, "OUT", "cap", "start")
    d.text(X0 + 62, by + 58, "to_pandas · to_polars · to_arrow · to_numpy · to_bed · to_bedpe · to_gtf · save",
           "ms", "start")
    d.text(X0 + 62, by + 74, "__arrow_c_stream__ · __dataframe__ · __narwhals_dataframe__ → polars, DuckDB, "
                             "seaborn, altair", "ms", "start")
    d.text(X0 + 16, by + 96, "in between, a function takes objects: a Loci, a Pairs, a Genes, a region string "
                             "or a Locus; anything else raises TypeError", "s", "start")
    d.arrow([(124, by - 2), (124, 394)])
    d.arrow([(926, 394), (926, by - 2)])
    return d


# ════════════════════════════════════════════════════════════════════════
# Loci
# ════════════════════════════════════════════════════════════════════════

@fig
def loci_setops():
    d = Diagram("loci-setops", 880, 232,
                "Set algebra keeps whole rows: A & B keeps every A interval that touches B, A − B keeps the "
                "rest, and merge fuses overlapping or book-ended intervals.")
    X0, X1 = 150, 860
    sx = lambda p: X0 + p * (X1 - X0) / 1000
    A = [(40, 130), (190, 300), (360, 430), (520, 640), (700, 760), (860, 950)]
    B = [(110, 160), (270, 330), (560, 590), (600, 680), (880, 900)]
    hit = lambda a: any(s < a[1] and a[0] < e for s, e in B)
    rows = [("A", "Loci", A, "fn"), ("B", "Loci", B, "fp")]
    y = 30
    for name, sub, ivs, k in rows:
        d.text(20, y + 4, name, "tm", "start")
        d.line([(X0, y), (X1, y)], "ln faint")
        for s, e in ivs:
            d.interval(sx(s), sx(e), y, 12, k)
        y += 36
    # results
    res = [("A & B", [a for a in A if hit(a)], "rows of A that touch B, kept whole"),
           ("A − B", [a for a in A if not hit(a)], "rows of A that touch nothing in B"),
           ("(A + B).merge()", None, "overlapping or book-ended rows fuse")]
    y += 10
    d.line([(20, y - 18), (X1, y - 18)], "grid")
    for name, ivs, note in res:
        d.text(20, y + 4, name, "tm", "start")
        d.line([(X0, y), (X1, y)], "ln faint")
        if ivs is None:
            allv = sorted(A + B)
            merged = [list(allv[0])]
            for s, e in allv[1:]:
                if s <= merged[-1][1]:
                    merged[-1][1] = max(merged[-1][1], e)
                else:
                    merged.append([s, e])
            ivs = merged
            k = "fg"
        else:
            k = "fn"
        for s, e in ivs:
            d.interval(sx(s), sx(e), y, 12, k)
        d.text(X1, y + 20, note, "s", "end")
        y += 44
    # ghost outlines of the dropped A rows on the A & B line
    return d


@fig
def loci_index():
    d = Diagram("loci-index", 940, 284,
                "What a Loci keeps for lookups: its start order, its starts and ends on the genome axis, "
                "whether it is nested, and its layers. Inside a layer starts and ends both ascend, so the rows "
                "overlapping one region [s, e) are one run of each layer, found by two bisects, and the lookup "
                "stops at the first layer with no hit.")
    X0, X1 = 150, 640
    sx = lambda p: X0 + p * (X1 - X0) / 1000
    # what the table keeps, built on first use
    row_label(d, 28, "Kept", "on first use", x=104)
    x = 116
    for lab, w in (("start order", 100), ("axis starts · ends", 150), ("nested = True", 110), ("layers", 70)):
        d.chip(x, 12, w, 24, lab, "green" if lab == "layers" else "white")
        x += w + 10
    d.text(x + 4, 28, "read-only coordinates: none of it goes stale", "s", "start")
    # a nested table, rows in start order, split into layers by the rule of _intervals.Layers
    ivs = [(40, 290), (80, 200), (100, 160), (300, 520), (340, 420), (360, 400), (440, 500),
           (560, 680), (600, 660), (690, 940), (720, 800), (740, 770)]
    s, e = 420, 480
    layers, rest = [], list(range(len(ivs)))
    while rest:
        top, reach = [], -1
        for i in rest:
            if ivs[i][1] >= reach:
                top.append(i)
            reach = max(reach, ivs[i][1])
        layers.append(top)
        rest = [i for i in rest if i not in top]
    # the region
    d.rect(sx(s), 58, sx(e) - sx(s), 164, "bx hl", r=3)
    d.text((sx(s) + sx(e)) / 2, 52, "[s, e)", "ms")
    d.text(678, 66, "RUN OF EACH LAYER", "cap", "start")
    d.text(678, 80, "[#(ends ≤ s), #(starts < e))", "ms", "start")
    subs = ("outermost rows", "inside layer 0", "inside layer 1")
    for k, rows in enumerate(layers):
        y = 106 + 50 * k
        row_label(d, y + 4, f"Layer {k}", subs[k], x=104)
        d.line([(X0, y), (X1, y)], "ln faint")
        for i in rows:
            a, b = ivs[i]
            d.interval(sx(a), sx(b), y, 12, "fg" if a < e and s < b else "fnl", title=f"row {i}  [{a}, {b})")
            d.text(sx(a) + 2, y - 11, str(i), "ms", "start")
        lo = sum(ivs[i][1] <= s for i in rows)
        hi = sum(ivs[i][0] < e for i in rows)
        if hi > lo:
            d.text(678, y + 4, f"[{lo}, {hi})  →  row {', '.join(str(i) for i in rows[lo:hi])}", "m", "start")
        else:
            d.text(678, y + 4, f"[{lo}, {hi})  empty  →  stop", "m", "start")
        if k < len(layers) - 1:
            d.arrow([(664, y + 10), (664, y + 40)], "faint")
    d.text(sx(420) - 3, 178, "ends at s: not in the run", "ms", "end")
    # the answer
    d.rich(X0, 250, [("L.overlap_rows(region)  →  array([3, 6])", "m"), ("  ·  the rows of the runs, ascending", None)])
    for x, k, lab in ((682, "fg", "in a run"), (770, "fnl", "outside")):
        d.interval(x - 4, x + 14, 246, 10, k)
        d.text(x + 20, 250, lab, "s", "start")
    d.text(X0, 272, "a table that is not nested has one layer · rows nested deeper than 4 layers go to a remainder "
                    "block, scanned with a filter", "s", "start")
    return d


# ════════════════════════════════════════════════════════════════════════
# Genes
# ════════════════════════════════════════════════════════════════════════

@fig
def genes_model():
    d = Diagram("genes-model", 940, 500,
                "Genes.make reads a GTF with polars into three record tables, genes, transcripts and links, "
                "whose pointer columns hold row numbers into three Loci of distinct intervals, spans, tss and "
                "features, on one Genome; records that share an interval point to the same row.")
    d.rect(20, 12, 404, 26, "bx dark")
    d.text(32, 29, 'chr1  x  gene  1001  5000  .  +  .  gene_id "G1"; …', "m w", "start")
    d.arrow([(430, 25), (462, 25)])
    d.text(470, 29, "Genes.make, read with polars: start − 1, end kept, each interval once", "s", "start")
    d.text(20, 62, "RECORD TABLES · PROPS OF NUMPY COLUMNS", "cap", "start")
    d.text(650, 62, "INTERVAL TABLES · LOCI ON ONE GENOME", "cap", "start")
    ends = {}

    def table(name, x, y, w, kind, note, cols, rows, hl_cells=(), hl_rows=()):
        """cols = [(name, width, pointer target or None)]; records the anchor of each marked row in ``ends``."""
        top = 63 if any(to for _, _, to in cols) else 50
        d.rect(x, y, w, top + 17 * (len(rows) - 1) + 10, f"bx {kind}")
        d.text(x + 10, y + 18, name, "t", "start")
        d.text(x + w - 10, y + 18, note, "s", "end")
        for i in hl_rows:
            d.rect(x + 6, y + top + 17 * i - 12, w - 12, 16, "bx hl", r=3)
            ends[name, i] = (x, y + top + 17 * i - 4)
        cx = x + 10
        for j, (col, cw, to) in enumerate(cols):
            d.text(cx + 2, y + 34, col, "s ink-navy" if to else "s", "start")
            if to:
                d.text(cx + 2, y + 47, f"→ {to}", "ms", "start")
            for i, r in enumerate(rows):
                yy = y + top + 17 * i
                if (i, j) in hl_cells:
                    d.rect(cx - 2, yy - 12, 22, 16, "bx hl", r=3)
                    ends[name, i] = (cx + 20, yy - 4)
                v = r[j]
                if isinstance(v, tuple):
                    d.rich(cx + 2, yy, [(v[0], "m"), (f" {v[1]}", "ms")])
                else:
                    d.text(cx + 2, yy, str(v), "ms" if j == 0 else "m", "start")
            cx += cw

    lx, lw, rx, rw = 20, 380, 650, 270
    table("genes", lx, 72, lw, "navy", "Props · 3 records",
          [("row", 34, None), ("gene_id", 62, None), ("gene_name", 86, None), ("strand", 54, None),
           ("tss", 44, "tss"), ("span", 50, "spans")],
          [(0, "G1", "GENE_A", "+", 0, 0), (1, "G2", "GENE_B", "−", 1, 1), (2, "G3", "GENE_C", "+", 2, 2)],
          hl_cells={(0, 5)})
    table("transcripts", lx, 193, lw, "navy", "Props · 4 records",
          [("row", 34, None), ("transcript_id", 108, None), ("gene", 62, "genes"), ("tss", 44, "tss"),
           ("span", 50, "spans")],
          [(0, "T1", 0, 0, 0), (1, "T1b", 0, 3, 3), (2, "T2", 1, 1, 1), (3, "T3", 2, 2, 2)],
          hl_cells={(0, 4)})
    table("links", lx, 331, lw, "navy", "Props · 13 records, first 5",
          [("row", 34, None), ("transcript", 90, "transcripts"), ("kind", 70, None), ("exon_number", 96, None),
           ("feature", 70, "features")],
          [(0, 0, ("0", "exon"), 1, 0), (1, 0, ("0", "exon"), 2, 1), (2, 0, ("0", "exon"), 3, 2),
           (3, 0, ("1", "CDS"), 1, 3), (4, 0, ("1", "CDS"), 2, 1)],
          hl_cells={(1, 4), (4, 4)})
    loci_cols = [("row", 34, None), ("chrom", 52, None), ("start", 62, None), ("end", 62, None), ("strand", 46, None)]
    table("spans", rx, 72, rw, "green", "Loci · 4 rows", loci_cols,
          [(0, "chr1", 1000, 5000, "+"), (1, "chr1", 10000, 11000, "−"), (2, "chr2", 20000, 30000, "+"),
           (3, "chr1", 2000, 5000, "+")], hl_rows={0})
    table("tss", rx, 198, rw, "green", "Loci · 4 rows of 1 bp", loci_cols,
          [(0, "chr1", 1000, 1001, "+"), (1, "chr1", 10999, 11000, "−"), (2, "chr2", 20000, 20001, "+"),
           (3, "chr1", 2000, 2001, "+")])
    table("features", rx, 324, rw, "green", "Loci · 12 rows, first 5", loci_cols,
          [(0, "chr1", 1000, 1200, "+"), (1, "chr1", 2000, 2500, "+"), (2, "chr1", 4000, 5000, "+"),
           (3, "chr1", 1100, 1200, "+"), (4, "chr1", 4000, 4300, "+")], hl_rows={1})

    def link(src, dst):
        (x1, y1), (x2, y2) = ends[src], ends[dst]
        mx = (lx + lw + x2) / 2
        d.path(f"M{x1},{y1} L{lx + lw},{y1} C{mx},{y1} {mx},{y2} {x2 - 6},{y2}", "ln navy")
        d.head(x2, y2, 0, "hd navy", 7)
    for src, dst in ((("genes", 0), ("spans", 0)), (("transcripts", 0), ("spans", 0)),
                     (("links", 1), ("features", 1)), (("links", 4), ("features", 1))):
        link(src, dst)
    d.text(525, 98, "GENE_A and T1 share", "s")
    d.text(525, 112, "spans row 0", "s")
    d.text(525, 470, "an exon of T1 and a CDS piece", "s")
    d.text(525, 484, "share features row 1", "s")
    return d


@fig
def genes_annot():
    d = Diagram("genes-annot", 940, 292,
                "labels(L, r=) checks each CRE against five interval sets in a fixed order: the promoter "
                "windows of the gene starts, built per call from r, then annot['utr5'], annot['utr3'], "
                "annot['exon'] and annot['body']; the first set it touches names it, and a CRE that touches "
                "none is Intergenic.")
    X0, X1 = 250, 920
    sx = lambda p: X0 + p * (X1 - X0) / 1000
    # gene model
    d.text(20, 36, "gene model", "s", "start")
    d.line([(sx(120), 32), (sx(820), 32)], "ln navy thin")
    for a, b, k, h in ((120, 215, "fnl", 8), (215, 230, "fn", 14), (330, 390, "fn", 14), (520, 580, "fn", 14),
                       (700, 735, "fn", 14), (735, 820, "fnl", 8)):
        d.interval(sx(a), sx(b), 32, h, k)
    d.path(f"M{sx(120)},26 L{sx(120)},14 L{sx(160)},14", "ln navy")
    d.head(sx(160) + 1, 14, 0, "hd navy", 6)
    d.text(sx(120) - 6, 18, "TSS", "ms", "end")
    # CRE row
    cres = [("Promoter-TSS", 62, 80), ("5UTR", 198, 210), ("Exonic", 340, 360), ("Intronic", 440, 460),
            ("3UTR", 760, 780), ("Intergenic", 900, 920)]
    d.text(20, 66, "CREs", "s", "start")
    for _, a, b in cres:
        d.interval(sx(a), sx(b), 62, 10, "fg")
    tracks = [("promoters(r)", "gene starts ± r", [(50, 190)]), ("annot['utr5']", "5′ UTRs", [(120, 215)]),
              ("annot['utr3']", "3′ UTRs", [(735, 820)]),
              ("annot['exon']", "exons", [(120, 230), (330, 390), (520, 580), (700, 820)]),
              ("annot['body']", "gene bodies", [(120, 820)])]
    ys = [96 + i * 30 for i in range(5)]
    for k, ((name, sub, ivs), y) in enumerate(zip(tracks, ys)):
        d.text(20, y + 4, f"{k + 1}", "cap", "start")
        d.text(36, y + 4, name, "m", "start")
        d.text(X0 - 12, y + 4, sub, "s", "end")
        d.line([(X0, y), (X1, y)], "ln faint")
        for a, b in ivs:
            d.interval(sx(a), sx(b), y, 10, "fnl")
    # guides + first-hit dots
    for lab, a, b in cres:
        cx = sx((a + b) / 2)
        d.line([(cx, 70), (cx, ys[-1] + 14)], "ln faint dash")
        first = True
        for (name, _, ivs), y in zip(tracks, ys):
            if any(s0 < b and a < e0 for s0, e0 in ivs):
                d.circle(cx, y, 5.5 if first else 4, "dot green" if first else "dot muted")
                first = False
        w = max(52, 12 + 6.3 * len(lab))
        d.chip(cx - w / 2, ys[-1] + 26, w, 22, lab, "green" if lab != "Intergenic" else "", "s")
    d.text(20, ys[-1] + 41, "LABELS[code]", "m", "start")
    d.text(20, ys[-1] + 66, "set 1 is built on each call from r · sets 2–5 are cached in genes.annot", "s", "start")
    d.text(X1, ys[-1] + 66, "filled dot = first set hit (wins) · grey = later sets, ignored", "s", "end")
    return d


@fig
def genes_isoforms():
    d = Diagram("genes-isoforms", 940, 262,
                "select_isoforms keeps isoforms whose TSS window overlaps a peak, picks the longest of those, "
                "and points the gene's body and TSS at it; no transcript is removed.")
    X0, X1 = 110, 690
    sx = lambda p: X0 + p * (X1 - X0) / 1000
    r = 35
    iso = [("T_long", 100, False, "✗  no peak in its TSS window"), ("T_mid", 380, True, "✓  peak · longest supported"),
           ("T_short", 560, True, "✓  peak")]
    ys = [80, 118, 156]
    # TSS windows as columns from the peak track down to the isoform
    for (name, tss, ok, _), y in zip(iso, ys):
        d.rect(sx(tss - r), 18, sx(tss + r) - sx(tss - r), y - 18 + 14, "bx hl" if ok else "bx ghost", r=4)
    d.text(20, 34, "ATAC peaks", "s", "start")
    d.line([(X0, 30), (X1, 30)], "ln faint")
    for a, b in ((358, 398), (545, 575), (760, 790)):
        d.interval(sx(a), sx(b), 30, 12, "fg")
    for (name, tss, ok, note), y in zip(iso, ys):
        d.text(20, y + 4, name, "m", "start")
        d.line([(sx(tss), y), (sx(950), y)], "ln navy thin")
        d.interval(sx(tss), sx(tss + 40), y, 12, "fn")
        d.interval(sx(880), sx(950), y, 12, "fn")
        d.text(712, y + 4, note, "s", "start")
    d.text(sx(100), 186, "TSS ± r", "s")
    # result
    y = 222
    d.text(20, y + 4, "Gene", "t", "start")
    d.rect(sx(100), y - 7, sx(950) - sx(100), 14, "bx ghost", r=3)
    d.interval(sx(380), sx(950), y, 14, "fn")
    d.text(712, y - 2, "canonical = T_mid: genes.span and", "s", "start")
    d.text(712, y + 12, "genes.tss point to it", "s", "start")
    d.text(sx(100) + 4, y + 26, "the gene record's own body stays a row of spans", "s", "start")
    return d


# ════════════════════════════════════════════════════════════════════════
# signal
# ════════════════════════════════════════════════════════════════════════

@fig
def signal_cube():
    d = Diagram("signal-cube", 900, 268,
                "signal() turns each row into a window around its centre, reads n_bins base-exact summaries "
                "of that window from the bigWig through pybigtools, and writes them into one row of the cube.")
    # loci table
    d.text(20, 26, "LOCI", "cap", "start")
    cols = (("chrom", 20), ("start", 76), ("end", 146))
    for name, x in cols:
        d.text(x + 6, 46, name, "s", "start")
    rows = [("chr1", "10,400", "10,900"), ("chr1", "88,050", "88,700"), ("chr2", "3,100", "3,350"),
            ("chr2", "41,000", "41,600"), ("chrX", "8,800", "9,420")]
    for i, row in enumerate(rows):
        y = 56 + i * 26
        d.rect(20, y, 200, 24, "bx hl" if i == 1 else "bx", r=4)
        for (name, x), v in zip(cols, row):
            d.text(x + 6, y + 16, v, "m", "start")
    # signal panel
    X0, X1 = 300, 590
    d.text(X0, 26, "BIGWIG TRACK t", "cap", "start")
    base = 158
    pts = []
    for k in range(0, 101):
        x = X0 + k * (X1 - X0) / 100
        v = 18 + 70 * math.exp(-((k - 48) / 13) ** 2) + 22 * math.exp(-((k - 80) / 6) ** 2) + 6 * math.sin(k / 3)
        pts.append((x, base - v))
    d.path("M" + " L".join(f"{x:.1f},{y:.1f}" for x, y in pts) + f" L{X1},{base} L{X0},{base} Z", "iv fl")
    d.line(pts, "ln thin")
    d.line([(X0, base), (X1, base)], "ln faint")
    nb = 10
    for b in range(nb):
        x0 = X0 + b * (X1 - X0) / nb
        x1 = X0 + (b + 1) * (X1 - X0) / nb
        seg = [y for x, y in pts if x0 <= x <= x1]
        mean = sum(base - y for y in seg) / len(seg)
        d.rect(x0 + 3, base - mean, x1 - x0 - 6, mean, "iv fn", r=2)
        if b:
            d.line([(x0, 50), (x0, base)], "grid")
    d.line([(X0, base + 12), (X0, base + 18), (X1, base + 18), (X1, base + 12)], "ln")
    d.text((X0 + X1) / 2, base + 34, "centre ± flank (the row itself with span=True), split into n_bins", "s")
    d.text((X0 + X1) / 2, base + 52, "stats_array(chrom, left, right, n_bins=, stat=agg)", "ms")
    d.text((X0 + X1) / 2, base + 68, "one base-exact read per window, through pybigtools", "s")
    d.arrow([(222, 81), (X0 - 10, 81)])
    # cube
    gx, gy, cw, ch = 652, 62, 18, 22
    for t, off in ((2, 24), (1, 12), (0, 0)):
        for i in range(5):
            for b in range(nb):
                x, y = gx + b * cw + off, gy + i * ch - off
                d.rect(x, y, cw - 2, ch - 2, ("iv fn" if i == 1 else "iv fl") if t == 0 else "chip", r=2)
    d.text(gx - 8, gy + 2.5 * ch, "loci", "s", "end")
    d.text(gx + nb * cw / 2, gy + 5 * ch + 18, "bins", "s")
    d.text(gx + 24, gy - 32, "one grid per track", "s", "start")
    d.arrow([(X1 + 10, 81), (gx - 6, 88)])
    d.text(gx + nb * cw / 2, gy + 5 * ch + 40, "cube[i, t, :]", "m")
    d.text(gx + nb * cw / 2, gy + 5 * ch + 56, "(n_loci × n_tracks × n_bins)", "ms")
    d.text(gx + nb * cw / 2, gy + 5 * ch + 74, "− strand rows: bins reversed", "s")
    return d


@fig
def signal_parallel():
    d = Diagram("signal-parallel", 920, 336,
                "With workers > 1 the cube lives in shared memory; the work is split into (track range × "
                "row range) slabs, and each worker process opens its bigWig files by path and fills its "
                "slab in place, so nothing is copied back through pipes.")
    d.rect(20, 10, 370, 250, "bx page")
    d.text(36, 32, "main process", "t", "start")
    d.text(36, 48, "SharedMemory cube · copied out once, then unlinked", "s", "start")
    slabs = [("0", "[0, n/2)"), ("0", "[n/2, n)"), ("1", "[0, n/2)"), ("1", "[n/2, n)")]
    for k, (t, rows) in enumerate(slabs):
        y = 66 + k * 46
        on = k == 1
        d.rect(36, y, 338, 38, "bx green" if on else "bx", r=4)
        d.text(52, y + 17, f"track {t}", "m", "start")
        d.text(52, y + 31, f"rows {rows}", "ms", "start")
        for b in range(10):
            d.rect(190 + b * 16, y + 9, 13, 20, "iv fg" if on else "iv fl", r=2)
        d.rect(560, y, 340, 38, "bx green" if on else "bx")
        d.text(576, y + 17, f"worker {k + 1}", "t", "start")
        d.text(576, y + 31, f"opens track {t} by its path · fills rows {rows}", "s", "start")
        d.arrow([(558, y + 19), (378, y + 19)], "green" if on else "faint")
    d.text(472, 58, "writes its slab in place", "lbl")
    d.text(20, 284, "track ranges: min(workers, n_tracks) · row ranges per track range: workers // track ranges",
           "s", "start")
    d.text(20, 302, "workers is capped at min(workers, n_tracks · ⌈n_loci / 1000⌉, CPUs this process may use); "
           "None asks for half of them", "s", "start")
    d.text(20, 320, "paths only: an open handle with workers > 1 raises · the cube equals the one of workers=1",
           "s", "start")
    return d


# ════════════════════════════════════════════════════════════════════════
# motifs
# ════════════════════════════════════════════════════════════════════════

@fig
def motifs_block():
    d = Diagram("motifs-block", 900, 290,
                "The windows are joined and striped once; lightmotif scans each motif over the whole block in "
                "one call, and hits are mapped back to their window, dropping any that cross a boundary.")
    X0 = 20
    W = 120
    # windows
    d.text(X0, 24, "WINDOWS · centre ± r", "cap", "start")
    for i in range(5):
        x = X0 + i * (W + 10)
        d.rect(x, 34, W, 18, "iv fnl", r=3)
        d.text(x + W / 2, 47, f"w{i}", "ms")
    d.arrow([(320, 58), (320, 86)])
    d.text(328, 76, "join, stripe once", "lbl", "start")
    # block
    y = 128
    d.text(X0, 100, "ONE STRIPED BLOCK", "cap", "start")
    d.text(162, 100, "· hits of motif j from one lightmotif scan", "s", "start")
    BW = 5 * W
    for i in range(5):
        d.rect(X0 + i * W, y, W, 22, "iv fnl" if i % 2 == 0 else "iv fl", r=0)
        d.text(X0 + i * W, y + 38, f"{2 * i}r" if i else "0", "ms", "middle")
    d.text(X0 + BW, y + 38, "10r", "ms", "middle")
    # windows are W=120 wide: w0 2 · w1 0 · w2 3 · w3 1 · w4 1 (the 476 hit straddles w3|w4)
    hits = [(46, "ok"), (88, "ok"), (262, "ok"), (300, "ok"), (330, "ok"), (410, "ok"), (476, "x"), (560, "ok")]
    for hx, kind in hits:
        x = X0 + hx
        if kind == "x":
            d.rect(x - 2, y - 14, 18, 8, "iv fw", r=2)
            d.text(x - 6, y - 20, "crosses w3 | w4: dropped", "s", "start")
        else:
            d.rect(x - 2, y - 14, 12, 8, "iv fg", r=2)
    # counts
    yc = 210
    d.arrow([(320, 176), (320, yc - 8)])
    d.text(328, 194, "window = searchsorted(offsets, pos) · bincount", "lbl", "start")
    for i, c in enumerate((2, 0, 3, 1, 1)):
        x = X0 + i * W
        d.rect(x + 30, yc, 60, 30, "bx green" if c else "bx", r=6)
        d.text(x + 60, yc + 20, str(c), "t")
    d.text(X0, yc + 52, "= column j of the hit matrix (÷ motif width if norm=True)", "s", "start")
    # matrix
    mx, my, cw, ch = 690, 60, 22, 26
    d.text(mx, 40, "LOCI × MOTIFS", "cap", "start")
    for i in range(5):
        for j in range(7):
            d.rect(mx + j * cw, my + i * ch, cw - 3, ch - 3, "iv fg" if j == 3 else "chip", r=3)
    d.text(mx + 3 * cw + 9, my + 5 * ch + 16, "j", "m")
    d.text(mx, my + 5 * ch + 48, "motifs are split across", "s", "start")
    d.text(mx, my + 5 * ch + 62, "worker processes; each", "s", "start")
    d.text(mx, my + 5 * ch + 76, "holds one copy of the block", "s", "start")
    d.arrow([(X0 + BW + 12, yc + 15), (mx + 3 * cw + 2, my + 5 * ch + 22)], "green")
    return d


# ════════════════════════════════════════════════════════════════════════
# BEDPE & pairs
# ════════════════════════════════════════════════════════════════════════

@fig
def bedpe_reader():
    d = Diagram("bedpe-reader", 940, 284,
                "Pairs.make reads a BEDPE with polars, keeps each distinct anchor interval once in P.anchors "
                "(a Loci) and stores, per loop, the rows of its two anchors in P.a and P.b, with name and score "
                "in P.cols; Architecture.make, the browser and Pairs.overlaps take that table.")
    # the file: loops.bedpe of the guide
    d.rect(20, 30, 262, 224, "bx dark")
    d.text(34, 50, "LOOPS.BEDPE", "cap", "start")
    rows = (("chr1", "900", "1100", "chr1", "4900", "5100", "l1"),
            ("chr1", "1900", "2100", "chr1", "10900", "11100", "l2"),
            ("chr1", "900", "1100", "chr2", "500", "600", "l3"),
            ("chr2", "500", "600", "chr2", "5000", "5100", "l4"))
    cols = ((34, "start"), (94, "end"), (128, "end"), (140, "start"), (202, "end"), (240, "end"), (258, "middle"))
    for i, r in enumerate(rows):
        for (x, a), v in zip(cols, r):
            d.text(x, 80 + i * 24, v, "ms w", a)
    d.text(34, 186, "+ score · strand1 · strand2 · col11 …", "s w2", "start")
    d.text(34, 218, "a frame: Pairs.from_frame", "s w2", "start")
    d.text(34, 234, "Parquet: Pairs.load", "s w2", "start")
    d.arrow([(284, 140), (336, 140)])
    d.text(310, 128, "make", "ms")
    d.text(310, 158, "polars", "ms")
    # the Pairs: anchors once, loops by row
    px = 338
    d.rect(px, 30, 404, 224, "bx purple")
    d.text(px + 14, 52, "Pairs", "t", "start")
    d.text(px + 60, 52, "each anchor once, each loop by row", "s", "start")
    ax, ry, rh = px + 14, 98, 18
    d.text(ax, 76, "P.anchors", "tm", "start")
    d.text(ax + 78, 76, "a Loci", "s", "start")
    acols = (("row", 0, "start"), ("chrom", 32, "start"), ("start", 110, "end"), ("end", 156, "end"),
             ("±", 174, "middle"))
    for h, x, a in acols:
        d.text(ax + x, 90, h, "s", a)
    anchors = (("chr1", "900", "1100", "+"), ("chr1", "900", "1100", "−"), ("chr1", "1900", "2100", "+"),
               ("chr1", "4900", "5100", "−"), ("chr1", "10900", "11100", "+"), ("chr2", "500", "600", "+"),
               ("chr2", "5000", "5100", "+"))
    for i, v in enumerate(anchors):
        y = ry + i * rh
        d.rect(ax - 6, y - 1, 192, rh - 3, "bx hl" if i == 5 else "chip white", r=3)
        d.text(ax, y + 11, str(i), "ms", "start")
        for (h, x, a), val in zip(acols[1:], v):
            d.text(ax + x, y + 11, val, "m", a)
    lx = px + 228
    d.text(lx, 76, "loops", "tm", "start")
    d.text(lx + 126, 76, "P.cols", "ms", "middle")
    lcols = (("i", 0, "start"), ("P.a", 40, "middle"), ("P.b", 74, "middle"), ("name", 108, "middle"),
             ("score", 146, "middle"))
    for h, x, a in lcols:
        d.text(lx + x, 90, h, "s", a)
    loops = (("0", "3", "l1", "5"), ("2", "4", "l2", "3"), ("1", "5", "l3", "1"), ("5", "6", "l4", "2"))
    for i, (a, b, nm, sc) in enumerate(loops):
        y = ry + i * rh
        d.rect(lx - 6, y - 1, 172, rh - 3, "chip white", r=3)
        d.text(lx, y + 11, str(i), "ms", "start")
        for (h, x, al), val in zip(lcols[1:], (a, b, nm, sc)):
            if val == "5" and h in ("P.a", "P.b"):
                d.rect(lx + x - 10, y, 20, rh - 5, "bx hl", r=3)
            d.text(lx + x, y + 11, val, "m", al)
    d.text(lx - 6, ry + 4 * rh + 20, "anchor row 5 ends l3 and", "s", "start")
    d.text(lx - 6, ry + 4 * rh + 34, "starts l4: one interval,", "s", "start")
    d.text(lx - 6, ry + 4 * rh + 48, "two read-only pointers", "s", "start")
    d.text(ax, 240, "is_cis, distance: once per anchor, indexed by P.a / P.b", "s", "start")
    # who reads it
    for i, (t, s) in enumerate((("Architecture.make", "CREs per anchor window"),
                                ("browser(…)", "arcs from mids1 to mids2"),
                                ("P.overlaps(region)", "loops touching the region"))):
        y = 30 + i * 85
        d.node(762, y, 170, 54, t, s, mono=True)
        d.arrow([(744, 140), (752, 140), (752, y + 27), (760, y + 27)])
    return d


@fig
def bedpe_count():
    d = Diagram("bedpe-count", 940, 284,
                "count_pairs reads the pairs file in polars batches, puts every window on one sorted key "
                "(chromosome rank · 2^40 + start), places each read end with one searchsorted, drops an end "
                "past its window's end, and adds the hits per window and partner chromosome.")
    # a batch of the reader
    d.text(20, 24, "POLARS BATCH · read_pairs_chunks", "cap", "start")
    xs = ((24, "start"), (112, "end"), (130, "start"), (214, "end"))
    for (x, a), h, t in zip(xs, ("chrom1", "pos1", "chrom2", "pos2"), ("str", "i64", "str", "i64")):
        d.text(x, 46, h, "s", a)
        d.text(x, 60, t, "ms", a)
    for i, r in enumerate((("chr1", "4028", "chr1", "5651"), ("chr2", "1893", "chr2", "79"))):
        y = 68 + i * 26
        d.rect(18, y, 204, 22, "bx", r=4)
        for (x, a), v in zip(xs, r):
            d.text(x, y + 15, v, "m", a)
    d.text(20, 136, "chunksize rows at a time", "s", "start")
    d.text(20, 168, "NAMES → FILE CODES → RANKS", "cap", "start")
    for k, (c, n) in enumerate((("chr1", 0), ("chr2", 1))):
        d.chip(20 + k * 104, 178, 96, 22, f"{c} → {n} → {n}", "white")
    d.text(20, 220, "one dict lookup per column, then", "s", "start")
    d.text(20, 234, "the rank in the windows' Genome;", "s", "start")
    d.text(20, 248, "a new name runs the naming check", "s", "start")
    # the sorted window keys on a genome axis
    X0, k, ay = 292, 0.026, 104
    d.text(X0, 24, "WINDOW KEYS · rank · 2⁴⁰ + start, sorted once", "cap", "start")
    c2 = X0 + 9000 * k + 26
    d.line([(X0, ay), (X0 + 9000 * k, ay)], "ln faint")
    d.line([(c2, ay), (c2 + 5000 * k, ay)], "ln faint")
    wins = [(X0, s, s + 1000) for s in range(0, 9000, 2000)] + [(c2, 0, 5000)]
    for i, (o, s, e) in enumerate(wins):
        d.rect(o + s * k, ay - 13, (e - s) * k, 26, "bx navy" if i in (2, 5) else "bx", r=3)
        d.text(o + (s + e) / 2 * k, ay + 4, f"w{i}", "ms")
    d.text(X0 + 4500 * k, ay - 24, "chr1", "ms")
    d.text(c2 + 2500 * k, ay - 24, "chr2", "ms")
    x1, x2 = X0 + 4028 * k, X0 + 5651 * k
    d.arrow([(x1, ay + 62), (x1, ay + 15)], "navy")
    d.text(x1 + 3, ay + 76, "4028 → w2", "ms", "end")
    d.arrow([(x2, ay + 38), (x2, ay + 15)], "faint")
    d.text(x2 + 4, ay + 44, "5651 → −1", "ms", "start")
    for p in (79, 1893):
        d.arrow([(c2 + p * k, ay + 34), (c2 + p * k, ay + 15)], "navy")
    d.text(c2 + 1000 * k, ay + 76, "79, 1893 → w5", "ms")
    d.text(X0, ay + 110, "i = searchsorted(keys, rank·2⁴⁰ + pos, 'right') − 1", "ms", "start")
    d.text(X0, ay + 126, "keep i if same rank and pos < end, else −1", "ms", "start")
    d.text(X0, ay + 150, "5651 lies in the gap past w2's end (5000)", "s", "start")
    # the counts
    ox = 716
    d.text(ox, 24, "COUNT_PAIRS", "cap", "start")
    d.text(ox, 44, "window × partner chromosome", "s", "start")
    for j, c in enumerate(("chr1", "chr2")):
        d.text(ox + 56 + j * 50, 64, c, "ms")
    hits = {(2, 0): 1, (5, 1): 2}
    for i in range(6):
        y = 72 + i * 20
        d.text(ox + 4, y + 12, f"w{i}", "ms", "start")
        for j in range(2):
            v = hits.get((i, j), 0)
            d.rect(ox + 36 + j * 50, y, 40, 16, "iv fn" if v else "chip", r=2)
            d.text(ox + 56 + j * 50, y + 12, str(v), "m w" if v else "ms")
    d.text(ox, 210, "np.add.at, batch by batch", "ms", "start")
    d.text(ox, 228, "w5: both ends of a cis pair count", "s", "start")
    d.text(ox, 256, "count_pairs_2d: the same lookup", "s", "start")
    d.text(ox, 270, "for both ends → sparse CSR", "s", "start")
    return d


# ════════════════════════════════════════════════════════════════════════
# Atlas
# ════════════════════════════════════════════════════════════════════════

@fig
def atlas_index():
    d = Diagram("atlas-index", 960, 446,
                "Per chromosome the Atlas keeps the intervals of every track sorted by (start, end, track id) and "
                "split into 4 layers with no nesting inside a layer, plus a remainder. A query interval [s, e) "
                "finds its overlaps in each layer as one run from two binary searches, stops at the first empty "
                "layer, and the track ids of the runs are counted per track.")
    # chr1 of the example: (start, end, track id), laid out by _layered
    layers = [[(500, 1500, 0), (1000, 2500, 1), (3800, 5600, 0), (8000, 9000, 1)],
              [(4100, 5300, 1)], [(4400, 5000, 2)], [], []]
    qs, qe = 1200, 4800
    X0, X1, size = 100, 510, 10_000
    px = lambda v: X0 + v * (X1 - X0) / size  # noqa: E731
    on = {0: "iv fg", 1: "iv fn", 2: "iv fp"}
    off = {0: "iv fgl", 1: "iv fnl", 2: "iv fpl"}
    d.text(20, 24, "ONE CHROMOSOME · ALL TRACKS · BY LAYER", "cap", "start")
    # query
    yq = 58
    d.text(X0 - 12, yq + 4, "query", "t", "end")
    d.rect(px(qs), yq - 6, px(qe) - px(qs), 12, "iv fh", r=3)
    d.text((px(qs) + px(qe)) / 2, yq - 12, "[1200, 4800)", "ms")
    rows_y = [100, 138, 166, 194, 222]
    for x in (px(qs), px(qe)):
        d.line([(x, yq + 8), (x, rows_y[-1] + 10)], "ln faint dash")
    names = ("layer 0", "layer 1", "layer 2", "layer 3", "remainder")
    notes = (("3 hits", "run [0, 3)"), ("1 hit", "run [0, 1)"), ("1 hit", "run [0, 1)"),
             ("empty: stop", None), ("not read", None))
    for k, (y, ivs) in enumerate(zip(rows_y, layers)):
        d.text(X0 - 12, y + 4, names[k], "s", "end")
        d.line([(X0, y), (X1, y)], "grid")
        for i, (s, e, t) in enumerate(ivs):
            hit = s < qe and qs < e
            yy = y + ((-7 if i % 2 == 0 else 7) if k == 0 else 0)
            d.rect(px(s), yy - 6, px(e) - px(s), 12, on[t] if hit else off[t], r=3)
            d.text((px(s) + px(e)) / 2, yy + 4, f"t{t}", "ms w" if hit else "ms")
        n1, n2 = notes[k]
        d.text(526, y + 4 - (6 if n2 else 0), n1, "s" if n2 else "ms", "start")
        if n2:
            d.text(526, y + 10, n2, "ms", "start")
    ya = 246
    d.line([(X0, ya), (X1, ya)], "ln")
    for v, lab, anc in ((0, "0", "start"), (5000, "5,000", "middle"), (10_000, "10,000", "end")):
        d.line([(px(v), ya), (px(v), ya + 5)], "ln")
        d.text(px(v), ya + 18, lab, "ms", anc)
    d.text(X0 - 12, ya + 4, "chr1", "tm", "end")
    # stored arrays
    ax, ay, rh = 650, 40, 22
    d.text(ax, 24, "STORED, LAYER BY LAYER", "cap", "start")
    cols = (("starts", 0, 58), ("ends", 60, 58), ("track_ids", 120, 72))
    for name, dx, w in cols:
        d.text(ax + dx + w / 2, ay + 12, name, "ms")
    flat = [iv for ivs in layers for iv in ivs]
    bands = ((0, 4, "layer 0"), (4, 5, "layer 1"), (5, 6, "layer 2"))
    for i, (s, e, t) in enumerate(flat):
        y = ay + 20 + i * rh
        for (name, dx, w), v in zip(cols, (f"{s:,}", f"{e:,}", str(t))):
            d.rect(ax + dx, y, w - 2, rh - 3, "chip", r=3)
            d.text(ax + dx + (w - 2) / 2, y + 14, v, "m")
    for a, b, lab in bands:
        y0, y1 = ay + 20 + a * rh, ay + 20 + b * rh - 3
        d.line([(ax + 196, y0), (ax + 200, y0), (ax + 200, y1), (ax + 196, y1)], "ln navy")
        d.text(ax + 208, (y0 + y1) / 2 + 4, lab, "s", "start")
    yo = ay + 20 + 6 * rh + 24
    d.text(ax, yo, "layer_offsets", "ms", "start")
    for i, v in enumerate((0, 4, 5, 6, 6, 6)):
        d.chip(ax + 92 + i * 26, yo - 14, 22, 20, str(v), "navy" if i < 4 else "", "m")
    d.text(ax, yo + 22, "where layers 0–3 and the remainder begin,", "s", "start")
    d.text(ax, yo + 36, "then the end", "s", "start")
    # counting
    by = 282
    d.rect(20, by, 570, 150, "bx page")
    d.text(36, by + 22, "PER LAYER, FOR ALL QUERY INTERVALS AT ONCE", "cap", "start")
    d.text(36, by + 46, "lo = searchsorted(ends, s, 'right')", "m", "start")
    d.text(316, by + 46, "intervals that end at or before s", "s", "start")
    d.text(36, by + 66, "hi = searchsorted(starts, e, 'left')", "m", "start")
    d.text(316, by + 66, "intervals that start before e", "s", "start")
    d.text(36, by + 92, "[lo, hi) is one run: starts and ends both ascend inside a layer", "s", "start")
    d.text(36, by + 108, "every interval of layer k + 1 lies inside one of layer k: no hit, no deeper search", "s",
           "start")
    d.text(36, by + 124, "the remainder is read with a running maximum of its ends and a filter", "s", "start")
    d.text(36, by + 140, "one long interval sits in layer 0 and widens no other search", "s", "start")
    # per-track counts
    cx, cy = 650, by + 8
    d.arrow([(596, by + 60), (cx - 12, by + 60)], "navy")
    d.text(cx, cy + 10, "TRACK IDS OF THE RUNS → BINCOUNT", "cap", "start")
    for i, (t, n) in enumerate(((0, 2), (1, 2), (2, 1))):
        y = cy + 36 + i * 28
        d.text(cx, y + 4, f"t{t}", "tm", "start")
        for k in range(n):
            d.circle(cx + 40 + k * 18, y, 6, ("dot green", "dot navy", "dot purple")[t])
        d.text(cx + 100, y + 5, str(n), "t", "start")
    d.text(cx, cy + 128, "giggle: overlapping pairs (n_overlaps)", "s", "start")
    d.text(cx, cy + 144, "enrich: query intervals with a hit", "s", "start")
    return d


# ════════════════════════════════════════════════════════════════════════
# Architecture
# ════════════════════════════════════════════════════════════════════════

@fig
def arch_pipeline():
    d = Diagram("arch-pipeline", 950, 270,
                "The default Architecture pipeline: make, add_mcool, annotate, strength and prime_hubs, each "
                "reading what an earlier step wrote and writing edge columns (ep) or vertex columns (vp); every "
                "contact-weighted step reads the raw contact ep.w. normalize is an opt-in step that adds ep.n.")
    steps = [("make", "Loci + Pairs / path", (("src · tgt · ep.d", "m"), ("A.bin_size", "m"))),
             ("add_mcool", "Contacts / .mcool", (("ep.w", "m"), ("raw contact", "s"))),
             ("annotate", "Genes · ep.w", (("vp.annot", "m"), ("vp.gene", "m"))),
             ("strength", "ep.w", (("vp.strength", "m"), ("Σ incident ep.w", "s"))),
             ("prime_hubs", "vp.strength, vp.gene", (("vp.primehub", "m"), ("vp.primehub_rank", "m")))]
    w, g, x0 = 144, 26, 110
    row_label(d, 48, "reads")
    row_label(d, 100, "step")
    row_label(d, 158, "writes")
    for i, (t, r, ((w1, c1), (w2, c2))) in enumerate(steps):
        x = x0 + i * (w + g)
        d.text(x + w / 2, 50, r, "s")
        d.rect(x, 72, w, 48, "bx purple")
        d.text(x + w / 2, 101, "." + t + "()" if i else "make()", "tm")
        d.rect(x + 4, 138, w - 8, 38, "chip", r=10)
        d.text(x + w / 2, 153, w1, c1)
        d.text(x + w / 2, 168, w2, c2)
        d.line([(x + w / 2, 58), (x + w / 2, 70)], "ln faint")
        d.line([(x + w / 2, 122), (x + w / 2, 136)], "ln faint")
        if i:
            d.arrow([(x - g + 1, 96), (x - 1, 96)], "purple")
    # the opt-in step
    row_label(d, 236, "opt-in")
    xa = x0 + (w + g) + w / 2
    nx, ny = xa + 20, 210
    d.arrow([(xa, 178), (xa, ny + 22), (nx - 2, ny + 22)], "faint", dash=True)
    d.rect(nx, ny, 160, 44, "bx ghost", r=8)
    d.text(nx + 80, ny + 19, ".normalize()", "tm")
    d.text(nx + 80, ny + 35, "reads ep.w · ep.d", "s")
    d.arrow([(nx + 162, ny + 22), (nx + 190, ny + 22)], "faint", dash=True)
    d.chip(nx + 192, ny + 10, 104, 24, "ep.n · A.fit", "", "m")
    d.text(nx + 310, ny + 19, "only when called; nothing reads ep.n", "s", "start")
    d.text(nx + 310, ny + 34, "unless you pass key=\"n\"", "s", "start")
    return d


@fig
def arch_weights():
    d = Diagram("arch-weights", 940, 300,
                "make turns each loop into edges between the CREs under its two anchors and stores their centre "
                "distance in ep.d; add_mcool gives every edge the count of the pixel of its two centre bins, "
                "split between the edges sharing that pixel; normalize, when called, divides by the "
                "distance-decay expectation (cis) or the mean trans weight (trans).")
    # panel 1: make
    d.text(20, 22, "1 · MAKE", "cap", "start")
    gy = 112
    d.line([(20, gy), (280, gy)], "ln faint")
    for a, b in ((40, 66), (84, 104), (222, 250)):
        d.interval(a, b, gy, 12, "fg")
    d.rect(30, gy - 22, 88, 44, "bx ghost", r=6)
    d.rect(206, gy - 22, 60, 44, "bx ghost", r=6)
    d.text(74, gy + 38, "anchor 1 ± r", "s")
    d.text(236, gy + 38, "anchor 2 ± r", "s")
    d.path(f"M74,{gy - 24} Q155,{gy - 90} 236,{gy - 24}", "ln purple")
    d.text(155, gy - 64, "loop", "lbl")
    for (x, lab) in ((53, "a"), (94, "b"), (236, "c")):
        d.text(x, gy - 10, lab, "m")
    V = {"a": (70, 192), "b": (110, 232), "c": (230, 208)}
    d.line([V["a"], V["c"]], "ln purple thick")
    d.line([V["b"], V["c"]], "ln purple thick")
    for k, (x, y) in V.items():
        d.circle(x, y, 9, "dot green")
        d.text(x - 16, y + 4, k, "m", "end") if k != "c" else d.text(x + 16, y + 4, k, "m", "start")
    d.text(20, 268, "edges a–c, b–c: anchor 1 × anchor 2", "s", "start")
    d.text(20, 286, "ep.d = centre distance · ep.w = 0", "m", "start")
    # panel 2: add_mcool
    px, py, c = 360, 48, 26
    d.text(320, 22, "2 · ADD_MCOOL", "cap", "start")
    for i in range(6):
        for j in range(i, 6):
            on = (i, j) == (1, 4)
            d.rect(px + j * c, py + i * c, c - 3, c - 3, "iv fp" if on else ("iv fpl" if j - i < 2 else "chip"), r=2)
    d.text(px + 4 * c + 11, py + c + 17, "12", "s w")
    d.text(px - 6, py + c + 15, "bin i", "ms", "end")
    d.text(px + 4 * c + 11, py - 6, "bin j", "ms")
    d.text(320, 232, "centres: a, b → bin i · c → bin j", "ms", "start")
    d.text(320, 250, "edges a–c, b–c share pixel (i, j)", "s", "start")
    d.text(320, 268, "ep.w = 12 / 2 = 6 each", "m", "start")
    # panel 3: normalize, only when called
    X0, Y0, X1, Y1 = 660, 52, 920, 206
    d.text(640, 22, "3 · NORMALIZE · WHEN CALLED", "cap", "start")
    d.line([(X0, Y0), (X0, Y1), (X1, Y1)], "ln faint")
    d.text(X0 + 6, Y0 + 4, "ep.w (log)", "s", "start")
    d.text(X1, Y1 + 16, "ep.d (log)", "s", "end")
    for k in range(34):
        t = k / 33
        x = X0 + 12 + t * 226
        yfit = Y0 + 22 + t * 116
        y = yfit + 20 * math.sin(k * 2.3) * (0.6 + 0.4 * ((k * 7) % 5) / 5)
        d.circle(x, y, 2.6, "dot muted")
    d.line([(X0 + 8, Y0 + 18), (X0 + 244, Y0 + 142)], "ln navy thick")
    d.text(X0 + 134, Y0 + 62, "fit: E(d) = C / d^α", "m", "start")
    d.text(640, 250, "cis: ep.n = w / E(d)", "m", "start")
    d.text(640, 268, "trans: d = ∞, E = mean trans w", "m", "start")
    return d


@fig
def arch_mcool_binning():
    d = Diagram("arch-mcool-binning", 940, 210,
                "add_mcool puts a CRE in the bin that holds its centre (start + end) // 2, the bin rule of "
                "Contacts.lookup: a CRE that starts in bin i and has its centre in bin i + 1 is read from "
                "bin i + 1.")
    d.text(20, 22, "WHICH BIN A CRE GOES TO", "cap", "start")
    y, x0, bw = 100, 100, 185
    d.line([(x0, y), (x0 + 4 * bw, y)], "ln faint")
    for k in range(5):
        d.line([(x0 + k * bw, y - 34), (x0 + k * bw, y + 30)], "ln faint dash")
    for k, lab in enumerate(("bin i − 1", "bin i", "bin i + 1", "bin i + 2")):
        d.text(x0 + k * bw + bw / 2, y - 44, lab, "ms")
    a0, a1 = x0 + bw + 24, x0 + bw + 76
    d.interval(a0, a1, y, 14, "fg")
    d.text((a0 + a1) / 2, y - 14, "a", "m")
    ac = (a0 + a1) / 2
    d.line([(ac, y + 9), (ac, y + 44)], "ln purple")
    d.text(ac, y + 58, "centre → bin i", "m")
    s, e = x0 + 2 * bw - 30, x0 + 2 * bw + 100
    c = (s + e) / 2
    d.interval(s, e, y, 14, "fg")
    d.text(c, y - 14, "b", "m")
    d.line([(s, y + 9), (s, y + 30)], "ln dash")
    d.text(s - 6, y + 34, "start in bin i", "ms", "end")
    d.line([(c, y + 9), (c, y + 44)], "ln purple")
    d.text(c, y + 58, "centre → bin i + 1", "m")
    d.text(x0 + 2 * bw, y + 96, "add_mcool bins each CRE by its centre (start + end) // 2, as Contacts.lookup "
                                "does: b's pixels are read from bin i + 1's row", "s")
    return d


def _pixel_pair(d, x, y, left, right, edges):
    """Bin i (left dots) and bin j (right dots) with the edges between them: left / right = [(label, open)],
    edges = [(left index, right index, weight label, line class)]."""
    for bx, lab in ((x, "bin i"), (x + 170, "bin j")):
        d.rect(bx, y, 70, 112, "bx ghost", r=6)
        d.text(bx + 35, y - 8, lab, "ms")
    P = {}
    for k, (lab, on) in enumerate(left):
        P["L", k] = (x + 35, y + 32 + k * 48)
    for k, (lab, on) in enumerate(right):
        P["R", k] = (x + 205, y + 56 + k * 48)
    for li, ri, wl, cls in edges:
        (x1, y1), (x2, y2) = P["L", li], P["R", ri]
        d.line([(x1 + 10, y1), (x2 - 10, y2)], cls)
        t = 0.42
        d.text(x1 + (x2 - x1) * t, y1 + (y2 - y1) * t - 7, wl, "m")
    for side, dots in (("L", left), ("R", right)):
        for k, (lab, on) in enumerate(dots):
            px, py = P[side, k]
            d.circle(px, py, 9, "dot green" if on else "dot muted")
            d.text(px, py + 4, lab, "m w")


@fig
def arch_mcool_split():
    d = Diagram("arch-mcool-split", 940, 300,
                "A pixel shared by two edges: the equal split gives each 6 of 12; in a union graph a CRE with no "
                "peak in the sample takes half of its neighbour's reads; the peak mask (weights=) gives them all "
                "to the edge between CREs with a peak.")
    panels = (("1 · EQUAL SPLIT", [("a", True), ("b", True)], [(0, 0, "6", "ln purple thick"), (1, 0, "6", "ln purple thick")],
               ("pixel (i, j) = 12, two edges", "each edge: 12 / 2 = 6")),
              ("2 · UNION GRAPH: DILUTION", [("a", True), ("b", False)], [(0, 0, "6", "ln purple thick"), (1, 0, "6", "ln purple thick")],
               ("b: a peak in another sample only", "own graph a–c = 12 · union 6")),
              ("3 · PEAK MASK (weights=)", [("a", True), ("b", False)], [(0, 0, "12", "ln purple thick"), (1, 0, "0", "ln faint dash")],
               ("weights a = 1, b = 0: a–c 12, b–c 0", "own graph unchanged · 12 handed out once")))
    for k, (title, left, edges, foot) in enumerate(panels):
        x = 30 + k * 305
        d.text(x, 22, title, "cap", "start")
        _pixel_pair(d, x + 10, 62, left, [("c", True)], edges)
        d.text(x, 214, foot[0], "s", "start")
        d.text(x, 232, foot[1], "m", "start")
    d.circle(40, 276, 7, "dot green")
    d.text(54, 280, "peak in this sample", "s", "start")
    d.circle(200, 276, 7, "dot muted")
    d.text(214, 280, "no peak in this sample", "s", "start")
    d.text(400, 280, "share ∝ weights[i] · weights[j]", "ms", "start")
    return d


@fig
def arch_mcool_diagonal():
    d = Diagram("arch-mcool-diagonal", 940, 300,
                "A loop between adjacent bins: its anchor windows are the two bins, so a CRE crossing the "
                "boundary sits under both anchors and is linked to a CRE of either bin; when both centres of "
                "such an edge lie in one bin, its pixel is the bin's self-contact (i, i), not the loop pixel "
                "(i, i + 1), and diagonal=False gives it 0.")
    d.text(20, 22, "A LOOP BETWEEN ADJACENT BINS", "cap", "start")
    y, b0, bw = 150, 80, 210
    d.line([(b0 - 30, y), (b0 + 2 * bw + 30, y)], "ln faint")
    for k, lab in enumerate(("anchor 1 ± r = bin i", "anchor 2 ± r = bin i + 1")):
        d.rect(b0 + k * bw + 2, y - 26, bw - 4, 52, "bx ghost", r=6)
        d.text(b0 + k * bw + bw / 2, y + 70, lab, "ms")
    d.path(f"M{b0 + bw / 2},{y - 28} Q{b0 + bw},{y - 116} {b0 + 1.5 * bw},{y - 28}", "ln purple")
    d.text(b0 + bw, y - 78, "loop", "lbl")
    for lab, s, e in (("x", 120, 170), ("y", 236, 314), ("z", 400, 450)):
        d.interval(s, e, y, 12, "fg")
        d.text((s + e) / 2, y - 12, lab, "m")
        c = (s + e) / 2
        d.line([(c, y + 7), (c, y + (34 if lab == "y" else 18))], "ln purple")
    d.text(275, y + 47, "centre of y: bin i", "ms")
    d.text(20, y + 100, "x–y: both centres in bin i → pixel (i, i), the bin's self-contact", "m", "start")
    d.text(20, y + 120, "x–z, y–z: centres in bins i and i + 1 → pixel (i, i + 1), the called loop", "m", "start")
    d.text(20, y + 140, "diagonal=False (default): x–y gets 0 and takes no share; no loop is called inside one bin",
           "s", "start")
    # the contact map
    px, py, c = 680, 44, 30
    d.text(px, 22, "CONTACT MAP (5 kb)", "cap", "start")
    for i in range(6):
        for j in range(i, 6):
            cls = "iv fp" if i == j else ("iv fpl" if j - i == 1 else "chip")
            d.rect(px + j * c, py + i * c, c - 3, c - 3, cls, r=2)
    d.rect(px + 2 * c - 3, py + 2 * c - 3, c + 3, c + 3, "bx ghost", r=4)
    d.text(px + 2 * c + 13, py + 2 * c + 19, "x–y", "ms w")
    d.text(px + 3 * c + 13, py + 2 * c + 19, "loop", "ms")
    d.text(px, py + 6 * c + 22, "diagonal: self-contact, ~100× a loop", "s", "start")
    d.text(px, py + 6 * c + 40, "pixel (H3K27ac HiChIP, 5 kb)", "s", "start")
    return d


@fig
def arch_mcool_rules():
    d = Diagram("arch-mcool-rules", 940, 330,
                "Seven ways to give a pixel's count to the edges in it, measured on the T-cell graphs with "
                "start binning (except the centre-binning row): super-hubs lost between each state's own graph "
                "and the union graph, contact conserved, and how far the own graphs move from the reference.")
    cols = ((470, "SUPER-HUBS LOST", "N / TH17 / TREG", "middle"), (590, "CONTACT", "CONSERVED", "middle"),
            (670, "OWN GRAPHS VS", "THE REFERENCE", "start"))
    d.text(20, 31, "RULE", "cap", "start")
    for x, a, b, an in cols:
        d.text(x, 24, a, "cap", an)
        d.text(x, 38, b, "cap", an)
    rows = (("equal split, self-contact read (reference)", "76 / 43 / 171", "yes", "same"),
            ("no split", "0 / 3 / 2", "+19–27%", "24–32% of super-hubs move"),
            ("each pixel once per CRE", "68 / 51 / 0", "+9–13%", "15–37% move"),
            ("centre binning", "30 / 31 / 49", "yes", "21–26% move"),
            ("ATAC-weighted shares, self-contact read", "31 / 25 / 18", "yes", "5–17% move"),
            ("peak mask, self-contact read", "35 / 0 / 121", "yes", "same"),
            ("peak mask, no self-contact", "8 / 0 / 7", "yes", "14–29% move"))
    for k, (name, lost, cons, own) in enumerate(rows):
        y = 54 + k * 34
        last = k == len(rows) - 1
        d.rect(12, y, 916, 28, "bx hl" if last else ("chip white" if k == 0 else "chip"), r=6)
        d.text(24, y + 18, name, "t", "start")
        d.text(470, y + 18, lost, "tm" if last else "m")
        if cons == "yes":
            d.chip(564, y + 5, 52, 18, "yes", "green", "s")
        else:
            d.rect(556, y + 5, 68, 18, "bx warn", r=9)
            d.text(590, y + 18, cons, "s")
        d.text(670, y + 18, own, "s", "start")
    d.text(20, 308, "Each CRE is binned by its start, except in the centre-binning row; add_mcool bins by centre, "
                    "and the table has not been re-run with centre binning.", "s", "start")
    return d



@fig
def arch_hubs():
    d = Diagram("arch-hubs", 940, 300,
                "annotate gives a promoter CRE its nearest gene and every other CRE the gene of its promoter "
                "neighbour with the highest ep[key], raw contact w by default; prime_hubs ranks CREs by "
                "strength (the sum of incident ep.w), cuts at the slope-1 knee and stores vp.primehub and "
                "vp.primehub_rank.")
    d.text(20, 22, "ANNOTATE · GENE ASSIGNMENT (key=\"w\")", "cap", "start")
    P = {"GENE_A": (120, 74), "GENE_B": (350, 74)}
    E = {"e1": (236, 160), "e2": (400, 176), "e3": (96, 196)}
    edges = [("e1", "GENE_A", "ln purple thick"), ("e1", "GENE_B", "ln faint"),
             ("e2", "GENE_B", "ln purple thick"), ("e3", "e1", "ln faint dash")]
    N = {**P, **E}
    for a, b, cls in edges:
        (x1, y1), (x2, y2) = N[a], N[b]
        d.line([(x1, y1), (x2, y2)], cls)
    d.text(160, 120, "highest ep.w", "lbl", "end")
    d.text(286, 104, "lower ep.w", "lbl", "end")
    for g, (x, y) in P.items():
        d.rect(x - 52, y - 16, 104, 32, "bx navy", r=6)
        d.text(x, y - 1, "promoter CRE", "s")
        d.text(x, y + 11, g, "ms")
    assigned = {"e1": "GENE_A", "e2": "GENE_B", "e3": "''"}
    for e, (x, y) in E.items():
        d.circle(x, y, 10, "dot green")
        d.text(x, y + 26, f"{e} → {assigned[e]}", "ms")
    d.text(20, 252, "promoter CRE → its nearest gene (genes.nearest)", "s", "start")
    d.text(20, 268, "other CRE → the gene of its highest-ep.w promoter", "s", "start")
    d.text(20, 284, "neighbour, cis or trans; none (e3) → ''", "s", "start")
    # strength curve
    X0, Y0, X1, Y1 = 520, 40, 920, 216
    d.text(X0, 22, "PRIME_HUBS · SLOPE-1 KNEE ON vp.strength", "cap", "start")
    d.line([(X0, Y0), (X0, Y1), (X1, Y1)], "ln faint")
    pts = []
    for k in range(60):
        t = k / 59
        y = Y1 - 6 - (Y1 - Y0 - 20) * math.exp(-6.5 * t)
        pts.append((X0 + 6 + t * (X1 - X0 - 12), y))
    cut = 11
    d.rect(X0 + 2, Y0, pts[cut][0] - X0, Y1 - Y0 - 2, "bx hl", r=4)
    d.line(pts, "ln navy thick")
    d.circle(*pts[cut], 5, "dot navy")
    d.text(pts[cut][0] + 10, pts[cut][1] - 4, "knee: tangent slope = 1", "s", "start")
    d.text(pts[cut][0] + 10, pts[cut][1] + 10, "on the [0, 1]-scaled curve", "s", "start")
    d.text(X0 + 10, Y0 + 16, "hubs", "t", "start")
    d.text(X1, Y1 + 16, "CREs ranked by vp.strength = Σ incident ep.w", "s", "end")
    d.text(X0, Y1 + 46, "vp.primehub: True above the knee", "m", "start")
    d.text(X0, Y1 + 64, "vp.primehub_rank: 1, 2, … by strength; −1 if 0", "m", "start")
    return d


# ════════════════════════════════════════════════════════════════════════
# browser
# ════════════════════════════════════════════════════════════════════════

@fig
def browser_tracks():
    d = Diagram("browser-tracks", 960, 392,
                "browser() gives every track its own axis on one shared x range and picks the drawer from the "
                "track object: bigWig paths or handles as base-exact bin means, a list of them averaged per bin, "
                "a BAM path as per-base depth, a Loci as rectangles, a Pairs as half-circle arcs, a Genes as "
                "stacked models; the sequence panel and the ruler come last.")
    X0, X1 = 170, 630
    rows = [("ATAC", "path · handle", "mean of each bin, base-exact,", "drawn as a filled step"),
            ("H3K27ac ×2", "[path, path]", "a list is one track: the bin", "means averaged over the files"),
            ("reads", ".bam path", "per-base depth in grey; mismatching", "bases coloured (needs reference=)"),
            ("CREs", "Loci", "one rectangle per row,", "clipped to the region"),
            ("loops", "Pairs", "half circles between anchor centres,", "height capped, width from score"),
            ("genes", "Genes", "lanes of gene models: body line,", "exon boxes, taller CDS boxes"),
            ("sequence", "reference=", "letters up to 200 bp, a colour", "strip up to 5 kb, blank beyond"),
            ("ruler", "'_axis', last", "chr1:0-12 kb: the one x range", "every panel shares")]
    step = 42

    def bump(k, n, centres):
        return sum(h * math.exp(-((k / n - c) / w) ** 2) for c, w, h in centres)

    for i, (name, src, note, note2) in enumerate(rows):
        y = 14 + i * step
        d.text(20, y + 16, name, "t", "start")
        d.text(20, y + 31, src, "ms", "start")
        d.text(656, y + 16, note, "s", "start")
        if note2:
            d.text(656, y + 30, note2, "s", "start")
        base = y + 34
        if i in (0, 1):
            nb = 46
            shape = ((0.40, 0.06, 26), (0.82, 0.04, 12)) if i == 0 else ((0.60, 0.07, 24), (0.82, 0.04, 14))
            path = f"M{X0},{base}"
            for k in range(nb):
                v = 2 + bump(k + 0.5, nb, shape)
                path += f" L{X0 + k * (X1 - X0) / nb:.1f},{base - v:.1f} L{X0 + (k + 1) * (X1 - X0) / nb:.1f},{base - v:.1f}"
            d.path(path + f" L{X1},{base} Z", "iv fg" if i == 0 else "iv fn")
        elif i == 2:
            nb = 92
            for k in range(nb):
                x = X0 + k * (X1 - X0) / nb
                h = 5 + bump(k, nb, ((0.55, 0.16, 20),))
                d.rect(x, base - h, (X1 - X0) / nb - 0.8, h, "iv fm", r=0)
                if k in (44, 61):
                    d.rect(x, base - h, (X1 - X0) / nb - 0.8, h * 0.45, "iv fw", r=0)
        elif i == 3:
            for a, b in ((60, 110), (180, 210), (260, 330), (420, 440)):
                d.rect(X0 + a, y + 16, b - a, 12, "iv fg", r=2)
        elif i == 4:
            cap = (X1 - X0) / 2
            for m1, m2, cls in ((85, 290, "ln purple"), (195, 430, "ln purple thick"), (300, 340, "ln purple thin"),
                                (-200, 380, "ln purple")):
                cx, r = X0 + (m1 + m2) / 2, (m2 - m1) / 2
                pts = [(cx - r * math.cos(t * math.pi / 40), base - min(r * math.sin(t * math.pi / 40), cap) / (cap * 1.05) * 32)
                       for t in range(41)]
                d.line([p for p in pts if p[0] >= X0], cls)
        elif i == 5:
            d.line([(X0 + 40, y + 13), (X0 + 330, y + 13)], "ln navy thin")
            for a, b, h in ((40, 60, 6), (60, 80, 12), (150, 175, 12), (300, 330, 6)):
                d.rect(X0 + a, y + 13 - h / 2, b - a, h, "iv fn", r=1)
            d.line([(X0 + 200, y + 29), (X0 + 420, y + 29)], "ln navy thin")
            for a, b in ((200, 230), (380, 420)):
                d.rect(X0 + a, y + 23, b - a, 12, "iv fn", r=1)
        elif i == 6:
            d.rect(X0 + 4, y + 12, X1 - X0 - 8, 22, "bx ghost", r=4)
            d.text((X0 + X1) / 2, y + 27, "blank: this region is 12 kb", "s")
        else:
            d.line([(X0, y + 14), (X1, y + 14)], "ln")
            for k in range(4):
                x = X0 + k * (X1 - X0) / 3
                d.line([(x, y + 14), (x, y + 20)], "ln")
                d.text(x, y + 32, f"{4 * k}.00 kb", "ms", "end" if k == 3 else ("start" if k == 0 else "middle"))
    d.line([(X0, 12), (X0, 14 + 7 * step + 14)], "ln faint")
    d.line([(X1, 12), (X1, 14 + 7 * step + 14)], "ln faint")
    d.text(20, 382, "Anything else raises TypeError: a BED path goes through Loci.make, a frame through "
           "Loci.from_frame, a .bedpe through Pairs.make.", "s", "start")
    return d


# ════════════════════════════════════════════════════════════════════════
# columnar
# ════════════════════════════════════════════════════════════════════════

@fig
def columnar_rows():
    d = Diagram("columnar-rows", 900, 432,
                "Every table describing the CREs is aligned by row, and the Architecture's edges store "
                "row numbers, so joins are array indexing; a Genes is three record tables that point by "
                "row into three interval tables.")
    y0, rh = 62, 24
    # edges (left): the example graph of the docs (peaks.bed, loops.bedpe, hic.mcool)
    d.text(20, 24, "ARCHITECTURE EDGES", "cap", "start")
    for h, x in (("src", 28), ("tgt", 62), ("w", 96), ("d", 126)):
        d.text(x, 48, h, "s", "start")
    E = [(0, 2, 5, "4,000"), (1, 4, 3, "9,000"), (5, 6, 4, "4,500"), (0, 5, 2, "inf")]
    for k, (a, b, w, dist) in enumerate(E):
        y = y0 + k * rh
        d.rect(20, y, 160, rh - 4, "bx hl" if k == 1 else "bx", r=3)
        for x, v in ((28, a), (62, b), (96, w), (126, dist)):
            d.text(x, y + 14, str(v), "m", "start")
    d.text(20, y0 + 4 * rh + 14, "src and tgt are row numbers:", "s", "start")
    d.text(20, y0 + 4 * rh + 28, "no uid → vertex lookup", "s", "start")
    # loci (middle)
    lx = 262
    d.text(lx, 24, "LOCI (CREs)", "cap", "start")
    hdr = (("row", 0), ("code", 34), ("start", 76), ("end", 138), ("±", 202))
    for h, x in hdr:
        d.text(lx + x + 6, 48, h, "s", "start")
    vals = [(0, "900", "1,100", "+"), (0, "1,900", "2,100", "−"), (0, "4,900", "5,100", "+"),
            (0, "9,950", "10,050", "."), (0, "10,900", "11,100", "−"), (1, "500", "600", "+"),
            (1, "5,000", "5,100", "+")]
    hl = (1, 4)
    for i, v in enumerate(vals):
        y = y0 + i * rh
        d.rect(lx, y, 222, rh - 4, "bx hl" if i in hl else "bx", r=3)
        d.text(lx + 6, y + 14, str(i), "ms", "start")
        for (h, x), val in zip(hdr[1:], v):
            d.text(lx + x + 6, y + 14, str(val), "m", "start")
    for a, b, c in ((0, 5, "chr1"), (5, 7, "chr2")):
        d.line([(lx + 228, y0 + a * rh + 2), (lx + 234, y0 + a * rh + 2), (lx + 234, y0 + b * rh - 6),
                (lx + 228, y0 + b * rh - 6)], "ln faint")
        d.text(lx + 240, y0 + (a + b) / 2 * rh + 2, c, "ms", "start")
    # the highlighted edge (1, 4) points at rows 1 and 4
    ey = y0 + rh + 10
    for r in hl:
        ty = y0 + r * rh + 10
        d.path(f"M182,{ey} C222,{ey} 222,{ty} {lx - 6},{ty}", "ln navy")
        d.head(lx - 2, ty, 0, "hd navy", 6)
    # same rows (right)
    ax = 566
    d.text(ax, 24, "SAME ROWS: VERTEX COLUMNS · SIGNAL", "cap", "start")
    for h, x in (("annot", 0), ("gene", 96), ("strength", 150)):
        d.text(ax + x + 4, 48, h, "s", "start")
    ann = [("Promoter-TSS", "GENE_A", "7"), ("Promoter-TSS", "GENE_A", "3"), ("3UTR", "GENE_A", "5"),
           ("Promoter-TSS", "GENE_B", "0"), ("Promoter-TSS", "GENE_B", "3"), ("Intergenic", "GENE_A", "6"),
           ("Intergenic", "—", "4")]
    for i, (a, g, st) in enumerate(ann):
        y = y0 + i * rh
        d.rect(ax, y, 206, rh - 4, "bx hl" if i in hl else "bx", r=3)
        d.text(ax + 4, y + 14, a, "m", "start")
        d.text(ax + 100, y + 14, g, "m", "start")
        d.text(ax + 172, y + 14, st, "m", "start")
        for b in range(7):                      # the bigWig has no chr2: rows 5 and 6 read 0
            on = i < 5 and 2 <= b <= 4
            d.rect(ax + 214 + b * 10, y + 3, 8, rh - 10, "iv fn" if on else "iv fl", r=1)
    d.text(ax + 248, 48, "cube[i]", "ms")
    # genes: three record tables pointing into three interval tables
    gy = 268
    d.text(20, gy, "GENES · RECORD TABLES POINT BY ROW INTO INTERVAL TABLES", "cap", "start")
    ry, iy, bh = gy + 12, gy + 112, 44
    cols = ((20, 240), (320, 270), (670, 210))
    recs = (("genes", "gene_id · gene_name · span · tss"), ("transcripts", "transcript_id · gene · span · tss"),
            ("links", "transcript · feature · kind"))
    ivs = (("spans", "Loci: gene and transcript bodies"), ("tss", "Loci: 1-bp starts"),
           ("features", "Loci: exons, CDS, UTRs"))
    for (x, w), (t, s) in zip(cols, recs):
        d.node(x, ry, w, bh, t, s, kind="navy", mono=True)
    for (x, w), (t, s) in zip(cols, ivs):
        d.node(x, iy, w, bh, t, s, kind="green", mono=True)
    my = ry + bh / 2
    d.arrow([(318, my), (262, my)], "navy")
    d.text(290, my - 8, "gene", "lbl")
    d.arrow([(668, my), (592, my)], "navy")
    d.text(630, my - 8, "transcript", "lbl")
    top, bot = ry + bh + 2, iy - 2
    mid = (top + bot) / 2 + 4
    d.arrow([(70, top), (70, bot)], "navy")
    d.text(76, mid, "span", "lbl", "start")
    d.arrow([(220, top), (400, bot)], "navy")
    d.text(408, bot - 6, "tss", "lbl", "start")
    d.arrow([(370, top), (200, bot)], "navy")
    d.text(192, bot - 6, "span", "lbl", "end")
    d.arrow([(540, top), (540, bot)], "navy")
    d.text(546, mid, "tss", "lbl", "start")
    d.arrow([(775, top), (775, bot)], "navy")
    d.text(781, mid, "feature", "lbl", "start")
    return d


@fig
def columnar_edges():
    d = Diagram("columnar-edges", 900, 318,
                "The edge table is sorted so each chromosome's cis edges are one block and all trans edges "
                "are the last block; chrom(), cis and trans are slices of the same read-only arrays, so a "
                "view cannot change the graph; neighbours read one adjacency over every edge and graph() "
                "builds one graph-tool graph.")
    X0, X1 = 40, 860
    blocks = [("chr1", 150), ("chr2", 135), ("chr3", 110), ("…", 160), ("chrX", 110), ("trans", 70)]
    tot = sum(w for _, w in blocks)
    x = X0
    pos = {}
    y = 70
    d.text(X0, 30, "EDGES (src < tgt), SORTED: | cis chr1 | cis chr2 | … | cis chrX | trans |", "cap", "start")
    for name, w in blocks:
        ww = w * (X1 - X0) / tot
        cls = "iv fp" if name == "trans" else ("iv fpl" if name != "chr2" else "iv fh")
        d.rect(x, y, ww - 3, 34, cls, r=3)
        d.text(x + ww / 2, y + 22, name, "m w" if name in ("trans", "chr2") else "m")
        pos[name] = (x, x + ww - 3)
        x += ww
    # brackets
    a, b = pos["chr1"][0], pos["chrX"][1]
    d.line([(a, y - 6), (a, y - 14), (b, y - 14), (b, y - 6)], "ln")
    d.text((a + b) / 2, y - 20, "A.cis: every cis block", "ms")
    for name, lab in (("chr2", "A.chrom('chr2')"), ("trans", "A.trans")):
        a, b = pos[name]
        d.line([(a, y + 40), (a, y + 48), (b, y + 48), (b, y + 40)], "ln navy")
        d.text((a + b) / 2, y + 64, lab, "ms")
    d.text(X0, y + 64, "views: slices, no copy", "s", "start")
    # read-only
    ry = y + 82
    d.rect(X0, ry, X1 - X0, 28, "bx warn", r=6)
    d.text(X0 + 12, ry + 18, "every array is read-only:", "s", "start")
    d.text(X0 + 180, ry + 18, "A.chrom('chr1').ep['w'][0] = 50  →  ValueError: assignment destination is "
                              "read-only", "m", "start")
    # adjacency
    ax, ay, n, c = 60, 214, 10, 9
    d.text(ax, ay - 10, "AS A MATRIX", "cap", "start")
    for i in range(n):
        for j in range(n):
            blk = (i < 4 and j < 4) or (4 <= i < 7 and 4 <= j < 7) or (i >= 7 and j >= 7)
            tr = (i, j) in {(1, 8), (8, 1), (2, 5), (5, 2)}
            cls = "iv fpl" if blk else ("iv fp" if tr else "chip")
            d.rect(ax + j * c, ay + i * c, c - 1.5, c - 1.5, cls, r=1)
    d.text(ax + n * c + 14, ay + 36, "cis blocks on the diagonal,", "s", "start")
    d.text(ax + n * c + 14, ay + 50, "a few trans dots off it", "s", "start")
    for k, (t, s_) in enumerate((("A.neighbors(rows)", "one adjacency over every edge: trans partners included"),
                                 ("A.graph()", "the graph-tool graph, built from the arrays once and kept"),
                                 ("A.save(dir)", "parquet: vertices + edges tables, readable from R / polars"))):
        yy = 212 + k * 38
        d.text(420, yy, t, "tm", "start")
        d.text(420, yy + 16, s_, "s", "start")
    return d


# ════════════════════════════════════════════════════════════════════════
# helpers for the concept and guide figures
# ════════════════════════════════════════════════════════════════════════

def _dim(d, x1, x2, y, label=None, kind="navy", dy=-7, cls="ms", dash=False):
    """A dimension line with heads at both ends and a centred label above it."""
    d.arrow([(x1, y), (x2, y)], kind, both=True, dash=dash)
    if label:
        d.text((x1 + x2) / 2, y + dy, label, cls)


def _bracket(d, x1, x2, y, h=6, cls="ln navy"):
    """A square bracket spanning [x1, x2] at y, its arms rising by h."""
    d.line([(x1, y - h), (x1, y), (x2, y), (x2, y - h)], cls)


def _cells(d, cx, cy, grid, on, nx, ny, cw, ch, cls_on="iv fp", cls_off="chip", text_cls="m"):
    """A small matrix of cells; grid[(i, j)] = text shown, on(i, j) picks the fill."""
    for i in range(ny):
        for j in range(nx):
            x, y = cx + j * cw, cy + i * ch
            v = grid.get((i, j))
            d.rect(x, y, cw - 3, ch - 3, cls_on if on(i, j) else cls_off, r=3)
            if v is not None:
                d.text(x + (cw - 3) / 2, y + ch / 2 + 2.5, str(v), text_cls if on(i, j) else "ms")


# ════════════════════════════════════════════════════════════════════════
# Concepts
# ════════════════════════════════════════════════════════════════════════

@fig
def coords_tss():
    d = Diagram("coords-tss", 880, 236,
                "Every table is 0-based and half-open: [s, e) covers the bases s … e−1 and has e − s of them, "
                "a zero-length [p, p) is the point between two bases, and a gene's TSS is the 1-bp interval "
                "[t, t+1) with t = start on '+' and t = end − 1 on '−'.")
    X0, step = 40, 32
    sx = lambda p: X0 + p * step
    ay = 196
    for p in range(26):
        d.line([(sx(p), 50), (sx(p), ay - 2)], "grid")
    d.line([(sx(0), ay), (sx(25), ay)], "ln")
    for p in range(26):
        d.line([(sx(p), ay - 4), (sx(p), ay + 4)], "ln")
        d.text(sx(p), ay + 17, str(p), "ms")
    d.text(sx(0), ay + 34, "0-based position · base k occupies [k, k+1) · [s, e) = the bases s … e−1", "s", "start")
    # lane 1: an interval
    y1 = 70
    for k in range(2, 6):
        d.rect(sx(k) + 1, y1 - 8, step - 2, 16, "iv fg", r=2)
        d.text(sx(k) + step / 2, y1 + 4, str(k), "ms w")
    d.text(sx(6) + 8, y1 + 4, "[2, 6) · end − start = 4 bases", "s", "start")
    # lane 2: a zero-length interval
    y2 = 108
    d.line([(sx(4), y2 - 10), (sx(4), y2 + 10)], "ln navy thick")
    d.text(sx(4) + 8, y2 + 4, "[4, 4) · 0 bases: the point between base 3 and base 4 · "
                              "overlaps [2, 6) since 2 < 4 < 6", "s", "start")
    # lane 3: two genes and their TSS
    y3 = 150
    d.rect(sx(8), y3 - 6, sx(14) - sx(8), 12, "iv fnl", r=2)
    d.head(sx(14) + 2, y3, 0, "hd navy", 8)
    d.rect(sx(8) + 1, y3 - 9, step - 2, 18, "iv fh", r=2)
    d.text(sx(8) + step / 2, y3 + 4, "t", "ms w")
    d.text(sx(8), y3 + 26, "'+' gene [8, 14) · TSS = [t, t+1) = [8, 9) · t = start", "s", "start")
    d.rect(sx(17), y3 - 6, sx(23) - sx(17), 12, "iv fnl", r=2)
    d.head(sx(17) - 2, y3, math.pi, "hd navy", 8)
    d.rect(sx(22) + 1, y3 - 9, step - 2, 18, "iv fh", r=2)
    d.text(sx(22) + step / 2, y3 + 4, "t", "ms w")
    d.text(sx(24), y3 - 20, "'−' gene [17, 23) · TSS = [22, 23) · t = end − 1", "s", "end")
    return d


@fig
def genome_recode():
    d = Diagram("genome-recode", 940, 306,
                "Two tables read separately carry their own Genome and codes; when they meet, Loci._check "
                "first runs the naming check, then maps the right-hand names onto the left-hand codes, "
                "appends unseen names to the left Genome, and builds a re-coded twin of the right-hand "
                "table that shares its coordinates, so the kernels compare integers on one Genome.")
    top, h = 20, 196
    # a
    d.rect(20, top, 230, h, "bx green")
    d.text(36, 44, "a", "tm", "start")
    d.text(56, 44, "Loci · its own Genome", "s", "start")
    d.chip(36, 56, 198, 22, "chr2 → 0 · chr1 → 1", "white", "ms")
    for x, hd in ((36, "code"), (90, "start"), (146, "end")):
        d.text(x, 104, hd, "s", "start")
    for i, (c, s, e, nm) in enumerate(((0, 10, 20, "chr2"), (1, 5, 9, "chr1"))):
        y = 124 + i * 20
        for x, v in ((36, c), (90, s), (146, e)):
            d.text(x, y, str(v), "m", "start")
        d.text(194, y, nm, "ms", "start")
    # b
    d.rect(690, top, 230, h, "bx")
    d.text(706, 44, "b", "tm", "start")
    d.text(726, 44, "Loci · another Genome", "s", "start")
    d.chip(706, 56, 198, 22, "chr1 → 0 · chrX → 1", "white", "ms")
    for x, hd in ((706, "code"), (760, "start"), (816, "end")):
        d.text(x, 104, hd, "s", "start")
    for i, (c, s, e, nm) in enumerate(((0, 1, 6, "chr1"), (1, 1, 6, "chrX"))):
        y = 124 + i * 20
        for x, v in ((706, c), (760, s), (816, e)):
            d.text(x, y, str(v), "m", "start")
        d.text(864, y, nm, "ms", "start")
    # the check in the middle
    mx, mw = 290, 360
    d.rect(mx, top, mw, h, "bx navy")
    d.text(mx + 16, 44, "a & b  →  a._check(b)", "tm", "start")
    d.text(mx + 16, 68, "1", "t", "start")
    d.text(mx + 32, 68, "naming check: both sides in one style (chr…)", "s", "start")
    d.text(mx + 32, 84, "1 vs chr1 would raise ValueError → rename_chroms", "ms", "start")
    d.text(mx + 16, 110, "2", "t", "start")
    d.text(mx + 32, 110, "lut[c] = a.genome._add(b.genome.names[c])", "m", "start")
    d.chip(mx + 32, 120, 150, 22, "chr1 → 1  (in a)", "white", "ms")
    d.chip(mx + 190, 120, 154, 22, "chrX → 2  (appended)", "white", "ms")
    d.text(mx + 16, 168, "3", "t", "start")
    d.text(mx + 32, 168, "b′.codes = lut[b.codes] = [1, 2]", "m", "start")
    d.text(mx + 32, 186, "starts, ends, strands, cols: b's own arrays, shared", "s", "start")
    d.text(mx + 32, 202, "b′ is kept on b for the next call between a and b", "s", "start")
    d.arrow([(688, 110), (652, 110)], "navy")
    d.text(670, 101, "names", "lbl")
    d.arrow([(288, 131), (252, 131)], "navy")
    d.text(270, 122, "adds", "lbl")
    # results
    ry = 236
    d.rect(20, ry, 230, 54, "bx green")
    d.text(36, ry + 20, "Genome a, after", "s", "start")
    d.text(36, ry + 40, "chr2 → 0 · chr1 → 1 · chrX → 2", "m", "start")
    d.arrow([(60, top + h + 2), (60, ry - 2)], "green")
    d.rect(mx, ry, mw, 54, "bx green")
    d.text(mx + 16, ry + 20, "b′ = b on a's Genome, same rows; b itself unchanged", "s", "start")
    d.text(mx + 16, ry + 40, "codes [1, 2] · starts [1, 1] · ends [6, 6]", "m", "start")
    d.arrow([(mx + mw / 2, top + h + 2), (mx + mw / 2, ry - 2)], "navy")
    d.rect(690, ry, 230, 54, "bx")
    d.text(706, ry + 20, "the kernels compare a and b′", "s", "start")
    d.text(706, ry + 40, "a & b → a's row 1", "m", "start")
    d.arrow([(652, ry + 27), (688, ry + 27)], "green")
    return d


# ════════════════════════════════════════════════════════════════════════
# Interoperability
# ════════════════════════════════════════════════════════════════════════

@fig
def interop_path():
    d = Diagram("interop-path", 940, 320,
                "In: the reader you call (Loci.from_frame and its from_* siblings) turns any frame into one "
                "narwhals DataFrame, finds its columns by name and casts them into the numpy columns of a "
                "Loci. Out: to_arrow wraps those columns without copying, and the Arrow C stream, "
                "dataframe-interchange and narwhals protocols hand them to polars, DuckDB, seaborn, plotly "
                "and altair as they are.")
    d.text(20, 22, "IN · ONE READER CALL, THEN OBJECTS ONLY", "cap", "start")
    ins = ("pandas · polars · pyarrow", "LazyFrame · DuckDB", "bioframe · PyRanges",
           "pybedtools BedTool", "dict · structured array")
    for i, s in enumerate(ins):
        y = 32 + i * 21
        d.chip(20, y, 190, 18, s, "white", "ms")
        d.arrow([(212, y + 9), (230, y + 9)], "faint")
    d.rect(232, 32, 150, 103, "bx navy")
    d.text(307, 74, "Loci.from_frame", "tm")
    d.text(307, 92, "or from_polars, …", "s")
    d.text(307, 106, "the reader you call", "s")
    d.arrow([(384, 83), (400, 83)], "navy")
    d.rect(402, 32, 150, 103, "bx")
    d.text(414, 52, "interop.frame", "tm", "start")
    for k, s in enumerate(("nw.from_native(obj)", "else Arrow C stream", "else interchange",
                           "LazyFrame → collect()")):
        d.text(414, 72 + k * 16, s, "ms", "start")
    d.arrow([(554, 83), (572, 83)], "navy")
    d.rect(574, 32, 210, 103, "bx green")
    d.text(586, 52, "loci_from_frame", "tm", "start")
    for k, s in enumerate(("chrom · chr · Chromosome …", "start · chromStart · Start …",
                           "names → codes · int64 coords", "strand → int8 · columns kept")):
        d.text(586, 72 + k * 16, s, "ms", "start")
    d.arrow([(786, 83), (804, 83)], "green")
    d.rect(806, 32, 114, 103, "bx green")
    d.text(863, 68, "Loci", "t")
    d.text(863, 88, "numpy columns", "s")
    d.text(863, 104, "one Genome", "s")
    d.text(863, 120, "input row order", "s")
    d.text(20, 160, "a function handed a frame raises TypeError naming Loci.make · Loci.from_frame · "
                    "Loci.from_records", "s", "start")
    # out
    d.text(20, 192, "OUT", "cap", "start")
    d.rect(20, 206, 110, 90, "bx green")
    d.text(75, 244, "Loci", "t")
    d.text(75, 262, "or any table", "s")
    d.arrow([(132, 251), (206, 251)], "green")
    d.text(169, 238, "to_arrow()", "lbl")
    d.text(169, 270, "no copy", "lbl")
    d.rect(208, 206, 170, 90, "bx")
    d.text(293, 238, "pyarrow Table", "t")
    d.text(293, 256, "chrom, strand: dictionary", "s")
    d.text(293, 270, "start, end: int64, shared", "s")
    protos = (("__arrow_c_stream__", "polars · pyarrow · DuckDB · pandas ≥ 2.2"),
              ("__dataframe__", "seaborn · pandas"),
              ("__narwhals_dataframe__", "altair · plotly · marimo"))
    for k, (p, who) in enumerate(protos):
        y = 210 + k * 30
        d.arrow([(380, 251), (408, 251), (408, y + 11), (432, y + 11)], "navy" if k == 0 else "")
        d.chip(434, y, 186, 22, p, "navy", "ms")
        d.arrow([(622, y + 11), (644, y + 11)], "faint")
        d.text(652, y + 15, who, "m", "start")
    d.text(20, 314, "copies, when you ask: to_pandas · to_numpy · to_records · to_bed(path) · save(path) (parquet)",
           "s", "start")
    return d


# ════════════════════════════════════════════════════════════════════════
# Guide figures requested by the reviewers
# ════════════════════════════════════════════════════════════════════════

@fig
def loci_halfopen():
    d = Diagram("loci-halfopen", 880, 280,
                "Half-open coordinates make lengths and overlaps plain arithmetic: [s, e) has e − s bases, two "
                "intervals overlap when s1 < e2 and s2 < e1, a book-ended pair does not, and a zero-length "
                "interval is the point between two bases; a GTF's 1-based start becomes start − 1.")
    X0, step = 120, 58
    sx = lambda p: X0 + p * step
    ay = 246
    for p in range(13):
        d.line([(sx(p), 56), (sx(p), ay - 2)], "grid")
    d.line([(sx(0), ay), (sx(12), ay)], "ln")
    for p in range(13):
        d.line([(sx(p), ay - 4), (sx(p), ay + 4)], "ln")
        d.text(sx(p), ay + 18, str(p), "ms")
    d.text(108, ay + 4, "0-based position", "s", "end")
    # GTF note
    d.rect(20, 14, 330, 24, "bx dark")
    d.text(32, 31, "GTF row:  start 4 · end 7  (1-based, closed)", "m w", "start")
    d.arrow([(200, 40), (sx(3), 61)], "navy")
    d.text(sx(3) + 10, 54, "start − 1 = 3 · end stays 7", "lbl", "start")
    # lane A
    yA = 70
    d.text(20, yA + 4, "[3, 7)", "m", "start")
    for k in range(3, 7):
        d.rect(sx(k) + 1, yA - 7, step - 2, 14, "iv fg", r=2)
        d.text(sx(k) + step / 2, yA + 4, str(k), "ms w")
    d.text(sx(7) + 10, yA + 4, "end − start = 7 − 3 = 4 bases", "s", "start")
    # lane B
    yB = 116
    d.text(20, yB + 4, "[7, 10)", "m", "start")
    for k in range(7, 10):
        d.rect(sx(k) + 1, yB - 7, step - 2, 14, "iv fgl", r=2)
    d.text(sx(7), yB + 24, "book-ended: 3 < 10 but not 7 < 7 → no overlap", "s", "start")
    # lane C
    yC = 162
    d.text(20, yC + 4, "[5, 9)", "m", "start")
    for k in range(5, 9):
        d.rect(sx(k) + 1, yC - 7, step - 2, 14, "iv fh" if k < 7 else "iv fgl", r=2)
        if k < 7:
            d.text(sx(k) + step / 2, yC + 4, str(k), "ms w")
    d.text(sx(5), yC + 24, "overlaps [3, 7): 3 < 9 and 5 < 7 · shared bases 5, 6", "s", "start")
    # lane D
    yD = 208
    d.text(20, yD + 4, "[5, 5)", "m", "start")
    d.line([(sx(5), yD - 9), (sx(5), yD + 9)], "ln navy thick")
    d.text(sx(5) + 8, yD + 4, "0 bases · the point between bases 4 and 5 · inside [3, 7): 3 < 5 < 7", "s", "start")
    return d


@fig
def loci_nearest():
    d = Diagram("loci-nearest", 900, 272,
                "nearest() reports the gap between interval ends: 0 for an overlap or a book-ended pair, the "
                "gap in bases otherwise (the closer neighbour, left on a tie), and −1 when the query's "
                "chromosome has nothing in the reference.")
    sx = lambda p: 110 + (p - 95) * 5.4          # chr1: 95..215 → 110..758
    ry, qy = 48, 120
    for y, lab, sub in ((ry, "r", "reference"), (qy, "q", "query")):
        d.text(20, y + 4, lab, "tm", "start")
        d.text(36, y + 4, sub, "s", "start")
        d.line([(sx(95), y), (sx(215), y)], "ln faint")
        d.line([(790, y), (880, y)], "ln faint")
    d.text(sx(215), 20, "chr1", "ms", "end")
    d.text(880, 20, "chr3", "ms", "end")
    for k, (s, e) in enumerate(((110, 120), (150, 160))):
        d.interval(sx(s), sx(e), ry, 14, "fn")
        d.text((sx(s) + sx(e)) / 2, ry - 12, f"r[{k}]  [{s}, {e})", "ms")
    q = ((0, 100, 110), (2, 150, 155), (1, 200, 210))
    for k, s, e in q:
        d.interval(sx(s), sx(e), qy, 14, "fg")
        d.text((sx(s) + sx(e)) / 2, qy + 24, f"q[{k}]  [{s}, {e})", "ms")
    # q[0]: book-ended with r[0]
    d.arrow([(sx(110), qy - 8), (sx(110), ry + 8)], "navy")
    d.text(sx(110) + 6, 90, "book-ended → row 0, dist 0", "lbl", "start")
    # q[2]: inside r[1]
    d.arrow([(sx(152.5), qy - 8), (sx(152.5), ry + 8)], "navy")
    d.text(sx(152.5) - 6, 72, "inside → row 1, dist 0", "lbl", "end")
    # q[1]: gap to r[1]
    _dim(d, sx(160), sx(200), 100, "dist 40 = 200 − 160 → row 1")
    d.line([(sx(160), ry + 8), (sx(160), 100)], "ln faint dash")
    d.line([(sx(200), qy - 8), (sx(200), 100)], "ln faint dash")
    d.arrow([(sx(120), 162), (sx(200), 162)], "faint", both=True, dash=True)
    d.text((sx(120) + sx(200)) / 2, 176, "gap to r[0] would be 80: the closer row wins (the left one on an exact tie)", "ms")
    # chr3
    d.interval(808, 862, qy, 14, "fg")
    d.text(835, qy + 24, "q[3]  [0, 10)", "ms")
    d.text(835, ry - 12, "no r row on chr3", "ms")
    # outputs under each bar
    d.text(20, 208, "rows", "s", "start")
    d.text(20, 234, "dist", "s", "start")
    for cx, r_, dist in ((sx(105), 0, 0), (sx(152.5), 1, 0), (sx(205), 1, 40), (835, -1, -1)):
        for y, v in ((204, r_), (230, dist)):
            d.rect(cx - 20, y - 12, 40, 22, "bx hl" if v >= 0 else "bx", r=4)
            d.text(cx, y + 4, str(v).replace("-", "−"), "m")
    d.text(20, 264, "q.nearest(r) → rows = [0, 1, 1, −1], dist = [0, 40, 0, −1]   (in row order q[0], q[1], q[2], q[3])", "m", "start")
    return d


@fig
def genes_tss_rule():
    d = Diagram("genes-tss-rule", 940, 246,
                "A gene's TSS is the 1-bp interval [t, t+1) in 0-based coordinates, with t = start on '+' and "
                "t = end − 1 on '−'; a GTF's 1-based start loses one on the way in. genes.promoters(r) builds "
                "the windows [t − r, t + r + 1) around that base on each call.")
    r = 1000
    # strand, panel x, GTF start / end, stored start / end, origin and px per bp of the panel's axis
    panels = (("+", 20, 1001, 5000, 1000, 5000, 0, 0.074), ("−", 490, 10001, 11000, 10000, 11000, 9950, 0.17))
    for strand, px, g1, g2, s0, e0, origin, k in panels:
        gx = lambda p: px + 40 + (p - origin) * k
        plus = strand == "+"
        t = s0 if plus else e0 - 1
        tx = gx(t) if plus else gx(t + 1) - 10                   # the 1-bp box is drawn 10 px wide
        d.rect(px, 14, 420, 24, "bx dark")
        d.text(px + 12, 31, f"GTF  chr1  gene  {g1}  {g2}  .  {strand}   1-based, closed", "m w", "start")
        d.arrow([(px + 190, 40), (gx(s0), 92)], "navy")
        d.text(px + 200, 60, f"stored as [{s0}, {e0})", "lbl", "start")
        d.text(px + 200, 74, "start − 1, end kept", "lbl", "start")
        gy = 108
        d.rect(gx(s0), gy - 7, gx(e0) - gx(s0), 14, "iv fnl", r=2)
        if plus:
            d.head(gx(e0) + 2, gy, 0, "hd navy", 9)
        else:
            d.head(gx(s0) - 2, gy, math.pi, "hd navy", 9)
        d.text(gx(s0), gy + 26, str(s0), "ms", "middle")
        d.text(gx(e0), gy + 26, str(e0), "ms", "middle")
        d.rect(tx, gy - 12, 10, 24, "iv fh", r=2)
        d.text(tx + 5, gy + 46, "t = start" if plus else "t = end − 1", "t", "middle")
        d.text(tx + 5 + (16 if plus else -16), gy + 64, f"TSS = [t, t+1) = [{t}, {t + 1})", "m",
               "start" if plus else "end")
        # the window of promoters(r): [t - r, t + r + 1), clipped at 0
        wa, wb = max(0, t - r), t + r + 1
        wy = 206
        d.rect(gx(wa), wy - 7, gx(wb) - gx(wa), 14, "bx hl", r=3)
        d.line([(tx + 5, gy + 72), (tx + 5, wy - 8)], "ln faint dash")
        _bracket(d, gx(wa), gx(wb), wy + 16, 6)
        d.text(gx(wa), wy + 30, f"genes.promoters({r}) → [{wa}, {wb})", "m", "start")
    return d


@fig
def genes_nearest_tss():
    d = Diagram("genes-nearest-tss", 940, 318,
                "Genes.nearest(cre) finds, for each row, the nearest gene start and gives the gap to it signed by "
                "the gene's strand: 0 when the start lies inside the row, negative upstream, positive "
                "downstream; max_distance=1000 turns the farther rows into (-1, None, NaN).")
    X0, X1 = 70, 570
    c1 = lambda p: X0 + p * (X1 - X0) / 11500       # chr1 0..11,500
    c2 = lambda p: X0 + p * (X1 - X0) / 21000       # chr2 0..21,000
    peaks1 = [(0, 900, 1100), (1, 1900, 2100), (2, 4900, 5100), (3, 9950, 10050), (4, 10900, 11100)]
    peaks2 = [(5, 500, 600), (6, 5000, 5100)]
    far = {2, 5, 6}                                   # farther than max_distance=1000

    def gene(sx, y, name, a, b, t, plus, lab):
        d.line([(X0, y), (X1, y)], "ln faint")
        d.rect(sx(a), y - 6, sx(min(b, 21000 if sx is c2 else b)) - sx(a), 12, "iv fnl", r=2)
        if plus:
            d.head(sx(min(b, 21000 if sx is c2 else b)) + 2, y, 0, "hd navy", 8)
        else:
            d.head(sx(a) - 2, y, math.pi, "hd navy", 8)
        d.rect(sx(t) - 4, y - 10, 8, 20, "iv fh", r=1)
        d.text(sx(t) + (8 if plus else -8), y - 14, lab, "s", "start" if plus else "end")

    def peak_row(sx, y, peaks):
        d.line([(X0, y), (X1, y)], "ln faint")
        for i, a, b in peaks:
            d.interval(sx(a), sx(b), y, 12, "fgl" if i in far else "fg")
            d.text((sx(a) + sx(b)) / 2, y - 11, str(i), "ms")

    # chr1: GENE_A '+' and GENE_B '−'
    row_label(d, 56, "chr1", "genes", x=56)
    gene(c1, 52, "GENE_A", 1000, 5000, 1000, True, "GENE_A '+' · start 1000")
    gene(c1, 52, "GENE_B", 10000, 11000, 10999, False, "GENE_B '−' · start 10999")
    row_label(d, 108, "cre", "rows 0–4", x=56)
    peak_row(c1, 104, peaks1)
    for t in (1000, 10999):
        d.line([(c1(t), 62), (c1(t), 168)], "ln faint dash")
    _dim(d, c1(1001), c1(1900), 128, "+899")
    _dim(d, c1(1001), c1(4900), 152, "+3899")
    _dim(d, c1(10050), c1(10999), 128, "+949", dy=-7)
    d.text(c1(1001), 172, "above a '+' start = downstream, positive", "s", "start")
    d.text(c1(10999), 148, "below a '−' start = downstream, positive", "s", "end")
    # chr2: GENE_C '+', both rows upstream
    row_label(d, 210, "chr2", "genes", x=56)
    gene(c2, 206, "GENE_C", 20000, 30000, 20000, True, "")
    d.text(c2(20000) - 8, 192, "GENE_C '+' · start 20000", "s", "end")
    row_label(d, 252, "cre", "rows 5–6", x=56)
    peak_row(c2, 248, peaks2)
    d.line([(c2(20000), 216), (c2(20000), 296)], "ln faint dash")
    _dim(d, c2(600), c2(20000), 272, "−19400   upstream: negative")
    _dim(d, c2(5100), c2(20000), 292, "−14900")
    # the two results, aligned to the rows of cre
    tx = 620
    d.text(tx, 28, "genes.nearest(cre)", "m", "start")
    d.text(tx + 180, 28, "max_distance=1000", "m", "start")
    for j, (h, x) in enumerate((("row", tx), ("gene_name", tx + 34), ("distance", tx + 112),
                                ("gene", tx + 180), ("distance", tx + 220))):
        d.text(x, 50, h, "s", "start")
    res = [(0, "GENE_A", "0.0"), (1, "GENE_A", "899.0"), (2, "GENE_A", "3899.0"), (3, "GENE_B", "949.0"),
           (4, "GENE_B", "0.0"), (5, "GENE_C", "−19400.0"), (6, "GENE_C", "−14900.0")]
    gene_row = {"GENE_A": 0, "GENE_B": 1, "GENE_C": 2}
    for i, name, dist in res:
        y = 72 + 22 * i
        if i in far:
            d.rect(tx + 172, y - 14, 120, 20, "bx", r=4)
        else:
            d.rect(tx + 172, y - 14, 120, 20, "bx hl", r=4)
        d.text(tx, y, str(i), "ms", "start")
        d.text(tx + 34, y, name, "m", "start")
        d.text(tx + 164, y, dist, "m", "end")
        if i in far:
            d.text(tx + 180, y, "−1", "m ink-muted", "start")
            d.text(tx + 284, y, "NaN", "m ink-muted", "end")
        else:
            d.text(tx + 180, y, str(gene_row[name]), "m", "start")
            d.text(tx + 284, y, dist, "m", "end")
    d.text(tx, 252, "distance: to the gene start, signed by", "s", "start")
    d.text(tx, 266, "the gene's strand · 0 when the start", "s", "start")
    d.text(tx, 280, "lies inside the row · light rows are", "s", "start")
    d.text(tx, 294, "farther than max_distance", "s", "start")
    return d


@fig
def bedpe_count_2d():
    d = Diagram("bedpe-count-2d", 940, 338,
                "count_pairs_2d counts both orientations of every pair, so the matrix over one set is symmetric "
                "and a pair with both ends in one window adds 2 to the diagonal; with loci_b the matrix is "
                "windows of a × windows of b and not symmetric.")
    wy = 172
    wx = lambda i: 40 + i * 110
    d.text(40, 22, "LOCI_A · 4 WINDOWS ON chr1 · 3 READ PAIRS", "cap", "start")
    d.line([(30, wy), (460, wy)], "ln faint")
    for i in range(4):
        d.rect(wx(i), wy - 11, 90, 22, "iv fnl", r=3)
        d.text(wx(i) + 45, wy + 4, f"w{i}", "m")
    arcs = ((wx(0) + 45, wx(2) + 45, 50, "p0: w0 – w2"), (wx(1) + 20, wx(1) + 70, 16, "p1: w1 – w1"),
            (wx(3) + 45, wx(0) + 45, 98, "p2: w3 – w0"))
    for a, b, h, lab in arcs:
        d.path(f"M{a},{wy - 12} Q{(a + b) / 2},{wy - 12 - 2 * h} {b},{wy - 12}", "ln purple")
        d.text((a + b) / 2, wy - 12 - h - 6, lab, "ms")
    # the loci_b windows of the second matrix
    for k, (i0, i1) in enumerate(((0, 1), (2, 3))):
        x1, x2 = wx(i0) + 4, wx(i1) + 86
        d.line([(x1, wy + 18), (x1, wy + 24), (x2, wy + 24), (x2, wy + 18)], "ln navy")
        d.text((x1 + x2) / 2, wy + 38, f"loci_b row b{k}", "ms")
    d.text(40, wy + 66, "each end → its window by searchsorted; a pair is", "s", "start")
    d.text(40, wy + 80, "counted once as (i, j) and once as (j, i)", "s", "start")
    d.text(40, wy + 108, "scipy.sparse CSR · shape (len(loci_a), len(loci_b))", "m", "start")
    d.text(40, wy + 126, "M[i, j] = pairs with one end in window i, the other in j", "s", "start")
    # the symmetric matrix
    mx, my, c = 580, 50, 30
    d.text(mx, 22, "count_pairs_2d(loci_a, pairs) · 4 × 4", "cap", "start")
    vals = {(0, 2): 1, (2, 0): 1, (1, 1): 2, (0, 3): 1, (3, 0): 1}
    grid = {(i, j): vals.get((i, j), 0) for i in range(4) for j in range(4)}
    _cells(d, mx, my, grid, lambda i, j: (i, j) in vals, 4, 4, c, c, "iv fpl", "chip")
    d.rect(mx + c, my + c, c - 3, c - 3, "bx hl", r=3)
    d.text(mx + c + (c - 3) / 2, my + c + c / 2 + 2.5, "2", "m")
    for k in range(4):
        d.text(mx - 8, my + k * c + c / 2 + 3, f"w{k}", "ms", "end")
        d.text(mx + k * c + c / 2 - 1, my - 6, f"w{k}", "ms")
    d.path(f"M{mx + 2.5 * c},{my + 0.5 * c + 8} Q{mx + 3.3 * c},{my + 3.3 * c} {mx + 0.5 * c + 8},{my + 2.5 * c}", "ln purple dash")
    d.head(mx + 0.5 * c + 8, my + 2.5 * c, math.radians(200), "hd purple", 6)
    d.head(mx + 2.5 * c, my + 0.5 * c + 8, math.radians(-70), "hd purple", 6)
    tx = mx + 4 * c + 12
    d.text(tx, my + c + 4, "(1, 1) = 2", "s", "start")
    d.text(tx, my + c + 18, "both ends of p1 in w1: +1 per end", "ms", "start")
    d.text(tx, my + 2 * c + 10, "(0, 2) = (2, 0) = 1", "s", "start")
    d.text(tx, my + 2 * c + 24, "both orientations of p0", "ms", "start")
    d.text(mx, my + 4 * c + 16, "symmetric: M == M.T · M.sum() = 6 = 2 × 3 pairs", "ms", "start")
    # loci_b variant
    by = my + 4 * c + 62
    d.text(mx, by - 24, "loci_b GIVEN · a × b, NOT SYMMETRIC", "cap", "start")
    bvals = {(0, 1): 2, (1, 0): 2, (2, 0): 1, (3, 0): 1}
    bgrid = {(i, j): bvals.get((i, j), 0) for i in range(4) for j in range(2)}
    cb = 22
    _cells(d, mx + 24, by, bgrid, lambda i, j: (i, j) in bvals, 2, 4, cb, cb, "iv fpl", "chip")
    for k in range(4):
        d.text(mx + 18, by + k * cb + cb / 2 + 3, f"w{k}", "ms", "end")
    for k in range(2):
        d.text(mx + 24 + k * cb + cb / 2 - 1, by - 6, f"b{k}", "ms")
    nx_ = mx + 24 + 2 * cb + 14
    d.text(nx_, by + 12, "b0 holds w0, w1 · b1 holds w2, w3", "ms", "start")
    d.text(nx_, by + 30, "w0: p0 → b1, p2 → b1 = 2", "ms", "start")
    d.text(nx_, by + 48, "w1: p1, both ends → b0 = 2", "ms", "start")
    d.text(nx_, by + 66, "w2, w3: one end each → b0", "ms", "start")
    return d


@fig
def arch_gene_links():
    d = Diagram("arch-gene-links", 940, 340,
                "gene_anchors keeps the linked CREs whose centre lies in the window TSS ± r of a gene "
                "(rows 0 and 1 for GENE_A); gene_links adds every CRE in contact with them, with its contact "
                "(summed ep.w) and its share of the gene's contact; group_contact sums that contact per group.")
    d.text(20, 22, "GENE_ANCHORS(genes, r=1000) · mode=\"center\", linked=True", "cap", "start")
    gy, cy = 84, 136
    # chr1 axis with GENE_A and the window around its start
    d.line([(40, cy), (640, cy)], "ln faint")
    d.text(36, cy + 4, "chr1", "ms", "end")
    d.rect(60, 36, 192, cy + 16 - 36, "bx hl", r=6)
    d.text(70, 54, "TSS ± r", "s", "start")
    d.rect(110, gy - 5, 220, 10, "iv fnl", r=2)
    d.head(336, gy, 0, "hd navy", 8)
    d.rect(108, gy - 10, 4, 20, "iv fh", r=1)
    d.text(118, gy - 10, "GENE_A '+' · TSS", "s", "start")
    X = {0: 110, 1: 214, 2: 390, 4: 580}
    for r, x in X.items():
        d.rect(x - 9, cy - 7, 18, 14, "iv fg" if r in (0, 1) else "iv fgl", r=2)
        d.text(x, cy - 12, str(r), "m")
    # chr2 stub with row 5
    d.line([(690, cy), (800, cy)], "ln faint")
    d.text(806, cy + 4, "chr2", "ms", "start")
    X[5] = 740
    d.rect(731, cy - 7, 18, 14, "iv fgl", r=2)
    d.text(740, cy - 12, "5", "m")
    # edges from the anchors, raw contact ep.w
    for a, b, w, h in ((0, 2, "6", 22), (1, 4, "3", 38), (0, 5, "9", 56)):
        x1, x2 = X[a], X[b]
        d.path(f"M{x1},{cy + 8} Q{(x1 + x2) / 2},{cy + 8 + 2 * h} {x2},{cy + 8}", "ln purple")
        mx_, my_ = (x1 + x2) / 2, cy + 8 + h
        d.rect(mx_ - 11, my_ - 9, 22, 16, "chip white", r=8)
        d.text(mx_, my_ + 3, w, "ms")
    d.text(680, 54, "solid: anchors of GENE_A", "s", "start")
    d.text(680, 70, "(centre in the window)", "s", "start")
    d.text(680, 90, "arc label: ep.w, raw contact", "s", "start")
    # gene_links for GENE_A
    ty = 262
    d.text(20, ty - 30, "GENE_LINKS(genes, r=1000) · GENE_A", "cap", "start")
    hdr = (("row", 34, "middle"), ("role", 64, "start"), ("contact", 186, "end"), ("share", 246, "end"))
    rows = (("0", "anchor", "NaN", "NaN"), ("1", "anchor", "NaN", "NaN"), ("2", "partner", "6.0", "0.333"),
            ("4", "partner", "3.0", "0.167"), ("5", "partner", "9.0", "0.500"))
    # two columns of rows keep the table short
    for k, vals in enumerate(rows):
        col, line = divmod(k, 3)
        x0, y = 20 + col * 290, ty + line * 22
        if line == 0:
            for h, x, a in hdr:
                d.text(x0 + x, ty - 8, h, "s", a)
        d.rect(x0 + 10, y - 4, 252, 19, "chip white" if vals[1] == "anchor" else "chip", r=4)
        for (h, x, a), v in zip(hdr, vals):
            d.text(x0 + x, y + 10, v, "ms" if v == "NaN" else "m", a)
    d.text(320, ty + 58, "share = contact / 18.0, the summed partner contact", "s", "start")
    # group_contact
    gx = 620
    d.text(gx, ty - 30, "GROUP_CONTACT", "cap", "start")
    d.rect(gx, ty - 12, 300, 52, "bx navy")
    d.text(gx + 12, ty + 8, "{'GENE_A': rows 0, 1}", "m", "start")
    d.text(gx + 12, ty + 29, "contact 18.0 · n_partners 3", "tm", "start")
    return d


@fig
def signal_bins_rule():
    d = Diagram("signal-bins-rule", 940, 362,
                "A window of n bases is cut into n_bins bins with integer edges floor(n·b / n_bins), so "
                "fractional bins split the same way on every window, and a bin that lies entirely outside the "
                "chromosome has no data and reads 0. pybigtools reads the window in one binned call or base "
                "by base, and both paths give these numbers.")
    vals = [1, 3, 4, 4, 2, 2, 6, 6, 6, 2]
    bw = 36
    base = 140
    scale = 10.0

    def panel(x0, first_base, edges, means, title, sub):
        d.text(x0, 24, title, "cap", "start")
        d.text(x0, 40, sub, "ms", "start")
        pts = []
        for k in range(10):
            b = first_base + k
            x = x0 + k * bw
            if b < 0:
                d.rect(x, base - 70, bw, 70, "iv fl", r=0)
            else:
                v = vals[b]
                pts += [(x, base - v * scale), (x + bw, base - v * scale)]
                d.text(x + bw / 2, base + 56, str(v), "ms")
        d.line(pts, "ln thin")
        d.line([(x0, base), (x0 + 10 * bw, base)], "ln")
        for k, e in enumerate(edges):
            x = x0 + e * bw
            d.line([(x, base - 76), (x, base + 8)], "ln navy")
            d.text(x, base + 22, str(e), "m")
            if k:
                lo = edges[k - 1]
                m = means[k - 1]
                xm = x0 + (lo + e) / 2 * bw
                d.rect(x0 + lo * bw + 3, base - max(m * scale, 3), (e - lo) * bw - 6, max(m * scale, 3), "iv fgl", r=2)
                d.text(xm, base - 7 if m else base - 8, f"{m:.4g}", "m")
                d.text(xm, base + 40, f"{e - lo} bases", "ms")
        for k in range(11):
            d.text(x0 + k * bw, base + 72, str(first_base + k).replace("-", "−"), "ms")
        d.text(x0 + 5 * bw, base + 88, "rows: per-base value · base index · bars = per-bin mean", "s")

    panel(40, 0, [0, 2, 5, 7, 10], [2, 3.333, 4, 4.667], "WINDOW [0, 10) · n = 10 · n_bins = 4",
          "edges floor(10·b/4) = 0, 2, 5, 7, 10 · widths 2, 3, 2, 3")
    panel(500, -5, [0, 5, 10], [0, 2.8], "WINDOW [−5, 5) · n = 10 · n_bins = 2",
          "edges floor(10·b/2) = 0, 5, 10 · the first bin is off the chromosome")
    d.text(500 + 2.5 * bw, base - 48, "before base 0:", "s")
    d.text(500 + 2.5 * bw, base - 34, "no data → 0", "s")
    # one reader, two paths to the same bins
    ey = 266
    d.text(40, ey - 10, "ONE READER, PYBIGTOOLS · TWO PATHS, ONE RULE", "cap", "start")
    paths = (("values(chrom, start, end, bins=n_bins, exact=True)", "one call: the window lies inside the chromosome",
              "and n_bins divides n (mean, min, max, sum, coverage)", "bx green"),
             ("values(chrom, start, end), then binned in numpy", "every other window, and every std: per base,",
              "NaN where there is no data · both windows above", "bx"))
    for k, (call, l1, l2, cls) in enumerate(paths):
        x = 40 + k * 440
        d.rect(x, ey, 420, 60, cls)
        d.text(x + 14, ey + 20, call, "m", "start")
        d.text(x + 14, ey + 37, l1, "s", "start")
        d.text(x + 14, ey + 51, l2, "s", "start")
    d.text(470, ey + 84, "both paths give the same edges and the same numbers wherever both apply", "s")
    return d


@fig
def motifs_threshold():
    d = Diagram("motifs-threshold", 960, 346,
                "genomeblocks turns a motif's count matrix into one log-odds matrix and, from that matrix's "
                "exact score distribution, one cutoff per motif; lightmotif scans the matrix against the cutoff. "
                "A cutoff at or below the lowest reachable score raises, and an infinite cutoff gives no hit.")
    counts = {"A": [12, 0, 1, 20, 2, 9], "C": [3, 1, 0, 0, 16, 5], "G": [4, 19, 1, 0, 1, 4], "T": [1, 0, 18, 0, 1, 2]}
    lo = {"A": [1.2, -5.7, -2.2, 2.0, -1.3, 0.8], "C": [-0.7, -2.2, -5.7, -5.7, 1.7, -0.0],
          "G": [-0.3, 1.9, -2.2, -5.7, -2.2, -0.3], "T": [-2.2, -5.7, 1.8, -5.7, -2.2, -1.3]}

    def matrix(x, y, m, title, fmt, cw, k):
        d.text(x, y - 10, title, "cap", "start")
        for i, b in enumerate("ACGT"):
            yy = y + 12 + i * 18
            d.text(x, yy, b, "tm", "start")
            for j, v in enumerate(m[b]):
                d.rect(x + 16 + j * cw, yy - 13, cw - 3, 17, k, r=2)
                d.text(x + 16 + j * cw + (cw - 3) / 2, yy, fmt(v), "ms")
        return x + 16 + 6 * cw

    xe = matrix(20, 44, counts, "COUNTS · W × 4 (JASPAR)", str, 26, "chip")
    d.arrow([(xe + 6, 72), (xe + 124, 72)], "navy")
    d.text(xe + 65, 60, "Library.logodds(i)", "ms")
    d.text(20, 132, "log2((c + 0.1) / (total + 0.4) / 0.25)", "ms", "start")
    d.text(20, 146, "float32, lightmotif's summation order", "ms", "start")
    lx = xe + 130
    lxe = matrix(lx, 44, lo, "LOG-ODDS · bits, float32",
                 lambda v: f"{v:+.1f}".replace("-", "−").replace("+0.0", "0.0"), 34, "iv fnl")
    d.text(lx, 132, "the one matrix lightmotif scans", "s", "start")
    # exact score distribution
    hx, hy, hw, hh = 20, 196, 420, 84
    d.text(hx, hy - 10, "EXACT SCORE DISTRIBUTION · 0.001-BIT GRID", "cap", "start")
    d.arrow([(lx + 60, 138), (lx + 60, hy - 16)], "navy")
    d.text(lx + 52, 166, "threshold_from_pvalue(matrix, p)", "ms", "end")
    cols = [lo[b] for b in "ACGT"]
    scores = [0.0]
    for j in range(6):
        scores = [s + cols[b][j] for s in scores for b in range(4)]
    lo_s, hi_s = min(scores), max(scores)
    nb = 42
    width = (hi_s - lo_s) / nb
    hist = [0] * nb
    for s in scores:
        hist[min(int((s - lo_s) / width), nb - 1)] += 1
    cut = 7.487
    peak = max(hist)
    for k, n in enumerate(hist):
        x = hx + k * hw / nb
        h = (n / peak) ** 0.5 * (hh - 10)
        d.rect(x, hy + hh - h, hw / nb - 1, h, "iv fg" if lo_s + k * width >= cut else "iv fm", r=0)
    d.line([(hx, hy + hh), (hx + hw, hy + hh)], "ln")
    cx = hx + (cut - lo_s) / (hi_s - lo_s) * hw
    d.line([(cx, hy - 4), (cx, hy + hh + 4)], "ln green thick")
    d.text(cx - 6, hy + 8, "P(score ≥ s) ≤ 0.001", "ms", "end")
    d.text(cx - 6, hy + 22, "→ s = 7.49 bits", "m", "end")
    d.text(cx + 6, hy + 30, "hits", "s", "start")
    for s_, lab in ((lo_s, f"{lo_s:.0f}".replace("-", "−")), (0, "0"), (hi_s, f"{hi_s:.1f}")):
        d.text(hx + (s_ - lo_s) / (hi_s - lo_s) * hw, hy + hh + 16, lab, "ms")
    d.text(hx, hy + hh + 34, "score in bits of all 4⁶ sequences, uniform background", "ms", "start")
    d.text(hx, hy + hh + 52, "threshold= skips this step: the number given is the cutoff (one, or one per motif)",
           "s", "start")
    # one scan: the matrix bus (navy) and the cutoff bus (green) into lightmotif
    ex, ew = 580, 360
    d.line([(lxe + 6, 72), (ex + 250, 72), (ex + 250, 200)], "ln navy")
    d.head(ex + 250, 204, math.pi / 2, "hd navy")
    d.text(lxe + 14, 66, "matrix", "lbl", "start")
    d.line([(cx, hy - 4), (cx, 184), (ex + 90, 184), (ex + 90, 200)], "ln green")
    d.head(ex + 90, 204, math.pi / 2, "hd green")
    d.text(cx + 8, 178, "cutoff", "lbl", "start")
    d.rect(ex, 204, ew, 50, "bx navy")
    d.text(ex + ew / 2, 225, "lightmotif · one scan per motif", "t")
    d.text(ex + ew / 2, 242, "matrix and cutoff in, never the counts → hits", "s")
    d.text(ex, 276, "TWO RULES FOR EVERY CUTOFF", "cap", "start")
    d.rect(ex, 284, ew, 24, "bx warn", r=6)
    d.text(ex + 12, 300, "cutoff ≤ lowest score the motif can reach → ValueError", "s", "start")
    d.rect(ex, 314, ew, 24, "bx", r=6)
    d.text(ex + 12, 330, "cutoff = inf (motif too short for the p-value) → no hit", "s", "start")
    return d


@fig
def atlas_giggle_table():
    d = Diagram("atlas-giggle-table", 960, 384,
                "For every track, giggle fills GIGGLE's 2 × 2 table from the overlapping (query interval, track "
                "interval) pairs, the query's and the track's interval counts and the genome size; the Fisher "
                "test, GIGGLE's odds ratio with its 95% interval and the score follow, one row per track sorted "
                "by giggle_score. With ref= a reference set replaces the genome in the second row.")
    tx, ty, cw, ch = 96, 104, 196, 56
    # where n11 comes from
    d.chip(tx, 18, 2 * cw - 4, 24, "n_overlaps: overlapping (query, track) interval pairs", "white", "m")
    d.text(tx + cw - 2, 58, "read from the layer runs, bincount by track id", "s")
    d.arrow([(tx + 60, 44), (tx + 60, 66), (tx + 60, ty - 2)], "navy")
    # 2x2
    d.text(tx + cw / 2, ty - 10, "with track t", "s")
    d.text(tx + cw * 1.5, ty - 10, "without", "s")
    d.text(tx - 10, ty + 24, "query", "s", "end")
    d.text(tx - 10, ty + ch + 24, "genome", "s", "end")
    cells = (("n11 = n_overlaps", "overlapping pairs", "bx hl", 0, 0),
             ("n12 = n_query − n11", "the rest of the query", "bx", 0, 1),
             ("n21 = n_track − n11", "the rest of the track", "bx", 1, 0),
             ("n22 = N − n11 − n12 − n21", "the rest of the genome", "bx", 1, 1))
    for f, lab, k, i, j in cells:
        x, y = tx + j * cw, ty + i * ch
        d.rect(x, y, cw - 4, ch - 4, k, r=6)
        d.text(x + 10, y + 22, f, "m", "start")
        d.text(x + 10, y + 40, lab, "s", "start")
    d.text(tx - 76, ty + 2 * ch + 18, "N = genome_size / (mean_track_len + mean query length)", "ms", "start")
    d.text(tx - 76, ty + 2 * ch + 34, "N is at least n11 + n12 + n21 · every cell clipped at 0 · all tracks at once",
           "s", "start")
    # ref variant
    ry = 272
    d.rect(20, ry, 470, 94, "bx page")
    d.text(36, ry + 20, "ref= · A REFERENCE SET REPLACES THE GENOME ROW", "cap", "start")
    d.text(36, ry + 42, "n21 = (ref interval, track interval) pairs", "m", "start")
    d.text(36, ry + 60, "n22 = n_ref − n21", "m", "start")
    d.text(36, ry + 82, "adds the columns n_ref and n_ref_overlaps (n21)", "s", "start")
    # tests and scores
    dx = 530
    d.arrow([(tx + 2 * cw + 2, ty + 24), (510, ty + 24), (510, 38), (dx - 4, 38)], "navy")
    d.rect(dx, 18, 410, 40, "bx navy")
    d.text(dx + 205, 36, "stats.fisher(n11, n12, n21, n22, alternative=)", "m")
    d.text(dx + 205, 51, "hypergeometric tails, also in log space", "s")
    rows = (("p", "two-sided (default), greater or less", "s"),
            ("odds_ratio", "((n11+1)/max(1,n12)) / ((n21+1)/(n22+1))", "ms"),
            ("odds_ratio_low", "and odds_ratio_high: its 95% interval", "s"),
            ("giggle_score", "log2(odds_ratio) · (−log10 p): the sort key", "s"))
    for k, (name, f, cls) in enumerate(rows):
        y = 72 + k * 28
        d.chip(dx, y, 112, 22, name, "navy", "m")
        d.text(dx + 120, y + 15, f, cls, "start")
    # one row per track (the guide's example)
    oy = 210
    d.text(dx, oy, "ONE ROW PER TRACK, SORTED BY giggle_score", "cap", "start")
    heads = (("name", 0), ("n_overlaps", 56), ("odds_ratio", 146), ("p", 236), ("giggle_score", 300))
    for h, x in heads:
        d.text(dx + x, oy + 22, h, "ms", "start")
    data = (("t2", "3", "13.6", "0.0136", "7.02"), ("t1", "2", "6.70", "0.117", "2.56"),
            ("t0", "0", "1.16", "1.000", "0.00"))
    for i, row in enumerate(data):
        y = oy + 32 + i * 26
        d.rect(dx - 6, y, 416, 22, "bx hl" if i == 0 else "bx", r=4)
        for (h, x), v in zip(heads, row):
            d.text(dx + x, y + 15, v, "m", "start")
    d.text(dx, oy + 130, "then the metadata columns, when attached", "s", "start")
    return d


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    only = set(sys.argv[1:])
    for name, fn in FIGS.items():
        if only and name not in only:
            continue
        (OUT / f"{name}.svg").write_text(fn().svg())
        print(f"[diagram] {name}")


if __name__ == "__main__":
    main()

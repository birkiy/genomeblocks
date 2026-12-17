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
    d = Diagram("overview", 960, 602,
                "Package map. Each dataset is one object that carries its assembly. Operators combine two objects "
                "row by row, joins reduce to one value per row, and handles are measured onto rows. Genes and Pairs "
                "are built on Assembly, Loci and Locus. Whole-set work runs on one library per family. Readers turn "
                "each kind of input into a table once, and tables leave through to_* methods and the Arrow and "
                "dataframe protocols.")
    X0, X1, LX = 110, 940, 98
    # ── the algebra: objects, how they meet, questions
    row_label(d, 52, "Algebra", "questions", x=LX)
    d.rect(X0, 14, X1 - X0, 96, "bx navy")
    d.text(X0 + 16, 36, "Operators", "t", "start")
    d.text(X0 + 96, 36, "each dataset one object · each carries its assembly · two objects meet row by row",
           "s", "start")
    for k, (cap, s) in enumerate((
            ("objects", "Loci · Pairs · Genes · records (Block, Variants, hits) · Table · "
                        "Signal, Contacts (measured onto rows)"),
            ("meet", "overlap · through a Pairs · genes at promoters · records at their sites · "
                     "Table by attach(on=)"),
            ("questions", "a & b · a - b · a | b · a ^ b · a @ b · where · top · count · sum · measure  →  "
                          "a table · an array"))):
        y = 58 + 18 * k
        d.text(X0 + 16, y, cap.upper(), "cap", "start")
        d.text(X0 + 96, y, s, "ms", "start")
    d.arrow([(525, 112), (525, 138)])
    d.text(533, 130, "act on the tables below", "lbl", "start")
    # ── objects built on the core
    row_label(d, 172, "Objects", "built on the core", x=LX)
    half = (X1 - X0 - 10) / 2
    tabs = (("Genes", "genes · transcripts · links  →  spans · tss · features",
             "a gene model, record tables that point by row into tables of positions", "navy"),
            ("Pairs", "two positions per row  →  rows a, b of one anchor table",
             "each anchor position held once", "purple"))
    for i, (t, s, s2, k) in enumerate(tabs):
        x = X0 + i * (half + 10)
        d.node(x, 140, half, 62, t, s, kind=k, sub2=s2)
        d.line([(x + half / 2, 204), (x + half / 2, 214)])
    d.line([(X0 + half / 2, 214), (X1 - half / 2, 214)])
    d.arrow([(525, 214), (525, 240)])
    d.text(533, 233, "built on Assembly · Loci · Locus", "lbl", "start")
    # ── core row
    cy = 242
    row_label(d, cy + 44, "Core", "numpy columns", x=LX)
    d.rect(X0, cy, 190, 100, "bx")
    d.text(X0 + 95, cy + 24, "Assembly", "t")
    d.text(X0 + 95, cy + 40, "names ↔ int codes · sizes", "s")
    d.chip(X0 + 20, cy + 50, 150, 22, "codes[i] → names", "white")
    d.text(X0 + 95, cy + 88, "one per family of tables", "s")
    lx = X0 + 204
    d.rect(lx, cy, 430, 100, "bx green")
    d.text(lx + 16, cy + 24, "Loci", "t", "start")
    d.text(lx + 56, cy + 24, "each position once · row number = the join key", "s", "start")
    cx = lx + 16
    for w, s in ((80, "codes int32"), (86, "starts int64"), (74, "ends int64"), (86, "strands int8"),
                 (44, "cols")):
        d.chip(cx, cy + 34, w, 22, s, "white", "ms")
        cx += w + 6
    d.text(lx + 16, cy + 74, "every array read-only: columns are replaced, never edited", "s", "start")
    d.text(lx + 16, cy + 90, "kept on first use: start order, axis positions, layers", "s", "start")
    ux = lx + 444
    d.rect(ux, cy, X1 - ux, 100, "bx green")
    d.text((ux + X1) / 2, cy + 24, "Locus", "t")
    d.text((ux + X1) / 2, cy + 40, "one position", "s")
    d.chip(ux + 16, cy + 50, X1 - ux - 32, 22, "L[i] → LocusView", "white", "ms")
    d.text((ux + X1) / 2, cy + 88, "read-only view of row i", "s")
    # ── engines band
    d.arrow([(525, cy + 102), (525, cy + 130)])
    d.text(533, cy + 121, "whole-set work runs on", "lbl", "start")
    ey = cy + 132
    row_label(d, ey + 42, "Engines", "one per family", x=LX)
    ex0, ex1 = 140, 910
    d.rect(ex0, ey, ex1 - ex0, 92, "bx page")
    d.text(ex0 + 16, ey + 19, "one library per family · no call takes an engine argument · each imported on first use",
           "s", "start")
    fams = (("intervals", "numpy kernels", "green"), ("bigWig", "pybigtools", "green"),
            ("FASTA", ".fai + mmap", "navy"), ("text files", "polars", ""),
            ("relations", "scipy.sparse", "purple"), ("contacts", "h5py", "purple"))
    WE = (ex1 - ex0 - 32 - (len(fams) - 1) * 8) / len(fams)
    for j, (fam, eng, k) in enumerate(fams):
        x = ex0 + 16 + j * (WE + 8)
        d.rect(x, ey + 30, WE, 50, f"bx {k}" if k else "bx")
        d.text(x + WE / 2, ey + 50, fam, "t")
        d.text(x + WE / 2, ey + 68, eng, "m")
    # ── in / out band
    by = ey + 112
    row_label(d, by + 44, "In · out", "objects inside", x=LX)
    d.rect(X0, by, X1 - X0, 106, "bx page")
    d.text(X0 + 16, by + 20, "IN", "cap", "start")
    d.text(X0 + 62, by + 20, "Loci.read (BED · narrowPeak · bedGraph · VCF) · Loci.from_frame · Loci.from_records",
           "ms", "start")
    d.text(X0 + 62, by + 36, "Genes.read · Genes.read_ucsc · Pairs.read · Pairs.from_frame · gb.read_fasta   "
                             "(one reader per kind of input)", "ms", "start")
    d.text(X0 + 16, by + 58, "OUT", "cap", "start")
    d.text(X0 + 62, by + 58, "to_pandas · to_polars · to_arrow · to_numpy · to_bed · to_bedpe · to_gtf · "
                             "to_bed12 · save", "ms", "start")
    d.text(X0 + 62, by + 74, "__arrow_c_stream__ · __dataframe__ · __narwhals_dataframe__ → polars, DuckDB, "
                             "seaborn, altair", "ms", "start")
    d.text(X0 + 16, by + 96, "in between, a function takes objects: a Loci, a Pairs, a Genes, a region string "
                             "or a Locus; anything else raises TypeError", "s", "start")
    d.arrow([(124, by - 2), (124, cy + 102)])
    d.arrow([(926, cy + 102), (926, by - 2)])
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
                "Genes.read reads a GTF with polars into three record tables, genes, transcripts and links, "
                "whose pointer columns hold row numbers into three Loci of distinct intervals, spans, tss and "
                "features, on one Assembly; records that share an interval point to the same row.")
    d.rect(20, 12, 404, 26, "bx dark")
    d.text(32, 29, 'chr1  x  gene  1001  5000  .  +  .  gene_id "G1"; …', "m w", "start")
    d.arrow([(430, 25), (462, 25)])
    d.text(470, 29, "Genes.read, read with polars: start − 1, end kept, each interval once", "s", "start")
    d.text(20, 62, "RECORD TABLES · PROPS OF NUMPY COLUMNS", "cap", "start")
    d.text(650, 62, "INTERVAL TABLES · LOCI ON ONE ASSEMBLY", "cap", "start")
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
# BEDPE & pairs
# ════════════════════════════════════════════════════════════════════════

@fig
def bedpe_reader():
    d = Diagram("bedpe-reader", 940, 284,
                "Pairs.read reads a BEDPE with polars, keeps each distinct anchor interval once in P.anchors "
                "(a Loci) and stores, per loop, the rows of its two anchors in P.a and P.b, with name and score "
                "in P.cols; a join through the loops, P.anchors_overlap and P.overlaps take that table.")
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
    d.text(310, 128, "read", "ms")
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
    for i, (t, s) in enumerate((("a @ loops @ b", "rows joined by a loop"),
                                ("P.anchors_overlap", "both ends against a Loci"),
                                ("P.overlaps(region)", "loops touching the region"))):
        y = 30 + i * 85
        d.node(762, y, 170, 54, t, s, mono=True)
        d.arrow([(744, 140), (752, 140), (752, y + 27), (760, y + 27)])
    return d


# ════════════════════════════════════════════════════════════════════════
# columnar
# ════════════════════════════════════════════════════════════════════════

@fig
def columnar_rows():
    d = Diagram("columnar-rows", 900, 432,
                "Every column describing the CREs is aligned by row, and a join stores pairs of row "
                "numbers, so joins are array indexing; a Genes is three record tables that point by "
                "row into three interval tables.")
    y0, rh = 62, 24
    # a join (left): cre to cre through the loops of loops.bedpe
    d.text(20, 24, "JOIN · cre @ loops @ cre", "cap", "start")
    for h, x in (("i", 28), ("j", 62), ("score", 96)):
        d.text(x, 48, h, "s", "start")
    E = [(0, 2, 5), (0, 5, 1), (1, 4, 3), (5, 6, 2)]
    hl_edge = 2
    for k, (a, b, w) in enumerate(E):
        y = y0 + k * rh
        d.rect(20, y, 160, rh - 4, "bx hl" if k == hl_edge else "bx", r=3)
        for x, v in ((28, a), (62, b), (96, w)):
            d.text(x, y + 14, str(v), "m", "start")
    d.text(20, y0 + 4 * rh + 14, "i and j are row numbers:", "s", "start")
    d.text(20, y0 + 4 * rh + 28, "no uid → row lookup", "s", "start")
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
    # the highlighted pair (1, 4) points at rows 1 and 4
    ey = y0 + hl_edge * rh + 10
    for r in hl:
        ty = y0 + r * rh + 10
        d.path(f"M182,{ey} C222,{ey} 222,{ty} {lx - 6},{ty}", "ln navy")
        d.head(lx - 2, ty, 0, "hd navy", 6)
    # same rows (right): columns computed on the CREs
    ax = 566
    d.text(ax, 24, "SAME ROWS: COLUMNS OF THE CREs", "cap", "start")
    for h, x in (("label", 0), ("gene", 104), ("h3k27ac", 172)):
        d.text(ax + x + 4, 48, h, "s", "start")
    ann = [("Promoter-TSS", "GENE_A", "8.88"), ("Promoter-TSS", "GENE_A", "3.03"), ("3UTR", "GENE_A", "8.29"),
           ("Promoter-TSS", "GENE_B", "5.32"), ("Promoter-TSS", "GENE_B", "7.06"), ("Intergenic", "GENE_C", "NaN"),
           ("Intergenic", "GENE_C", "NaN")]
    for i, (a, g, st) in enumerate(ann):
        y = y0 + i * rh
        d.rect(ax, y, 236, rh - 4, "bx hl" if i in hl else "bx", r=3)
        d.text(ax + 4, y + 14, a, "m", "start")
        d.text(ax + 108, y + 14, g, "m", "start")
        d.text(ax + 176, y + 14, st, "m", "start")
    d.text(ax, y0 + 7 * rh + 12, "genes.labels · genes.nearest · cre.measure", "s", "start")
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
def assembly_recode():
    d = Diagram("assembly-recode", 940, 306,
                "Two tables read separately carry their own Assembly and codes; when they meet, Loci._check "
                "first runs the naming check, then maps the right-hand names onto the left-hand codes, "
                "appends unseen names to the left Assembly, and builds a re-coded twin of the right-hand "
                "table that shares its coordinates, so the kernels compare integers on one Assembly.")
    top, h = 20, 196
    # a
    d.rect(20, top, 230, h, "bx green")
    d.text(36, 44, "a", "tm", "start")
    d.text(56, 44, "Loci · its own Assembly", "s", "start")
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
    d.text(726, 44, "Loci · another Assembly", "s", "start")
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
    d.text(mx + 32, 110, "lut[c] = a.assembly._add(b.assembly.names[c])", "m", "start")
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
    d.text(36, ry + 20, "Assembly a, after", "s", "start")
    d.text(36, ry + 40, "chr2 → 0 · chr1 → 1 · chrX → 2", "m", "start")
    d.arrow([(60, top + h + 2), (60, ry - 2)], "green")
    d.rect(mx, ry, mw, 54, "bx green")
    d.text(mx + 16, ry + 20, "b′ = b on a's Assembly, same rows; b itself unchanged", "s", "start")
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
    d.text(863, 104, "one Assembly", "s")
    d.text(863, 120, "input row order", "s")
    d.text(20, 160, "a function handed a frame raises TypeError naming Loci.read · Loci.from_frame · "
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

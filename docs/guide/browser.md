---
title: Browser
parent: User Guide
layout: default
nav_order: 6
---

# Browser
{: .no_toc }

Three ways to look at a region. `gb.browser` draws a vector figure with
matplotlib; `gb.igv_html` writes one HTML file that opens igv.js on your
data; `gb.View` writes one HTML file with genomeblocks' own interactive
viewer, which knows the tables. All three take the same tables and the same
region strings.
{: .fs-5 .fw-300 }

## Table of contents
{: .no_toc .text-delta }

1. TOC
{:toc}

---

## Which viewer
{: .sec-navy }

| | `gb.browser` | `gb.igv_html` | `gb.View` |
|---|---|---|---|
| Output | a matplotlib `Figure` (SVG, PDF, PNG) | one `.html` file, drawn by igv.js | one `.html` file, drawn by the genomeblocks viewer |
| Needs | matplotlib (pysam for BAM tracks) | a web browser (igv.js from a CDN, or embedded) | a web browser |
| Best for | figures for a paper | sharing with people who use IGV | browsing hubs: search a gene, see its anchor CREs, partners and contact profile per sample |
| Tracks | bigWig, BAM, `Loci`, `Pairs`, `Genes` | `Loci`, `Genes`, bigWig, `Architecture` loops | anchor profile, per-CRE values, bigWig, intervals, points, CREs, loops, genes |
| Data read | the region only | intervals and genes genome-wide; signal and loops around the listed regions | genome-wide, with fine signal bins around the listed regions |

### Regions

Every viewer takes a region as a string or a `Locus`:

```python
import genomeblocks as gb
cre = gb.Loci.make("peaks.bed", keep=True)

gb.Locus.parse("chr6:122,600,000-122,800,000")       # thousands separators
# -> Locus(chrom='chr6', start=122600000, end=122800000, strand='.')
gb.Locus.parse("chr8:127.7-128.1 Mb")                # kb / Mb units
# -> Locus(chrom='chr8', start=127700000, end=128100000, strand='.')
gb.Locus("chr6", 122_600_000, 122_800_000)           # built from its fields
# -> Locus(chrom='chr6', start=122600000, end=122800000, strand='.')
cre[0]                                               # a row of a Loci
# -> Locus[0](chr1:900-1100(+))
```

A `(chrom, start, end)` tuple is not a region: the viewers raise
`TypeError` and name `Locus(chrom, start, end)`. `igv_html` and `View` also
take two loci in one string (`"chr8:127.7-128.0 Mb chr1:1-2 Mb"`) and open
them side by side.

The examples below run on the small files of the test suite: `peaks.bed`
(seven intervals), `genes.gtf` (three genes), `loops.bedpe` (four loops),
`signal.bw` and `signal2.bw`, `genome.fa` and `reads.bam`.

---

## `gb.browser`: a matplotlib region view
{: .sec-navy }

One call draws one panel per track, all on one x range, and a coordinate
ruler under them. The kind of a track follows from its value:

```python
genes = gb.Genes.make("genes.gtf")
pairs = gb.Pairs.make("loops.bedpe")

fig, axes = gb.browser(
    "chr1:0-12 kb",
    tracks={
        "ATAC":           "signal.bw",                    # a bigWig path
        "ATAC + H3K27ac": ["signal.bw", "signal2.bw"],    # a list: averaged into one track
        "CREs":           cre,                            # a Loci
        "from a frame":   gb.Loci.from_frame(cre.to_pandas()),   # a frame becomes a Loci first
        "loops":          pairs,                          # a Pairs
        "genes":          genes,                          # gene models
    },
    bw_share=[["ATAC", "ATAC + H3K27ac"]],
    colors={"loops": "#DA0000", "ATAC": "#4c78a8"},
    genes_max_transcripts=1,
)
fig.savefig("region.svg")
list(axes)
# -> ['ATAC', 'ATAC + H3K27ac', 'CREs', 'from a frame', 'loops', 'genes', '_axis']
```

| Track value | Drawn as |
|---|---|
| a `.bw` / `.bigwig` path, a `PyBigToolsHandle` or an open pybigtools reader | the mean of each bin as a filled step |
| a list of bigWigs | one track: the bin means averaged over the list (replicates) |
| a `.bam` path | per-base depth, with IGV-style mismatch colouring (needs `reference=`) |
| a `Loci` | one rectangle per row in the region |
| a `Pairs` | half-circle arcs between anchor centres; line width follows the `score` column |
| a `Genes` | stacked gene models: body line, exon boxes, taller CDS boxes, name and strand arrow |

Anything else raises `TypeError`. A BED file is read with `Loci.make(path)`,
a frame with `Loci.from_frame(df)` and a BEDPE file with `Pairs.make(path)`
before it is drawn, so the same table can go to several viewers.

<figure class="gb-fig"><div class="gb-fig-body">
{% include diagrams/browser-tracks.svg %}
</div><figcaption>
<strong>Every track is its own axis on one x range.</strong> <code>browser()</code> picks the drawer from the value — a bigWig path or handle becomes base-exact bin means of the region only, a list of bigWigs is averaged per bin, a <code>.bam</code> path becomes per-base depth with coloured mismatches, a <code>Loci</code> becomes a row of rectangles, a <code>Pairs</code> becomes half-circle arcs between anchor centres, a <code>Genes</code> becomes stacked models — and stacks them above the sequence panel (with <code>reference=</code>; blank beyond 5 kb, as for this 12-kb region) and the shared ruler.
</figcaption></figure>

### What is drawn, as numbers

`browserview.browser_data` takes the same region, tracks and data keywords
and returns the values `browser` draws, one `DataFrame` per track, without
matplotlib. Use it to check a figure or to draw it another way.

```python
from genomeblocks.browserview import browser_data
d = browser_data("chr1:0-12 kb", {"ATAC": "signal.bw", "loops": pairs}, bw_n_bins=4)
d["ATAC"]
# ->    start    end     value
#    0      0   3000  5.809169
#    1   3000   6000  5.286539
#    2   6000   9000  6.089280
#    3   9000  12000  6.246034
d["loops"]
# ->    pair   mid_a    mid_b  score
#    0     0  1000.0   5000.0    5.0
#    1     1  2000.0  11000.0    3.0
```

### bigWig tracks

```python
fig, axes = gb.browser("chr1:0-12 kb", {"AR 0h": "signal.bw", "AR 4h": "signal2.bw", "ATAC": "signal.bw"},
                       bw_n_bins=1000,                   # bins per track across the region (default 1000)
                       bw_ymax={"ATAC": 15.0},           # a number for every bigWig track, or one per track
                       bw_share=[["AR 0h", "AR 4h"]])    # groups that share one y-scale
axes["AR 0h"].get_ylim() == axes["AR 4h"].get_ylim()
# -> True
```

Each bin is the mean over the bases of the bin that have data, read at full
resolution. Bin `b` of a window of `n` bases covers
`[floor(n·b/bw_n_bins), floor(n·(b+1)/bw_n_bins))` from the region start,
so the bins tile the region whatever its length. An explicit `bw_ymax` wins
over `bw_share`; otherwise each track is scaled to `1.05 ×` its own largest
bin. A path is opened and closed for the call; a handle passed in stays open,
which saves reopening a file across many figures (see
[Signal]({{ '/guide/signal/' | relative_url }})).

### BAM tracks and the reference sequence

A BAM track needs a coordinate-sorted `.bam` with its `.bai` alongside,
pysam (`pip install "genomeblocks[bam]"`), and the reference passed as
`reference=`: a FASTA path, a `{chrom: str}` dict or a FASTA source.

```python
fig, axes = gb.browser(
    "chr1:950-1150",
    tracks={"WGS": "reads.bam", "CREs": cre},
    reference="genome.fa",
    bam_min_baseq=15,          # IGV's default
    bam_allele_freq=0.2,       # colour a position once 20 % of its reads differ from the reference
    bam_ymax=None,             # a number or one per track; bam_share=[[...]] groups scales as for bigWigs
    show_sequence=True,        # a reference-sequence panel above the ruler (letters up to 200 bp, a strip up to 5 kb)
)
list(axes)
# -> ['WGS', 'CREs', '_sequence', '_axis']
```

Total depth is a grey step; at positions above `bam_allele_freq` the
mismatching bases are stacked bars in IGV's base colours. A BAM track
without `reference=` raises `ValueError` before anything is read.
`bam.coverage(bam, region)` gives the same per-base depth as an array:

```python
from genomeblocks import bam
bam.coverage("reads.bam", "chr1:1,000-1,012").tolist()
# -> [1, 1, 1, 2, 2, 2, 3, 3, 3, 4, 4, 4]
```

### Genes

`genes_max_transcripts=1` keeps one transcript per gene: the canonical one
when `Genes.select_isoforms` has chosen it, else the longest. `None` (the
default) stacks every transcript. Transcripts are packed greedily into
lanes; exons are thin boxes, CDS taller boxes, and each gene gets a label
with a strand arrow.

### Layout and styling

| Argument | Meaning |
|---|---|
| `figsize=(w, h)` | `h=None` (default) derives the height from the panel heights |
| `track_heights={label: inches}` | defaults: bigWig 0.5, BAM 0.6, intervals 0.2, loops 1.5, genes 1.5, sequence 0.2 (`'_sequence'`) |
| `colors={label: "#hex"}`, `base_colors={base: "#hex"}` | per-track colour; base colours of BAM mismatches and the sequence |
| `ax=[...]` | draw into your own axes: one per track, then the sequence panel when drawn, then the ruler |
| `label_fontsize`, `hspace`, `dpi` | text size and spacing |

`browser` returns `(fig, axes_by_name)`. `axes_by_name['_axis']` is the
ruler and `'_sequence'` the reference panel, so you can add annotations to
any panel before saving. The output is vector only: coverage is
`fill_between`, intervals are collections of rectangles and arcs a
`LineCollection`, so files stay small and open in Inkscape or Illustrator.

A region whose end is not after its start, and a chromosome named in
another style than a file's (`1` against `chr1`), raise `ValueError`:

```python
gb.browser("chr1:100-50", {"CREs": cre})
# -> ValueError: region chr1:100-50 has end < start
gb.browser("1:0-12 kb", {"ATAC": "signal.bw"})
# -> ValueError: chromosome names in another naming style: Ensembl style (1) against UCSC style (chr1); rename them first with Loci.rename_chroms({'1': 'chr1'})
```

---

## `gb.igv_html`: one HTML file that opens IGV
{: .sec-navy }

```python
import numpy as np
A = gb.Architecture.make(cre, pairs, r=100, verbose=False)
A.ep["w"] = np.array([5.0, 3.0, 2.0, 1.0])       # raw contacts per edge; A.add_mcool(...) reads them from a cooler

sizes = gb.igv_html(
    "share.html",
    regions=["chr1:0-12 kb",                       # one-click buttons: region strings or Locus objects
             "chr1:0-5 kb chr2:0-6 kb",            # two loci in one string: a split view (a trans loop)
             gb.Locus("chr1", 0, 5000)],
    loci={"CREs": cre},                            # {track: Loci}, embedded genome-wide
    genes=genes,                                   # one BED12 model per gene, genome-wide
    signal={"ATAC": "signal2.bw"},                 # {track: bigWig}, around the regions only
    architecture=A,                                # loops touching the regions; arc height = ep["w"]
    notes={"chr1:0-12 kb": "GENE_A and GENE_B"},   # one line on a button
    title="demo",
)
sizes
# -> {'ATAC': 2397, 'CREs': 197, 'loops (w)': 141, 'genes': 185, 'total': 7400}
```

Every track is embedded in the page as a gzipped data URI and igv.js draws
it, so the reader needs nothing but a web browser. Size is the only limit:
`loci` and `genes` are embedded genome-wide, `signal` and the loops only for
the listed regions ± `flank` (default 250 kb), at `bin_size` bp (default 50).
The returned dict is the size of each track in characters, and `'total'`
the size of the page.

Arc heights default to the raw-contact column `w`. After
`A.normalize()` the observed / expected column is `n`; pass `score="n"` to
draw it. Regions are written 1-based for igv.js (`chr1:0-5 kb` becomes
`chr1:1-5000`). The first region is the opening view; readers can still
type any locus or gene name.

| Argument | Meaning |
|---|---|
| `chrom_sizes` | `{chrom: length}`; by default the extent of the embedded tables and of the regions plus `flank`, replaced by the sizes in the bigWig headers |
| `genome_id` | e.g. `'hg38'`: igv.js's hosted genome (sequence, ideogram, gene search) instead of embedded sizes; needs internet |
| `igv_js` | `'cdn'` (default: jsDelivr, the page stays small), a path to a local `igv.min.js` to embed (about 1.5 MB, works offline), or any URL |
| `standalone` | `False` writes the page content without `<html>` / `<head>` for a host page that adds its own |
| `subtitle` | one line under the title |

{: .note }
> `igv_html` is the export for BAM or VCF review, very large remote files,
> and readers who already know IGV. For the tables themselves (hubs,
> anchors, partners, contact profiles per sample) `gb.View` does more,
> because it knows what a CRE and an edge are.

---

## `gb.View`: the one-file interactive view
{: .sec-navy }

`View` writes one HTML file: the columns genomeblocks keeps in memory
(gzipped typed arrays) and a small canvas viewer. No install, no server,
and it works offline. Because the viewer knows the tables, a gene search
lights up its anchor CREs (TSS ± `anchor_r`), draws the anchor's contact
profile per sample, lists the partners with their edge score, and opens a
trans partner side by side.

Build it like a figure: one track per method call, drawn in call order.
Every method returns the view, so the calls chain.

```python
A.annotate(genes, verbose=False).strength(verbose=False)       # vp.annot, vp.gene, vp.strength from ep.w
strength = A.vp["strength"]

v = (gb.View(A, genes=genes,
             samples={"LNCaP": "#46a8e4", "VCaP": "#ffa600"},   # sample -> colour (a list gets automatic colours)
             title="Example hubs", subtitle="two lines",
             anchor_r=5000, gene_half=500_000)
     .anchor_profile("contacts of the anchor")                   # per sample, edge weight from the anchor to each partner
     .cre_values("node strength", {"LNCaP": strength,            # one number per CRE row
                                   "VCaP": strength / 2})
     .signal("ATAC", {"LNCaP": "signal.bw", "VCaP": "signal2.bw"},
             bin_size=50, flank=2000, genome_bin=20_000)        # fine bins around the regions, coarse bins genome-wide
     .intervals("peaks", {"LNCaP": cre, "VCaP": cre[:4]})        # a Loci per sample ...
     .intervals("promoters", A.vp["annot"] == "Promoter-TSS", color="#2a9d8f")   # ... or a mask over the CRE rows
     .cres()                                                     # the CRE rows; anchor and partners highlighted
     .loops()                                                    # edges as arcs, score ep["w"]
     .genes()
     .region("GENE_A", gene="GENE_A", note="the anchor")         # a button; gene= anchors that gene
     .region("a trans partner", "chr1:0-5 kb chr2:0-6 kb")       # two loci: a split view
     .mark("E1", "chr1", 1000)                                   # a labelled position
     .hubs(strength, n=3, label="strength"))                     # the 'Top hubs' list

parts = v.save("hubs.html")                                      # sizes per part
# -> UserWarning: signal 'ATAC': 1 of 2 view chromosomes are not in the bigWig signal.bw; skipped
parts["total"]
# -> 52311
```

`signal.bw` holds no chr2, so the view warns once and leaves that
chromosome out of the LNCaP signal. bigWigs are read when the page is
written, not when `signal` is called. In a notebook, displaying `v` shows
the page in an iframe.

| Method | Track |
|---|---|
| `anchor_profile(name, smooth=1.5)` | per sample, the sum of edge weight from the selected gene or CRE to every partner |
| `cre_values(name, values, smooth=1.0)` | one number per CRE row, drawn as a profile; `{sample: array}` overlays |
| `signal(name, bigwigs, bin_size=50, flank=250_000, genome_bin=20_000)` | bigWig (path or handle, or `{sample: ...}`): mean bins around the listed regions, maximum bins genome-wide |
| `intervals(name, sets, color=None)` | rows of intervals: a `Loci`, a boolean mask over the CRE rows, or `{sample or label: ...}` |
| `points(name, tables, chrom="chromosome", start="start", end="end", value="log2", segments=None, ylim=None)` | values along the genome from a frame or a TSV path (CNVkit `.cnr` columns by default), with optional labelled segments |
| `cres(name="CREs")` | the CRE rows |
| `loops(score="w", name="loops")` | edges as arcs, trans edges as labelled stubs; `score` is an edge column or `{sample: column}` |
| `genes(name="genes")` | one transcript per gene: the canonical one when selected, else the longest |

Navigation: `region(label, locus=None, gene=None, note="", anchor=None)`
adds a button (with `gene=` and no `locus`, the view is the gene's TSS ±
`gene_half`); `mark(label, chrom, pos)` adds a labelled position;
`hubs(values, n=12, label=None)` fills the "Top hubs" list with the `n` CRE
rows of largest value. When `hubs` is not called and `vp` has `strength`,
strength is used.

`View(cre=...)` works without an `Architecture` for signal, intervals,
points, CREs and genes; `anchor_profile` and `loops` raise `ValueError`
without one. A view with no tracks gets a default figure when it is saved:
anchor profile, node strength, CREs, loops, genes.
`genomeblocks.view.view_html(path, architecture=, genes=, signal=, regions=)`
is that default figure in one call.

Values are checked when a track is added: `cre_values` and `hubs` need one
value per CRE row, and `intervals` takes a `Loci` or a boolean mask only.

```python
v.cre_values("too short", np.ones(3))
# -> ValueError: cre_values 'too short': 3 values for 7 CRE rows
v.intervals("a frame", cre.to_pandas())
# -> TypeError: intervals 'a frame': a set is a Loci or a boolean mask over the CRE rows, not DataFrame; build one with Loci.make(path) or Loci.from_frame(df)
```

{: .tip }
> A chromosome's length comes from `chrom_sizes=` (a dict, a `.chrom.sizes`
> path or a `Genome`), else from the CRE table's `Genome` when it has sizes
> (`Genome.from_sizes`, `Loci.tile_genome`), else from the furthest CRE or
> gene plus 250 kb.

---

## Real example

The Nanog locus (mm10) rendered with `gb.browser`: HiChIP loops, ATAC signal,
ATAC peaks, and GENCODE protein-coding genes:

![Nanog-locus browser render]({{ '/assets/images/browser_Nanog.png' | relative_url }})

A complete real-data example (AR & FOXA1 in LNCaP) lives in
[`examples/ar_foxa1_lncap/`](https://github.com/birkiy/genomeblocks/tree/main/examples/ar_foxa1_lncap)
and is walked through step by step in the [AR & FOXA1 example]({{ '/walkthrough/browser/' | relative_url }}).

---

## Tips
{: .sec-navy }

- For wide regions, lower `bw_n_bins` to 120–240 to keep the SVG small
  without losing the profile shape.
- `gb.browser` reads only the region, so it is cheap on genome-wide bigWigs;
  `igv_html` and `View` embed data, so list only the regions you need and
  keep `flank` modest.
- Use the same `samples` dict across several `View`s so colours stay
  consistent between figures.

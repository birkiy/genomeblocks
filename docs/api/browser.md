---
title: browser
parent: API Reference
layout: default
nav_order: 6
---

# `genomeblocks.browserview`, `genomeblocks.igv`, `genomeblocks.view`
{: .no_toc }

Three ways to look at a region. `browser()` draws it with matplotlib and
`browser_data()` returns the numbers it draws; `igv_html()` writes a one-file
igv.js page; `View` builds a one-file interactive viewer of genomeblocks
tables, and `view_html()` is its one-call form. See the
[Browser guide]({{ '/guide/browser/' | relative_url }}) for the workflow.
{: .fs-5 .fw-300 }

```python
import genomeblocks as gb
gb.browser                                         # genomeblocks.browserview.browser
from genomeblocks.browserview import browser_data  # its numeric twin
gb.igv_html                                        # genomeblocks.igv.igv_html
gb.View                                            # genomeblocks.view.View
from genomeblocks.view import view_html             # View with the default figure, in one call
```

The examples on this page use the small files of the test suite: `peaks.bed`
(seven intervals on chr1 and chr2), `genes.gtf` (three genes), `loops.bedpe`
(four loops), `signal.bw` and `signal2.bw` (two bigWigs), `genome.fa` (chr1,
20 kb; chr2, 8 kb) and `reads.bam` (14 reads around chr1:1,000).

## Table of contents
{: .no_toc .text-delta }

1. TOC
{:toc}

---

## `browser(region, tracks, ...)`
{: #browser .sec-purple }

```python
gb.browser(region, tracks: dict, *,
           ax=None,                                   # one Axes per panel; None builds a figure
           figsize=(10, None),                        # height None: from the track heights
           dpi: int = 100,
           track_heights: dict | None = None,         # height per label ('_sequence' for the sequence track)
           colors: dict | None = None,                # colour per label
           base_colors: dict | None = None,           # base colours of BAM mismatches and the sequence track
           bw_n_bins: int = 1000,                     # bins per bigWig track
           bw_ymax: float | dict | None = None,       # bigWig y maximum: one for all, or per label
           bw_share: list[list[str]] | None = None,   # groups of bigWig tracks that share one y maximum
           reference=None,                            # FASTA path, {chrom: str} dict or FASTA source
           show_sequence: bool = True,                # with reference: a sequence track above the ruler
           bam_min_baseq: int = 15,
           bam_allele_freq: float = 0.2,
           bam_ymax: float | dict | None = None,
           bam_share: list[list[str]] | None = None,
           label_fontsize: int = 8,
           hspace: float = 0.15,
           genes_max_transcripts: int | None = None)  # transcripts per gene (1: canonical, else longest)
    -> tuple[matplotlib.figure.Figure, dict[str, matplotlib.axes.Axes]]
```

Draws one panel per track, all on one x range, then a reference-sequence
panel when `reference` is given and `show_sequence` is true, then a
coordinate ruler. It returns `(fig, axes_by_name)`: the figure drawn on and
`{label: Axes}` in `tracks` order, plus `'_sequence'` when that panel is
drawn and `'_axis'` for the ruler. Every element is a vector patch or line,
so an SVG or PDF export stays clean. Only the region is read from each file.

### Arguments

| Argument | Type, default | Meaning |
|---|---|---|
| `region` | region string or `Locus` | `'chr6:122,600,000-122,800,000'`, `'chr8:127.7-128.1 Mb'`, `'chr1:0-12 kb'`, or a `Locus` (a row `L[i]` included). |
| `tracks` | `dict[str, source]` | Ordered `{label: source}`; the kinds are in the next table. |
| `ax` | sequence of `Axes` or `None`, `None` | One axes per panel: the tracks in order, the sequence panel when drawn, the ruler. `None` creates a pyplot figure with a shared x axis. |
| `figsize`, `dpi`, `hspace` | `(10, None)`, `100`, `0.15` | New figure only. A height of `None` is `max(2, sum of the panel heights + 0.4)` inches. |
| `track_heights` | `dict` or `None` | Height ratio per label. Defaults: intervals 0.2, bigWig 0.5, BAM 0.6, loops 1.5, genes 1.5, sequence 0.2, ruler 0.25. |
| `colors` | `dict` or `None` | Colour per label. Defaults: intervals `#444444`, bigWig `#4c78a8`, BAM `#a6a6a6`, loops `#888888`, genes `#000000`. |
| `base_colors` | `dict` or `None` | IGV's base colours by default: A `#009600`, C `#0000ff`, G `#d17105`, T `#ff0000`, N `#b0b0b0`. |
| `bw_n_bins` | `int`, `1000` | Bins per bigWig track. |
| `bw_ymax` | `float`, `dict` or `None` | y maximum of every bigWig track, or per label. By default a track's maximum is `1.05 ×` its largest bin (1 when flat). |
| `bw_share` | list of label lists or `None` | Each group takes `1.05 ×` the group's largest bin. An explicit `bw_ymax` wins. |
| `reference` | FASTA path, `{chrom: str}`, FASTA source or `None` | Required by BAM tracks (mismatch colouring) and draws the sequence panel. A source passed in is left open; a file opened from a path is closed. |
| `show_sequence` | `bool`, `True` | With `reference`: letters up to 200 bp, a colour strip up to 5 kb, blank beyond. |
| `bam_min_baseq`, `bam_allele_freq` | `15`, `0.2` | Base-quality floor, and the non-reference fraction from which a position's mismatching bases are drawn (IGV's defaults). |
| `bam_ymax`, `bam_share` | as for bigWig | Depth scale of BAM tracks. |
| `label_fontsize` | `int`, `8` | Track labels and the ruler label. |
| `genes_max_transcripts` | `int` or `None`, `None` | Transcripts drawn per gene: the canonical one first (after `Genes.select_isoforms`), then by length. `None` draws all. |

### Track kinds

| Source | Drawn as |
|---|---|
| bigWig path (`.bw` / `.bigwig`), a `PyBigToolsHandle` or an open pybigtools reader; or a list of them | The mean of each bin (`stats_array(stat="mean")`, base-exact) as a filled step. A list is averaged bin by bin: one track per replicate group. |
| `.bam` path (coordinate-sorted, `.bai` alongside) | Per-base depth as a grey step. At positions whose non-reference fraction reaches `bam_allele_freq`, the mismatching bases are stacked bars in the base colours. Unmapped, secondary, QC-fail and duplicate reads are left out, as IGV does. Needs `reference` and pysam. |
| `Loci` | One rectangle per row that overlaps the region, clipped to it. |
| `Pairs` | Half-circle arcs between the anchor centres of the loops with both anchors on the region's chromosome and the arc in view. An arc is never higher than half the span: a longer loop runs flat at that height. Line width is `0.5 + 1.5 · score / max(score)` from the `score` column (NaN as 0; all equal without the column). |
| `Genes` | The genes whose body overlaps the region, stacked greedily into lanes: per transcript a body line, exon boxes and taller CDS boxes, and per gene a label with its strand arrow. |

Any other source raises `TypeError`: read a BED file with `Loci.make(path)`,
a frame with `Loci.from_frame(df)` and a BEDPE file with `Pairs.make(path)`.

```python
cre   = gb.Loci.make("peaks.bed", keep=True)
genes = gb.Genes.make("genes.gtf")
pairs = gb.Pairs.make("loops.bedpe")

fig, axes = gb.browser("chr1:0-12 kb", {
    "ATAC": "signal.bw",
    "H3K27ac (2 reps)": ["signal.bw", "signal2.bw"],
    "CREs": cre,
    "loops": pairs,
    "genes": genes,
}, bw_share=[["ATAC", "H3K27ac (2 reps)"]])
list(axes)
# -> ['ATAC', 'H3K27ac (2 reps)', 'CREs', 'loops', 'genes', '_axis']
axes["ATAC"].get_ylim() == axes["H3K27ac (2 reps)"].get_ylim()      # one shared scale
# -> True

fig, axes = gb.browser(gb.Locus("chr1", 0, 12_000), {"genes": genes, "ATAC": "signal.bw"},
                       genes_max_transcripts=1, bw_ymax=5, colors={"ATAC": "#d1495b"},
                       track_heights={"genes": 1.0})
tuple(map(float, axes["ATAC"].get_ylim()))
# -> (0.0, 5.0)
fig, axes = gb.browser("chr1:950-1150", {"reads": "reads.bam", "CREs": cre}, reference="genome.fa")
list(axes)
# -> ['reads', 'CREs', '_sequence', '_axis']
```

Drawing into axes you made yourself takes one `Axes` per panel:

```python
import matplotlib.pyplot as plt
fig, ax = plt.subplots(3, 1, sharex=True, figsize=(8, 2.5))
fig, axes = gb.browser("chr1:0-12 kb", {"ATAC": "signal.bw", "CREs": cre}, ax=ax)
axes["_axis"] is ax[2]
# -> True
```

### Errors

| Raised | When |
|---|---|
| `TypeError` | `region` is neither a string nor a `Locus` (a `(chrom, start, end)` tuple included); a track source is none of the kinds above. |
| `ValueError` | The region does not parse or has `end <= start`; a BAM track is given without `reference`; `ax` does not hold one `Axes` per panel; the region and a file (bigWig, BAM, FASTA) use different chromosome naming styles (`chr1` against `1`). |
| `UserWarning` | A file lacks the region's chromosome: the track is drawn empty. |

```python
gb.browser("chr1:100-50", {"CREs": cre})
# -> ValueError: region chr1:100-50 has end < start
gb.browser(("chr1", 0, 12_000), {"CREs": cre})
# -> TypeError: a region is a string ('chr1:1,000-2,000', 'chr8:127.7-128.1 Mb') or a Locus, not tuple; build Locus(chrom, start, end)
gb.browser("chr1:0-12 kb", {"peaks": "peaks.bed"})
# -> TypeError: track 'peaks': a track is a bigWig (.bw / .bigwig path, handle, or a list of them), a .bam path, a Loci, a Pairs or a Genes, not the path 'peaks.bed'; read intervals with Loci.make(path) (a frame with Loci.from_frame) and loops with Pairs.make(path)
gb.browser("chr1:950-1150", {"reads": "reads.bam"})
# -> ValueError: BAM tracks need a reference for mismatch colouring: pass reference= (a FASTA path, a {chrom: str} dict or a FASTA source)
```

---

## `browser_data(region, tracks, ...)`
{: #browser_data .sec-purple }

```python
from genomeblocks.browserview import browser_data
browser_data(region, tracks: dict, *, bw_n_bins: int = 1000, reference=None, show_sequence: bool = True,
             bam_min_baseq: int = 15, bam_allele_freq: float = 0.2,
             genes_max_transcripts: int | None = None) -> dict[str, pandas.DataFrame]
```

The numbers `browser` draws, without matplotlib. It takes the same
`region`, `tracks` and data keywords, and `browser(region, tracks, **kw)`
draws exactly `browser_data(region, tracks, **kw)`. It returns a new dict
`{label: DataFrame}` in `tracks` order, plus `'_sequence'` when `reference`
is given and `show_sequence` is true. Coordinates are 0-based genome
positions. It raises what `browser` raises, except the errors about `ax`; a
file that lacks the region's chromosome gives a `UserWarning` and an empty
frame with the track's columns.

| Track | One row per | Columns |
|---|---|---|
| bigWig (or a list) | bin | `start`, `end` (int64, the integer-edged bins), `value` (float64, the mean per bin, averaged over a list) |
| BAM | base of the region | `pos`, `A`, `C`, `G`, `T` (int64 counts), `depth`, `ref` (the reference base, `N` past the record), `mismatch` (`bool`: the base is drawn as coloured bars) |
| `Loci` | row overlapping the region | `row` (the row number), `start`, `end` (clipped to the region) |
| `Pairs` | arc drawn | `pair` (the row of the `Pairs`), `mid_a`, `mid_b` (float64, left and right anchor centre), `score` (float64, NaN as 0; 1 without a `score` column) |
| `Genes` | part drawn | `gene` (row of `G.genes`), `transcript` (row of `G.transcripts`), `lane` (0 at the top), `part` (`body`, `exon` or `cds`), `start`, `end` |
| `'_sequence'` | base of the region | `pos`, `base` |

```python
d = browser_data("chr1:0-12 kb", {"ATAC": "signal.bw", "CREs": cre, "loops": pairs, "genes": genes},
                 bw_n_bins=4)
d["ATAC"]
# ->    start    end     value
#    0      0   3000  5.809169
#    1   3000   6000  5.286539
#    2   6000   9000  6.089280
#    3   9000  12000  6.246034
d["CREs"]
# ->    row  start    end
#    0    0    900   1100
#    1    1   1900   2100
#    2    2   4900   5100
#    3    3   9950  10050
#    4    4  10900  11100
d["loops"]                     # the trans loop and the chr2 loop are not in view
# ->    pair   mid_a    mid_b  score
#    0     0  1000.0   5000.0    5.0
#    1     1  2000.0  11000.0    3.0
d["genes"]
# ->     gene  transcript  lane  part  start    end
#    0      0           0     0  body   1000   5000
#    1      0           0     0  exon   1000   1200
#    2      0           0     0  exon   2000   2500
#    3      0           0     0  exon   4000   5000
#    4      0           0     0   cds   1100   1200
#    5      0           0     0   cds   2000   2500
#    6      0           0     0   cds   4000   4300
#    7      0           1     1  body   2000   5000
#    8      0           1     1  exon   2000   5000
#    9      1           2     0  body  10000  11000
#    10     1           2     0  exon  10000  10400
#    11     1           2     0  exon  10600  11000
b = browser_data("chr1:1040-1060", {"reads": "reads.bam"}, reference="genome.fa")
b["reads"][b["reads"]["mismatch"]]          # 4 of 14 reads carry an A where the reference has C
# ->      pos  A   C  G  T  depth ref  mismatch
#    10  1050  4  10  0  0     14   C      True
```

---

## `igv_html(path, *, regions, ...)`
{: #igv_html .sec-purple }

```python
gb.igv_html(path, *,
            regions,                                  # region strings or Locus objects, one button each
            loci: dict | None = None,                 # {track name: Loci}, embedded genome-wide
            genes=None,                               # a Genes: one BED12 line per gene, genome-wide
            signal: dict | None = None,               # {track name: bigWig path, handle or pybigtools reader}
            architecture=None,                        # an Architecture: edges near the regions, as arcs
            score: str = "w",                         # edge column drawn as arc height
            chrom_sizes: dict | None = None,
            genome_id: str | None = None,             # e.g. 'hg38': igv.js's hosted genome (needs internet)
            flank: int = 250_000,                     # signal and loops are embedded for each region ± flank
            bin_size: int = 50,                       # signal bin (bp)
            title: str = "Genome browser",
            subtitle: str | None = None,
            notes: dict | None = None,                # {str(region): one-line note} on the region's button
            igv_js: str = "cdn",                      # 'cdn', a path to a local igv.min.js (embedded), or a URL
            standalone: bool = True) -> dict          # False: page content only, for a host page
```

Writes one self-contained HTML file to `path` (overwritten): every track is
a gzipped data URI and igv.js draws it, so the reader needs only a web
browser. It returns a new dict with the length in characters of each
track's data URI and `'total'`, the length of the page.

| Argument | Meaning |
|---|---|
| `regions` | One button each, in order; the page opens on the first. A string holding two regions (`'chr1:0-5 kb chr2:0-6 kb'`) opens them side by side, which is how a trans loop is shown. |
| `loci` | Interval tracks, written as BED (name = uid, strand) for the whole genome. |
| `genes` | One BED12 line per gene (`Genes.to_bed12`, the canonical or else the longest transcript), searchable by name. |
| `signal` | The mean per `bin_size` bin over each region ± `flank`, clipped to the chromosome, as bedGraph (bins of 0 left out). |
| `architecture`, `score` | The edges with at least one end in a region ± `flank`, as an igv.js `interact` track named `loops (<score>)`. `score` defaults to the raw-contact column `w`; pass `"n"` after `Architecture.normalize`. |
| `chrom_sizes` | Chromosome lengths. By default, the extent of the interval tables and of the regions plus `flank`, replaced by the sizes the bigWig headers declare. Unused with `genome_id`. |
| `igv_js` | `'cdn'` loads igv.js 3.8.9 from jsDelivr (the page stays small); an existing file path is embedded (about 1.5 MB, fully offline); anything else is used as the script URL. |

Tracks come in the order signal, loci, loops, genes. Regions are written
1-based for igv.js (`chr1:0-12 kb` becomes `chr1:1-12000`); the embedded BED
tracks keep 0-based starts. Errors: `TypeError` for a `loci` value that is
not a `Loci`, a `genes` that is not a `Genes`, an `architecture` that is not
an `Architecture`, or a tuple region; `KeyError` when `score` is not an edge
column; `ValueError` for a region that does not parse and for a bigWig whose
chromosome names are in another naming style. A bigWig that lacks some
region chromosomes gives one `UserWarning` per track.

```python
import numpy as np
A = gb.Architecture.make(cre, pairs, r=100, verbose=False)
A.ep["w"] = np.array([5.0, 3.0, 2.0, 1.0])          # or A.add_mcool(...): raw contacts per edge
sizes = gb.igv_html("share.html",
                    regions=["chr1:0-12 kb", gb.Locus("chr1", 0, 5000), "chr1:0-5 kb chr2:0-6 kb"],
                    loci={"CREs": cre}, genes=genes, signal={"ATAC": "signal2.bw"}, architecture=A,
                    title="Example", notes={"chr1:0-12 kb": "GENE_A and GENE_B"})
sizes
# -> {'ATAC': 2397, 'CREs': 197, 'loops (w)': 141, 'genes': 185, 'total': 7409}
gb.igv_html("share.html", regions=["chr1:0-12 kb"], architecture=A, score="n")
# -> KeyError: "score 'n' is not an edge column of the architecture; its edge columns: w, d"
```

---

## `View`
{: #view .sec-purple }

```python
gb.View(architecture=None, *,
        cre=None,                   # a Loci, when there is no Architecture
        genes=None,                 # a Genes
        samples=None,               # ['LNCaP', ...] or {'LNCaP': '#46a8e4', ...}
        title="genomeblocks view", subtitle="",
        anchor_r=5000,              # TSS ± anchor_r picks a gene's anchor CREs
        anchor_mode="center",
        gene_half=500_000,          # half-width of the window a gene button opens
        chrom_sizes=None)           # dict, .chrom.sizes path or Genome
```

An interactive viewer of genomeblocks tables, saved as one HTML file that
needs no install and no server and works offline. The page holds the
columns genomeblocks keeps in memory (gzipped typed arrays) and a small
canvas viewer that draws them. Because the viewer knows the tables, a gene
search lights up the gene's anchor CREs, draws the anchor's contact
profile per sample, lists the partners with their edge score and opens a
trans partner side by side.

The CRE rows are `architecture.loci`, or `cre` when there is no
`Architecture`; they must be genome-sorted. A chromosome's extent is
`chrom_sizes[c]`, else the size the CRE table's `Genome` holds, else the
last CRE or gene end plus 250 kb. The constructor stores the tables
without copying them and raises `ValueError` when both `architecture` and
`cre` are `None` or when the CRE rows are not sorted (`L.sort()` first), and
`TypeError` when `architecture`, `cre` or `genes` is not an `Architecture`,
a `Loci` or a `Genes`. `samples` is `{name: colour}`, or names coloured from
a six-colour cycle; a track that names an unknown sample adds it.

Build it like a figure: each track method appends one track (drawn in call
order) and returns the `View`, so calls chain. Nothing is encoded until
`to_html`, `save` or the notebook display; bigWigs are read then.

| Method | Track | Raises |
|---|---|---|
| `anchor_profile(name="contacts of the anchor (O/E)", smooth=1.5, height=None)` | Per sample, the edge weight from the selected gene or CRE to every partner, computed in the page. | `ValueError` without an `Architecture`. |
| `cre_values(name, values, smooth=1.0, height=None)` | One number per CRE row as a profile; `{sample: array}` overlays. Values are captured read-only at the call. | `ValueError` when an array's length is not the number of CRE rows. |
| `signal(name, bigwigs, *, bin_size=50, flank=250_000, genome_bin=20_000, height=None)` | bigWig signal: mean bins of `bin_size` around each `region` ± `flank`, and maximum bins of `genome_bin` genome-wide. `bigwigs` is a path, a `PyBigToolsHandle` or an open pybigtools reader, or `{sample: ...}`. | At encode time, `ValueError` for another chromosome naming style; a `UserWarning` per bigWig that lacks view chromosomes. |
| `intervals(name, sets, color=None, height=None)` | Rows of intervals: a `Loci`, a boolean mask over the CRE rows, or `{sample or label: ...}`. With `color`, an unknown key is a row label rather than a new sample. | `TypeError` for any other value. |
| `points(name, tables, *, chrom="chromosome", start="start", end="end", value="log2", segments=None, seg_cols=("chrom", "start", "end", "label"), ylim=None, height=None)` | Values along the genome (CNVkit `.cnr` columns by default) from a frame or a TSV path, or `{sample: ...}`; `segments` adds labelled bars. Columns are read at the call. | `KeyError` for a missing column. |
| `cres(name="CREs", height=None)` | The CRE rows, promoters darker; the anchor and its partners highlighted. | |
| `loops(score="w", name="loops", height=None)` | Edges as arcs, trans edges as labelled stubs. `score` is an edge column or `{sample: column}`; the default is the raw-contact column `w`, `"n"` after `Architecture.normalize`. The last call sets the score of every loops track. | `ValueError` without an `Architecture`; `KeyError` for a missing column. |
| `genes(name="genes", height=None)` | One transcript per gene, `Genes.representative()` (the canonical one when selected, else the longest), with its exons. | `ValueError` when the view has no `genes`. |

Navigation and output:

| Method | What it does |
|---|---|
| `region(label, locus=None, *, gene=None, note="", anchor=None)` | Adds a one-click button. `locus` is a region string holding one locus or two (`'chr8:127.7-128.0 Mb chr1:1-2 Mb'`, a split view), a `Locus`, or a list of two; a tuple raises `TypeError`. `gene` anchors that gene and, without `locus`, opens the gene's TSS ± `gene_half`; an unknown gene raises `KeyError`. `anchor` is a CRE row. Regions also set the fine bins of every `signal` track. A locus that does not parse raises `ValueError` at encode time. |
| `mark(label, chrom, pos)` | Adds a labelled position marker. |
| `hubs(values, n=12, label=None)` | Replaces the "Top hubs" list with the `n` CRE rows of largest `values` (NaN last). `ValueError` when the length of `values` is not the number of CRE rows. |
| `to_html(standalone=True)` | Returns `(page, parts)`: the HTML text and the encoded size of each part in characters, with `'total'`. `standalone=False` gives a fragment without `<html>` and `<head>`. |
| `save(path, standalone=True)` | Writes the page and returns `parts`. |
| notebook display | `_repr_html_` shows the page in an iframe. |

A view with no track gets a default figure when it is encoded: the anchor
profile, node strength (when `vp` has `strength`), CREs, loops and genes.
When `hubs` was never called and `vp` has `strength`, the hub list ranks by
strength. More than 256 chromosomes in the view raise `ValueError`.

```python
A.normalize(verbose=False).annotate(genes, verbose=False).strength(verbose=False)   # adds ep.n, vp.strength
v = (gb.View(A, genes=genes, samples={"LNCaP": "#46a8e4"}, title="Example hubs")
       .anchor_profile("contacts of the anchor")
       .cre_values("node strength", {"LNCaP": A.vp["strength"]})
       .signal("ATAC", {"LNCaP": "signal2.bw"}, bin_size=50, flank=2000)
       .intervals("peaks", {"LNCaP": cre})
       .intervals("strong", cre["score"] > 30, color="#d1495b")      # a mask over the CRE rows
       .cres().loops().genes()
       .region("GENE_B", gene="GENE_B", note="the lncRNA")
       .region("split", "chr1:0-5 kb chr2:0-6 kb")
       .mark("E1", "chr1", 1000)
       .hubs(A.vp["strength"], n=3, label="strength"))
v.save("view.html")
# -> {'CREs': 224, 'edges': 132, 'genes': 366, 'track: node strength': 52, 'track: ATAC': 1784, 'track: peaks': 144,
#     'track: strong': 120, 'viewer (js + css)': 43118, 'total': 49933}

gb.View(cre=cre).loops()
# -> ValueError: loops needs an Architecture; this view was built from cre= only
v.cre_values("short", np.ones(3))
# -> ValueError: cre_values 'short': 3 values for 7 CRE rows
```

### `view_html`
{: #view_html }

```python
from genomeblocks.view import view_html
view_html(path, *, architecture=None, cre=None, genes=None, signal=None, regions=(), notes=None,
          title="genomeblocks view", subtitle="", standalone=True, **kw) -> dict
```

Builds a `View` with the default figure and saves it to `path`. In order,
it adds one button per region (`region(str(r), str(r), note=notes.get(str(r), ""))`),
the anchor profile and node strength (with an `Architecture`), one `signal`
track per `{name: bigWig}` item, the CREs, the loops (score `w`, with an
`Architecture`) and the genes (with `genes`). `**kw` goes to `View`
(`samples`, `anchor_r`, `anchor_mode`, `gene_half`, `chrom_sizes`). It
returns the `parts` dict of `View.save` and raises what `View` raises. A
region is passed as text, so give region strings: a tuple becomes text that
does not parse and raises `ValueError` when the page is written.

```python
view_html("view2.html", architecture=A, genes=genes, signal={"ATAC": "signal2.bw"},
          regions=["chr1:0-12 kb"], title="one call")
# -> {'CREs': 224, 'edges': 132, 'genes': 366, 'track: node strength': 52, 'track: ATAC': 1260,
#     'viewer (js + css)': 43118, 'total': 48812}
```

{: .note }
> For BAM or VCF review and for very large remote files use `igv_html`;
> `View` embeds genomeblocks tables and bigWig bins only. The BAM reading
> helpers behind the browser (`bam.pileup_counts`, `bam.reference_seq`,
> `bam.coverage`) are on the [signal page]({{ '/api/signal/' | relative_url }}).

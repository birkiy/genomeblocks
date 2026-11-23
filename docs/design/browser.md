---
title: Browser
parent: Design
layout: default
nav_order: 8
---

# Browser
{: .no_toc }

`browser(region, tracks)` draws an IGV-like figure of one region with
matplotlib: one axis per track, all sharing the same x range. It is two
steps. `browser_data` reads the region from each track into one table of
numbers, and `browser` draws exactly those tables. Only the data inside the
region is read.
{: .fs-5 .fw-300 }

<figure class="gb-fig"><div class="gb-fig-body">
{% include diagrams/browser-tracks.svg %}
</div><figcaption>
<strong>The track decides the drawer.</strong> <code>tracks</code> is an ordered <code>{name: source}</code> dictionary. Each source's kind follows from its type (<code>Loci</code>, <code>Pairs</code>, <code>Genes</code>, a pybigtools handle) or, for a path, from its extension (<code>.bw</code>, <code>.bigwig</code>, <code>.bam</code>), and the matching drawer fills that track's axis. With <code>reference=</code> a sequence panel follows the tracks, and the ruler comes last; any other source raises <code>TypeError</code>.
</figcaption></figure>

| Source | Read by | Table (`browser_data`) | Drawn as |
|---|---|---|---|
| `.bw` / `.bigwig` path, `PyBigToolsHandle`, pybigtools reader | `open_bigwig`, then one `stats_array(chrom, start, end, n_bins=bw_n_bins, stat="mean")` per file | `start`, `end`, `value` per bin | a filled step |
| a list of bigWigs | the same, per file | the bin means averaged over the files | one filled step |
| `.bam` path | `bam.pileup_counts` (pysam `count_coverage`), the reference from `open_fasta` | `pos`, `A`, `C`, `G`, `T`, `depth`, `ref`, `mismatch` per base | grey depth, coloured mismatch bars |
| `Loci` | `overlap_rows(region)` | `row`, `start`, `end`, clipped to the region | one `PatchCollection` of rectangles |
| `Pairs` | the cis loops on the region's chromosome whose arc is in view | `pair`, `mid_a`, `mid_b`, `score` | one `LineCollection` of half circles |
| `Genes` | `overlap_rows` on `G.spans`, then the transcripts and features by row pointer | `gene`, `transcript`, `lane`, `part`, `start`, `end` | body lines, exon and CDS rectangles, labels |

Any other source raises `TypeError` before a file is opened. There is no
conversion inside the browser: a BED path or a frame becomes a `Loci`
through `Loci.make` or `Loci.from_frame` first, so the table that is drawn
is the table the caller holds.

```python
import genomeblocks as gb
from genomeblocks.browserview import browser_data

cre, genes, pairs = gb.Loci.make("peaks.bed"), gb.Genes.make("genes.gtf"), gb.Pairs.make("loops.bedpe")
tracks = {"ATAC": "signal.bw", "ATAC x2": ["signal.bw", "signal2.bw"], "CRE": cre, "loops": pairs, "genes": genes}
d = browser_data("chr1:0-12 kb", tracks)
{k: len(f) for k, f in d.items()}
# -> {'ATAC': 1000, 'ATAC x2': 1000, 'CRE': 5, 'loops': 2, 'genes': 12}
fig, axes = gb.browser("chr1:0-12 kb", tracks, bw_share=[["ATAC", "ATAC x2"]])
list(axes)
# -> ['ATAC', 'ATAC x2', 'CRE', 'loops', 'genes', '_axis']
axes["ATAC"].get_ylim() == axes["ATAC x2"].get_ylim()
# -> True
```

- **How each table is read.** bigWigs: one base-exact `stats_array` call per
  file. Bin `b` of the region covers `[start + floor(n·b/n_bins), start +
  floor(n·(b+1)/n_bins))`, and each bin is the mean over its bases that
  have data; a bin without data is 0. Intervals: `overlap_rows(region)`
  reads the table's kept interval layers, with no Python loop per row.
  Loops: the centres of the two anchors of each cis loop on the region's
  chromosome, kept when the arc reaches into the view. Genes: the gene rows
  whose body (`G.spans`) overlaps the region; their transcripts by
  `G.transcripts.gene`; exons and CDS through `G.links` into `G.features`;
  transcripts packed greedily into lanes. `genes_max_transcripts=1` keeps
  the canonical (else longest) transcript. BAM: a `4 × n` base-count array
  from pysam over the window, and the reference bases from the FASTA (`N`
  past the end of the record); a position is a mismatch when its
  non-reference fraction reaches `bam_allele_freq`.
- **Naming check.** The region's chromosome is checked against each file's
  chromosome list (bigWig header, BAM header, FASTA index) and against the
  `Genome` of a `Pairs`. Another naming style (`1` against `chr1`) raises
  `ValueError` naming `Loci.rename_chroms`; a file that lacks the
  chromosome gives one `UserWarning` and an empty track.
- **Layout.** Panel heights come from per-kind defaults (loops and genes are
  taller), and `track_heights=` overrides them. The reference-sequence panel
  (`axes['_sequence']`: letters up to 200 bp, a colour strip up to 5 kb) and
  the ruler (`axes['_axis']`) come last. `ax=` takes axes made by the
  caller, one per panel, so a browser panel can sit in a larger figure.
- **Scales.** bigWig and BAM tracks can share a y maximum (`bw_share`,
  `bam_share`: groups of labels that take `1.05 ×` the group's largest
  value) or take fixed values (`bw_ymax`, `bam_ymax`, one number or one per
  label), so samples are comparable at a glance.
- **Regions** are a region string (`"chr8:127.7-128.1 Mb"`,
  `"chr1:1,000-2,000"`) or a `Locus`, parsed by `Locus.parse`.
- **Output.** Every element is a vector patch or line and nothing is
  rasterised, so the SVG export stays clean for figures.

```python
fig, axes = gb.browser("chr1:0-12 kb", {"genes": genes, "ATAC": "signal.bw"},
                       genes_max_transcripts=1, bw_ymax=5, colors={"ATAC": "#aa3377"})
tuple(map(float, axes["ATAC"].get_ylim()))
# -> (0.0, 5.0)
axes["_axis"].get_xlabel()
# -> 'chr1:0-12,000'
fig, axes = gb.browser("chr1:950-1150", {"reads": "reads.bam", "CRE": cre}, reference="genome.fa")
list(axes)
# -> ['reads', 'CRE', '_sequence', '_axis']
```

{: .note }
`gb.View` (a one-file interactive view) and `gb.igv_html` (an igv.js page)
take the same objects: `Loci`, `Pairs` or an `Architecture`, `Genes` (drawn
from `to_bed12` / `representative`, 0-based) and bigWigs read through
`PyBigToolsHandle`. They write their data into a single HTML file and need
no server.

## Costs

- **Per interval track:** one lookup into the table's interval layers and
  one patch collection.
- **Per bigWig:** one `stats_array` call returning `bw_n_bins` means (1,000
  by default). When `bw_n_bins` divides the region length, pybigtools bins
  natively in one call; otherwise the bins are reduced from per-base values.
  A path is opened and closed per draw, so a long session can pass open
  handles instead.
- **Per BAM:** one pysam pileup over the window. This is the only drawer
  that reads per base, which is why it needs a region of browser size.
- **Genes:** one `overlap_rows` on the gene bodies and array indexing on the
  linked record tables.

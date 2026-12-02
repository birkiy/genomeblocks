---
title: API Reference
layout: default
nav_order: 6
has_children: true
permalink: /api/
---

# API Reference

Signatures and short descriptions for every public name, grouped by module,
with examples that run on version 3. Use Ctrl-F or the search box to jump
around. The names used day to day are one import away:

```python
import genomeblocks as gb
```

| Top-level name | What it is | Page |
|---|---|---|
| `gb.Genome`, `gb.Locus`, `gb.Loci` | Chromosome names ↔ codes; one interval; intervals as a table. | [locus]({{ '/api/locus/' | relative_url }}), [loci]({{ '/api/loci/' | relative_url }}) |
| `gb.Genes` | Gene, transcript and feature records pointing to interval tables. | [genes]({{ '/api/genes/' | relative_url }}) |
| `gb.Expression` | A features × samples matrix on the rows of a `Genes` or a `Loci`. | [expression]({{ '/api/expression/' | relative_url }}) |
| `gb.Pairs`, `gb.Contacts` | Loops as a table over distinct anchors; a `.cool` / `.mcool` contact matrix. | [bedpe]({{ '/api/bedpe/' | relative_url }}) |
| `gb.Architecture` | A CRE interaction graph: vertices = the rows of a `Loci`, edges = a table. | [architecture]({{ '/api/architecture/' | relative_url }}) |
| `gb.Cell` | The blocks of one cell type, the relations between their rows, and lazy chains over both. | [cell]({{ '/api/cell/' | relative_url }}) |
| `gb.Atlas` | An interval index over many tracks, for GIGGLE scores and enrichment. | [atlas]({{ '/api/atlas/' | relative_url }}) |
| `gb.fithichip`, `gb.maps`, `gb.mustache`, `gb.hiccups` | Loop calling: FitHiChIP's and MAPS's HiChIP models; Mustache and Juicer's HiCCUPS on a contact matrix. | [loops]({{ '/api/loops/' | relative_url }}) |
| `gb.read_fasta`, `gb.load_motifs` | A FASTA as `{chrom: seq}`; motifs as a `Library`. | [backends]({{ '/api/backends/' | relative_url }}) |
| `gb.browser`, `gb.View`, `gb.igv_html` | The matplotlib region browser, the one-file interactive viewer, the igv.js page. | [browser]({{ '/api/browser/' | relative_url }}) |

These are the names of `gb.__all__`. Every other function is reached
through its module: `from genomeblocks import signal`, then
`signal.tmm(...)`. Names are imported on first use, so
`import genomeblocks` stays light.

## Modules

| Module | Public names | Page |
|---|---|---|
| `genomeblocks.genome` | `Genome`, `read_sizes` | [loci]({{ '/api/loci/' | relative_url }}), [Concepts]({{ '/concepts/' | relative_url }}) |
| `genomeblocks.locus` | `Locus` | [locus]({{ '/api/locus/' | relative_url }}) |
| `genomeblocks.loci` | `Loci`, `LocusView`, `STRANDS` | [loci]({{ '/api/loci/' | relative_url }}) |
| `genomeblocks.genes` | `Genes`, `GeneView`, `tss_base`, `LABELS`, `KINDS` | [genes]({{ '/api/genes/' | relative_url }}) |
| `genomeblocks.expression` | `Expression`, `sniff_format`, `sample_name`, `read_table`, `LEVELS`, `HOW` | [expression]({{ '/api/expression/' | relative_url }}) |
| `genomeblocks.bedpe` | `Pairs`, `read_pairs_chunks`, `PAIRS_FORMAT_COLUMNS`, `count_pairs`, `count_pairs_2d`, `pair_2d_block`, `pair_2d_to_frame` | [bedpe]({{ '/api/bedpe/' | relative_url }}) |
| `genomeblocks.contacts` | `Contacts` | [bedpe]({{ '/api/bedpe/' | relative_url }}) |
| `genomeblocks.loops` | `fithichip`, `maps`, `mustache`, `hiccups`, `FitHiChIP`, `MAPS`, `Mustache`, `HiCCUPS` | [loops]({{ '/api/loops/' | relative_url }}) |
| `genomeblocks.architecture` | `Architecture` | [architecture]({{ '/api/architecture/' | relative_url }}) |
| `genomeblocks.cell` | `Cell`, `Chain` | [cell]({{ '/api/cell/' | relative_url }}) |
| `genomeblocks.architecture_draw` | `draw`, `draw_tables` | [architecture]({{ '/api/architecture/' | relative_url }}) |
| `genomeblocks.atlas` | `Atlas` | [atlas]({{ '/api/atlas/' | relative_url }}) |
| `genomeblocks.stats` | `bh`, `fisher`, `rate_ratio`, `topk`, `matched_background`, `balance` | [atlas]({{ '/api/atlas/' | relative_url }}) |
| `genomeblocks.signal` | `signal`, `profiles`, `order_rows`, `tmm`, `write_bigwig` | [signal]({{ '/api/signal/' | relative_url }}) |
| `genomeblocks.signal_draw` | `group_mask`, `plot_heatmap`, `plot_profiles`, `compare_heatmap` | [signal]({{ '/api/signal/' | relative_url }}) |
| `genomeblocks.se` | `knee`, `stitch_peaks`, `call_se` | [signal]({{ '/api/signal/' | relative_url }}) |
| `genomeblocks.bam` | `pileup_counts`, `reference_seq`, `coverage`, `bam_to_bigwig`, `BASES` | [signal]({{ '/api/signal/' | relative_url }}) |
| `genomeblocks.hichip` | `shortrange_ends`, `write_bed`, `fragments`, `coverage`, `to_bigwig`, `to_bedgraph`, `macs3`, `shortrange_track` | [signal]({{ '/api/signal/' | relative_url }}) |
| `genomeblocks.motifs` | `scan_motifs_matrix`, `bootstrap_enrichment`, `compare_motifs`, `compare_motifs_to_ref`, `pwm_distance_matrix`, `cluster_motifs`, `archetype`, `archetype_from_names`, `build_archetypes`, `logo_heights`, `write_meme` (and `Library`, `Block`, `load_motifs` from `backends.motifs`) | [motifs]({{ '/api/motifs/' | relative_url }}) |
| `genomeblocks.motifs_draw` | `plot_archetype`, `plot_archetypes`, `plot_cluster_members`, `plot_dendrogram` | [motifs]({{ '/api/motifs/' | relative_url }}) |
| `genomeblocks.browserview` | `browser`, `browser_data` | [browser]({{ '/api/browser/' | relative_url }}) |
| `genomeblocks.igv` | `igv_html`, `IGV_VERSION`, `IGV_CDN` | [browser]({{ '/api/browser/' | relative_url }}) |
| `genomeblocks.view` | `View`, `view_html` | [browser]({{ '/api/browser/' | relative_url }}) |
| `genomeblocks.interop` | `frame`, `loci_from_frame`, `loci_from_pyranges`, `loci_from_bedtool`, `loci_from_anndata`, `loci_to_pandas`, `loci_to_arrow`, `cube_to_xarray`, `cube_to_anndata`, `cube_to_pandas`, `sequences`, `gc`, `windows`, `revcomp`, `write_fasta`, `liftover` | [interop]({{ '/api/interop/' | relative_url }}) |
| `genomeblocks.backends.bigwig` | `open_bigwig`, `PyBigToolsHandle` | [backends]({{ '/api/backends/' | relative_url }}) |
| `genomeblocks.backends.fasta` | `read_fasta`, `open_fasta`, `IndexedSource`, `MemorySource` | [backends]({{ '/api/backends/' | relative_url }}) |
| `genomeblocks.backends.motifs` | `Library`, `Block`, `load_motifs`, `threshold_from_pvalue`, `write_meme` | [backends]({{ '/api/backends/' | relative_url }}) |

## Conventions

- **Coordinates** are 0-based, half-open in every table (`[start, end)`;
  a GTF's 1-based start becomes `start - 1` once, while parsing). A TSS is
  the 1-bp interval `[t, t + 1)` with `t = start` on `+` and `t = end - 1`
  on `-`. See [Concepts]({{ '/concepts/' | relative_url }}).
- **Rows are the join key.** Anything computed from a table (a signal
  cube, a motif matrix, labels, `Architecture` vertex columns) has one row
  per row of the table, in the table's order.
- **Each interval once.** A `Loci` never holds the same interval twice, so
  a uid (`chr1:100-200(+)`) names one row. Records that share an interval
  (transcripts, loops, edges) point to its row.
- **Inputs are objects.** An argument that takes intervals takes a `Loci`
  (build one with `Loci.make(path)`, `Loci.from_frame(df)` or
  `Loci.from_records(items)`), loops a `Pairs`, genes a `Genes`, a contact
  matrix a `Contacts` or a path. A single region is a region string
  (`"chr1:1,000-2,000"`, `"chr8:127.7-128.1 Mb"`) or a `Locus`; a
  `(chrom, start, end)` tuple raises `TypeError`. File paths are `str` or
  `os.PathLike`.
- **The naming check.** Where two sets of chromosome names meet (two
  tables, a table and a file), another naming style (`chr1` against `1`)
  raises `ValueError` naming `Loci.rename_chroms`, and rows on names the
  other side lacks give one `UserWarning` with their count.
- **Read-only arrays.** Every array a table holds is read-only; replace a
  column (`L["x"] = arr`, `A.ep["w"] = arr`) instead of writing into it.
  Arrays a call returns are new and writable.
- **Outputs.** Every table has `shape`, `columns`, `head()`, `tail()`,
  `describe()`, `to_pandas()` / `to_polars()` / `to_arrow()`,
  `_repr_html_()` and the Arrow C stream, dataframe-interchange and
  narwhals protocols, so polars, pyarrow, DuckDB, seaborn, plotly and
  altair take it as is.
- **One engine per family.** No call takes an engine argument; see
  [Backends]({{ '/backends/' | relative_url }}). There is no global
  `Genome` and no global setting.
- **Figures** take `ax=`, return the axes they drew on, and have a numeric
  twin that returns the table they draw.
- **`workers`** runs processes; results do not depend on it. Every
  function defaults to `workers=1`, except `scan_motifs_matrix`,
  `pwm_distance_matrix` and `build_archetypes` (half the cores).
- **Signatures** on these pages are copied from the source; keyword-only
  arguments follow the `*`.

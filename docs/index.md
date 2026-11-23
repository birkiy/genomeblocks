---
title: Home
layout: default
nav_order: 1
description: "Building blocks for regulatory genomics in Python, as columnar tables that work with pandas, polars, Arrow and the rest of the ecosystem."
permalink: /
---

<div class="gb-eyebrow-row">
  <span class="gb-eyebrow">v3.0 · MIT</span>
  <button type="button" class="gb-install-chip" onclick="gbCopyInstall(this)" title="Copy to clipboard">
    <span class="chip-text">pip install genomeblocks</span>
    <span class="copy-icon" aria-hidden="true">⧉</span>
  </button>
</div>

# genomeblocks
{: .fs-9 }

Building blocks for regulatory genomics: peaks, genes, expression, loops, contact networks, signal and motifs as columnar tables that line up by row and hand themselves to pandas, polars, Arrow and friends.
{: .fs-6 .fw-300 }

<div class="gb-works-with" aria-label="Supported data types">
  <span class="label">Works with</span>
  <span class="chip">ChIP-seq · ATAC-seq</span>
  <span class="chip">Hi-C · HiChIP</span>
  <span class="chip">RNA-seq quantifications</span>
  <span class="chip">GTF / GFF3 / genePred</span>
  <span class="chip">bigWig · BAM · FASTA · cooler</span>
  <span class="chip">JASPAR · MEME motifs</span>
  <span class="chip">pandas · polars · Arrow</span>
</div>

[Quickstart →]({{ '/quickstart/' | relative_url }}){: .btn .btn-primary .fs-5 .mb-4 .mb-md-0 .mr-2 }
[View on GitHub](https://github.com/birkiy/genomeblocks){: .btn .fs-5 .mb-4 .mb-md-0 }


## Why genomeblocks?
{: .sec-navy }

A regulatory-genomics analysis is usually a cocktail of bedtools, a GTF parser, cooler, a bigWig reader, a motif scanner, a graph library and one-off heatmap code, glued together with DataFrames whose rows no longer line up. `genomeblocks` keeps every object as a **table of numpy columns**. The row number is the join key, so the signal cube, the motif matrix, the annotation labels and the contact graph computed from one set of peaks all share its row order. Tables are built by named constructors (`Loci.make`, `Loci.from_frame`, …) and leave through explicit converters (`to_pandas`, `to_polars`, `to_arrow`, …). Each family of operations runs on one library, chosen as the fastest of those that gave the same answer.

### Tables
{: .no_toc }

| Table | Rows | What it holds | Guide |
|---|---|---|---|
| `Loci` | one interval | `codes` / `starts` / `ends` / `strands` columns plus any extra columns (`name`, `score`, …); each interval once; set algebra, `slop`, `merge`, `nearest`, `signal`, `scan_motifs_matrix`, `giggle`, `enrich` | [Loci]({{ '/guide/loci/' | relative_url }}) |
| `Locus` | — | one interval; `L[i]` is a read-only `LocusView` on row `i`; the uid `chrom:start-end(strand)` | [Locus API]({{ '/api/locus/' | relative_url }}) |
| `Genome` | — | chromosome names ↔ integer codes, plus sizes; every table carries one | [Concepts]({{ '/concepts/' | relative_url }}) |
| `Genes` | one gene | gene, transcript and feature records pointing into three `Loci` of distinct intervals (`spans`, `tss`, `features`), 0-based, from GTF / GFF3 / genePred; `annotations`, `labels`, `nearest`, `promoters`, `select_isoforms` | [Genes]({{ '/guide/genes/' | relative_url }}) |
| `Expression` | one gene or transcript | an RNA-seq features × samples table (salmon, kallisto, RSEM, featureCounts, STAR, HTSeq, nf-core, any matrix), aligned to the records of a `Genes`; `to_genes`, `tmm`, `cpm`, `size_factors` | [Expression]({{ '/guide/expression/' | relative_url }}) |
| `Pairs` | one loop | BEDPE loops as two row pointers `a`, `b` into the anchors, which are held once (`anchors`), plus columns; `anchors_overlap`, `overlaps`, `filter`, `distance` | [BEDPE]({{ '/guide/bedpe/' | relative_url }}) |
| `Architecture` | one edge | vertices = a `Loci`, edge table `src` / `tgt` + `ep` columns (`w`, `d`, …), vertex columns `vp`; `add_mcool`, `annotate`, `strength`, `prime_hubs`, `gene_anchors`, `normalize`, `components`, `draw` | [Architecture]({{ '/guide/architecture/' | relative_url }}) |
| `Contacts` | — | one `.cool` / `.mcool` matrix at one resolution, raw or balanced; `matrix`, `lookup`, `expected`, `virtual4c`, `decay` | [Contacts API]({{ '/api/bedpe/' | relative_url }}#contacts) |
| `Atlas` | one track | an interval index over many BED files; exact GIGGLE scores (`giggle`) and a Monte-Carlo test (`enrich`) | [Atlas]({{ '/guide/atlas/' | relative_url }}) |
| `Library` | one motif | count matrices from JASPAR / TRANSFAC / MEME / uniprobe / Biopython / arrays (`gb.load_motifs`) | [Motifs]({{ '/guide/motifs/' | relative_url }}) |

Every table has `shape`, `columns`, `head()`, `tail()`, `describe()`, a notebook `_repr_html_`, and the Arrow C stream, dataframe-interchange and narwhals protocols, so `pl.DataFrame(cre)`, `duckdb.sql("select * from cre")`, `sns.histplot(data=cre, x="score")` and `alt.Chart(cre)` take a `Loci` as it is. The arrays a table holds are read-only.

### Functions
{: .no_toc }

| Module | Entry points | Guide |
|---|---|---|
| `signal` · `signal_draw` | `loci.signal(bigwigs)` → a `(rows, tracks, bins)` cube; `signal.tmm`, `signal.profiles`, `signal.write_bigwig`; `plot_heatmap`, `plot_profiles`, `compare_heatmap`, which return their `Axes` | [Signal]({{ '/guide/signal/' | relative_url }}) |
| `motifs` · `motifs_draw` | `scan_motifs_matrix`, `bootstrap_enrichment`, `compare_motifs`, `compare_motifs_to_ref`, `pwm_distance_matrix`, `cluster_motifs`, `build_archetypes`; logos | [Motifs]({{ '/guide/motifs/' | relative_url }}) |
| `stats` | `bh`, `fisher`, `rate_ratio`, `topk`, `matched_background`, `balance` | [API: signal]({{ '/api/signal/' | relative_url }}) |
| `browser` · `igv_html` · `View` | a matplotlib region view; a one-file IGV page; a one-file interactive view of an `Architecture` | [Browser]({{ '/guide/browser/' | relative_url }}) |
| `bedpe` | `count_pairs`, `count_pairs_2d`, `read_pairs_chunks` over HiC-Pro / 4DN / Juicer pairs files | [BEDPE]({{ '/guide/bedpe/' | relative_url }}) |
| `se` · `hichip` · `bam` | ROSE-style super-enhancers; HiChIP short-range tracks; BAM pileups and coverage bigWigs | [Signal]({{ '/guide/signal/' | relative_url }}) |
| loop callers | `gb.fithichip`, `gb.maps`, `gb.mustache`, `gb.hiccups`: FitHiChIP, MAPS, Mustache and HiCCUPS loop calling, reproduced in numpy | [API: loops]({{ '/api/loops/' | relative_url }}) |

### Inputs and outputs
{: .no_toc }

An argument that takes intervals takes a `Loci`; one region is a string such as `'chr1:1,000-2,000'` or a `Locus`; loops are a `Pairs`. Anything else raises `TypeError` naming the constructor to use.

| In | Out |
|---|---|
| a path: `Loci.make` (BED / narrowPeak / broadPeak, `.gz` too), `Loci.load` (parquet) | `to_bed(path)`, `save(path)` (parquet) |
| frames: `Loci.from_frame` (pandas, polars, pyarrow), `from_polars`, `from_arrow`, `from_bioframe`, `from_pyranges`, `from_bedtool` | `to_pandas()`, `to_polars()`, `to_arrow()` |
| records and uids: `Loci.from_records`, `Loci.from_uids` | `to_records()`, `to_numpy()`, `uid` |
| an AnnData's `var`: `Loci.from_anndata` | `interop.cube_to_anndata`, `interop.cube_to_xarray` for a signal cube |
| a FASTA path, a `{chrom: str}` dict or a FASTA source wherever sequence is read | `sequences(fasta)`, `to_fasta(path, fasta)` |

Where two sets of chromosome names meet (two tables, a region, a bigWig, BAM, FASTA, cooler or pairs file), names in another style (`chr1` against `1`) raise `ValueError` naming `Loci.rename_chroms`, and rows on names the other side lacks give one warning. See [Interoperability]({{ '/interoperability/' | relative_url }}).

### One engine per family
{: .no_toc }

| Family | Engine |
|---|---|
| intervals: overlap, nearest, merge, lookups | genomeblocks' numpy kernels |
| bigWig reading and writing | pybigtools (≥ 0.3.0) |
| motif scanning | lightmotif (≥ 0.10.1) |
| FASTA | genomeblocks' indexed (`.fai`) and in-memory readers |
| text files: BED, BEDPE, GTF / GFF3, pairs, quantification tables | polars |
| graph algorithms on an `Architecture` | graph-tool |
| contact matrices | cooler |

Every engine is a requirement. graph-tool comes from conda-forge and the rest from pip; see [Installation]({{ '/installation/' | relative_url }}) and [Backends]({{ '/backends/' | relative_url }}).

---

## 60-second example
{: .sec-green }

Three stages on the example files of the [Quickstart]({{ '/quickstart/' | relative_url }}); each result is a table the next stage takes as it is:

```python
import genomeblocks as gb

# 1. CREs: ATAC peaks, widened by 100 bp, merged: a table of intervals
cre = gb.Loci.make("atac_peaks.narrowPeak").slop(100).merge()

# 2. Contact graph: loops anchored on the CREs, contacts from a matrix, genes, hubs
genes = gb.Genes.make("genes.gtf")
A = (gb.Architecture.make(cre, gb.Pairs.make("loops.bedpe"), r=200)
       .add_mcool("hic.cool")         # raw contacts in ep.w
       .annotate(genes)
       .strength()
       .prime_hubs())                 # vp.primehub, vp.primehub_rank

# 3. Signal, motifs, labels and the hand-off: the rows of `cre` are the join key
S = cre.signal(["ATAC.bw", "H3K27ac.bw"], n_bins=50, flank=1000)      # (rows, tracks, bins)
M = cre.scan_motifs_matrix("genome.fa", "motifs.jaspar", r=100, threshold=7.0)   # rows × motifs
labels = genes.annotations(cre)                                        # one row per CRE
df = cre.to_pandas()                                                   # or to_polars(), to_arrow()
```

<div class="gb-stage-rail">
  <div class="gb-stage green">
    <span class="gb-stage-num">1</span>
    <span><strong>Build intervals.</strong> Peaks → CREs as a <code>Loci</code> table.</span>
  </div>
  <div class="gb-stage purple">
    <span class="gb-stage-num">2</span>
    <span><strong>Wire the network.</strong> Loops + contacts as an <code>Architecture</code> over those rows.</span>
  </div>
  <div class="gb-stage navy">
    <span class="gb-stage-num">3</span>
    <span><strong>Annotate and hand off.</strong> Signal cube, motif counts, gene labels and a DataFrame, all in the same row order.</span>
  </div>
</div>

---

## Documentation map
{: .sec-navy }

| Section | When to read it |
|---|---|
| [Installation]({{ '/installation/' | relative_url }}) | The requirements, graph-tool from conda-forge, the extras. |
| [Quickstart]({{ '/quickstart/' | relative_url }}) | One short path end to end on small files, with the outputs. |
| [Concepts]({{ '/concepts/' | relative_url }}) | The mental model: tables, the row as join key, Genome codes, 0-based coordinates, the rules every call follows. |
| [Interoperability]({{ '/interoperability/' | relative_url }}) | Every constructor and every `to_*` exit, with round trips. |
| [Backends]({{ '/backends/' | relative_url }}) | The library each family runs on. |
| [Example: AR & FOXA1]({{ '/walkthrough/' | relative_url }}) | A complete real-data walkthrough, concept by concept. |
| [User Guide → Loci]({{ '/guide/loci/' | relative_url }}) | Interval algebra in depth. |
| [User Guide → Genes]({{ '/guide/genes/' | relative_url }}) | GTF / GFF3 / genePred tables, annotation and isoform selection. |
| [User Guide → Expression]({{ '/guide/expression/' | relative_url }}) | RNA-seq quantifications as a table on the gene records. |
| [User Guide → Architecture]({{ '/guide/architecture/' | relative_url }}) | Chromatin-contact networks. |
| [User Guide → Signal]({{ '/guide/signal/' | relative_url }}) | bigWig extraction, TMM and heatmaps. |
| [User Guide → Browser]({{ '/guide/browser/' | relative_url }}) | Region plots, IGV pages and the interactive view. |
| [User Guide → BEDPE]({{ '/guide/bedpe/' | relative_url }}) | `Pairs`, contact matrices and contact counting from pairs files. |
| [User Guide → Motifs]({{ '/guide/motifs/' | relative_url }}) | Motif libraries, scanning and enrichment. |
| [User Guide → Atlas]({{ '/guide/atlas/' | relative_url }}) | GIGGLE enrichment against BED collections. |
| [API Reference]({{ '/api/' | relative_url }}) | Full signatures. |
| [Design]({{ '/design/' | relative_url }}) | How each module works inside, with diagrams. |
| [Benchmarks]({{ '/benchmarks/' | relative_url }}) | Timings through the genomeblocks API against other tools. |
| [Release Notes]({{ '/release-notes/' | relative_url }}) | What changed in 3.0 for a user of 2.0, and the older releases. |
| [Credits]({{ '/credits/' | relative_url }}) | Upstream libraries and reference tools, and how to cite them. |

---

## Citing
{: .sec-navy }

If `genomeblocks` is useful in your work, please cite the GitHub repository:

```
Altintas, U. B. (2024). genomeblocks: Fluent building blocks for regulatory genomics.
https://github.com/birkiy/genomeblocks
```

`genomeblocks` stands on several upstream libraries and reproduces several published tools. Please also cite the ones that did the work in your analysis. The [Credits]({{ '/credits/' | relative_url }}) page lists them with BibTeX.

---

## License

MIT. See [LICENSE](https://github.com/birkiy/genomeblocks/blob/main/LICENSE).

<script>
function gbCopyInstall(btn) {
  var text = btn.querySelector('.chip-text').textContent;
  if (navigator.clipboard) { navigator.clipboard.writeText(text); }
  var icon = btn.querySelector('.copy-icon');
  var original = icon.textContent;
  icon.textContent = '✓';
  btn.classList.add('copied');
  setTimeout(function() {
    icon.textContent = original;
    btn.classList.remove('copied');
  }, 1400);
}
</script>

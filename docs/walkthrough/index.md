---
title: "Example: AR & FOXA1"
layout: default
nav_order: 7
has_children: true
permalink: /walkthrough/
---

# Example: AR & FOXA1 in LNCaP
{: .no_toc }

A complete, real-data walkthrough of `genomeblocks` — from raw peak calls to a
publication-style figure set — built around one biological question.
{: .fs-5 .fw-300 }

{: .note }
> The figures, tables and numbers on these pages come from the notebook run
> with genomeblocks 3.0 on the real data, and every snippet on these pages runs
> on that data. Coordinates are 0-based, half-open throughout.

The runnable notebook lives at
[`examples/ar_foxa1_lncap/`](https://github.com/birkiy/genomeblocks/tree/main/examples/ar_foxa1_lncap).
These pages explain the *concepts* behind each step: the biology, the method,
and the `genomeblocks` API that implements it.

## The question

The **androgen receptor** (AR) is a ligand-dependent transcription factor that plays a critical role in regulating gene expression in the prostate. In its inactive form, the AR resides in the cytoplasm where it is stabilized by heat-shock chaperone proteins. After binding androgens, such as testosterone or dihydrotestosterone (DHT), the AR undergoes an allosteric modification and translocates into the nucleus. Once there, the AR binds to specific cis-regulatory elements (CREs) on DNA through an interplay of chromatin accessibility, pioneer factors such as **FOXA1**, and sequence motifs.

We use **LNCaP** cells at **0 h** and **4 h** of DHT and ask:

> Of the AR sites that appear after androgen stimulation, which are
> **FOXA1-dependent** and which are **FOXA1-independent** — and how do those two
> classes differ in accessibility, signal, genomic location, sequence motifs,
> and co-factor binding?

We split the 4 h AR cistrome into two sets and characterise each:

| set | definition | interpretation |
|---|---|---|
| **AR+F** | AR 4 h peaks that overlap a FOXA1 peak (0 h or 4 h) | FOXA1-dependent AR |
| **AR−F** | AR 4 h peaks that overlap **no** FOXA1 peak | FOXA1-independent AR |

## The pipeline

Each step maps to one page in this section:

1. **[Peaks, set algebra & categories]({{ '/walkthrough/peaks-and-sets/' | relative_url }})** — load peaks as `Loci`
   tables, build accessible chromatin from ATAC, and derive **AR+F** / **AR−F**
   with set operations and a Venn diagram.
2. **[Signal heatmaps]({{ '/walkthrough/signal-heatmaps/' | relative_url }})** — extract bigWig signal into a cube,
   average ATAC replicates, and draw grouped heatmaps.
3. **[Genomic annotation]({{ '/walkthrough/annotation/' | relative_url }})** — label each set by gene context
   (promoter / intron / intergenic …) with a `Genes` model.
4. **[Motif & ChIP-Atlas enrichment]({{ '/walkthrough/enrichment/' | relative_url }})** — what sequence motifs and
   what published TF datasets (scored with GIGGLE) are enriched in each set.
5. **[Genome browser]({{ '/walkthrough/browser/' | relative_url }})** — an IGV-like view of all conditions at a
   locus, with replicate averaging and shared y-axes.

Want to see it all at once? **[Full run & figures]({{ '/walkthrough/notebook/' | relative_url }})** is the executed
notebook, rendered with every figure and result table.

## Data

ChIP-Atlas (hg38) peak + bigWig files, fetched by the example's
`download_data.sh`:

| factor | condition | accession |
|---|---|---|
| FOXA1 | 0 h / 4 h DHT | `SRX23002839` / `SRX23002841` |
| AR | 0 h / 4 h DHT | `SRX23002834` / `SRX23002836` |
| ATAC | 0 h DHT (rep1/rep2) | `SRX23002894` / `SRX23002895` |
| ATAC | 4 h DHT (rep1/rep2) | `SRX23002898` / `SRX23002899` |

Each accession has a **peak** file (`.05.bed`, q < 1e‑5) and a **signal** file
(`.bw`). Peaks tell you *where* a factor binds; bigWigs give the *continuous
coverage* you average for heatmaps and browser tracks.

Annotation, motif scanning, and the ChIP-Atlas index also need genome-scale
references that the script does not download: the hg38 FASTA with its `.fai`
index, a GENCODE GTF, a motif database in JASPAR count format (HOCOMOCO v14
core here), the hg38 chromosome sizes, and the ChIP-Atlas peak collection (one
`<SRX>.20.bed.gz` file per hg38 experiment) with its metadata table. The
notebook expects them under `data/ref/`; their paths are set once at the top of
the notebook.

{: .note }
> Every long step in the notebook is wrapped in a small `timer()` context
> manager that prints its wall-clock time, so you can see where the time goes on
> real data.

Start with **[Peaks, set algebra & categories →]({{ '/walkthrough/peaks-and-sets/' | relative_url }})**

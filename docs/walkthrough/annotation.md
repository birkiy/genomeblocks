---
title: "3. Genomic annotation"
parent: "Example: AR & FOXA1"
layout: default
nav_order: 3
---

# Genomic annotation
{: .no_toc }

Labelling each AR set by its gene context (promoter, UTR, exon, intron,
intergenic) with a `Genes` model parsed from a GTF.
{: .fs-5 .fw-300 }

## Table of contents
{: .no_toc .text-delta }

1. TOC
{:toc}

---

## Why annotate

Where a regulatory element sits relative to genes is a first clue to how it
acts. Distal enhancers cluster in introns and intergenic space;
promoter-proximal sites suggest direct core-promoter regulation. Comparing the
**annotation breakdown** of AR+F vs AR−F asks whether the two cistromes occupy
different parts of the genome.

## Building a gene model

`Genes.make` parses a GTF or GFF3 (here GENCODE v49, protein-coding genes) into
a [`Genes`]({{ '/guide/genes/' | relative_url }}) object: record tables of
genes, transcripts and their exon / CDS / UTR parts, which point by row into
three `Loci` of distinct intervals (`spans`: gene and transcript bodies;
`tss`: 1-bp starts; `features`: exons, CDS and UTRs).

```python
from genomeblocks import Genes

genes = Genes.make(GTF)            # parsed with polars in about 6 s here
genes                              # Genes(20,097 genes, 293,567 transcripts, 2,929,147 exons)
genes.head()                       # the genes table
```

`genes.head()` returns the first rows of the genes table as a DataFrame with
the columns `chrom`, `start`, `end`, `strand`, `tss_start`, `gene_id`,
`gene_name`, `gene_type`, `span` and `tss` (the last two are rows of
`genes.spans` and `genes.tss`).

GTF coordinates are 1-based; the tables are **0-based, half-open** like every
other table, so a gene annotated `1001-5000` is stored as `start=1000, end=5000`.
A start is the 1-bp interval `[t, t+1)` with `t = start` on `+` and
`t = end - 1` on `-`. `genes.tss` holds every distinct start of the genes and
transcripts (229,282 here), and `genes.promoters(r)` returns the windows
`[t - r, t + r + 1)` around them, aligned to the rows of `genes.tss` and
clipped at the chromosome ends.

## Annotating a `Loci` set

`genes.annotations(loci)` returns a `pandas.DataFrame` with one row per input
locus: its `uid` and its **region class**.

```python
annot_pf = genes.annotations(ARpF)
annot_mf = genes.annotations(ARmF)
```

```
UserWarning: 77 rows of L lie on chromosomes the annotation lacks (chr14_GL000225v1_random, chr14_KI270724v1_random, chr16_KI270728v1_random, ...)
UserWarning: 2 rows of L lie on chromosomes the annotation lacks (chr22_KI270733v1_random, chrUn_GL000220v1)
```

The GTF annotates the main chromosomes only, so the 77 AR+F rows and 2 AR−F
rows on unplaced and alternative contigs get one warning per call and the label
`Intergenic`.

Each locus is assigned the **first** matching class in a fixed priority order,
so every locus gets exactly one label:

| class | meaning |
|---|---|
| `Promoter-TSS` | overlaps a gene start ± `r` window (`r=1000` by default) |
| `5UTR` | overlaps a 5′ UTR |
| `3UTR` | overlaps a 3′ UTR |
| `Exonic` | overlaps an exon |
| `Intronic` | inside a gene body but none of the above |
| `Intergenic` | none of the above |

The priority order means a peak that touches both a promoter and an intron is
called `Promoter-TSS`: the most specific class wins. `genes.labels(loci)` gives
the same answer as an integer code per row (an index into
`genomeblocks.genes.LABELS`, which lists the classes from `Intergenic` to
`Promoter-TSS`), when you want to add it as a column:
`ARpF["annotation"] = genes.labels(ARpF)`.

## Pie charts per set

A `value_counts()` on the `annotation` column gives the composition of each set,
drawn as side-by-side pies:

```python
import matplotlib.pyplot as plt

fig, axes = plt.subplots(1, 2, figsize=(9, 4))
for ax, df, title in [(axes[0], annot_pf, "AR+F"), (axes[1], annot_mf, "AR-F")]:
    vc = df["annotation"].value_counts()
    ax.pie(vc.values, labels=vc.index, autopct="%1.0f%%", textprops={"fontsize": 7})
    ax.set_title(f"{title}  (n={len(df):,})")
```

![Annotation classes of AR+F and AR-F peaks]({{ '/assets/images/ar_foxa1/ar_foxa1_lncap_16_5.png' | relative_url }})

| class | AR+F (n = 2,515) | AR−F (n = 512) |
|---|---|---|
| `Intergenic` | 1,354 (54 %) | 230 (45 %) |
| `Intronic` | 968 (38 %) | 220 (43 %) |
| `3UTR` | 61 (2 %) | 22 (4 %) |
| `Exonic` | 55 (2 %) | 9 (2 %) |
| `Promoter-TSS` | 49 (2 %) | 23 (4 %) |
| `5UTR` | 28 (1 %) | 8 (2 %) |

Both cistromes are enhancer-dominated: more than 90 % of each set is
`Intronic` or `Intergenic`. AR−F holds twice the promoter fraction of AR+F
(4 % against 2 %), the kind of difference this view surfaces.

{: .note }
> `annotations()` is the region-class labeller. `genes.nearest(loci)` returns,
> per row, the nearest gene start as a DataFrame of `gene` (the gene row),
> `gene_name` and `distance` (signed by the gene's strand, negative upstream;
> NaN and `gene = -1` where there is none, as for the 77 AR+F rows on contigs
> the GTF lacks). Use it when you want to name targets rather than classify
> location. Both take a `Loci`.

Next: **[Motif & ChIP-Atlas enrichment →]({{ '/walkthrough/enrichment/' | relative_url }})**

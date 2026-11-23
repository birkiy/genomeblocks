---
title: User Guide
layout: default
nav_order: 5
has_children: true
permalink: /guide/
---

# User Guide

Task-oriented walkthroughs for each subsystem. Each page assumes the concepts in [Concepts]({{ '/concepts/' | relative_url }}) and focuses on a single module.

| Module | What it's for |
|---|---|
| [Loci]({{ '/guide/loci/' | relative_url }}) | Intervals as a table: reading, set algebra, merge / sort / slop / nearest. |
| [Genes]({{ '/guide/genes/' | relative_url }}) | Parse GTF / GFF3 / UCSC tables into gene records; label regions; enhancer-to-gene assignment. |
| [Expression]({{ '/guide/expression/' | relative_url }}) | RNA-seq quantifications (salmon, kallisto, RSEM, featureCounts, STAR, HTSeq, nf-core) as a matrix on the gene rows; tximport-style summarising, TMM / size factors / CPM. |
| [Architecture]({{ '/guide/architecture/' | relative_url }}) | Chromatin-contact graphs from loops and Hi-C / HiChIP contact matrices. |
| [Signal]({{ '/guide/signal/' | relative_url }}) | bigWig signal per region, TMM, heatmaps and profiles, super-enhancers. |
| [Browser]({{ '/guide/browser/' | relative_url }}) | Region figures, igv.js pages and the one-file interactive viewer. |
| [BEDPE]({{ '/guide/bedpe/' | relative_url }}) | Loops as a table, contact matrices, pair counts. |
| [Motifs]({{ '/guide/motifs/' | relative_url }}) | Motif scanning over FASTA genomes, contrasts and archetypes. |
| [Atlas]({{ '/guide/atlas/' | relative_url }}) | GIGGLE scores and enrichment against large collections of interval files (ChIP-Atlas). |

---
title: Benchmarks
layout: default
nav_order: 9
has_children: true
permalink: /benchmarks/
---

# Benchmarks
{: .no_toc }

How fast each building block is against the tools people would otherwise use,
and how close the methods genomeblocks reproduces come to their original
programs. Each section says which genomeblocks version its numbers were
measured with (2.0.0, 2.0.1 and 3.0.0). The first section compares the reproduced methods
with their original programs on real data; the second holds the other
measurements made on version 3. Every speed comparison first checks that the
tools return the same answer; timings are medians of 3–5 runs after a warm-up
unless a section says otherwise.
{: .fs-5 .fw-300 }

<p class="gb-env">Intel(R) Xeon(R) Gold 6130 CPU @ 2.10GHz · 64 cores · 811 GB RAM ·
Python 3.12.12 · synthetic hg38-shaped data (seeded) · benchmarks ran one at a time and use at
most 8 worker processes</p>

<div class="gb-tiles">
<div class="gb-tile green"><span class="tile-label">One overlap lookup</span><span class="tile-value">14 µs</span><span class="tile-ctx">on 100k peaks: 105× faster than pyranges, 383× than bioframe (genomeblocks 2.0.0)</span></div>
<div class="gb-tile green"><span class="tile-label">bigWig → heatmap matrix</span><span class="tile-value">98×</span><span class="tile-ctx">faster than deepTools computeMatrix on one core (13k vs 137 regions/s) (genomeblocks 2.0.0)</span></div>
<div class="gb-tile navy"><span class="tile-label">Motif scanning</span><span class="tile-value">182×</span><span class="tile-ctx">faster than MEME FIMO, 259× faster than Biopython (genomeblocks 2.0.0)</span></div>
<div class="gb-tile purple"><span class="tile-label">Hi-C pair counting</span><span class="tile-value">1.6M/s</span><span class="tile-ctx">read pairs into 50 kb windows: 2.9× the rate of cooler cload (genomeblocks 2.0.0)</span></div>
<div class="gb-tile navy"><span class="tile-label">to_genes vs tximport</span><span class="tile-value">max |Δ| 1.2e-9</span><span class="tile-ctx">same gene counts as summarizeToGene at 210,070 transcripts × 96 samples; 1.8 s against 3.0 s in R (genomeblocks 3.0.0)</span></div>
<div class="gb-tile green"><span class="tile-label">Reading quant.sf</span><span class="tile-value">2.2×</span><span class="tile-ctx">faster than tximport's readr path for 96 files, same numbers (genomeblocks 3.0.0)</span></div>
<div class="gb-tile navy"><span class="tile-label">TMM factors</span><span class="tile-value">max |Δ| 4.4e-16</span><span class="tile-ctx">against edgeR at 60,000 genes × 96 samples (genomeblocks 3.0.0)</span></div>
<div class="gb-tile purple"><span class="tile-label">HiChIP loops vs FitHiChIP</span><span class="tile-value">131×</span><span class="tile-ctx">synthetic cooler: 2.5 s vs 5.4 min, same loops (genomeblocks 2.0.1)</span></div>
<div class="gb-tile purple"><span class="tile-label">HiChIP loops vs MAPS</span><span class="tile-value">10×</span><span class="tile-ctx">synthetic pairs: 4.7 s vs 49 s, same loops (genomeblocks 2.0.1)</span></div>
<div class="gb-tile purple"><span class="tile-label">Hi-C loops vs Mustache</span><span class="tile-value">9.1×</span><span class="tile-ctx">synthetic cooler: 8.0 s vs 73 s, same loops (genomeblocks 2.0.1)</span></div>
<div class="gb-tile purple"><span class="tile-label">Hi-C loops vs HiCCUPS</span><span class="tile-value">16×</span><span class="tile-ctx">synthetic map: 10 s vs 2.7 min, all byte-identical (genomeblocks 2.0.1)</span></div>
</div>

{: .note }
> **How does genomeblocks compare with the field?** The [Landscape]({{ '/benchmarks/landscape/' | relative_url }}) page lists every tool that does each building block's job — bedtools, GenomicRanges, pyranges, deepTools, HOMER, ChIPseeker, MEME, GIGGLE, LOLA, cooler, DESeq2, edgeR and some two hundred and seventy more — and scores the ones that run here on accuracy, scalability, stability and usability.

1. TOC
{:toc}

## Compared with the original programs on real data
{: .sec-purple #real-data }

genomeblocks reimplements several published methods. Each was compared with its original program on real, public data and the same input: the loop callers with the saved output of the original runs, GIGGLE, ROSE and the R packages run on the same files as genomeblocks. The HiChIP samples are public H3K27ac HiChIP, re-processed from the reads of the SRA runs their tables name. The table has one row per method; the subsections below give each sample, and every difference with its cause.

| method | original program | data | results: original / genomeblocks / shared | largest difference on shared results (relative unless marked) | time: original / genomeblocks | genomeblocks |
|---|---|---|---|---|---|---|
| [FitHiChIP](#real-fithichip) | FitHiChIP 11.0 (nf-core/hic) | H3K27ac HiChIP, 5 samples: mammary progenitors, cardiomyocytes, mouse ES cells, GM12878, K562 | loops 3,049,937 / 3,049,937 / 3,049,937; merged loops 1,203,324 / 1,203,324 / 1,203,324 | P and q: 6.2e-7 | 22.1 min – 19.3 h / 2.9 s – 102 s | 3.0.0 |
| [MAPS](#real-maps) | MAPS (ijuric/MAPS 21222de) | H3K27ac HiChIP, 2 samples: mammary progenitors, cardiomyocytes | tested bin pairs 7,156,903 / 7,156,903 / 7,156,903; loops 62,290 / 62,290 / 62,290 | expected, P and fdr: 1.6e-10 | 53 s – 15.1 min / 16 s – 89 s | 3.0.0 |
| [Mustache](#real-mustache) | Mustache 1.3.3 (github.com/ay-lab/mustache df71aa1) | H3K27ac HiChIP, 4 runs: cardiomyocytes 10 kb, cardiomyocytes 5 kb, mammary progenitors 5 kb, GM12878 5 kb | loops 7,209 / 7,209 / 7,209; detection scales equal | FDR: 7.5e-12 | 10.5 min – 21.1 min / 1.4 s – 95 s | 3.0.0 |
| [HiCCUPS](#real-hiccups) | juicer_tools 2.13.06 `hiccups --cpu` | H3K27ac HiChIP, cardiomyocytes, 5 / 10 / 25 kb | merged loops 21,413 / 21,413 / 21,413; every pixel shared | against 32 threads: fdrBL, fdrDonut, fdrH, fdrV up to 3.3e-2; against 1 thread: fdrH up to 3.3e-2 | 35.8 min (32 threads), 17.0 h (1 thread) / 99 s – 100 s | 3.0.0 |
| [GIGGLE](#real-giggle) | GIGGLE v0.6.3 (aeda993) `search -s` | 2,113 ChIP-Atlas hg38 peak files; the AR+F and AR−F peak sets of LNCaP cells | tracks with the same overlap count: 2,083 and 2,106 of 2,113 (main chromosomes) | same table: odds ratio 0, p 2.5e-11 | one search: 150 ms – 477 ms / 50 ms – 77 ms | 3.0.0 |
| [edgeR](#real-expression) | edgeR 4.10.7, limma 3.68.5 (R 4.5.3) | 5 gene count tables: airway, pasilla, GEUVADIS salmon gene counts, macrophage gene counts (PRJEB18997), airway subset featureCounts, Chr to Length columns cut (GSE52778) | kept genes 193,155 / 193,155 / 193,155 over 18 filters | TMM 4.4e-16, log-CPM 6.2e-15 (absolute); CPM 5.8e-16 | TMM: 3.0 ms – 590 ms / 2.8 ms – 254 ms | 3.0.0 |
| [DESeq2](#real-expression) | DESeq2 1.50.2 (R 4.5.3) | the same 5 tables | 53 size factors | 1.6e-15 (absolute) | < 1 ms – 247 ms / 538 µs – 46 ms | 3.0.0 |
| [tximport](#real-expression) | tximport 1.38.2 (R 4.5.3) | 4 transcript sets: GEUVADIS salmon, GEUVADIS RSEM, GEUVADIS kallisto, macrophage salmon (PRJEB18997) | transcripts 807,073 / 807,073 / 807,073; genes 233,158 / 233,158 / 233,158 | gene counts 3.1e-14; RSEM lengths below 1 differ by tximport's rule | to_genes: 3.0 s – 3.4 s / 87 ms – 255 ms | 3.0.0 |
| [ROSE](#real-rose) | ROSE (stjude/ROSE b47150f) | H3K27ac ChIP-seq of C4-2B cells (ENCODE ENCSR279KIX); 3 runs | TSS exclusion 2,500 bp: stitched regions 19,087 / 19,051 / 18,984, super-enhancers 799 / 816 / 783; no TSS exclusion: stitched regions 24,730 / 24,730 / 24,730, super-enhancers 823 / 849 / 823 | signal: 5.6 %, median ratio 1.0027 and 1.0029 | 45.6 min – 50.6 min / 1.4 s – 3.5 s + 80 s for the bigWig | 3.0.0 |

Counts are summed over the samples. The loop callers' original times are those of the saved runs (FitHiChIP and MAPS on one core, Mustache with 4 processes, Juicer as its subsection says) and ROSE's those of runs on a shared node, so their ratio to genomeblocks' is a rough guide; GIGGLE and R ran in the same job as genomeblocks.

### FitHiChIP
{: #real-fithichip }

`gb.fithichip` against FitHiChIP 11.0 run through nf-core/hic (peak-to-all at 5 kb, q < 0.01, coverage bias, merging of nearby loops) on the same contact matrix and peaks. The FitHiChIP side is the output of the original runs, and its time their wall time on one core. FitHiChIP kept its table of every tested pair only in the K5K19 run; on the other samples the P and q of the loops are compared. The last column is the run's `IntType` setting: 3 writes the peak-to-all loops, 5 all four interaction types, of which the peak-to-all loops are compared. Counts are FitHiChIP / genomeblocks / shared.

| cells (sample) | tested pairs | loops | merged loops | P and q: largest relative difference | Spearman, q | IGV file: lines differing | merged IGV file: lines differing | FitHiChIP | genomeblocks | FitHiChIP run |
|---|---|---|---|---|---|---|---|---|---|---|
| K5+/K19+ mammary progenitor cells (K5K19; SRA [SRR22486293](https://www.ncbi.nlm.nih.gov/sra/SRR22486293), [SRR22486294](https://www.ncbi.nlm.nih.gov/sra/SRR22486294); GEO GSE219164; a small test subset of these runs) | 466,408 / 466,408 / 466,408 | 7,401 / 7,401 / 7,401 | 5,636 / 5,636 / 5,636 | 8.3e-8 | 1 | none | none | 22.1 min | 2.9 s | IntType 3 |
| iPSC-derived cardiomyocytes (CM; SRA [SRR13506162](https://www.ncbi.nlm.nih.gov/sra/SRR13506162)) | 9,593,124 (no FitHiChIP table) | 222,482 / 222,482 / 222,482 | 115,768 / 115,768 / 115,768 | 6.2e-7 | 1 − 1.1e-15 | 23 of 222,482 | 8 of 115,768 | 4.6 h | 22 s | IntType 5 (all four interaction types) |
| mouse ES cells (mESC; SRA [SRR5831479](https://www.ncbi.nlm.nih.gov/sra/SRR5831479), [SRR5831480](https://www.ncbi.nlm.nih.gov/sra/SRR5831480), [SRR5831481](https://www.ncbi.nlm.nih.gov/sra/SRR5831481), [SRR5831482](https://www.ncbi.nlm.nih.gov/sra/SRR5831482)) | 52,256,865 (no FitHiChIP table) | 482,351 / 482,351 / 482,351 | 244,760 / 244,760 / 244,760 | 1.9e-9 | 1 − 4.4e-16 | 3 of 482,351 | none | 14.8 h | 102 s | IntType 5 (all four interaction types) |
| GM12878 lymphoblastoid cells (GM12878; SRA [SRR5831489](https://www.ncbi.nlm.nih.gov/sra/SRR5831489), [SRR5831490](https://www.ncbi.nlm.nih.gov/sra/SRR5831490)) | 36,178,586 (no FitHiChIP table) | 1,115,590 / 1,115,590 / 1,115,590 | 398,112 / 398,112 / 398,112 | 2.9e-8 | 1 − 2.2e-16 | 7 of 1,115,590 | 1 of 398,112 | 16.8 h | 74 s | IntType 5 (all four interaction types) |
| K562 cells (K562; SRA [SRR5831491](https://www.ncbi.nlm.nih.gov/sra/SRR5831491), [SRR5831492](https://www.ncbi.nlm.nih.gov/sra/SRR5831492), [SRR5831493](https://www.ncbi.nlm.nih.gov/sra/SRR5831493)) | 33,197,566 (no FitHiChIP table) | 1,222,113 / 1,222,113 / 1,222,113 | 439,048 / 439,048 / 439,048 | 1.1e-7 | 1 − 6.7e-16 | 12 of 1,222,113 | 2 of 439,048 | 19.3 h | 67 s | IntType 5 (all four interaction types) |

What differs, and why:

- **The last digit of −log10 q.** Most differing lines print −log10 q one unit apart in its last digit. The distance spline and the bias regression give expected counts that differ by floating-point rounding; far out in the binomial tail this becomes the difference in P and q shown above, and a printed value that sits on a rounding boundary moves by one digit. Neither side is wrong.
- **The cut last bin of a chromosome.** The other differing IGV lines are loops on the last bin of chrM, which the chromosome end cuts to an odd width, so its midpoint ends in .5. FitHiChIP writes that midpoint (`15783.5 15785.5`); version 3 writes the integer centre `(start + end) // 2` (`15783 15785`), so that every coordinate it writes is an integer. This is the design of version 3, not a defect; the loops are the same.

### MAPS
{: #real-maps }

`gb.maps` against MAPS (github.com/ijuric/MAPS at commit 21222de, with the VGAM version in the last column for the regression) on the same pairs and peaks. MAPS's time is MAPS.py, the regression and the formatting on the per-chromosome files feather writes from the same pairs; genomeblocks' time includes reading the pairs file. Counts are MAPS / genomeblocks / shared.

| cells (sample) | tested bin pairs | same row order and counts | calls | loops | expected / P / fdr: largest relative difference | Spearman, P | BEDPE lines differing | MAPS | genomeblocks | MAPS run |
|---|---|---|---|---|---|---|---|---|---|---|
| K5+/K19+ mammary progenitor cells (K5K19; SRA [SRR22486293](https://www.ncbi.nlm.nih.gov/sra/SRR22486293), [SRR22486294](https://www.ncbi.nlm.nih.gov/sra/SRR22486294); GEO GSE219164; a small test subset of these runs) | 352,678 / 352,678 / 352,678 | yes | 677 / 677 / 677 | 396 / 396 / 396 | 2.2e-14 / 7.9e-14 / 7.9e-14 | 1 | 297 of 396; 0 beyond the fdr digits | 53 s | 16 s | MAPS with VGAM 1.1-2 |
| iPSC-derived cardiomyocytes (CM; SRA [SRR13506162](https://www.ncbi.nlm.nih.gov/sra/SRR13506162)) | 6,804,225 / 6,804,225 / 6,804,225 | yes | 69,814 / 69,814 / 69,814 | 61,894 / 61,894 / 61,894 | 4.7e-11 / 1.6e-10 / 1.1e-12 | 1 − 2.0e-15 | 47,137 of 61,894; 7 beyond the fdr digits | 15.1 min | 89 s | MAPS with VGAM 1.1-2 (1.1-14 stops on this sample) |

What differs, and why:

- **The last digits of fdr.** genomeblocks takes the Poisson tail from scipy's `pdtrc`, MAPS from R's `pgamma`; the two differ in the last digits, so the differing BEDPE lines print `fdr` differently.
- **The 15th digit of `expected`.** The lines that differ beyond the fdr digits change only the 15th significant digit of `expected`: rounding in the regression fit. Both are floating point.

### Mustache
{: #real-mustache }

`gb.mustache` against Mustache 1.3.3 (github.com/ay-lab/mustache df71aa1) on the same coolers, balanced by `cooler balance` (ICE), both with 4 processes (`mustache -p 4`); Mustache ran on numpy 1.26. The Mustache side is the output and wall time of saved runs. Counts are Mustache / genomeblocks / shared.

| cells (sample) | resolution | loops | detection scales | FDR: largest relative difference | FDR values identical to the bit | output lines differing | Mustache | genomeblocks |
|---|---|---|---|---|---|---|---|---|
| iPSC-derived cardiomyocytes (CM; SRA [SRR13506162](https://www.ncbi.nlm.nih.gov/sra/SRR13506162)) | 10 kb | 4,290 / 4,290 / 4,290 | equal | 3.0e-12 | 2,479 of 4,290 | 3,622 of 4,290 | 10.5 min | 32 s |
| iPSC-derived cardiomyocytes (CM; SRA [SRR13506162](https://www.ncbi.nlm.nih.gov/sra/SRR13506162)) | 5 kb | 760 / 760 / 760 | equal | 2.0e-12 | 535 of 760 | 450 of 760 | 20.3 min | 83 s |
| K5+/K19+ mammary progenitor cells (K5K19; SRA [SRR22486293](https://www.ncbi.nlm.nih.gov/sra/SRR22486293), [SRR22486294](https://www.ncbi.nlm.nih.gov/sra/SRR22486294); GEO GSE219164; a small test subset of these runs) | 5 kb | 0 / 0 / 0 | equal | – | – | none | 15.7 min | 1.4 s |
| GM12878 lymphoblastoid cells (GM12878; SRA [SRR5831489](https://www.ncbi.nlm.nih.gov/sra/SRR5831489), [SRR5831490](https://www.ncbi.nlm.nih.gov/sra/SRR5831490)) | 5 kb | 2,159 / 2,159 / 2,159 | equal | 7.5e-12 | 1,468 of 2,159 | 1,382 of 2,159 | 21.1 min | 95 s |

What differs, and why:

- **Benjamini–Hochberg in the last bit.** genomeblocks has one BH implementation for every caller, `stats.bh`, which computes R's `n / i · p`; Mustache uses statsmodels' `fdr_bh`, which computes `p / (i / n)`. The two round differently, so about a third of the FDR values differ in the last bit. This is by design. The differing lines of the output file differ in printed digits; every loop and every detection scale is the same.
- **The rest of the FDR difference** (the largest relative difference above) comes from numpy 2 against the numpy 1.26 Mustache ran on, and from the order in which the 2 Mb window sums are added.
- **No loops on the mammary progenitors run.** Neither program calls a loop there (small HiChIP subset: every block under Mustache's 10 000 tested pixels).

### HiCCUPS
{: #real-hiccups }

`gb.hiccups` against `juicer_tools 2.13.06 hiccups --cpu` on OpenJDK 11, on one map (iPSC-derived cardiomyocytes (CM; SRA [SRR13506162](https://www.ncbi.nlm.nih.gov/sra/SRR13506162)): CM HiChIP H3K27ac, 114M pairs) at 5, 10 and 25 kb. genomeblocks is given Juicer's SCALE vectors and expected values and runs 32 worker processes; Juicer ran with 32 threads and with 1 thread, and each run is compared with genomeblocks file by file. Counts are Juicer / genomeblocks / shared.

| Juicer run | results | columns that differ: largest relative difference | identical files | Juicer | genomeblocks |
|---|---|---|---|---|---|
| Juicer, 32 threads | merged loops 21,413 / 21,413 / 21,413; postprocessed pixels 11,811 / 15,029 / 12,616, enriched pixels 41,893 / 43,661 / 32,789 at 5 / 10 / 25 kb, all shared | `fdrBL`, `fdrDonut`, `fdrH`, `fdrV` in 7 of 7 files; up to 3.3e-2 (postprocessed 25 kb) | 0 of 7 result files; 3 of 3 threshold files | 35.8 min | 99 s (32 workers) |
| Juicer, 1 thread | merged loops 21,413 / 21,413 / 21,413; postprocessed pixels 11,811 / 15,029 / 12,616, enriched pixels 41,893 / 43,661 / 32,789 at 5 / 10 / 25 kb, all shared | `fdrH` in 2 of 7 files; up to 3.3e-2 (postprocessed 25 kb) | 5 of 7 result files (merged loops, postprocessed 5 kb, enriched 5 kb, postprocessed 10 kb, enriched 10 kb); 3 of 3 threshold files | 17.0 h | 100 s (32 workers) |

What differs, and why:

- **Juicer with several threads.** Juicer's CPU path updates its shared FDR histograms from several threads without a lock (`GPUOutputContainer.updateHistograms` is synchronized per tile), so the `fdrBL`, `fdrDonut`, `fdrH` and `fdrV` columns of a multi-threaded run lose counts and change from run to run. Every other column, every pixel and loop, and the threshold files match.
- **Printed values at 25 kb.** Against the single-thread run, the 25 kb files differ only where Juicer prints `fdrH` as `2.9E-44` and genomeblocks as `3.0E-44`: the same float32, 21 times the smallest subnormal. genomeblocks prints the shortest decimal that reads back as the same float32, the rule of Java's `Float.toString` from Java 19 on; Java 11, which Juicer ran on, prints a longer form for some subnormal values. The value is the same; only its text differs.

### GIGGLE
{: #real-giggle }

`Atlas.giggle` against GIGGLE v0.6.3 (aeda993) `search -s`, both reading the same files, sorted and compressed by GIGGLE's own `sort_bed` recipe. The tracks are 2,113 ChIP-Atlas hg38 peak-call files at q < 1e-20 (the `bed20` files): every 16th file of the collection in name order, plus the accessions named in the [enrichment example]({{ '/walkthrough/enrichment/' | relative_url }}). The queries are the AR+F and AR−F peak sets of the [AR & FOXA1 example]({{ '/walkthrough/peaks-and-sets/' | relative_url }}#defining-arf-and-arf), built from the LNCaP ChIP-Atlas files. Each pair was compared twice: with the files as published, and with tracks and queries cut to the chromosomes of the genome file genomeblocks uses, so that both programs see the same intervals. GIGGLE ran with the same genome size (3,088,286,401 bp); genomeblocks ran two-sided, and one-sided for GIGGLE's two tails. Query intervals are GIGGLE's (every row) / genomeblocks' (on the genome's chromosomes); differences are relative, on tracks below GIGGLE's floor whose 2 × 2 table is the same on both sides.

| query | files | query intervals | same overlap count | tracks that differ | same 2 × 2 table | tracks at GIGGLE's 1e-200 floor | odds ratio / p / one-sided p / score: largest relative difference | Spearman of scores: all / below the floor | one search: GIGGLE / Atlas.giggle |
|---|---|---|---|---|---|---|---|---|---|
| AR+F | as published | 2,515 / 2,438 | 125 of 2,113 | 1,988: 29 touching, 1,985 outside the genome, 1 empty file, 0 unexplained | 0 | 601 | 0 / 2.3e-11 / 2.3e-11 / 5.2e-12 (GIGGLE's table) | 0.96616 / 0.98860 | 477 ms / 76 ms |
| AR+F | main chromosomes | 2,438 / 2,438 | 2,083 of 2,113 | 30: 29 touching, 0 outside the genome, 1 empty file, 0 unexplained | 2,070 | 410 | 0 / 2.5e-11 / 2.5e-11 / 3.7e-12 | 0.98563 / 0.99997 | 444 ms / 77 ms |
| AR-F | as published | 512 / 510 | 2,048 of 2,113 | 65: 7 touching, 58 outside the genome, 0 empty file, 0 unexplained | 0 | 36 | 0 / 2.5e-11 / 2.9e-11 / 1.6e-11 (GIGGLE's table) | 0.98916 / 0.98847 | 167 ms / 50 ms |
| AR-F | main chromosomes | 510 / 510 | 2,106 of 2,113 | 7: 7 touching, 0 outside the genome, 0 empty file, 0 unexplained | 2,092 | 36 | 0 / 2.2e-11 / 3.3e-11 / 1.5e-11 | 0.99873 / 0.99865 | 150 ms / 50 ms |

Index build, as published: GIGGLE 60 s (`giggle index -s`, one thread), `Atlas.make` 5.8 s (7,501,074 intervals); main chromosomes: GIGGLE 58 s (`giggle index -s`, one thread), `Atlas.make` 5.5 s (7,418,656 intervals). GIGGLE's search time includes reading its index from disk; `Atlas.giggle` runs on an index in memory.

What differs, and why:

- **Intervals that touch.** GIGGLE indexes an interval as `[start, end + 1)` (`src/giggle_index.c`), so it reads the BED end as inclusive and counts a query interval and a track interval that touch without sharing a base: for example the query `chr15:61750346-61750585` and `chr15:61750585-61750842` in SRX1079383. genomeblocks follows the BED definition (half-open), as its specification states. GIGGLE's counts equal an independent count by the closed rule on 2,112 of 2,113 tracks, and genomeblocks' a half-open count on 2,113; the track left is the empty file below.
- **Chromosomes outside the genome.** genomeblocks drops rows on chromosomes missing from `chrom_sizes`, with a warning; GIGGLE indexes and counts every row (and strips a leading `chr`, where genomeblocks raises a `ValueError` naming both styles). In the files as published 82,418 track rows in 2,058 tracks, and 77 rows of the AR+F query, lie on unplaced or alternative contigs. They change the counts, the track sizes and the query's mean length (317.55 against 310.33 bp), so no 2 × 2 table is the same; there, GIGGLE's own tables were put through genomeblocks' statistics. On the main chromosomes these differences vanish.
- **GIGGLE's floor.** GIGGLE stops the probability of the observed table at 1e-200 (`src/kfunc.c`), so the p-value of a strongly enriched track stays near 1e-202 and its score saturates (at most 2,847 here); among such tracks its order follows the odds ratio. For example SRX2545040 AR LNCAP has a point probability of 10^-5,793: GIGGLE prints p = 8.5e-202 and score 2,558, genomeblocks gives log10 p = -5,793 and score 73,695. genomeblocks keeps the published definition, log2 odds ratio × −log10 p, computed in log space. This is why the rank correlation of the scores is lower over all tracks than below the floor, and why the top 20 differ.
- **A GIGGLE defect: empty files.** In a sorted bulk index (`giggle index -s`) the return value of the first read of a file is ignored (`giggle_bulk_insert_prime_pqs`), so an empty file gets the first interval of the file before it: GIGGLE gives all 14 empty files a size of 1, and SRX1272813 an overlap with AR+F. genomeblocks gives 0 intervals and 0 overlaps.
- **Floating point.** On the same table the p-values and scores differ in about the 11th digit. GIGGLE prints 17 significant digits; its long-double sums are what limit the agreement: for the largest difference (SRX7785396), an exact computation at 60 digits puts genomeblocks closer to the exact p-value than GIGGLE.

### Expression: edgeR, DESeq2, tximport
{: #real-expression }

`Expression` against R 4.5.3 with edgeR 4.10.7, limma 3.68.5, DESeq2 1.50.2 and tximport 1.38.2, both sides reading the same files. TMM was compared with its default, every `ref=`, the trims (0.2, 0.1) and (0.4, 0), and `lib_size=`; DESeq2 size factors with `estimateSizeFactorsForMatrix`, and with `estimateSizeFactors` on a `DESeqDataSet` for integer counts; CPM and log-CPM raw and TMM-normalised with priors 0.5, 2 and 5; `filter_by_expr` with and without `group`, with normalised library sizes and with other cut-offs. Transcript sets were read against `tximport(txOut=TRUE)`, and `to_genes` compared with `summarizeToGene` under each `countsFromAbundance` rule; `Expression.make(files, genes=G, how=...)` gives the same arrays as `to_genes`. The numbers were measured after two fixes in 3.0.0: library sizes are summed as R's `colSums` sums them, and a featureCounts table is recognised by its header. The data:

- **airway**: Bioconductor airway 1.30.0: airway smooth muscle cells, 4 donors x dexamethasone / untreated (GEO GSE52778), gene counts (Ensembl GRCh37.75)
- **pasilla**: Bioconductor pasilla 1.38.0: Drosophila S2-DRSC cells, pasilla knock-down / untreated (GEO GSE18508), gene counts
- **GEUVADIS salmon gene counts**: Bioconductor tximportData 1.38.0: 6 GEUVADIS lymphoblastoid samples (E-GEUV-1), salmon 0.8.2 counts summed per gene by tximport with the package's GENCODE v27 tx2gene (non-integer counts), one population, no groups
- **macrophage gene counts (PRJEB18997)**: Bioconductor macrophage 1.26.0 (Alasoo et al. 2018, ENA PRJEB18997): human iPSC-derived macrophages, 6 donors x 4 conditions (naive, IFNg, SL1344, IFNg + SL1344), salmon 0.12.0 counts summarised per gene by tximeta (the package's gse object, GENCODE v29), non-integer
- **airway subset featureCounts, Chr to Length columns cut (GSE52778)**: featureCounts (subread 2.1.1, -p \-\-countReadPairs) on the 8 subset BAMs and the GRCh37.75 subset GTF of Bioconductor airway 1.30.0 (GEO GSE52778), then cut -f1,7- keeping the '# Program:featureCounts' line: a table of ids and counts that has to be read as a plain matrix
- **GEUVADIS salmon**: Bioconductor tximportData 1.38.0: 6 GEUVADIS lymphoblastoid samples (ArrayExpress E-GEUV-1, ERR188021 ...), salmon 0.8.2 quant.sf, GENCODE v27
- **GEUVADIS RSEM**: Bioconductor tximportData 1.38.0: the same 6 GEUVADIS samples, RSEM isoforms.results, GENCODE v27
- **GEUVADIS kallisto**: Bioconductor tximportData 1.38.0: the same 6 GEUVADIS samples, kallisto abundance.tsv (GENCODE '\|' headers), GENCODE v27
- **macrophage salmon (PRJEB18997)**: Bioconductor macrophage 1.26.0 (ENA PRJEB18997): the 24 salmon 0.12.0 quant.sf files (GENCODE v29 index, 20 Gibbs samples, dropped), with the package's GENCODE v29 GTF


| gene counts | genes × samples | TMM: largest absolute difference | size factors: largest absolute | CPM: largest relative | log-CPM: largest absolute | kept-gene sets | TMM: R / genomeblocks |
|---|---|---|---|---|---|---|---|
| airway | 63,677 × 8 | 2.2e-16 (12 variants) | 7.8e-16 | 2.2e-16 | 5.3e-15 | identical (14,224 / 15,956 / 15,926 / 17,644 genes) | 200 ms / 73 ms |
| pasilla | 14,599 × 7 | 0 (11 variants) | 1.6e-15 | 2.2e-16 | 5.3e-15 | identical (7,416 / 7,925 / 7,919 / 8,536 genes) | 57 ms / 25 ms |
| GEUVADIS salmon gene counts | 58,288 × 6 | 2.2e-16 (10 variants) | 7.8e-16 | 4.4e-16 | 5.3e-15 | identical (13,781 / 14,008 genes) | 166 ms / 62 ms |
| macrophage gene counts (PRJEB18997) | 58,294 × 24 | 4.4e-16 (28 variants) | 1.3e-15 | 5.8e-16 | 6.2e-15 | identical (13,702 / 17,739 / 17,717 / 20,631 genes) | 590 ms / 254 ms |
| airway subset featureCounts, Chr to Length columns cut (GSE52778) | 20 × 8 | 2.2e-16 (12 variants) | 1.1e-15 | 2.2e-16 | 3.6e-15 | identical (7 / 8 / 8 / 8 genes) | 3.0 ms / 2.8 ms |

| transcript set | transcripts | transcript counts / abundance: largest relative | genes | gene counts, three rules: largest relative | gene abundance | gene length | to_genes: R / genomeblocks |
|---|---|---|---|---|---|---|---|
| GEUVADIS salmon | 200,401 / 200,401 / 200,401 | 0 / 0 | 58,288 / 58,288 / 58,288 | 1.3e-14 | 0 | 1.9e-15 | 3.0 s / 88 ms |
| GEUVADIS RSEM | 200,401 / 200,401 / 200,401 | 0 / 0 | 58,288 / 58,288 / 58,288 | 3.1e-14 | 6.4e-16 | 34,236 cells by tximport's rule; 3.5e-15 with it | 3.0 s / 87 ms |
| GEUVADIS kallisto | 200,401 / 200,401 / 200,401 | 0 / 0 | 58,288 / 58,288 / 58,288 | 1.0e-14 | 0 | 2.0e-15 | 3.4 s / 89 ms |
| macrophage salmon (PRJEB18997) | 205,870 / 205,870 / 205,870 | 0 / 0 | 58,294 / 58,294 / 58,294 | 1.6e-14 | 0 | 2.0e-15 | 3.3 s / 255 ms |

What differs, and why:

- **RSEM effective lengths below 1** (GEUVADIS RSEM). tximport raises them to 1 for `type="rsem"`, a rule of its importer; genomeblocks keeps the file's 0, as its specification says. 39,863 transcript cells and 34,236 gene-length cells differ by this; counts and abundances do not. With tximport's rule applied on the genomeblocks side, every difference is rounding.
- **Reading GEUVADIS salmon gene counts.** R's `read.delim` misrounds 3 of the 349,728 decimals of this non-integer table by one unit in the last place, where genomeblocks reads the correctly rounded values; the comparisons on this table use R's matrix.
- **airway subset featureCounts, Chr to Length columns cut (GSE52778).** A featureCounts table cut to its ids and counts, with featureCounts' `# Program:` line kept, is the layout the two fixes of 2026-11-23 made readable: genomeblocks now reads it as a matrix of 8 samples, the same matrix R reads, and every result on it agrees with R as on the other tables.
- **Not compared.** edgeR's other normalisation methods (TMMwsp, RLE, upperquartile) have no counterpart in genomeblocks; `estimateSizeFactors` on a `DESeqDataSet` needs integer counts and was skipped for GEUVADIS salmon gene counts, macrophage gene counts (PRJEB18997).

### ROSE
{: #real-rose }

`se.call_se` against ROSE (stjude/ROSE b47150f), run unmodified with Python 3.12.12, samtools 1.22.1 and R 4.4.3, on one public sample: ENCODE ENCSR279KIX (C4-2B H3K27ac ChIP-seq) replicate 1: alignments ENCFF743JLF, pseudoreplicated peaks ENCFF553YTG, control ENCSR585FQO replicate 1 ENCFF629MMX. ROSE read the BAM files (46,748,040 paired-end 100 bp reads in the ChIP) and the UCSC hg38 refGene table (88,819 transcripts); genomeblocks read the same table with `Genes.make_ucsc(keep_alt_contigs=True)` and a bigWig made from the same BAM with `bam_to_bigwig(bam, bw, bin_size=1, extend=300, normalize='CPM')` (ROSE extends each read by 200 bp past its length). Both stitched the 47,606 peaks at 12.5 kb. ROSE's signal of a region is the per-base count of extended reads, without the bases covered by only one read, summed over the bases strictly inside the region and divided by the mapped reads in millions; genomeblocks' score is the sum of the CPM bigWig over the region. Both are reads per million × bases, so their ratio is near 1 rather than a fixed scale. Counts are ROSE / genomeblocks / shared; the cutoff is ROSE's and the lowest super-enhancer score of genomeblocks; times are ROSE to its ranked table and `call_se` on the bigWig.

| run | stitched regions | signal: Pearson; Spearman | ROSE ÷ genomeblocks: min / median / max | largest relative / absolute difference | largest rank shift; top 100 shared | cutoff: ROSE / genomeblocks | super-enhancers | Jaccard: regions / base pairs | time: ROSE / genomeblocks |
|---|---|---|---|---|---|---|---|---|---|
| TSS exclusion 2,500 bp: `-s 12500 -t 2500` | 19,087 / 19,051 / 18,984 | 0.9999997; 0.9999972 | 0.9441 / 1.0027 / 1.0043 | 5.6 % / 1,353 | 366; 100 | 26,697.7 / 26,260.1 | 799 / 816 / 783 | 0.941 / 0.962 | 45.6 min / 3.5 s |
| no TSS exclusion: `-s 12500 -t 0` | 24,730 / 24,730 / 24,730 | 0.9999997; 0.9999984 | 0.9441 / 1.0029 / 1.0054 | 5.6 % / 1,826 | 290; 100 | 34,264.2 / 33,691.9 | 823 / 849 / 823 | 0.969 / 0.979 | 50.5 min / 1.4 s |
| ROSE's control (`-c`): `-s 12500 -t 2500 -c <control>` | 19,087 / 19,051 / 18,984 | 0.9922121; 0.9346578 | 0.0002 / 0.6903 / 1.0031 | 100 % / 52,141 | 17,231; 93 | 21,402.0 / 26,260.1 | 823 / 816 / 756 | 0.856 / 0.893 | 50.6 min / 3.5 s |

What differs, and why:

- **TSS exclusion: how ROSE stores TSS windows.** The stitching rule is the same (a gap of at most 12,500 bp joins two peaks), so without TSS exclusion both sides give the same 24,730 regions. With it, 170 regions differ (103 only in ROSE's output, 67 only in genomeblocks'), all from the way ROSE stores TSS windows: it keeps one window per position and strand, under the first gene it meets, so genes that share a TSS count once (HOXC4, HOXC5 and HOXC6 start at chr12:54,016,887); it keeps only the first row of a repeated transcript ID (NR_004400, the RNU1 genes, sits at 9 places, and ROSE uses only the copy at chr1:16,514,121); and it compares a 0-based `txStart` with peak coordinates read as closed intervals, so a peak that ends exactly 2,500 bases after a TSS stays in. genomeblocks counts distinct genes, as ROSE's own comment describes. A numpy replay of ROSE's rules gives ROSE's 19,087 regions exactly; switching one habit at a time to the genomeblocks rule: counting every gene at a shared TSS: 17 regions differ from ROSE's and 153 from genomeblocks'; also every row of a repeated transcript ID: 165 regions differ from ROSE's and 5 from genomeblocks'; also 0-based half-open windows: 170 regions differ from ROSE's and 0 from genomeblocks'.
- **Signal.** A recount of 320 regions base by base from the BAM reproduces ROSE's numbers within 2.2e-16 and genomeblocks' within 3.1e-8 (the bigWig stores float32). Switching from ROSE's rules to genomeblocks' one at a time: the extra base ROSE gives each extended read, median ratio 0.9968 (the offset of the median ratio in the table); dropping the bases covered by only one read, up to 5.8 % in weak regions (the largest difference and the rank shifts); counting the bases [start, end) instead of start < x < end, median ratio 1.0002, up to 0.18 %; the read model (aligned span instead of read length, spliced and filtered reads), up to 0.12 %; ROSE's rounding of the density to 4 decimals, up to 0.05 %; and its rounded reads-per-million figure, ratio 0.999999.
- **The knee.** Both sides use the published rule, the point where a line of slope 1 touches the ranked curve. ROSE finds it with R's `optimize` on the raw curve; genomeblocks takes the first point where the smoothed slope reaches 1. Each rule was also run on the other side's scores: with TSS exclusion of 2,500 bp, ROSE's rule on genomeblocks' scores gives 790 SEs (ROSE itself 799) and genomeblocks' knee on ROSE's signal gives 808; of genomeblocks' 33 extra SEs, 26 are ROSE's ranks 800–830 and 7 are regions ROSE does not have, and the 16 SEs only ROSE calls are all regions genomeblocks splits under the TSS rules; without TSS exclusion, ROSE's rule on genomeblocks' scores gives 823 SEs (ROSE itself 823) and genomeblocks' knee on ROSE's signal gives 848; of genomeblocks' 26 extra SEs, 26 are ROSE's ranks 824–850. On this sample genomeblocks' knee calls 1.1 % to 3.2 % more super-enhancers than the exact tangent on the same signal. `optimize` itself can stop slightly off the exact minimum: 823 SEs instead of 822 (without TSS exclusion), 823 SEs instead of 820 (in the control run).
- **ROSE's control.** With `-c`, ROSE subtracts the control's signal from each region; genomeblocks has no control subtraction, so this run measures ROSE's `-c` option, not a difference in method. ROSE's signal is 0.69 of genomeblocks' at the median, 197 regions reach 0, the ranks move by up to 17,231 places, and 93 of the top 100 regions are shared.
- **Not compared.** ROSE's gene assignment (`ROSE_geneMapper.py`), which runs after the ranked table: the ROSE runs were stopped once every super-enhancer output was written, so ROSE's time here is to its ranked table. That time includes mapping every constituent peak, which ROSE does not use, and its 5-minute polling, and the three runs shared one node with 4 CPUs each.

## Version 3
{: .sec-green #version-3 }

These numbers were measured on the version 3 code with the scripts named in the last column, on the machine above, in one process. The interval tables are the benchmark peaks, MboI fragments of hg38 and a GENCODE annotation; the times are medians of 3–5 runs after a warm-up.

| block | operation | data | time | script |
|---|---|---|---|---|
| interval kernels | overlap pairs | 1M × 1M benchmark peaks: 1,557,455 pairs | 206 ms (forms kept: 184 ms) | `bench_intervals.py` |
| interval kernels | overlap pairs | 1M × 1M rows of 1 kb - 2.4 Mb: 27,009,458 pairs | 674 ms (forms kept: 657 ms) | `bench_intervals.py` |
| interval kernels | overlap pairs | 10M × 10M short peaks: 31,549,562 pairs | 2.9 s (forms kept: 2.6 s) | `bench_intervals.py` |
| interval kernels | one window lookup | 5,000 bp on 1M peaks (median) | 8.4 µs | `bench_intervals.py` |
| interval kernels | one window lookup | 600,000 bp on 1M peaks (median) | 17 µs | `bench_intervals.py` |
| Loci | constructor, rows in genome order | 999,990 rows | 35 ms | `bench_loci_api.py` |
| Loci | overlap_pairs | 999,990 × 999,995 rows | 195 ms (first call: 217 ms) | `bench_loci_api.py` |
| Loci | nearest | 999,990 × 999,995 rows | 148 ms (first call: 198 ms) | `bench_loci_api.py` |
| Loci | overlap_pairs | 999,990 × 7,138,168 rows | 127 ms (first call: 231 ms) | `bench_loci_api.py` |
| Loci | overlap_rows, 5 kb window as a Locus | 999,990 rows | 9.9 µs per query | `bench_loci_api.py` |
| Atlas | index build from the columns | 500 tracks, 7,704,965 intervals | 851 ms | `bench_atlas_index.py` |
| Atlas | Atlas.giggle | 20,000-interval query, 354,268 pairs | 65 ms | `bench_atlas_index.py` |
| Atlas | pair counts (layer kernel) | 20,000-interval query, 354,268 pairs | 24 ms | `bench_atlas_index.py` |
| signal | signal(), 200 bins (native path) | 10,000 regions × 6,000 bp, one bigWig | 639 ms (64 µs per region) | `bench_signal_cube.py` |
| signal | signal(), 201 bins (per-base path) | 10,000 regions × 6,000 bp, one bigWig | 1.7 s (173 µs per region) | `bench_signal_cube.py` |
| Genes | Genes.make | gencode.v38.basic.annotation.gtf: 60,649 genes, 111,832 transcripts, 1,580,709 feature records | 1.5 s | `bench_genes_api.py` |
| Genes | promoters(1000) | 111,391 rows | 4.3 ms | `bench_genes_api.py` |
| Genes | annot (first build) |  | 158 ms | `bench_genes_api.py` |
| Genes | labels(peaks, r=1000) | 999,990 rows | 154 ms | `bench_genes_api.py` |
| Genes | annotations(peaks, r=1000) | 999,990 rows | 184 ms | `bench_genes_api.py` |
| Genes | nearest(peaks) | 999,990 rows | 213 ms | `bench_genes_api.py` |

## Loci
{: .sec-green #loci }

Measured with genomeblocks 2.0.0.

A single overlap query against a table that keeps its lookup structure is the cost of every interactive question ("what overlaps this peak?"): **14 µs** per lookup with genomeblocks, against 1.5 ms for pyranges, which has to slice a dataframe per call.

<figure class="gb-fig gb-chart"><div class="gb-fig-body">
<svg class="gbc" viewBox="0 0 880 154" role="img" aria-label="Single overlap query latency" xmlns="http://www.w3.org/2000/svg">
<line class="grid" x1="300.0" y1="8" x2="300.0" y2="128"/>
<text class="tick" x="300.0" y="144" text-anchor="middle">1 µs</text>
<line class="grid" x1="421.0" y1="8" x2="421.0" y2="128"/>
<text class="tick" x="421.0" y="144" text-anchor="middle">10 µs</text>
<line class="grid" x1="542.0" y1="8" x2="542.0" y2="128"/>
<text class="tick" x="542.0" y="144" text-anchor="middle">100 µs</text>
<line class="grid" x1="663.0" y1="8" x2="663.0" y2="128"/>
<text class="tick" x="663.0" y="144" text-anchor="middle">1 ms</text>
<line class="grid" x1="784.0" y1="8" x2="784.0" y2="128"/>
<text class="tick" x="784.0" y="144" text-anchor="middle">10 ms</text>
<g class="row"><title>intervaltree: 10 µs · per query, 100k peaks</title>
<rect class="hit" x="0" y="8.0" width="880" height="28"/>
<line class="rowline" x1="300" y1="22.0" x2="784" y2="22.0"/>
<text class="lab" x="286" y="26.0" text-anchor="end">intervaltree</text>
<circle class="dot" cx="422.4" cy="22.0" r="5.5"/>
<text class="val" x="433.4" y="26.0">10 µs</text>
</g>
<g class="row gb green"><title>genomeblocks: 14 µs · per query, 100k peaks</title>
<rect class="hit" x="0" y="36.0" width="880" height="28"/>
<line class="rowline" x1="300" y1="50.0" x2="784" y2="50.0"/>
<text class="lab" x="286" y="54.0" text-anchor="end">genomeblocks</text>
<circle class="dot" cx="438.8" cy="50.0" r="5.5"/>
<text class="val" x="449.8" y="54.0">14 µs</text>
</g>
<g class="row"><title>pyranges: 1.5 ms · per query, 100k peaks</title>
<rect class="hit" x="0" y="64.0" width="880" height="28"/>
<line class="rowline" x1="300" y1="78.0" x2="784" y2="78.0"/>
<text class="lab" x="286" y="82.0" text-anchor="end">pyranges</text>
<circle class="dot" cx="683.5" cy="78.0" r="5.5"/>
<text class="val" x="694.5" y="82.0">1.5 ms</text>
</g>
<g class="row"><title>bioframe: 5.4 ms · per query, 100k peaks</title>
<rect class="hit" x="0" y="92.0" width="880" height="28"/>
<line class="rowline" x1="300" y1="106.0" x2="784" y2="106.0"/>
<text class="lab" x="286" y="110.0" text-anchor="end">bioframe</text>
<circle class="dot" cx="751.3" cy="106.0" r="5.5"/>
<text class="val" x="762.3" y="110.0">5.4 ms</text>
</g>
</svg>
</div><figcaption><strong>One overlap lookup</strong> against 100,000 peaks (median per query; log scale).</figcaption></figure>

<figure class="gb-fig gb-chart"><div class="gb-fig-body">
<svg class="gbc" viewBox="0 0 880 154" role="img" aria-label="A &amp; B at 1,000,000 intervals" xmlns="http://www.w3.org/2000/svg">
<line class="grid" x1="300.0" y1="8" x2="300.0" y2="128"/>
<text class="tick" x="300.0" y="144" text-anchor="middle">10 ms</text>
<line class="grid" x1="461.3" y1="8" x2="461.3" y2="128"/>
<text class="tick" x="461.3" y="144" text-anchor="middle">100 ms</text>
<line class="grid" x1="622.7" y1="8" x2="622.7" y2="128"/>
<text class="tick" x="622.7" y="144" text-anchor="middle">1 s</text>
<line class="grid" x1="784.0" y1="8" x2="784.0" y2="128"/>
<text class="tick" x="784.0" y="144" text-anchor="middle">10 s</text>
<g class="row gb green"><title>genomeblocks: 87 ms · n = 1,000,000</title>
<rect class="hit" x="0" y="8.0" width="880" height="28"/>
<line class="rowline" x1="300" y1="22.0" x2="784" y2="22.0"/>
<text class="lab" x="286" y="26.0" text-anchor="end">genomeblocks</text>
<circle class="dot" cx="451.6" cy="22.0" r="5.5"/>
<text class="val" x="462.6" y="26.0">87 ms</text>
</g>
<g class="row"><title>pyranges: 336 ms · n = 1,000,000</title>
<rect class="hit" x="0" y="36.0" width="880" height="28"/>
<line class="rowline" x1="300" y1="50.0" x2="784" y2="50.0"/>
<text class="lab" x="286" y="54.0" text-anchor="end">pyranges</text>
<circle class="dot" cx="546.2" cy="50.0" r="5.5"/>
<text class="val" x="557.2" y="54.0">336 ms</text>
</g>
<g class="row"><title>bioframe: 1.0 s · n = 1,000,000</title>
<rect class="hit" x="0" y="64.0" width="880" height="28"/>
<line class="rowline" x1="300" y1="78.0" x2="784" y2="78.0"/>
<text class="lab" x="286" y="82.0" text-anchor="end">bioframe</text>
<circle class="dot" cx="623.7" cy="78.0" r="5.5"/>
<text class="val" x="634.7" y="82.0">1.0 s</text>
</g>
<g class="row"><title>bedtools (CLI): 1.8 s · n = 1,000,000</title>
<rect class="hit" x="0" y="92.0" width="880" height="28"/>
<line class="rowline" x1="300" y1="106.0" x2="784" y2="106.0"/>
<text class="lab" x="286" y="110.0" text-anchor="end">bedtools (CLI)</text>
<circle class="dot" cx="665.4" cy="106.0" r="5.5"/>
<text class="val" x="676.4" y="110.0">1.8 s</text>
</g>
</svg>
</div><figcaption><strong>A &amp; B</strong> on 1M intervals per set (rows of A overlapping B); every engine returns the same rows.</figcaption></figure>

<figure class="gb-fig gb-chart"><div class="gb-fig-body">
<svg class="gbc" viewBox="0 0 880 154" role="img" aria-label="merge at 1,000,000 intervals" xmlns="http://www.w3.org/2000/svg">
<line class="grid" x1="300.0" y1="8" x2="300.0" y2="128"/>
<text class="tick" x="300.0" y="144" text-anchor="middle">10 ms</text>
<line class="grid" x1="461.3" y1="8" x2="461.3" y2="128"/>
<text class="tick" x="461.3" y="144" text-anchor="middle">100 ms</text>
<line class="grid" x1="622.7" y1="8" x2="622.7" y2="128"/>
<text class="tick" x="622.7" y="144" text-anchor="middle">1 s</text>
<line class="grid" x1="784.0" y1="8" x2="784.0" y2="128"/>
<text class="tick" x="784.0" y="144" text-anchor="middle">10 s</text>
<g class="row gb green"><title>genomeblocks: 135 ms · n = 1,000,000</title>
<rect class="hit" x="0" y="8.0" width="880" height="28"/>
<line class="rowline" x1="300" y1="22.0" x2="784" y2="22.0"/>
<text class="lab" x="286" y="26.0" text-anchor="end">genomeblocks</text>
<circle class="dot" cx="482.5" cy="22.0" r="5.5"/>
<text class="val" x="493.5" y="26.0">135 ms</text>
</g>
<g class="row"><title>pyranges: 164 ms · n = 1,000,000</title>
<rect class="hit" x="0" y="36.0" width="880" height="28"/>
<line class="rowline" x1="300" y1="50.0" x2="784" y2="50.0"/>
<text class="lab" x="286" y="54.0" text-anchor="end">pyranges</text>
<circle class="dot" cx="495.8" cy="50.0" r="5.5"/>
<text class="val" x="506.8" y="54.0">164 ms</text>
</g>
<g class="row"><title>bioframe: 699 ms · n = 1,000,000</title>
<rect class="hit" x="0" y="64.0" width="880" height="28"/>
<line class="rowline" x1="300" y1="78.0" x2="784" y2="78.0"/>
<text class="lab" x="286" y="82.0" text-anchor="end">bioframe</text>
<circle class="dot" cx="597.6" cy="78.0" r="5.5"/>
<text class="val" x="608.6" y="82.0">699 ms</text>
</g>
<g class="row"><title>bedtools (CLI): 5.1 s · n = 1,000,000</title>
<rect class="hit" x="0" y="92.0" width="880" height="28"/>
<line class="rowline" x1="300" y1="106.0" x2="784" y2="106.0"/>
<text class="lab" x="286" y="110.0" text-anchor="end">bedtools (CLI)</text>
<circle class="dot" cx="736.4" cy="106.0" r="5.5"/>
<text class="val" x="747.4" y="110.0">5.1 s</text>
</g>
</svg>
</div><figcaption><strong>merge</strong> on 1M intervals per set (sort + merge of A ∪ B); every engine returns the same rows.</figcaption></figure>

On whole-set operations at 1M intervals genomeblocks does `A & B` in 87 ms and `merge` in 135 ms, against 336 ms and 164 ms for pyranges.

<details class="gb-table"><summary>All Loci timings</summary><table><thead><tr><th>op</th><th>engine</th><th>n = 1k</th><th>n = 10k</th><th>n = 100k</th><th>n = 1M</th></tr></thead><tbody><tr><td>intersect</td><td>genomeblocks</td><td>268 µs</td><td>901 µs</td><td>7.4 ms</td><td>87 ms</td></tr><tr><td>intersect</td><td>pyranges</td><td>49 ms</td><td>44 ms</td><td>62 ms</td><td>336 ms</td></tr><tr><td>intersect</td><td>bioframe</td><td>7.3 ms</td><td>12 ms</td><td>61 ms</td><td>1.0 s</td></tr><tr><td>intersect</td><td>bedtools (CLI)</td><td>16 ms</td><td>36 ms</td><td>169 ms</td><td>1.8 s</td></tr><tr><td>intersect</td><td>intervaltree</td><td>24 ms</td><td>464 ms</td><td>22 s</td><td>–</td></tr><tr><td>intersect</td><td>naive double loop</td><td>36 ms</td><td>2.2 s</td><td>–</td><td>–</td></tr><tr><td>merge</td><td>genomeblocks</td><td>366 µs</td><td>2.0 ms</td><td>18 ms</td><td>135 ms</td></tr><tr><td>merge</td><td>pyranges</td><td>28 ms</td><td>30 ms</td><td>52 ms</td><td>164 ms</td></tr><tr><td>merge</td><td>bioframe</td><td>16 ms</td><td>23 ms</td><td>102 ms</td><td>699 ms</td></tr><tr><td>merge</td><td>bedtools (CLI)</td><td>27 ms</td><td>92 ms</td><td>543 ms</td><td>5.1 s</td></tr><tr><td>make</td><td>genomeblocks</td><td>2.2 ms</td><td>6.6 ms</td><td>56 ms</td><td>394 ms</td></tr><tr><td>make</td><td>pyranges</td><td>5.7 ms</td><td>13 ms</td><td>91 ms</td><td>928 ms</td></tr><tr><td>make</td><td>pandas.read_csv</td><td>1.5 ms</td><td>4.2 ms</td><td>29 ms</td><td>253 ms</td></tr></tbody></table></details>

## Signal
{: .sec-green #signal }

Measured with genomeblocks 2.0.0.

Filling a heatmap matrix (200 bins, ±3 kb) is one native call per region and track: **13k regions/s** on one core, 98× deepTools `computeMatrix` and 386× pyBigWig's binned `stats()`. Every engine returns the same matrix (deepTools differs only at bin edges, r ≥ 0.99).

<figure class="gb-fig gb-chart"><div class="gb-fig-body">
<svg class="gbc" viewBox="0 0 880 210" role="img" aria-label="Regions per second, one core" xmlns="http://www.w3.org/2000/svg">
<line class="grid" x1="300.0" y1="8" x2="300.0" y2="184"/>
<text class="tick" x="300.0" y="200" text-anchor="middle">10</text>
<line class="grid" x1="421.0" y1="8" x2="421.0" y2="184"/>
<text class="tick" x="421.0" y="200" text-anchor="middle">100</text>
<line class="grid" x1="542.0" y1="8" x2="542.0" y2="184"/>
<text class="tick" x="542.0" y="200" text-anchor="middle">1k</text>
<line class="grid" x1="663.0" y1="8" x2="663.0" y2="184"/>
<text class="tick" x="663.0" y="200" text-anchor="middle">10k</text>
<line class="grid" x1="784.0" y1="8" x2="784.0" y2="184"/>
<text class="tick" x="784.0" y="200" text-anchor="middle">100k</text>
<g class="row gb green"><title>genomeblocks: 13k · 5,000 regions</title>
<rect class="hit" x="0" y="8.0" width="880" height="28"/>
<line class="rowline" x1="300" y1="22.0" x2="784" y2="22.0"/>
<text class="lab" x="286" y="26.0" text-anchor="end">genomeblocks</text>
<circle class="dot" cx="678.5" cy="22.0" r="5.5"/>
<text class="val" x="689.5" y="26.0">13k</text>
</g>
<g class="row"><title>pybigtools values() + numpy binning: 5.3k · 5,000 regions</title>
<rect class="hit" x="0" y="36.0" width="880" height="28"/>
<line class="rowline" x1="300" y1="50.0" x2="784" y2="50.0"/>
<text class="lab" x="286" y="54.0" text-anchor="end">pybigtools values() + numpy binning</text>
<circle class="dot" cx="629.2" cy="50.0" r="5.5"/>
<text class="val" x="640.2" y="54.0">5.3k</text>
</g>
<g class="row"><title>pyBigWig values() + numpy binning: 3.7k · 5,000 regions</title>
<rect class="hit" x="0" y="64.0" width="880" height="28"/>
<line class="rowline" x1="300" y1="78.0" x2="784" y2="78.0"/>
<text class="lab" x="286" y="82.0" text-anchor="end">pyBigWig values() + numpy binning</text>
<circle class="dot" cx="611.4" cy="78.0" r="5.5"/>
<text class="val" x="622.4" y="82.0">3.7k</text>
</g>
<g class="row"><title>deepTools computeMatrix (-p 1): 137 · 5,000 regions</title>
<rect class="hit" x="0" y="92.0" width="880" height="28"/>
<line class="rowline" x1="300" y1="106.0" x2="784" y2="106.0"/>
<text class="lab" x="286" y="110.0" text-anchor="end">deepTools computeMatrix (-p 1)</text>
<circle class="dot" cx="437.4" cy="106.0" r="5.5"/>
<text class="val" x="448.4" y="110.0">137</text>
</g>
<g class="row"><title>pyBigWig stats(nBins) zoom: 35 · 300 regions</title>
<rect class="hit" x="0" y="120.0" width="880" height="28"/>
<line class="rowline" x1="300" y1="134.0" x2="784" y2="134.0"/>
<text class="lab" x="286" y="138.0" text-anchor="end">pyBigWig stats(nBins) zoom</text>
<circle class="dot" cx="365.5" cy="134.0" r="5.5"/>
<text class="val" x="376.5" y="138.0">35</text>
</g>
<g class="row"><title>pyBigWig stats(nBins) exact: 35 · 300 regions</title>
<rect class="hit" x="0" y="148.0" width="880" height="28"/>
<line class="rowline" x1="300" y1="162.0" x2="784" y2="162.0"/>
<text class="lab" x="286" y="166.0" text-anchor="end">pyBigWig stats(nBins) exact</text>
<circle class="dot" cx="365.5" cy="162.0" r="5.5"/>
<text class="val" x="376.5" y="166.0">35</text>
</g>
</svg>
</div><figcaption><strong>Regions per second</strong> into a 200-bin matrix from one bigWig, one core (higher is better; log scale).</figcaption></figure>

<figure class="gb-fig gb-chart"><div class="gb-fig-body">
<svg class="gbc" viewBox="0 0 880 300" role="img" aria-label="Throughput vs number of regions" xmlns="http://www.w3.org/2000/svg">
<line class="grid" x1="64" y1="256.0" x2="650" y2="256.0"/>
<text class="tick" x="56" y="260.0" text-anchor="end">1k</text>
<line class="grid" x1="64" y1="135.0" x2="650" y2="135.0"/>
<text class="tick" x="56" y="139.0" text-anchor="end">10k</text>
<line class="grid" x1="64" y1="14.0" x2="650" y2="14.0"/>
<text class="tick" x="56" y="18.0" text-anchor="end">100k</text>
<text class="tick" x="64.0" y="274" text-anchor="middle">1k</text>
<text class="tick" x="357.0" y="274" text-anchor="middle">10k</text>
<text class="tick" x="650.0" y="274" text-anchor="middle">100k</text>
<line class="axis" x1="64" y1="256" x2="650" y2="256"/>
<text class="axl" x="357.0" y="294" text-anchor="middle">regions</text>
<g class="line"><title>pyBigWig values()</title><polyline points="64.0,192.4 268.8,184.5 445.2,180.9 561.8,180.9"/>
<circle cx="64.0" cy="192.4" r="4"><title>pyBigWig values() · 1k: 3.4k</title></circle>
<circle cx="268.8" cy="184.5" r="4"><title>pyBigWig values() · 5k: 3.9k</title></circle>
<circle cx="445.2" cy="180.9" r="4"><title>pyBigWig values() · 20k: 4.2k</title></circle>
<circle cx="561.8" cy="180.9" r="4"><title>pyBigWig values() · 50k: 4.2k</title></circle>
</g>
<g class="line gb green"><title>genomeblocks</title><polyline points="64.0,128.0 268.8,124.5 445.2,80.7 561.8,54.9"/>
<circle cx="64.0" cy="128.0" r="4"><title>genomeblocks · 1k: 11k</title></circle>
<circle cx="268.8" cy="124.5" r="4"><title>genomeblocks · 5k: 12k</title></circle>
<circle cx="445.2" cy="80.7" r="4"><title>genomeblocks · 20k: 28k</title></circle>
<circle cx="561.8" cy="54.9" r="4"><title>genomeblocks · 50k: 46k</title></circle>
</g>
<text class="lab gbl" x="660" y="58.9">genomeblocks</text>
<line class="leader" x1="567.8" y1="54.9" x2="656" y2="54.9"/>
<text class="lab" x="660" y="184.9">pyBigWig values()</text>
<line class="leader" x1="567.8" y1="180.9" x2="656" y2="180.9"/>
</svg>
</div><figcaption><strong>Throughput vs number of regions</strong> (regions/s, log–log). The native path speeds up with batch size as fixed costs amortise; per-base readers stay flat.</figcaption></figure>

Many tracks scale with processes: 16 bigWigs × 5,000 regions take 5.3 s sequentially and 1.4 s with `workers=8`. Threads do not help (pybigtools serialises Python threads), which is why `signal()` uses processes.

<figure class="gb-fig gb-chart"><div class="gb-fig-body">
<svg class="gbc" viewBox="0 0 880 322" role="img" aria-label="16 tracks, parallel" xmlns="http://www.w3.org/2000/svg">
<line class="grid" x1="300.0" y1="8" x2="300.0" y2="296"/>
<text class="tick" x="300.0" y="312" text-anchor="middle">100 ms</text>
<line class="grid" x1="421.0" y1="8" x2="421.0" y2="296"/>
<text class="tick" x="421.0" y="312" text-anchor="middle">1 s</text>
<line class="grid" x1="542.0" y1="8" x2="542.0" y2="296"/>
<text class="tick" x="542.0" y="312" text-anchor="middle">10 s</text>
<line class="grid" x1="663.0" y1="8" x2="663.0" y2="296"/>
<text class="tick" x="663.0" y="312" text-anchor="middle">100 s</text>
<line class="grid" x1="784.0" y1="8" x2="784.0" y2="296"/>
<text class="tick" x="784.0" y="312" text-anchor="middle">1,000 s</text>
<g class="row gb green"><title>genomeblocks · processes · 8 workers: 1.4 s · 16 tracks × 5,000 regions</title>
<rect class="hit" x="0" y="8.0" width="880" height="28"/>
<line class="rowline" x1="300" y1="22.0" x2="784" y2="22.0"/>
<text class="lab" x="286" y="26.0" text-anchor="end">genomeblocks · processes · 8 workers</text>
<circle class="dot" cx="440.1" cy="22.0" r="5.5"/>
<text class="val" x="451.1" y="26.0">1.4 s</text>
</g>
<g class="row gb green"><title>genomeblocks · processes · 4 workers: 2.1 s · 16 tracks × 5,000 regions</title>
<rect class="hit" x="0" y="36.0" width="880" height="28"/>
<line class="rowline" x1="300" y1="50.0" x2="784" y2="50.0"/>
<text class="lab" x="286" y="54.0" text-anchor="end">genomeblocks · processes · 4 workers</text>
<circle class="dot" cx="459.8" cy="50.0" r="5.5"/>
<text class="val" x="470.8" y="54.0">2.1 s</text>
</g>
<g class="row gb green"><title>genomeblocks · processes · 2 workers: 3.6 s · 16 tracks × 5,000 regions</title>
<rect class="hit" x="0" y="64.0" width="880" height="28"/>
<line class="rowline" x1="300" y1="78.0" x2="784" y2="78.0"/>
<text class="lab" x="286" y="82.0" text-anchor="end">genomeblocks · processes · 2 workers</text>
<circle class="dot" cx="488.6" cy="78.0" r="5.5"/>
<text class="val" x="499.6" y="82.0">3.6 s</text>
</g>
<g class="row gb green"><title>genomeblocks · processes · 1 worker: 5.3 s · 16 tracks × 5,000 regions</title>
<rect class="hit" x="0" y="92.0" width="880" height="28"/>
<line class="rowline" x1="300" y1="106.0" x2="784" y2="106.0"/>
<text class="lab" x="286" y="110.0" text-anchor="end">genomeblocks · processes · 1 worker</text>
<circle class="dot" cx="508.5" cy="106.0" r="5.5"/>
<text class="val" x="519.5" y="110.0">5.3 s</text>
</g>
<g class="row"><title>threads (same chunks) · 2 workers: 19 s · 16 tracks × 5,000 regions</title>
<rect class="hit" x="0" y="120.0" width="880" height="28"/>
<line class="rowline" x1="300" y1="134.0" x2="784" y2="134.0"/>
<text class="lab" x="286" y="138.0" text-anchor="end">threads (same chunks) · 2 workers</text>
<circle class="dot" cx="575.5" cy="134.0" r="5.5"/>
<text class="val" x="586.5" y="138.0">19 s</text>
</g>
<g class="row"><title>threads (same chunks) · 4 workers: 19 s · 16 tracks × 5,000 regions</title>
<rect class="hit" x="0" y="148.0" width="880" height="28"/>
<line class="rowline" x1="300" y1="162.0" x2="784" y2="162.0"/>
<text class="lab" x="286" y="166.0" text-anchor="end">threads (same chunks) · 4 workers</text>
<circle class="dot" cx="576.7" cy="162.0" r="5.5"/>
<text class="val" x="587.7" y="166.0">19 s</text>
</g>
<g class="row"><title>threads (same chunks) · 8 workers: 19 s · 16 tracks × 5,000 regions</title>
<rect class="hit" x="0" y="176.0" width="880" height="28"/>
<line class="rowline" x1="300" y1="190.0" x2="784" y2="190.0"/>
<text class="lab" x="286" y="194.0" text-anchor="end">threads (same chunks) · 8 workers</text>
<circle class="dot" cx="576.9" cy="190.0" r="5.5"/>
<text class="val" x="587.9" y="194.0">19 s</text>
</g>
<g class="row"><title>deepTools computeMatrix · 8 workers: 96 s · 16 tracks × 5,000 regions</title>
<rect class="hit" x="0" y="204.0" width="880" height="28"/>
<line class="rowline" x1="300" y1="218.0" x2="784" y2="218.0"/>
<text class="lab" x="286" y="222.0" text-anchor="end">deepTools computeMatrix · 8 workers</text>
<circle class="dot" cx="660.8" cy="218.0" r="5.5"/>
<text class="val" x="671.8" y="222.0">96 s</text>
</g>
<g class="row"><title>deepTools computeMatrix · 4 workers: 2.8 min · 16 tracks × 5,000 regions</title>
<rect class="hit" x="0" y="232.0" width="880" height="28"/>
<line class="rowline" x1="300" y1="246.0" x2="784" y2="246.0"/>
<text class="lab" x="286" y="250.0" text-anchor="end">deepTools computeMatrix · 4 workers</text>
<circle class="dot" cx="689.4" cy="246.0" r="5.5"/>
<text class="val" x="700.4" y="250.0">2.8 min</text>
</g>
<g class="row"><title>deepTools computeMatrix · 1 worker: 9.8 min · 16 tracks × 5,000 regions</title>
<rect class="hit" x="0" y="260.0" width="880" height="28"/>
<line class="rowline" x1="300" y1="274.0" x2="784" y2="274.0"/>
<text class="lab" x="286" y="278.0" text-anchor="end">deepTools computeMatrix · 1 worker</text>
<circle class="dot" cx="756.3" cy="274.0" r="5.5"/>
<text class="val" x="767.3" y="278.0">9.8 min</text>
</g>
</svg>
</div><figcaption><strong>16 bigWigs × 5,000 regions</strong>: worker processes vs threads vs deepTools <code>-p</code> (wall time; log scale).</figcaption></figure>

## Motifs
{: .sec-navy #motifs }

Measured with genomeblocks 2.0.0.

Counting hits of 100 JASPAR motifs in 1,000 windows of 500 bp: **42 ms** with genomeblocks, 182× faster than FIMO. The 993 hits are identical to those of lightmotif per window, MOODS, numpy and Biopython; FIMO reports 996.

<figure class="gb-fig gb-chart"><div class="gb-fig-body">
<svg class="gbc" viewBox="0 0 880 210" role="img" aria-label="Motif scanning engines" xmlns="http://www.w3.org/2000/svg">
<line class="grid" x1="300.0" y1="8" x2="300.0" y2="184"/>
<text class="tick" x="300.0" y="200" text-anchor="middle">10 ms</text>
<line class="grid" x1="421.0" y1="8" x2="421.0" y2="184"/>
<text class="tick" x="421.0" y="200" text-anchor="middle">100 ms</text>
<line class="grid" x1="542.0" y1="8" x2="542.0" y2="184"/>
<text class="tick" x="542.0" y="200" text-anchor="middle">1 s</text>
<line class="grid" x1="663.0" y1="8" x2="663.0" y2="184"/>
<text class="tick" x="663.0" y="200" text-anchor="middle">10 s</text>
<line class="grid" x1="784.0" y1="8" x2="784.0" y2="184"/>
<text class="tick" x="784.0" y="200" text-anchor="middle">100 s</text>
<g class="row gb navy"><title>genomeblocks: 42 ms · 1,000 windows × 100 motifs</title>
<rect class="hit" x="0" y="8.0" width="880" height="28"/>
<line class="rowline" x1="300" y1="22.0" x2="784" y2="22.0"/>
<text class="lab" x="286" y="26.0" text-anchor="end">genomeblocks</text>
<circle class="dot" cx="374.9" cy="22.0" r="5.5"/>
<text class="val" x="385.9" y="26.0">42 ms</text>
</g>
<g class="row"><title>MOODS (C++): 69 ms · 1,000 windows × 100 motifs</title>
<rect class="hit" x="0" y="36.0" width="880" height="28"/>
<line class="rowline" x1="300" y1="50.0" x2="784" y2="50.0"/>
<text class="lab" x="286" y="54.0" text-anchor="end">MOODS (C++)</text>
<circle class="dot" cx="401.1" cy="50.0" r="5.5"/>
<text class="val" x="412.1" y="54.0">69 ms</text>
</g>
<g class="row"><title>lightmotif, re-striped per motif: 289 ms · 1,000 windows × 100 motifs</title>
<rect class="hit" x="0" y="64.0" width="880" height="28"/>
<line class="rowline" x1="300" y1="78.0" x2="784" y2="78.0"/>
<text class="lab" x="286" y="82.0" text-anchor="end">lightmotif, re-striped per motif</text>
<circle class="dot" cx="476.7" cy="78.0" r="5.5"/>
<text class="val" x="487.7" y="82.0">289 ms</text>
</g>
<g class="row"><title>numpy sliding window: 5.4 s · 1,000 windows × 100 motifs</title>
<rect class="hit" x="0" y="92.0" width="880" height="28"/>
<line class="rowline" x1="300" y1="106.0" x2="784" y2="106.0"/>
<text class="lab" x="286" y="110.0" text-anchor="end">numpy sliding window</text>
<circle class="dot" cx="631.0" cy="106.0" r="5.5"/>
<text class="val" x="642.0" y="110.0">5.4 s</text>
</g>
<g class="row"><title>MEME FIMO (CLI): 7.6 s · 1,000 windows × 100 motifs</title>
<rect class="hit" x="0" y="120.0" width="880" height="28"/>
<line class="rowline" x1="300" y1="134.0" x2="784" y2="134.0"/>
<text class="lab" x="286" y="138.0" text-anchor="end">MEME FIMO (CLI)</text>
<circle class="dot" cx="648.3" cy="134.0" r="5.5"/>
<text class="val" x="659.3" y="138.0">7.6 s</text>
</g>
<g class="row"><title>Biopython PSSM.search: 11 s · 1,000 windows × 100 motifs</title>
<rect class="hit" x="0" y="148.0" width="880" height="28"/>
<line class="rowline" x1="300" y1="162.0" x2="784" y2="162.0"/>
<text class="lab" x="286" y="166.0" text-anchor="end">Biopython PSSM.search</text>
<circle class="dot" cx="667.0" cy="162.0" r="5.5"/>
<text class="val" x="678.0" y="166.0">11 s</text>
</g>
</svg>
</div><figcaption><strong>Motif scanning engines</strong> on identical PSSMs and windows (wall time; log scale).</figcaption></figure>

<figure class="gb-fig gb-chart"><div class="gb-fig-body">
<svg class="gbc" viewBox="0 0 880 182" role="img" aria-label="Whole library" xmlns="http://www.w3.org/2000/svg">
<line class="grid" x1="300.0" y1="8" x2="300.0" y2="156"/>
<text class="tick" x="300.0" y="172" text-anchor="middle">100 ms</text>
<line class="grid" x1="421.0" y1="8" x2="421.0" y2="156"/>
<text class="tick" x="421.0" y="172" text-anchor="middle">1 s</text>
<line class="grid" x1="542.0" y1="8" x2="542.0" y2="156"/>
<text class="tick" x="542.0" y="172" text-anchor="middle">10 s</text>
<line class="grid" x1="663.0" y1="8" x2="663.0" y2="156"/>
<text class="tick" x="663.0" y="172" text-anchor="middle">100 s</text>
<line class="grid" x1="784.0" y1="8" x2="784.0" y2="156"/>
<text class="tick" x="784.0" y="172" text-anchor="middle">1,000 s</text>
<g class="row gb navy"><title>genomeblocks · 1k windows: 368 ms · 1,000 windows × 1019 motifs</title>
<rect class="hit" x="0" y="8.0" width="880" height="28"/>
<line class="rowline" x1="300" y1="22.0" x2="784" y2="22.0"/>
<text class="lab" x="286" y="26.0" text-anchor="end">genomeblocks · 1k windows</text>
<circle class="dot" cx="368.5" cy="22.0" r="5.5"/>
<text class="val" x="379.5" y="26.0">368 ms</text>
</g>
<g class="row"><title>MOODS (C++) · 1k windows: 721 ms · 1,000 windows × 1019 motifs</title>
<rect class="hit" x="0" y="36.0" width="880" height="28"/>
<line class="rowline" x1="300" y1="50.0" x2="784" y2="50.0"/>
<text class="lab" x="286" y="54.0" text-anchor="end">MOODS (C++) · 1k windows</text>
<circle class="dot" cx="403.8" cy="50.0" r="5.5"/>
<text class="val" x="414.8" y="54.0">721 ms</text>
</g>
<g class="row gb navy"><title>genomeblocks · 5k windows: 1.4 s · 5,000 windows × 1019 motifs</title>
<rect class="hit" x="0" y="64.0" width="880" height="28"/>
<line class="rowline" x1="300" y1="78.0" x2="784" y2="78.0"/>
<text class="lab" x="286" y="82.0" text-anchor="end">genomeblocks · 5k windows</text>
<circle class="dot" cx="439.0" cy="78.0" r="5.5"/>
<text class="val" x="450.0" y="82.0">1.4 s</text>
</g>
<g class="row"><title>MOODS (C++) · 5k windows: 2.2 s · 5,000 windows × 1019 motifs</title>
<rect class="hit" x="0" y="92.0" width="880" height="28"/>
<line class="rowline" x1="300" y1="106.0" x2="784" y2="106.0"/>
<text class="lab" x="286" y="110.0" text-anchor="end">MOODS (C++) · 5k windows</text>
<circle class="dot" cx="462.9" cy="106.0" r="5.5"/>
<text class="val" x="473.9" y="110.0">2.2 s</text>
</g>
<g class="row"><title>MEME FIMO (CLI) · 1k windows: 78 s · 1,000 windows × 1019 motifs</title>
<rect class="hit" x="0" y="120.0" width="880" height="28"/>
<line class="rowline" x1="300" y1="134.0" x2="784" y2="134.0"/>
<text class="lab" x="286" y="138.0" text-anchor="end">MEME FIMO (CLI) · 1k windows</text>
<circle class="dot" cx="650.1" cy="134.0" r="5.5"/>
<text class="val" x="661.1" y="138.0">78 s</text>
</g>
</svg>
</div><figcaption><strong>The whole JASPAR library</strong> (1,019 motifs) on one core (wall time; log scale). Against MOODS: genomeblocks is 2.0× faster at 1,000 windows, genomeblocks is 1.6× faster at 5,000 windows. FIMO was timed at 1,000 windows only.</figcaption></figure>

<details class="gb-table"><summary>Worker processes</summary><table><thead><tr><th>workers</th><th>time</th><th>speed-up</th></tr></thead><tbody><tr><td>1</td><td>1.4 s</td><td>1.0×</td></tr><tr><td>2</td><td>872 ms</td><td>1.6×</td></tr><tr><td>4</td><td>641 ms</td><td>2.2×</td></tr><tr><td>8</td><td>530 ms</td><td>2.7×</td></tr></tbody></table></details>

## Hi-C pairs
{: .sec-purple #pairs }

Measured with genomeblocks 2.0.0.

Streaming 5M read pairs into 50 kb windows × partner chromosome runs at **1.6M pairs/s**, close to the speed of just parsing the file, and 2.9× the rate of `cooler cload`.

<figure class="gb-fig gb-chart"><div class="gb-fig-body">
<svg class="gbc" viewBox="0 0 880 210" role="img" aria-label="Pairs per second" xmlns="http://www.w3.org/2000/svg">
<line class="grid" x1="300.0" y1="8" x2="300.0" y2="184"/>
<text class="tick" x="300.0" y="200" text-anchor="middle">10k</text>
<line class="grid" x1="461.3" y1="8" x2="461.3" y2="184"/>
<text class="tick" x="461.3" y="200" text-anchor="middle">100k</text>
<line class="grid" x1="622.7" y1="8" x2="622.7" y2="184"/>
<text class="tick" x="622.7" y="200" text-anchor="middle">1M</text>
<line class="grid" x1="784.0" y1="8" x2="784.0" y2="184"/>
<text class="tick" x="784.0" y="200" text-anchor="middle">10M</text>
<g class="row"><title>parse only (I/O floor): 2.7M · 5,000,000 pairs</title>
<rect class="hit" x="0" y="8.0" width="880" height="28"/>
<line class="rowline" x1="300" y1="22.0" x2="784" y2="22.0"/>
<text class="lab" x="286" y="26.0" text-anchor="end">parse only (I/O floor)</text>
<circle class="dot" cx="692.7" cy="22.0" r="5.5"/>
<text class="val" x="703.7" y="26.0">2.7M</text>
</g>
<g class="row gb purple"><title>count_pairs · one partner: 1.6M · 5,000,000 pairs</title>
<rect class="hit" x="0" y="36.0" width="880" height="28"/>
<line class="rowline" x1="300" y1="50.0" x2="784" y2="50.0"/>
<text class="lab" x="286" y="54.0" text-anchor="end">count_pairs · one partner</text>
<circle class="dot" cx="657.6" cy="50.0" r="5.5"/>
<text class="val" x="668.6" y="54.0">1.6M</text>
</g>
<g class="row gb purple"><title>count_pairs · 50 kb × partner: 1.6M · 5,000,000 pairs</title>
<rect class="hit" x="0" y="64.0" width="880" height="28"/>
<line class="rowline" x1="300" y1="78.0" x2="784" y2="78.0"/>
<text class="lab" x="286" y="82.0" text-anchor="end">count_pairs · 50 kb × partner</text>
<circle class="dot" cx="654.2" cy="78.0" r="5.5"/>
<text class="val" x="665.2" y="82.0">1.6M</text>
</g>
<g class="row gb purple"><title>count_pairs_2d · 500 kb: 1.5M · 5,000,000 pairs</title>
<rect class="hit" x="0" y="92.0" width="880" height="28"/>
<line class="rowline" x1="300" y1="106.0" x2="784" y2="106.0"/>
<text class="lab" x="286" y="110.0" text-anchor="end">count_pairs_2d · 500 kb</text>
<circle class="dot" cx="651.4" cy="106.0" r="5.5"/>
<text class="val" x="662.4" y="110.0">1.5M</text>
</g>
<g class="row"><title>cooler cload · 500 kb (CLI): 542k · 5,000,000 pairs</title>
<rect class="hit" x="0" y="120.0" width="880" height="28"/>
<line class="rowline" x1="300" y1="134.0" x2="784" y2="134.0"/>
<text class="lab" x="286" y="138.0" text-anchor="end">cooler cload · 500 kb (CLI)</text>
<circle class="dot" cx="579.8" cy="134.0" r="5.5"/>
<text class="val" x="590.8" y="138.0">542k</text>
</g>
<g class="row"><title>per-pair Python loop: 37k · 200,000 pairs</title>
<rect class="hit" x="0" y="148.0" width="880" height="28"/>
<line class="rowline" x1="300" y1="162.0" x2="784" y2="162.0"/>
<text class="lab" x="286" y="166.0" text-anchor="end">per-pair Python loop</text>
<circle class="dot" cx="392.4" cy="162.0" r="5.5"/>
<text class="val" x="403.4" y="166.0">37k</text>
</g>
</svg>
</div><figcaption><strong>Read pairs per second</strong> (higher is better; log scale). The naive loop was timed on the first 200k pairs.</figcaption></figure>

## Genes
{: .sec-navy #genes }

Measured with genomeblocks 2.0.0.

A GENCODE-shaped GTF with 20,000 genes, 70,028 transcripts and 876,947 lines.

<figure class="gb-fig gb-chart"><div class="gb-fig-body">
<svg class="gbc" viewBox="0 0 880 238" role="img" aria-label="Gene-model steps" xmlns="http://www.w3.org/2000/svg">
<line class="grid" x1="300.0" y1="8" x2="300.0" y2="212"/>
<text class="tick" x="300.0" y="228" text-anchor="middle">10 ms</text>
<line class="grid" x1="461.3" y1="8" x2="461.3" y2="212"/>
<text class="tick" x="461.3" y="228" text-anchor="middle">100 ms</text>
<line class="grid" x1="622.7" y1="8" x2="622.7" y2="212"/>
<text class="tick" x="622.7" y="228" text-anchor="middle">1 s</text>
<line class="grid" x1="784.0" y1="8" x2="784.0" y2="212"/>
<text class="tick" x="784.0" y="228" text-anchor="middle">10 s</text>
<g class="row gb navy"><title>annotations (genomeblocks) · 10,000: 17 ms</title>
<rect class="hit" x="0" y="8.0" width="880" height="28"/>
<line class="rowline" x1="300" y1="22.0" x2="784" y2="22.0"/>
<text class="lab" x="286" y="26.0" text-anchor="end">annotations (genomeblocks) · 10,000</text>
<circle class="dot" cx="338.3" cy="22.0" r="5.5"/>
<text class="val" x="349.3" y="26.0">17 ms</text>
</g>
<g class="row gb navy"><title>select_isoforms (peaks): 40 ms</title>
<rect class="hit" x="0" y="36.0" width="880" height="28"/>
<line class="rowline" x1="300" y1="50.0" x2="784" y2="50.0"/>
<text class="lab" x="286" y="54.0" text-anchor="end">select_isoforms (peaks)</text>
<circle class="dot" cx="396.6" cy="50.0" r="5.5"/>
<text class="val" x="407.6" y="54.0">40 ms</text>
</g>
<g class="row gb navy"><title>annotations (genomeblocks) · 100,000: 98 ms</title>
<rect class="hit" x="0" y="64.0" width="880" height="28"/>
<line class="rowline" x1="300" y1="78.0" x2="784" y2="78.0"/>
<text class="lab" x="286" y="82.0" text-anchor="end">annotations (genomeblocks) · 100,000</text>
<circle class="dot" cx="460.0" cy="78.0" r="5.5"/>
<text class="val" x="471.0" y="82.0">98 ms</text>
</g>
<g class="row gb navy"><title>annot index build (prom/exon/UTR merge): 103 ms</title>
<rect class="hit" x="0" y="92.0" width="880" height="28"/>
<line class="rowline" x1="300" y1="106.0" x2="784" y2="106.0"/>
<text class="lab" x="286" y="110.0" text-anchor="end">annot index build (prom/exon/UTR merge)</text>
<circle class="dot" cx="463.7" cy="106.0" r="5.5"/>
<text class="val" x="474.7" y="110.0">103 ms</text>
</g>
<g class="row gb navy"><title>select_isoforms (peaks + bigWig): 292 ms</title>
<rect class="hit" x="0" y="120.0" width="880" height="28"/>
<line class="rowline" x1="300" y1="134.0" x2="784" y2="134.0"/>
<text class="lab" x="286" y="138.0" text-anchor="end">select_isoforms (peaks + bigWig)</text>
<circle class="dot" cx="536.3" cy="134.0" r="5.5"/>
<text class="val" x="547.3" y="138.0">292 ms</text>
</g>
<g class="row gb navy"><title>Genes.make (GTF parse): 609 ms</title>
<rect class="hit" x="0" y="148.0" width="880" height="28"/>
<line class="rowline" x1="300" y1="162.0" x2="784" y2="162.0"/>
<text class="lab" x="286" y="166.0" text-anchor="end">Genes.make (GTF parse)</text>
<circle class="dot" cx="587.9" cy="162.0" r="5.5"/>
<text class="val" x="598.9" y="166.0">609 ms</text>
</g>
<g class="row gb navy"><title>select_isoforms (bigWig only): 1.3 s</title>
<rect class="hit" x="0" y="176.0" width="880" height="28"/>
<line class="rowline" x1="300" y1="190.0" x2="784" y2="190.0"/>
<text class="lab" x="286" y="194.0" text-anchor="end">select_isoforms (bigWig only)</text>
<circle class="dot" cx="641.0" cy="190.0" r="5.5"/>
<text class="val" x="652.0" y="194.0">1.3 s</text>
</g>
</svg>
</div><figcaption><strong>Gene-model steps</strong> (wall time; log scale). Labelling uses the cached annotation index; the counts are CREs labelled.</figcaption></figure>

## Architecture
{: .sec-purple #architecture }

Measured with genomeblocks 2.0.0.

The pipeline on 100k CREs and 50k loops (114,367 edges), step by step, then the graph algorithms on graph-tool and the parquet round trip:

<figure class="gb-fig gb-chart"><div class="gb-fig-body">
<svg class="gbc" viewBox="0 0 880 322" role="img" aria-label="Architecture steps" xmlns="http://www.w3.org/2000/svg">
<line class="grid" x1="300.0" y1="8" x2="300.0" y2="296"/>
<text class="tick" x="300.0" y="312" text-anchor="middle">100 µs</text>
<line class="grid" x1="396.8" y1="8" x2="396.8" y2="296"/>
<text class="tick" x="396.8" y="312" text-anchor="middle">1 ms</text>
<line class="grid" x1="493.6" y1="8" x2="493.6" y2="296"/>
<text class="tick" x="493.6" y="312" text-anchor="middle">10 ms</text>
<line class="grid" x1="590.4" y1="8" x2="590.4" y2="296"/>
<text class="tick" x="590.4" y="312" text-anchor="middle">100 ms</text>
<line class="grid" x1="687.2" y1="8" x2="687.2" y2="296"/>
<text class="tick" x="687.2" y="312" text-anchor="middle">1 s</text>
<line class="grid" x1="784.0" y1="8" x2="784.0" y2="296"/>
<text class="tick" x="784.0" y="312" text-anchor="middle">10 s</text>
<g class="row gb purple"><title>strength (numpy bincount): 994 µs</title>
<rect class="hit" x="0" y="8.0" width="880" height="28"/>
<line class="rowline" x1="300" y1="22.0" x2="784" y2="22.0"/>
<text class="lab" x="286" y="26.0" text-anchor="end">strength (numpy bincount)</text>
<circle class="dot" cx="396.6" cy="22.0" r="5.5"/>
<text class="val" x="407.6" y="26.0">994 µs</text>
</g>
<g class="row gb purple"><title>pagerank (O/E weights) · graph-tool: 5.2 ms</title>
<rect class="hit" x="0" y="36.0" width="880" height="28"/>
<line class="rowline" x1="300" y1="50.0" x2="784" y2="50.0"/>
<text class="lab" x="286" y="54.0" text-anchor="end">pagerank (O/E weights) · graph-tool</text>
<circle class="dot" cx="465.8" cy="50.0" r="5.5"/>
<text class="val" x="476.8" y="54.0">5.2 ms</text>
</g>
<g class="row gb purple"><title>prime_hubs (elbow on strength): 8.2 ms</title>
<rect class="hit" x="0" y="64.0" width="880" height="28"/>
<line class="rowline" x1="300" y1="78.0" x2="784" y2="78.0"/>
<text class="lab" x="286" y="82.0" text-anchor="end">prime_hubs (elbow on strength)</text>
<circle class="dot" cx="485.0" cy="78.0" r="5.5"/>
<text class="val" x="496.0" y="82.0">8.2 ms</text>
</g>
<g class="row gb purple"><title>normalize (power-law O/E): 9.6 ms</title>
<rect class="hit" x="0" y="92.0" width="880" height="28"/>
<line class="rowline" x1="300" y1="106.0" x2="784" y2="106.0"/>
<text class="lab" x="286" y="110.0" text-anchor="end">normalize (power-law O/E)</text>
<circle class="dot" cx="491.8" cy="106.0" r="5.5"/>
<text class="val" x="502.8" y="110.0">9.6 ms</text>
</g>
<g class="row gb purple"><title>components · graph-tool: 14 ms</title>
<rect class="hit" x="0" y="120.0" width="880" height="28"/>
<line class="rowline" x1="300" y1="134.0" x2="784" y2="134.0"/>
<text class="lab" x="286" y="138.0" text-anchor="end">components · graph-tool</text>
<circle class="dot" cx="507.2" cy="134.0" r="5.5"/>
<text class="val" x="518.2" y="138.0">14 ms</text>
</g>
<g class="row gb purple"><title>annotate (labels + genes): 35 ms</title>
<rect class="hit" x="0" y="148.0" width="880" height="28"/>
<line class="rowline" x1="300" y1="162.0" x2="784" y2="162.0"/>
<text class="lab" x="286" y="166.0" text-anchor="end">annotate (labels + genes)</text>
<circle class="dot" cx="546.5" cy="162.0" r="5.5"/>
<text class="val" x="557.5" y="166.0">35 ms</text>
</g>
<g class="row gb purple"><title>save (parquet): 70 ms</title>
<rect class="hit" x="0" y="176.0" width="880" height="28"/>
<line class="rowline" x1="300" y1="190.0" x2="784" y2="190.0"/>
<text class="lab" x="286" y="194.0" text-anchor="end">save (parquet)</text>
<circle class="dot" cx="575.6" cy="190.0" r="5.5"/>
<text class="val" x="586.6" y="194.0">70 ms</text>
</g>
<g class="row gb purple"><title>load (parquet): 88 ms</title>
<rect class="hit" x="0" y="204.0" width="880" height="28"/>
<line class="rowline" x1="300" y1="218.0" x2="784" y2="218.0"/>
<text class="lab" x="286" y="222.0" text-anchor="end">load (parquet)</text>
<circle class="dot" cx="585.2" cy="218.0" r="5.5"/>
<text class="val" x="596.2" y="222.0">88 ms</text>
</g>
<g class="row gb purple"><title>make (50k loops → graph): 155 ms</title>
<rect class="hit" x="0" y="232.0" width="880" height="28"/>
<line class="rowline" x1="300" y1="246.0" x2="784" y2="246.0"/>
<text class="lab" x="286" y="250.0" text-anchor="end">make (50k loops → graph)</text>
<circle class="dot" cx="608.7" cy="246.0" r="5.5"/>
<text class="val" x="619.7" y="250.0">155 ms</text>
</g>
<g class="row gb purple"><title>add_mcool (5 kb): 4.1 s</title>
<rect class="hit" x="0" y="260.0" width="880" height="28"/>
<line class="rowline" x1="300" y1="274.0" x2="784" y2="274.0"/>
<text class="lab" x="286" y="278.0" text-anchor="end">add_mcool (5 kb)</text>
<circle class="dot" cx="746.8" cy="274.0" r="5.5"/>
<text class="val" x="757.8" y="278.0">4.1 s</text>
</g>
</svg>
</div><figcaption><strong>Architecture pipeline steps</strong> (wall time; log scale).</figcaption></figure>

## Expression
{: .sec-navy #expression }

Measured with genomeblocks 3.0.0.

salmon-style `quant.sf` files over GENCODE-shaped GTFs at three sizes (20,000 genes / 70,028 transcripts × 6 samples, 60,000 genes / 210,070 transcripts × 24 samples, 60,000 genes / 210,070 transcripts × 96 samples), read and summarised to genes as tximport does; the summed gene counts normalised as edgeR and DESeq2 do. Every genomeblocks number is checked against R (tximport 1.38.2, readr 2.2.0, DESeq2 1.50.2, edgeR 4.10.7, data.table 1.18.6.1, limma 3.68.5, jsonlite 2.0.0); the last table gives the largest absolute difference over every entry of each matrix, at every size. Wall time, log scales, genomeblocks in colour.

The comparisons on real count tables and transcript quantifications, measured with genomeblocks 3.0.0, are in [Compared with the original programs on real data](#real-expression).

<figure class="gb-fig gb-chart"><div class="gb-fig-body">
<svg class="gbc" viewBox="0 0 880 300" role="img" aria-label="expression: read quant.sf files" xmlns="http://www.w3.org/2000/svg">
<line class="grid" x1="64" y1="256.0" x2="650" y2="256.0"/>
<text class="tick" x="56" y="260.0" text-anchor="end">100 ms</text>
<line class="grid" x1="64" y1="175.3" x2="650" y2="175.3"/>
<text class="tick" x="56" y="179.3" text-anchor="end">1 s</text>
<line class="grid" x1="64" y1="94.7" x2="650" y2="94.7"/>
<text class="tick" x="56" y="98.7" text-anchor="end">10 s</text>
<line class="grid" x1="64" y1="14.0" x2="650" y2="14.0"/>
<text class="tick" x="56" y="18.0" text-anchor="end">100 s</text>
<text class="tick" x="64.0" y="274" text-anchor="middle">100k</text>
<text class="tick" x="259.3" y="274" text-anchor="middle">1M</text>
<text class="tick" x="454.7" y="274" text-anchor="middle">10M</text>
<text class="tick" x="650.0" y="274" text-anchor="middle">100M</text>
<line class="axis" x1="64" y1="256" x2="650" y2="256"/>
<text class="axl" x="357.0" y="294" text-anchor="middle">transcripts × samples</text>
<g class="line"><title>R tximport (txOut)</title><polyline points="185.8,210.2 396.6,135.7 514.2,86.0"/>
<circle cx="185.8" cy="210.2" r="4"><title>R tximport (txOut) · 420k: 370 ms</title></circle>
<circle cx="396.6" cy="135.7" r="4"><title>R tximport (txOut) · 5M: 3.1 s</title></circle>
<circle cx="514.2" cy="86.0" r="4"><title>R tximport (txOut) · 20M: 13 s</title></circle>
</g>
<g class="line gb green"><title>genomeblocks</title><polyline points="185.8,241.6 396.6,165.3 514.2,113.8"/>
<circle cx="185.8" cy="241.6" r="4"><title>genomeblocks · 420k: 151 ms</title></circle>
<circle cx="396.6" cy="165.3" r="4"><title>genomeblocks · 5M: 1.3 s</title></circle>
<circle cx="514.2" cy="113.8" r="4"><title>genomeblocks · 20M: 5.8 s</title></circle>
</g>
<text class="lab" x="660" y="90.0">R tximport (txOut)</text>
<line class="leader" x1="520.2" y1="86.0" x2="656" y2="86.0"/>
<text class="lab gbl" x="660" y="117.8">genomeblocks</text>
<line class="leader" x1="520.2" y1="113.8" x2="656" y2="113.8"/>
</svg>
</div><figcaption><strong>Reading the quant.sf files</strong> — genomeblocks and tximport's readr path, which give the same numbers. x: transcript rows × samples in the run.</figcaption></figure>

<figure class="gb-fig gb-chart"><div class="gb-fig-body">
<svg class="gbc" viewBox="0 0 880 300" role="img" aria-label="expression: transcripts to genes" xmlns="http://www.w3.org/2000/svg">
<line class="grid" x1="64" y1="256.0" x2="650" y2="256.0"/>
<text class="tick" x="56" y="260.0" text-anchor="end">10 ms</text>
<line class="grid" x1="64" y1="195.5" x2="650" y2="195.5"/>
<text class="tick" x="56" y="199.5" text-anchor="end">100 ms</text>
<line class="grid" x1="64" y1="135.0" x2="650" y2="135.0"/>
<text class="tick" x="56" y="139.0" text-anchor="end">1 s</text>
<line class="grid" x1="64" y1="74.5" x2="650" y2="74.5"/>
<text class="tick" x="56" y="78.5" text-anchor="end">10 s</text>
<line class="grid" x1="64" y1="14.0" x2="650" y2="14.0"/>
<text class="tick" x="56" y="18.0" text-anchor="end">100 s</text>
<text class="tick" x="64.0" y="274" text-anchor="middle">100k</text>
<text class="tick" x="259.3" y="274" text-anchor="middle">1M</text>
<text class="tick" x="454.7" y="274" text-anchor="middle">10M</text>
<text class="tick" x="650.0" y="274" text-anchor="middle">100M</text>
<line class="axis" x1="64" y1="256" x2="650" y2="256"/>
<text class="axl" x="357.0" y="294" text-anchor="middle">transcripts × samples</text>
<g class="line"><title>to_genes · R summarizeToGene</title><polyline points="185.8,158.9 396.6,119.4 514.2,106.2"/>
<circle cx="185.8" cy="158.9" r="4"><title>to_genes · R summarizeToGene · 420k: 403 ms</title></circle>
<circle cx="396.6" cy="119.4" r="4"><title>to_genes · R summarizeToGene · 5M: 1.8 s</title></circle>
<circle cx="514.2" cy="106.2" r="4"><title>to_genes · R summarizeToGene · 20M: 3.0 s</title></circle>
</g>
<g class="line"><title>read + align + to_genes · R tximport</title><polyline points="185.8,140.6 396.6,92.1 514.2,63.0"/>
<circle cx="185.8" cy="140.6" r="4"><title>read + align + to_genes · R tximport · 420k: 808 ms</title></circle>
<circle cx="396.6" cy="92.1" r="4"><title>read + align + to_genes · R tximport · 5M: 5.1 s</title></circle>
<circle cx="514.2" cy="63.0" r="4"><title>read + align + to_genes · R tximport · 20M: 15 s</title></circle>
</g>
<g class="line gb navy"><title>to_genes · genomeblocks</title><polyline points="185.8,226.1 396.6,161.2 514.2,120.2"/>
<circle cx="185.8" cy="226.1" r="4"><title>to_genes · genomeblocks · 420k: 31 ms</title></circle>
<circle cx="396.6" cy="161.2" r="4"><title>to_genes · genomeblocks · 5M: 369 ms</title></circle>
<circle cx="514.2" cy="120.2" r="4"><title>to_genes · genomeblocks · 20M: 1.8 s</title></circle>
</g>
<g class="line gb navy"><title>read + align + to_genes · genomeblocks</title><polyline points="185.8,156.4 396.6,105.7 514.2,73.0"/>
<circle cx="185.8" cy="156.4" r="4"><title>read + align + to_genes · genomeblocks · 420k: 443 ms</title></circle>
<circle cx="396.6" cy="105.7" r="4"><title>read + align + to_genes · genomeblocks · 5M: 3.0 s</title></circle>
<circle cx="514.2" cy="73.0" r="4"><title>read + align + to_genes · genomeblocks · 20M: 11 s</title></circle>
</g>
<text class="lab" x="660" y="67.0">read + align + to_genes · R tximport</text>
<line class="leader" x1="520.2" y1="63.0" x2="656" y2="63.0"/>
<text class="lab gbl" x="660" y="81.0">read + align + to_genes · genomeblocks</text>
<line class="leader" x1="520.2" y1="77.0" x2="656" y2="77.0"/>
<text class="lab" x="660" y="110.2">to_genes · R summarizeToGene</text>
<line class="leader" x1="520.2" y1="106.2" x2="656" y2="106.2"/>
<text class="lab gbl" x="660" y="124.2">to_genes · genomeblocks</text>
<line class="leader" x1="520.2" y1="120.2" x2="656" y2="120.2"/>
</svg>
</div><figcaption><strong>Transcripts → genes</strong> (<code>length_scaled_tpm</code>, the default): the summarising step alone against <code>summarizeToGene</code>, and end to end — files to a gene table — against <code>tximport()</code>.</figcaption></figure>

| normalise | 20k × 6 | 60k × 24 | 60k × 96 |
|---|---|---|---|
| `tmm` vs edgeR calcNormFactors | **34 ms** / 112 ms | **460 ms** / 1.5 s | **2.0 s** / 5.9 s |
| `size_factors` vs DESeq2 | **5.8 ms** / 13 ms | **65 ms** / 195 ms | **250 ms** / 794 ms |
| `log_cpm (tmm)` vs edgeR cpm(log=TRUE) | **1.9 ms** / 6.0 ms | **17 ms** / 46 ms | **61 ms** / 217 ms |
| `filter_by_expr` vs edgeR filterByExpr | **3.1 ms** / 2.0 ms | **18 ms** / 23 ms | **56 ms** / 111 ms |

**Normalisation**: genomeblocks (bold) / R, wall time per call on the summed gene counts; columns are genes × samples. `log_cpm` takes TMM factors computed once, as R's `cpm()` takes them from the DGEList.

<figure class="gb-fig gb-chart"><div class="gb-fig-body">
<svg class="gbc" viewBox="0 0 880 300" role="img" aria-label="expression: read a featureCounts matrix" xmlns="http://www.w3.org/2000/svg">
<line class="grid" x1="64" y1="256.0" x2="650" y2="256.0"/>
<text class="tick" x="56" y="260.0" text-anchor="end">1 ms</text>
<line class="grid" x1="64" y1="195.5" x2="650" y2="195.5"/>
<text class="tick" x="56" y="199.5" text-anchor="end">10 ms</text>
<line class="grid" x1="64" y1="135.0" x2="650" y2="135.0"/>
<text class="tick" x="56" y="139.0" text-anchor="end">100 ms</text>
<line class="grid" x1="64" y1="74.5" x2="650" y2="74.5"/>
<text class="tick" x="56" y="78.5" text-anchor="end">1 s</text>
<line class="grid" x1="64" y1="14.0" x2="650" y2="14.0"/>
<text class="tick" x="56" y="18.0" text-anchor="end">10 s</text>
<text class="tick" x="64.0" y="274" text-anchor="middle">100k</text>
<text class="tick" x="357.0" y="274" text-anchor="middle">1M</text>
<text class="tick" x="650.0" y="274" text-anchor="middle">10M</text>
<line class="axis" x1="64" y1="256" x2="650" y2="256"/>
<text class="axl" x="357.0" y="294" text-anchor="middle">genes × samples</text>
<g class="line"><title>R read.delim</title><polyline points="87.2,146.3 403.4,96.3 579.8,67.8"/>
<circle cx="87.2" cy="146.3" r="4"><title>R read.delim · 120k: 65 ms</title></circle>
<circle cx="403.4" cy="96.3" r="4"><title>R read.delim · 1.4M: 436 ms</title></circle>
<circle cx="579.8" cy="67.8" r="4"><title>R read.delim · 5.8M: 1.3 s</title></circle>
</g>
<g class="line"><title>R data.table::fread</title><polyline points="87.2,198.3 403.4,164.1 579.8,151.7"/>
<circle cx="87.2" cy="198.3" r="4"><title>R data.table::fread · 120k: 9.0 ms</title></circle>
<circle cx="403.4" cy="164.1" r="4"><title>R data.table::fread · 1.4M: 33 ms</title></circle>
<circle cx="579.8" cy="151.7" r="4"><title>R data.table::fread · 5.8M: 53 ms</title></circle>
</g>
<g class="line gb green"><title>genomeblocks</title><polyline points="87.2,171.7 403.4,145.2 579.8,119.7"/>
<circle cx="87.2" cy="171.7" r="4"><title>genomeblocks · 120k: 25 ms</title></circle>
<circle cx="403.4" cy="145.2" r="4"><title>genomeblocks · 1.4M: 68 ms</title></circle>
<circle cx="579.8" cy="119.7" r="4"><title>genomeblocks · 5.8M: 179 ms</title></circle>
</g>
<text class="lab" x="660" y="71.8">R read.delim</text>
<line class="leader" x1="585.8" y1="67.8" x2="656" y2="67.8"/>
<text class="lab gbl" x="660" y="123.7">genomeblocks</text>
<line class="leader" x1="585.8" y1="119.7" x2="656" y2="119.7"/>
<text class="lab" x="660" y="155.7">R data.table::fread</text>
<line class="leader" x1="585.8" y1="151.7" x2="656" y2="151.7"/>
</svg>
</div><figcaption><strong>Reading a featureCounts matrix</strong> — genomeblocks against R's <code>read.delim</code> and <code>data.table::fread</code>.</figcaption></figure>

| genomeblocks vs R, max \|Δ\| | 20k × 6 | 60k × 24 | 60k × 96 |
|---|---|---|---|
| `read quant.sf files` vs tximport (txOut) | identical | identical | identical |
| `to_genes (counts)` vs tximport::summarizeToGene | identical | identical | identical |
| `to_genes (scaled_tpm)` vs tximport::summarizeToGene | 1.5e-10 | 5.6e-9 | 4.9e-9 |
| `to_genes (length_scaled_tpm)` vs tximport::summarizeToGene | 4.5e-11 | 8.1e-10 | 1.2e-9 |
| `size_factors` vs DESeq2 | 8.9e-16 | 1.1e-15 | 1.6e-15 |
| `tmm` vs edgeR calcNormFactors | 4.4e-16 | 4.4e-16 | 4.4e-16 |
| `log_cpm (tmm)` vs edgeR cpm(log=TRUE) | 5.3e-14 | 5.2e-14 | 5.3e-14 |
| `filter_by_expr` vs edgeR filterByExpr | identical | identical | identical |

**Exactness**: the largest absolute difference between the genomeblocks and R matrices (counts are of order 10³, factors of order 1; `identical` = every entry equal).

## HiChIP short-range track
{: .sec-purple #shortrange }

Measured with genomeblocks 2.0.0.

From allValidPairs to a coverage bigWig: **17 s** and 1.0 GB peak memory with `genomeblocks.hichip`, against 2.3 min and 1.9 GB for the `awk | sort | bedtools` recipe, with the same ends and a byte-identical bedGraph.

<details class="gb-table"><summary>Steps</summary><table><thead><tr><th>implementation</th><th>step</th><th>time</th><th>peak memory</th></tr></thead><tbody><tr><td>shell</td><td>extract ends (awk)</td><td>6.1 s</td><td>20 MB</td></tr><tr><td>shell</td><td>fragments + sort + genomecov</td><td>2.0 min</td><td>1,903 MB</td></tr><tr><td>shell</td><td>bedGraph -&gt; bigWig</td><td>8.9 s</td><td>–</td></tr><tr><td>genomeblocks</td><td>ends</td><td>4.5 s</td><td>–</td></tr><tr><td>genomeblocks</td><td>write BED</td><td>897 ms</td><td>–</td></tr><tr><td>genomeblocks</td><td>coverage (bedGraph)</td><td>3.6 s</td><td>–</td></tr><tr><td>genomeblocks</td><td>bigWig</td><td>7.8 s</td><td>–</td></tr></tbody></table></details>

## HiChIP loops (FitHiChIP)
{: .sec-purple #loops }

Measured with genomeblocks 2.0.1.

`genomeblocks.fithichip` fits FitHiChIP's peak-to-all model (equal-occupancy distance spline, coverage-bias regression, binomial test, BH, merging of adjacent loops) on the pixels of a cooler, and is compared with FitHiChIP 11.0 run on the same cooler and peaks.

On the synthetic HiChIP cooler: **2.5 s** and 0.3 GB against 5.4 min for FitHiChIP; 277,102 tested pairs, 52,797 loops and 39,813 merged loops, the same as FitHiChIP's; IGV files identical but for 28 of 92,610 lines (last digit of −log10 q); P and q within 2e-06 (relative).

The HiChIP samples, measured with genomeblocks 3.0.0, are in [Compared with the original programs on real data](#real-fithichip).

## HiChIP loops (MAPS)
{: .sec-purple #maps }

Measured with genomeblocks 2.0.1.

`genomeblocks.maps` reproduces MAPS (feather's short / long split, AND / XOR bin pairs, zero-truncated Poisson regression per chromosome as VGAM fits it, two-pass refit, BH, 15 kb clusters) from a pairs file, and is compared with MAPS run on the same pairs and peaks.

On the synthetic HiChIP pairs: **4.7 s** and 0.9 GB against 49 s for MAPS (after 19 s writing its per-chromosome input files); 162,412 tested bin pairs and 23,941 reported loops, the same as MAPS's; expected within 5e-15, P and fdr within 6e-14 (relative).

The HiChIP samples, measured with genomeblocks 3.0.0, are in [Compared with the original programs on real data](#real-maps).

## Hi-C / HiChIP loops (Mustache)
{: .sec-purple #mustache }

Measured with genomeblocks 2.0.1.

`genomeblocks` runs Mustache's multi-scale loop caller (diagonal-wise local z-scores, difference-of-Gaussian scale space in overlapping blocks, exponential P, BH, sparsity and diagonal-enrichment filters) on the pixels of a balanced cooler, and is compared with Mustache 1.3.3 on the same cooler, both with 4 cores.

On a synthetic 5 kb cooler (chr21 + chr22, 1,488 planted loops): **8.0 s** and 1.2 GB against 73 s for Mustache; 660 loops, the same as Mustache's, FDR within 2e-12 (relative; 653 identical to the bit).

The HiChIP samples, measured with genomeblocks 3.0.0, are in [Compared with the original programs on real data](#real-mustache).

## Hi-C loops (HiCCUPS)
{: .sec-purple #hiccups }

Measured with genomeblocks 2.0.1.

`genomeblocks.hiccups` reproduces Juicer's HiCCUPS (`juicer_tools 2.13.06 hiccups --cpu`, the ENCODE pipeline's version) on an .mcool: expected by distance, the four local backgrounds, lambda-chunk Poisson FDR thresholds, clustering and the 5 / 10 / 25 kb merge. Fed Juicer's SCALE vectors and expected, it is compared with Juicer file by file.

On the synthetic Hi-C map (8 threads / workers): **10 s** against 2.7 min for Juicer; 182 merged loops, Juicer's output files all byte-identical; with the cooler's own balancing weights 11 s.

The runs on a HiChIP sample, measured with genomeblocks 3.0.0, are in [Compared with the original programs on real data](#real-hiccups).

## Import cost
{: .sec-navy #import }

Measured with genomeblocks 2.0.0.

`import genomeblocks` is lazy, and `from genomeblocks import Loci` costs **201 ms** on top of starting Python (37 ms): matplotlib, pandas, scipy and graph-tool load only when a function needs them.

<figure class="gb-fig gb-chart"><div class="gb-fig-body">
<svg class="gbc" viewBox="0 0 880 238" role="img" aria-label="Import cost" xmlns="http://www.w3.org/2000/svg">
<line class="grid" x1="300.0" y1="8" x2="300.0" y2="212"/>
<text class="tick" x="300.0" y="228" text-anchor="middle">1 ms</text>
<line class="grid" x1="421.0" y1="8" x2="421.0" y2="212"/>
<text class="tick" x="421.0" y="228" text-anchor="middle">10 ms</text>
<line class="grid" x1="542.0" y1="8" x2="542.0" y2="212"/>
<text class="tick" x="542.0" y="228" text-anchor="middle">100 ms</text>
<line class="grid" x1="663.0" y1="8" x2="663.0" y2="212"/>
<text class="tick" x="663.0" y="228" text-anchor="middle">1 s</text>
<line class="grid" x1="784.0" y1="8" x2="784.0" y2="212"/>
<text class="tick" x="784.0" y="228" text-anchor="middle">10 s</text>
<g class="row gb navy"><title>import genomeblocks: 13 ms</title>
<rect class="hit" x="0" y="8.0" width="880" height="28"/>
<line class="rowline" x1="300" y1="22.0" x2="784" y2="22.0"/>
<text class="lab" x="286" y="26.0" text-anchor="end">import genomeblocks</text>
<circle class="dot" cx="436.3" cy="22.0" r="5.5"/>
<text class="val" x="447.3" y="26.0">13 ms</text>
</g>
<g class="row gb navy"><title>+ Locus: 28 ms</title>
<rect class="hit" x="0" y="36.0" width="880" height="28"/>
<line class="rowline" x1="300" y1="50.0" x2="784" y2="50.0"/>
<text class="lab" x="286" y="54.0" text-anchor="end">+ Locus</text>
<circle class="dot" cx="474.8" cy="50.0" r="5.5"/>
<text class="val" x="485.8" y="54.0">28 ms</text>
</g>
<g class="row gb navy"><title>+ Architecture (graph-tool): 155 ms</title>
<rect class="hit" x="0" y="64.0" width="880" height="28"/>
<line class="rowline" x1="300" y1="78.0" x2="784" y2="78.0"/>
<text class="lab" x="286" y="82.0" text-anchor="end">+ Architecture (graph-tool)</text>
<circle class="dot" cx="564.9" cy="78.0" r="5.5"/>
<text class="val" x="575.9" y="82.0">155 ms</text>
</g>
<g class="row gb navy"><title>+ Genes: 178 ms</title>
<rect class="hit" x="0" y="92.0" width="880" height="28"/>
<line class="rowline" x1="300" y1="106.0" x2="784" y2="106.0"/>
<text class="lab" x="286" y="110.0" text-anchor="end">+ Genes</text>
<circle class="dot" cx="572.3" cy="106.0" r="5.5"/>
<text class="val" x="583.3" y="110.0">178 ms</text>
</g>
<g class="row gb navy"><title>+ Loci (pulls signal, motifs, atlas, bedpe): 201 ms</title>
<rect class="hit" x="0" y="120.0" width="880" height="28"/>
<line class="rowline" x1="300" y1="134.0" x2="784" y2="134.0"/>
<text class="lab" x="286" y="138.0" text-anchor="end">+ Loci (pulls signal, motifs, atlas, bedpe)</text>
<circle class="dot" cx="578.8" cy="134.0" r="5.5"/>
<text class="val" x="589.8" y="138.0">201 ms</text>
</g>
<g class="row gb navy"><title>+ browser (matplotlib): 544 ms</title>
<rect class="hit" x="0" y="148.0" width="880" height="28"/>
<line class="rowline" x1="300" y1="162.0" x2="784" y2="162.0"/>
<text class="lab" x="286" y="166.0" text-anchor="end">+ browser (matplotlib)</text>
<circle class="dot" cx="631.0" cy="162.0" r="5.5"/>
<text class="val" x="642.0" y="166.0">544 ms</text>
</g>
<g class="row gb navy"><title>everything: 627 ms</title>
<rect class="hit" x="0" y="176.0" width="880" height="28"/>
<line class="rowline" x1="300" y1="190.0" x2="784" y2="190.0"/>
<text class="lab" x="286" y="194.0" text-anchor="end">everything</text>
<circle class="dot" cx="638.5" cy="190.0" r="5.5"/>
<text class="val" x="649.5" y="194.0">627 ms</text>
</g>
</svg>
</div><figcaption><strong>Import cost</strong> above <code>python -c pass</code>, fresh process each (cumulative statements; log scale).</figcaption></figure>

## Reproduce
{: .sec-navy #reproduce }

```bash
cd benchmarks
python make_data.py            # synthetic hg38-shaped data, ~1.5 GB
PY=python ./run_all.sh         # every bench, one at a time
python build_site.py           # this page: docs/benchmarks/index.md
```

External baselines are found on `PATH` (bedtools, deepTools `computeMatrix`,
cooler) or via `FIMO=`. The data are synthetic and seeded, laid out on real hg38
chromosome sizes; motifs are the JASPAR CORE vertebrate collection.

<p class="gb-env">Package versions of the genomeblocks 2.0.0 runs: genomeblocks 2.0.0, numpy 2.3.4, scipy 1.16.3, pandas 2.3.3, polars 1.44.2, pyarrow 21.0.0, narwhals 2.26.0, pybigtools 0.2.5, pyBigWig 0.3.24, cgranges installed, ncls installed, pyranges 0.1.4, bioframe 0.8.0, pybedtools 0.12.1, lightmotif 0.10.0, Bio 1.86, MOODS installed, graph_tool 2.98 (commit c96a6bf3, ), igraph 1.0.0, networkx 3.6.1, intervaltree installed, bedtools v2.31.1</p>

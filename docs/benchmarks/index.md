---
title: Benchmarks
layout: default
nav_order: 9
has_children: true
permalink: /benchmarks/
---

# Benchmarks
{: .no_toc }

How fast each building block is against the tools people would otherwise use.
Each section says which genomeblocks version it was measured with: the first
section holds the measurements made on version 3, the others were measured on
2.0.0 and 2.0.1. Every comparison first checks that the tools return the same
answer; timings are medians of 3–5 runs after a warm-up.
{: .fs-5 .fw-300 }

<p class="gb-env">Intel(R) Xeon(R) Gold 6130 CPU @ 2.10GHz · 64 cores · 811 GB RAM ·
Python 3.12.12 · synthetic hg38-shaped data (seeded) · benchmarks ran one at a time and use at
most 8 worker processes</p>

<div class="gb-tiles">
<div class="gb-tile green"><span class="tile-label">One overlap lookup</span><span class="tile-value">14 µs</span><span class="tile-ctx">on 100k peaks: 105× faster than pyranges, 383× than bioframe (genomeblocks 2.0.0)</span></div>
<div class="gb-tile green"><span class="tile-label">bigWig → heatmap matrix</span><span class="tile-value">98×</span><span class="tile-ctx">faster than deepTools computeMatrix on one core (13k vs 137 regions/s) (genomeblocks 2.0.0)</span></div>
<div class="gb-tile navy"><span class="tile-label">Motif scanning</span><span class="tile-value">182×</span><span class="tile-ctx">faster than MEME FIMO, 259× faster than Biopython (genomeblocks 2.0.0)</span></div>
<div class="gb-tile purple"><span class="tile-label">Hi-C pair counting</span><span class="tile-value">1.6M/s</span><span class="tile-ctx">read pairs into 50 kb windows: 2.9× the rate of cooler cload (genomeblocks 2.0.0)</span></div>
<div class="gb-tile navy"><span class="tile-label">to_genes vs tximport</span><span class="tile-value">max |Δ| 1.2e-9</span><span class="tile-ctx">same gene counts as summarizeToGene at 210,070 transcripts × 96 samples; 1.1 s against 2.8 s in R (genomeblocks 2.0.1)</span></div>
<div class="gb-tile green"><span class="tile-label">Reading quant.sf</span><span class="tile-value">2.0×</span><span class="tile-ctx">faster than tximport's readr path for 96 files, same numbers (genomeblocks 2.0.1)</span></div>
<div class="gb-tile navy"><span class="tile-label">TMM factors</span><span class="tile-value">max |Δ| 4.4e-16</span><span class="tile-ctx">against edgeR at 60,000 genes × 96 samples (genomeblocks 2.0.1)</span></div>
<div class="gb-tile purple"><span class="tile-label">HiChIP loops vs FitHiChIP</span><span class="tile-value">131×</span><span class="tile-ctx">synthetic cooler: 2.5 s vs 5.4 min, same loops (genomeblocks 2.0.1)</span></div>
<div class="gb-tile purple"><span class="tile-label">HiChIP loops vs MAPS</span><span class="tile-value">10×</span><span class="tile-ctx">synthetic pairs: 4.7 s vs 49 s, same loops (genomeblocks 2.0.1)</span></div>
<div class="gb-tile purple"><span class="tile-label">Hi-C loops vs Mustache</span><span class="tile-value">9.1×</span><span class="tile-ctx">synthetic cooler: 8.0 s vs 73 s, same loops (genomeblocks 2.0.1)</span></div>
<div class="gb-tile purple"><span class="tile-label">Hi-C loops vs HiCCUPS</span><span class="tile-value">16×</span><span class="tile-ctx">synthetic map: 10 s vs 2.7 min, all byte-identical (genomeblocks 2.0.1)</span></div>
</div>

{: .note }
> **How does genomeblocks compare with the field?** The [Landscape]({{ '/benchmarks/landscape/' | relative_url }}) page lists every tool that does each building block's job — bedtools, GenomicRanges, pyranges, deepTools, HOMER, ChIPseeker, MEME, GIGGLE, LOLA, cooler, DESeq2, edgeR and some two hundred and seventy more — and scores the ones that run here on accuracy, scalability, stability and usability.

1. TOC
{:toc}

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

Measured with genomeblocks 2.0.1.

salmon-style `quant.sf` files over GENCODE-shaped GTFs at three sizes (20,000 genes / 70,028 transcripts × 6 samples, 60,000 genes / 210,070 transcripts × 24 samples, 60,000 genes / 210,070 transcripts × 96 samples), read and summarised to genes as tximport does; the summed gene counts normalised as edgeR and DESeq2 do. Every genomeblocks number is checked against R (tximport 1.34.0, readr 2.1.6, DESeq2 1.46.0, edgeR 4.4.0, data.table 1.18.6.1); the last table gives the largest absolute difference over every entry of each matrix, at every size. Wall time, log scales, genomeblocks in colour.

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
<g class="line"><title>R tximport (txOut)</title><polyline points="185.8,205.1 396.6,132.1 514.2,62.5"/>
<circle cx="185.8" cy="205.1" r="4"><title>R tximport (txOut) · 420k: 428 ms</title></circle>
<circle cx="396.6" cy="132.1" r="4"><title>R tximport (txOut) · 5M: 3.4 s</title></circle>
<circle cx="514.2" cy="62.5" r="4"><title>R tximport (txOut) · 20M: 25 s</title></circle>
</g>
<g class="line gb green"><title>genomeblocks (polars)</title><polyline points="185.8,227.9 396.6,147.7 514.2,86.7"/>
<circle cx="185.8" cy="227.9" r="4"><title>genomeblocks (polars) · 420k: 223 ms</title></circle>
<circle cx="396.6" cy="147.7" r="4"><title>genomeblocks (polars) · 5M: 2.2 s</title></circle>
<circle cx="514.2" cy="86.7" r="4"><title>genomeblocks (polars) · 20M: 13 s</title></circle>
</g>
<text class="lab" x="660" y="66.5">R tximport (txOut)</text>
<line class="leader" x1="520.2" y1="62.5" x2="656" y2="62.5"/>
<text class="lab gbl" x="660" y="90.7">genomeblocks (polars)</text>
<line class="leader" x1="520.2" y1="86.7" x2="656" y2="86.7"/>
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
<g class="line"><title>to_genes · R summarizeToGene</title><polyline points="185.8,161.0 396.6,123.0 514.2,107.5"/>
<circle cx="185.8" cy="161.0" r="4"><title>to_genes · R summarizeToGene · 420k: 372 ms</title></circle>
<circle cx="396.6" cy="123.0" r="4"><title>to_genes · R summarizeToGene · 5M: 1.6 s</title></circle>
<circle cx="514.2" cy="107.5" r="4"><title>to_genes · R summarizeToGene · 20M: 2.8 s</title></circle>
</g>
<g class="line"><title>read + align + to_genes · R tximport</title><polyline points="185.8,138.7 396.6,91.6 514.2,52.6"/>
<circle cx="185.8" cy="138.7" r="4"><title>read + align + to_genes · R tximport · 420k: 868 ms</title></circle>
<circle cx="396.6" cy="91.6" r="4"><title>read + align + to_genes · R tximport · 5M: 5.2 s</title></circle>
<circle cx="514.2" cy="52.6" r="4"><title>read + align + to_genes · R tximport · 20M: 23 s</title></circle>
</g>
<g class="line gb navy"><title>to_genes · genomeblocks</title><polyline points="185.8,231.9 396.6,167.3 514.2,132.8"/>
<circle cx="185.8" cy="231.9" r="4"><title>to_genes · genomeblocks · 420k: 25 ms</title></circle>
<circle cx="396.6" cy="167.3" r="4"><title>to_genes · genomeblocks · 5M: 292 ms</title></circle>
<circle cx="514.2" cy="132.8" r="4"><title>to_genes · genomeblocks · 20M: 1.1 s</title></circle>
</g>
<g class="line gb navy"><title>read + align + to_genes · genomeblocks</title><polyline points="185.8,154.2 396.6,101.9 514.2,64.0"/>
<circle cx="185.8" cy="154.2" r="4"><title>read + align + to_genes · genomeblocks · 420k: 482 ms</title></circle>
<circle cx="396.6" cy="101.9" r="4"><title>read + align + to_genes · genomeblocks · 5M: 3.5 s</title></circle>
<circle cx="514.2" cy="64.0" r="4"><title>read + align + to_genes · genomeblocks · 20M: 15 s</title></circle>
</g>
<text class="lab" x="660" y="56.6">read + align + to_genes · R tximport</text>
<line class="leader" x1="520.2" y1="52.6" x2="656" y2="52.6"/>
<text class="lab gbl" x="660" y="70.6">read + align + to_genes · genomeblocks</text>
<line class="leader" x1="520.2" y1="66.6" x2="656" y2="66.6"/>
<text class="lab" x="660" y="111.5">to_genes · R summarizeToGene</text>
<line class="leader" x1="520.2" y1="107.5" x2="656" y2="107.5"/>
<text class="lab gbl" x="660" y="136.8">to_genes · genomeblocks</text>
<line class="leader" x1="520.2" y1="132.8" x2="656" y2="132.8"/>
</svg>
</div><figcaption><strong>Transcripts → genes</strong> (<code>length_scaled_tpm</code>, the default): the summarising step alone against <code>summarizeToGene</code>, and end to end — files to a gene table — against <code>tximport()</code>.</figcaption></figure>

| normalise | 20k × 6 | 60k × 24 | 60k × 96 |
|---|---|---|---|
| `tmm` vs edgeR calcNormFactors | **28 ms** / 103 ms | **371 ms** / 1.3 s | **1.7 s** / 5.3 s |
| `size_factors` vs DESeq2 | **4.9 ms** / 12 ms | **51 ms** / 179 ms | **205 ms** / 681 ms |
| `log_cpm (tmm)` vs edgeR cpm(log=TRUE) | **1.6 ms** / 5.0 ms | **14 ms** / 40 ms | **60 ms** / 207 ms |
| `filter_by_expr` vs edgeR filterByExpr | **2.7 ms** / 2.0 ms | **16 ms** / 22 ms | **55 ms** / 107 ms |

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
<g class="line"><title>R read.delim</title><polyline points="87.2,137.5 403.4,89.2 579.8,63.8"/>
<circle cx="87.2" cy="137.5" r="4"><title>R read.delim · 120k: 91 ms</title></circle>
<circle cx="403.4" cy="89.2" r="4"><title>R read.delim · 1.4M: 572 ms</title></circle>
<circle cx="579.8" cy="63.8" r="4"><title>R read.delim · 5.8M: 1.5 s</title></circle>
</g>
<g class="line"><title>R data.table::fread</title><polyline points="87.2,195.5 403.4,157.8 579.8,141.5"/>
<circle cx="87.2" cy="195.5" r="4"><title>R data.table::fread · 120k: 10 ms</title></circle>
<circle cx="403.4" cy="157.8" r="4"><title>R data.table::fread · 1.4M: 42 ms</title></circle>
<circle cx="579.8" cy="141.5" r="4"><title>R data.table::fread · 5.8M: 78 ms</title></circle>
</g>
<g class="line gb green"><title>genomeblocks (polars)</title><polyline points="87.2,180.1 403.4,145.8 579.8,119.8"/>
<circle cx="87.2" cy="180.1" r="4"><title>genomeblocks (polars) · 120k: 18 ms</title></circle>
<circle cx="403.4" cy="145.8" r="4"><title>genomeblocks (polars) · 1.4M: 66 ms</title></circle>
<circle cx="579.8" cy="119.8" r="4"><title>genomeblocks (polars) · 5.8M: 178 ms</title></circle>
</g>
<text class="lab" x="660" y="67.8">R read.delim</text>
<line class="leader" x1="585.8" y1="63.8" x2="656" y2="63.8"/>
<text class="lab gbl" x="660" y="123.8">genomeblocks (polars)</text>
<line class="leader" x1="585.8" y1="119.8" x2="656" y2="119.8"/>
<text class="lab" x="660" y="145.5">R data.table::fread</text>
<line class="leader" x1="585.8" y1="141.5" x2="656" y2="141.5"/>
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

<details class="gb-table" open><summary>HiChIP samples</summary><table><thead><tr><th>sample</th><th>tested pairs</th><th>loops</th><th>merged</th><th>FitHiChIP</th><th>genomeblocks</th><th>speed-up</th><th>same result</th><th>IGV files</th><th>FitHiChIP run</th></tr></thead><tbody><tr><td>K5K19 (4 M read pairs)</td><td>466,408</td><td>7,401</td><td>5,636</td><td>22.1 min</td><td>2.9 s</td><td>464×</td><td>yes (P, q within 8e-08)</td><td>byte-identical</td><td>IntType 3</td></tr><tr><td>CM</td><td>9,593,124</td><td>222,482</td><td>115,768</td><td>273.5 min</td><td>20 s</td><td>819×</td><td>yes</td><td>identical but for 28 of 338,250 lines (last digit of −log10 q)</td><td>IntType 5 (all four interaction types)</td></tr><tr><td>mESC</td><td>52,256,865</td><td>482,351</td><td>244,760</td><td>885.4 min</td><td>89 s</td><td>598×</td><td>yes</td><td>identical but for 1 of 727,111 lines (last digit of −log10 q)</td><td>IntType 5 (all four interaction types)</td></tr><tr><td>GM12878</td><td>36,178,586</td><td>1,115,590</td><td>398,112</td><td>1005.0 min</td><td>65 s</td><td>933×</td><td>yes</td><td>identical but for 5 of 1,513,702 lines (last digit of −log10 q)</td><td>IntType 5 (all four interaction types)</td></tr><tr><td>K562</td><td>33,197,566</td><td>1,222,113</td><td>439,048</td><td>1159.6 min</td><td>61 s</td><td>1,138×</td><td>yes</td><td>identical but for 11 of 1,661,161 lines (last digit of −log10 q)</td><td>IntType 5 (all four interaction types)</td></tr></tbody></table></details>

FitHiChIP times are the wall times of the original runs (nf-core / Nextflow traces, one core); the loop sets are compared with those runs' output files. Where FitHiChIP kept its table of tested pairs, P and q are compared pair by pair.

## HiChIP loops (MAPS)
{: .sec-purple #maps }

Measured with genomeblocks 2.0.1.

`genomeblocks.maps` reproduces MAPS (feather's short / long split, AND / XOR bin pairs, zero-truncated Poisson regression per chromosome as VGAM fits it, two-pass refit, BH, 15 kb clusters) from a pairs file, and is compared with MAPS run on the same pairs and peaks.

On the synthetic HiChIP pairs: **4.7 s** and 0.9 GB against 49 s for MAPS (after 19 s writing its per-chromosome input files); 162,412 tested bin pairs and 23,941 reported loops, the same as MAPS's; expected within 5e-15, P and fdr within 6e-14 (relative).

<details class="gb-table" open><summary>HiChIP samples</summary><table><thead><tr><th>sample</th><th>tested bin pairs</th><th>loops</th><th>MAPS</th><th>genomeblocks</th><th>speed-up</th><th>same result</th><th>MAPS run</th></tr></thead><tbody><tr><td>K5K19 (6.4 M pairs)</td><td>352,678</td><td>396</td><td>53 s</td><td>11 s</td><td>4.9×</td><td>yes (P, fdr within 8e-14)</td><td>MAPS with VGAM 1.1-2</td></tr><tr><td>CM (114 M pairs)</td><td>6,804,225</td><td>61,894</td><td>15.1 min</td><td>99 s</td><td>9.2×</td><td>yes (P, fdr within 2e-10)</td><td>MAPS with VGAM 1.1-2 (1.1-14 stops on this sample)</td></tr></tbody></table></details>

MAPS times are MAPS.py + regression + formatting on the per-chromosome files feather would write from the same pairs; genomeblocks' include reading the pairs file.

## Hi-C / HiChIP loops (Mustache)
{: .sec-purple #mustache }

Measured with genomeblocks 2.0.1.

`genomeblocks` runs Mustache's multi-scale loop caller (diagonal-wise local z-scores, difference-of-Gaussian scale space in overlapping blocks, exponential P, BH, sparsity and diagonal-enrichment filters) on the pixels of a balanced cooler, and is compared with Mustache 1.3.3 on the same cooler, both with 4 cores.

On a synthetic 5 kb cooler (chr21 + chr22, 1,488 planted loops): **8.0 s** and 1.2 GB against 73 s for Mustache; 660 loops, the same as Mustache's, FDR within 2e-12 (relative; 653 identical to the bit).

<details class="gb-table" open><summary>HiChIP samples</summary><table><thead><tr><th>sample</th><th>loops</th><th>Mustache</th><th>genomeblocks</th><th>speed-up</th><th>same loops</th><th>FDR (max rel. diff.)</th><th>Mustache run</th></tr></thead><tbody><tr><td>CM HiChIP 10 kb</td><td>4,290</td><td>10.5 min</td><td>41 s</td><td>15×</td><td>yes</td><td>3e-12</td><td>iPSC-CM H3K27ac HiChIP, cooler balance (ICE); mustache -p 4</td></tr><tr><td>CM HiChIP 5 kb</td><td>760</td><td>20.3 min</td><td>2.3 min</td><td>8.9×</td><td>yes</td><td>2e-12</td><td>iPSC-CM H3K27ac HiChIP, cooler balance (ICE); mustache -p 4</td></tr><tr><td>K5K19 HiChIP 5 kb (subset)</td><td>0</td><td>15.7 min</td><td>2.7 s</td><td>351×</td><td>yes</td><td>0e+00</td><td>small HiChIP subset: every block under Mustache&#x27;s 10 000 tested pixels; mustache -p 4</td></tr><tr><td>GM12878 HiChIP 5 kb</td><td>2,159</td><td>21.1 min</td><td>2.4 min</td><td>8.8×</td><td>yes</td><td>7e-12</td><td>GM12878 H3K27ac HiChIP, cooler balance (ICE); mustache -p 4</td></tr></tbody></table></details>

Mustache times are the wall times of `mustache -p 4` on the same balanced coolers; the loop sets and FDRs are compared with those runs' output files.

## Hi-C loops (HiCCUPS)
{: .sec-purple #hiccups }

Measured with genomeblocks 2.0.1.

`genomeblocks.hiccups` reproduces Juicer's HiCCUPS (`juicer_tools 2.13.06 hiccups --cpu`, the ENCODE pipeline's version) on an .mcool: expected by distance, the four local backgrounds, lambda-chunk Poisson FDR thresholds, clustering and the 5 / 10 / 25 kb merge. Fed Juicer's SCALE vectors and expected, it is compared with Juicer file by file.

On the synthetic Hi-C map (8 threads / workers): **10 s** against 2.7 min for Juicer; 182 merged loops, Juicer's output files all byte-identical; with the cooler's own balancing weights 11 s.

<details class="gb-table" open><summary>Samples</summary><table><thead><tr><th>sample</th><th>merged loops</th><th>Juicer</th><th>genomeblocks</th><th>speed-up</th><th>output files</th><th>note</th></tr></thead><tbody><tr><td>CM</td><td>21,413</td><td>35.8 min (32 threads)</td><td>3.0 min (32 workers)</td><td>12×</td><td>same rows; only fdrBL, fdrDonut, fdrH, fdrV differ</td><td>CM HiChIP H3K27ac, 114M pairs</td></tr></tbody></table></details>

Juicer ran with several threads here. Its CPU path updates the shared FDR histograms without a lock (`GPUOutputContainer.updateHistograms` is synchronized per tile), so the q-value columns (`fdrBL/Donut/H/V`) of a multi-threaded run lose counts and change from run to run; every other column, the pixel and loop sets and the thresholds match. genomeblocks reproduces the single-thread run byte for byte (synthetic map).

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

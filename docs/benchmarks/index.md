---
title: Benchmarks
layout: default
nav_order: 9
permalink: /benchmarks/
---

# Benchmarks
{: .no_toc }

How fast the building blocks of genomeblocks are, next to the tools people
would otherwise use. Each section says which genomeblocks version its numbers
were measured with. The first section holds the measurements made on the
version 3 code.
The sections after it were measured with genomeblocks 2.0.0 and 3.0.0.
Every speed comparison first checks that the tools return the same answer.
Timings are medians of 3–5 runs after a warm-up unless a section says otherwise.
{: .fs-5 .fw-300 }

<p class="gb-env">Intel(R) Xeon(R) Gold 6130 CPU @ 2.10GHz · 64 cores · 811 GB RAM ·
Python 3.12.12 · benchmarks ran one at a time</p>

<div class="gb-tiles">
<div class="gb-tile green"><span class="tile-label">One overlap lookup</span><span class="tile-value">14 µs</span><span class="tile-ctx">on 100k peaks: 105× faster than pyranges, 383× than bioframe (genomeblocks 2.0.0)</span></div>
</div>

1. TOC
{:toc}

## Version 3
{: .sec-green #version-3 }

These numbers were measured on the version 3 code with the scripts named in the last column, on the machine above, in one process. The interval tables are the benchmark peaks, MboI fragments of hg38 and a GENCODE annotation; the times are medians of 3–5 runs after a warm-up.

| part | operation | data | time | script |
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
| Genes | Genes.read | gencode.v38.basic.annotation.gtf: 60,649 genes, 111,832 transcripts, 1,580,709 feature records | 1.5 s | `bench_genes_api.py` |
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

<details class="gb-table"><summary>All Loci timings</summary><table><thead><tr><th>op</th><th>engine</th><th>n = 1k</th><th>n = 10k</th><th>n = 100k</th><th>n = 1M</th></tr></thead><tbody><tr><td>intersect</td><td>genomeblocks</td><td>268 µs</td><td>901 µs</td><td>7.4 ms</td><td>87 ms</td></tr><tr><td>intersect</td><td>pyranges</td><td>49 ms</td><td>44 ms</td><td>62 ms</td><td>336 ms</td></tr><tr><td>intersect</td><td>bioframe</td><td>7.3 ms</td><td>12 ms</td><td>61 ms</td><td>1.0 s</td></tr><tr><td>intersect</td><td>bedtools (CLI)</td><td>16 ms</td><td>36 ms</td><td>169 ms</td><td>1.8 s</td></tr><tr><td>intersect</td><td>intervaltree</td><td>24 ms</td><td>464 ms</td><td>22 s</td><td>–</td></tr><tr><td>intersect</td><td>naive double loop</td><td>36 ms</td><td>2.2 s</td><td>–</td><td>–</td></tr><tr><td>merge</td><td>genomeblocks</td><td>366 µs</td><td>2.0 ms</td><td>18 ms</td><td>135 ms</td></tr><tr><td>merge</td><td>pyranges</td><td>28 ms</td><td>30 ms</td><td>52 ms</td><td>164 ms</td></tr><tr><td>merge</td><td>bioframe</td><td>16 ms</td><td>23 ms</td><td>102 ms</td><td>699 ms</td></tr><tr><td>merge</td><td>bedtools (CLI)</td><td>27 ms</td><td>92 ms</td><td>543 ms</td><td>5.1 s</td></tr><tr><td>read</td><td>genomeblocks</td><td>2.2 ms</td><td>6.6 ms</td><td>56 ms</td><td>394 ms</td></tr><tr><td>read</td><td>pyranges</td><td>5.7 ms</td><td>13 ms</td><td>91 ms</td><td>928 ms</td></tr><tr><td>read</td><td>pandas.read_csv</td><td>1.5 ms</td><td>4.2 ms</td><td>29 ms</td><td>253 ms</td></tr></tbody></table></details>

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
<g class="row gb navy"><title>Genes.read (GTF parse): 609 ms</title>
<rect class="hit" x="0" y="148.0" width="880" height="28"/>
<line class="rowline" x1="300" y1="162.0" x2="784" y2="162.0"/>
<text class="lab" x="286" y="166.0" text-anchor="end">Genes.read (GTF parse)</text>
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

## Import cost
{: .sec-navy #import }

Measured with genomeblocks 3.0.0.

`import genomeblocks` is lazy. `from genomeblocks import Loci` costs **114 ms** on top of starting Python (37 ms).

<figure class="gb-fig gb-chart"><div class="gb-fig-body">
<svg class="gbc" viewBox="0 0 880 238" role="img" aria-label="Import cost" xmlns="http://www.w3.org/2000/svg">
<line class="grid" x1="300.0" y1="8" x2="300.0" y2="212"/>
<text class="tick" x="300.0" y="228" text-anchor="middle">1 ms</text>
<line class="grid" x1="461.3" y1="8" x2="461.3" y2="212"/>
<text class="tick" x="461.3" y="228" text-anchor="middle">10 ms</text>
<line class="grid" x1="622.7" y1="8" x2="622.7" y2="212"/>
<text class="tick" x="622.7" y="228" text-anchor="middle">100 ms</text>
<line class="grid" x1="784.0" y1="8" x2="784.0" y2="212"/>
<text class="tick" x="784.0" y="228" text-anchor="middle">1 s</text>
<g class="row gb navy"><title>import genomeblocks: 14 ms</title>
<rect class="hit" x="0" y="8.0" width="880" height="28"/>
<line class="rowline" x1="300" y1="22.0" x2="784" y2="22.0"/>
<text class="lab" x="286" y="26.0" text-anchor="end">import genomeblocks</text>
<circle class="dot" cx="482.7" cy="22.0" r="5.5"/>
<text class="val" x="493.7" y="26.0">14 ms</text>
</g>
<g class="row gb navy"><title>+ Locus: 111 ms</title>
<rect class="hit" x="0" y="36.0" width="880" height="28"/>
<line class="rowline" x1="300" y1="50.0" x2="784" y2="50.0"/>
<text class="lab" x="286" y="54.0" text-anchor="end">+ Locus</text>
<circle class="dot" cx="630.1" cy="50.0" r="5.5"/>
<text class="val" x="641.1" y="54.0">111 ms</text>
</g>
<g class="row gb navy"><title>+ Loci: 114 ms</title>
<rect class="hit" x="0" y="64.0" width="880" height="28"/>
<line class="rowline" x1="300" y1="78.0" x2="784" y2="78.0"/>
<text class="lab" x="286" y="82.0" text-anchor="end">+ Loci</text>
<circle class="dot" cx="631.6" cy="78.0" r="5.5"/>
<text class="val" x="642.6" y="82.0">114 ms</text>
</g>
<g class="row gb navy"><title>+ Genes: 115 ms</title>
<rect class="hit" x="0" y="92.0" width="880" height="28"/>
<line class="rowline" x1="300" y1="106.0" x2="784" y2="106.0"/>
<text class="lab" x="286" y="110.0" text-anchor="end">+ Genes</text>
<circle class="dot" cx="632.5" cy="106.0" r="5.5"/>
<text class="val" x="643.5" y="110.0">115 ms</text>
</g>
<g class="row gb navy"><title>+ Pairs: 139 ms</title>
<rect class="hit" x="0" y="120.0" width="880" height="28"/>
<line class="rowline" x1="300" y1="134.0" x2="784" y2="134.0"/>
<text class="lab" x="286" y="138.0" text-anchor="end">+ Pairs</text>
<circle class="dot" cx="645.6" cy="134.0" r="5.5"/>
<text class="val" x="656.6" y="138.0">139 ms</text>
</g>
<g class="row gb navy"><title>+ every public name: 301 ms</title>
<rect class="hit" x="0" y="148.0" width="880" height="28"/>
<line class="rowline" x1="300" y1="162.0" x2="784" y2="162.0"/>
<text class="lab" x="286" y="166.0" text-anchor="end">+ every public name</text>
<circle class="dot" cx="699.9" cy="162.0" r="5.5"/>
<text class="val" x="710.9" y="166.0">301 ms</text>
</g>
<g class="row gb navy"><title>+ Chain: 335 ms</title>
<rect class="hit" x="0" y="176.0" width="880" height="28"/>
<line class="rowline" x1="300" y1="190.0" x2="784" y2="190.0"/>
<text class="lab" x="286" y="194.0" text-anchor="end">+ Chain</text>
<circle class="dot" cx="707.4" cy="190.0" r="5.5"/>
<text class="val" x="718.4" y="194.0">335 ms</text>
</g>
</svg>
</div><figcaption><strong>Import cost</strong> above <code>python -c pass</code>, fresh process each (cumulative statements; log scale).</figcaption></figure>

## Reproduce
{: .sec-navy #reproduce }

```bash
cd benchmarks
python make_data.py            # synthetic hg38-shaped peak sets, seeded
PY=python ./run_all.sh         # bench_import and bench_loci, then this page
python build_site.py           # this page alone, docs/benchmarks/index.md
```

`bench_loci.py` and `bench_import.py` write the Loci and Import cost sections.
They run on the synthetic peaks of `make_data.py`, which are laid out on the
real hg38 chromosome sizes. `bench_loci.py` finds bedtools on `PATH` and times
intervaltree when it is installed.

`bench_intervals.py`, `bench_loci_api.py` and `bench_genes_api.py` make the
Version 3 table. They are run by name, as in `./run_all.sh intervals`.
`GB_BENCH_REAL` names a folder of real interval tables and `GB_BENCH_GTF` a
gene annotation. Version 3 replaced the script of the Genes section with
`bench_genes_api.py`.

<p class="gb-env">The genomeblocks 2.0.0 runs used genomeblocks 2.0.0, numpy 2.3.4, scipy 1.16.3, pandas 2.3.3, polars 1.44.2, pyarrow 21.0.0, narwhals 2.26.0, pybigtools 0.2.5, pyranges 0.1.4, bioframe 0.8.0, intervaltree installed, bedtools v2.31.1.</p>

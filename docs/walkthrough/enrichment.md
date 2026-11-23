---
title: "4. Motif & ChIP-Atlas enrichment"
parent: "Example: AR & FOXA1"
layout: default
nav_order: 4
---

# Motif & ChIP-Atlas enrichment
{: .no_toc }

Two complementary "what's different?" analyses: **sequence motifs** enriched in
each AR set, and **published TF datasets** (ChIP-Atlas) enriched in each set.
{: .fs-5 .fw-300 }

## Table of contents
{: .no_toc .text-delta }

1. TOC
{:toc}

---

# Motif enrichment

## The idea

If AR+F and AR−F are bound by different cofactors, their underlying DNA should
carry different transcription-factor **motifs**. We scan a motif library
across each set and ask which motifs are enriched relative to a background:
here all accessible chromatin, so we control for open-chromatin sequence
composition and find what is specific to each AR class.

## Scanning motifs into a matrix

Pass the FASTA path and the motif file straight to the scanner. The windows are
read through the FASTA index, so the genome is never loaded whole, and the file
is closed before the call returns:

```python
from genomeblocks.motifs import scan_motifs_matrix, bootstrap_enrichment

pool = accessible                           # background = ATAC union

mat_pf   = scan_motifs_matrix(ARpF, GENOME_FA, MOTIF_DB, r=250, workers=8)
mat_mf   = scan_motifs_matrix(ARmF, GENOME_FA, MOTIF_DB, r=250, workers=8)
mat_pool = scan_motifs_matrix(pool, GENOME_FA, MOTIF_DB, r=250, workers=8)
print(f"motif matrices: AR+F {mat_pf.shape}, AR-F {mat_mf.shape}, pool {mat_pool.shape}")
```

```
UserWarning: 4 of 72470 windows score 0: 0 on chromosomes missing from the FASTA, 4 running off a chromosome end, 0 holding letters other than A C G T N
motif matrices: AR+F (2515, 1595), AR-F (512, 1595), pool (72470, 1595)
```

`scan_motifs_matrix` takes a `Loci`, a FASTA (a path, a `{chrom: str}` dict or
a FASTA source) and a motif library, and returns a `pandas.DataFrame` shaped
**(loci x motifs)**: rows are the loci in their order (index = `uid`), columns
are motif names, and each cell is the motif's hit count in that locus's
**centre ± `r`** window, divided by the motif width by default (`norm=True`).
A hit is a position whose log2-odds score reaches `threshold` (13.0 by
default; `pvalue=` sets one cutoff per motif instead). The scan runs on
lightmotif. `MOTIF_DB` is HOCOMOCO v14 core in JASPAR count format:
`format='jaspar'`, the raw four-row count layout, is the default; pass
`'jaspar16'` for the bracketed layout, or `'transfac'`, `'uniprobe'` or
`'meme'`. Here the library holds 1,595 motifs. Four of the 72,470 pool windows
run off a chromosome end; they score 0, and one warning says so.

{: .note }
> Scanning the accessible pool is the slow step of this section: it is the
> largest set (10 s for the three scans here, on 8 processes). `workers` splits
> the scan over motifs; the default `None` uses half the cores. If you would
> rather hold the genome in memory, `gb.read_fasta(GENOME_FA)` returns a
> `{chrom: sequence}` dict that the scanner accepts in place of the path.

## Bootstrapped log-fold-change

`bootstrap_enrichment` compares the per-motif mean hit rate of each group to the
reference pool, with bootstrap resampling for stability:

```python
enr = bootstrap_enrichment({"AR+F": mat_pf, "AR-F": mat_mf},
                           ref=mat_pool, boot=100, sample=500, seed=0)
```

It returns one row per motif, sorted by name, with:

- `Factor`: the motif name;
- `mean_ref`: the mean rate in the background pool;
- `mean_<g>`, `LFC_<g>`: the mean rate and `log2((mean_g + pseudo)/(mean_ref + pseudo))`
  for each group (`pseudo=0.1`);
- `LFC`: when exactly two groups are given, the **difference** `LFC_AR+F −
  LFC_AR−F`, the motif's preference for one set over the other.

Each mean is the mean, over `boot` iterations, of the column means of `sample`
rows drawn without replacement (all rows when a matrix has fewer; AR−F has 512
rows, so here it takes 500 of them). All draws come from one generator seeded
with `seed`, so the result is reproducible.

Sorting by `LFC` puts AR+F-preferential motifs on top and AR−F-preferential ones
at the bottom:

```python
ranked = enr.sort_values("LFC", ascending=False)
ranked.head(10)[["Factor", "LFC", "LFC_AR+F", "LFC_AR-F"]]   # top in AR+F
ranked.tail(10)[["Factor", "LFC", "LFC_AR+F", "LFC_AR-F"]]   # top in AR-F
```

Top motifs in AR+F (FOXA1-dependent):

|  | Factor | LFC | LFC_AR+F | LFC_AR-F |
|---|---|---|---|---|
| 1439 | ZN671.H14CORE.0.P.C | 0.210842 | 0.201273 | -0.009569 |
| 1098 | TSH2.H14CORE.0.SG.A | 0.153191 | 0.149330 | -0.003861 |
| 240 | FOXA2.H14CORE.0.PSM.A | 0.126346 | 0.075877 | -0.050469 |
| 242 | FOXA3.H14CORE.0.PS.A | 0.108437 | 0.078202 | -0.030235 |
| 265 | FOXL2.H14CORE.0.PSM.A | 0.096419 | 0.069623 | -0.026797 |
| 266 | FOXM1.H14CORE.0.P.B | 0.091988 | 0.074143 | -0.017846 |
| 271 | FOXP1.H14CORE.0.PS.A | 0.091605 | 0.075136 | -0.016469 |
| 262 | FOXK1.H14CORE.0.PS.A | 0.089239 | 0.056245 | -0.032994 |
| 238 | FOXA1.H14CORE.0.P.B | 0.082882 | 0.052795 | -0.030086 |
| 1513 | ZN800.H14CORE.0.PSG.A | 0.075093 | 0.038774 | -0.036320 |

Top motifs in AR−F (FOXA1-independent), from the bottom of the ranking:

|  | Factor | LFC | LFC_AR+F | LFC_AR-F |
|---|---|---|---|---|
| 7 | ANDR.H14CORE.0.P.B | -0.152667 | 0.078639 | 0.231306 |
| 836 | PRGR.H14CORE.0.P.B | -0.091029 | 0.067898 | 0.158927 |
| 293 | GCR.H14CORE.0.PS.A | -0.085528 | 0.034008 | 0.119535 |
| 491 | KLF16.H14CORE.1.P.B | -0.079514 | -0.240093 | -0.160579 |
| 1559 | ZNF48.H14CORE.0.PSG.A | -0.071219 | -0.041029 | 0.030190 |
| 553 | MAZ.H14CORE.1.P.B | -0.070974 | -0.177320 | -0.106346 |
| 1122 | VEZF1.H14CORE.1.P.B | -0.063601 | -0.122012 | -0.058411 |
| 557 | MCR.H14CORE.0.S.B | -0.057377 | 0.027718 | 0.085095 |
| 1121 | VEZF1.H14CORE.0.P.C | -0.056297 | -0.148801 | -0.092504 |
| 506 | KMT2A.H14CORE.0.P.B | -0.053831 | -0.302884 | -0.249053 |

The **forkhead (FOX) motifs** fill seven of the ten AR+F-preferential rows:
the sequence signature of the FOXA1 pioneering that defines those sites. The
AR−F side is led by the steroid-receptor motifs: AR (`ANDR`), the progesterone
(`PRGR`), glucocorticoid (`GCR`) and mineralocorticoid (`MCR`) receptors, which
share AR's response element. FOXA1-independent AR sites carry a stronger AR
motif of their own.

---

# ChIP-Atlas enrichment

## The idea

Motifs tell you about *sequence*; ChIP-Atlas tells you about *measured binding*.
[ChIP-Atlas](https://chip-atlas.org) aggregates tens of thousands of public
ChIP-seq and ATAC experiments. `genomeblocks`' `Atlas` indexes their peak files
so you can ask: *which published datasets does my region set overlap more than
expected?* Using AR−F as the reference for AR+F (and the other way round) gives
a **differential** answer.

## Building the index

`Atlas.make` reads one BED file per track and keeps every interval of every
track in one index, so each count it reports is an exact interval overlap. It
takes a folder, a glob pattern or a list of paths:

```python
from genomeblocks import Atlas

atlas = Atlas.make(
    ATLAS_DIR, chrom_sizes=CHROMSIZES,
    meta=ATLAS_META,
    name_pattern=r"([^.]+)",                                # SRX...20.bed.gz -> SRX...
    meta_columns=["id", "antigen", "class", "cell_line"],   # meta TSV is header-less
    meta_id_col="id",
)
print(atlas)
```

```
UserWarning: 1,279,184 rows in 32576 tracks lie on chromosomes chrom_sizes lacks ('chrUn_KI270466v1', 'chrUn_KI270336v1', 'chrUn_KI270337v1', 'chrUn_KI270438v1', 'chrUn_KI270467v1', ...) and are dropped
Atlas(tracks=33368, intervals=116,715,799, genome_size=3,088,286,401)
```

The ChIP-Atlas folder holds 33,368 peak files (one `<SRX>.20.bed.gz` per hg38
experiment). `chrom_sizes` takes a `.chrom.sizes` path as here, a
`{chrom: length}` dict, a `Genome` with sizes (`gb.Genome.from_fasta(GENOME_FA)`)
or a cooler. Rows on chromosomes it lacks (here the unplaced contigs) are
dropped with one warning; a different naming style (`1` against `chr1`) raises
`ValueError`. The build read the files on worker processes (`workers=None`, half
the cores, by default) and took 60 s for these 116.7 million intervals; the
notebook's memory peaked at 4.3 GB during the step, against 1.6 GB before it.
The result is a table of its tracks (`len(atlas)`,
`atlas.head()`, `atlas.to_pandas()`), with the metadata columns joined.
`atlas.save("chipatlas_hg38")` writes the index into a folder, and
`Atlas.load("chipatlas_hg38")` reads it back in a later session without
reading the BED files again.

Two arguments are essential for the metadata to line up:

{: .warning }
> **`name_pattern`** extracts the track id from each file name. ChIP-Atlas
> files look like `SRX23002840.20.bed.gz`; `r"([^.]+)"` keeps just the
> accession (`SRX23002840`) so it matches the metadata id. Without it the track
> is named `SRX23002840.20`, no track matches an id, and `Atlas.make` raises
> `ValueError`.
>
> **`meta_columns` + `meta_id_col`** handle a **header-less** metadata TSV:
> passing `meta_columns` tells the reader there is no header row and names the
> columns; `meta_id_col` picks the one to join on. Omit these and the first data
> row is taken for the header.

## Differential GIGGLE scores

`atlas.giggle(query, ref=...)` scores every track as GIGGLE's `search -s`
does: a 2x2 table per track, a two-sided Fisher p-value, an odds ratio with a
pseudocount, and `giggle_score = log2(odds_ratio) × −log10(p)`. The query and
the reference are `Loci`. The result is a `DataFrame` with one row per track,
sorted by `giggle_score`:

```python
enr_pf = atlas.giggle(ARpF, ref=ARmF)    # tracks enriched in AR+F over AR-F
enr_mf = atlas.giggle(ARmF, ref=ARpF)    # tracks enriched in AR-F over AR+F

cols = ["name", "antigen", "class", "cell_line", "n_overlaps", "n_ref_overlaps",
        "odds_ratio", "p", "giggle_score"]
enr_pf.head(15)[cols]
```

```
UserWarning: query: 77 rows lie on chromosomes the atlas lacks ('chr14_GL000225v1_random', 'chr14_KI270724v1_random', 'chr16_KI270728v1_random', 'chr1_KI270706v1_random', 'chr1_KI270709v1_random', ...) and are dropped
UserWarning: ref: 2 rows lie on chromosomes the atlas lacks ('chr22_KI270733v1_random', 'chrUn_GL000220v1') and are dropped
UserWarning: query: 2 rows lie on chromosomes the atlas lacks ('chr22_KI270733v1_random', 'chrUn_GL000220v1') and are dropped
UserWarning: ref: 77 rows lie on chromosomes the atlas lacks ('chr14_GL000225v1_random', 'chr14_KI270724v1_random', 'chr16_KI270728v1_random', 'chr1_KI270706v1_random', 'chr1_KI270709v1_random', ...) and are dropped
```

The two calls take 2 s together. Columns:

| column | meaning |
|---|---|
| `name` | the track id |
| `n_query`, `n_ref`, `n_track` | intervals in the query, the reference and the track |
| `n_overlaps` | overlapping (query interval, track interval) pairs |
| `n_ref_overlaps` | overlapping (reference interval, track interval) pairs |
| `odds_ratio`, `odds_ratio_low`, `odds_ratio_high` | GIGGLE's odds ratio and its 95 % interval |
| `p` | the two-sided Fisher p-value |
| `giggle_score` | `log2(odds_ratio) × −log10(p)`, the ranking key |
| `antigen`, `class`, `cell_line` | the joined metadata |

`ARpF.giggle(atlas, ref=ARmF)` is the same call as a method of the query.

TF tracks enriched in AR+F (FOXA1-dependent):

|  | name | antigen | class | cell_line | n_overlaps | n_ref_overlaps | odds_ratio | p | giggle_score |
|---|---|---|---|---|---|---|---|---|---|
| 0 | SRX23002840 | FOXA1 | Prostate | LNCAP | 1045 | 0 | 383.708543 | 8.383024e-110 | 936.299029 |
| 1 | SRX23002841 | FOXA1 | Prostate | LNCAP | 850 | 0 | 273.841940 | 7.357507e-85 | 681.243875 |
| 2 | SRX18285237 | FOXA1 | Prostate | LNCAP | 1448 | 27 | 25.300000 | 3.494462e-128 | 594.083650 |
| 3 | SRX062360 | FOXA1 | Prostate | LNCAP | 1285 | 16 | 32.476404 | 6.259295e-117 | 583.494831 |
| 4 | SRX219284 | FOXA1 | Prostate | LNCAP | 1747 | 66 | 16.801521 | 1.276198e-138 | 561.300605 |
| 5 | SRX14353424 | FOXA1 | Prostate | LNCAP | 1594 | 45 | 19.144601 | 3.911072e-132 | 559.647765 |
| 6 | SRX18285235 | FOXA1 | Prostate | LNCAP | 1348 | 22 | 26.312764 | 1.627585e-118 | 555.689530 |
| 7 | SRX18285236 | FOXA1 | Prostate | LNCAP | 1182 | 13 | 33.503981 | 3.127405e-106 | 534.514894 |
| 8 | SRX1885188 | FOXA1 | Prostate | LNCAP | 1641 | 55 | 16.776125 | 9.019178e-130 | 524.997945 |
| 9 | SRX14353423 | FOXA1 | Prostate | LNCAP | 1408 | 30 | 21.225462 | 4.051360e-118 | 517.433301 |
| 10 | SRX1033282 | FOXA1 | Prostate | LNCAP | 1228 | 17 | 27.875390 | 2.670479e-107 | 511.650430 |
| 11 | SRX5577144 | Epitope tags | Prostate | LNCAP | 1413 | 31 | 20.692683 | 1.209508e-117 | 511.051623 |
| 12 | SRX1885187 | FOXA1 | Prostate | LNCAP | 1514 | 42 | 17.883192 | 1.576194e-121 | 502.602259 |
| 13 | SRX18725439 | FOXA1 | Prostate | LNCAP | 1210 | 17 | 27.064513 | 1.468730e-104 | 494.072010 |
| 14 | SRX1212235 | FOXA1 | Prostate | LNCAP | 1505 | 42 | 17.605474 | 4.719946e-120 | 493.765538 |

TF tracks enriched in AR−F (FOXA1-independent):

|  | name | antigen | class | cell_line | n_overlaps | n_ref_overlaps | odds_ratio | p | giggle_score |
|---|---|---|---|---|---|---|---|---|---|
| 0 | SRX3070471 | NR3C1 | Breast | MCF 10A | 119 | 178 | 3.876609 | 6.862716e-23 | 43.325113 |
| 1 | SRX3070475 | NR3C1 | Breast | MCF 10A | 95 | 136 | 3.888629 | 3.205558e-19 | 36.234773 |
| 2 | SRX3070473 | NR3C1 | Breast | MCF 10A | 96 | 140 | 3.820245 | 7.196103e-19 | 35.082301 |
| 3 | SRX21439743 | ESR1 | Prostate | LNCAP | 357 | 1122 | 2.744085 | 2.695427e-23 | 32.868349 |
| 4 | SRX306516 | AR | Prostate | DU 145 | 134 | 250 | 3.131252 | 2.119704e-19 | 30.750759 |
| 5 | SRX19970679 | AR | Prostate | PC-346C | 137 | 268 | 2.985917 | 1.724321e-18 | 28.033713 |
| 6 | SRX21439744 | ESR1 | Prostate | LNCAP | 275 | 773 | 2.527989 | 1.257025e-20 | 26.626888 |
| 7 | SRX11646086 | AR | Prostate | Prostate | 90 | 148 | 3.331432 | 3.107905e-15 | 25.187141 |
| 8 | SRX1067070 | AR | Prostate | LHSAR | 273 | 777 | 2.469754 | 9.500060e-20 | 24.812029 |
| 9 | SRX8520802 | NR3C1 | Breast | HCC1187 | 138 | 288 | 2.781086 | 1.275455e-16 | 23.454450 |
| 10 | SRX083219 | AR | Prostate | LNCAP | 201 | 500 | 2.530073 | 3.353166e-18 | 23.401539 |
| 11 | SRX1067071 | AR | Prostate | LHSAR | 256 | 717 | 2.426655 | 9.302351e-19 | 23.061616 |
| 12 | SRX083218 | AR | Prostate | LNCAP | 200 | 503 | 2.490630 | 1.067633e-17 | 22.343262 |
| 13 | SRX21439742 | ESR1 | Prostate | LNCAP | 239 | 661 | 2.378569 | 1.269586e-17 | 21.122007 |
| 14 | SRX3070469 | NR3C1 | Breast | MCF 10A | 40 | 46 | 4.441512 | 1.744846e-10 | 20.990477 |

## Reading the result

This is the validation step. The top AR+F (FOXA1-dependent) tracks are
**FOXA1 in prostate / LNCaP**. The first two stand apart:
`SRX23002841` is this example's own FOXA1 4 h experiment (its stricter peak
calls), used to define AR+F, and `SRX23002840` is the accession next to it,
also FOXA1 in LNCaP. Neither overlaps an AR−F peak. The next thirteen are
independent experiments confirming that
those AR sites are FOXA1 territory. The top AR−F (FOXA1-independent) tracks
shift to other steroid receptors: **NR3C1**, the glucocorticoid receptor whose
motif the scan above also ranks high in AR−F, **ESR1** in LNCaP, and AR in
other prostate cell lines. The `antigen` / `cell_line` columns, filled through
the metadata arguments, make that readable.

{: .note }
> `giggle(query)` without `ref` tests against a genome-wide null instead, and
> `atlas.enrich(query, n=...)` counts the query regions that overlap each track
> against a resampled null (a genome shuffle, or draws from `pool=`): use those
> when you want "enriched against the genome" rather than "enriched against
> the other set". See the [Atlas guide]({{ '/guide/atlas/' | relative_url }}).

Next: **[Genome browser →]({{ '/walkthrough/browser/' | relative_url }})**

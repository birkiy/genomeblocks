---
title: "1. Peaks, set algebra & categories"
parent: "Example: AR & FOXA1"
layout: default
nav_order: 1
---

# Peaks, set algebra & categories
{: .no_toc }

How `genomeblocks` represents genomic intervals, and how set operations turn raw
peak calls into the **accessible chromatin** background and the **AR+F / AR−F**
categories.
{: .fs-5 .fw-300 }

## Table of contents
{: .no_toc .text-delta }

1. TOC
{:toc}

---

## `Loci`: the interval table

A [`Loci`]({{ '/guide/loci/' | relative_url }}) is a table of intervals: numpy
columns `chrom` (as integer codes against a `Genome`), `start`, `end`, `strand`
plus any extra columns, 0-based and half-open. The row number is the join key
for everything downstream: a signal cube, a motif matrix and an annotation table
all have one row per locus, in the same order. Every row also has a `uid`
(`chr:start-end(strand)`), which labels results. A `Loci` holds each interval
once, so a uid names exactly one row.

Load a BED / narrowPeak file with `Loci.make`:

```python
import genomeblocks as gb
from genomeblocks import Loci

peaks = {k: Loci.make(v) for k, v in PEAK.items()}   # PEAK = {name: path}
for k, v in peaks.items():
    print(f"{k:12} {len(v):>8,} peaks")
```

```
FOXA1_0h        8,657 peaks
FOXA1_4h       10,870 peaks
AR_0h             910 peaks
AR_4h           3,645 peaks
ATAC_0h_r1     53,671 peaks
ATAC_0h_r2     62,741 peaks
ATAC_4h_r1     47,780 peaks
ATAC_4h_r2     51,196 peaks
```

`Loci.make` reads `chrom / start / end` and the strand column, so ChIP-Atlas
`.05.bed` files load directly; `keep=True` also keeps `name`, `score` and the
narrowPeak columns. Rows come back sorted in genome order. A file that lists
the same interval twice raises `ValueError`; `on_duplicate="first"` keeps the
first row of each. None of the eight files repeats an interval.

```python
peaks["AR_4h"]                 # Loci(n=3,645, chroms=62, sorted)
peaks["AR_4h"].head(3)         # the first rows, still a Loci
peaks["AR_4h"].to_pandas()     # chrom, start, end, strand as a DataFrame
```

The AR 4 h peaks lie on 62 chromosomes because ChIP-Atlas calls peaks on the
unplaced and alternative contigs of hg38 too.

## Set algebra

`Loci` overloads Python's set operators. The right-hand side is another `Loci`;
`&` and `-` also take one region, as a string (`"chr19:50,792,009-50,923,669"`)
or a `Locus`.

| op | method | result |
|---|---|---|
| `a & b` | `overlaps` | the **`a` rows** that overlap any `b` row, kept whole |
| `a - b` | `difference` | the **`a` rows** that overlap **no** `b` row |
| `a + b` (and `|`) | `union` | the rows of `a`, then the rows of `b` whose interval is not already in `a` |
| `a ^ b` | — | the rows of either table that overlap nothing in the other |
| `a.merge()` | — | overlapping or book-ended intervals fused into one, in genome order |

{: .warning }
> `+` is a union of **rows**: an interval present in both tables is kept once,
> but two different intervals that overlap stay two rows. To build a union of
> **regions**, follow with `.merge()`. And `a & b` returns the original `a` rows
> that overlap `b` (peak-level membership), **not** the overlapping bases. This
> is what you want for "which of my peaks fall in this other set."

## Accessible chromatin = the ATAC union

Open chromatin (ATAC-seq peaks) is our universe of places a factor *could*
bind. We pool all four ATAC peak sets (both timepoints, both replicates) and
merge them into one non-redundant region set:

```python
accessible = (peaks["ATAC_0h_r1"] + peaks["ATAC_0h_r2"]
              + peaks["ATAC_4h_r1"] + peaks["ATAC_4h_r2"]).merge()
print(f"accessible regions (merged): {len(accessible):,}")
```

```
accessible regions (merged): 72,470
```

`+` pools the 215,388 peaks into 215,300 rows: 88 intervals were called
identically in two replicates and are kept once. `.merge()` then collapses
overlapping calls (the same enhancer called a little differently in two
replicates) into a single interval and returns the result sorted.
`accessible` is the background pool we reuse for motif enrichment later.

## Inside vs outside accessible chromatin

A quick check on the biology: transcription factors mostly bind open
chromatin. We count, for each factor and timepoint, how many of its peaks
overlap `accessible`:

```python
for name in ["AR_0h", "AR_4h", "FOXA1_0h", "FOXA1_4h"]:
    s = peaks[name]
    inside = len(s & accessible)        # peaks overlapping accessible
    total  = len(s)
    print(f"{name:10} {100*inside/total:5.1f}% inside accessible "
          f"({inside:,}/{total:,})")
```

```
AR_0h       31.2% inside accessible (284/910)
AR_4h       83.0% inside accessible (3,027/3,645)
FOXA1_0h    85.0% inside accessible (7,362/8,657)
FOXA1_4h    88.0% inside accessible (9,561/10,870)
```

`len(s & accessible)` is the number of `s` peaks that land in open chromatin;
`s.overlap_any(accessible).sum()` gives the same number from the boolean mask.
Plotting `inside` against `total - inside` as a stacked bar shows the expected
picture: most AR (4 h) and FOXA1 binding sits in ATAC-accessible regions. The
910 AR peaks before androgen are the exception, with less than a third inside.

![TF binding vs accessibility]({{ '/assets/images/ar_foxa1/ar_foxa1_lncap_7_1.png' | relative_url }})

## Keep only accessible peaks

We restrict the three peak sets that define our categories to accessible
chromatin, so every downstream comparison is on equal (open-chromatin) footing:

```python
F0 = peaks["FOXA1_0h"] & accessible
F4 = peaks["FOXA1_4h"] & accessible
A4 = peaks["AR_4h"]    & accessible
print(f"accessible  FOXA1 0h={len(F0):,}  FOXA1 4h={len(F4):,}  AR 4h={len(A4):,}")
```

```
accessible  FOXA1 0h=7,362  FOXA1 4h=9,561  AR 4h=3,027
```

## A Venn over genomic intervals

Three peak sets do not share identical intervals, so a Venn needs a common
*universe*: merge all peaks into one region set, then ask which input sets
touch each region. `overlap_any` returns one boolean per universe row, and the
row numbers where it is `True` are the region ids `matplotlib_venn` counts:

```python
import numpy as np
from matplotlib_venn import venn3

universe = (F0 + F4 + A4).merge()
ids = [set(np.flatnonzero(universe.overlap_any(s)).tolist()) for s in (F0, F4, A4)]
venn3(ids, set_labels=["FOXA1 0h", "FOXA1 4h", "AR 4h"])
```

![Venn diagram of accessible FOXA1 0 h, FOXA1 4 h and AR 4 h peaks]({{ '/assets/images/ar_foxa1/ar_foxa1_lncap_11_1.png' | relative_url }})

## Defining AR+F and AR−F

The Venn motivates the split. "FOXA1-bound" means a FOXA1 peak at **either**
timepoint, so we join `F0` and `F4` first, then partition the 4 h AR peaks:

```python
F_any = (F0 + F4).merge()          # FOXA1-bound at 0 h or 4 h
ARpF  = A4 & F_any                 # AR 4h that IS FOXA1-bound  -> FOXA1-dependent
ARmF  = A4 - F_any                 # AR 4h that is NOT FOXA1-bound -> FOXA1-independent
print(f"AR+F (FOXA1-dependent): {len(ARpF):,}   AR-F (FOXA1-independent): {len(ARmF):,}")
```

```
AR+F (FOXA1-dependent): 2,515   AR-F (FOXA1-independent): 512
```

`ARpF` and `ARmF` are disjoint and together hold the 3,027 rows of `A4`. They
are the two `Loci` tables carried through the rest of the walkthrough.

{: .tip }
> Because `&` and `-` keep the **AR** rows, `ARpF` and `ARmF` are genuine AR
> peak tables you can feed straight into signal extraction, annotation, motif
> scanning and the browser, with no coordinate bookkeeping. The tables were
> read from separate files, so each has its own `Genome`; an operation between
> two of them re-codes the right-hand table onto the left one's chromosome
> codes first.

Next: **[Signal heatmaps →]({{ '/walkthrough/signal-heatmaps/' | relative_url }})**

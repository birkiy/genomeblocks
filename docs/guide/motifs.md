---
title: Motifs
parent: User Guide
layout: default
nav_order: 8
---

# Motifs
{: .no_toc }

Scan transcription-factor motifs (JASPAR, TRANSFAC, UniPROBE, MEME or your own
matrices) over the windows of a `Loci` table, read straight from a FASTA.
genomeblocks parses the motif files, builds the log-odds matrices and the
p-value cutoffs itself, and scans them with
[lightmotif](https://github.com/althonos/lightmotif), a SIMD scanner that is
installed with genomeblocks (see [Credits]({{ '/credits/' | relative_url }})).
{: .fs-5 .fw-300 }

## Table of contents
{: .no_toc .text-delta }

1. TOC
{:toc}

---

## The pieces
{: .sec-navy }

| Piece | What it is |
|---|---|
| `gb.load_motifs(src, format=)` | Reads any motif source into a `Library` (count matrices, names, descriptions). |
| a FASTA path, a `{chrom: str}` dict or a FASTA source | Where the sequence comes from. |
| `scan_motifs_matrix(loci, fasta, motifs)` | Hits per window and motif: a `DataFrame` aligned to the rows of `loci`. |
| `bootstrap_enrichment`, `compare_motifs`, `compare_motifs_to_ref` | Statistics on those matrices. |
| `pwm_distance_matrix`, `cluster_motifs`, `build_archetypes` | Collapse a redundant library into archetypes. |
| `logo_heights` and `genomeblocks.motifs_draw` | Letter heights in bits, and the logos and dendrograms drawn from them. |

The intervals are a `Loci`: read a BED file with `gb.Loci.make(path)`, convert
a frame with `gb.Loci.from_frame(df)`, or list rows with
`gb.Loci.from_records(rows)` (see [Loci]({{ '/guide/loci/' | relative_url }})).
Any other type raises `TypeError` naming those calls. The motifs are anything
`load_motifs` accepts. Results are aligned to the input rows: row *i* of a
count matrix is row *i* of the `Loci`, and the index is its `uid`.

```python
import genomeblocks as gb
from genomeblocks import motifs as gm
```

---

## Motif libraries: `load_motifs` and `Library`
{: .sec-navy }

`gb.load_motifs` reads one motif collection into a `Library`: a list of
`(W × 4)` count matrices (columns A C G T) with names and descriptions.

```python
lib = gb.load_motifs("JASPAR2024_CORE.jaspar")                  # raw 4-row counts (JASPAR's .pfm layout)
lib = gb.load_motifs("JASPAR2024_CORE.txt", format="jaspar16")  # bracketed  A [ 1 2 3 ]  layout
lib = gb.load_motifs("matrix.dat", format="transfac")
lib = gb.load_motifs("uniprobe.txt", format="uniprobe")         # probabilities (scaled to 100 sites)
lib = gb.load_motifs("archetypes.meme", format="meme")          # MEME minimal or full
```

| `format` | Layout |
|---|---|
| `jaspar` (default) | `>name description`, then four rows of counts in A C G T order |
| `jaspar16` | the bracketed JASPAR-2016 layout, `A  [ 10 0 0 ]` |
| `transfac` | TRANSFAC `ID` / `P0` / `01 ...` blocks |
| `uniprobe` | UniPROBE `A:` `C:` `G:` `T:` probability rows |
| `meme` | MEME `MOTIF` blocks with a `letter-probability matrix` |

genomeblocks parses all five formats itself (`genomeblocks.backends.motifs`),
and `.gz` files are read as well. An unknown `format` raises `ValueError`
listing the five; a file in which the format finds no motif raises
`ValueError` suggesting `format=`.

{: .warning }
> `jaspar` is the **raw four-line count** layout, not the bracketed JASPAR-2016
> one. A bracketed file read as `jaspar` raises a parse error that names the
> fix: pass `format='jaspar16'`.

Motif objects and arrays work too:

```python
import numpy as np
from Bio import motifs as bm

with open("jaspar.txt") as fh:                                   # Biopython motifs (one or a list)
    lib = gb.load_motifs(list(bm.parse(fh, "jaspar")))
pfm = np.array([[0.7, 0.1, 0.1, 0.1], [0.1, 0.1, 0.7, 0.1], [0.1, 0.1, 0.1, 0.7]])
gb.load_motifs({"AGT": pfm})                                    # {name: matrix}, (W, 4) or (4, W)
# -> Library(1 motifs: AGT)
gb.load_motifs([np.ones((5, 4)), np.ones((6, 4))])              # bare matrices are named motif1, motif2
# -> Library(2 motifs: motif1, motif2)
gb.load_motifs(lib) is lib                                       # a Library is returned as is
# -> True
```

A `{name: matrix}` dict holds counts or probabilities (a matrix whose rows sum
to 1 is scaled to 100 sites) in either orientation; a `4 × 4` matrix is read
as `(W, 4)`. lightmotif motif objects are read as well.

### A `Library` is a table

The rest of this page uses a two-motif library, `motifs.jaspar`, and a FASTA,
`genome.fa`, with two chromosomes of random sequence (`chr1`, 20,000 bp;
`chr2`, 8,000 bp). `ACGT` is written three times in a row at chr1:1000 and
`GGAA` three times at chr1:5000.

```
>M1 TFA
10 0 0 0
0 10 0 0
0 0 10 0
0 0 0 10
>M2 TFB
0 0 10 10
0 0 0 0
10 10 0 0
0 0 0 0
```

```python
lib = gb.load_motifs("motifs.jaspar")
lib
# -> Library(2 motifs: M1, M2)
lib.shape, lib.columns
# -> ((2, 4), ['name', 'description', 'width', 'consensus'])
lib.head()
# ->   name description  width consensus
# -> 0   M1         TFA      4      ACGT
# -> 1   M2         TFB      4      GGAA
lib.describe()
# ->                                                value
# -> motifs                                              2
# -> width min                                           4
# -> width median                                      4.0
# -> width max                                           4
# -> pseudocount                                       0.1
# -> log-odds      log2((count + p) / (total + 4p) / 0.25)
```

`len(lib)`, `list(lib)` (the names), `lib.head()` / `lib.tail()`,
`lib.describe()`, `lib.to_pandas()` / `to_polars()` / `to_arrow()` and the
Arrow and dataframe-interchange protocols are all there, so polars, DuckDB and
seaborn take a `Library` as it is:

```python
import polars as pl, duckdb, seaborn as sns

pl.DataFrame(lib).shape
# -> (2, 4)
duckdb.sql("select name, width from lib").fetchall()
# -> [('M1', 4), ('M2', 4)]
sns.barplot(lib, x="name", y="width")
```

Indexing gives count matrices. The arrays a `Library` holds are read-only:
writing into one raises `ValueError`, so a library and the libraries
`select` and `take` build from it share their matrices safely.

```python
lib["M1"]                 # the (W × 4) count matrix, by name ...
lib[0]                    # ... or by position
lib["M1"][0, 0] = 5
# -> ValueError: assignment destination is read-only
lib.names, lib.descriptions, lib.widths
# -> (['M1', 'M2'], ['TFA', 'TFB'], array([4, 4]))
lib.consensus(1)
# -> 'GGAA'
lib.logodds(0).round(2)[0]  # (W × 4) log2-odds matrix: what the scan scores
# -> array([ 1.96, -4.7 , -4.7 , -4.7 ])
lib.pfm(0).shape          # (4 × W) probabilities (rows A C G T), for logos and archetypes
# -> (4, 4)
```

Every motif is scored with one log-odds matrix,
`log2((count + 0.1) / (column total + 0.4) / 0.25)` against a uniform
background. `lib.logodds(i)` computes it in float32 in lightmotif's summation
order, so it is bit for bit the matrix lightmotif itself would build, and
keeps it: the same read-only array comes back on every call.

### Selecting motifs and naming factors

```python
lib.select("tfa")                          # case-insensitive substring over names and descriptions
# -> Library(1 motifs: M1)
lib.select(["M2"], match="exact")          # names, verbatim
# -> Library(1 motifs: M2)
lib.indices("tf")                          # positions, same matching rules
# -> [0, 1]
lib.factors()                              # motif rows to factor symbols, from the descriptions
# ->    row name factor
# -> 0    0   M1    TFA
# -> 1    1   M2    TFB
```

`select` searches the descriptions too, so a TF symbol finds its JASPAR
matrix (`lib.select("CTCF")` matches `MA0139.1 CTCF`). `lib["ctcf"]` works the
same way when exactly one motif matches. A query that matches nothing gives
one `UserWarning` naming it. `lib.factors()` splits JASPAR heterodimer names
(`MAX::MYC`) into one row per factor; for HOCOMOCO, pass its annotation table
as `lib.factors(annotation=path)`.

### Writing a library out

```python
lib.to_jaspar("lib.jaspar16")              # bracketed JASPAR counts (read back with format='jaspar16')
lib.to_meme("lib.meme")                    # MEME minimal format, probabilities
```

`gm.write_meme({name: pfm}, path)` writes any `{name: (4 × W) probabilities}`
dict as MEME, for example the archetypes below.

---

## Sequence: the FASTA side
{: .sec-navy }

The scan reads each window from a FASTA. Pass the path:

```python
loci = gb.Loci.make("peaks.bed")
M = gm.scan_motifs_matrix(loci, "hg38.fa", "JASPAR2024_CORE.jaspar")
```

| `fasta` argument | How it is read |
|---|---|
| a plain FASTA path | `IndexedSource`: a samtools `.fai` index (built next to the file when missing) and a memory map, so only the requested bases are read |
| a `.gz` or `.bgz` FASTA path | `MemorySource`: gzip cannot be indexed, so the file is read into memory once |
| a `{chrom: str}` dict | `MemorySource`, sharing the dict (`gb.read_fasta(path)` makes one) |
| an `IndexedSource` or `MemorySource` | used as given |

`genomeblocks.backends.fasta.open_fasta` makes that choice. A source opened
from a path is closed when the scan returns; a source you pass in is left
open, so one index serves many scans. Any other kind of `fasta` raises
`TypeError`.

```python
from genomeblocks.backends.fasta import open_fasta

L = gb.Loci.from_records(["chr1:950-1050", "chr1:4950-5050", "chr1:7000-7100"])
src = open_fasta("genome.fa")
type(src).__name__, src.fetch("chr1", 1000, 1012)
# -> ('IndexedSource', 'ACGTACGTACGT')
M = gm.scan_motifs_matrix(L, src, lib, r=50, threshold=7.0)    # the source stays open for the next scan
src.close()

seqs = gb.read_fasta("genome.fa")           # {chrom: str}, the whole file in memory
type(open_fasta(seqs)).__name__
# -> 'MemorySource'
gb.Genome.from_fasta("genome.fa").sizes      # chromosome names and sizes from the .fai
# -> {'chr1': 20000, 'chr2': 8000}

L.sequences("genome.fa", r=6)               # centre ± 6 bp, as stored
# -> ['ATCAGCACGTAC', 'TCGTTAGGAAGG', 'CGTATATGAGGA']
L.sequences("genome.fa", strand=True, upper=True)    # reverse-complement '-' rows, upper-case
L.gc("genome.fa", r=50)                     # GC fraction of each window
# -> array([0.54, 0.45, 0.46])
L.to_fasta("windows.fa", "genome.fa", r=6)  # write the windows as FASTA
# -> 'windows.fa'
```

The chromosome names of the `Loci` and of the FASTA must follow one naming
style. When they do not (`chr1` against `1`), the scan raises `ValueError`
naming both styles and the `Loci.rename_chroms` call that fixes it.

{: .note }
> The indexed reader needs fixed-width records (every line of a chromosome the
> same length, as `samtools faidx` requires). A FASTA with uneven lines raises
> `ValueError` that names the fix: reformat it (`seqkit seq -w 60`), or read it
> into memory with `genomeblocks.backends.fasta.MemorySource(path)` and pass
> that source.

---

## Per-window × per-motif matrix: `scan_motifs_matrix`
{: .sec-navy }

One row per window, one column per motif. Each cell is the number of
positions in the row's **centre ± `r`** window whose log-odds score reaches
the motif's cutoff.

```python
M = gm.scan_motifs_matrix(
    loci, "hg38.fa", "JASPAR2024_CORE.jaspar",
    r=250,                 # window = centre ± r (500 bp)
    threshold=13.0,        # log2-odds cutoff; or pvalue=1e-4 for a per-motif cutoff
    norm=True,             # divide counts by motif width
    both_strands=False,    # also count reverse-strand matches
    workers=None,          # processes over motifs; None = half the cores
    progress=None,         # True for a progress bar, or a callable(done, total)
)
# M: a pandas.DataFrame, index = uid (in the loci's order), columns = motif names
```

The same call is a method on `Loci`: `loci.scan_motifs_matrix(fasta, motifs, **kw)`.

On the two-motif library and the three windows around the planted sites:

```python
M = gm.scan_motifs_matrix(L, "genome.fa", "motifs.jaspar", r=50, threshold=7.0, norm=False)
M
# ->                    M1  M2
# -> uid
# -> chr1:950-1050(.)    3   1
# -> chr1:4950-5050(.)   0   3
# -> chr1:7000-7100(.)   2   0
M.sum()                    # totals per motif over all windows
# -> M1    5
# -> M2    4
# -> dtype: int64
```

Load a library once (`lib = gb.load_motifs(path)`) and pass the `Library` to
repeated scans: it keeps each motif's log-odds matrix and, with `pvalue=`,
each motif's cutoff, so later scans reuse them.

### Threshold or p-value

`threshold` is a log2-odds score: one value for every motif, or one value per
motif. `pvalue` replaces it with a per-motif cutoff: the smallest score a
position reaches with probability at most `pvalue` under a uniform
background. Motifs of different widths and information content are then cut
at a comparable stringency. `threshold_from_pvalue` (in
`genomeblocks.backends.motifs`) computes the cutoff from the exact score
distribution of the log-odds matrix on a 0.001-bit grid, once per motif and
p-value.

<figure class="gb-fig"><div class="gb-fig-body">
{% include diagrams/motifs-threshold.svg %}
</div><figcaption>
<strong>One matrix, one cutoff.</strong> The count matrix becomes a log-odds matrix through <code>Library.logodds(i)</code>: <code>log2((c + 0.1) / (total + 0.4) / 0.25)</code> in float32, summed in lightmotif's order. <code>threshold_from_pvalue()</code> builds that matrix's exact score distribution on a 0.001-bit grid and returns the smallest score whose upper tail is at most <code>p</code>: 7.49 bits for <code>p = 0.001</code> on this matrix. lightmotif receives the matrix and the cutoff, never the counts; <code>threshold=</code> skips the distribution and uses the number as given. A cutoff at or below the lowest score the motif can reach raises <code>ValueError</code>, and a cutoff of <code>inf</code> gives no hit.
</figcaption></figure>

```python
gm.scan_motifs_matrix(L, "genome.fa", "motifs.jaspar", r=50, threshold=[7.0, 5.0], norm=False)   # per motif
gm.scan_motifs_matrix(L, "genome.fa", "motifs.jaspar", r=50, pvalue=0.01, both_strands=True)       # per-motif cutoff
```

Two rules hold for every cutoff:

- A cutoff at or below the lowest score a motif can reach raises
  `ValueError`, because every position would be a hit.
- A cutoff of `inf` gives no hit. `pvalue=` gives that cutoff to a motif too
  short to reach the p-value: a 4-mer's best match has p = 1/256, so at
  `pvalue=1e-3` it has no hits. Pick the p-value for the widths in your
  library.

```python
gm.scan_motifs_matrix(L, "genome.fa", lib, r=50, pvalue=1e-3, norm=False).to_numpy().tolist()
# -> [[0, 0], [0, 0], [0, 0]]
gm.scan_motifs_matrix(L, "genome.fa", lib, r=50, threshold=-100.0)
# -> ValueError: threshold -100 is at or below -18.8018, the lowest score this motif can reach: every position would be a hit
```

### `norm`, `both_strands`, `workers`, `progress`

- `norm=True` (the default) divides each count by the motif width, so long
  motifs do not dominate a sum over the library. Set `norm=False` for raw
  counts.
- `both_strands=True` also scans the reverse complement of each matrix and
  adds those hits.
- `workers` spreads the motifs over a process pool. `None` (the default)
  uses half the cores and `1` runs in the calling process. Jobs with fewer
  than 16 motifs or fewer than 200 windows run in the calling process,
  because starting processes would cost more than the scan. The counts do not
  depend on `workers`. A script that scans at import level with `workers`
  other than 1 needs an `if __name__ == "__main__":` guard.
- `progress=True` shows a progress bar over batches of motifs; a callable is
  called as `progress(done, total)` after each batch.

Windows that run off a chromosome end, sit on a chromosome missing from the
FASTA, or hold letters other than A C G T N count 0, and one `UserWarning`
gives the three counts:

```python
gm.scan_motifs_matrix(gb.Loci.from_records(["chr1:10-30", "chrZ:100-200"]), "genome.fa", "motifs.jaspar", r=50)
# -> UserWarning: 2 of 2 windows score 0: 1 on chromosomes missing from the FASTA, 1 running off a chromosome end, 0 holding letters other than A C G T N
# ->                   M1   M2
# -> uid
# -> chr1:10-30(.)    0.0  0.0
# -> chrZ:100-200(.)  0.0  0.0
```

---

## What the scan does
{: .sec-navy }

1. `load_motifs` turns the source into a `Library`; each motif gets one
   log-odds matrix and one cutoff (`threshold`, or `pvalue` through
   `threshold_from_pvalue`), both computed by genomeblocks.
2. Every window (centre ± `r`) is read from the FASTA once and upper-cased.
   The windows are joined end to end into one `Block`.
3. lightmotif scans each motif once over the whole block. Each hit is mapped
   back to its window; a hit that would straddle two windows is dropped, so
   the result equals scanning each window on its own.
4. Counts are divided by the motif width when `norm=True` and returned as a
   `DataFrame` indexed by `uid`.

A placement that covers an `N` never hits: the scoring matrix gives `N` a
score of minus infinity.

<figure class="gb-fig"><div class="gb-fig-body">
{% include diagrams/motifs-block.svg %}
</div><figcaption>
<strong>One lightmotif call per motif over all windows.</strong> The windows are joined into one block once and striped once; each motif is scanned over the whole block in one call, and every hit is mapped back to its window by position, with hits that straddle a boundary dropped. The result equals scanning each window alone, at a fraction of the calls. With <code>workers</code>, the motifs are split across processes that each hold the block.
</figcaption></figure>

---

## Enrichment and differential tests
{: .sec-navy }

All three take the matrices `scan_motifs_matrix` returns. Columns are aligned
by name, so the matrices need not share a motif set: a missing column counts
0. A matrix with no rows raises `ValueError`.

### Bootstrapped log fold change: `bootstrap_enrichment`

Point estimates of each group's mean hit rate against a reference pool, with
bootstrap resampling for stability:

```python
mat_a    = gm.scan_motifs_matrix(a_cre,   "hg38.fa", motif_db, r=250)
mat_b    = gm.scan_motifs_matrix(b_cre,   "hg38.fa", motif_db, r=250)
mat_pool = gm.scan_motifs_matrix(all_cre, "hg38.fa", motif_db, r=250)

enr = gm.bootstrap_enrichment({"A": mat_a, "B": mat_b}, ref=mat_pool,
                              boot=100, sample=500, pseudo=0.1, seed=0)
```

One row per motif, sorted by name: `Factor`, `mean_ref`, then `mean_<g>` and
`LFC_<g> = log2((pseudo + mean_<g>) / (pseudo + mean_ref))` per group. With
exactly two groups there is also `LFC = LFC_<first> − LFC_<second>`, the
motif's preference for one set over the other. Each of the `boot` iterations
draws `sample` rows without replacement (all rows when a matrix has fewer,
with a `UserWarning` naming it). Every draw comes from one generator seeded
with `seed` (0 by default), in a fixed order, so a call gives the same result
every time; `seed=None` draws fresh entropy.

```python
enr.sort_values("LFC", ascending=False)[["Factor", "LFC", "LFC_A", "LFC_B"]]
```

### Two sets against each other: `compare_motifs`

A per-motif Mann-Whitney U test on the per-window counts (rank-based, right
for zero-inflated counts) plus a log2 fold change of the means, with
Benjamini-Hochberg FDR:

```python
diff = gm.compare_motifs(mat_a, mat_b, pseudo=0.1, alternative="two-sided")
diff.head()
# columns: Factor, mean_A, mean_B, LFC, U, p, p_adj, sorted by LFC
```

When the control set is a weighted draw that matches the target on a
covariate, pass its weights as `weights_b`. `genomeblocks.stats.matched_background`
draws such a control from a pool and returns the drawn rows and their
weights:

```python
from genomeblocks import stats

gc = all_cre.gc("hg38.fa", r=250)                      # the covariate, one value per row of all_cre
is_a = all_cre.overlap_any(a_cre)                      # target rows
rows, w, kept = stats.matched_background(is_a, ~is_a, gc)
diff_w = gm.compare_motifs(mat_a, mat_pool.iloc[rows], weights_b=w)
# extra columns: rate_a, rate_b, n_a, n_b, rate_ratio, rate_ratio_low, rate_ratio_high
```

`rate_a` is the fraction of target windows with a hit (presence is
`M > 0`), `rate_b` the weighted fraction of control windows with a hit,
`n_b` the Kish size of the weighted control, and `rate_ratio` with
`rate_ratio_low` / `rate_ratio_high` the ratio `rate_a / rate_b` and its
Katz interval at level `ci` (0.95). The U test and `LFC` do not use the
weights.

### Sets against a background: `compare_motifs_to_ref`

The same test of one or several query sets against a reference pool, when you
want per-motif significance rather than the bootstrap's point estimates:

```python
res = gm.compare_motifs_to_ref({"A": mat_a, "B": mat_b}, ref=mat_pool)
# columns: Factor, mean_ref, then per group: mean_<g>, LFC_<g>, U_<g>, p_<g>, p_adj_<g>;
# with two groups also LFC = LFC_A - LFC_B
res = gm.compare_motifs_to_ref(mat_a, ref=mat_pool)        # one query: the group is called 'query'
```

`pseudo` is added to both means before the log ratio; set it near the median
non-zero column mean so it does not dominate small rates. `alternative`
outside `"two-sided"`, `"greater"` and `"less"` raises `ValueError`.

---

## Motif archetypes: clustering to consensus matrices
{: .sec-navy }

A motif library is redundant (dozens of forkhead matrices). Collapse it:
pairwise Sandelin-Wasserman similarity, then hierarchical clustering, then
one consensus matrix per cluster.

```python
res = gm.build_archetypes("JASPAR2024_CORE.jaspar", cutoff=0.3, min_overlap=3)
res.keys()
# -> dict_keys(['D', 'Z', 'labels', 'names', 'pwms', 'archetypes', 'members'])
res["archetypes"]           # {'ARCH_01': (4 × W) consensus, ...}
res["members"]              # {'ARCH_01': [motif names], ...}
gm.write_meme(res["archetypes"], "archetypes.meme")       # scan with the archetypes instead
```

`cutoff` is a distance (`1 − similarity`): motifs with similarity of at least
`1 − cutoff` merge. 0.25–0.35 is a typical range; tune it on the dendrogram.
`min_overlap` (5 by default) is the fewest aligned columns an alignment may
have: a motif narrower than that has no allowed alignment, gets the distance
2 to every other motif, and a `UserWarning` names it. `workers` spreads the
motif pairs over processes (`None` = half the cores, with the same
`__main__` guard as the scan); fewer than 1,000 pairs run in the calling
process. The steps are available on their own:

```python
D, names, pwms = gm.pwm_distance_matrix("motifs.jaspar", min_overlap=3)   # (n × n) distances
labels, Z = gm.cluster_motifs(D, cutoff=0.5, linkage_method="average")    # 1-based cluster ids, linkage matrix
pfm = gm.archetype([pwms[0], pwms[1]], min_overlap=3)                     # one consensus (4 × W) from members
pfm.shape
# -> (4, 5)
```

`archetype` picks the medoid, aligns every member to it (best offset and
strand) and averages the aligned columns, weighting each member by its mean
information content (`weight_by_ic=True`).

A consensus from a named subset (say the top hits of a differential test)
without clustering the whole library:

```python
fox = gm.archetype_from_names("JASPAR2024_CORE.jaspar", ["TFA", "TFB"], min_overlap=3)
# -> [archetype_from_names] 2 motifs → 1 archetype: M1, M2
fox["archetype"].shape, fox["members"], len(fox["pwms"])   # the consensus, the matched names, their matrices
# -> ((4, 5), ['M1', 'M2'], 2)
```

### Logos

`gm.logo_heights(pfm)` returns the `(W × 4)` letter heights in bits of a
`(4 × W)` matrix: each letter's probability times its column's information
content. These are the numbers the logos draw.

```python
gm.logo_heights(lib.pfm(1)).round(2)
# ->       A    C     G    T
# -> 0  0.00  0.0  1.96  0.0
# -> 1  0.00  0.0  1.96  0.0
# -> 2  1.96  0.0  0.00  0.0
# -> 3  1.96  0.0  0.00  0.0
```

`genomeblocks.motifs_draw` draws them with `logomaker`
(`pip install 'genomeblocks[viz]'`). Each function draws into the axes you
pass as `ax` and returns the axes it drew on: one `Axes` for
`plot_archetype` and `plot_dendrogram`, a list of `Axes` for
`plot_archetypes` and `plot_cluster_members`.

```python
from genomeblocks.motifs_draw import plot_archetype, plot_archetypes, plot_cluster_members, plot_dendrogram

ax = plot_archetype(lib.pfm(0), title=lib.names[0])                     # one (4 × W) matrix as a bits logo
axes = plot_archetypes(res["archetypes"], members=res["members"])       # a grid, largest clusters first
axes = plot_cluster_members(fox["archetype"], fox["pwms"], fox["members"])   # archetype + members, for QC
ax = plot_dendrogram(Z, names=names, cutoff=0.5)                        # the clustering with the cutoff line
```

---

## Tips
{: .sec-navy }

- `threshold=13.0` is a reasonable default for JASPAR counts (log2-odds in
  bits). Pick an empirical value by scanning a shuffled control, or use
  `pvalue=` so every motif is cut at the same stringency.
- Motif counts scale roughly with `r`; use the same `r` in every downstream
  analysis so sets stay comparable.
- Scanning the background pool is usually the slow step (it is the largest
  set). `workers` parallelises over motifs; subsample a pool of hundreds of
  thousands of regions to a few thousand first.
- `loci.sequences(fasta, r=...)` is the windowed slice the scan uses. For
  repeated scans, pass one `Library` and one open FASTA source; the `.fai`
  index is built once and read back on every later call.
- See [API → motifs]({{ '/api/motifs/' | relative_url }}) for every signature
  and [Design → Motifs]({{ '/design/motifs/' | relative_url }}) for how the
  block scan works.

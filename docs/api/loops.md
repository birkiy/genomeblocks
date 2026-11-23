---
title: loops
parent: API Reference
layout: default
nav_order: 7.5
---

# Loop calling
{: .no_toc }

Four loop callers, each a numpy / scipy reimplementation that reproduces the
original tool's calls on the same input: FitHiChIP 11.0 (`fithichip`,
HiChIP, from a contact matrix and anchor peaks), MAPS (`maps`, HiChIP /
PLAC-seq, from a pairs file or a matrix and peaks), Mustache 1.3.3
(`mustache`, Hi-C / HiChIP, from a balanced matrix) and Juicer's HiCCUPS
(`hiccups`, Hi-C, from an `.mcool`). Each returns a result object whose
tables are [`Pairs`]({{ '/api/bedpe/' | relative_url }}) and whose `write`
produces the original tool's files. The
[benchmarks]({{ '/benchmarks/' | relative_url }}#real-data) compare each with the
original program on real HiChIP samples: the same loops on every sample, with
differences only in the last digits of the statistics.
{: .fs-5 .fw-300 }

```python
import genomeblocks as gb
peaks = gb.Loci.make("anchors.bed")
R = gb.fithichip("hichip.mcool", peaks, resolution=5000)   # gb.maps, gb.mustache, gb.hiccups
R.loops                                                    # a Pairs of bin pairs
R.write("out", "sample")                                   # the original tool's files
# -> {'igv': 'out/sample.interactions_FitHiC_Q0.01_IGV.bedpe', 'merged_igv': 'out/Merge_Nearby_Interactions/sample.interactions_FitHiC_Q0.01_MergeNearContacts_IGV.bedpe', 'loops': 'out/sample.interactions_FitHiC_Q0.01.loops.tsv', 'merged': 'out/Merge_Nearby_Interactions/sample.interactions_FitHiC_Q0.01_MergeNearContacts.tsv'}
```

The callers are `gb.fithichip`, `gb.maps`, `gb.mustache` and `gb.hiccups`;
the result classes are `gb.loops.FitHiChIP`, `gb.loops.MAPS`,
`gb.loops.Mustache` and `gb.loops.HiCCUPS`. What they share:

- **The matrix** is a [`Contacts`]({{ '/api/bedpe/' | relative_url }}#contacts)
  or a path (`.cool`, cooler URI, `.mcool`) opened with
  `Contacts.open(path, resolution=resolution)`, whose errors they raise. With
  a `Contacts`, `resolution=None` keeps its resolution and an `int` reads
  `contacts.with_resolution(resolution)`.
- **Peaks** (`fithichip`, `maps`) are a `Loci`; another type raises
  `TypeError` naming `Loci.make` and `Loci.from_frame`. They meet the matrix
  through the naming check: another naming style raises `ValueError` naming
  both styles and `Loci.rename_chroms`, and peaks on chromosomes the matrix
  lacks give one `UserWarning` with their count.
- **Balancing** follows the method. `mustache` and `hiccups` take
  `balance=True` by default, as their published tools balance (`True` the
  cooler's `weight` column, a string another bin-table column such as
  `"KR"`, `False` raw counts). `fithichip` and `maps` read raw counts and take
  no `balance`: their models are defined on raw counts.
- **Every table is a `Pairs`** whose anchors are the matrix bins, each bin
  stored once. `R.loops` goes straight into `Architecture.make(cre, R.loops)`,
  and `R.loops.bin_size()` gives the bin size the `Architecture` keeps.
- **Output**: `verbose=True` prints one summary line with the time of each
  step; `progress=True` shows a progress bar, and a callable is called as
  `progress(done, total)` after each step of `R.timings`.

1. TOC
{:toc}

## `fithichip`

```python
fithichip(contacts, peaks, *, resolution=None, chrom_sizes=None, min_distance=5_000, max_distance=10_000_000,
          qvalue=0.01, nbins=200, bias_range=(0.2, 5.0), neigh=2, progress=None, verbose=True) -> FitHiChIP
```

| argument | meaning |
|---|---|
| `contacts` | a `Contacts`, or a `.cool`, a cooler URI (`file.mcool::resolutions/5000`) or an `.mcool` with `resolution=`. Raw counts are used (coverage-bias mode). |
| `peaks` | the anchor peaks, a `Loci`. A bin is a peak bin when it touches a peak. |
| `chrom_sizes` | the chromosomes to use (FitHiChIP's `ChrSizeFile`): a dict, a `.chrom.sizes` path or a `Genome`; only the names are used. Default: the matrix's. |
| `min_distance`, `max_distance` | distance range of the tested bin pairs (bp between bin starts), inclusive. |
| `qvalue` | loop threshold: `p_adj < qvalue`. |
| `nbins` | equal-occupancy groups of the distance model. |
| `bias_range` | biases of the pairs that fit the bias regression (closed range). |
| `neigh` | merging neighbourhood, in bins. |

It raises `ValueError` when no peak-to-all pair with contacts lies in the
distance range.

```python
C = gb.Contacts.open("hichip.mcool", resolution=5000)
R = gb.fithichip(C, peaks, verbose=False)
list(R.loops.cols)
# -> ['count', 'bias1', 'bias2', 'is_peak1', 'is_peak2', 'distance', 'prior', 'expected', 'p_bias', 'dbinom', 'p', 'p_adj']
R.loops.bin_size()
# -> 5000
cre = gb.Loci.make("anchors.bed")
A = gb.Architecture.make(cre, R.loops, r=2500, verbose=False)    # loops straight into a CRE graph
A.bin_size
# -> 5000
sorted(R.write("out", "sample", tested=True))
# -> ['igv', 'loops', 'merged', 'merged_igv', 'tested']
gb.fithichip(C, "anchors.bed")
# -> TypeError: fithichip: peaks must be a Loci, not str; build one with Loci.make(path) or Loci.from_frame(df)
steps = []
R = gb.fithichip(C, peaks, progress=lambda done, total: steps.append((done, total)), verbose=False)
steps[-1], list(R.timings)
# -> ((7, 7), ['read', 'coverage', 'pairs', 'distance model', 'bias regression', 'test', 'merge'])
```

### The model

1. **Coverage** of a bin: contacts of the pixels whose first bin it is (cis and
   trans) plus the cis pixels whose second bin it is.
2. **Peak bins**: bins touching a peak (closed intervals).
3. **Bias** = coverage / mean nonzero coverage of the bins of the same class
   (peak bins, other bins).
4. **Tested pairs**: cis pixels with a count, a distance in
   [`min_distance`, `max_distance`] and at least one peak bin.
5. **Distance model**: equal-occupancy groups along distance; prior =
   contacts / possible peak-to-all pairs / all contacts; R's
   `smooth.spline(cv = TRUE)` (ported: `genomeblocks._smoothspline`), evaluated
   on the bin grid and fitted again.
6. **Bias regression** per group: `log10 count ~ log10 bias1 + log10 bias2`,
   the coefficients smoothed over distance the same way.
7. **Test**: binomial upper tail against the expected count (`p`),
   Benjamini–Hochberg (`p_adj`).
8. **Merging**: 8-connected loops form components; in each, loops are taken by
   `p_adj` (then count) unless both bins lie within `neigh` bins of a taken one.

FitHiChIP's own definitions are kept where they differ from the obvious
choice: the diagonal counts twice in the coverage, bins shorter than 2 bp have
none, and the first bin of the coverage table sorted by name (e.g.
`chr1:0-5000`) is never tested. The [benchmarks]({{ '/benchmarks/' | relative_url }}#real-fithichip)
compare the result with FitHiChIP on a synthetic cooler and on five HiChIP samples:
the same tested pairs, loops and merged loops; `p` and `p_adj` differ by
floating-point rounding, which moves the last printed digit of −log10 q on a
few lines of FitHiChIP's IGV files.

## `FitHiChIP`

The result.

| attribute | |
|---|---|
| `tested` | `Pairs` of every tested bin pair, sorted by distance: `count`, `bias1`, `bias2`, `is_peak1`, `is_peak2`, `distance`, `prior` (the distance prior), `expected`, `p_bias`, `dbinom`, `p`, `p_adj` (Benjamini–Hochberg) |
| `loops` | the rows of `tested` with `p_adj < qvalue`, in `tested` order |
| `merged` | merged loops: `count`, `p`, `p_adj`, the component's span (`span1_start`, `span1_end`, `span2_start`, `span2_end`), `sum_count`, `strong_conn` (fraction of the span's bin pairs that are loops) |
| `groups` | the equal-occupancy table (FitHiChIP's `Bin_Info.log`) |
| `coefficients` | the bias regression per group |
| `binsize`, `qvalue` | the matrix bin size and the threshold used |
| `timings` | seconds per step |

`write(outdir, prefix, *, tested=False)` writes
`{prefix}.interactions_FitHiC_Q{q}_IGV.bedpe` and
`Merge_Nearby_Interactions/{prefix}.interactions_FitHiC_Q{q}_MergeNearContacts_IGV.bedpe`
in FitHiChIP's format, the loop tables as TSV and, with `tested=True`, every
tested pair as Parquet; it returns the paths. Every coordinate written is an
integer: the IGV files hold 2-bp anchors `c − 1`, `c + 1` around the bin
centre `c = (start + end) // 2`, as FitHiChIP writes them wherever the bin
width is even; on a bin of odd width, such as a chromosome's cut last bin,
FitHiChIP writes a `.5` midpoint and genomeblocks the integer centre.
`Pairs.make` reads 2-bp anchors back from these files; the bins themselves are
in the TSVs and in `R.loops`.

## `maps`

```python
maps(pairs_or_cool, peaks, *, features, resolution=5000, binning_range=1_000_000, chroms=None, short=None,
     short_cutoff=1000, format="auto", columns=None, strand_columns=None, chunksize=5_000_000, min_count=12,
     min_ratio=2.0, fdr_cutoff=2.0, gap=15_000, singleton_fdr=1e-4, progress=None, verbose=True) -> MAPS
```

MAPS (Juric et al. 2019, PLoS Comput Biol 15:e1006982; github.com/ijuric/MAPS) from a pairs file: feather's
split into short (≤ 1 kb, opposite strands) and long pairs, 1D peak bins, AND / XOR bin pairs at 2 bins to
`binning_range`, covariates from MAPS's genomic-features file (effective fragment length, GC, mappability) and
the short-pair count of each bin, a zero-truncated Poisson regression per chromosome and set fitted as VGAM
fits it, MAPS's two-pass refit, its p-value P(Y > c) / P(Y > 0) with the truncated mean, BH per chromosome and
set, the calls (`count ≥ min_count`, observed / expected `≥ min_ratio`, `−log10 p_adj > fdr_cutoff`) and their
15 kb clusters. MAPS's `*.sig3Dinteractions.bedpe` comes out of `write()`.

| argument | meaning |
|---|---|
| `pairs_or_cool` | HiC-Pro allValidPairs, 4DN `.pairs`, or `id strand1 chr1 pos1 frag1 strand2 chr2 pos2 frag2` (1-based 5' ends; auto-detected, or `columns=` + `strand_columns=`), read in batches of `chunksize` rows; or a contact matrix (a `Contacts` or a matrix path) for the long-pair counts, which needs `short=` |
| `peaks` | the 1D peaks (ChIP-seq or HiChIP-derived), a `Loci`. Row order matters to MAPS (its first-peak rule), so read them with `Loci.make(path, sort=False)` |
| `features` | MAPS's features table for the genome / enzyme / resolution, e.g. `F_GC_M_MboI_5Kb_el.GRCh38.txt` (a path or a frame; the first six columns are used) |
| `resolution` | the bin size; a matrix is read at it |
| `chroms` | default chr1–22, chrX (MAPS's hg38 run) |
| `short` | short-pair counts per bin (`{chrom: array}`) or a pairs file, instead of the input's own |
| `min_count`, `min_ratio`, `fdr_cutoff` | the call thresholds |

A fit that fails for one chromosome and set does not raise: its rows get NaN
from `expected` on, `R.fits.error` holds the message, and one `UserWarning`
gives the number of failed fits.

```python
peaks = gb.Loci.make("peaks.bed", sort=False)
R = gb.maps("sample.allValidPairs", peaks, features="F_GC_M_MboI_5Kb_el.txt", chroms=["chr1", "chr2"], verbose=False)
list(R.loops.cols)
# -> ['count', 'expected', 'p_adj', 'p', 'ratio', 'set', 'ClusterLabel', 'ClusterSize', 'ClusterType', 'ClusterNegLog10P', 'ClusterSummit']
sorted(R.write("out", "sample.5k"))           # MAPS's sample.5k.2.sig3Dinteractions.bedpe
# -> ['bedpe']
```

`R.tested` holds every bin pair of the regressions with its covariates,
`expected`, `p` and `p_adj`; `R.significant` the calls with their clusters;
`R.loops` the rows of MAPS's BEDPE; `R.fits` and `R.qc` the per-chromosome fits
and sums. `write(outdir, prefix, *, tested=False)` writes
`{prefix}.{fdr}.sig3Dinteractions.bedpe` and, with `tested=True`, the tested
pairs as Parquet. On the same pairs and peaks MAPS tests the same bin pairs
with the same counts and calls the same loops; expected, p and p_adj differ by
floating-point rounding, so MAPS's BEDPE differs only in the last digits of
`fdr` (scipy's Poisson tail against R's `pgamma`) and, on a few lines, of
`expected` ([benchmarks]({{ '/benchmarks/' | relative_url }}#real-maps)). Not ported: feather's mapping and filtering, the
negative-binomial model, the blacklist file.

## `hiccups`

```python
hiccups(contacts, *, resolutions=(5000, 10000, 25000), balance=True, divisive=False, expected=None, chroms=None,
        fdr=0.1, peak_width=None, window=None, cluster_radius=None, thresholds=(0.02, 1.5, 1.75, 2.0),
        restrict=True, matrix_size=512, workers=1, progress=None, verbose=True) -> HiCCUPS
```

Juicer's HiCCUPS (Rao et al. 2014; `juicer_tools hiccups --cpu`, 2.13.06 as in the ENCODE pipeline) on a
cooler: expected by distance, the lower-left / donut / horizontal / vertical backgrounds, lambda-chunk Poisson
FDR thresholds, clustering and the merge across resolutions, with Juicer's defaults per resolution. Window sums
run on float64 summed-area tables; the pixels whose float32 sum could differ from Juicer's, and every reported
pixel, are re-summed in Juicer's cell order, so with Juicer's own normalisation vectors (a `balance` column
holding them, `divisive=True`, from `juicer_tools dump norm`) its output files match a single-thread Juicer
run byte for byte, except where Java 11, on which that Juicer ran, prints a subnormal float32 `fdr*` value in
a longer form than the shortest one genomeblocks writes (`2.9E-44` against `3.0E-44`, the same value). A
multi-threaded Juicer run changes its
own `fdr*` columns from run to run ([benchmarks]({{ '/benchmarks/' | relative_url }}#real-hiccups)).
`workers=` forks processes over the search tiles; the result does not depend on it.

| argument | meaning |
|---|---|
| `contacts` | a `Contacts` on (or a path to) an `.mcool` holding every resolution, or `{resolution: Contacts or path}`; a single-resolution matrix must have the resolution as its bin size |
| `balance` | the normalisation column, one name for every resolution: `True` the cooler's `weight`, a string another bin-table column, `False` raw counts |
| `divisive` | the `balance` column holds Juicer's vectors (balanced = `count / (v_i v_j)`); otherwise cooler weights (`count · w_i · w_j`) |
| `expected` | `{resolution: {chrom: array}}` (Juicer's `dump expected`); default: computed as Juicer does |
| `peak_width`, `window`, `cluster_radius` | Juicer's `-p`, `-i` (in bins) and `-d` (in bp); `None` takes Juicer's defaults at 5, 10 and 25 kb, which other resolutions must set |
| `restrict` | the CPU path's search limit (tiles up to ~8 Mb apart; at 25 kb only diagonal tiles) |

```python
R = gb.hiccups("sample.mcool", resolutions=(10000, 25000), workers=4, verbose=False)
list(R.pixels), list(R.thresholds)
# -> ([10000, 25000], [10000, 25000])
sorted(R.write("out"))
# -> ['enriched_10000', 'enriched_25000', 'merged', 'postprocessed_10000', 'postprocessed_25000', 'thresholds_10000', 'thresholds_25000']
```

`R.loops` is Juicer's `merged_loops` (`count`, `expected`, `peak`, the four
backgrounds' `expected*`, `bin*` and `fdr*`, `fdr`, `numCollapsed`,
`centroid1`, `centroid2`, `radius`, `resolution`); `R.pixels[res]` and
`R.enriched[res]` are the postprocessed and enriched pixels of one
resolution, `R.thresholds[res]` the FDR thresholds and `R.params[res]` the
parameters used. `write(outdir, prefix="")` writes Juicer's four kinds of
files in its format.

## `mustache`

```python
mustache(contacts, *, resolution=None, chroms=None, max_distance=None, pt=0.2, st=0.88, sigma0=1.6,
         octaves=2, balance=True, workers=4, progress=None, verbose=True) -> Mustache
```

Mustache's multi-scale loop caller (Roayaei Ardakany et al. 2020) on a balanced matrix: per-diagonal local
z-scores, a difference-of-Gaussian scale space in overlapping 2000-bin blocks, an exponential p per scale,
BH within each block, Mustache's sparsity and diagonal-enrichment filters. It calls the loops Mustache 1.3.3
calls with its defaults (`mustache -f cool -r res -o out.tsv`), at the same detection scales, with FDRs equal
to rounding; BH comes from `stats.bh` (R's arithmetic), so about a third of the FDR values differ from
Mustache's in the last bit ([benchmarks]({{ '/benchmarks/' | relative_url }}#real-mustache)). `balance` is the
bin-table column of the balancing weights (Mustache's `-norm`; `True` = `weight`) or `False` for raw counts.
`chroms` names the chromosomes to scan (default: every chromosome longer than 1 Mb). `max_distance` is
Mustache's `-d`: `None` takes Mustache's default for the resolution, and a given value is raised to 200 bins,
lowered to 10,000 bins, and otherwise capped at 10 Mb. `workers` processes scan the blocks in parallel; the
result does not depend on it. The result's `loops` are bin pairs with `count`, `balanced`, `p`, `FDR` and
`scale` (`DETECTION_SCALE`); `R.write("out", "sample")` writes `out/sample.tsv` in Mustache's format.

```python
R = gb.mustache("hic.mcool", resolution=5000, chroms="chr1", verbose=False)
list(R.loops.cols)
# -> ['count', 'balanced', 'p', 'FDR', 'scale']
R.write("out", "sample")
# -> {'loops': 'out/sample.tsv'}
```

---
title: Atlas
parent: Design
layout: default
nav_order: 6
---

# Atlas
{: .no_toc }

`Atlas` answers "which of these thousands of ChIP-seq tracks overlap my regions
more than expected?" with one index of intervals and one vectorised test per
track. Every count is an exact overlap of intervals.
{: .fs-5 .fw-300 }

1. TOC
{:toc}

## One index of intervals
{: .sec-navy }

<figure class="gb-fig"><div class="gb-fig-body">
{% include diagrams/atlas-index.svg %}
</div><figcaption>
<strong>Layers turn every lookup into two binary searches.</strong> On one chromosome the intervals of all tracks are sorted by <code>(start, end, track id)</code> and stored layer by layer: four layers in which no interval contains another, then a remainder. <code>layer_offsets</code> marks where each block begins. Inside a layer starts and ends both ascend, so the intervals that overlap a query interval <code>[s, e)</code> are one run <code>[lo, hi)</code>: <code>lo</code> counts the ends at or before <code>s</code>, <code>hi</code> the starts before <code>e</code>. The search stops at the first layer with no hit (here the empty layer 3), and the track ids of the runs are counted per track.
</figcaption></figure>

The atlas keeps every interval of every track, per chromosome, in three
parallel arrays: `starts` and `ends` (`int32`) and `track_ids` (`uint32`, an
index into `track_names`), 12 bytes per interval. Intervals are kept as read:
not merged and not clipped, so a track's overlapping or repeated intervals
each count, as they do in GIGGLE. The index is therefore not a `Loci`: the
one-row-per-interval rule of `Loci` does not apply to it.

| Attribute | What it holds |
|---|---|
| `starts`, `ends`, `track_ids` | per chromosome, the intervals of all tracks, stored layer by layer |
| `layer_offsets` | per chromosome, six offsets: where each of the four layers and the remainder begins, and the end |
| `chrom_names`, `chrom_sizes`, `genome_size` | the chromosomes in the order of `chrom_sizes`, their lengths, and their sum |
| `track_names`, `track_n_intervals`, `track_mean_len` | one entry per track |
| `meta` | optional DataFrame indexed by `track_names` (cell type, antibody, ...) |

Every array is read-only, so an array a caller still holds cannot change the
index, and a stray write raises instead of changing the counts.

```python
import genomeblocks as gb

atlas = gb.Atlas.make("tracks/", chrom_sizes="genome.chrom.sizes", workers=1)
atlas
# -> Atlas(tracks=3, intervals=21, genome_size=28,000)
atlas.starts["chr2"], atlas.ends["chr2"], atlas.track_ids["chr2"], atlas.layer_offsets["chr2"]
# -> (array([100, 100, 100], dtype=int32), array([300, 300, 300], dtype=int32),
#     array([0, 1, 2], dtype=uint32), array([0, 3, 3, 3, 3, 3]))
atlas.starts["chr2"][0] = 0
# -> ValueError: assignment destination is read-only
```

### Layers

Per chromosome the intervals are sorted by `(start, end, track id)` and split
into layers. Layer 0 holds the intervals that end at or after every earlier
interval in that order, so its starts and its ends both ascend. Layer 1
applies the same rule to the intervals left, and so on for four layers;
intervals nested deeper form a remainder block. Every interval of layer
`k + 1` lies inside an interval of layer `k`. Track intervals rarely nest
deeply, so the remainder is small.

```python
nested = gb.Atlas.make("nested.bed", chrom_sizes={"chr1": 20_000}, workers=1)
# nested.bed: chr1 0 1000, chr1 100 200, chr1 300 900, chr1 400 500, chr1 2000 2500
nested.starts["chr1"], nested.ends["chr1"], nested.layer_offsets["chr1"]
# -> (array([   0, 2000,  100,  300,  400], dtype=int32),
#     array([1000, 2500,  200,  900,  500], dtype=int32),
#     array([0, 2, 4, 5, 5, 5]))
```

## Building the index
{: .sec-navy }

`Atlas.make(paths, chrom_sizes=, workers=None)` takes a directory, a glob, one
path or a list of BED-like files, and chromosome sizes as a `.chrom.sizes`
path, a dict, a Series, a `Genome` with sizes or a cooler. Then:

1. **reads each file** with polars, the first three columns only. With
   `workers > 1` the files are read in a process pool started with `spawn`
   (polars can deadlock in forked children); `workers=1` reads them in the
   calling process. The result does not depend on `workers`.
2. **checks the names**: a naming-style mismatch between the files and
   `chrom_sizes` raises `ValueError`; rows on chromosomes without a size are
   dropped and counted in one warning.
3. **sorts** the rows of all tracks by chromosome, start, end and track id,
   and **layers** each chromosome as above. With `dedup=True`, tracks with
   identical intervals are found first and only the first of each set is
   indexed.
4. **attaches metadata** when `meta=` is given.

`subset(names)` builds a new atlas from the index of this one: one pass keeps
the chosen tracks' entries, their track ids are renumbered, and the layers
are built again, because dropping a track can remove the interval that held a
deeper one. `save()` / `load()` write and read the arrays as they are, layers
included (`intervals.npz`, no pickles), and the metadata as Parquet.

## Counting
{: .sec-navy }

A query interval `[s, e)` overlaps an atlas interval `[S, E)` when `S < e`
and `s < E`. Inside one layer the starts and the ends both ascend, so the
atlas intervals that overlap the query are one run: from the first interval
with `E > s` to the last with `S < e`. Two `np.searchsorted` calls over all
query intervals at once find every run of a layer. When no query interval
hits a layer, no deeper layer can hold a hit, and the search stops. The
remainder is read with a running maximum of its ends and a filter. One long
track interval thus sits in layer 0 and widens no other search.

The runs give the (query interval, track) pairs, and the two tests count
them differently:

| Test | Count per track |
|---|---|
| `giggle` | every overlapping (query interval, track interval) pair: GIGGLE's `n11` |
| `enrich` | the query intervals that overlap at least one interval of the track, each once |

Both counts equal what `Loci.overlap_pairs` gives on the track's intervals,
including its rule for zero-length rows (`[p, p)` overlaps `[s, e)` only when
`s < p < e`):

```python
cre = gb.Loci.make("peaks.bed")
t2 = gb.Loci.make("tracks/t2.bed")
len(cre.overlap_pairs(t2)[0]), int(atlas.giggle(cre).set_index("name").loc["t2", "n_overlaps"])
# -> (3, 3)
```

## Testing
{: .sec-navy }

| Call | The test |
|---|---|
| `giggle(query)` | GIGGLE `search -s`: `n11` pairs, `n12 = n_query − n11`, `n21 = n_track − n11`, and `n22` from the genome size over the mean lengths of the track and the query |
| `giggle(query, ref=other)` | `n21` and `n22` from a reference set: "more in the query than in the reference" |
| `enrich(query, n)` | an empirical null from `n` shuffles of the query (each interval keeps its length, and its chromosome by default) |
| `enrich(query, n, pool=universe)` | the null drawn from a universe of regions instead of the genome |
| `enrich({g1: ..., g2: ...}, n, sample=k)` | groups subsampled to `k` regions per iteration against one shared pool draw |
| `enrich(groups, n, contrast=[(g1, g2)])` | two groups drawn from one random stream, each against its own null, reported as a paired log2 ratio |

`giggle` hands the four cells of every track to
[`stats.fisher`]({{ '/api/atlas/' | relative_url }}#statsfisher) as arrays.
The p-value is summed over the tails of the hypergeometric distribution, not
over its whole support, with the terms built from the ratio of neighbouring
probabilities; the two-sided tails are found by bisection. The same sums run
in log space give `log10_p`, which stays finite where `p` underflows, so the
score `log2(odds_ratio) · (−log10 p)` keeps growing for large queries.
`odds_ratio` is GIGGLE's own formula on its own cells.

Against GIGGLE's own program (`search -s`) on ChIP-Atlas tracks, the same
2 × 2 table gives the same odds ratio to the bit, and p-values and scores
equal to floating-point rounding. The counts and the scores differ in three
places, by design: GIGGLE reads the BED end as inclusive, so it counts
intervals that touch without sharing a base; GIGGLE stops the p-value at a
floor of about 1e-200, so its scores saturate; and the atlas drops rows on
chromosomes outside `chrom_sizes`, which GIGGLE counts. GIGGLE also gives an
empty file the first interval of the file before it. The measurements are on
the [Benchmarks]({{ '/benchmarks/' | relative_url }}#real-giggle) page.

`enrich` draws from one `np.random.default_rng(seed)` created per call, with
`seed=0` by default, so a run repeats exactly and the global NumPy generator
is never touched. With `weights`, the observed side is a weighted bootstrap
of the query in every iteration, and the genome shuffle shuffles the regions
drawn. `summarise` ranks the tracks of either result and runs
[`stats.topk`]({{ '/api/atlas/' | relative_url }}#statstopk) per metadata
group.

## The track table
{: .sec-navy }

As a table, an `Atlas` is its track table: `len`, `shape`, `columns`,
`head()`, `describe()`, `to_pandas()` (`name`, `n_intervals`, `mean_len`, then
the metadata columns), `atlas["SRX..."]`, and the Arrow / dataframe protocols
from `TableMixin`, so the catalogue of a 25,000-track atlas can be filtered in
polars or DuckDB before any query, and cut with `subset`.

```python
import pandas as pd, polars as pl
atlas.attach_meta(pd.DataFrame({"id": ["t0", "t1", "t2"], "factor": ["AR", "FOXA1", "FOXA1"]}), id_col="id")
atlas.columns
# -> ['name', 'n_intervals', 'mean_len', 'factor']
pl.DataFrame(atlas).shape
# -> (3, 4)
atlas["t1"]
# -> {'name': 't1', 'n_intervals': 7, 'mean_len': 200.0, 'factor': 'FOXA1'}
atlas.save("atlas_index"); gb.Atlas.load("atlas_index").meta.loc["t0", "factor"]
# -> 'AR'
```

## Costs
{: .sec-navy }

- **Memory:** 12 bytes per interval (two `int32` coordinates and a `uint32`
  track id), plus six offsets per chromosome. 500 tracks of 7.7 million
  intervals take about 92 MB; a ChIP-Atlas-scale collection of about 750
  million intervals would take about 9 GB.
- **Build:** one polars read per file, one sort of all intervals, and one
  layering pass per chromosome. The index of the 500 tracks above is built in
  0.43 s once the files are read.
- **Query:** two binary searches per layer over all query intervals at once,
  one `bincount` per test, and one vectorised Fisher test over all tracks: a
  `giggle` of 20,000 intervals against the 500 tracks above takes about 26 ms
  for the counts and 64 ms in all.
- **Monte-Carlo:** `n` repetitions of the counting step on shuffled or sampled
  regions; the shuffle itself is a few numpy draws per iteration.

Measured numbers are on the [Benchmarks]({{ '/benchmarks/' | relative_url }}) page.

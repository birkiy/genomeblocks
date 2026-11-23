---
title: atlas
parent: API Reference
layout: default
nav_order: 9
---

# `genomeblocks.atlas`
{: .no_toc }

GIGGLE enrichment and a Monte-Carlo enrichment test over an index of many BED
tracks, and `genomeblocks.stats`, the statistics their results report. See the
[Atlas guide]({{ '/guide/atlas/' | relative_url }}) for the workflow.
{: .fs-5 .fw-300 }

## Table of contents
{: .no_toc .text-delta }

1. TOC
{:toc}

---

## `Atlas`
{: .sec-navy }

```python
import genomeblocks as gb
from genomeblocks import Atlas
```

An `Atlas` holds every interval of every track in one index, per chromosome.
A query is counted against every track in one pass, and every count is an
exact overlap of intervals. Overlap follows the half-open rule of
[`Loci.overlap_pairs`]({{ '/api/loci/' | relative_url }}): `[s, e)` and
`[s2, e2)` overlap when `s < e2` and `s2 < e`, and a zero-length row `[p, p)`
overlaps `[s, e)` only when `s < p < e`. Track intervals are kept as read: not
merged and not clipped, so overlapping or repeated intervals of one track each
count, as in GIGGLE.

Per chromosome, the intervals are stored in four layers and a remainder
block. Layer 0 holds the intervals that, in `(start, end, track id)` order,
end at or after every earlier interval; each next layer applies the same rule
to the intervals left; intervals nested deeper than four layers form the
remainder. Inside a layer the ends ascend, so a query interval reads one run
per layer with two binary searches, and one long track interval does not
widen the search of every query.

Arguments that take intervals (`query`, `ref`, `pool` and the values of a
group dict) take a `Loci`; anything else raises `TypeError` naming
`Loci.make` and `Loci.from_frame`. Wherever a query meets the atlas, the
[naming check]({{ '/api/loci/' | relative_url }}) runs: chromosome names in
another style (`chr1` against `1`, `M` against `MT`) raise `ValueError` naming
both styles and `Loci.rename_chroms`, and rows on chromosomes the atlas lacks
give one `UserWarning` with their count and are dropped.

| Attribute | Type | Meaning |
|---|---|---|
| `chrom_names` | `list[str]` | Chromosome order of the index (the order of `chrom_sizes`). |
| `chrom_sizes` | `dict[str, int]` | Chromosome lengths (bp). |
| `genome_size` | `int` | Sum of `chrom_sizes`; the genome size of the GIGGLE score. |
| `starts`, `ends` | `dict[str, ndarray[int32]]` | Per chromosome: interval starts and ends, stored layer by layer. |
| `track_ids` | `dict[str, ndarray[uint32]]` | Per chromosome: the track of each interval, an index into `track_names`. |
| `layer_offsets` | `dict[str, ndarray[int64]]` | Per chromosome: six offsets bounding the four layers and the remainder. |
| `track_names` | `list[str]` | Track ids, unique. |
| `track_n_intervals` | `ndarray[int64]` | Intervals of each track on atlas chromosomes. |
| `track_mean_len` | `ndarray[float64]` | Mean interval length of each track; 0 for a track without intervals. |
| `meta` | `DataFrame | None` | Per-track metadata indexed by `track_names`; `None` until `attach_meta`. |

Every array the atlas holds is read-only: writing into one raises
`ValueError: assignment destination is read-only`. No method changes the index
after construction; `attach_meta` replaces `meta` and nothing else.

### `Atlas.make`

```python
Atlas.make(paths, *, chrom_sizes, names=None, workers=None, progress=None, dedup=False,
           meta=None, meta_columns=None, meta_id_col=None, meta_sep="\t", name_pattern=None) -> Atlas
```

| Argument | Default | Meaning |
|---|---|---|
| `paths` | required | A glob (matches sorted), a directory (every `.bed`, `.narrowPeak` and `.broadPeak`, plain or `.gz`, sorted), one path, or a list of paths (order kept). Track order is file order. |
| `chrom_sizes` | required | A `.chrom.sizes` path, a `{chrom: length}` dict, a pandas Series, a `Genome` with sizes, or a cooler. Sets the chromosomes, their order and `genome_size`. |
| `names` | `None` | Track ids, one per file. Default: the file name without its BED-family extension. |
| `name_pattern` | `None` | A regex applied with `re.search` to the file name; the first group (or the whole match) becomes the id. Ignored when `names` is given. |
| `workers` | `None` | Reader processes; `None` is half the cores. `workers=1` reads in the calling process. The atlas is the same for every value. |
| `progress` | `None` | `True` draws a progress bar on stderr; a callable is called as `progress(files_read, files)`. |
| `dedup` | `False` | Keep tracks with identical intervals once: the first stays, and its `meta["duplicate_of"]` lists the names of the tracks left out. |
| `meta`, `meta_columns`, `meta_id_col`, `meta_sep` | `None`, `None`, `None`, `"\t"` | When `meta` is given, passed to `attach_meta(meta, id_col=meta_id_col, columns=meta_columns, sep=meta_sep)`. |

Each file is read with polars as tab-separated text without a header. Leading
lines that are blank or start with `#`, `track` or `browser` are skipped;
only the first three columns are used, and strand and extra columns are
ignored. An empty file gives a track with no intervals. Rows on chromosomes
that `chrom_sizes` lacks are dropped with one `UserWarning`; a naming-style
mismatch between the files and `chrom_sizes` raises `ValueError`. With
`workers > 1` the reader processes are started with `spawn`, so a script that
calls `make` that way needs an `if __name__ == "__main__":` guard.

`make` raises `ValueError` when no file matches, when `names` and the files
differ in length, when two tracks share a name, for a start or end that is
not an integer, and for a row without a chromosome, start or end. A listed
file that does not exist raises `FileNotFoundError` naming the first one.

On three small tracks, each with six 200-bp intervals on `chr1` and one on
`chr2`:

```python
CHROM_SIZES = {"chr1": 20_000, "chr2": 8_000}
atlas = Atlas.make(["t0.bed", "t1.bed", "t2.bed"], chrom_sizes=CHROM_SIZES, workers=1)
atlas
# -> Atlas(tracks=3, intervals=21, genome_size=28,000)
atlas.track_names, atlas.track_n_intervals, atlas.layer_offsets["chr1"]
# -> (['t0', 't1', 't2'], array([7, 7, 7]), array([ 0, 18, 18, 18, 18, 18]))
Atlas.make("tracks/", chrom_sizes="genome.chrom.sizes", workers=1)                  # a directory
# -> Atlas(tracks=3, intervals=21, genome_size=28,000)
Atlas.make("t*.bed", chrom_sizes=gb.Genome.from_sizes(CHROM_SIZES), names=["x", "y", "z"], workers=1).track_names
# -> ['x', 'y', 'z']
Atlas.make("t0.bed", chrom_sizes=CHROM_SIZES, name_pattern=r"^t(\d)").track_names
# -> ['0']
Atlas.make("none/*.bed", chrom_sizes=CHROM_SIZES)
# -> ValueError: No BED files matched: 'none/*.bed'
```

### `Atlas.attach_meta`

```python
atlas.attach_meta(meta, *, id_col=None, columns=None, sep="\t") -> Atlas
```

| Argument | Default | Meaning |
|---|---|---|
| `meta` | required | A delimited file (`str` or `os.PathLike`; every column read as text) or a pandas DataFrame (copied). |
| `id_col` | `None` | The column joined against `track_names`; default the first column. It becomes the index of `meta`. |
| `columns` | `None` | Column names for a file without a header. Ignored for a DataFrame. |
| `sep` | `"\t"` | The file's delimiter, one character. |

`attach_meta` replaces `meta` with the table reindexed to `track_names` and
returns the atlas. Tracks without a row get missing values and one
`UserWarning` with their count; rows for unknown ids are dropped. It raises
`ValueError` when no track name matches an id (`meta` is left unchanged) or
when `id_col` holds a repeated id, and `KeyError` when `id_col` is not a
column. The metadata columns follow the track columns in the track table and
in every `giggle` and `enrich` result.

```python
import pandas as pd
atlas.attach_meta(pd.DataFrame({"id": ["t0", "t1", "t9"], "factor": ["AR", "FOXA1", "X"]}), id_col="id")
# -> UserWarning: 1 tracks have no metadata row (t2); their metadata is NaN
atlas.meta
# ->    factor
#    id
#    t0     AR
#    t1  FOXA1
#    t2    NaN
atlas.attach_meta("meta.tsv", columns=["id", "factor"])   # no header; rows t0 AR, t1 FOXA1, t2 FOXA1
atlas.columns
# -> ['name', 'n_intervals', 'mean_len', 'factor']
```

### `Atlas.giggle`

```python
atlas.giggle(query, *, ref=None, alternative="two-sided") -> pandas.DataFrame
```

| Argument | Default | Meaning |
|---|---|---|
| `query` | required | A `Loci`. |
| `ref` | `None` | `None` compares the query with the genome. A `Loci` compares it with this reference set instead. |
| `alternative` | `"two-sided"` | `"two-sided"` (GIGGLE's score), `"greater"` (enrichment) or `"less"` (depletion). Another value raises `ValueError`. |

`giggle` computes the score of GIGGLE `search -s` for every track. With
`n_query` query intervals on atlas chromosomes of mean length
`mean_query_len`, and a track of `n_track` intervals of mean length
`mean_track_len`, the four cells of the table `[[n11, n12], [n21, n22]]` are:

| Cell | Genome null (`ref=None`) | With `ref` |
|---|---|---|
| `n11` | (query interval, track interval) pairs that overlap | the same |
| `n12` | `max(0, n_query − n11)` | the same |
| `n21` | `max(0, n_track − n11)` | (ref interval, track interval) pairs that overlap |
| `n22` | `max(0, ⌊max(n11 + n12 + n21, genome_size / (mean_track_len + mean_query_len))⌋ − (n11 + n12 + n21))` | `max(0, n_ref − n21)` |

`n11` counts pairs: a query interval that overlaps two intervals of a track
counts twice, so `n11` can exceed `n_query`. From the cells:

- `p` is the Fisher exact p-value of the table, from
  [`stats.fisher`](#statsfisher). The two-sided p is the sum of the
  probabilities of every table with the same margins that is no more probable
  than the observed one, the rule of R `fisher.test` and of GIGGLE itself. `p`
  is not clipped, so it reads `0.0` below the smallest float.
- `odds_ratio = ((n11 + 1) / max(1, n12)) / ((n21 + 1) / (n22 + 1))`, GIGGLE's
  own formula.
- `odds_ratio_low` and `odds_ratio_high` bound a 95% interval around
  `odds_ratio` on the same cells: `exp(ln odds_ratio ∓ 1.96 · SE)` with
  `SE = √(1/(n11 + 1) + 1/max(1, n12) + 1/(n21 + 1) + 1/(n22 + 1))`.
- `giggle_score = log2(odds_ratio) · (−log10 p)`, negative for depletion. The
  `−log10 p` is the `log10_p` of `stats.fisher`, computed in log space, so the
  score stays finite and keeps growing where `p` underflows to 0.

A table with only one possible outcome (all cells 0, or a zero margin) has
`p = 1` and a score of 0.

The result has one row per track, sorted by `giggle_score` descending with a
new `RangeIndex`:

| Column | Meaning |
|---|---|
| `name` | Track. |
| `n_query` | Query intervals on atlas chromosomes. |
| `n_ref` | Reference intervals on atlas chromosomes (with `ref` only). |
| `n_track` | Intervals of the track. |
| `n_overlaps` | `n11`. |
| `n_ref_overlaps` | `n21`, the reference's overlapping pairs (with `ref` only). |
| `odds_ratio`, `odds_ratio_low`, `odds_ratio_high` | GIGGLE's odds ratio and its 95% interval. |
| `p` | Fisher exact p-value for `alternative`. |
| `giggle_score` | The sort key. |
| metadata columns | From `meta`, when attached. |

`giggle` raises `TypeError` when `query` or `ref` is not a `Loci`, and
`ValueError` when either has no interval on atlas chromosomes. A track's row
depends only on the query, the track and `genome_size`, so it is the same on
any `subset` that keeps the track. `query.giggle(atlas, **kw)` calls
`atlas.giggle(query, **kw)`.

```python
cre = gb.Loci.make("peaks.bed")                 # seven peaks
atlas.giggle(cre)[["name", "n_overlaps", "odds_ratio", "p", "giggle_score", "factor"]]
# ->   name  n_overlaps  odds_ratio         p  giggle_score factor
#    0   t2           3   13.600000  0.013649      7.022297  FOXA1
#    1   t1           2    6.700000  0.117142      2.555600  FOXA1
#    2   t0           0    1.160714  1.000000      0.000000     AR
ref = gb.Loci.make("t1.bed")
atlas.giggle(cre, ref=ref, alternative="greater").columns.tolist()
# -> ['name', 'n_query', 'n_ref', 'n_track', 'n_overlaps', 'n_ref_overlaps', 'odds_ratio',
#     'odds_ratio_low', 'odds_ratio_high', 'p', 'giggle_score', 'factor']
cre.giggle(atlas).shape
# -> (3, 10)
atlas.giggle(cre.to_pandas())
# -> TypeError: query must be a Loci; build one with Loci.make(path) or Loci.from_frame(df)
```

### `Atlas.enrich`

```python
atlas.enrich(query, *, n=10, pool=None, sample=None, replace=False, keep_chrom=True,
             weights=None, contrast=None, ci=0.95, seed=0, progress=None) -> pandas.DataFrame
```

| Argument | Default | Meaning |
|---|---|---|
| `query` | required | A `Loci`, or a `{group: Loci}` dict of named groups. |
| `n` | `10` | Iterations. |
| `pool` | `None` | `None`: the null shuffles the query's positions. A `Loci`: the null draws intervals from this universe. |
| `sample` | `None` | Per iteration, subsample every group to `sample` intervals; with a `pool`, one pool draw of `sample` intervals per iteration is shared by all groups. |
| `replace` | `False` | Draw with replacement (subsamples and pool draws). |
| `keep_chrom` | `True` | Genome shuffle only: each interval stays on its chromosome. `False` draws chromosomes in proportion to their length. |
| `weights` | `None` | One non-negative, finite weight per query row (a `{group: array}` dict for a dict query), for example the `weights` of [`stats.matched_background`](#statsmatched_background). |
| `contrast` | `None` | A list of `(A, B)` pairs of group names of a dict query; each pair is tested A against B. |
| `ci` | `0.95` | Level of the percentile interval of a contrast. |
| `seed` | `0` | Seeds a local `np.random.default_rng`; the global NumPy generator is not touched. The same seed and inputs (group order included) give the same result. `None` draws from OS entropy. |
| `progress` | `None` | `True` draws a progress bar; a callable is called as `progress(done, n)` after each iteration. |

`enrich` counts regions: per track, the query intervals (or the null's
intervals) that overlap at least one interval of the track, each counted
once, however many track intervals it overlaps. An interval drawn twice with
`replace=True` counts twice. The observed count is computed once without
`sample`, and from a fresh subsample in every iteration with it. The null of
an iteration is one of three:

| Null | How it is drawn |
|---|---|
| genome shuffle (`pool=None`) | Each interval keeps its length and gets a uniform start on its chromosome (or on a chromosome drawn by length with `keep_chrom=False`). Groups shuffle independently; with `sample`, the null shuffles the very intervals the observed side drew. |
| `pool` without `sample` | Each group draws as many pool intervals as it has, independently. |
| `pool` with `sample` | One draw of `sample` pool intervals, shared by every group. |

With `weights`, the observed side is drawn again in every iteration: each
group draws `sample` regions (or as many as it has) with probabilities
`w / w.sum()`, always with replacement, so a group smaller than `sample` is
accepted. The genome shuffle then shuffles the regions drawn in that
iteration; pool nulls are drawn as without weights.

The result has one row per track (per group and track for a dict query, with
a leading `group` column, groups in dict order), sorted by `z` descending
within each group:

| Column | Meaning |
|---|---|
| `group` | The group (dict query only). |
| `name` | Track. |
| `observed`, `expected` | Mean observed and mean null region counts over the iterations. |
| `obs_std`, `null_std` | Their standard deviations (ddof = 1; 0 when `n == 1`). |
| `log2fc` | `log2((observed + 1) / (expected + 1))`. |
| `z` | Mean over standard deviation of the per-iteration `observed − null` (ddof = 1; 0 when the deviation is 0 or `n == 1`). |
| `p` | Empirical one-sided p for enrichment: `(1 + #iterations with observed − null ≤ 0) / (n + 1)`. |
| `n_track` | Intervals of the track. |
| metadata columns | From `meta`, when attached. |

With `contrast`, every pair `(A, B)` is drawn together, in every iteration
from the same random stream, and each group gets its own null of its own
size. The genome shuffle shuffles the regions both groups drew; a pool draw of
`nA + nB` regions gives the first `nA` to A and the rest to B. Per track and
iteration the paired value is `log2` of A's `(observed + 1) / (null + 1)` over
B's. The result has one row per pair and track (pairs in `contrast` order,
each sorted by `log2_ratio` descending) with the columns `group_a`, `group_b`,
`name`, `log2_ratio` (the mean over the iterations), `log2_ratio_low` and
`log2_ratio_high` (its `(1 − ci) / 2` and `(1 + ci) / 2` percentiles),
`n_track` and the metadata columns.

`enrich` raises `TypeError` for a query, group or pool that is not a `Loci`,
and for a `contrast` item that is not a pair of group names. It raises
`ValueError` for `n <= 0`, an empty group dict, a group or pool with no
interval on atlas chromosomes, `sample <= 0`, an unweighted group or a pool
smaller than `sample` with `replace=False`, weights of the wrong length,
negative, non-finite or summing to 0, a `weights` dict with a single query or
with keys other than the groups, a `contrast` with a single query, an unknown
group or a group paired with itself, and `ci` outside `(0, 1)`.
`query.enrich(atlas, n=10, **kw)` calls `atlas.enrich(query, n=n, **kw)`.

```python
atlas.enrich(cre, n=20)[["name", "observed", "expected", "log2fc", "z", "p"]]
# ->   name  observed  expected    log2fc         z         p
#    0   t2       3.0      0.50  1.415037  3.632416  0.047619
#    1   t1       2.0      0.75  0.777608  1.589527  0.238095
#    2   t0       0.0      0.85 -0.887525 -0.910745  1.000000
groups = {"a": cre[:4], "b": cre[4:]}
atlas.enrich(groups, n=5).columns.tolist()
# -> ['group', 'name', 'observed', 'expected', 'obs_std', 'null_std', 'log2fc', 'z', 'p', 'n_track', 'factor']
atlas.enrich(cre, pool=gb.Loci.make("t2.bed"), n=5, sample=3, seed=1).shape
# -> (3, 10)
atlas.enrich(cre, n=5, weights=[1, 1, 1, 1, 4, 4, 4])[["name", "observed", "expected"]]
# ->   name  observed  expected
#    0   t2       2.0       0.4
#    1   t1       1.0       0.4
#    2   t0       0.0       0.4
atlas.enrich(groups, n=20, contrast=[("a", "b")])[["group_a", "group_b", "name", "log2_ratio",
                                                   "log2_ratio_low", "log2_ratio_high"]]
# ->   group_a group_b name  log2_ratio  log2_ratio_low  log2_ratio_high
#    0       a       b   t1    1.276466        0.000000         2.584963
#    1       a       b   t2    0.664211       -0.415037         1.892068
#    2       a       b   t0   -0.279248       -1.802857         1.000000
cre.enrich(atlas, n=5).shape
# -> (3, 10)
```

### `Atlas.summarise`

```python
atlas.summarise(res, by, *, top_k=50) -> pandas.DataFrame
```

| Argument | Default | Meaning |
|---|---|---|
| `res` | required | A `giggle` or `enrich` result of this atlas; its `name` column and its row order (best first) are used. |
| `by` | required | A column of `meta` that groups the tracks (antigen, cell type, ...). |
| `top_k` | `50` | The first `top_k` rows of `res` form the top set. |

`summarise` asks, per metadata group, whether the group's tracks are
over-represented among the best `top_k` tracks of `res`. It runs
[`stats.topk`](#statstopk) on the row order of `res`: with `N` tracks in
`res`, `n_group` of them in group `g` and `n_top` of those among the first
`top_k` rows, `p = P(X ≥ n_top)` for `X ~ Hypergeom(N, n_group, top_k)`, and
`p_adj` is the Benjamini–Hochberg adjustment over the groups. Tracks whose
`by` value is missing count in `N` and form no group. The result has one row
per group, sorted by `p`: the group value (in a column named `by`),
`n_group`, `n_top`, `expected` (`top_k · n_group / N`), `p` and `p_adj`. A
result with a `group` column or with contrast pairs is summarised per query
group or pair, with those columns leading, one block per group or pair in
their order in `res`. `summarise` is not `summary`, the alias of `describe`.

It raises `ValueError` when no metadata is attached, when `top_k` is below 1
or above the number of tracks in `res`, or when `res` names a track the atlas
lacks, and `KeyError` when `by` is not a column of `meta`.

```python
res = atlas.giggle(cre)
atlas.summarise(res, "factor", top_k=2)
# ->   factor  n_group  n_top  expected         p     p_adj
#    0  FOXA1        2      2  1.333333  0.333333  0.666667
#    1     AR        1      0  0.666667  1.000000  1.000000
```

### `Atlas.subset`

```python
atlas.subset(names) -> Atlas
```

`subset` returns a new atlas of the named tracks, in the atlas's track order,
cut from the index without reading a file. Chromosomes, sizes and
`genome_size` stay; track ids are renumbered, the layers are built again, and
the kept `meta` rows are copied. It raises `KeyError` listing the names the
atlas lacks and `ValueError` for an empty or repeated `names`.

```python
small = atlas.subset(["t2", "t0"])
small.track_names, small.meta["factor"].tolist()
# -> (['t0', 't2'], ['AR', 'FOXA1'])
bool(small.giggle(cre).set_index("name").loc["t2", "giggle_score"] == res.set_index("name").loc["t2", "giggle_score"])
# -> True
```

### `Atlas.save` and `Atlas.load`

```python
atlas.save(path) -> None
Atlas.load(path) -> Atlas
```

`save` writes into the directory `path`, created when missing:

| File | Contents |
|---|---|
| `intervals.npz` | `chrom_names`, `chrom_sizes` (`int64`, in `chrom_names` order), `track_names`, `track_n_intervals`, `track_mean_len`, `layer_offsets` (one row of six offsets per chromosome), and for the `i`-th chromosome `starts_i`, `ends_i`, `track_ids_i`. Plain arrays, uncompressed, no pickles. |
| `meta.parquet` | The metadata with its index, written with `DataFrame.to_parquet`; removed when `meta` is `None`. |

Files of the same names are overwritten. A metadata column that pyarrow
cannot write (mixed types) raises pyarrow's own error. `load` reads the
directory without pickles; the index, the track arrays and the metadata come
back exactly, dtypes, missing values and the index name included. A file that
is not such a directory raises `ValueError`.

```python
atlas.save("atlas_index")
back = Atlas.load("atlas_index")
back.track_names == atlas.track_names, back.meta.equals(atlas.meta)
# -> (True, True)
sorted(p.name for p in __import__("pathlib").Path("atlas_index").iterdir())
# -> ['intervals.npz', 'meta.parquet']
```

### The track table

As a table, an `Atlas` is its track table: one row per track with `name`,
`n_intervals`, `mean_len` and the metadata columns.

| Member | Returns |
|---|---|
| `len(atlas)`, `iter(atlas)` | The number of tracks; the track names. |
| `atlas.shape`, `atlas.columns` | `(tracks, columns)`; the column names. |
| `atlas["t1"]`, `atlas[i]` | That track's row as a dict; `KeyError` for an unknown name, `IndexError` out of range. |
| `atlas.to_pandas()`, `to_polars()`, `to_arrow()` | The track table. |
| `atlas.head(n=5)`, `tail(n=5)` | The first or last `n` rows as a DataFrame. |
| `atlas.describe()` (alias `summary()`) | One `value` column: tracks, chromosomes, genome size, intervals, index bytes (12 per interval), intervals per track min / median / max, mean interval length, metadata columns. |
| `repr(atlas)` | `Atlas(tracks=…, intervals=…, genome_size=…)`. |
| `atlas._repr_html_()` | The notebook summary. |

The Arrow C stream, `__dataframe__` and narwhals protocols are implemented,
so `pl.DataFrame(atlas)` and `duckdb.sql(...)` take an atlas directly.

```python
atlas.shape, atlas.columns, list(atlas)
# -> ((3, 4), ['name', 'n_intervals', 'mean_len', 'factor'], ['t0', 't1', 't2'])
atlas["t1"]
# -> {'name': 't1', 'n_intervals': 7, 'mean_len': 200.0, 'factor': 'FOXA1'}
atlas.describe()
# ->                                 value
#    tracks                           3
#    chromosomes                      2
#    genome size                  28000
#    intervals                       21
#    index bytes                    252
#    intervals per track min          7
#    intervals per track median     7.0
#    intervals per track max          7
#    mean interval length         200.0
#    metadata columns            factor
```

---

## `genomeblocks.stats`
{: .sec-navy }

```python
from genomeblocks import stats
```

The statistics that the library's results report, each checked against the
reference implementation named in its entry. `Atlas.giggle`, `Atlas.enrich`,
`Atlas.summarise`, `compare_motifs` and the loop callers use them. Every
function is pure, apart from the warnings it names, and returns new arrays or
frames.

| Function | Returns |
|---|---|
| `bh(p)` | Benjamini–Hochberg adjusted p-values. |
| `fisher(a, b, c, d, *, alternative="two-sided", ci=0.95)` | Fisher's exact test and the odds ratio of many 2 × 2 tables. |
| `rate_ratio(a, b, *, weights_b=None, ci=0.95)` | Per feature, the ratio of its presence rate in a test set over a (weighted) control. |
| `topk(scores, groups, k, *, descending=True)` | Per group, the hypergeometric test of its share of the top `k` items. |
| `matched_background(target, pool, covariates, *, ratio=2, bins=None, seed=0)` | A background drawn from `pool` to match `target` on covariates, with weights. |
| `balance(covariates, target, rows, weights, *, pool=None)` | Covariate means and standardized mean differences before and after matching. |

### `stats.bh`

```python
stats.bh(p) -> numpy.ndarray
```

`bh` takes a 1-D array of p-values in `[0, 1]` and returns the
Benjamini–Hochberg adjusted values (`p_adj`) as a new float64 array aligned to
`p`, capped at 1. A NaN entry stays NaN and is not counted among the tests, as
R `p.adjust(p, "BH")` does. It raises `ValueError` for a value outside
`[0, 1]` and for an input that is not 1-D.

```python
stats.bh([0.01, 0.04, 0.03, float("nan"), 0.5])
# -> array([0.04      , 0.05333333, 0.05333333,        nan, 0.5       ])
```

### `stats.fisher`

```python
stats.fisher(a, b, c, d, *, alternative="two-sided", ci=0.95) -> pandas.DataFrame
```

| Argument | Default | Meaning |
|---|---|---|
| `a`, `b`, `c`, `d` | required | Non-negative integer arrays of one length (scalars broadcast): the cells of each table `[[a, b], [c, d]]`. A float with an integral value is taken as that integer. |
| `alternative` | `"two-sided"` | `"two-sided"`, `"greater"` (`P(X ≥ a)`) or `"less"` (`P(X ≤ a)`), with `X ~ Hypergeom(a+b+c+d, a+c, a+b)`. |
| `ci` | `0.95` | Level of the odds-ratio interval. |

The result has one row per table, in input order:

| Column | Meaning |
|---|---|
| `odds_ratio` | `((a + ½)(d + ½)) / ((b + ½)(c + ½))`, the Woolf estimate with ½ added to every cell. |
| `odds_ratio_low`, `odds_ratio_high` | `exp(ln OR ∓ z · √(Σ 1/(cell + ½)))`, `z` the `(1 + ci)/2` normal quantile. |
| `p` | Fisher's exact p. Two-sided: the sum of the probabilities of every table with the same margins whose probability is at most the observed one's × (1 + 1e-7), capped at 1, the rule of R `fisher.test`. Not clipped. |
| `log10_p` | The same p computed in log space; finite where `p` underflows to 0. |

A table with only one possible outcome (all cells 0, or a zero margin) has
`p = 1` and `log10_p = 0`. The p-value is summed over the tails, not over the
whole support, so the cost does not grow with the table's size. `fisher`
raises `ValueError` for negative or non-integer cells, cells of unequal
lengths, `ci` outside `(0, 1)` and another `alternative`.

```python
stats.fisher([3, 10, 2000], [1, 5, 10], [1, 5, 10], [3, 10, 2000])[["odds_ratio", "p", "log10_p"]]
# ->      odds_ratio         p      log10_p
#    0      5.444444  0.485714    -0.313619
#    1      3.644628  0.143111    -0.844327
#    2  36299.321995  0.000000 -1155.014423
stats.fisher(3, 1, 1, 3, alternative="greater")["p"].tolist()
# -> [0.24285714285714294]
```

### `stats.rate_ratio`

```python
stats.rate_ratio(a, b, *, weights_b=None, ci=0.95) -> pandas.DataFrame
```

| Argument | Default | Meaning |
|---|---|---|
| `a` | required | Presence (0/1 or bool) in the test set: an `(n_a,)` or `(n_a, k)` array or a DataFrame, one row per element and one column per feature. |
| `b` | required | Presence in the control, the same way. Two DataFrames are matched by column name; otherwise columns are matched by position. |
| `weights_b` | `None` | One non-negative weight per control row, such as the `weights` of `matched_background`; `None` weighs every row 1. |
| `ci` | `0.95` | Interval level. |

The result has one row per feature (indexed by the DataFrame's columns when
one is given): `rate_a` (mean of `a`), `rate_b` (weighted mean of `b`), `n_a`,
`n_b` (the Kish effective size `(Σw)² / Σw²`), `rate_ratio = rate_a / rate_b`,
and `rate_ratio_low` / `rate_ratio_high`, the Katz log interval with the
control counted at its Kish size. A zero rate gives a ratio of 0 (`rate_a = 0`),
`inf` (`rate_b = 0`) or NaN (both), NaN interval bounds, and one `UserWarning`
with the count of such features. `rate_ratio` raises `ValueError` for values
other than 0 and 1, an empty `a` or `b`, columns that do not match, invalid
weights and `ci` outside `(0, 1)`.

```python
import numpy as np
a = pd.DataFrame({"M1": [1, 1, 0, 1], "M2": [0, 1, 0, 0]})
b = pd.DataFrame({"M1": [1, 0, 0, 0, 1, 0], "M2": [0, 1, 0, 0, 1, 0]})
stats.rate_ratio(a, b)[["rate_a", "rate_b", "rate_ratio", "rate_ratio_low", "rate_ratio_high"]]
# ->     rate_a    rate_b  rate_ratio  rate_ratio_low  rate_ratio_high
#    M1    0.75  0.333333        2.25        0.634942         7.973165
#    M2    0.25  0.333333        0.75        0.097522         5.767929
```

### `stats.topk`

```python
stats.topk(scores, groups, k, *, descending=True) -> pandas.DataFrame
```

`topk` takes one score and one group label per item and a top-set size `k`
between 1 and the number of items `N`. It ranks the items by score (highest
first; `descending=False` lowest first; NaN last; ties keep input order) and
returns one row per group, sorted by `p` then label: `group`, `n_group`,
`n_top` (its items among the first `k`), `expected = k · n_group / N`,
`p = P(X ≥ n_top)` with `X ~ Hypergeom(N, n_group, k)` (scipy
`hypergeom.sf(n_top − 1, N, n_group, k)`), and `p_adj` (`bh` over the
groups). It raises `ValueError` when `scores` and `groups` differ in length or
`k` is out of range. [`Atlas.summarise`](#atlassummarise) is `topk` on a
result's row order.

```python
stats.topk([9, 8, 7, 1, 0.5, 0.2], ["AR", "AR", "AR", "FOXA1", "FOXA1", "GATA2"], 3)
# ->    group  n_group  n_top  expected     p  p_adj
#    0     AR        3      3       1.5  0.05   0.15
#    1  FOXA1        2      0       1.0  1.00   1.00
#    2  GATA2        1      0       0.5  1.00   1.00
```

### `stats.matched_background`

```python
stats.matched_background(target, pool, covariates, *, ratio=2, bins=None, seed=0)
    -> tuple[numpy.ndarray, numpy.ndarray, numpy.ndarray]
```

| Argument | Default | Meaning |
|---|---|---|
| `target` | required | A boolean mask or int64 row numbers into `covariates`: the rows to match. |
| `pool` | required | A boolean mask or row numbers: the rows to draw from. Target rows in it are left out. |
| `covariates` | required | A DataFrame (one column per covariate), an `(n, k)` or an `(n,)` array, one row per row of the table `target` and `pool` point into (GC content, length, signal, ...). |
| `ratio` | `2` | Background rows wanted per target row. |
| `bins` | `None` | Strata per covariate: one `int`, or one per covariate. `None` is 20 for one covariate, 8 each for two, 5 each for three or more. |
| `seed` | `0` | Seed of a local `np.random.default_rng`. |

The strata are the cells of per-covariate quantile bins of the target's
values (numpy's default `np.quantile`); every row is binned with
`np.digitize`, so pool values outside the target's range fall into the first
or last stratum. A stratum with `n_t` target rows draws
`min(n_pool, max(1, round(ratio · n_t)))` of its pool rows without
replacement, each weighing `ratio · n_t / take`; the weights are normalised to
mean 1. Target rows in strata without pool rows, and rows with a NaN
covariate, are dropped, with one `UserWarning` giving their count.

It returns `(rows, weights, kept)`: the drawn pool rows (int64, sorted), their
weights (float64), and a boolean mask over the target rows that is `False`
for the dropped ones. The same inputs and `seed` give the same draw. It raises
`ValueError` for row numbers outside `0 … n − 1`, a mask of the wrong length,
an empty target, a pool that is empty once the target rows are left out,
`ratio <= 0` and invalid `bins`. The weights feed `Atlas.enrich(weights=)`
and `stats.rate_ratio(weights_b=)`.

```python
rng = np.random.default_rng(0)
cov = pd.DataFrame({"gc": np.r_[rng.normal(0.52, 0.05, 100), rng.normal(0.47, 0.07, 2000)],
                    "length": np.r_[rng.normal(700, 150, 100), rng.normal(600, 200, 2000)]})
target = np.r_[np.ones(100, bool), np.zeros(2000, bool)]
rows, weights, kept = stats.matched_background(target, ~target, cov, ratio=2, bins=4)
len(rows), round(float(weights.mean()), 6), int(kept.sum())
# -> (200, 1.0, 100)
```

### `stats.balance`

```python
stats.balance(covariates, target, rows, weights, *, pool=None) -> pandas.DataFrame
```

`balance` describes how well a background matches a target, as R cobalt
`bal.tab` with `s.d.denom = "pooled"` does. `target` is a boolean mask or row
numbers (pass `np.flatnonzero(target)[kept]` to describe the matched set),
`rows` and `weights` come from `matched_background`, and `pool` is the rows
the background was drawn from (`None`: every non-target row). It returns one
row per covariate: `feature`, `target_mean`, `background_mean_before` (the
unweighted pool mean), `background_mean_after` (the weighted mean over
`rows`), `smd_before` and `smd_after`. Both standardized mean differences
divide by the same pooled SD, `√((s²_target + s²_before) / 2)`; an absolute
value below 0.1 reads as balanced. NaN covariate values are left out of each
mean. It raises `ValueError` when `rows` and `weights` differ in length, for
row numbers out of range, a mask of the wrong length, an empty pool and a
negative or non-finite weight.

```python
stats.balance(cov, np.flatnonzero(target)[kept], rows, weights, pool=~target)
# ->   feature  target_mean  background_mean_before  background_mean_after  smd_before  smd_after
#    0      gc     0.524055                0.467804               0.515926    0.933594   0.134907
#    1  length   692.407283              601.549724             664.432155    0.522106   0.160757
```

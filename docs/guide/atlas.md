---
title: Atlas
parent: User Guide
layout: default
nav_order: 9
---

# Atlas
{: .no_toc }

GIGGLE enrichment of a region set against a large collection of BED tracks
(all of ChIP-Atlas, say). One index holds every interval of every track, so a
query is scored against all tracks in one pass, with exact overlap counts.
{: .fs-5 .fw-300 }

## Table of contents
{: .no_toc .text-delta }

1. TOC
{:toc}

---

## The idea
{: .sec-navy }

An `Atlas` stores the intervals of all its tracks in one table per
chromosome, sorted and split into four layers in which no interval contains
another, plus a small remainder. A query interval finds the track intervals
it overlaps with two binary searches per layer, and the overlaps are counted
per track. Two tests are built on these counts:

- `giggle` is the score of GIGGLE `search -s`: a Fisher 2 × 2 table per track
  from the number of overlapping (query, track) interval pairs, the track's
  size and the genome size, with GIGGLE's odds ratio and the two-sided Fisher
  p-value (where it differs from GIGGLE's program, see
  [GIGGLE search](#giggle-search--atlasgigglequery)).
- `enrich` is a Monte-Carlo test: it counts the query regions that overlap
  each track and compares them with regions shuffled in the genome or drawn
  from a universe you give, over many seeded iterations.

<figure class="gb-fig"><div class="gb-fig-body">
{% include diagrams/atlas-index.svg %}
</div><figcaption>
<strong>One index, two binary searches per layer.</strong> The intervals of all tracks on a chromosome are sorted and split into four layers in which no interval contains another, plus a remainder. A query interval finds its overlaps in each layer as one run from two <code>searchsorted</code> calls and stops at the first layer with no hit. The track ids of the runs, counted per track, give the overlap counts both tests start from: <code>giggle</code> counts overlapping pairs, <code>enrich</code> the query intervals with a hit.
</figcaption></figure>

`summarise` then asks which metadata groups (antigens, cell types) are
over-represented among the best tracks of either result.

> Layer et al., *GIGGLE: a search engine for large-scale integrated genome
> analysis.* Nat. Methods 15, 123–126 (2018).

Every query, reference, pool and group is a `Loci`. Build one with
[`Loci.make`]({{ '/api/loci/' | relative_url }}) from a BED file, or with
`Loci.from_frame` from a pandas or polars frame.

```python
import genomeblocks as gb
from genomeblocks import Atlas
```

---

## Building an index — `Atlas.make`
{: .sec-navy }

```python
if __name__ == "__main__":                 # needed when workers > 1: the readers are spawned processes
    atlas = Atlas.make(
        "chipatlas/*.bed.gz",              # a glob, a directory, one path, or a list of paths
        chrom_sizes="hg38.chrom.sizes",    # a path, {chrom: length}, a Genome, a pandas Series, or a cooler
        names=None,                        # track names; default: the file name without its BED extension
        name_pattern=r"^[^.]+",            # or a regex over the file name: keep just the SRX accession
        workers=None,                      # None = half the cores, one file per task
        progress=True,                     # a progress bar over the files
        meta="chipatlas_meta.tsv",         # optional per-track table (see below)
        meta_id_col="srx",
    )
```

`paths` is a glob string, a directory (every `.bed` / `.narrowPeak` /
`.broadPeak`, gzipped or not), a single file, or an explicit list.
`chrom_sizes` is a UCSC `.chrom.sizes` path, a `{chrom: length}` dict, a
`gb.Genome` with sizes (`Genome.from_fasta("hg38.fa")`), a pandas Series, or a
`cooler.Cooler`. Its order is the chromosome order of the index, and its total
is the genome size of the GIGGLE score.

Rows on chromosomes that `chrom_sizes` lacks are dropped with one warning that
counts them. Track files in another naming style than `chrom_sizes` (`1`
against `chr1`) raise `ValueError`, because every one of their rows would be
dropped otherwise.

Track names default to the file name with its extension stripped
(`SRX23002840.05.bed.gz` → `SRX23002840.05`). `name_pattern` is applied with
`re.search` to the file name and keeps the first group (or the whole match):
`r"^[^.]+"` gives `SRX23002840`, which is what joins against a metadata table.
`names=` sets them one by one. Two tracks with one name raise `ValueError`.

`workers=1` reads the files in the calling process. With more workers the
files are read by spawned processes, so a script needs the
`if __name__ == "__main__":` guard shown above; the atlas is the same either
way.

On three small tracks, each with six 200-bp intervals on `chr1` and one on
`chr2`:

```python
atlas = Atlas.make(["t0.bed", "t1.bed", "t2.bed"], chrom_sizes={"chr1": 20_000, "chr2": 8_000}, workers=1)
atlas
# -> Atlas(tracks=3, intervals=21, genome_size=28,000)
atlas.track_names, atlas.track_n_intervals, atlas.track_mean_len
# -> (['t0', 't1', 't2'], array([7, 7, 7]), array([200., 200., 200.]))
```

A glob with no match raises `ValueError: No BED files matched ...`; a list with
missing files raises `FileNotFoundError` naming the first missing path.

Collections often hold the same experiment twice. `dedup=True` keeps one
track per set of identical intervals, the first in track order, and lists the
others in its `meta["duplicate_of"]`:

```python
Atlas.make(["t0.bed", "t1.bed", "tracks/t1.bed"], chrom_sizes={"chr1": 20_000, "chr2": 8_000},
           names=["t0", "t1", "t1_copy"], dedup=True, workers=1).meta
# ->    duplicate_of
#    t0           []
#    t1    [t1_copy]
```

### Save and load

`save` writes a directory of plain arrays (`intervals.npz`, no pickles) and,
when metadata is attached, `meta.parquet`. `load` reads it back exactly,
metadata dtypes and missing values included, without the files that built it:

```python
atlas.save("chipatlas_hg38")
atlas = Atlas.load("chipatlas_hg38")
```

---

## The track table
{: .sec-navy }

An `Atlas` is a table of its tracks: one row per track with `name`,
`n_intervals`, `mean_len` (mean interval length) and any metadata columns.

```python
atlas.shape, atlas.columns
# -> ((3, 3), ['name', 'n_intervals', 'mean_len'])
atlas.head(2)
# ->   name  n_intervals  mean_len
#    0   t0            7     200.0
#    1   t1            7     200.0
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
#    metadata columns                 —
atlas["t1"]                       # one track's row as a dict (by name or position)
# -> {'name': 't1', 'n_intervals': 7, 'mean_len': 200.0}
list(atlas)
# -> ['t0', 't1', 't2']
```

The index costs 12 bytes per interval (`index bytes` above). `to_pandas()`,
`to_polars()`, `to_arrow()` and the Arrow / dataframe-interchange protocols
are there too, so polars, DuckDB and seaborn take the atlas as it is:

```python
import polars as pl, duckdb, seaborn as sns

pl.DataFrame(atlas).shape
# -> (3, 3)
duckdb.sql("select name, n_intervals from atlas order by n_intervals desc").fetchall()
# -> [('t0', 7), ('t1', 7), ('t2', 7)]
ax = sns.barplot(atlas.to_pandas(), x="name", y="n_intervals")
```

---

## GIGGLE search — `atlas.giggle(query)`
{: .sec-navy }

```python
cre = gb.Loci.make("peaks.bed")                # seven peaks
res = atlas.giggle(cre)                        # DataFrame sorted by giggle_score
res[["name", "n_overlaps", "odds_ratio", "odds_ratio_low", "odds_ratio_high", "p", "giggle_score"]]
# ->   name  n_overlaps  odds_ratio  odds_ratio_low  odds_ratio_high         p  giggle_score
#    0   t2           3   13.600000        2.593766        71.309447  0.013649      7.022297
#    1   t1           2    6.700000        1.277486        35.139328  0.117142      2.555600
#    2   t0           0    1.160714        0.126032        10.689777  1.000000      0.000000
```

Each track gets the table GIGGLE builds:

| Cell | Genome null | Meaning |
|---|---|---|
| `n11` | `n_overlaps` | (query interval, track interval) pairs that overlap |
| `n12` | `n_query − n11` | the rest of the query |
| `n21` | `n_track − n11` | the rest of the track |
| `n22` | `genome_size / (mean track length + mean query length) − n11 − n12 − n21` | the genome, as GIGGLE estimates the number of intervals it could hold |

Each cell is clipped at 0. `odds_ratio` is GIGGLE's own
`((n11 + 1) / max(1, n12)) / ((n21 + 1) / (n22 + 1))`, and
`odds_ratio_low` / `odds_ratio_high` are its 95% interval on the same cells.
`p` is Fisher's exact test of the table: two-sided by default, the sum of the
probabilities of every table no more probable than the observed one (the rule
of R `fisher.test`, and of GIGGLE up to its floor, described below). `alternative="greater"` asks only for
enrichment and `"less"` only for depletion. The score is
`giggle_score = log2(odds_ratio) · (−log10 p)`, negative for depletion. Its
`−log10 p` is computed in log space, so a very large query still gets a
finite, growing score where `p` itself reads `0.0`.

`n_overlaps` counts pairs: a peak that overlaps two intervals of a track
counts twice. The columns are:

| Column | Meaning |
|---|---|
| `name` | track |
| `n_query`, `n_track` | intervals of the query and of the track on atlas chromosomes |
| `n_overlaps` | `n11` |
| `odds_ratio`, `odds_ratio_low`, `odds_ratio_high` | GIGGLE's odds ratio and its 95% interval |
| `p` | Fisher's exact p for `alternative` |
| `giggle_score` | the sort key |

<figure class="gb-fig"><div class="gb-fig-body">
{% include diagrams/atlas-giggle-table.svg %}
</div><figcaption>
<strong>GIGGLE's table for every track at once.</strong> <code>n11</code> is the number of overlapping (query interval, track interval) pairs; <code>n12</code> and <code>n21</code> are the rest of the query and of the track; <code>n22</code> is the rest of the genome, estimated as <code>genome_size / (mean track length + mean query length)</code> intervals. <code>stats.fisher</code> gives <code>p</code>, GIGGLE's formula gives <code>odds_ratio</code> and its 95% interval, and <code>giggle_score = log2(odds_ratio) · (−log10 p)</code> sorts the rows: the three rows are the example above. With <code>ref=</code>, <code>n21</code> counts the (reference interval, track interval) pairs and <code>n22 = n_ref − n21</code>.
</figcaption></figure>

Metadata columns follow when attached.

Compared with GIGGLE's own program on ChIP-Atlas tracks, the same table gives
the same odds ratio to the bit, and p-values and scores equal to
floating-point rounding. The two differ where `giggle` keeps the BED
definition or the published score:

- **Touching intervals.** GIGGLE reads the BED end as inclusive, so it counts a
  query interval and a track interval that touch without sharing a base;
  `giggle` counts half-open intervals.
- **GIGGLE's floor.** GIGGLE stops the p-value at about 1e-200, so the scores
  of strongly enriched tracks saturate and their order follows the odds
  ratio; `giggle` keeps growing.
- **Chromosomes outside `chrom_sizes`.** The atlas drops such rows with a
  warning; GIGGLE counts every row.

GIGGLE also gives an empty file the first interval of the file before it, a
defect of its sorted index. The numbers are on the
[Benchmarks]({{ '/benchmarks/' | relative_url }}#real-giggle) page.

Pass a **reference set** to ask "more in the query than in the reference?":
`n21` and `n22` then come from the reference instead of the genome, and the
columns `n_ref` and `n_ref_overlaps` (`n21`) are added.

```python
up = cre[:4]                                   # stand-ins: a subset of the peaks and all of them
res = atlas.giggle(up, ref=cre)
res[["name", "n_query", "n_ref", "n_overlaps", "n_ref_overlaps", "p"]]
# ->   name  n_query  n_ref  n_overlaps  n_ref_overlaps         p
#    0   t1        4      7           2               2  0.575758
#    1   t0        4      7           0               0  1.000000
#    2   t2        4      7           2               3  1.000000
```

The query and the reference are `Loci`; a frame or a path raises `TypeError`
naming `Loci.make` and `Loci.from_frame`. A query whose chromosome names are
in another style than the atlas's raises `ValueError` naming both styles and
`Loci.rename_chroms`:

```python
atlas.giggle(gb.Loci.from_records([("1", 900, 1100)]))
# -> ValueError: chromosome names in another naming style: Ensembl style (1) against UCSC style (chr1);
#    rename them first with Loci.rename_chroms({'1': 'chr1'})
```

The same call is a method on every `Loci`:

```python
res = cre.giggle(atlas)                        # == atlas.giggle(cre)
```

---

## Monte-Carlo test — `atlas.enrich(query, n=...)`
{: .sec-navy }

When you want an empirical null instead of the analytic table:

```python
res = atlas.enrich(cre, n=100)                 # genome shuffle, chromosome kept, seed=0
res[["name", "observed", "expected", "log2fc", "z", "p"]]
# ->   name  observed  expected    log2fc         z         p
#    0   t2       3.0      0.55  1.367732  3.356390  0.019802
#    1   t1       2.0      0.65  0.862496  1.752457  0.128713
#    2   t0       0.0      0.59 -0.669027 -0.783141  1.000000
```

One row per track. `observed` and `expected` are region counts: the query's
(or a null draw's) intervals that overlap the track, each interval counted
once. Then `obs_std` / `null_std`, `log2fc = log2((observed + 1) / (expected + 1))`,
`z`, the mean over the standard deviation of `observed − null` per iteration
(the sort key), the empirical one-sided `p = (1 + #iterations with observed ≤ null) / (n + 1)`,
and `n_track`.

`seed=0` is the default, so a run repeats exactly; `seed=None` draws from OS
entropy. The null is one of three:

| argument | null model |
|---|---|
| `pool=None` (default) | each interval keeps its length and gets a uniform start; `keep_chrom=True` keeps its chromosome, `False` draws a chromosome in proportion to its length |
| `pool=<Loci>` | draw the null from a universe (LOLA / regioneR style), which controls for the universe's own bias; each group draws its own size from the pool |
| `sample=<int>` | per iteration, subsample every query group to `sample` regions; with a pool, one pool draw of `sample` regions is shared by all groups |

`replace=True` draws with replacement; without it, a group or pool smaller
than `sample` raises `ValueError` with the sizes. `progress=True` draws a
progress bar over the iterations.

### One query or a dict of groups

`query` is a `Loci` or a `{group: Loci}` dict. With a dict the result is long,
with a leading `group` column:

```python
groups = {"up": cre[:4], "down": cre[4:]}
res = atlas.enrich(groups, n=100)
res[res.group == "up"][["group", "name", "observed", "expected", "z"]]
# ->   group name  observed  expected         z
#    0    up   t2       2.0      0.33  2.932337
#    1    up   t1       2.0      0.48  2.307433
#    2    up   t0       0.0      0.44 -0.686742
res = atlas.enrich(groups, pool=gb.Loci.make("t2.bed"), n=100, sample=3)
```

### Weighted queries: `weights`

`weights` gives one non-negative weight per query row (a `{group: array}`
dict for a dict query). Every iteration then draws the observed regions with
probabilities `w / w.sum()`, with replacement: a weighted bootstrap of the
query, against a null that shuffles the regions drawn. Here the peaks are
weighted by their score:

```python
scored = gb.Loci.make("peaks.bed", keep=True)  # keeps the name and score columns
atlas.enrich(scored, n=100, weights=scored.cols["score"])[["name", "observed", "expected", "z"]]
# ->   name  observed  expected         z
#    0   t2      2.50      0.41  1.603481
#    1   t1      1.05      0.42  0.635447
#    2   t0      0.00      0.51 -0.710633
```

The weights of
[`stats.matched_background`]({{ '/api/atlas/' | relative_url }}#statsmatched_background)
turn a set of candidate regions into a background that matches a target set
on covariates such as GC content, length or accessibility; pass the drawn
background as a group and its weights as that group's `weights`.

### Contrasts

`contrast=[("A", "B")]` tests group A against group B directly. In every
iteration both groups are drawn from the same random stream, each against its
own null of its own size; the paired value per track is the log2 of A's
`(observed + 1) / (null + 1)` over B's. The result has the columns
`group_a`, `group_b`, `name`, `log2_ratio` (mean over the iterations),
`log2_ratio_low` and `log2_ratio_high` (its percentile interval at `ci`,
0.95 by default), `n_track` and the metadata:

```python
atlas.enrich(groups, n=100, contrast=[("up", "down")])[["name", "log2_ratio", "log2_ratio_low", "log2_ratio_high"]]
# ->   name  log2_ratio  log2_ratio_low  log2_ratio_high
#    0   t1    1.309865        0.000000         2.584963
#    1   t2    0.491564       -1.000000         1.584963
#    2   t0   -0.263399       -1.584963         1.000000
```

Fluent form: `cre.enrich(atlas, n=100)`.

---

## Attaching metadata — `attach_meta`
{: .sec-navy }

Track names alone are rarely enough: you want antigen and cell-type labels
alongside the scores. Attach a table keyed on the track name:

```python
atlas.attach_meta(
    "chipatlas_meta.tsv",
    id_col="srx",                          # the column that joins against track_names (default: the first)
    columns=["srx", "antigen", "cell"],    # headers for a file without a header row
    sep="\t",
)
atlas.attach_meta(meta_df, id_col="id")    # or an in-memory DataFrame
```

Tracks with no metadata row get missing values and one warning that counts
them; metadata rows for unknown tracks are dropped; a table that matches no
track raises `ValueError`. The columns join the track table and every
`giggle` / `enrich` result:

```python
import pandas as pd
meta = pd.DataFrame({"id": ["t0", "t1", "t2"], "antigen": ["AR", "FOXA1", "FOXA1"],
                     "cell_line": ["LNCAP", "LNCAP", "VCaP"]})
atlas.attach_meta(meta, id_col="id")
atlas.columns
# -> ['name', 'n_intervals', 'mean_len', 'antigen', 'cell_line']
atlas.meta
# ->    antigen cell_line
#    id
#    t0      AR     LNCAP
#    t1   FOXA1     LNCAP
#    t2   FOXA1      VCaP
```

{: .warning }
> Two arguments decide whether the metadata lines up. **`name_pattern`** (or
> `names`) must turn `SRX23002840.05.bed.gz` into the id used in the table
> (`SRX23002840`); otherwise no track matches and `attach_meta` raises. And a
> table **without a header** needs `columns=` (`meta_columns=` on
> `Atlas.make`), or its first row is taken as the header.

`Atlas.make(..., meta=, meta_id_col=, meta_columns=, meta_sep=)` does the same
at build time, and `save` / `load` carry the metadata along.

---

## Summarising by metadata — `summarise`
{: .sec-navy }

With thousands of tracks, the question is often which antigens or cell types
dominate the top of the list. `summarise(res, by, top_k=50)` takes a `giggle`
or `enrich` result and a metadata column, and tests per group whether its
tracks are over-represented among the first `top_k` rows (hypergeometric,
with Benjamini–Hochberg `p_adj` over the groups):

```python
res = atlas.giggle(cre)
atlas.summarise(res, "antigen", top_k=2)
# ->   antigen  n_group  n_top  expected         p     p_adj
#    0   FOXA1        2      2  1.333333  0.333333  0.666667
#    1      AR        1      0  0.666667  1.000000  1.000000
```

A result with groups or contrast pairs is summarised within each group or
pair. `summarise` is not `summary`, which is the alias of `describe`.

---

## Cutting an atlas — `subset`
{: .sec-navy }

`subset(names)` returns a new atlas of some tracks, cut from the index
without reading a file, for example the tracks of one cell type. A track's
`giggle` row is the same on the subset as on the whole atlas, because it
depends only on the query, the track and the genome size:

```python
lncap = atlas.subset(atlas.meta.index[atlas.meta["cell_line"] == "LNCAP"])
lncap
# -> Atlas(tracks=2, intervals=14, genome_size=28,000)
lncap.giggle(cre)[["name", "giggle_score"]]
# ->   name  giggle_score
#    0   t1        2.5556
#    1   t0        0.0000
```

---

## See also
{: .sec-navy }

- [API → Atlas]({{ '/api/atlas/' | relative_url }}) for full signatures and the `stats` module.
- [Design → Atlas]({{ '/design/atlas/' | relative_url }}) for the interval index.
- [Enrichment walkthrough]({{ '/walkthrough/enrichment/' | relative_url }}) for a worked ChIP-Atlas example.

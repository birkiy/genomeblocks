---
title: enrich
parent: API Reference
layout: default
nav_order: 12
---

# `genomeblocks.enrich`
{: .no_toc }

Which of thousands of interval sets (public ChIP-seq peak files, for example) overlap your
regions more than expected: the question GIGGLE answers. A [`Collection`](#collection) packs
all the sets into one table, and [`enrich`](#enrich) overlaps a query with every set in one
pass and scores each set with GIGGLE's contingency table, odds ratio, Fisher p and combo score.
{: .fs-5 .fw-300 }

```python
import genomeblocks as gb
from genomeblocks.enrich import Collection, enrich
```

The examples use three peak files in `peaks/` (`SRX1.20.bed`, `SRX2.20.bed`, `SRX3.20.bed`, ten
peaks on chr1 and chr2), a metadata table `experiments.tsv` with a header
(`name`, `factor`, `cell_type`), and five query sites in `sites.bed`.

## Table of contents
{: .no_toc .text-delta }

1. TOC
{:toc}

---

## `Collection`
{: .sec-navy }

Many interval sets packed as one table. Every interval of every set sits on the genome axis
with the number of the set it belongs to, and `meta` holds one row per set. A set keeps every
row of its file, repeats included (GIGGLE counts them too). The intervals are stored as the
layers of the library's interval kernel, so a query asks all sets at once and a saved
collection is queried straight from disk, with nothing to build.

### `Collection.read(source, meta=None, pattern=None, *, workers=None)`

| Argument | Default | Meaning |
|---|---|---|
| `source` | | A directory (its `.bed`, `.narrowPeak`, `.broadPeak`, `.bedGraph` files, `.gz` too, sorted by name), a glob, a list of paths, or a dict `{name: Loci}` |
| `meta` | `None` | Metadata per set: a pandas or polars frame, a tab-separated file with a header, or a dict `{name: {column: value}}`. Matched to the sets by name: the `name` column, else the index (a file's first column). Sets it does not name get missing values |
| `pattern` | `None` | Regular expression that finds the set name in the file name (its first group, else the whole match). Without it the name is the file name minus `.gz` and the BED suffix |
| `workers` | `None` | Threads that read the files (default: the cpus this process may use, at most 8) |

Only the first three columns of a file are read. Repeated set names raise, and so do metadata
columns named `file`, `n_set` or `bases`, which the collection fills itself.

```python
public = Collection.read("peaks/", meta="experiments.tsv", pattern=r"^[^.]+")
public
# Collection(3 sets, 10 intervals, 2 chromosomes)
public.meta
#    name               file  n_set  bases factor cell_type
# 0  SRX1  peaks/SRX1.20.bed      4   1000     AR     LNCaP
# 1  SRX2  peaks/SRX2.20.bed      4    300  FOXA1     LNCaP
# 2  SRX3  peaks/SRX3.20.bed      2    900    JUN      PC-3
```

### `save(path)` and `Collection.load(path, *, mmap=True)`

`save` writes a folder: the interval arrays as `.npy` files, the metadata as `meta.parquet`
and the chromosome names and layer sizes in `collection.json`. A folder that holds anything
else is refused; a saved collection is overwritten. `load` memory-maps the arrays read-only, so
it reads only the metadata, and a query then reads the pages its lookups touch: on the 33,368-set
ChIP-Atlas collection (118 million peaks, 2.4 GB) loading takes under a second and the first
query on a node that has not read the files yet about 11 s, the next ones about half a second.
`mmap=False` reads the arrays in one sequential pass instead (8 s for the same collection),
after which every query runs at the warm speed.

```python
public.save("public.collection")
public = Collection.load("public.collection")
public.names, public.n_intervals
# (['SRX1', 'SRX2', 'SRX3'], 10)
```

### The table

| Member | Meaning |
|---|---|
| `len(C)` | Number of sets |
| `C.names` | Set names, in set order |
| `C.meta` | One row per set (a copy): `name`, `file`, `n_set` (intervals), `bases` (summed lengths) and the metadata columns |
| `C.chroms` | Chromosome names in natural order |
| `C.n_intervals` | Intervals over all sets |
| `C.sets`, `C.codes`, `C.starts`, `C.ends` | Set number, chromosome code (into `chroms`), start and end of every interval, in the collection's storage order |
| `C["SRX2"]`, `C[1]` | One set as a [`Loci`]({{ '/api/loci/' | relative_url }}), in genome order, each interval once |
| `C[mask]`, `C[["SRX1", "SRX3"]]` | A smaller collection: a boolean mask over the sets, or a list of names or numbers |

```python
public["SRX2"].to_pandas()
#   chrom  start   end strand
# 0  chr1    150   250      .
# 1  chr1   1100  1150      .
# 2  chr2    800   850      .
# 3  chr2   2000  2100      .
public[public.meta["cell_type"].eq("LNCaP").to_numpy()]
# Collection(2 sets, 8 intervals, 2 chromosomes)
```

---

## `enrich`
{: .sec-navy }

```python
enrich(query, collection, *, genome_size=None, count="rows")
```

| Argument | Default | Meaning |
|---|---|---|
| `query` | | A `Loci`, or a path `Loci.read` takes |
| `collection` | | A `Collection` |
| `genome_size` | `None` | Size of the genome, the background; `None` is GIGGLE's default, 3,095,677,412 |
| `count` | `"rows"` | `"rows"`: query rows that overlap at least one interval of the set, intervals half-open as everywhere in genomeblocks. `"giggle"`: what GIGGLE counts, every overlapping (query row, interval) pair, both ends of an interval inside it (a query row that touches a peak counts, and so does each repeat of a peak) |

Returns a pandas DataFrame with one row per set, best score first: `name`, `overlaps`, `n_set`,
`fraction` (overlaps / query rows), `odds_ratio`, `p`, `score`, then `file`, `bases` and the
metadata columns. Query rows on chromosomes the collection lacks count among the query rows and
overlap nothing; chromosome names in another naming style (`1` against `chr1`) raise.

The statistics are GIGGLE's (`giggle search -s`, version 0.6.3). With `o` the overlaps, `n_q`
and `n_s` the rows of the query and of the set, `m_q` and `m_s` their mean lengths and `G` the
genome size:

| Cell | Value |
|---|---|
| `n11` | `o` |
| `n12` | `max(n_q - o, 0)` |
| `n21` | `max(n_s - o, 0)` |
| `n22` | `max(floor(max(n11 + n12 + n21, G / (m_q + m_s))) - (n11 + n12 + n21), 0)`: the genome cut into pieces of the two mean lengths, less the pieces either set takes |

- `odds_ratio = ((n11 + 1) / max(n12, 1)) / ((n21 + 1) / (n22 + 1))`
- `p`: two-tailed Fisher exact test of the table, as klib's `kt_fisher_exact` computes it: the
  summed probability of the tables with the same margins that are at most as likely as the
  observed one (relative tolerance 1e-8), with the observed probability floored at 1e-200, so
  the strongest sets all end near 1e-200
- `score = log2(odds_ratio) * -log10(p)` (0 when `odds_ratio < 1e-4`)

```python
sites = gb.Loci.read("sites.bed")
enrich(sites, public)
#    name  overlaps  n_set  fraction    odds_ratio             p       score               file  bases factor cell_type
# 0  SRX2         3      4       0.6  1.691626e+07  4.957896e-20  463.542736  peaks/SRX2.20.bed    300  FOXA1     LNCaP
# 1  SRX1         3      4       0.6  8.647138e+06  3.711875e-19  424.706443  peaks/SRX1.20.bed   1000     AR     LNCaP
# 2  SRX3         0      2       0.0  3.698535e+05  1.000000e+00    0.000000  peaks/SRX3.20.bed    900    JUN      PC-3
```

The fifth site, `chr1:4800-5000`, ends where a peak of `SRX1` starts: it overlaps nothing in
half-open terms, and GIGGLE counts it.

```python
enrich(sites, public, count="giggle")[["name", "overlaps", "odds_ratio", "p", "score"]]
#    name  overlaps    odds_ratio             p       score
# 0  SRX1         4  4.323570e+07  2.146303e-26  651.095128
# 1  SRX2         3  1.691626e+07  4.957896e-20  463.542736
# 2  SRX3         0  3.698535e+05  1.000000e+00    0.000000
```

With `count="giggle"` the table matches `giggle search -s` on the same files: on 30 ChIP-Atlas
peak sets and three queries of 9,543 to 11,425 sites, the overlaps were the same for every set,
the odds ratios agreed to 2e-16, p to 2e-9 and the score to 1e-9 (relative). The two counts
differ where a query row meets several peaks of a set, a repeated peak, or a peak it only touches.

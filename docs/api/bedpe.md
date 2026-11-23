---
title: bedpe
parent: API Reference
layout: default
nav_order: 7
---

# `genomeblocks.bedpe`
{: .no_toc }

BEDPE as a table: [`Pairs`](#pairs) holds the distinct anchor intervals of
its loops once, in one [`Loci`]({{ '/api/loci/' | relative_url }})
(`P.anchors`), and per loop the rows of its two anchors (`P.a`, `P.b`) plus
the loop columns. [`Contacts`](#contacts) is a handle on one `.cool` /
`.mcool` contact matrix. The module also counts contacts from pairs files
(`count_pairs`, `count_pairs_2d`), which stream HiC-Pro allValidPairs, 4DN
`.pairs` or Juicer files once. See the
[BEDPE guide]({{ '/guide/bedpe/' | relative_url }}) for the workflow and
[Design: bedpe]({{ '/design/bedpe/' | relative_url }}) for the counting pass.
{: .fs-5 .fw-300 }

```python
import genomeblocks as gb
from genomeblocks import Pairs
from genomeblocks.bedpe import (read_pairs_chunks, PAIRS_FORMAT_COLUMNS,
                                count_pairs, count_pairs_2d, pair_2d_block, pair_2d_to_frame)
```

The examples use a four-loop BEDPE (`loops.bedpe`: three cis loops, one
chr1–chr2 trans loop, with `name`, `score` and strand columns), the seven
CREs of `peaks.bed`, a small cooler at 1 kb (`hic.cool`, and `hic.mcool` with
1 and 2 kb) and a 400-pair HiC-Pro allValidPairs file on chr1 / chr2.

## Table of contents
{: .no_toc .text-delta }

1. TOC
{:toc}

---

## `Pairs`
{: .sec-navy }

```python
Pairs(anchors: Loci, a, b, cols=None, *, filename=None)
```

A `Pairs` holds each anchor interval once. `anchors` is a `Loci` of the
distinct anchor intervals; `a` and `b` are int arrays with one value per loop:
the row in `anchors` of the loop's first and second anchor. `cols` is
`{name: array}` with one value per loop. The constructor raises `ValueError`
when `a` and `b` differ in length or when a loop `(a[i], b[i])` occurs twice,
and `IndexError` for a row outside `anchors`. Loops are ordered pairs: a loop
from `x` to `y` and a loop from `y` to `x` are two loops, and the two anchors
of a loop are never swapped. Per-loop coordinates come in through
[`Pairs.make`](#construction) (a BEDPE file) or `Pairs.from_frame` (a frame),
which build `anchors` for you.

| Attribute | Type | Meaning |
|---|---|---|
| `P.anchors` | `Loci` | The distinct anchor intervals `(chrom, start, end, strand)`, in genome order. An anchor shared by several loops is one row. Two anchors with the same coordinates and different strands are two rows. |
| `P.a`, `P.b` | read-only `int64` arrays | Row in `P.anchors` of each loop's first / second anchor. |
| `P.cols` | `Props` of read-only arrays | Loop columns: `name`, `score`, `col11`, ... Add or replace a column with `P.cols[name] = arr`; writing into an array raises. |
| `P.filename`, `P.meta` | `str` or `None`, `dict` | The source path from `make`; read notes (`meta["truncated"]`). |

`anchors`, `a` and `b` cannot be reassigned and the arrays are read-only, so
no loop can be pointed at another anchor after construction. Like every table
a `Pairs` has `len`, `shape`, `columns`, `head()`, `tail()`, `describe()`,
`P['score']`, `to_pandas()` / `to_polars()` / `to_arrow()` and the Arrow /
dataframe-interchange / narwhals protocols; they all describe one BEDPE row
per loop.

```python
P = Pairs.make("loops.bedpe")
P
# -> Pairs(n=4, anchors=7, cis=3, trans=1, cols=[name, score])
P.anchors
# -> Loci(n=7, chroms=2, sorted)
P.anchors.to_records()
# -> [('chr1', 900, 1100, '+'), ('chr1', 900, 1100, '-'), ('chr1', 1900, 2100, '+'), ('chr1', 4900, 5100, '-'), ('chr1', 10900, 11100, '+'), ('chr2', 500, 600, '+'), ('chr2', 5000, 5100, '+')]
P.a, P.b
# -> (array([0, 2, 1, 5]), array([3, 4, 5, 6]))
P.cols
# -> {'name': array(['l1', 'l2', 'l3', 'l4'], dtype=object), 'score': array([5., 3., 1., 2.])}
P.columns, P.shape
# -> (['chrom1', 'start1', 'end1', 'chrom2', 'start2', 'end2', 'name', 'score', 'strand1', 'strand2'], (4, 10))
```

Anchor `chr2:500-600(+)` (row 5) is the second anchor of loop 2 and the first
anchor of loop 3; it is stored once.

### Construction

| Method | Signature | One line |
|---|---|---|
| `Pairs.make` | `make(filename, *, genome=None, min_score=None, max_distance=None, on_duplicate="raise")` | Read a BEDPE (`.gz` too): the six anchor columns, then `name`, `score`, `strand1`, `strand2` when present; further columns are kept as `col11`, `col12`, ... (strings). |
| `Pairs.from_frame` | `from_frame(df, *, genome=None, on_duplicate="raise")` | From a pandas / polars / pyarrow frame with BEDPE columns (`chrom1 ... end2` by name, case-insensitive, else the first six); `strand1` / `strand2` are read by name and every other column is kept, in frame order. |
| `Pairs.load` | `load(path, *, genome=None, on_duplicate="raise")` | Read back a Parquet file written by `save`. |

`make`, `from_frame` and `load` build `anchors` from the loops they keep, so
`anchors` holds exactly the intervals those loops use. `genome` is a
[`Genome`]({{ '/api/loci/' | relative_url }}) to share with other tables; by
default each call makes a new one.

`Pairs.make` skips leading blank lines, `track` and `browser` lines, `#`
comments and a column-name header line; an empty file gives an empty `Pairs`.
It reads FitHiChIP's IGV BEDPE as it is: a non-integer coordinate (FitHiChIP
writes `.5` on a chromosome's odd last bin) is truncated to an integer, one
`UserWarning` gives the number of rows truncated, and `P.meta["truncated"]`
keeps it. `min_score` and `max_distance` drop loops while reading (see
[`filter`](#selections)). A file with fewer than six columns, or a
coordinate that is not a number, raises `ValueError` naming the file and the
BEDPE column.

`on_duplicate` decides what happens to a loop (both anchors, strands
included) that repeats an earlier row: `"raise"` (the default) raises
`ValueError` with the number of repeated rows, the first repeat and the fix;
`"first"` keeps the first row of each loop.

```python
Pairs.make("loops.bedpe", min_score=2, max_distance=5000)
# -> Pairs(n=2, anchors=4, cis=2, trans=0, cols=[name, score])
Pairs.from_frame(P.to_pandas()).anchors.equals(P.anchors)
# -> True
import pandas as pd
Pairs.from_frame(pd.DataFrame({"c1": ["chr1"], "s1": [1], "e1": [5], "c2": ["chr1"], "s2": [100], "e2": [105]}))
# -> Pairs(n=1, anchors=2, cis=1, trans=0)
P.save("loops.parquet")
Pairs.load("loops.parquet")
# -> Pairs(n=4, anchors=7, cis=3, trans=1, cols=[name, score])
Pairs.make("x.bedpe")                           # a three-column file
# -> ValueError: x.bedpe: a BEDPE needs at least 6 columns (chrom1 start1 end1 chrom2 start2 end2), found 3 on line 1
Pairs.make("fithichip_IGV.bedpe", genome=gb.Genome()).meta
# -> UserWarning: fithichip_IGV.bedpe: 1 BEDPE row(s) have non-integer coordinates; truncated to integers
#    {'truncated': 1}
dup = pd.concat([P.to_pandas(), P.to_pandas().head(1)])
Pairs.from_frame(dup)
# -> ValueError: 1 loop(s) repeat an earlier loop; the first is row 4, chr1:900-1100(+) to chr1:4900-5100(-); pass on_duplicate='first' to keep the first row of each loop
Pairs.from_frame(dup, on_duplicate="first")
# -> Pairs(n=4, anchors=7, cis=3, trans=1, cols=[name, score])
```

### Rows, columns and derived arrays

| Name | Returns | One line |
|---|---|---|
| `len(P)`, `P.shape`, `P.columns` | | Like a DataFrame; one row per loop. |
| `P[i]` | `(LocusView, LocusView)` | The two anchors of loop `i`: read-only rows of `P.anchors`, so `P[i][k].row` is the anchor's row there. A negative `i` counts from the end. |
| `P['score']` | `ndarray` | A loop column (the stored read-only array). |
| `P[mask]`, `P[rows]`, `P[a:b]` | `Pairs` | A selection (`take`). |
| `for a, b in P` | | Iterate the anchor pairs. |
| `take(idx)` | `Pairs` | Loops `idx` (int array, mask or slice). The result shares `P.anchors`; an int array that repeats a row raises `ValueError`, because it would repeat a loop. |
| `head(n=5)`, `tail(n=5)` | `Pairs` | First / last loops. |
| `genome` | `Genome` | `P.anchors.genome`. |
| `mids1`, `mids2` | `int64` arrays | Anchor midpoints `(start + end) // 2`, computed on the anchors and indexed by `a` / `b`. |
| `is_cis` | `bool` array | Both anchors on one chromosome. |
| `distance` | `float` array | `abs(mid2 - mid1)` for cis loops, `inf` for trans. |
| `bin_size()` | `int` or `None` | The bin size of the matrix the loops were called on: the most common anchor width, or, for 2-bp FitHiChIP IGV anchors, the most common gap between anchor centres. `None` without anchors; a `UserWarning` when under half of the anchors share the value. |
| `describe()`, `summary()` | `DataFrame` | Loops, anchors, cis / trans, chromosomes, cis-distance quartiles, score range. |

```python
P[0]
# -> (Locus[0](chr1:900-1100(+)), Locus[3](chr1:4900-5100(-)))
P[0][1].row
# -> 3
P["score"], len(P[[0, 2]])
# -> (array([5., 3., 1., 2.]), 2)
for a, b in P.head(2):
    print(a.uid, b.uid)
# -> chr1:900-1100(+) chr1:4900-5100(-)
#    chr1:1900-2100(+) chr1:10900-11100(+)
P.genome, P.is_cis, P.distance
# -> (Genome(2 chroms: chr1, chr2), array([ True,  True, False,  True]), array([4000., 9000.,   inf, 4500.]))
P.mids1, P.mids2
# -> (array([1000, 2000, 1000,  550]), array([ 5000, 11000,   550,  5050]))
P.bin_size()
# -> 200
P.describe()
# ->                       value
#    pairs                     4
#    anchors                   7
#    cis                       3
#    trans                     1
#    chromosomes               2
#    cis distance min       4000
#    cis distance 25%     4250.0
#    cis distance median  4500.0
#    cis distance 75%     6750.0
#    cis distance max       9000
#    score min               1.0
#    score median            2.5
#    score max               5.0
P[[0, 0]]
# -> ValueError: row 0 is selected more than once: a Pairs holds each loop once; to repeat values, index the arrays (P.distance[rows])
P.a[0] = 1
# -> ValueError: assignment destination is read-only
```

### Selections

| Method | Signature | One line |
|---|---|---|
| `filter` | `filter(*, min_score=None, max_distance=None) -> Pairs` | Keep loops with `score >= min_score` and `distance <= max_distance` (trans loops are `inf`, so a `max_distance` drops them). Returns `P` itself when nothing is dropped. `min_score` without a `score` column raises `ValueError`. |
| `anchors_overlap` | `anchors_overlap(loci, *, r=0) -> (mask_a, mask_b)` | Whether anchor `a` / anchor `b` of each loop overlaps `loci`, anchors widened by `r` bp on each side first. |
| `overlaps` | `overlaps(region) -> Pairs` | The loops with either anchor in one region (a string or a `Locus`), trans loops included. |

`anchors_overlap` takes a `Loci`; another type raises `TypeError` naming
`Loci.make` and `Loci.from_frame`. It runs the overlap once on the distinct
anchors and indexes the result by `a` and `b`. Combine its masks for
bedtools `pairtobed`: `P[m1 | m2]` keeps the loops with either anchor in
`loci`, `P[m1 & m2]` those with both. Both calls run the naming check: a
`loci` or region whose chromosome names follow another style than the
anchors (`chr1` against `1`) raises `ValueError` naming both styles and
`Loci.rename_chroms`. Selections share `P.anchors`, so their result can hold
anchors that no remaining loop uses.

```python
P.filter(min_score=3), P.filter(max_distance=5000)
# -> (Pairs(n=2, anchors=7, cis=2, trans=0, cols=[name, score]), Pairs(n=2, anchors=7, cis=2, trans=0, cols=[name, score]))
P.filter(min_score=3).anchors is P.anchors
# -> True
prom = gb.Loci.from_records([("chr1", 800, 1200)])
P.anchors_overlap(prom)
# -> (array([ True, False,  True, False]), array([False, False, False, False]))
P.anchors_overlap(gb.Loci.from_records([("chr1", 1200, 1300)]), r=200)
# -> (array([ True, False,  True, False]), array([False, False, False, False]))
cre = gb.Loci.make("peaks.bed")
m1, m2 = P.anchors_overlap(cre)
P[m1 & m2], P[m1 | m2]
# -> (Pairs(n=4, anchors=7, cis=3, trans=1, cols=[name, score]), Pairs(n=4, anchors=7, cis=3, trans=1, cols=[name, score]))
P.overlaps("chr2:0-1,000")
# -> Pairs(n=2, anchors=7, cis=1, trans=1, cols=[name, score])
P.overlaps(gb.Locus("chr1", 4000, 6000))
# -> Pairs(n=1, anchors=7, cis=1, trans=0, cols=[name, score])
P.anchors_overlap(P.to_pandas())
# -> TypeError: anchors_overlap takes a Loci, not DataFrame; build one with Loci.make(path) or Loci.from_frame(df)
P.overlaps(("chr1", 0, 1000))
# -> TypeError: overlaps takes one region, a string 'chr1:1,000-2,000' or a Locus, not tuple; for a Loci use anchors_overlap
```

### Export and persistence

| Method | Returns | One line |
|---|---|---|
| `to_pandas()` | `DataFrame` | `chrom1 start1 end1 chrom2 start2 end2 [name score] strand1 strand2 ...`, one row per loop, its anchors taken from `P.anchors` by row; chromosomes and strands as plain strings, starts and ends `int64`. |
| `to_polars()`, `to_arrow()` | | Through pandas. |
| `to_numpy()` | structured array | The same columns. |
| `to_bedpe(path)` | `path` | Tab-separated BEDPE, no header; `name` / `score` filled with `.` / 0 when absent, so the strands land in columns 9–10. |
| `save(path)`, `Pairs.load(path)` | | Parquet round trip. `load` rebuilds `anchors` from the loops, so anchors no loop uses are not written. |

```python
P.to_pandas()
# ->   chrom1  start1  end1 chrom2  start2   end2 name  score strand1 strand2
#    0   chr1     900  1100   chr1    4900   5100   l1    5.0       +       -
#    1   chr1    1900  2100   chr1   10900  11100   l2    3.0       +       +
#    2   chr1     900  1100   chr2     500    600   l3    1.0       -       +
#    3   chr2     500   600   chr2    5000   5100   l4    2.0       +       +
dict(P.to_polars().schema)
# -> {'chrom1': String, 'start1': Int64, 'end1': Int64, 'chrom2': String, 'start2': Int64, 'end2': Int64, 'name': String, 'score': Float64, 'strand1': String, 'strand2': String}
P.to_numpy()[:1]
# -> rec.array([('chr1', 900, 1100, 'chr1', 4900, 5100, 'l1', 5., '+', '-')],
#              dtype=[('chrom1', 'O'), ('start1', '<i8'), ('end1', '<i8'), ('chrom2', 'O'), ('start2', '<i8'), ('end2', '<i8'), ('name', 'O'), ('score', '<f8'), ('strand1', 'O'), ('strand2', 'O')])
P.to_bedpe("out.bedpe")
# -> 'out.bedpe'
open("out.bedpe").readline()
# -> 'chr1\t900\t1100\tchr1\t4900\t5100\tl1\t5.0\t+\t-\n'
import polars as pl
pl.DataFrame(P).shape                           # the Arrow protocol
# -> (4, 10)
```

{: .note }
`Architecture.make(cre, P, r=100)` takes a `Pairs` or a BEDPE / Parquet
path, matches each distinct anchor to the CREs within `r` bp of its midpoint
once, and links the CREs of the two anchors of every loop; see
[`Architecture`]({{ '/api/architecture/' | relative_url }}). The loop
callers return their loops as a `Pairs`; see
[Loop calling]({{ '/api/loops/' | relative_url }}).

---

## `Contacts`
{: .sec-navy }

```python
gb.Contacts.open(path, *, resolution=None) -> Contacts
```

A handle on one fixed-bin cooler at one resolution. `Architecture.add_mcool`
and the loop callers take a `Contacts` or a path, which they open with
`Contacts.open`. `Contacts` adds only what genomeblocks needs on top of
cooler; everything else (pixel and bin tables, `info`, sparse selectors) is
reached through `C.cooler`. No file stays open between calls, so there is
nothing to close.

`path` is a `.cool`, an `.mcool`, a cooler URI (`file.mcool::resolutions/5000`)
or an opened `cooler.Cooler`. An `.mcool` that holds several resolutions needs
`resolution=`; a `.cool` takes `None` or its own bin size. A resolution the
file does not hold, a file cooler cannot read, and a cooler with bins of
different sizes raise `ValueError`.

| Attribute | Type | Meaning |
|---|---|---|
| `path` | `str` | The file, without the `::` group. |
| `resolution` | `int` | Bin size of this handle (bp). |
| `resolutions` | `list[int]` | Every resolution in the file, ascending. |
| `chrom_sizes` | `dict[str, int]` | Chromosome lengths in the file's order. |
| `balanced` | `bool` | The bin table has a `weight` column. |
| `cooler` | `cooler.Cooler` | The underlying cooler at `resolution`. |

| Method | Returns | One line |
|---|---|---|
| `with_resolution(res)` | `Contacts` | The same file at another of its resolutions. |
| `matrix(region, region2=None, *, balance=False, obs_exp=False)` | `ndarray` | Dense matrix of the bins overlapping `region` (rows) and `region2` (columns; `None` gives the symmetric square). `obs_exp=True` divides each pixel by `expected` at its diagonal; it needs one chromosome. Meant for windows, not whole chromosomes. |
| `expected(chrom, *, balance=False)` | read-only `ndarray` | Mean contact per diagonal over pairs of valid bins, no smoothing; cached per chromosome and `balance`. |
| `lookup(a, b, pairs=None, *, balance=False)` | `ndarray` | The pixel of each pair of rows: `a` row `ia[k]` with `b` row `ib[k]` for `pairs=(ia, ib)`, or row `i` with row `i`. A row falls in the bin holding its centre. |
| `virtual4c(viewpoint, region, *, flank_bins=1, smooth=1.5, balance=False)` | `DataFrame` | Contacts of the viewpoint bins (± `flank_bins`) with each bin of `region`: `start`, `end`, `raw`, `smoothed` (Gaussian of σ = `smooth` bins, viewpoint bins masked), `in_viewpoint`. |
| `decay(*, chroms=None, balance=False, progress=None)` | `DataFrame` | `chrom`, `distance`, `mean`: the expected of every chromosome as a contact-decay table. |

`balance` chooses the values: `False` (the default) reads raw counts, `True`
the cooler's `weight` column, and a string another bin-table column. Every
column multiplies (`count · w_i · w_j`) except `KR`, `VC` and `VC_SQRT`, which
divide (`count / (w_i · w_j)`), as cooler reads them. With a balanced read a
bin is valid when its weight is finite and above 0; pixels on other bins are
NaN, and `expected` leaves them out. A missing column raises `ValueError`.
Every member that meets a `Loci` or a region runs the naming check: another
naming style raises `ValueError` naming both styles and `Loci.rename_chroms`;
`Loci` rows on chromosomes the file lacks give one `UserWarning` with the
count and read NaN.

```python
C = gb.Contacts.open("hic.mcool", resolution=1000)
C
# -> Contacts('hic.mcool', resolution=1000, 2 chroms)
C.resolutions, C.chrom_sizes, C.balanced
# -> ([1000, 2000], {'chr1': 20000, 'chr2': 8000}, True)
C.with_resolution(2000)
# -> Contacts('hic.mcool', resolution=2000, 2 chroms)
gb.Contacts.open("hic.mcool")
# -> ValueError: hic.mcool holds several resolutions: pass resolution= one of 1000, 2000
gb.Contacts.open("hic.cool", resolution=2000)
# -> ValueError: hic.cool: a single-resolution cooler at 1000 bp; resolution=2000 is not in the file (resolutions: 1000)
C.matrix("chr1:0-6,000")
# -> array([[20.,  8.,  5.,  3.,  2.,  2.],
#           [ 8., 20.,  8.,  5.,  3.,  6.],
#           [ 5.,  8., 20.,  8.,  5.,  3.],
#           [ 3.,  5.,  8., 20.,  8.,  5.],
#           [ 2.,  3.,  5.,  8., 20.,  8.],
#           [ 2.,  6.,  3.,  5.,  8., 20.]])
C.matrix("chr1:0-6,000", balance=True)          # weight 0.5 everywhere, NaN on bin 3
# -> array([[5.  , 2.  , 1.25,  nan, 0.5 , 0.5 ],
#           [2.  , 5.  , 2.  ,  nan, 0.75, 1.5 ],
#           [1.25, 2.  , 5.  ,  nan, 1.25, 0.75],
#           [ nan,  nan,  nan,  nan,  nan,  nan],
#           [0.5 , 0.75, 1.25,  nan, 5.  , 2.  ],
#           [0.5 , 1.5 , 0.75,  nan, 2.  , 5.  ]])
C.matrix("chr1:0-6,000", obs_exp=True).round(2)
# -> array([[1.  , 1.  , 1.  , 1.  , 0.89, 1.  ],
#           [1.  , 1.  , 1.  , 1.  , 1.  , 2.67],
#           [1.  , 1.  , 1.  , 1.  , 1.  , 1.  ],
#           [1.  , 1.  , 1.  , 1.  , 1.  , 1.  ],
#           [0.89, 1.  , 1.  , 1.  , 1.  , 1.  ],
#           [1.  , 2.67, 1.  , 1.  , 1.  , 1.  ]])
C.matrix("chr1:0-3,000", "chr2:0-2,000")       # a trans rectangle
# -> array([[0., 0.],
#           [9., 0.],
#           [0., 0.]])
C.expected("chr1")[:5]
# -> array([20.  ,  8.  ,  5.  ,  3.  ,  2.25])
cre = gb.Loci.make("peaks.bed")
C.lookup(cre, cre, pairs=([0, 1, 5], [2, 4, 6]))
# -> array([6., 3., 4.])
C.lookup(cre, cre, pairs=([0, 1, 5], [2, 4, 6]), balance=True)
# -> array([1.5 , 0.75, 1.  ])
C.virtual4c("chr1:1,000-1,001", "chr1:0-8,000", flank_bins=0, smooth=1)
# ->    start   end   raw  smoothed  in_viewpoint
#    0      0  1000   8.0  7.969476         False
#    1   1000  2000  20.0  7.660091          True
#    2   2000  3000   8.0  6.665446         False
#    3   3000  4000   5.0  5.312332         False
#    4   4000  5000   3.0  4.424129         False
#    5   5000  6000   6.0  3.981631         False
#    6   6000  7000   2.0  2.843390         False
#    7   7000  8000   1.0  1.745314         False
C.decay(chroms=["chr2"]).head()
# ->   chrom  distance  mean
#    0  chr2         0  20.0
#    1  chr2      1000   8.0
#    2  chr2      2000   5.0
#    3  chr2      3000   3.0
#    4  chr2      4000   2.0
ensembl = cre.rename_chroms({"chr1": "1", "chr2": "2"})
C.lookup(ensembl, ensembl)
# -> ValueError: chromosome names in another naming style: Ensembl style (1, 2) against UCSC style (chr1, chr2); rename them first with Loci.rename_chroms({'1': 'chr1', '2': 'chr2'})
```

`Architecture.add_mcool(C)` is `C.lookup(A.loci, A.loci, pairs=(A.src, A.tgt))`
followed by its rule for sharing a pixel among edges. For activity-by-contact
between elements and gene starts, pair the rows with
`ia, ib = cre.overlap_pairs(genes.promoters(r))` and read
`C.lookup(cre, genes.tss, pairs=(ia, ib))`; no repeated rows are built.

---

## Pairs files: contacts per window
{: .sec-green }

`count_pairs` and `count_pairs_2d` read a pairs file in polars batches,
locate each end in the windows of a `Loci` by a sorted search, and count. One
pass, memory bounded by the batch size. Windows on one chromosome must not
overlap: overlapping windows raise `ValueError` naming the first two and the
fix (`merge()` first). The window table meets the file's chromosome names
through the naming check: another naming style raises `ValueError` (from the
first batch that brings the names), and one `UserWarning` after the file is
read counts the windows on chromosomes the file never names. Positions are
used as written: an end at `pos` is in window `[start, end)` when
`start <= pos < end`.

### `read_pairs_chunks` and `PAIRS_FORMAT_COLUMNS`

```python
read_pairs_chunks(filename, *, format="auto", columns=None, chunksize=2_000_000) -> Iterator[polars.DataFrame]
```

Streams the file as polars frames of `chrom1, pos1, chrom2, pos2`
(chromosomes as strings, positions `int64`), `chunksize` rows at a time.
`format` is `'auto'` (sniffed from the first data line), `'allvalidpairs'`,
`'pairs'` or `'juicer'`; `columns=(c1, p1, c2, p2)` gives the 0-based columns
of any other layout. Lines that start with `#` are skipped (the 4DN `.pairs`
header); `.gz` is read. An unknown `format`, a file with no data line, a
position that is not an integer and a row with more fields than the first
raise `ValueError`.

| Format | Columns `(chrom1, pos1, chrom2, pos2)` | Layout |
|---|---|---|
| `allvalidpairs` | `(1, 2, 4, 5)` | HiC-Pro: `readID chr1 pos1 strand1 chr2 pos2 strand2 ...` |
| `pairs` | `(1, 2, 3, 4)` | pairtools / 4DN: `readID chrom1 pos1 chrom2 pos2 strand1 strand2 ...` |
| `juicer` | `(2, 3, 6, 7)` | Juicer medium: `readname str1 chr1 pos1 frag1 str2 chr2 pos2 frag2 ...` |

```python
PAIRS_FORMAT_COLUMNS
# -> {'allvalidpairs': (1, 2, 4, 5), 'pairs': (1, 2, 3, 4), 'juicer': (2, 3, 6, 7)}
chunk = next(read_pairs_chunks("contacts.allValidPairs"))
chunk.head(3)
# -> shape: (3, 4)
#    ┌────────┬──────┬────────┬──────┐
#    │ chrom1 ┆ pos1 ┆ chrom2 ┆ pos2 │
#    │ ---    ┆ ---  ┆ ---    ┆ ---  │
#    │ str    ┆ i64  ┆ str    ┆ i64  │
#    ╞════════╪══════╪════════╪══════╡
#    │ chr1   ┆ 4028 ┆ chr1   ┆ 5651 │
#    │ chr2   ┆ 1893 ┆ chr2   ┆ 79   │
#    │ chr2   ┆ 7779 ┆ chr1   ┆ 7294 │
#    └────────┴──────┴────────┴──────┘
next(read_pairs_chunks("contacts.allValidPairs", chunksize=10)).shape
# -> (10, 4)
next(read_pairs_chunks("contacts.allValidPairs", columns=(1, 2, 4, 5))).shape
# -> (400, 4)
next(read_pairs_chunks("contacts.allValidPairs", format="nope"))
# -> ValueError: Unknown pairs format: 'nope'. Known: ['allvalidpairs', 'juicer', 'pairs'], or pass columns=(c1, p1, c2, p2).
```

### `count_pairs`

```python
count_pairs(loci, pairs_file, *, target_chrom=None, format="auto", columns=None,
            chunksize=2_000_000, verbose=True, progress=None) -> DataFrame
```

Contacts landing in each window of `loci`, split by partner chromosome. For
each pair, each end inside a window counts once for that window under the
other end's chromosome (a cis pair with both ends in windows counts once per
end). The result is aligned to the rows of `loci`: `chrom`, `start`, `end`,
`uid`, then one `int64` column per partner chromosome with at least one
contact, sorted by name, or a single `count` column with `target_chrom`.
`verbose` prints one summary line; `progress` (`True`, or a callable
`progress(done, total)`) reports the pairs read so far, with `total=None`.
`loci` is a `Loci`. Also `Loci.count_pairs(pairs_file, **kw)`.

```python
W = gb.Loci.from_records([("chr1", s, s + 1000) for s in range(0, 10_000, 2000)] + [("chr2", 0, 5000)])
count_pairs(W, "contacts.allValidPairs")
# -> [INFO] count_pairs: 400 pairs read from contacts.allValidPairs
#      chrom  start   end                uid  chr1  chr2
#    0  chr1      0  1000     chr1:0-1000(.)    35     9
#    1  chr1   2000  3000  chr1:2000-3000(.)    31    12
#    2  chr1   4000  5000  chr1:4000-5000(.)    17     7
#    3  chr1   6000  7000  chr1:6000-7000(.)    25     9
#    4  chr1   8000  9000  chr1:8000-9000(.)    38    15
#    5  chr2      0  5000     chr2:0-5000(.)    76   161
count_pairs(W, "contacts.allValidPairs", target_chrom="chr2", verbose=False)["count"].tolist()
# -> [9, 12, 7, 9, 15, 161]
W.count_pairs("contacts.allValidPairs", verbose=False).columns.tolist()
# -> ['chrom', 'start', 'end', 'uid', 'chr1', 'chr2']
count_pairs(gb.Loci.from_records([("chr1", 0, 1000), ("chr1", 500, 1500)]), "contacts.allValidPairs")
# -> ValueError: windows of loci overlap: row 0 (chr1:0-1000(.)) and row 1 (chr1:500-1500(.)); each contact end counts for one window, so merge them first (loci.merge())
```

### `count_pairs_2d`

```python
count_pairs_2d(loci_a, pairs_file, *, loci_b=None, format="auto", columns=None,
               chunksize=2_000_000, verbose=True, progress=None) -> scipy.sparse.csr_matrix
```

Window-to-window contact counts, rows of `loci_a` x rows of `loci_b`
(`loci_b=None` uses `loci_a`, which makes the matrix symmetric). Both
orientations of every pair are counted, so a pair with both ends inside one
window adds 2 to its diagonal cell in the symmetric case. `int64` CSR. Both
tables are `Loci` (`TypeError` otherwise); a `loci_b` on another `Genome` is
re-coded onto the `Genome` of `loci_a`. Also
`Loci.count_pairs_2d(pairs_file, **kw)`.

```python
M = count_pairs_2d(W, "contacts.allValidPairs", verbose=False)
type(M).__name__, M.shape, M.dtype
# -> ('csr_matrix', (6, 6), dtype('int64'))
M.toarray()
# -> array([[  2,   6,   0,   4,   5,   5],
#           [  6,   6,   2,   3,   4,   7],
#           [  0,   2,   2,   0,   3,   4],
#           [  4,   3,   0,   0,   2,   6],
#           [  5,   4,   3,   2,   4,   8],
#           [  5,   7,   4,   6,   8, 102]])
count_pairs_2d(W, "contacts.allValidPairs", loci_b=W.head(2), verbose=False).shape
# -> (6, 2)
```

### `pair_2d_block` and `pair_2d_to_frame`

```python
pair_2d_block(mat, loci_a, loci_b, chrom_a, chrom_b) -> (ndarray, Loci, Loci)
pair_2d_to_frame(mat, loci_a, loci_b) -> DataFrame
```

`pair_2d_block` cuts the dense block of one chromosome pair out of a
`count_pairs_2d` matrix and returns it with the windows of `loci_a` on
`chrom_a` and of `loci_b` on `chrom_b`. A chromosome the table's `Genome`
does not hold raises `ValueError`; a known chromosome without windows gives an
empty dimension. `pair_2d_to_frame` lists the stored non-zero cells as a long
table `chrom1 start1 end1 chrom2 start2 end2 count`. Both raise `ValueError`
when the matrix shape is not `(len(loci_a), len(loci_b))`.

```python
blk, ra, cb = pair_2d_block(M, W, W, "chr1", "chr1")
blk, ra, cb
# -> (array([[2, 6, 0, 4, 5],
#           [6, 6, 2, 3, 4],
#           [0, 2, 2, 0, 3],
#           [4, 3, 0, 0, 2],
#           [5, 4, 3, 2, 4]]), Loci(n=5, chroms=1), Loci(n=5, chroms=1))
pair_2d_block(M, W, W, "chr1", "chr2")[0].shape
# -> (5, 1)
pair_2d_block(M, W, W, "chr1", "chr3")
# -> ValueError: 'chr3' is not a chromosome of the Genome of loci_b (chr1, chr2)
pair_2d_to_frame(M, W, W).head()
# ->   chrom1  start1  end1 chrom2  start2  end2  count
#    0   chr1       0  1000   chr1       0  1000      2
#    1   chr1       0  1000   chr1    2000  3000      6
#    2   chr1       0  1000   chr1    6000  7000      4
#    3   chr1       0  1000   chr1    8000  9000      5
#    4   chr1       0  1000   chr2       0  5000      5
```

{: .tip }
For a heatmap of one chromosome, `pair_2d_block(M, W, W, "chr1", "chr1")[0]`
is the array to draw; `pair_2d_to_frame` is the shape BEDPE-like tools and
`Pairs.from_frame` (which keeps the `count` column) expect.

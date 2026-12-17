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
the loop columns. It is the one BEDPE reader of genomeblocks, and the module
holds `Pairs` only. See the [BEDPE guide]({{ '/guide/bedpe/' | relative_url }})
for the workflow and
[Design: bedpe]({{ '/design/bedpe/' | relative_url }}) for the anchor table.
{: .fs-5 .fw-300 }

```python
import genomeblocks as gb
from genomeblocks import Pairs
```

The examples use a four-loop BEDPE (`loops.bedpe`: three cis loops, one
chr1–chr2 trans loop, with `name`, `score` and strand columns) and the seven
CREs of `peaks.bed`.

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
[`Pairs.read`](#construction) (a BEDPE file) or `Pairs.from_frame` (a frame),
which build `anchors` for you.

| Attribute | Type | Meaning |
|---|---|---|
| `P.anchors` | `Loci` | The distinct anchor intervals `(chrom, start, end, strand)`, in genome order. An anchor shared by several loops is one row. Two anchors with the same coordinates and different strands are two rows. |
| `P.a`, `P.b` | read-only `int64` arrays | Row in `P.anchors` of each loop's first / second anchor. |
| `P.cols` | `Props` of read-only arrays | Loop columns: `name`, `score`, `col9`, `col11`, ... (or the names of the file's header). Add or replace a column with `P[name] = arr` (or `P.cols[name] = arr`); writing into an array raises. |
| `P.filename`, `P.meta` | `str` or `None`, `dict` | The source path from `read`; read notes (`meta["truncated"]`). |

`anchors`, `a` and `b` cannot be reassigned and the arrays are read-only, so
no loop can be pointed at another anchor after construction. Like every table
a `Pairs` has `len`, `shape`, `columns`, `head()`, `tail()`, `describe()`,
`P['score']`, `to_pandas()` / `to_polars()` / `to_arrow()` and the Arrow /
dataframe-interchange / narwhals protocols; they all describe one BEDPE row
per loop.

```python
P = Pairs.read("loops.bedpe")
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
| `Pairs.read` | `read(filename, *, assembly=None, min_score=None, max_distance=None, on_duplicate="raise", verbose=True)` | Read a BEDPE (`.gz` too): the six anchor columns, then every other column. Columns 9 and 10 are `strand1` and `strand2` when every value is a strand symbol (`+`, `-`, `.`; `*` and `?` read as `.`), and data columns otherwise. A data column is named by the file's header line when it has one, else `name` (column 7), `score` (column 8) or `col<k>` for column `k`, 1-based (`col9`, `col11`). A data column other than `name` is a float when every value is a number, `.` or empty (`.` and empty read as NaN), and text otherwise. |
| `Pairs.from_frame` | `from_frame(df, *, assembly=None, on_duplicate="raise")` | From a pandas / polars / pyarrow frame with BEDPE columns (`chrom1 ... end2` by name, case-insensitive, else the first six); `strand1` / `strand2` are read by name and every other column is kept, in frame order. |
| `Pairs.load` | `load(path, *, assembly=None, on_duplicate="raise")` | Read back a Parquet file written by `save`. |

`read`, `from_frame` and `load` build `anchors` from the loops they keep, so
`anchors` holds exactly the intervals those loops use. `assembly` is a
[`Assembly`]({{ '/api/loci/' | relative_url }}) to share with other tables; by
default each call makes a new one.

`Pairs.read` skips leading blank lines, `track` and `browser` lines, `#`
comments and a column-name header line; an empty file gives an empty `Pairs`.
It reads FitHiChIP's IGV BEDPE as it is: a non-integer coordinate (FitHiChIP
writes `.5` on a chromosome's odd last bin) is truncated to an integer, one
`UserWarning` gives the number of rows truncated unless `verbose=False`, and
`P.meta["truncated"]` keeps it. `min_score` and `max_distance` drop loops while reading (see
[`filter`](#selections)). A file with fewer than six columns, or a
coordinate that is not a number, raises `ValueError` naming the file and the
BEDPE column.

`on_duplicate` decides what happens to a loop (both anchors, strands
included) that repeats an earlier row. A loop has no direction, so a row
from `v` to `u` repeats an earlier row from `u` to `v`. `"raise"` (the default)
raises `ValueError` with the number of repeated rows, the first repeat and the
fix; `"first"` keeps the first row of each loop.

```python
Pairs.read("loops.bedpe", min_score=2, max_distance=5000)
# -> Pairs(n=2, anchors=4, cis=2, trans=0, cols=[name, score])
Pairs.from_frame(P.to_pandas()).anchors.equals(P.anchors)
# -> True
import pandas as pd
Pairs.from_frame(pd.DataFrame({"c1": ["chr1"], "s1": [1], "e1": [5], "c2": ["chr1"], "s2": [100], "e2": [105]}))
# -> Pairs(n=1, anchors=2, cis=1, trans=0)
P.save("loops.parquet")
Pairs.load("loops.parquet")
# -> Pairs(n=4, anchors=7, cis=3, trans=1, cols=[name, score])
Pairs.read("x.bedpe")                           # a three-column file
# -> ValueError: x.bedpe: a BEDPE needs at least 6 columns (chrom1 start1 end1 chrom2 start2 end2), found 3 on line 1
Pairs.read("fithichip_IGV.bedpe", assembly=gb.Assembly()).meta
# -> UserWarning: fithichip_IGV.bedpe: 1 BEDPE row(s) have non-integer coordinates; truncated to integers
#    {'truncated': 1}
dup = pd.concat([P.to_pandas(), P.to_pandas().head(1)])
Pairs.from_frame(dup)
# -> ValueError: 1 loop(s) repeat an earlier loop; the first is row 4, chr1:900-1100(+) to chr1:4900-5100(-); pass on_duplicate='first' to keep the first row of each loop
Pairs.from_frame(dup, on_duplicate="first")
# -> Pairs(n=4, anchors=7, cis=3, trans=1, cols=[name, score])
with open("nine.bedpe", "w") as f:                       # columns 9 and 10 that are not strands: kept
    f.write("chr1\t900\t1100\tchr1\t4900\t5100\tl1\t5\tCTCF\t0.01\nchr1\t1900\t2100\tchr2\t500\t600\tl2\t3\tYY1\t.\n")
nine = Pairs.read("nine.bedpe")
nine, nine["col9"], nine["col10"]
# -> (Pairs(n=2, anchors=4, cis=1, trans=1, cols=[name, score, col9, col10]), array(['CTCF', 'YY1'], dtype=object), array([0.01,  nan]))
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
| `assembly` | `Assembly` | `P.anchors.assembly`. |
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
P.assembly, P.is_cis, P.distance
# -> (Assembly(2 chroms: chr1, chr2), array([ True,  True, False,  True]), array([4000., 9000.,   inf, 4500.]))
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
| `resize` | `resize(r, *, on_duplicate="raise") -> Pairs` | The same loops with their columns, each anchor replaced by the window of `r` bases on each side of its midpoint (clipped at 0), strand kept: `cre @ P.resize(2500) @ pro` joins the rows within `r` bases of the midpoints of a loop's two ends. Two loops that become one raise `ValueError`, or with `on_duplicate="first"` the first is kept. |

`anchors_overlap` takes a `Loci`; another type raises `TypeError` naming
`Loci.read` and `Loci.from_frame`. It runs the overlap once on the distinct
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
cre = gb.Loci.read("peaks.bed")
m1, m2 = P.anchors_overlap(cre)
P[m1 & m2], P[m1 | m2]
# -> (Pairs(n=4, anchors=7, cis=3, trans=1, cols=[name, score]), Pairs(n=4, anchors=7, cis=3, trans=1, cols=[name, score]))
P.overlaps("chr2:0-1,000")
# -> Pairs(n=2, anchors=7, cis=1, trans=1, cols=[name, score])
P.overlaps(gb.Locus("chr1", 4000, 6000))
# -> Pairs(n=1, anchors=7, cis=1, trans=0, cols=[name, score])
P.anchors_overlap(P.to_pandas())
# -> TypeError: anchors_overlap takes a Loci, not DataFrame; build one with Loci.read(path) or Loci.from_frame(df)
P.overlaps(("chr1", 0, 1000))
# -> TypeError: overlaps takes one region, a string 'chr1:1,000-2,000' or a Locus, not tuple; for a Loci use anchors_overlap
P.resize(500).to_pandas()[["chrom1", "start1", "end1", "start2", "end2", "name"]]
# ->   chrom1  start1  end1  start2   end2 name
#    0   chr1     500  1500    4500   5500   l1
#    1   chr1    1500  2500   10500  11500   l2
#    2   chr1     500  1500      50   1050   l3
#    3   chr2      50  1050    4550   5550   l4
len(cre - P), len(cre - P.resize(5000))                  # elements on no anchor, then none within 5 kb of a midpoint
# -> (1, 0)
```

### Joins, columns and measurements

| Name | Signature | One line |
|---|---|---|
| `P[name] = values` | | Add or replace a loop column, one value per loop; an anchor coordinate (`chrom1` ... `strand2`) raises `KeyError`. |
| `&`, `-` | `P & x`, `P - x` | The loops that meet `x` (`&`), or do not (`-`), with their columns. Another `Pairs` meets loop by loop: a loop meets it when its two anchors overlap the two anchors of one of its loops, first with first and second with second or crosswise. Any other `x` meets either anchor, and takes the kinds [`Loci & x`]({{ '/api/loci/' | relative_url }}#set-operators) takes: a `Loci`, a `Genes` (its promoters), a join, a `gb.Block`, a `Locus` or a region string. |
| `|`, `^`, `+` | `P | Q`, `P ^ Q`, `P + Q` | Between two `Pairs`, with the loop-by-loop meeting of `&`: `P | Q` is the loops of `P`, then those of `Q` that meet none of `P` (`P + (Q - P)`); `P ^ Q` the loops of either that meet none of the other; `P + Q` every loop of both, a loop both hold (the same two anchors, in either order) kept once, as `P`'s. The columns of both are kept, NaN where one side lacks one. |
| `Pairs.link` | `link(table, a, b, *, on) -> Pairs` | The loops a table of keys names: for each row of `table` (a DataFrame, a `gb.Table` or a dict of arrays), a loop from every row of `a` whose column `on[0]` holds the row's `on[0]` to every row of `b` whose column `on[1]` holds its `on[1]`. `a` and `b` are a `Loci`, a `Genes` (at its promoters) or a `gb.Block` (at its positions). Every column of the table, the keys included, becomes a loop column, in table order. A row with no match on either side, and a link that repeats an earlier loop, give no loop; one `UserWarning` counts both. |
| `P.score` | | A number column as an attribute: the loops with that column as the weight of a join through them, `a @ P.score @ b`, whose `array()`, `sum()` and `@ values` read it. A column that is not a number is not an attribute. |
| `top` | `top(n, by) -> Pairs` | The `n` loops with the highest `by` (a number column, `distance` included, or an array of one number per loop), highest first; NaN is never on top. |
| `indicator` | `indicator(column, levels=None) -> (csr_array, ndarray)` | The loops grouped by the values of a column, as [`Loci.indicator`]({{ '/api/loci/' | relative_url }}#joins-columns-and-measurements). |
| `where` | `where(expr=None, **equals) -> Pairs` | The loops for which an expression over the loop columns, `chrom1` ... `end2`, `strand1`, `strand2` and `distance` holds, or a boolean mask; `column=value` keywords test equality, a list or array value means "is in". |
| `measure` | `measure(handle, **options) -> ndarray` | The contacts between the two anchors of each loop: `handle` is a `gb.Contacts` or a `.cool` / `.mcool` / read-pairs path, and the options are `resolution`, `balance` and `share` for a contact matrix, `flank` and `min_distance` for read pairs ([Handles]({{ '/api/handles/' | relative_url }})). Read pairs need anchors that do not overlap. Nothing is kept: `P["cf"] = P.measure(...)` keeps it. |
| `attach` | `attach(table, on) -> Pairs` | A new `Pairs` with the columns of a DataFrame, a `gb.Table` or a dict of arrays matched on the loop column `on`; as `Loci.attach`. |

A `Pairs` joins two tables in `a @ P @ b`; its numeric columns are summed over
the loops that join two rows, and a [join]({{ '/api/chain/' | relative_url }})
reads them by name.

```python
P["cf"] = [10.0, 3.0, 1.0, 6.0]
P.where("cf > 2 and distance < 5000")["name"].tolist(), P.where(name=["l2", "l3"])["cf"]
# -> (['l1', 'l4'], array([3., 1.]))
genes = gb.Genes.read("genes.gtf")
(P & cre.take([1]))["name"].tolist(), (P - genes)["name"].tolist()
# -> (['l2'], ['l4'])
P.attach({"name": ["l1", "l4"], "q": [0.1, 0.4]}, on="name")["q"]
# -> array([0.1, nan, nan, 0.4])
(cre @ P @ cre).sum("cf"), (cre @ P.cf @ cre).sum()
# -> (array([11.,  3., 10.,  0.,  3.,  7.,  6.]), array([11.,  3., 10.,  0.,  3.,  7.,  6.]))
x, y = P.take([0, 1]), P.take([1, 2, 3])
len(x & y), len(x | y), len(x ^ y), len(x + y), P.top(2, "cf")["name"].tolist()
# -> (1, 4, 3, 4, ['l1', 'l4'])
import pandas as pd
peaks = gb.Loci.read("peaks.bed", keep=True)                  # with the name column
eqtl = pd.DataFrame({"name": ["p1", "p3", "p9"], "gene_name": ["GENE_B", "GENE_A", "GENE_A"], "beta": [0.4, -0.2, 0.1]})
L = gb.Pairs.link(eqtl, peaks, genes, on=("name", "gene_name"))
# -> UserWarning: Pairs.link: 1 of 3 rows of the table match no row of a by 'name' or of b by 'gene_name', and 0 link(s) repeat an earlier loop; neither gives a loop
L.to_pandas()[["chrom1", "start1", "end1", "start2", "end2", "name", "gene_name", "beta"]]
# ->   chrom1  start1  end1  start2   end2 name gene_name  beta
#    0   chr1     900  1100    9999  12000   p1    GENE_B   0.4
#    1   chr1    4900  5100       0   2001   p3    GENE_A  -0.2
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
# ->   chrom1  start1  end1 chrom2  start2   end2 name  score strand1 strand2    cf
#    0   chr1     900  1100   chr1    4900   5100   l1    5.0       +       -  10.0
#    1   chr1    1900  2100   chr1   10900  11100   l2    3.0       +       +   3.0
#    2   chr1     900  1100   chr2     500    600   l3    1.0       -       +   1.0
#    3   chr2     500   600   chr2    5000   5100   l4    2.0       +       +   6.0
dict(P.to_polars().schema)
# -> {'chrom1': String, 'start1': Int64, 'end1': Int64, 'chrom2': String, 'start2': Int64, 'end2': Int64, 'name': String, 'score': Float64, 'strand1': String, 'strand2': String, 'cf': Float64}
P.to_numpy()[:1]
# -> rec.array([('chr1', 900, 1100, 'chr1', 4900, 5100, 'l1', 5., '+', '-', 10.)],
#              dtype=[('chrom1', 'O'), ('start1', '<i8'), ('end1', '<i8'), ('chrom2', 'O'), ('start2', '<i8'), ('end2', '<i8'), ('name', 'O'), ('score', '<f8'), ('strand1', 'O'), ('strand2', 'O'), ('cf', '<f8')])
P.to_bedpe("out.bedpe")
# -> 'out.bedpe'
open("out.bedpe").readline()
# -> 'chr1\t900\t1100\tchr1\t4900\t5100\tl1\t5.0\t+\t-\t10.0\n'
import polars as pl
pl.DataFrame(P).shape                           # the Arrow protocol
# -> (4, 11)
```

{: .note }
`a @ P @ b` joins a row of `a` to a row of `b` when one anchor of a loop
overlaps each. Each joined pair carries the numeric loop columns, summed over
the loops that join the two rows, their number in `n` and the distance `d`
between the midpoints of the two rows. `(a @ P @ b).measure(contacts)` reads a
contact matrix or read pairs onto those pairs of rows, and `P.measure(contacts)`
onto the loops themselves ([Handles]({{ '/api/handles/' | relative_url }})).

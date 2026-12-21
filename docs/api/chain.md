---
title: chain
parent: API Reference
layout: default
nav_order: 4
permalink: /api/chain/
---

# Joins: `gb.Chain`
{: .no_toc }

`a @ b` joins two objects and returns a join, an object of class `gb.Chain`. A join is a table with one row per joined pair of rows: a row of the object on the left and a row of the object on the right that meet. It reduces to numpy arrays (`count`, `sum`, `max`, `min`, `mean`), becomes a scipy sparse array (`array`), multiplies with numpy arrays (`join @ values`), and lists its pairs as a DataFrame (`collect`). Nothing is stored on the objects it joins.
{: .fs-5 .fw-300 }

The examples use the files of the [Quickstart]({{ '/quickstart/' | relative_url }}): six accessible elements (`atac.narrowPeak`), three genes (`genes.gtf`), four loops (`loops.bedpe`, with a `score` column), a bigWig, a `.cool` matrix and a HiChIP `.allValidPairs` file, all on a 200 kb `chr19`.

```python
import numpy as np
import genomeblocks as gb
cre = gb.Loci.read("atac.narrowPeak", keep=["name", "signalValue"])
genes = gb.Genes.read("genes.gtf")
loops = gb.Pairs.read("loops.bedpe")
```

## Table of contents
{: .no_toc .text-delta }

1. TOC
{:toc}

---

## Making a join
{: .sec-navy }

| Written | Pairs of rows |
|---|---|
| `a @ b` | A row of `a` and a row of `b` that overlap (share a base). |
| `a @ L` | A row of `a` and the anchor at the other end of a loop of the `Pairs` `L` whose one anchor overlaps the row. The join is left open: it ends on the anchors of `L`. |
| `a @ L @ b` | A row of `a` and a row of `b` that a loop of `L` joins: one anchor overlaps the row of `a` and the other anchor the row of `b`. Both orientations of a loop count. |
| `a @ L @ b @ c`, ... | Longer routes walk on, one step at a time. |
| `a @ L.score @ b` | `a @ L @ b` with the number column `score` of the loops as the weight of the join. |
| `a @ calls.dosage` | `a @ calls` with the number column `dosage` of the records as the weight of the join. |

`a` and `b` are objects with positions: a `Loci`, a `Genes` or a `gb.Block` of records (such as `gb.Variants`). A join on the left continues the route, so `a @ L @ b` is `(a @ L) @ b`; a join on the right of `@` raises. A `Genes` stands at one promoter per gene, 1,000 bases on each side of the start of its canonical, else its longest, transcript; its join walks the steps `genes` then `promoters`. A `gb.Block` stands at the positions of its records; its join walks `positions` then `records` (or `records` then `positions` when it is on the left). [Records]({{ '/api/records/' | relative_url }}) describes blocks of records.

A row never meets itself. A table joined to itself needs a `Pairs` between the two (`cre @ loops @ cre`), and `cre @ cre` raises `ValueError`. Two objects on different assemblies raise `ValueError`.

Several loops between the same two rows give one joined pair. Each number column of the loops is summed over those loops, `n` counts them, and `d` is the distance between the midpoints of the two rows (`inf` on two chromosomes). Text columns of the loops are not carried into a join.

Python sets the order of the operators. `@` binds tighter than `-`, and `-` binds tighter than `&`. So `cre & genes @ loops` is `cre & (genes @ loops)`: the elements at the other end of the loops of a gene promoter.

```python
j = genes @ loops @ cre
isinstance(j, gb.Chain), len(j)
# -> (True, 3)
j.collect()[["gene_name", "name", "score", "n", "d"]]
# ->   gene_name name  score  n        d
#    0      KLK3   e1    8.0  1  40700.0
#    1      KLK3   e2    5.0  1  20700.0
#    2      KLK2   e2    3.0  1  40700.0
```

### Steps and column names

Each object of a join is a step, labelled by its kind, left to right: `loci` for a `Loci`, `genes` and `promoters` for a `Genes`, `records` and `positions` for a `gb.Block`, `anchors` for the other ends of an open join `a @ L`. A second step of one kind is `loci_2`, then `loci_3`. The loops a join goes through are labelled `pairs` (`pairs_2` for a second `Pairs`).

A column that only one step has is written bare, as `"signalValue"`, `"gene_name"` or `"score"`. A name that several steps have is written `label.column`, as `"loci.signalValue"` and `"loci_2.signalValue"`, or `"pairs.score"`. A bare name that several steps have raises `ValueError` naming the steps. Column names must not contain `.`.

```python
k = cre @ loops @ cre
k.sum("signalValue")
# -> ValueError: 'signalValue' is a column of 2 steps of the join ('loci', 'loci_2'); name the step before it, as loci.signalValue
k.sum("loci_2.signalValue")
# -> array([40., 58., 37., 25.,  9.,  6.])
```

---

## Reductions
{: .sec-navy }

| Method | Returns |
|---|---|
| `count(by=None)` | For each row of the first step, the number of distinct rows of the last step it is joined to (int). |
| `sum(col=None, by=None)` | For each row of the first step, the sum of `col` over the distinct rows, or the distinct pairs, it is joined to. NaN adds 0, and a row joined to nothing gets 0. |
| `max(col=None, by=None)`, `min(...)`, `mean(...)` | The largest value, the smallest value, and the mean, over the same rows or pairs. NaN values are left out, and a row joined to nothing, or only to NaN, gets NaN. |

Each returns a new numpy array with one value per row of the first object, in its row order. `col` is a column of any step, a column of the loops (`score`, `n`, `d`), or an expression over such names (`"loci_2.signalValue * score"`), which is reduced over the distinct routes through the steps it names. Without `col` a join written with a weight reduces its weight. Without either, `sum` raises `TypeError`.

`by=` names another step, the step the join ends on included: the array then has one value per row of that step. `(cre @ loops @ genes).count(by="genes")` is, per gene, the number of distinct elements its promoter loops to.

`sum(1)` and `sum(0)` are the row sums and the column sums of `array()`, one value per row of the first and of the last step; `max`, `min` and `mean` take `1` and `0` the same way, over the stored entries. On a route longer than one hop they can differ from `sum()`: `sum()` adds each loop, or each row of a weighted step, once per row of the first step, while the row sums of `array()` add it once for every row of the last step it leads to.

```python
j.count()
# -> array([2, 1, 0])
j.sum("signalValue"), j.max("signalValue"), j.mean("signalValue")
# -> (array([37., 25.,  0.]), array([25., 25., nan]), array([18.5, 25. ,  nan]))
j.sum("score")
# -> array([13.,  3.,  0.])
(cre @ loops @ genes).count(by="genes")
# -> array([2, 1, 0])
k.sum("loci_2.signalValue * score")
# -> array([320., 254., 221.,  75.,  18.,  12.])
```

---

## Arrays and products
{: .sec-navy }

| Written | Returns |
|---|---|
| `j.array()` | A scipy sparse array (`csr_array`), one row per row of the first step and one column per row of the last step. An entry is 1 (int8) where two rows are joined. |
| `j.array("score")` | The same, each entry the sum of a column of the loops over the loops that join the two rows (float64). |
| `j.array("loci_2.signalValue")` | The same, each entry the sum of a number column of a step over the distinct rows of that step on a route between the two rows (float64). A row counts once per pair of rows, however many routes pass through it; NaN adds 0. |
| `j.array("genes")` | The number of distinct rows of a step between the two rows (int64). |
| `j @ values` | `j.array() @ values`: `values` has one number per row of the last step (or that many rows, for a 2-D array), and the result one per row of the first step. |
| `values @ j` | `values @ j.array()`: one number per row of the first step in, one per row of the last step out. |

A join written with a weight, `a @ L.score @ b` or `a @ calls.dosage`, uses that weight in `array()`, `sum()` and `@ values` when none is named. A join has one weight; a second one raises `ValueError`, since more than one weight is a product of arrays: write one join per weight and multiply their `array()`. A column that is not a number raises `AttributeError` when written as a weight.

`j @ values` is the plain product, so a NaN in `values` stays NaN in every value it is part of, where `sum` leaves it out. A wrong length raises `ValueError` naming the step and its number of rows. On a sparse array `*` multiplies entry by entry and `@` is the matrix product.

```python
j.array().toarray()
# -> array([[1, 1, 0, 0, 0, 0],
#           [0, 1, 0, 0, 0, 0],
#           [0, 0, 0, 0, 0, 0]], dtype=int8)
w = genes @ loops.score @ cre
w.array().toarray()
# -> array([[8., 5., 0., 0., 0., 0.],
#           [0., 3., 0., 0., 0., 0.],
#           [0., 0., 0., 0., 0., 0.]])
w.sum(), w @ np.ones(len(cre))
# -> (array([13.,  3.,  0.]), array([13.,  3.,  0.]))
j @ cre["signalValue"]
# -> array([37., 25.,  0.])
np.ones(len(genes)) @ j
# -> array([1., 2., 0., 0., 0., 0.])
```

---

## The table of a join
{: .sec-navy }

| Member | Returns |
|---|---|
| `len(j)` | The number of joined pairs of rows. |
| `j.collect()` | A DataFrame with one row per complete route. Each step gives its row number in a column named by its label, then its columns, named by the rule of [Steps and column names](#steps-and-column-names). The loops of a hop give their number columns, `n` and `d` after the step they leave. The `chrom` and `strand` of a table of intervals are categorical columns, as in `Loci.to_pandas()`. |
| `j.collect(once=True)` | On a join that starts and ends on the same object (`cre @ loops @ cre`), each unordered pair of rows once: the routes whose first row is not above the last. The reductions keep both orientations, since each row has its own value. |
| `j.collect("genes", "loci")` | The routes through the named steps only, each combination of their rows once, with all their columns. Steps that are not next to each other are joined through the rows between them, and the loop columns of those hops are left out. |
| `j.collect(genes="gene_name", loci=["name"])` | The same, with the columns chosen per step. The two forms mix. |
| `j.columns`, `j.shape`, `j.head(n=5)`, `j.tail(n=5)` | As on the DataFrame of `collect()`. |
| `j.to_pandas()`, `j.to_polars()`, `j.to_arrow()` | The table of `collect()`. The Arrow C stream, dataframe interchange and narwhals protocols hand it over as it is. |
| `j.rows(at=None)` | The row numbers of step `at` (by default the last) that lie on a complete route. |
| `j.mask(at=None)` | The same as a boolean array over every row of that step. |
| `j.block` | The label of the last step. |
| `j.melt(columns, id=None, variable="variable", value="value")` | The table of `collect()` in long form, one row per joined pair and column named, for seaborn: as `to_pandas().melt(...)`. |
| `repr(j)`, `print(j)` | The route, the number of pairs, and the first and last five rows of the table. |

A join is a table, not a sequence: iterating over it raises `TypeError`.

```python
k.collect(once=True)[["loci", "loci_2", "loci.name", "loci_2.name", "score", "d"]]
# ->    loci  loci_2 loci.name loci_2.name  score        d
#    0     0       2        e1      p_klk3    8.0  40750.0
#    1     1       2        e2      p_klk3    5.0  20750.0
#    2     1       3        e2      p_klk2    3.0  40750.0
#    3     4       5        e3          e4    2.0  30050.0
j.collect(genes="gene_name", loci=["name", "signalValue"])
# ->    genes gene_name  loci name  signalValue
#    0      0      KLK3     0   e1         12.0
#    1      0      KLK3     1   e2         25.0
#    2      1      KLK2     1   e2         25.0
j.rows(), j.rows("genes"), j.mask("genes")
# -> (array([0, 1]), array([0, 1]), array([ True,  True, False]))
j.block
# -> 'loci'
j.melt(["score", "signalValue"], id="gene_name")
# ->   gene_name     variable  value
#    0      KLK3        score    8.0
#    1      KLK3        score    5.0
#    2      KLK2        score    3.0
#    3      KLK3  signalValue   12.0
#    4      KLK3  signalValue   25.0
#    5      KLK2  signalValue   25.0
```

### Rows of the objects: `&` and `-`

`&` and `-` keep rows of the object on their left. With a join on the left, the answer is rows of the first object of the join. With a join on the right, a row is tested against the rows the join reaches. `(genes @ loops @ cre) & x` is the genes whose promoter loops to an element that meets `x`, `cre & genes @ loops` the elements at the other end of a loop of a gene promoter, and `cre & genes["KLK3"] @ loops` those that loop to the promoter of KLK3. See [Set operators]({{ '/api/loci/' | relative_url }}#set-operators).

```python
(genes @ loops @ cre) & cre.where("signalValue > 20")
# -> Genes(2 genes, 2 transcripts, 2 exons)
(cre & genes @ loops)["name"]
# -> array(['e1', 'e2'], dtype=object)
(cre - genes @ loops)["name"]
# -> array(['p_klk3', 'p_klk2', 'e3', 'e4'], dtype=object)
(cre & genes["KLK3"] @ loops)["name"]
# -> array(['e1', 'e2'], dtype=object)
```

---

## Keeping some pairs: `where`
{: .sec-navy }

```python
j.where(expr=None, **equals) -> Chain
```

`where` gives a new join with some of the pairs. An expression over the columns of the last step keeps the pairs that end on a row for which it holds, and `column=value` keywords test equality (a list means "is in"). An expression over the columns of the loops of the last hop (`score`, `n`, `d`, written bare or as `pairs.column`) keeps the joined pairs for which it holds. One expression over both raises `ValueError`; write two `where` calls. On an open join, `a @ L`, it filters the loops. To keep some rows of an earlier step, filter that object before the join: `genes["KLK3"] @ loops @ cre` for one gene, `genes.where(gene_name=["KLK3", "KLK2"]) @ loops @ cre` for several.

```python
pro = genes.promoters()
pc = pro @ loops @ cre
pc.where("signalValue > 20").count()
# -> array([1, 1, 0])
pc.where("d < 30000").count()
# -> array([1, 0, 0])
pc.where("signalValue > 20").where("score > 4").count()
# -> array([1, 0, 0])
(genes["KLK3"] @ loops @ cre).sum("signalValue")
# -> array([37.])
```

---

## A value per joined pair
{: .sec-navy }

These need a join of two steps, such as `pro @ loops @ cre` or `cre @ loops @ cre`. A longer route raises `ValueError`; a `Genes` walks two steps (`genes`, `promoters`), so measure its promoter windows, `genes.promoters()`, which carry the gene columns, instead.

| Written | Does |
|---|---|
| `j.measure(contacts, **options)` | The contacts between the two rows of each joined pair, as a new numpy array in the order of `collect()`. `contacts` is a `gb.Contacts` or a `.cool`, `.mcool`, `.pairs` or `.allValidPairs` path; the options and what is read are on [Handles]({{ '/api/handles/' | relative_url }}). Nothing is kept. |
| `j["x"] = values` | A column of the joined pairs, one value per row of `collect()`. `sum("x")`, `where` and `collect` then read it, and so does a join made from this one. |

A pair of rows of one table, as in `cre @ loops @ cre`, is one pair listed in two orientations, so it takes one value: two orientations given two values raise `ValueError`. A wrong length raises `ValueError`.

```python
pc["hic"] = pc.measure(gb.Contacts.read("hic.cool"))
pc["reads"] = pc.measure("hichip.allValidPairs", flank=500)
pc.collect()[["gene_name", "name", "score", "hic", "reads"]]
# ->   gene_name name  score   hic  reads
#    0      KLK3   e1    8.0  30.0    6.0
#    1      KLK3   e2    5.0  20.0    4.0
#    2      KLK2   e2    3.0   5.0    2.0
pc.sum("hic"), pc.where("hic > 10").count()
# -> (array([50.,  5.,  0.]), array([2, 0, 0]))
```

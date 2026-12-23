---
title: features
parent: API Reference
layout: default
nav_order: 14
---

# `genomeblocks.features`
{: .no_toc }

What a set of regions has in common. Motif hits, public peak sets, chromatin
states, variants and the genes at the other ends of loops all say whether a
region has a feature. `features` puts the answers of one source in a sparse
matrix of regions by features, and `compare` tests every feature between two
groups of regions.
{: .fs-5 .fw-300 }

```python
import numpy as np
import pandas as pd
import genomeblocks as gb
from genomeblocks.features import compare, features
```

| Function | Signature | One line |
|---|---|---|
| `features` | `features(x, source, by=None, *, rows=None) -> (csr_array, ndarray)` | One row per region and one column per feature, 1 where the region has it. |
| `compare` | `compare(M, names, a, b=None) -> DataFrame` | Features ranked by how much more often group `a` has them than group `b`. |

The examples use eight regions in two groups, and motif sites in some of them.

```python
cre = gb.Loci.from_records([("chr1", 100 * k, 100 * k + 60) for k in range(8)])
cre["group"] = np.array(["gained"] * 4 + ["stable"] * 4)
sites = gb.Block(pd.DataFrame({
    "chrom": "chr1",
    "start": [10, 20, 110, 230, 330, 410, 520],
    "end":   [16, 26, 116, 236, 336, 416, 526],
    "motif": ["AP1", "AP1", "AP1", "AP1", "GATA", "GATA", "ETS"]}), at=("chrom", "start", "end"))
```

## Table of contents
{: .no_toc .text-delta }

1. TOC
{:toc}

---

## `features`
{: .sec-green }

```python
features(x, source, by=None, *, rows=None) -> (csr_array, ndarray)
```

Returns the matrix and the feature of each column. The matrix is a scipy
`csr_array` of int64 with one row per row of `x`.

| `source` | A row of `x` has the feature when |
|---|---|
| Records, a `Loci` or a `Genes` | `x @ source` joins it to a row whose column `by` holds the feature. The features are the distinct values of `by`, sorted. A missing value is no feature, and a value no row meets is a column of zeros. |
| A [`Collection`]({{ '/api/enrich/' | relative_url }}#collection) | it overlaps an interval of the set. Without `by` each set is a feature, in the order of the collection. With `by`, a metadata column, its values are the features: the sets of one factor become one column. |

A region with two sites of one motif has the motif once:

```python
M, motif = features(cre, sites, "motif")
motif
# -> array(['AP1', 'ETS', 'GATA'], dtype=object)
M.toarray()
# -> array([[1, 0, 0],
#           [1, 0, 0],
#           [1, 0, 0],
#           [0, 0, 1],
#           [0, 0, 1],
#           [0, 1, 0],
#           [0, 0, 0],
#           [0, 0, 0]])
```

The sets of a `Collection`, one column per set and one per factor:

```python
from genomeblocks.enrich import Collection
sets = Collection.read({
    "SRX1": gb.Loci.from_records([("chr1", 0, 150)]),
    "SRX2": gb.Loci.from_records([("chr1", 200, 210), ("chr1", 700, 720)]),
    "SRX3": gb.Loci.from_records([("chr1", 500, 650)])},
    meta=pd.DataFrame({"name": ["SRX1", "SRX2", "SRX3"], "factor": ["JUN", "JUN", "GATA3"]}))
A, names = features(cre, sets)
names, A.sum(axis=0)
# -> (array(['SRX1', 'SRX2', 'SRX3'], dtype=object), array([2, 2, 2]))
F, factor = features(cre, sets, "factor")
factor, F.sum(axis=0)
# -> (array(['GATA3', 'JUN'], dtype=object), array([2, 4]))
```

`x` can be a join, whose last step then meets `source`. After `cre @ loops`
these are the features at the other ends of the loops:

```python
loops = gb.Pairs.from_frame(pd.DataFrame({
    "chrom1": "chr1", "start1": [0, 300], "end1": [60, 360],
    "chrom2": "chr1", "start2": [5000, 9000], "end2": [5100, 9100]}))
far = gb.Loci.from_records([("chr1", 5010, 5050), ("chr1", 9000, 9050)])
far["state"] = np.array(["enhancer", "promoter"])
S, state = features(cre @ loops, far, "state")
S.toarray()[:4]
# -> array([[1, 0],
#           [0, 0],
#           [0, 0],
#           [0, 1]])
```

### Records that name their region

`rows` names a column of the records that holds the row of `x` each record
belongs to. It is used in place of the overlap. The hits of a
[motif scan]({{ '/api/motifs/' | relative_url }}#scan) carry one, `row`:

```python
hits = cre.scan("motifs.meme", fasta="hg38.fa", r=100)
M, motif = features(cre, hits, "motif", rows="row")
```

Use it for motif hits. By overlap, a hit found beyond the edges of its region
(`r=100` here) is lost, and a hit in one region also counts for a neighbour
that covers a single base of it.

### Several sources together

The rows of every matrix are the rows of `x`, so matrices of several sources
combine as they are. A product counts the regions that have both features, here
motifs by factors, and `scipy.sparse.hstack` puts the columns side by side:

```python
(M.T @ F).toarray()                       # regions with the motif and the factor
# -> array([[0, 3],
#           [1, 0],
#           [0, 0]])
```

## `compare`
{: .sec-green }

```python
compare(M, names, a, b=None) -> pandas.DataFrame
```

| Parameter | Meaning |
|---|---|
| `M` | A matrix of rows by features that holds 0 and 1, sparse or dense, from `features` or from your own arrays. For a matrix of counts give `M > 0`. |
| `names` | The feature of each column. |
| `a` | The rows of interest: a boolean mask, or an array of row numbers. |
| `b` | The background, in the same form. Without it, every row outside `a`. A row in both groups raises `ValueError`. |

| Column | Meaning |
|---|---|
| `feature` | The feature. |
| `rows_a`, `share_a`, `rows_b`, `share_b` | Rows that have it, and their share of the group. |
| `log2_ratio` | `log2(share_a / share_b)`. It is `inf` or `-inf` when one share is 0, and NaN when both are. |
| `p` | Two-sided Fisher exact p of the 2 × 2 table of rows with and without the feature in each group. It is not corrected for the number of features. A p below about 1e-308 comes out as 0. |
| `rank` | 1 is the feature most significantly higher in `a` and the last is the one most significantly higher in `b`. Features are ordered by `sign(log2_ratio) * -log10(p)`, then by `log2_ratio`. |

```python
M, motif = features(cre, sites, "motif")
compare(M, motif, cre["group"] == "gained")
# ->   feature  rows_a  share_a  rows_b  share_b  log2_ratio         p  rank
#    0     AP1       3     0.75       0     0.00         inf  0.142857     1
#    1    GATA       1     0.25       1     0.25         0.0  1.000000     2
#    2     ETS       0     0.00       1     0.25        -inf  1.000000     3
```

The choice of `b` decides what the table says. Against the other regions of the
same assay, what sets `a` apart comes first.
[`enrich`]({{ '/api/enrich/' | relative_url }}#enrich) asks another question:
whether a set overlaps the regions more than expected from the size of the
genome, which many sets do in any active chromatin. An example is the 115,003
H3K27ac peaks that LNCaP has and MCF-7 lacks, with 33,368 ChIP-Atlas sets.
`enrich` gives 12,615 sets a positive score at p < 1e-20. Half of them (6,285)
overlap a smaller share of these peaks than of the other 260,889 peaks of the
two cell lines. CTCF is the most frequent factor among the sets that `compare`
also finds lower at p < 1e-20.

The test sees whether a region has a feature, not how strongly, and it does not
adjust for the width or the GC content of the regions. When the groups differ
in these, choose a background that matches.

Several sources can be tested in one table:

```python
import scipy.sparse as sp
compare(sp.hstack([M, F]), np.r_[motif, factor], cre["group"] == "gained")[["feature", "rows_a", "rows_b", "p"]]
# ->   feature  rows_a  rows_b         p
#    0     AP1       3       0  0.142857
#    1     JUN       3       1  0.485714
#    2    GATA       1       1  1.000000
#    3     ETS       0       1  1.000000
#    4   GATA3       0       2  0.428571
```

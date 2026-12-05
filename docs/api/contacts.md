---
title: contacts
parent: API Reference
layout: default
nav_order: 8
---

# `genomeblocks.contacts`
{: .no_toc }

Two functions on contact columns. They take plain arrays, so they work on a column of joined pairs and on a column of a block alike. A `Cell` measures the contacts of a `.cool` or `.mcool` file onto the pairs of rows that a pairs block joins (see [`Cell.measure`]({{ '/api/cell/' | relative_url }}#measure)), and these functions turn such a column into a ratio or a cutoff. The [Cell guide]({{ '/guide/cell/' | relative_url }}#contacts) uses both on an example.
{: .fs-5 .fw-300 }

```python
import numpy as np
from genomeblocks.contacts import observed_over_expected, knee
```

| Name | Does |
|---|---|
| `observed_over_expected(value, distance, *, fit=False)` | Each value divided by the value expected at its distance. |
| `knee(values, *, descending=True)` | The slope-1 knee of a ranked curve, as `(cutoff, order)`. |

## Table of contents
{: .no_toc .text-delta }

1. TOC
{:toc}

---

## The pattern in a `Cell`
{: .sec-navy }

`cell.edges` gives the pairs of rows that a pairs block joins as a DataFrame, the function computes a column from two of its columns, and `cell.column` puts the result back as a column of those pairs. A join then filters or sums on it like on any other.

```python
e = cell.edges("cre", "cre", "loops")                          # one row per pair: cre, cre_2, score, n, d, hic
cell.column(("cre", "cre", "loops"), "oe", observed_over_expected(e["hic"], e["d"]))
cc = cell.cre @ cell.loops @ cell.cre
cc.where("loops.oe > 1")                                       # the pairs above their expectation

strength = cc.sum("loops.hic").to_pandas()                     # per row, the contacts of its pairs
cutoff, order = knee(strength["loops_hic"])
hubs = strength["row"].to_numpy()[order[:cutoff]]
```

---

## `observed_over_expected`
{: .sec-green }

```python
observed_over_expected(value, distance, *, fit=False) -> ndarray | (ndarray, dict)
```

| Argument | Type, default | Meaning |
|---|---|---|
| `value` | array-like | One number per edge, such as the contacts `cell.measure` read. |
| `distance` | array-like | One distance per edge, such as the edge column `d`. `inf` marks an edge between two chromosomes. |
| `fit` | `bool`, `False` | `True` returns `(ratio, {"alpha": ..., "C": ...})`. |

Edges at a finite distance are the cis edges. Their expectation is the power law `C * distance ** -alpha`, fitted to the cis edges with a positive value and a positive distance. Edges at an infinite distance are the trans edges, and their expectation is the mean trans value. The result is a new float64 array of `value / expected`.

An edge without a usable expectation gets 0. The fit needs 3 edges at 2 distances, and a `UserWarning` says so when it cannot be made. `alpha` and `C` are then NaN. Two arrays of different lengths, or not 1-D, raise `ValueError`.

```python
d = np.array([10_000, 20_000, 40_000, 80_000, 160_000, np.inf, np.inf])
value = np.array([50.0, 24.0, 15.0, 6.0, 3.5, 2.0, 4.0])
ratio, found = observed_over_expected(value, d, fit=True)
ratio.round(2)                                  # -> array([1.01, 0.94, 1.15, 0.9 , 1.02, 0.67, 1.33])
{k: round(v, 2) for k, v in found.items()}      # -> {'alpha': 0.96, 'C': 354570.43}
observed_over_expected([1.0, 2.0, 3.0], [10.0, 20.0, np.inf])
# -> UserWarning: the power-law fit on distance failed: 2 cis edges with a positive value and distance at 2 distinct distances (it needs 3 edges at 2 distances); all 2 cis edges get 0
# -> array([0., 0., 1.])
```

In the first call the two trans edges are divided by their mean, 3.

---

## `knee`
{: .sec-green }

```python
knee(values, *, descending=True) -> (int, ndarray)
```

| Argument | Type, default | Meaning |
|---|---|---|
| `values` | array-like | The values to rank, such as a column of contact strength per row. Values of 0 or less are left out. |
| `descending` | `bool`, `True` | Rank from the highest. `False` ranks from the lowest and runs the same rule on the reflected values. |

`order` holds the positions of the positive values sorted by value, ties in their order. The first `cutoff` of them lie beyond the knee. The ranked curve is scaled to [0, 1] on both axes, and a curve of 50 or more points is smoothed with a uniform filter of `max(11, m // 200)` points. The knee is the first point where the slope reaches 1.

A curve without a knee gives a `UserWarning` that says why. Fewer than 3 positive values keep every one, and a flat curve keeps none.

```python
strength = np.array([1.2, 160.0, 1.5, 1.1, 20.0, 1.9, 1.0, 1.4, 0.0, 80.0, 1.7, 1.3, 10.0, 1.6, 40.0, 1.8, 2.0])
cutoff, order = knee(strength)
cutoff, strength[order[:cutoff]]                # -> (4, array([160.,  80.,  40.,  20.]))
order[:cutoff]                                  # -> array([ 1,  9, 14,  4])
len(order)                                      # -> 16   the 0 is not ranked
knee([0, 3, 1])
# -> UserWarning: no knee: 2 positive values (a knee needs 3); every one is kept
# -> (2, array([1, 2]))
```

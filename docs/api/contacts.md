---
title: contacts
parent: API Reference
layout: default
nav_order: 8
---

# `genomeblocks.contacts`
{: .no_toc }

Two functions on contact columns. They take plain arrays, so they work on a column of joined pairs and on a column of a table alike. `measure` reads the contacts of a `.cool` or `.mcool` file, or of read pairs, onto the loops of a `Pairs` or the joined pairs of a join (see [Handles]({{ '/api/handles/' | relative_url }})), and these functions turn such a column into a ratio or a cutoff. The [Combining tables]({{ '/guide/combine/' | relative_url }}) guide uses both on an example.
{: .fs-5 .fw-300 }

```python
import numpy as np
from genomeblocks.contacts import observed_over_expected, rank_cutoff
```

| Name | Does |
|---|---|
| `observed_over_expected(value, distance, *, fit=False)` | Each value divided by the value expected at its distance. |
| `rank_cutoff(values, *, slope=1.0, descending=True, ties="keep", verbose=True)` | The ROSE inflection point of a ranked curve, as `(cutoff, order)`. |

## Table of contents
{: .no_toc .text-delta }

1. TOC
{:toc}

---

## The pattern on a join
{: .sec-navy }

`join.measure` reads the contacts between the two rows of each joined pair, `collect()` gives them with the distance `d` of each pair, the function computes a new array from two of its columns, and `join["oe"] = values` puts it back as a column of the joined pairs. The join then filters or sums on it like on any other column. The example uses the files of the [Quickstart]({{ '/quickstart/' | relative_url }}).

```python
import genomeblocks as gb
cre = gb.Loci.read("atac.narrowPeak", keep=["name"])
loops = gb.Pairs.read("loops.bedpe")
cc = cre @ loops @ cre                                         # one row per joined pair, both orientations
cc["reads"] = cc.measure("hichip.allValidPairs", flank=500)    # raw read pairs between the two elements
t = cc.collect()
cc["oe"] = observed_over_expected(t["reads"], t["d"])
cc.where("oe > 1.2").collect(once=True)[["loci.name", "loci_2.name", "reads", "d", "oe"]]
# ->   loci.name loci_2.name  reads        d   oe
#    0        e1      p_klk3    6.0  40750.0  1.5
strength = cc.sum("reads")                                     # per element, the read pairs of its loops
strength
# -> array([ 6.,  6., 10.,  2.,  0.,  0.])
cutoff, order = rank_cutoff(strength)
cre.take(order[:cutoff])["name"]
# -> array(['p_klk3', 'e1', 'e2', 'p_klk2'], dtype=object)
```

---

## `observed_over_expected`
{: .sec-green }

```python
observed_over_expected(value, distance, *, fit=False) -> ndarray | (ndarray, dict)
```

| Argument | Type, default | Meaning |
|---|---|---|
| `value` | array-like | One number per edge, such as the contacts `measure` read. |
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

## `rank_cutoff`
{: .sec-green }

```python
rank_cutoff(values, *, slope=1.0, descending=True, ties="keep", verbose=True) -> (int, ndarray)
```

| Argument | Type, default | Meaning |
|---|---|---|
| `values` | array-like | The values to rank, such as a column of contact strength per row. Values of 0 or less are left out. |
| `slope` | `float`, `1.0` | The slope of the scaled curve that marks the cut-off. A steeper slope keeps fewer values. |
| `descending` | `bool`, `True` | Rank from the highest. `False` ranks from the lowest and runs the same rule on the reflected values. |
| `ties` | `str`, `"keep"` | What happens to equal values on both sides of the cut-off. `"keep"` keeps all of them, `"drop"` keeps none and `"split"` cuts them by their order. |
| `verbose` | `bool`, `True` | `False` leaves out the warning of a curve without a clear cut-off. |

`order` holds the positions of the positive values sorted by value, equal values in their order. The first `cutoff` of them lie beyond the cut-off. The ranked curve is scaled to [0, 1] on both axes, and a curve of 50 or more points is smoothed with a uniform filter of `max(11, m // 200)` points. The cut-off is the first point where the slope reaches `slope`. With `slope=1` this is the rule ROSE uses to call super-enhancers, which that literature calls the inflection point.

With the default `ties="keep"` the values kept are exactly every value at or above the value at the cut (at or below it with `descending=False`), so they do not depend on the order of equal values. `"drop"` keeps only the values strictly beyond it. With `ties="split"` the cut falls between equal values by their order, as in the first point where the slope is reached, so which of them are kept depends on the row order.

A curve without a clear cut-off gives a `UserWarning` that says why, unless `verbose=False`. Fewer than 3 positive values keep every one, and a flat curve keeps none. `ties` other than the three names raises `ValueError`, and so does a `slope` that is not a positive number.

```python
strength = np.array([1.2, 160.0, 1.5, 1.1, 20.0, 1.9, 1.0, 1.4, 0.0, 80.0, 1.7, 1.3, 10.0, 1.6, 40.0, 1.8, 2.0])
cutoff, order = rank_cutoff(strength)
cutoff, strength[order[:cutoff]]                # -> (4, array([160.,  80.,  40.,  20.]))
order[:cutoff]                                  # -> array([ 1,  9, 14,  4])
len(order)                                      # -> 16   the 0 is not ranked
rank_cutoff(strength, slope=2.0)[0]             # -> 3
rank_cutoff([0, 3, 1])
# -> UserWarning: no cut-off: 2 positive values (a cut-off needs 3); every one is kept
# -> (2, array([1, 2]))
```

Three equal values at the cut:

```python
tied = np.r_[np.linspace(1, 2, 15), [8, 8, 8], [40, 80, 160]]
rank_cutoff(tied)[0], rank_cutoff(tied, ties="split")[0], rank_cutoff(tied, ties="drop")[0]   # -> (6, 4, 3)
```

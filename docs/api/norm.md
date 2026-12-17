---
title: norm
parent: API Reference
layout: default
nav_order: 13
---

# `genomeblocks.norm`
{: .no_toc }

Normalisation across samples: edgeR's TMM factors, counts per million, and
TMM-normalised values for a matrix or for one array per sample. The rules are
edgeR's (`calcNormFactors(method="TMM")` and `cpm`) with the same defaults,
and the tests pin them against values computed by edgeR 4.10. numpy only.
{: .fs-5 .fw-300 }

```python
import numpy as np
from genomeblocks import norm
np.set_printoptions(precision=4, suppress=True)
```

| Function | Signature | One line |
|---|---|---|
| `tmm_factors` | `tmm_factors(counts, *, trim_lfc=0.3, trim_mag=0.05, ref=None, lib_size=None) -> ndarray` | One TMM factor per column of a rows x samples matrix, geometric mean 1. |
| `cpm` | `cpm(counts, *, lib_size=None, factors=None, log=False, prior=2.0) -> ndarray` | Counts per million of each column's library size times its factor; log2 with edgeR's prior count. |
| `tmm` | `tmm(x, *, trim_lfc=0.3, trim_mag=0.05, ref=None)` | TMM-normalised values: a matrix, or a dict / list of equally shaped arrays, one per sample. |

The examples use three samples of 1,000 rows. The second sample was read 2.5
times deeper, and its first 100 rows gained 4-fold, which inflates its library
size.

```python
rng = np.random.default_rng(0)
counts = rng.poisson(rng.gamma(2, 50, (1000, 1)) * [1, 2, 0.5]).astype(float)
counts[:100, 1] *= 4
counts.sum(axis=0)
# -> array([100633., 259746.,  50141.])
```

## Table of contents
{: .no_toc .text-delta }

1. TOC
{:toc}

---

## `tmm_factors`
{: .sec-green }

```python
tmm_factors(counts, *, trim_lfc=0.3, trim_mag=0.05, ref=None, lib_size=None) -> ndarray
```

Every sample is compared with a reference sample. Per row, `M` is the log2
ratio of the two samples' shares of their library and `A` is their mean log2
share. A row with a zero in either sample takes no part. The rows in the outer
`trim_lfc` of `M` (30% at each end) and in the outer `trim_mag` of `A` (5% at
each end) are trimmed. Trimming goes by rank, and tied values share their
average rank, as R's `rank` does. The rest give a mean of `M`, weighted by its
inverse asymptotic variance, and the factor is 2 to that mean. The factors are
then scaled to a geometric mean of 1.

- **Reference.** By default the reference is the sample whose upper quartile
  of `count / library size` is closest to the mean of those upper quartiles.
  When the median of those upper quartiles is 0, as with sparse counts, it is
  the sample with the largest sum of square-root counts. `ref=` gives a column
  index instead.
- **Rows.** Rows that are 0 in every sample are dropped first. Rows holding a
  NaN are left out, where edgeR refuses them.
- **Library sizes** are the column sums unless `lib_size=` gives them.
- A single sample, or samples that differ only by depth, get factors of 1.
- A sample with a library size of 0 raises `ValueError`.

```python
norm.tmm_factors(counts)
# -> array([1.0802, 0.8566, 1.0807])
norm.tmm_factors(counts, ref=0)
# -> array([1.082 , 0.8538, 1.0825])
norm.tmm_factors(counts[:, [0, 0, 0]] * [1, 2, 8])
# -> array([1., 1., 1.])
```

conorm's `tmm_norm_factors` gives the same factors when it is given the same
reference and no tied values sit at the trimming ranks. It picks its default
reference on raw counts instead of shares of the library, and it trims on
quantiles instead of ranks.

---

## `cpm`
{: .sec-green }

```python
cpm(counts, *, lib_size=None, factors=None, log=False, prior=2.0) -> ndarray
```

Each column is divided by its library size, multiplied by `factors` when
given, and then multiplied by a million. The library size is the column sum
(NaN as 0) unless `lib_size=` gives it. `log=True` gives edgeR's log2 CPM:
`prior`, scaled by each library's size relative to the mean library size, is
added to the counts, and twice that amount is added to the library size.

```python
norm.cpm(counts)[:2]
# -> array([[ 904.2759, 2725.7398,  897.4691],
#           [1331.5712, 4157.9081, 1276.4006]])
norm.cpm(counts, factors=norm.tmm_factors(counts), log=True)[:2]
# -> array([[ 9.7359, 11.6427,  9.7245],
#           [10.2857, 12.2495, 10.2248]])
```

---

## `tmm`
{: .sec-green }

```python
tmm(x, *, trim_lfc=0.3, trim_mag=0.05, ref=None)
```

TMM-normalised values. Each sample is divided by its effective library size,
which is its library size times its TMM factor, and then multiplied by a
million. This is edgeR's `cpm` after `calcNormFactors`. `x` takes one of two
forms.

- **A matrix, rows x samples.** The factors come from the matrix, and a new
  matrix comes back. This is `cpm(x, factors=tmm_factors(x))`.
- **A dict or a list of equally shaped arrays, one per sample.** An example is
  the rows x bins profile of one set of regions in each cell line. The rows
  are the features. The factors come from each sample's row totals, summed over
  the other axes with NaN as 0. Each array is divided by its library size (the
  sum of its row totals) times its factor, and multiplied by a million. The
  same kind of container comes back, with the same keys in the same order.

`ref=` picks the reference sample: a column index, or a key when `x` is a
dict. Floating dtypes are kept, and integer counts become float64. The input
is not modified.

Without TMM, the 100 rows gained by the second sample inflate its library and
shrink its 900 other rows. With TMM, those rows come out at the same level in
every sample:

```python
norm.cpm(counts)[100:].mean(axis=0)
# -> array([1003.5365,  775.0734, 1004.5893])
norm.tmm(counts)[100:].mean(axis=0)
# -> array([929.0313, 904.7807, 929.5888])
```

One array per sample, such as the sites x bins profile of one set of sites in
each of two cell lines:

```python
base = rng.gamma(2, 10, (500, 1)) * np.hanning(40)       # 500 sites x 40 bins
heat = {"LNCaP": base, "PC3": 3 * base}
heat["PC3"][:50] *= 5                                     # 50 sites gained in PC3
out = norm.tmm(heat)
list(out), out["PC3"].shape, out["PC3"].dtype
# -> (['LNCaP', 'PC3'], (500, 40), dtype('float64'))
heat["PC3"][100:].mean(0)[20] / heat["LNCaP"][100:].mean(0)[20]   # unchanged sites, before
# -> np.float64(3.0000000000000004)
out["PC3"][100:].mean(0)[20] / out["LNCaP"][100:].mean(0)[20]     # and after
# -> np.float64(1.0)
```

One column per time point, as in `{t: cre[f"AR_{t}"] for t in T}`, works the
same way. Each value is a 1-D array, and the values that come back can be put
back as columns. They equal the matrix form:

```python
T = ["0m", "30m", "4h"]
cols = norm.tmm({t: counts[:, j] for j, t in enumerate(T)})
list(cols), np.column_stack(list(cols.values()))[100:].mean(axis=0)
# -> (['0m', '30m', '4h'], array([929.0313, 904.7807, 929.5888]))
```

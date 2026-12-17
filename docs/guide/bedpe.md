---
title: BEDPE
parent: User Guide
layout: default
nav_order: 7
---

# BEDPE
{: .no_toc }

Two positions per row as one table. A `Pairs` maps two sets of loci onto
each other, and chromatin loops are one case. Read loop files into `Pairs`,
filter them, intersect their anchors with `Loci` (bedtools `pairtobed`), and
join the rows of two other tables through them with `@`.
{: .fs-5 .fw-300 }

## Table of contents
{: .no_toc .text-delta }

1. TOC
{:toc}

---

## What it is
{: .sec-purple }

`gb.Pairs` holds a BEDPE as one [`Loci`]({{ '/guide/loci/' | relative_url }})
of distinct anchor intervals and, per loop, the rows of its two anchors in it.
An anchor that several loops share is stored once. Loop *i* joins anchor
`P.anchors[P.a[i]]` and anchor `P.anchors[P.b[i]]`.

| Attribute | Content |
|---|---|
| `P.anchors` | a `Loci` of the distinct anchor intervals (`chrom`, `start`, `end`, `strand`), in genome order |
| `P.a`, `P.b` | one row of `P.anchors` per loop: the loop's first and second anchor |
| `P.cols` | the loop columns: `name`, `score` when the file has them, then any further columns (`col11`, ...) |

<figure class="gb-fig"><div class="gb-fig-body">
{% include diagrams/bedpe-reader.svg %}
</div><figcaption>
<strong>One BEDPE reader, anchors held once.</strong> <code>Pairs.read</code> reads the file with polars, keeps each distinct anchor interval once in <code>P.anchors</code> and records, per loop, the rows of its two anchors in <code>P.a</code> and <code>P.b</code>; the name and score columns go to <code>P.cols</code>. <code>is_cis</code>, <code>distance</code> and the anchor overlaps are computed once per anchor and indexed by those rows. A join through the loops (<code>a @ P @ b</code>), <code>P.anchors_overlap</code> and <code>P.overlaps</code> take the <code>Pairs</code>. A frame becomes one through <code>Pairs.from_frame</code>.
</figcaption></figure>

```python
import genomeblocks as gb

P = gb.Pairs.read("loops.bedpe")
P
# -> Pairs(n=4, anchors=7, cis=3, trans=1, cols=[name, score])
P.anchors.to_pandas()
# ->   chrom  start    end strand
# -> 0  chr1    900   1100      +
# -> 1  chr1    900   1100      -
# -> 2  chr1   1900   2100      +
# -> 3  chr1   4900   5100      -
# -> 4  chr1  10900  11100      +
# -> 5  chr2    500    600      +
# -> 6  chr2   5000   5100      +
P.a, P.b
# -> (array([0, 2, 1, 5]), array([3, 4, 5, 6]))
P.to_pandas()
# ->   chrom1  start1  end1 chrom2  start2   end2 name  score strand1 strand2
# -> 0   chr1     900  1100   chr1    4900   5100   l1    5.0       +       -
# -> 1   chr1    1900  2100   chr1   10900  11100   l2    3.0       +       +
# -> 2   chr1     900  1100   chr2     500    600   l3    1.0       -       +
# -> 3   chr2     500   600   chr2    5000   5100   l4    2.0       +       +
```

The anchor `chr2:500-600(+)` ends loop 2 and starts loop 3; it is row 5 of
`P.anchors`, once. `chr1:900-1100` appears twice in the table because the two
loops that start there read it on different strands. Like every table a
`Pairs` has `len`, `shape`, `columns`, `head()`, `tail()`, `describe()`,
`P['score']`, an HTML repr, and the Arrow / dataframe protocols
(`pl.DataFrame(P)`, `duckdb.sql("select * from P")`), all with one BEDPE row
per loop. This module is the one BEDPE reader in `genomeblocks`.

---

## Reading and building
{: .sec-purple }

### `Pairs.read`

```python
P = gb.Pairs.read("loops.bedpe", min_score=3.0, max_distance=2e6)
P
# -> Pairs(n=2, anchors=4, cis=2, trans=0, cols=[name, score])
```

| arg | default | meaning |
|---|---|---|
| `min_score` | `None` | drop loops with `score` below this (needs a score column) |
| `max_distance` | `None` | drop cis loops whose anchor midpoints are farther apart, and every trans loop, whose distance is `inf` |
| `assembly` | `None` | an `Assembly` to share with other tables |
| `on_duplicate` | `"raise"` | a loop that repeats an earlier row, in either order of its two anchors, raises `ValueError`; `"first"` keeps the first row of each loop |

The six anchor columns are required (fewer raises); `name`, `score`,
`strand1`, `strand2` are read when present; columns beyond 10 are kept as
`col11`, `col12`, ..., as numbers when every value of the column is a number
and as text otherwise. `.gz` files, leading `#`, `track` and `browser` lines
and a column-name header line are fine. `anchors` holds the anchors of the
loops that are kept.

FitHiChIP's IGV BEDPE (`*.interactions_FitHiC_Q0.01_IGV.bedpe`) is read as it
is. Its anchors are 2 bp around the bin centre, and on a chromosome whose last
bin has an odd width it writes a `.5` coordinate; such coordinates are
truncated, with one warning, and `bin_size()` recovers the bin size from the
spacing of the anchor centres:

```python
F = gb.Pairs.read("fithichip_IGV.bedpe")
# -> UserWarning: fithichip_IGV.bedpe: 1 BEDPE row(s) have non-integer coordinates; truncated to integers
F.meta, F.bin_size()
# -> ({'truncated': 1}, 10000)
```

### `Pairs.from_frame` and `Pairs.load`

Any pandas / polars / pyarrow frame with `chrom1 start1 end1 chrom2 start2 end2`
columns (by name, case-insensitive, else the first six); `strand1` / `strand2`
are read by name and every other column is kept.

```python
import pandas as pd
df = pd.DataFrame({"chrom1": ["chr1"], "start1": [100], "end1": [200],
                   "chrom2": ["chr1"], "start2": [900], "end2": [1000], "fdr": [0.01]})
F = gb.Pairs.from_frame(df)
F, F.columns
# -> (Pairs(n=1, anchors=2, cis=1, trans=0, cols=[fdr]), ['chrom1', 'start1', 'end1', 'chrom2', 'start2', 'end2', 'strand1', 'strand2', 'fdr'])
gb.Loci.read("loops.bedpe")
# -> ValueError: this is a BEDPE file: use Pairs.read()
```

`Pairs.load` reads the Parquet file `P.save` writes. There is one constructor
per input kind: `Pairs.read` for a BEDPE path, `Pairs.from_frame` for a frame,
`Pairs.load` for Parquet. A join with `@` takes the `Pairs`, not a path. Read
the file first.

---

## Rows, columns and anchors
{: .sec-purple }

```python
P = gb.Pairs.read("loops.bedpe")
P[0]                                   # the two anchors of loop 0, as rows of P.anchors
# -> (Locus[0](chr1:900-1100(+)), Locus[3](chr1:4900-5100(-)))
P["score"], P["name"]                  # a column
# -> (array([5., 3., 1., 2.]), array(['l1', 'l2', 'l3', 'l4'], dtype=object))
P[P["score"] >= 3]                     # a mask, row numbers or a slice: a new Pairs
# -> Pairs(n=2, anchors=7, cis=2, trans=0, cols=[name, score])
for a, b in P.head(2):                 # iteration yields (anchor a, anchor b)
    print(a.uid, "->", b.uid)
# -> chr1:900-1100(+) -> chr1:4900-5100(-)
# -> chr1:1900-2100(+) -> chr1:10900-11100(+)
```

A selection keeps `P.anchors` as it is and selects loops, so the anchors of
dropped loops stay in the table. Selecting one loop twice raises: a `Pairs`
holds each loop once.

Per-loop arrays, computed once per anchor and indexed by `P.a` / `P.b`:

| Property | Meaning |
|---|---|
| `P.is_cis` | both anchors on one chromosome |
| `P.distance` | `|mid2 - mid1|` for cis loops, `inf` for trans |
| `P.mids1`, `P.mids2` | anchor midpoints `(start + end) // 2` |

```python
P.is_cis, P.distance
# -> (array([ True,  True, False,  True]), array([4000., 9000.,   inf, 4500.]))
P.describe()
# ->                       value
# -> pairs                     4
# -> anchors                   7
# -> cis                       3
# -> trans                     1
# -> chromosomes               2
# -> cis distance min       4000
# -> cis distance 25%     4250.0
# -> cis distance median  4500.0
# -> cis distance 75%     6750.0
# -> cis distance max       9000
# -> score min               1.0
# -> score median            2.5
# -> score max               5.0
```

The anchors are a full `Loci`, so everything on the
[Loci]({{ '/guide/loci/' | relative_url }}) page applies to them, and the
row arrays answer questions about loops per anchor:

```python
import numpy as np
np.bincount(np.r_[P.a, P.b], minlength=len(P.anchors))     # loops per anchor
# -> array([1, 1, 1, 1, 1, 2, 1])
P.anchors.merge()                                          # the anchor footprint, strands ignored
# -> Loci(n=6, chroms=2, sorted)
```

Columns are read-only arrays. Add or replace one with `P.cols[name] = arr`;
writing into a stored array raises:

```python
P.cols["fdr"] = np.array([0.01, 0.02, 0.2, 0.05])
P.columns
# -> ['chrom1', 'start1', 'end1', 'chrom2', 'start2', 'end2', 'name', 'score', 'strand1', 'strand2', 'fdr']
P["fdr"][0] = 0.5
# -> ValueError: assignment destination is read-only
```

---

## Filtering
{: .sec-purple }

```python
P.filter(min_score=3)                  # needs a score column
# -> Pairs(n=2, anchors=7, cis=2, trans=0, cols=[name, score, fdr])
P.filter(max_distance=5000)            # trans loops (distance inf) go too
# -> Pairs(n=2, anchors=7, cis=2, trans=0, cols=[name, score, fdr])
P[P.is_cis & (P.distance < 5000)]      # any mask works
# -> Pairs(n=2, anchors=7, cis=2, trans=0, cols=[name, score, fdr])
```

`filter` returns the same object when nothing is dropped, a new `Pairs`
otherwise. `min_score` without a `score` column raises `ValueError`.

### Resizing anchors: `resize`

`P.resize(r)` gives the same loops with anchors of `r` bases on each side of
each anchor's midpoint, with the loop columns. It suits loops whose anchors
are bins of a fixed size or single bases, before a join or an overlap test.

```python
P.resize(500).to_pandas()[["chrom1", "start1", "end1", "chrom2", "start2", "end2", "name"]]
# ->   chrom1  start1  end1 chrom2  start2   end2 name
# -> 0   chr1     500  1500   chr1    4500   5500   l1
# -> 1   chr1    1500  2500   chr1   10500  11500   l2
# -> 2   chr1     500  1500   chr2      50   1050   l3
# -> 3   chr2      50  1050   chr2    4550   5550   l4
```

---

## Intersecting anchors with loci: `anchors_overlap` / `overlaps`
{: .sec-purple }

`P.anchors_overlap(loci, r=0)` returns two boolean masks aligned to the loops:
anchor `a` overlaps `loci`, anchor `b` overlaps `loci`. `r` widens the anchors
by `r` bp on each side before the test. `loci` is a `Loci`. The overlap runs
once on the distinct anchors. Combine the masks for bedtools `pairtobed`:
`m1 | m2` is "either anchor", `m1 & m2` is "both anchors".
`P.overlaps(region)` keeps the loops with either anchor in one region, a
string or a `Locus`.

```python
cre  = gb.Loci.read("peaks.bed")
prom = gb.Loci.from_records([("chr1", 800, 1200)])
in_a, in_b = P.anchors_overlap(prom)
P[in_a | in_b]                         # either anchor
# -> Pairs(n=2, anchors=7, cis=1, trans=1, cols=[name, score, fdr])
P[in_a & in_b]                         # both anchors
# -> Pairs(n=0, anchors=7, cis=0, trans=0, cols=[name, score, fdr])
P.overlaps("chr1:800-1,200")           # one region
# -> Pairs(n=2, anchors=7, cis=1, trans=1, cols=[name, score, fdr])
P.anchors_overlap(gb.Loci.from_records([("chr1", 1200, 1300)]), r=200)     # anchors widened by ±200 bp
# -> (array([ True, False,  True, False]), array([False, False, False, False]))
```

Combine the masks when the two anchors must satisfy different conditions:

```python
genes = gb.Genes.read("genes.gtf")
promoters = genes.promoters(1000)              # gene starts ± 1 kb
enhancers = cre - promoters                    # CREs that touch no promoter window

pa, pb = P.anchors_overlap(promoters)          # promoter at a / at b
ea, eb = P.anchors_overlap(enhancers)          # enhancer at a / at b
ep = P[(pa & eb) | (pb & ea)]                  # enhancer-promoter loops
ep
# -> Pairs(n=2, anchors=7, cis=1, trans=1, cols=[name, score, fdr])
```

Chromosome names are checked: a `loci` or region in another naming style
than the anchors (`chr1` against `1`) raises a `ValueError` that names both
styles and the fix, `Loci.rename_chroms`.

---

## Export
{: .sec-purple }

```python
P.to_bedpe("filtered_loops.bedpe")     # ten tab-separated columns ('.' / 0 fill in name / score)
# -> 'filtered_loops.bedpe'
P.save("loops.parquet")                # Parquet; Pairs.load reads it back
gb.Pairs.load("loops.parquet")
# -> Pairs(n=4, anchors=7, cis=3, trans=1, cols=[name, score, fdr])
```

`P.to_pandas()`, `P.to_polars()`, `P.to_arrow()` and `P.to_numpy()` give one
BEDPE row per loop, with each anchor taken from `P.anchors` by row.

---

## Joins through loops
{: .sec-purple }

A `Pairs` named between two tables joins them, as
[Combining tables]({{ '/guide/combine/' | relative_url }}) shows in full.
`cre @ loops @ genes` joins a row of `cre` to a gene when a loop has one end
overlapping the row and the other end overlapping the gene's promoter. Each
joined pair of rows carries the numeric loop columns, summed over the loops
that join the two rows, their number in `n` and the distance `d` between the
midpoints of the two rows. Filter the loops before the join.

```python
genes = gb.Genes.read("genes.gtf")
cre   = gb.Loci.read("peaks.bed", keep=["name"])
loops = gb.Pairs.read("loops.bedpe").filter(min_score=2)
(cre @ loops @ genes).collect()[["loci", "name", "score", "n", "d", "promoters", "gene_name"]]
# ->    loci name  score  n        d  promoters gene_name
# -> 0     1   p2    3.0  1   8999.0          1    GENE_B
# -> 1     2   p3    5.0  1   4000.0          0    GENE_A
# -> 2     4   p5    3.0  1  10000.0          0    GENE_A
(cre & genes @ loops)["name"].tolist()        # the peaks that loop to a promoter
# -> ['p2', 'p3', 'p5']
```

Each joined pair is one row. A gene is joined through its promoter, so the
join has a `promoters` step. `p3` reaches `GENE_A` through loop `l1`, whose
other end overlaps the `GENE_A` window. The trans loop `l3` (score 1) was
filtered out, so `p6` reaches no gene.

A table meets itself through loops. `cre @ loops @ cre` joins the peaks at the
two ends of each loop, and `collect(once=True)` lists each pair once.

```python
(cre @ loops @ cre).collect(once=True)[["loci.name", "loci_2.name", "score", "d"]]
# ->   loci.name loci_2.name  score       d
# -> 0        p1          p3    5.0  4000.0
# -> 1        p2          p5    3.0  9000.0
# -> 2        p6          p7    2.0  4500.0
```

---

## End-to-end: enhancer-promoter loops
{: .sec-purple }

```python
import genomeblocks as gb

genes = gb.Genes.read("genes.gtf")
cre   = gb.Loci.read("peaks.bed")
loops = gb.Pairs.read("loops.bedpe", min_score=1)

promoters = genes.promoters(1000)
enhancers = cre - promoters

pa, pb = loops.anchors_overlap(promoters, r=500)
ea, eb = loops.anchors_overlap(enhancers, r=500)
ep = loops[(pa & eb) | (pb & ea)]

near = genes.nearest(ep.anchors)                         # one row per anchor
ep.cols["gene_a"] = near["gene_name"].to_numpy()[ep.a]   # the gene at each loop's anchors
ep.cols["gene_b"] = near["gene_name"].to_numpy()[ep.b]
ep.to_bedpe("ep_loops.bedpe")
# -> 'ep_loops.bedpe'
ep.to_pandas()
# ->   chrom1  start1  end1 chrom2  start2  end2 name  score strand1 strand2  gene_a  gene_b
# -> 0   chr1     900  1100   chr1    4900  5100   l1    5.0       +       -  GENE_A  GENE_A
# -> 1   chr1     900  1100   chr2     500   600   l3    1.0       -       +  GENE_A  GENE_C
```

`genes.nearest` labels each distinct anchor once; indexing its result by
`ep.a` and `ep.b` gives one value per loop, which goes into `ep.cols`, the
loop columns that `to_pandas()` and `to_bedpe()` write out (`P["name"]` reads
a column; `P.cols["name"] = arr` writes one).

---

## See also
{: .sec-purple }

- [BEDPE API]({{ '/api/bedpe/' | relative_url }}) — every method and argument of `Pairs`.
- [Design: BEDPE]({{ '/design/bedpe/' | relative_url }}) — anchors held once, loops by row.
- [Combining tables]({{ '/guide/combine/' | relative_url }}) — loops that join the rows of two tables, and contacts measured on them.
- [Loci]({{ '/guide/loci/' | relative_url }}) — the anchor table.

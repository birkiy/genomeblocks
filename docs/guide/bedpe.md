---
title: BEDPE
parent: User Guide
layout: default
nav_order: 7
---

# BEDPE
{: .no_toc }

Paired intervals as one table: read loop files into `Pairs`, filter them,
intersect their anchors with `Loci` (bedtools `pairtobed`), read contact
matrices through `Contacts`, and count raw Hi-C / HiChIP contacts from
`.pairs`, `allValidPairs` and Juicer files into windows.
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
<strong>One BEDPE reader, anchors held once.</strong> <code>Pairs.make</code> reads the file with polars, keeps each distinct anchor interval once in <code>P.anchors</code> and records, per loop, the rows of its two anchors in <code>P.a</code> and <code>P.b</code>; the name and score columns go to <code>P.cols</code>. <code>is_cis</code>, <code>distance</code> and the anchor overlaps are computed once per anchor and indexed by those rows. <code>Architecture.make</code>, the browser and <code>Pairs.overlaps</code> take the <code>Pairs</code>; a frame becomes one through <code>Pairs.from_frame</code>.
</figcaption></figure>

```python
import genomeblocks as gb

P = gb.Pairs.make("loops.bedpe")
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

### `Pairs.make`

```python
P = gb.Pairs.make("loops.bedpe", min_score=3.0, max_distance=2e6)
P
# -> Pairs(n=2, anchors=4, cis=2, trans=0, cols=[name, score])
```

| arg | default | meaning |
|---|---|---|
| `min_score` | `None` | drop loops with `score` below this (needs a score column) |
| `max_distance` | `None` | drop cis loops whose anchor midpoints are farther apart, and every trans loop, whose distance is `inf` |
| `genome` | `None` | a `Genome` to share with other tables |
| `on_duplicate` | `"raise"` | a loop that repeats an earlier row raises `ValueError`; `"first"` keeps the first row of each loop |

The six anchor columns are required (fewer raises); `name`, `score`,
`strand1`, `strand2` are read when present; columns beyond 10 are kept as
`col11`, `col12`, ... `.gz` files, leading `#`, `track` and `browser` lines
and a column-name header line are fine. `anchors` holds the anchors of the
loops that are kept.

FitHiChIP's IGV BEDPE (`*.interactions_FitHiC_Q0.01_IGV.bedpe`) is read as it
is. Its anchors are 2 bp around the bin centre, and on a chromosome whose last
bin has an odd width it writes a `.5` coordinate; such coordinates are
truncated, with one warning, and `bin_size()` recovers the bin size from the
spacing of the anchor centres:

```python
F = gb.Pairs.make("fithichip_IGV.bedpe")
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
gb.Loci.make("loops.bedpe")
# -> ValueError: this is a BEDPE file: use Pairs.make()
```

`Pairs.load` reads the Parquet file `P.save` writes. There is one constructor
per input kind: `Pairs.make` for a BEDPE path, `Pairs.from_frame` for a frame,
`Pairs.load` for Parquet. Calls that take loops (`Architecture.make`, the
browser) take a `Pairs`; `Architecture.make` also takes a BEDPE or Parquet
path.

---

## Rows, columns and anchors
{: .sec-purple }

```python
P = gb.Pairs.make("loops.bedpe")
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
cre  = gb.Loci.make("peaks.bed")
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
genes = gb.Genes.make("genes.gtf")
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

## Contact matrices: `Contacts`
{: .sec-purple }

`gb.Contacts.open(path, resolution=)` opens one `.cool` / `.mcool` at one
resolution, once, and hands it to everything that reads contacts:
`Architecture.add_mcool`, the [loop callers]({{ '/api/loops/' | relative_url }})
and your own matrix reads. An `.mcool` with several resolutions needs
`resolution=`; `C.with_resolution(res)` gives another resolution of the same
file. The examples use `hic.mcool`, 1-kb and 2-kb bins on chr1 (20 kb) and
chr2 (8 kb).

```python
C = gb.Contacts.open("hic.mcool", resolution=1000)
C
# -> Contacts('hic.mcool', resolution=1000, 2 chroms)
C.matrix("chr1:0-6,000")                       # raw counts of the bins in a window
# -> array([[20.,  8.,  5.,  3.,  2.,  2.],
# ->        [ 8., 20.,  8.,  5.,  3.,  6.],
# ->        [ 5.,  8., 20.,  8.,  5.,  3.],
# ->        [ 3.,  5.,  8., 20.,  8.,  5.],
# ->        [ 2.,  3.,  5.,  8., 20.,  8.],
# ->        [ 2.,  6.,  3.,  5.,  8., 20.]])
C.matrix("chr1:0-6,000", obs_exp=True).round(2)   # observed / expected per diagonal
# -> array([[1.  , 1.  , 1.  , 1.  , 0.89, 1.  ],
# ->        [1.  , 1.  , 1.  , 1.  , 1.  , 2.67],
# ->        [1.  , 1.  , 1.  , 1.  , 1.  , 1.  ],
# ->        [1.  , 1.  , 1.  , 1.  , 1.  , 1.  ],
# ->        [0.89, 1.  , 1.  , 1.  , 1.  , 1.  ],
# ->        [1.  , 2.67, 1.  , 1.  , 1.  , 1.  ]])
C.matrix("chr1:0-4,000", balance=True)        # balanced by the weight column; bin 3 is masked
# -> array([[5.  , 2.  , 1.25,  nan],
# ->        [2.  , 5.  , 2.  ,  nan],
# ->        [1.25, 2.  , 5.  ,  nan],
# ->        [ nan,  nan,  nan,  nan]])
C.lookup(cre, cre, pairs=([0, 1, 5], [2, 4, 6]))   # the pixel of each pair of rows
# -> array([6., 3., 4.])
C.virtual4c("chr1:1,000-1,001", "chr1:0-6,000", flank_bins=0)
# ->    start   end   raw  smoothed  in_viewpoint
# -> 0      0  1000   8.0  7.647493         False
# -> 1   1000  2000  20.0  7.096184          True
# -> 2   2000  3000   8.0  6.285738         False
# -> 3   3000  4000   5.0  5.513944         False
# -> 4   4000  5000   3.0  5.039383         False
# -> 5   5000  6000   6.0  4.921792         False
C.decay().head(3)                              # the contact-decay curve
# ->   chrom  distance  mean
# -> 0  chr1         0  20.0
# -> 1  chr1      1000   8.0
# -> 2  chr1      2000   5.0
C.cooler.info["nnz"]                           # everything else: the cooler itself
# -> np.int64(156)
```

Counts are raw unless you ask for balancing: `balance=True` reads the
cooler's `weight` column and `balance="KR"` another column. On HiChIP the raw
count is the signal, because balancing pulls the acetylated bins down. A row
of a `Loci` falls in the bin of its centre. Chromosome names are checked as
everywhere: another naming style raises, and rows on chromosomes the file
lacks give one warning and read NaN.

---

## Pairs files: streaming raw contacts
{: .sec-purple }

The functions below work on **contact files**, one read pair per line, as
written by HiC-Pro, pairtools / 4DN and Juicer, not on BEDPE loops. They
stream the file once in batches and never build a full matrix. The examples
use a 400-pair HiC-Pro file on chr1 (10 kb) and chr2 (8 kb).

`read_pairs_chunks(path, format='auto', columns=None, chunksize=2_000_000)`
yields polars frames of `chrom1, pos1, chrom2, pos2` (chromosomes as strings).
The format is detected from the first data line:

| `format` | Layout | Columns used (0-based) |
|---|---|---|
| `'pairs'` | pairtools / 4DN `.pairs`: `readID chrom1 pos1 chrom2 pos2 strand1 strand2 ...` | 1, 2, 3, 4 |
| `'allvalidpairs'` | HiC-Pro: `readID chr1 pos1 strand1 chr2 pos2 strand2 ...` | 1, 2, 4, 5 |
| `'juicer'` | Juicer medium: `readname str1 chr1 pos1 frag1 str2 chr2 pos2 frag2 ...`, strands as `+` / `-` or as SAM flags `0` / `16` | 2, 3, 6, 7 |

Lines that start with `#` are skipped, `.gz` is read. For any other layout
pass `columns=(chrom1, pos1, chrom2, pos2)`; an unknown `format` name raises
an error listing the known ones.

```python
from genomeblocks import bedpe
chunk = next(bedpe.read_pairs_chunks("contacts.allValidPairs"))
chunk.head(2)
# -> shape: (2, 4)
# -> ┌────────┬──────┬────────┬──────┐
# -> │ chrom1 ┆ pos1 ┆ chrom2 ┆ pos2 │
# -> │ ---    ┆ ---  ┆ ---    ┆ ---  │
# -> │ str    ┆ i64  ┆ str    ┆ i64  │
# -> ╞════════╪══════╪════════╪══════╡
# -> │ chr1   ┆ 4028 ┆ chr1   ┆ 5651 │
# -> │ chr2   ┆ 1893 ┆ chr2   ┆ 79   │
# -> └────────┴──────┴────────┴──────┘
bedpe.PAIRS_FORMAT_COLUMNS
# -> {'allvalidpairs': (1, 2, 4, 5), 'pairs': (1, 2, 3, 4), 'juicer': (2, 3, 6, 7)}
```

### Contacts per window: `count_pairs`

`count_pairs(loci, pairs_file)` counts, for every window of `loci`, the
contacts landing in it, split by the chromosome of the partner end. **Both
ends of every pair are counted**: each end inside a window adds one to that
window under the other end's chromosome, so a cis pair with both ends in
windows counts once per end. The result is a DataFrame aligned to the rows of
`loci`: `chrom, start, end, uid`, then one column per partner chromosome
that has at least one contact.

<figure class="gb-fig"><div class="gb-fig-body">
{% include diagrams/bedpe-count.svg %}
</div><figcaption>
<strong>Each read end lands in at most one window.</strong> Windows are keyed by (chromosome, start) once; every end of every pair is placed with one <code>searchsorted</code> and dropped when it falls past its window's end, then the hits are summed per window and partner chromosome. That is why windows on one chromosome must not overlap, why both ends of a cis pair add to the table, and why the file streams in batches without a matrix.
</figcaption></figure>

```python
W = gb.Loci.tile_genome({"chr1": 10_000, "chr2": 8_000}, 2500)
df = bedpe.count_pairs(W, "contacts.allValidPairs")
# -> [INFO] count_pairs: 400 pairs read from contacts.allValidPairs
df
# ->   chrom  start    end                 uid  chr1  chr2
# -> 0  chr1      0   2500      chr1:0-2500(.)    82    21
# -> 1  chr1   2500   5000   chr1:2500-5000(.)    54    24
# -> 2  chr1   5000   7500   chr1:5000-7500(.)    70    25
# -> 3  chr1   7500  10000  chr1:7500-10000(.)    82    45
# -> 4  chr2      0   2500      chr2:0-2500(.)    36    82
# -> 5  chr2   2500   5000   chr2:2500-5000(.)    40    79
# -> 6  chr2   5000   7500   chr2:5000-7500(.)    29   101
# -> 7  chr2   7500   8000   chr2:7500-8000(.)    10    20
df[["chr1", "chr2"]].to_numpy().sum()          # 400 pairs, both ends in a window: 800
# -> np.int64(800)
```

`target_chrom="chr2"` keeps only the contacts whose partner is on that
chromosome and returns a single `count` column:

```python
W.count_pairs("contacts.allValidPairs", target_chrom="chr2", verbose=False)
# ->   chrom  start    end                 uid  count
# -> 0  chr1      0   2500      chr1:0-2500(.)     21
# -> 1  chr1   2500   5000   chr1:2500-5000(.)     24
# -> 2  chr1   5000   7500   chr1:5000-7500(.)     25
# -> 3  chr1   7500  10000  chr1:7500-10000(.)     45
# -> 4  chr2      0   2500      chr2:0-2500(.)     82
# -> 5  chr2   2500   5000   chr2:2500-5000(.)     79
# -> 6  chr2   5000   7500   chr2:5000-7500(.)    101
# -> 7  chr2   7500   8000   chr2:7500-8000(.)     20
```

`Loci.count_pairs(file, **kw)` is the method form. `format`, `columns` and
`chunksize` are passed to the reader; `verbose=False` silences the summary
line and `progress=True` shows the pairs read so far.

{: .warning }
> Windows on one chromosome must not overlap: each position is placed in at
> most one window by binary search, and overlapping windows raise a
> `ValueError` naming the first two. Tiles from `Loci.tile_genome` or merged
> peaks (`L.merge()`) qualify; raw overlapping peaks do not.

### Window-to-window matrix: `count_pairs_2d`

`count_pairs_2d(loci_a, pairs_file, loci_b=None)` returns a
`scipy.sparse.csr_matrix` of shape (rows of `loci_a`) x (rows of `loci_b`).
With `loci_b=None` the matrix is over `loci_a` on both axes and **symmetric**:
both orientations of every pair are counted, so a pair with both ends in
window *i* adds 2 to cell `(i, i)`, and a pair between *i* and *j* adds 1 to
`(i, j)` and 1 to `(j, i)`.

<figure class="gb-fig"><div class="gb-fig-body">
{% include diagrams/bedpe-count-2d.svg %}
</div><figcaption>
<strong><code>count_pairs_2d</code> counts both orientations of every pair.</strong> Three read pairs over four windows: p0 joins w0 and w2 and adds 1 to <code>(0, 2)</code> and 1 to <code>(2, 0)</code>; p1 has both ends inside w1 and adds 1 per end, so <code>(1, 1) = 2</code>; p2 joins w3 and w0. The matrix over one set is symmetric and sums to twice the number of pairs. With <code>loci_b</code> given, rows are windows of <code>loci_a</code> and columns windows of <code>loci_b</code>, and nothing is symmetric: the same three pairs give w0 → b1 = 2, w1 → b0 = 2, w2 → b0 = 1 and w3 → b0 = 1.
</figcaption></figure>

```python
M = bedpe.count_pairs_2d(W, "contacts.allValidPairs", verbose=False)
M.shape, M.nnz, int(M.sum()), (M != M.T).nnz
# -> ((8, 8), 63, 800, 0)
M.toarray()[:4, :4]                                    # the chr1 x chr1 block
# -> array([[22, 12, 20, 28],
# ->        [12, 14, 16, 12],
# ->        [20, 16, 16, 18],
# ->        [28, 12, 18, 24]])
```

Two helpers read the matrix back through the windows:

```python
bedpe.pair_2d_to_frame(M, W, W).head(3)                # non-zero cells as a long frame
# ->   chrom1  start1  end1 chrom2  start2  end2  count
# -> 0   chr1       0  2500   chr1       0  2500     22
# -> 1   chr1       0  2500   chr1    2500  5000     12
# -> 2   chr1       0  2500   chr1    5000  7500     20
block, wa, wb = bedpe.pair_2d_block(M, W, W, "chr1", "chr2")   # one dense chromosome pair
block.shape, wa, wb
# -> ((4, 4), Loci(n=4, chroms=1), Loci(n=4, chroms=1))
```

With a second set, the matrix is `loci_a` x `loci_b` and no longer symmetric:

```python
W.count_pairs_2d("contacts.allValidPairs", loci_b=W[W.chroms == "chr2"], verbose=False).shape
# -> (8, 4)
```

---

## Hand-off to Architecture
{: .sec-purple }

A `Pairs` is what [`Architecture.make`]({{ '/guide/architecture/' | relative_url }})
builds its edges from: every distinct anchor is matched once to the CREs
within `r` bp of its midpoint, and each (CRE, CRE) combination of a loop
becomes an edge. Pass the `Pairs` or a BEDPE path, so you can filter first:

```python
cre = gb.Loci.make("peaks.bed")
loops = gb.Pairs.make("loops.bedpe").filter(min_score=2)
A = gb.Architecture.make(cre, loops, r=100)
# -> [INFO] 3 loops | 3 with CREs at both anchors (100.0%) | loci=6, links=3 (0 trans)
A
# -> Architecture(name='Skeleton', loci=6, links=3 [3 cis · 0 trans], edge_props=[w, d], vertex_props=[])
```

The loop callers return their loops as a `Pairs` too: `R.loops` from
[`gb.fithichip`, `gb.maps`, `gb.mustache` or `gb.hiccups`]({{ '/api/loops/' | relative_url }})
goes into `Architecture.make` as it is.

The browser draws a `Pairs` as loop arcs
(`gb.browser(region, tracks={"loops": loops})`); see
[Browser]({{ '/guide/browser/' | relative_url }}).

---

## End-to-end: enhancer-promoter loops
{: .sec-purple }

```python
import genomeblocks as gb

genes = gb.Genes.make("genes.gtf")
cre   = gb.Loci.make("peaks.bed")
loops = gb.Pairs.make("loops.bedpe", min_score=1)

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

- [BEDPE API]({{ '/api/bedpe/' | relative_url }}): every function and argument, `Contacts` included.
- [Loop calling]({{ '/api/loops/' | relative_url }}): FitHiChIP, MAPS, Mustache and HiCCUPS, with `Pairs` results.
- [Design: BEDPE]({{ '/design/bedpe/' | relative_url }}): the streaming reader and the window index.
- [Architecture]({{ '/guide/architecture/' | relative_url }}): loops to a contact graph.
- [Loci]({{ '/guide/loci/' | relative_url }}): the anchor table.

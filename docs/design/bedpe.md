---
title: BEDPE & pairs
parent: Concepts
layout: default
nav_order: 5
---

# BEDPE & pairs
{: .no_toc }

`Pairs` is the BEDPE table: one `Loci` of distinct anchor intervals, and per
loop the rows of its two anchors in it, plus loop columns. `genomeblocks.bedpe`
holds this class only, and it is the one BEDPE reader of the package.
{: .fs-5 .fw-300 }

1. TOC
{:toc}

## Pairs: anchors once, loops by row
{: .sec-purple }

<figure class="gb-fig"><div class="gb-fig-body">
{% include diagrams/bedpe-reader.svg %}
</div><figcaption>
<strong>Every loop file goes through <code>Pairs.make</code>.</strong> The anchor columns are parsed with polars; the <code>2n</code> anchor ends of <code>n</code> loops are reduced to the distinct intervals with one lexsort, stored once in <code>P.anchors</code>, and each loop keeps the rows of its two anchors in <code>P.a</code> and <code>P.b</code>. Name, score and any further columns sit in <code>P.cols</code>. A <code>Genome</code> relation takes that table and never parses BEDPE itself, and <code>P.anchors_overlap</code> and <code>P.overlaps</code> select loops through its anchors.
</figcaption></figure>

| Attribute | What it holds |
|---|---|
| `P.anchors` | the distinct anchor intervals as one `Loci` (codes / starts / ends / strands), genome order |
| `P.a`, `P.b` | `int64` rows of `P.anchors`, one per loop, read-only |
| `P.cols` | `name`, `score` when the file has them, then `col11`, `col12`, ... (read-only arrays) |
| `P.is_cis` | `anchors.codes[a] == anchors.codes[b]` |
| `P.distance` | `|mid2 − mid1|` for cis loops, `inf` for trans |
| `P.mids1`, `P.mids2` | anchor centres, computed per anchor and indexed by `a` / `b` |
| `P.assembly` | the anchors' `Assembly` |

```python
import genomeblocks as gb

P = gb.Pairs.make("loops.bedpe")
P
# -> Pairs(n=4, anchors=7, cis=3, trans=1, cols=[name, score])
P.anchors.to_records()
# -> [('chr1', 900, 1100, '+'), ('chr1', 900, 1100, '-'), ('chr1', 1900, 2100, '+'), ('chr1', 4900, 5100, '-'), ('chr1', 10900, 11100, '+'), ('chr2', 500, 600, '+'), ('chr2', 5000, 5100, '+')]
P.a, P.b
# -> (array([0, 2, 1, 5]), array([3, 4, 5, 6]))
P.is_cis, P.distance
# -> (array([ True,  True, False,  True]), array([4000., 9000.,   inf, 4500.]))
P[0]                                       # the two anchors of one loop, as rows of P.anchors
# -> (Locus[0](chr1:900-1100(+)), Locus[3](chr1:4900-5100(-)))
P.shape, P.columns
# -> ((4, 10), ['chrom1', 'start1', 'end1', 'chrom2', 'start2', 'end2', 'name', 'score', 'strand1', 'strand2'])
```

**Why anchors once.** Loops share anchors: a called bin takes part in many
loops, and a loop caller's pixels repeat each bin over and over. On a
FitHiChIP HiChIP call at 5 kb (204,609 loops), the 409,218 anchor ends hold
108,380 distinct intervals, a quarter of the ends. Holding each interval
once follows the rule of every `Loci` (one interval, one row): uids name one
anchor, an anchor's coordinates live in one place, and everything computed
per anchor (centres, chromosome codes, overlaps with CREs) is computed once
and read for every loop with an index, `x[P.a]`.

**Frozen pointers.** `P.a` and `P.b` are read-only and `anchors`, `a` and `b`
cannot be reassigned, so the range and repeated-loop checks of the
constructor hold for the object's lifetime. A selection (`take`, `P[mask]`,
`filter`, `head`) shares `P.anchors` and selects rows of `a`, `b` and the
columns; with a slice the selected arrays are views. A loop that repeats an
earlier one raises: `on_duplicate="first"` keeps the first row of each loop.

**Reading.** `Pairs.make` skips leading blank, `#`, `track` and `browser`
lines and a column-name header, reads the columns it needs with polars,
encodes both chromosome columns into one `Assembly`, applies `min_score` /
`max_distance` as a row filter, and builds `anchors` from the loops that
stay. `.gz` files are read directly. A non-integer coordinate (FitHiChIP's
IGV files carry `.5` on an odd last bin) is truncated, with one warning.

**Other inputs.** There is one constructor per input kind:
`Pairs.from_frame` for any table with the BEDPE columns (by name, or the first
six by position) and `Pairs.load` for Parquet. `to_pandas` / `to_polars` /
`to_arrow` / `to_bedpe` / `save` write one BEDPE row per loop, and the
`TableMixin` protocols hand the table to polars, DuckDB, seaborn and friends
as it is.

```python
P2 = gb.Pairs.from_frame(P.to_polars())
P2.anchors.equals(P.anchors) and (P2.a == P.a).all() and (P2.b == P.b).all()
# -> np.True_
```

## Selections run on the anchors
{: .sec-purple }

Every selection is a boolean mask over the loops. Masks that depend on the
anchors are computed once on `P.anchors` with the interval kernels of `Loci`
and indexed by `a` and `b`:

| Call | Mask |
|---|---|
| `P.filter(min_score=, max_distance=)` | `score >= min_score`, `distance <= max_distance` (trans loops are `inf`, so a distance cap drops them) |
| `P.anchors_overlap(loci, r=0)` | `m = anchors.overlap_any(loci)` with the anchors widened by `r`, returned as `(m[a], m[b])` |
| `P.overlaps(region)` | `m = anchors.overlap_any(region)`, then `m[a] | m[b]` |
| `P.take(idx)`, `P[mask]`, `P.head(n)` | row selections, columns follow, `anchors` shared |

```python
cre = gb.Loci.make("peaks.bed")
len(P.filter(min_score=3)), len(P.filter(max_distance=5000))
# -> (2, 2)
m1, m2 = P.anchors_overlap(cre)
int((m1 & m2).sum()), len(P.overlaps("chr1:900-1,100"))
# -> (4, 2)
P.take([0, 3]).anchors is P.anchors
# -> True
```

## Who consumes a Pairs
{: .sec-purple }

- **A `Genome` join.** `a @ genome.loops @ b` joins a row of `a` to a row of
  `b` when one end of a loop overlaps each. The overlaps run once
  against `P.anchors`, and the loops are crossed through `P.a` and `P.b` in
  both orientations. A loop joins two rows once, and each pair of rows
  carries the sum of every numeric loop column, the loop count `n` and the
  distance `d` between the midpoints of the two rows. With `r=`, each
  distinct anchor midpoint becomes a window of `r` bases on each side before
  the overlaps run, as `genome.relate(a, b, by="loops", r=)` declares. See the [Genome guide]({{ '/guide/genome/' | relative_url }}).
- **A contact matrix handle of a `Genome`.** `genome.measure(genome.loops, genome.hic, name="pixel")` reads, for
  each loop, the pixel of a contact matrix at the midpoints of its two anchors
  and keeps it as a column of the pairs block.
- **`P.bin_size()`** reads the bin size of the matrix the loops were called
  on from the anchors. It is the most common anchor width, or, for anchors of
  1 or 2 bp, the most common gap between anchor centres.

```python
genome = gb.Genome("demo")
genome.add("cre", cre)
genome.add("loops", P)
cc = genome.cre @ genome.loops @ genome.cre
(genome.cre & cc).rows(), (genome.cre - cc).rows()
# -> (array([0, 1, 2, 4, 5, 6]), array([3]))
cc.count().to_pandas()["count"].tolist()
# -> [2, 1, 1, 0, 1, 2, 1]
P.bin_size()
# -> 200
```

## Costs
{: .sec-purple }

- **`Pairs.make`:** one pass of the polars reader, one `encode` call over
  both chromosome columns, one filter, one lexsort over the `2n` anchor ends.
- **Selections:** one `overlap_any` call on the distinct anchors per
  selection, then two index operations; `P.overlaps` reads the anchors'
  cached lookup layers like any `Loci`.

Measured numbers are on the [Benchmarks]({{ '/benchmarks/' | relative_url }}) page.

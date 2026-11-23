---
title: BEDPE & pairs
parent: Design
layout: default
nav_order: 5
---

# BEDPE & pairs
{: .no_toc }

`Pairs` is the BEDPE table: one `Loci` of distinct anchor intervals, and per
loop the rows of its two anchors in it, plus loop columns. `bedpe` is also the
module that streams Hi-C read-pair files into window counts without loading
them into memory.
{: .fs-5 .fw-300 }

1. TOC
{:toc}

## Pairs: anchors once, loops by row
{: .sec-purple }

<figure class="gb-fig"><div class="gb-fig-body">
{% include diagrams/bedpe-reader.svg %}
</div><figcaption>
<strong>Every loop file goes through <code>Pairs.make</code>.</strong> The anchor columns are parsed with polars; the <code>2n</code> anchor ends of <code>n</code> loops are reduced to the distinct intervals with one lexsort, stored once in <code>P.anchors</code>, and each loop keeps the rows of its two anchors in <code>P.a</code> and <code>P.b</code>. Name, score and any further columns sit in <code>P.cols</code>. <code>Architecture.make</code>, the browser's arc track and <code>Pairs.overlaps</code> all take that table and never parse BEDPE themselves.
</figcaption></figure>

| Attribute | What it holds |
|---|---|
| `P.anchors` | the distinct anchor intervals as one `Loci` (codes / starts / ends / strands), genome order |
| `P.a`, `P.b` | `int64` rows of `P.anchors`, one per loop, read-only |
| `P.cols` | `name`, `score` when the file has them, then `col11`, `col12`, ... (read-only arrays) |
| `P.is_cis` | `anchors.codes[a] == anchors.codes[b]` |
| `P.distance` | `|mid2 − mid1|` for cis loops, `inf` for trans |
| `P.mids1`, `P.mids2` | anchor centres, computed per anchor and indexed by `a` / `b` |
| `P.genome` | the anchors' `Genome` |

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
encodes both chromosome columns into one `Genome`, applies `min_score` /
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

- **`Architecture.make(loci, bedpe)`** takes a `Pairs` (or reads a BEDPE or
  Parquet path into one), re-codes the anchors onto the CREs' `Genome`, puts
  one window of `±r` around each distinct anchor midpoint, lists the CREs in
  every window with one pair-listing pass, and crosses the CREs of the two
  windows of each loop; see [Architecture]({{ '/design/architecture/' | relative_url }}).
- **The loop callers** (`fithichip`, `maps`, `mustache`, `hiccups`) build
  their tables the other way round: one `Loci` of the matrix bins their pixels
  use, and the bin rows as `a` / `b`.
- **`browser`, `View`, `igv_html`** draw cis loops of the shown chromosome as
  arcs between `mids1` and `mids2`, line width following `score`.

```python
A = gb.Architecture.make(cre, P, r=100, verbose=False)
A2 = gb.Architecture.make(cre, "loops.bedpe", r=100, verbose=False)
list(A) == list(A2)
# -> True
```

## Counting read pairs in windows
{: .sec-purple }

<figure class="gb-fig"><div class="gb-fig-body">
{% include diagrams/bedpe-count.svg %}
</div><figcaption>
<strong>One sorted key, one binary search per read end.</strong> Every window is placed on a single genome-wide key, <code>chromosome rank · 2⁴⁰ + start</code>, and the keys are sorted once. The pairs file is read in polars batches; the chromosome names of a batch are mapped to codes with one dictionary lookup over the column, and the naming check runs only when a batch brings a name not seen before. Each read end is then found with one <code>searchsorted</code>, and the hits are summed per window and partner chromosome.
</figcaption></figure>

- **Formats.** HiC-Pro `allValidPairs`, 4DN `.pairs` and Juicer medium are
  recognised from the first data line (`format="auto"`), and `columns=(c1,
  p1, c2, p2)` reads any other layout. `read_pairs_chunks` yields polars
  frames of `chrom1, pos1, chrom2, pos2` with string chromosomes, `chunksize`
  rows at a time, so memory stays flat whatever the file size.
- **`count_pairs(windows, pairs)`** returns one row per window (aligned to the
  input rows: `chrom, start, end, uid`) and one column per partner
  chromosome with at least one contact, or a single `count` column with
  `target_chrom=`. Each read end is counted once for its window under the
  other end's chromosome, so a cis pair with both ends in windows adds two
  counts.
- **`count_pairs_2d(windows, pairs, loci_b=None)`** returns a sparse CSR matrix
  of window × window counts, symmetric when `loci_b` is omitted. Both
  orientations of every pair are counted, so a pair inside one window adds 2
  to its diagonal cell. `pair_2d_block` slices one chromosome pair as a dense
  block with its windows, `pair_2d_to_frame` flattens the non-zero cells.
- **Windows** must not overlap within a chromosome: overlapping windows raise
  a `ValueError` before the file is read (tiles from `Loci.tile_genome` never
  overlap). Gaps are fine; a read end in a gap is not counted.
- **Names.** The windows meet the file's chromosome names through the naming
  check, batch by batch: another naming style raises, and windows on
  chromosomes the file never names give one warning once the file is read.

```python
W = gb.Loci.from_records([("chr1", s, s + 1000) for s in range(0, 10_000, 2000)] + [("chr2", 0, 5000)])
df = W.count_pairs("contacts.allValidPairs", verbose=False)
df
# ->   chrom  start   end                uid  chr1  chr2
# -> 0  chr1      0  1000     chr1:0-1000(.)    35     9
# -> 1  chr1   2000  3000  chr1:2000-3000(.)    31    12
# -> 2  chr1   4000  5000  chr1:4000-5000(.)    17     7
# -> 3  chr1   6000  7000  chr1:6000-7000(.)    25     9
# -> 4  chr1   8000  9000  chr1:8000-9000(.)    38    15
# -> 5  chr2      0  5000     chr2:0-5000(.)    76   161

from genomeblocks import bedpe
M = bedpe.count_pairs_2d(W, "contacts.allValidPairs", verbose=False)
type(M).__name__, M.shape, M.nnz, bool((M.toarray() == M.toarray().T).all())
# -> ('csr_matrix', (6, 6), 31, True)
```

## Costs
{: .sec-purple }

- **`Pairs.make`:** one pass of the polars reader, two `encode` calls, one
  filter, one lexsort over the `2n` anchor ends.
- **Selections:** one `overlap_any` call on the distinct anchors per
  selection, then two index operations; `P.overlaps` reads the anchors'
  cached lookup layers like any `Loci`.
- **`count_pairs`:** per batch, one dictionary lookup per chromosome column,
  two `searchsorted` over the window keys (one per end) and one scatter-add
  into a windows × partner-chromosome table (a `bincount` with
  `target_chrom`); the pairs file is streamed once. `count_pairs_2d` replaces
  the table by a `unique` on `(row, col)` keys per batch and sums the
  batches' COO triplets at the end.

Measured numbers are on the [Benchmarks]({{ '/benchmarks/' | relative_url }}) page.

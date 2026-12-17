---
title: Loci & Locus
parent: Concepts
layout: default
nav_order: 1
---

# Loci & Locus
{: .no_toc }

`Loci` is a table of intervals: four numpy columns plus any extra columns, all
aligned by row, on one shared `Assembly`. It holds each interval once, and every
array it holds is read-only. `Locus` is what one row looks like. Everything
else in the package is built on these two, and every whole-set operation on a
`Loci` runs on the genomeblocks numpy kernels.
{: .fs-5 .fw-300 }

1. TOC
{:toc}

## What a Loci stores
{: .sec-green }

| Column | dtype | Meaning |
|---|---|---|
| `codes` | `int32` | chromosome code into the table's `Assembly` |
| `starts` | `int64` | 0-based start (BED convention) |
| `ends` | `int64` | end, exclusive |
| `strands` | `int8` | `0` = `.`, `1` = `+`, `2` = `-` |
| `cols` | `Props` of arrays | any other column (`name`, `score`, `gene_name`, ...), one value per row |

```python
import numpy as np
import genomeblocks as gb

L = gb.Loci.read("peaks.bed", keep=True)
L
# -> Loci(n=7, chroms=2, sorted, cols=[name, score])
L.codes.dtype, L.starts.dtype, L.ends.dtype, L.strands.dtype
# -> (dtype('int32'), dtype('int64'), dtype('int64'), dtype('int8'))
L.codes, L.strands
# -> (array([0, 0, 0, 0, 0, 1, 1], dtype=int32), array([1, 2, 1, 0, 2, 1, 1], dtype=int8))
L.assembly
# -> Assembly(2 chroms: chr1, chr2)
L.shape, L.columns
# -> ((7, 6), ['chrom', 'start', 'end', 'strand', 'name', 'score'])
```

**The row number is the join key.** A label vector, a measured column and a
join all name an interval of a `Loci` by its row. Joining a
result back to its intervals is array indexing, with no dictionary in
between.

<figure class="gb-fig"><div class="gb-fig-body">
{% include diagrams/columnar-rows.svg %}
</div><figcaption>
<strong>Row <em>i</em> everywhere.</strong> Row <em>i</em> of the CREs is row <em>i</em> of every label, nearest-gene and signal column, and a join stores row numbers, not uids. The highlighted pair <code>(1, 4)</code> joins CRE rows 1 and 4 through loop l2. A <code>Genes</code> is linked the same way. Its record tables <code>genes</code>, <code>transcripts</code> and <code>links</code> point by row into the interval tables <code>spans</code>, <code>tss</code> and <code>features</code>.
</figcaption></figure>

**Chromosomes are codes.** Each table holds an `Assembly`, a `names ↔ codes`
map (plus sizes when known). Codes are append-only, so a code never changes
once given, and sorting uses a separate natural order (chr1, chr2, ...,
chr10, ..., chrX) that does not depend on the order names were seen in.
Tables derived from one another hold the same `Assembly` object. Nothing is
set up for a session: two tables read separately have two `Assembly` objects (see
[One Assembly, re-coded on contact](#one-assembly-re-coded-on-contact)).

## One interval, one row
{: .sec-green }

A `Loci` holds each interval `(chrom, start, end, strand)` once. A uid
(`chrom:start-end(strand)`) therefore names exactly one row, and `L[uid]`,
`L.row(uid)`, `uid in L` and the `uid → row` map `L.uids` are exact on every
table. Where several records share an interval (isoforms share exons, genes
share a start, loops share an anchor), the interval is stored once and the
records point to it by row number: a `Genes` holds its records in tables of
row pointers into `Loci` of distinct intervals, and a `Pairs` holds its
anchors once with two row columns `a` and `b`. Work is done once per distinct
interval, and a per-record value is an index away (`values[P.a]`).

The rule is enforced in three places:

- **Constructors and readers** check it with one `np.lexsort` over
  `(codes, starts, ends, strands)`: O(n log n), and O(n) on input already in
  genome order, never over uid strings. A repeated interval raises
  `ValueError` naming the number of repeated rows, the first one and the fix,
  `on_duplicate="first"`, which keeps the first row of each interval.
- **Subsets and set operations** are distinct by construction: slices, masks,
  `head`, `tail`, `overlaps`, `difference`, `sort`, `copy`, `|` (a union:
  each site once), `+` (every row of both, an identical interval once), `^`,
  `merge` and `complement`.
- **Row-wise transforms** that can map two rows onto one interval (`slop`,
  `resize`, `subtract`, `liftover`) raise `ValueError` naming the rows, the
  interval and the fix (`merge()` first), and `take` with a repeated row
  raises. To repeat values, index the arrays, not the table.

```python
L.uids["chr2:500-600(+)"], L["chr2:500-600(+)"]
# -> (5, Locus[5](chr2:500-600(+)))
len(L | L.head(3))                # a set union: the three shared rows appear once
# -> 7
gb.Loci.from_records(["chr1:5-9", "chr1:50-60", "chr1:5-9"], on_duplicate="first").to_records()
# -> [('chr1', 5, 9, '.'), ('chr1', 50, 60, '.')]
```

## Read-only arrays, replaced columns
{: .sec-green }

Every array a `Loci` holds (`codes`, `starts`, `ends`, `strands` and each
`cols` value) is a numpy array with `writeable=False`, and the coordinate
attributes and `assembly` have no setter. A table is built, never edited.
Columns are replaced, never edited: `L["x"] = arr` adds or replaces a column
of that table only. An input that is already a read-only array of the right
dtype is shared; anything else is copied once and the copy is frozen, so the
caller's own array stays writable and is never aliased.

Three things follow from this.

- **Nothing goes stale.** The uid array, the `uid → row` map, the sortedness
  flag and what the table keeps for interval work are built on first use and
  kept for the table's lifetime; no write can invalidate them.
- **Sharing is safe.** A slice, `head`, `tail` and `copy` reuse the parent's
  arrays; `slop`, `resize` and `rename_chroms` reuse `codes`, `strands` and
  every column and allocate only what changes; `to_arrow` wraps `starts` and
  `ends` without a copy. None of them can change another table.
- **A row view cannot write.** `L[i]` is a `LocusView` that reads the arrays.

```python
v = L.head(3)
np.shares_memory(v.starts, L.starts), np.shares_memory(L.slop(10).codes, L.codes)
# -> (True, True)
v.starts[0] = 0
# -> ValueError: assignment destination is read-only
w = L.copy()
w["score"] = w["score"] / 10          # replace the column of w; L keeps its own
L["score"][:2], w["score"][:2]
# -> (array([10., 20.]), array([1., 2.]))
```

## Locus and LocusView
{: .sec-green }

A `Locus` is a small dataclass: `chrom`, `start`, `end` (half-open) and
`strand` (`.` by default). `L[i]` does not copy anything: it returns a
`LocusView`, a read-only `Locus` whose fields read the columns, with the
extra columns one attribute away. Setting any attribute of a view raises
`AttributeError` naming the fix; `view.copy()` gives a plain `Locus`.

| Attribute | Value | Used for |
|---|---|---|
| `uid` | `"chr1:100-200(+)"` | equality, hashing, `L[uid]`, lookups and exports |
| `center` | `(start + end) // 2` | `resize` windows, `sequences(fasta, r=)` windows, loop distances |
| `row` | position in the table (`LocusView` only) | going back to the columns |
| ordering | the `sort` key: natural chromosome order, start, end, strand | `sorted()` on `Locus` objects |

```python
L[1]
# -> Locus[1](chr1:1900-2100(-))
L[1].score, L[1].row
# -> (20.0, 1)
```

`Locus.parse("chr8:127.7-128.1 Mb")` and `Locus.from_uid` read the two string
spellings; `L.uid` and `L.uids` (`uid → row`) are built once per table.

## Inputs are objects
{: .sec-green }

An argument that takes a set of intervals takes a `Loci`, and an argument
that takes one region takes a region string or a `Locus`. Anything else (a
frame, a path, a tuple, a list) raises `TypeError` naming the reader to use:
`Loci.read`, `Loci.from_frame` or `Loci.from_records` for a table,
`Locus(chrom, start, end)` for one region. Conversion happens once, where a
table is built, and it is visible in the code that builds it.

`Loci.read` reads BED, narrowPeak, broadPeak, bedGraph and VCF files. The
fourth column of a bedGraph becomes the float column `value`. A VCF record
becomes the one base at `POS`, and `keep=` names the fixed columns and INFO
keys to keep, with INFO keys typed by the header.

The readers are lenient. `Loci.from_frame` takes pandas, polars (eager or
lazy), pyarrow, bioframe, PyRanges, DuckDB and other frames through narwhals
(`interop.frame`), finds the coordinate columns by name, case-insensitively
(`chrom` / `chromosome` / `chr` / `seqnames` / `Chromosome` ..., `start` /
`chromStart` / `Start`, `end` / `chromEnd` / `End`, `strand`), falls back to
position only for a header-less text + int + int frame, and otherwise raises
naming the accepted spellings. Nulls in a coordinate column are an error, not
a dropped row. Every other column is kept (`keep=True`) unless a list says
which.

```python
import pandas as pd

df = pd.DataFrame({"Chromosome": ["chr1", "chr2"], "Start": [1000, 0], "End": [1050, 10_000]})
L & df
# -> TypeError: &, -, | and ^ take a Loci, a Pairs, a Genes, a join (a @ b), a gb.Block, a Locus or a region string, not DataFrame; build a table with Loci.read / Loci.from_frame / Loci.from_records
hits = L & gb.Loci.from_frame(df)
hits.to_records(), hits["name"]       # rows of L come back whole, with their columns
# -> ([('chr1', 900, 1100, '+'), ('chr2', 500, 600, '+'), ('chr2', 5000, 5100, '+')], array(['p1', 'p6', 'p7'], dtype=object))
```

{: .note }
Column names are lenient on the way in and strict inside: once a frame is a
`Loci`, the columns are `codes`, `starts`, `ends`, `strands` and nothing else
is consulted.

## One Assembly, re-coded on contact
{: .sec-green }

Tables made from one another hold the same `Assembly` object, so their codes
compare directly. Two tables read separately hold two `Assembly` objects. A call
between them (`&`, `-`, `|`, `^`, `overlap_pairs`, `count_overlaps`,
`coverage`, `subtract`, `nearest`, `equals`, ...) first runs the **naming
check**, then re-codes the other table onto `self.assembly` through a lookup
table with one entry per chromosome (O(n)), adding the names `self.assembly`
has not seen.

The naming check is one rule wherever two sets of chromosome names meet.
That covers two tables, a table and a region, a reader given an `assembly=`, a
FASTA, a `chrom_sizes` and the bigWig reads of `Genes`. A naming-style
mismatch (`chr1` against `1`, `chrM` against `MT`) raises `ValueError` naming
both styles and the fix,
`rename_chroms(mapping)`, before any name is added. Under one style, rows on
chromosomes outside a known chromosome list (a file's names, a `chrom_sizes`,
or the sizes `self.assembly` holds) give one `UserWarning` with their count, and
the call goes on.

```python
a = gb.Loci.read("peaks.bed")
b = gb.Loci.from_records(["chr2:400-700", "chrX:1-2"])
a.assembly.names, b.assembly.names
# -> (['chr1', 'chr2'], ['chr2', 'chrX'])
(a & b).to_records(), a.assembly.names
# -> ([('chr2', 500, 600, '+')], ['chr1', 'chr2', 'chrX'])
a & gb.Loci.from_records(["2:400-700"])
# -> ValueError: chromosome names in another naming style: Ensembl style (2) against UCSC style (chr2); rename them first with Loci.rename_chroms({'2': 'chr2'})
```

**Two-table calls on separate Assembly objects stay fast.** Tables on one `Assembly`
skip the check (`o.assembly is self.assembly`). Otherwise the names checked are
the distinct codes of the rows, one `np.bincount`. The re-coded copy of the
other table is kept on that table together with what it holds for interval
work, so a second call between the same two tables costs what a call on one
`Assembly` costs. Passing one `assembly=` to several readers skips even the first
re-coding.

## Set algebra keeps whole rows
{: .sec-green }

<figure class="gb-fig"><div class="gb-fig-body">
{% include diagrams/loci-setops.svg %}
</div><figcaption>
<strong>Operators filter rows; they do not cut intervals.</strong> <code>A &amp; B</code> keeps every row of A that touches B (like <code>bedtools intersect -u</code>), <code>A − B</code> keeps the rest, and <code>merge()</code> fuses overlapping or book-ended intervals after sorting. A row comes back with its own columns, so the result still indexes any table keyed on A.
</figcaption></figure>

| Expression | Result |
|---|---|
| `A & B`, `A.overlaps(B)` | rows of A overlapping at least one row of B |
| `A - B`, `A.difference(B)` | rows of A overlapping nothing in B |
| `A \| B`, `A.union(B)` | rows of A, then the rows of B that overlap no row of A: each site once; the columns both sides have are kept |
| `A + B` | every row of both, an identical interval once (follow with `.merge()` to fuse) |
| `A ^ B` | `(A - B) \| (B - A)` |
| `A.overlap_any(B)` | boolean mask over A |
| `A.overlap_pairs(B)` | `(rows of A, rows of B)` for every overlapping pair, sorted |
| `A.count_overlaps(B)`, `A.coverage(B)` | per row of A: the number of overlapping rows of B, the bases B covers |
| `A.subtract(B)`, `A.complement()` | the bases of A that B does not cover; the bases no row of A covers |
| `A.nearest(B)` | `(row in B, distance)` per row of A; overlaps are 0, book-ended are 0, nothing on the chromosome is `(-1, -1)` |
| `A.slop(n)`, `A.resize(w)` | every row widened by `n` bp, or a `w` bp window around its centre, clipped at 0 and at the chromosome size |
| `A.sort()`, `A.merge()` | genome order; fused overlapping / book-ended rows, strand of the first |
| `A.overlaps(region)`, `A.overlap_rows(region)` | one window: the rows (or row numbers) it touches |

Two intervals overlap when they share a chromosome and `s1 < e2 and s2 < e1`.
A zero-length interval `[p, p)` is the point between two bases and overlaps
`[s, e)` exactly when `s < p < e`. This is the one overlap definition of the
library: every kernel, `Locus.overlaps` and the counts follow it, so
`count_overlaps` of a row equals its number of pairs. Strand is ignored.
`overlaps`, `overlap_any`, `overlap_rows` and `difference` also take
`mode="center"` or `mode="fraction"` with `min_fraction=`.

```python
other = gb.Loci.from_records([("chr1", 1000, 1050), "chr2:0-10,000"])
L.overlap_pairs(other)
# -> (array([0, 5, 6]), array([0, 1, 1]))
L.nearest(other)
# -> (array([0, 0, 0, 0, 0, 1, 1]), array([   0,  850, 3850, 8900, 9850,    0,    0]))
```

## The numpy kernels
{: .sec-green }

Interval work runs in `genomeblocks._intervals`: numpy, plus two linear
passes from scipy, with no per-chromosome or per-interval Python loop and no
data handed to another library.

**The genome axis.** Every position is placed on one axis,
`assembly.rank[code] × 2⁴⁰ + position`, so each chromosome follows the
previous one in `sort` order and positions (below 2⁴⁰, about 1.1 Tb) never
reach the next chromosome. Overlap questions become sorted searches on that
axis. For a row `x` of one table against the rows `y` of the other in start
order, three ranks answer them, each one `np.searchsorted`:
`e = #(y.end ≤ x.start)`, `a = #(y.start < x.start)` and
`b = #(y.start < x.end)`.

**What a table keeps.** For interval work a `Loci` keeps, built on first use
like its other caches:

- its **start order**, the rows by (chromosome rank, start, end), when it is
  not already sorted (one sort of a packed key, stable, so rows with the same
  start and end keep their row order);
- its starts and ends on the genome axis, in start order;
- whether it is **nested**: whether, in start order, some row ends before an
  earlier row ends. Peaks from one caller, bins, fixed-width windows and
  merged blocks are not nested; gene bodies and transcripts are;
- its **layers**, after the first call that reads them.

The coordinate arrays are read-only, so none of this goes stale. The axis
positions are recomputed when the `Assembly` has gained names (ranks can
shift); the order, nesting and layers cannot change. The constructor keeps
the start order it computed for the one-interval-one-row check, and `sort`
hands everything to its result, so neither pays for it twice. Pickling drops
it all.

**Layers.** A table's rows are split once into layers. Layer 0 holds the
rows that, in start order, end at or after every earlier row; layer 1 applies
the same rule to the rows left; and so on for four layers, with rows nested
deeper kept in a remainder block. A table that is not nested has one layer.
Inside a layer starts and ends both ascend, so the rows overlapping `[s, e)`
are one run of the layer, `[#(ends ≤ s), #(starts < e))`: two bisects and no
filter, and the run is the half-open rule itself, zero-length rows included.
Every row of layer k + 1 lies inside a row of layer k, so a lookup stops at
the first layer with no hit; the remainder block is scanned from the first
row whose running maximum of ends passes `s`, with a filter.

| Kernel | How |
|---|---|
| `overlap_pairs` | The **rank kernel**, in one of two forms. *Runs on layers:* the rows of one table ask, and the other table is read as one run per layer and asking row; used when the table read has one layer, or is nested and has at least 8 times the rows of the asking table. *Two cases:* a pair overlaps exactly when the row that starts later starts inside the other, so the pairs where `y` starts inside `x` are ranks `[a, b)`, and the pairs where `x` starts inside `y` are found from `y`'s side and regrouped by one counting pass (scipy's CSR → CSC conversion, linear, no comparison sort). The kernel takes the cheaper form for the two table sizes. No candidate is a non-overlap, nothing depends on the longest row, and the number of pairs of each row (`b − e`) is known before a pair is written. The result is sorted by `(self row, other row)`; tables in genome order need no extra sort. |
| `overlap_any`, `&`, `-`, `^` | The other table sorted by start with a running maximum of its ends: a row `[s, e)` overlaps when the largest end among rows starting before `e` exceeds `s`. Works for rows of any length. `mode="fraction"` lists pairs. |
| `count_overlaps` | `b − e` per row, two bisects and no pairs; a zero-length row `[p, p)` adds back the zero-length rows of the other table at `p`, so the count is the number of pairs. |
| `coverage`, `subtract`, `complement` | The other table merged into disjoint blocks, then `searchsorted` against the blocks. |
| `merge` | Sort by start, running maximum of ends; a new block starts where a start exceeds the running maximum, so book-ended rows fuse. |
| `nearest` | No pairs listed. Over the other table by (chromosome, start, row) with `run_max` the running maximum of ends: `i = searchsorted(run_max, q.s, "right")` and `k0 = searchsorted(starts, q.s, "left")`. If `i < k0`, row `i` overlaps; else the first row that starts inside the query does (a zero-length row at `q.s` is not an overlap); else the left neighbour (largest end at or before the start) and the right neighbour (lowest start at or after the end) decide, the left one on a tie. |
| `sort`, `is_sorted`, duplicate check | One `np.lexsort` (or a packed-key sort) over `(rank, start, end, strand)`. |

## Single-region lookups
{: .sec-green }

`Genes.overlaps`, `Pairs.overlaps` and `L.overlaps(region)` ask for one
window at a time. That goes through the same kept layers as
`overlap_pairs`: per layer two bisects, stopping at the first
layer without a hit, so a lookup costs O(log n + k) for k hits and the layers
are built once per table. A region's chromosome is looked up by name and is
not added to the table's `Assembly`.

<figure class="gb-fig"><div class="gb-fig-body">
{% include diagrams/loci-index.svg %}
</div><figcaption>
<strong>One run per layer, two bisects each.</strong> A <code>Loci</code> keeps, from its first interval call on, its start order, its starts and ends on the genome axis, whether it is nested, and its layers. This nested table splits into three layers: layer 0 holds the rows that end at or after every earlier row, and each row of layer 1 lies inside a row of layer 0, as each row of layer 2 lies inside one of layer 1. Inside a layer starts and ends both ascend, so the rows overlapping <code>[s, e)</code> are the run <code>[#(ends ≤ s), #(starts &lt; e))</code>: row 3 in layer 0 and row 6 in layer 1. Row 4 ends at <code>s</code>, so it is not in the run. Layer 2 has an empty run and the lookup stops there. <code>overlap_rows</code> returns the rows of the runs in ascending order.
</figcaption></figure>

```python
L.overlap_rows("chr1:1,000-2,000")
# -> array([0, 1])
L.overlaps(gb.Locus("chr2", 0, 550)).to_records()
# -> [('chr2', 500, 600, '+')]
U = gb.Loci.tile_genome("genome.chrom.sizes", 5000)
[L.overlap_rows(t).tolist() for t in U]        # one lookup per row of another table
# -> [[0, 1, 2], [2, 3], [3, 4], [], [5], [6]]
```

Adding or replacing a column (`L["score"] = ...`) keeps everything the table
keeps for interval work: only the coordinates matter to it, and they cannot
change.

## Out: converters and protocols
{: .sec-green }

Every `Loci` converts back out, and the protocols other libraries look for are
there, so polars, pyarrow, DuckDB, pandas, seaborn, plotly and altair take the
object as it is.

| Call | Gives | Copies? |
|---|---|---|
| `to_arrow()` | pyarrow Table: `chrom` and `strand` as dictionary arrays, `start` / `end` int64, then `cols` | `start` / `end` and numeric columns are wrapped, not copied; object columns are converted |
| `to_polars()` | polars DataFrame, through Arrow | numeric columns not copied |
| `to_pandas(uid=False)` | DataFrame with categorical `chrom` / `strand` (bioframe's column names) | yes |
| `to_numpy()`, `to_records()` | a structured array, a list of tuples | yes |
| `to_bed(path)`, `to_fasta(path, fasta)` | BED6, FASTA files | file |
| `save(path)` / `Loci.load(path)` | parquet via Arrow, read back on any `Assembly` | file |

```python
import polars as pl, pyarrow as pa, duckdb

pl.DataFrame(L).shape                 # __arrow_c_stream__
# -> (7, 6)
pa.table(L).schema.field("chrom").type
# -> DictionaryType(dictionary<values=string, indices=int32, ordered=0>)
duckdb.sql("select chrom, count(*) n from L group by chrom order by chrom").fetchall()
# -> [('chr1', 5), ('chr2', 2)]
L.save("peaks.parquet"); gb.Loci.load("peaks.parquet").equals(L, cols=True)
# -> True
```

`_table.TableMixin` derives `__arrow_c_stream__`, `__dataframe__`,
`__narwhals_dataframe__`, `to_polars` and `shape` from `to_arrow()` alone, so
`Genes` and `Pairs` get the same protocols by implementing one method. Each
call builds a new Arrow table; nothing is cached. `__narwhals_dataframe__` is what makes
altair accept the object, since altair cannot consume interchange-only
objects.

## Costs
{: .sec-green }

- **Reading:** `Loci.read` parses the file with polars, encodes chromosome
  names once per distinct name, checks coordinates and duplicates with one
  lexsort, and sorts once.
- **`A & B`:** a sort of B by start (kept with B) plus `searchsorted` passes
  over A, all in numpy; nothing is copied for the mask, and `take` copies only
  the kept rows.
- **Pair listing:** proportional to the rows plus the pairs written, whatever
  the longest row; one extra sort of the pairs only when the other table is
  not in genome order.
- **Single-region lookups:** one layer build per table, then O(log n + k) per
  window.
- **Memory:** 21 bytes per interval for the four columns (`4 + 8 + 8 + 1`),
  plus the extra columns and, once built, what the table keeps for interval
  work: two int64 axis columns (16 bytes per row), the start order (8 more)
  when the table is not in genome order, and the layers when read.
- **Converters:** Arrow and polars share the numeric buffers; pandas builds
  two categoricals.

Measured numbers are on the [Benchmarks]({{ '/benchmarks/' | relative_url }}) page.

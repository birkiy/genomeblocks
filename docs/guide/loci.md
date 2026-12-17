---
title: Loci
parent: User Guide
layout: default
nav_order: 1
---

# Loci
{: .no_toc }

`Loci` is the table at the heart of `genomeblocks`: genomic intervals as
read-only numpy columns, one row per interval, with set algebra, merge,
nearest and single-region lookups on the package's numpy kernels, and
readers and writers for the frame libraries of the field.
{: .fs-5 .fw-300 }

## Table of contents
{: .no_toc .text-delta }

1. TOC
{:toc}

---

## What it is
{: .sec-green }

A `Loci` holds one interval per row in four aligned numpy arrays plus any number
of extra columns:

| Column | Array | dtype | Meaning |
|---|---|---|---|
| `chrom` | `L.codes` | int32 | chromosome *code* into `L.assembly` (`L.chroms` decodes to names) |
| `start` | `L.starts` | int64 | 0-based start |
| `end` | `L.ends` | int64 | end, exclusive |
| `strand` | `L.strands` | int8 | 0 `.`, 1 `+`, 2 `-` (`L.strand` gives the symbols) |
| anything else | `L.cols[name]` or `L[name]` | any | `name`, `score`, `signalValue`, a label you add, ... |

Every table is 0-based, half-open: `[start, end)` covers `end - start` bases,
and two intervals overlap when `s1 < e2 and s2 < e1`. A BED file is read as it
is; a GTF is shifted by one on the way in ([Genes]({{ '/guide/genes/' | relative_url }})).

<figure class="gb-fig"><div class="gb-fig-body">
{% include diagrams/loci-halfopen.svg %}
</div><figcaption>
<strong>Half-open coordinates make lengths and overlaps plain arithmetic.</strong> <code>[3, 7)</code> covers bases 3–6, so its length is <code>end − start = 4</code>. <code>[7, 10)</code> starts exactly where it ends: 3 &lt; 10 holds but 7 &lt; 7 does not, so the two do not overlap. <code>[5, 9)</code> shares bases 5 and 6 with it because both <code>s1 &lt; e2</code> and <code>s2 &lt; e1</code> hold. <code>[5, 5)</code> has no bases — it is the point between bases 4 and 5 — and lies inside <code>[3, 7)</code> because 3 &lt; 5 &lt; 7. A GTF row's 1-based start 4 is stored as 3; its end stays 7.
</figcaption></figure>

Three rules hold for every `Loci`:

- **One interval, one row.** A table holds each `(chrom, start, end, strand)`
  once, so a uid names exactly one row. Readers refuse a file or frame that
  repeats an interval, unless you pass `on_duplicate="first"`.
- **Read-only arrays.** Coordinates and columns are never edited in place.
  You add or replace a column (`L["x"] = values`) or build a new table
  (`slop`, `resize`, a new `Loci` from new arrays).
- **The row number is the join key.** An annotation vector, the values
  `L.measure` returns, or any other array
  computed from a `Loci` has one row per interval, in this order. Selecting
  rows (`L[mask]`, `L.take(rows)`) gives a new table whose rows line up with
  `mask` / `rows`, so you subset the other arrays the same way.

<figure class="gb-fig"><div class="gb-fig-body">
{% include diagrams/columnar-rows.svg %}
</div><figcaption>
<strong>The row number is the join key.</strong> Every array you build from a <code>Loci</code> has one entry per row, in this order. That holds for the labels of <code>genes.labels</code>, the genes of <code>genes.nearest</code> and the values of <code>L.measure</code>. A join (<code>a @ b</code>) holds pairs of row numbers, not uids. Subset the arrays together, so <code>L[mask]</code> and <code>values[mask]</code> keep lining up and <code>values[i]</code> is always locus <code>L[i]</code>. A <code>Genes</code> works the same way. Its record tables (<code>genes</code>, <code>transcripts</code>, <code>links</code>) hold row numbers into its interval tables (<code>spans</code>, <code>tss</code>, <code>features</code>).
</figcaption></figure>

Each `Loci` has an [`Assembly`]({{ '/concepts/' | relative_url }}) mapping
chromosome names to codes. Tables derived from one another share it; two tables
read separately each have their own, and an operation between them re-codes
the second onto the first (an O(n) lookup, done once per pair of tables). Pass
`assembly=` to several readers to share one from the start.

```python
import numpy as np
import genomeblocks as gb

peaks = gb.Loci.read("peaks.bed", keep=True)
peaks
# -> Loci(n=7, chroms=2, sorted, cols=[name, score])
peaks.shape, peaks.columns
# -> ((7, 6), ['chrom', 'start', 'end', 'strand', 'name', 'score'])
peaks.codes, peaks.starts[:3], peaks.strands[:3]
# -> (array([0, 0, 0, 0, 0, 1, 1], dtype=int32), array([ 900, 1900, 4900]), array([1, 2, 1], dtype=int8))
peaks.assembly
# -> Assembly(2 chroms: chr1, chr2)
```

A `Loci` behaves like a DataFrame — `len`, `shape`, `columns`, `head()`,
`tail()`, `describe()`, `L['score']` — and it speaks the Arrow C stream,
dataframe interchange and narwhals protocols, so `pl.DataFrame(L)`,
`pa.table(L)`, `duckdb.sql("select * from L")`, seaborn, plotly and altair
take it as it is. In a notebook it renders as an HTML table.

---

## Building one
{: .sec-green }

### From a BED-like file: `Loci.read`

```python
peaks = gb.Loci.read("peaks.bed")                 # chrom, start, end, strand only
peaks = gb.Loci.read("peaks.bed", keep=True)      # plus name, score (every standard column)
atac  = gb.Loci.read("atac.narrowPeak", keep=["signalValue", "peak"])
atac.columns
# -> ['chrom', 'start', 'end', 'strand', 'signalValue', 'peak']
atac  = gb.Loci.read("atac.narrowPeak", keep={"signalValue": "signal", "peak": "summit"})
atac.columns
# -> ['chrom', 'start', 'end', 'strand', 'signal', 'summit']
```

A mapping given as `keep=` keeps its keys and names each column by its value, so a column gets a new name as the file is read. A string keeps the one column of that name, so `keep="name"` reads like `keep=["name"]`.

A name the file does not have raises `ValueError` and lists the columns the file can keep. Nothing is dropped silently, in a list, a string or a mapping. A mapping also raises when two columns get the same new name, or when a new name is `chrom`, `start`, `end` or `strand`.

| arg | default | meaning |
|---|---|---|
| `keep` | `False` | `True` keeps every standard column under its usual name (`name`, `score`, `signalValue`, `pValue`, `qValue`, `peak` for narrowPeak; `thickStart` ... `blockStarts` for BED12; `value` for bedGraph; `col11` ... beyond); a list keeps those, a string keeps one and a mapping renames the ones it keeps. A name the file lacks raises `ValueError`. For a VCF see [below](#bedgraph-and-vcf). |
| `sort` | `True` | sort into genome order (natural chromosome order, then start, end, strand) |
| `assembly` | `None` | an `Assembly` to code chromosomes on (shared with other tables) |
| `on_duplicate` | `"raise"` | a repeated interval raises `ValueError`; `"first"` keeps the first row of each interval |

`.gz` files are fine. Leading blank lines and lines starting with `#`,
`track` or `browser` are skipped; a column-name header line raises. Coordinates
and strand are always read; column 6 is the strand when present. narrowPeak /
broadPeak columns are typed (`peak` int, `signalValue` float). A row with
`end < start` or `start < 0` raises `ValueError` naming the file and the row.

```python
summits = gb.Loci(atac.codes, atac.starts + atac["summit"], atac.starts + atac["summit"] + 1,
                  assembly=atac.assembly)             # 1-bp summits, same rows
summits.to_records()[:2]
# -> [('chr1', 1000, 1001, '.'), ('chr1', 2000, 2001, '.')]
```

{: .note }
> `Loci.read` is for intervals. A `.gtf` / `.gff3` raises *"use Genes.read()"*
> and a `.bedpe` raises *"use Pairs.read()"* — see
> [Genes]({{ '/guide/genes/' | relative_url }}) and [BEDPE]({{ '/guide/bedpe/' | relative_url }}).

### bedGraph and VCF

`Loci.read` also reads bedGraph and VCF files, plain or gzipped. The
extension decides the format.

A bedGraph (`.bedGraph` or `.bdg`) holds one value per interval in column 4.
`keep=True` keeps it as the float column `value`.

```python
from pathlib import Path
Path("cpgs.bedGraph").write_text("track type=bedGraph name=cpg\n"
                                 "chr1\t1000\t1001\t0.85\n"
                                 "chr1\t1060\t1061\t0.10\n"
                                 "chr2\t540\t541\t1.0\n")
cpgs = gb.Loci.read("cpgs.bedGraph", keep=True)
cpgs, cpgs["value"]
# -> (Loci(n=3, chroms=2, sorted, cols=[value]), array([0.85, 0.1 , 1.  ]))
```

A VCF (`.vcf`, `.vcf.gz` or `.vcf.bgz`) gives one row per record. The row is
the one base at POS, so `start = POS - 1` and `end = POS` whatever the length
of REF. A deletion sits at its first base. A multi-allelic record stays one
row, and its `alt` reads `"T,G"`.

`keep=` names the columns to keep. They are `id`, `ref`, `alt`, `qual` and
`filter`, and the INFO keys as the file spells them. `keep=True` keeps the
five fixed columns and every INFO key the header declares. A mapping takes
the same names as keys and renames them, as in
`keep={"id": "rsid", "P": "pvalue"}`. The `##INFO`
header types each key. A key declared `Number=1` reads as int or float when
its `Type` says so, a `Flag` reads as bool, and any other declared key reads
as text. A `.` and a key that a record lacks are missing values. FORMAT and
the sample columns are not read. The
[Loci API]({{ '/api/loci/' | relative_url }}#construction) lists every rule,
undeclared keys included.

```python
Path("gwas.vcf").write_text(
    "##fileformat=VCFv4.2\n"
    '##INFO=<ID=P,Number=1,Type=Float,Description="p-value">\n'
    '##INFO=<ID=GENE,Number=1,Type=String,Description="nearest gene">\n'
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
    "chr1\t1001\trs1\tA\tG\t50\tPASS\tP=3e-9;GENE=GENE_A\n"
    "chr1\t2051\trs2\tACT\tA\t.\tPASS\tP=0.2\n"
    "chr1\t10501\trs3\tC\tT,G\t99\tq10\tP=1e-12\n"
    "chr2\t521\t.\tG\tA\t20\tPASS\tP=4e-8;GENE=GENE_C\n")
gwas = gb.Loci.read("gwas.vcf", keep=["id", "alt", "P", "GENE"])
gwas.to_pandas()
# ->   chrom  start    end strand    id  alt             P    GENE
# -> 0  chr1   1000   1001      .   rs1    G  3.000000e-09  GENE_A
# -> 1  chr1   2050   2051      .   rs2    A  2.000000e-01    None
# -> 2  chr1  10500  10501      .   rs3  T,G  1.000000e-12    None
# -> 3  chr2    520    521      .  None    A  4.000000e-08  GENE_C
gwas.lengths, gwas["P"].dtype                    # one base per record, P typed by the header
# -> (array([1, 1, 1, 1]), dtype('float64'))
```

Two records at one position repeat an interval. They raise unless you pass
`on_duplicate="first"`, which keeps the first record.

```python
Path("twice.vcf").write_text("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
                             "chr1\t1001\trs1\tA\tG\t.\t.\t.\n"
                             "chr1\t1001\trs9\tA\tT\t.\t.\t.\n")
gb.Loci.read("twice.vcf")
# -> ValueError: twice.vcf: 1 row repeats an earlier interval; the first is chr1:1000-1001(.) (row 1). A Loci holds each interval once: pass on_duplicate='first' to keep the first row of each interval. Variants.read reads every record, those at one position too
gb.Loci.read("twice.vcf", keep=["id"], on_duplicate="first")["id"]
# -> array(['rs1'], dtype=object)
```

### From a frame: `Loci.from_frame`

Any pandas, polars (eager or lazy), pyarrow, bioframe or PyRanges frame, a dict
of columns or a structured array. Columns are found by name, case-insensitive:
`chrom` / `chromosome` / `chr` / `seqnames` / `Chromosome` / `#chrom`;
`start` / `Start` / `chromStart` / `begin`; `end` / `End` / `chromEnd` / `stop`;
`strand` / `Strand`. A header-less frame whose first three columns are text,
int, int is read by position. Row order is kept.

```python
import pandas as pd, polars as pl

df = pd.DataFrame({"Chromosome": ["chr1", "chr1", "chr2"], "Start": [100, 400, 50],
                   "End": [200, 450, 90], "score": [1.5, 2.0, 0.5]})
L = gb.Loci.from_frame(df)
L
# -> Loci(n=3, chroms=2, cols=[score])
gb.Loci.from_frame(pl.DataFrame({"chrom": ["chr1"], "start": [5], "end": [9], "strand": ["-"]}).lazy()).to_records()
# -> [('chr1', 5, 9, '-')]
```

`chrom=`, `start=`, `end=`, `strand=` name the columns when the names are
unusual; `keep=` works as in `read` (default `True` here). A frame without
recognisable columns raises an error that lists the accepted spellings.
Missing values in `chrom`, `start` or `end` raise too — drop or fill those
rows first.

`from_pandas`, `from_polars`, `from_arrow`, `from_bioframe` are the same
function; `from_pyranges`, `from_bedtool` and `from_anndata` (the regions of
`adata.var`, from columns or from `chr1:100-200` names) complete the set.

### From records, uids and regions

`Loci.from_records(items)` builds a table from `Locus` objects,
`(chrom, start, end[, strand])` tuples, region strings or uids, in order;
`Loci.from_uids(uids)` reads `chrom:start-end(strand)` strings; `Loci.load(path)`
reads a parquet written by `save`.

```python
gb.Loci.from_records([("chr1", 5, 15, "+"), "chr2:100-200", gb.Locus("chr1", 50, 60)]).uid
# -> array(['chr1:5-15(+)', 'chr2:100-200(.)', 'chr1:50-60(.)'], dtype=object)
gb.Loci.from_records(["chr1:5-15", "chr1:5-15"])
# -> ValueError: 1 row repeats an earlier interval; the first is chr1:5-15(.) (row 1). A Loci holds each interval once: pass on_duplicate='first' to keep the first row of each interval
gb.Loci.from_records(["chr1:5-15", "chr1:5-15"], on_duplicate="first").to_records()
# -> [('chr1', 5, 15, '.')]
```

Functions that take a set of intervals take a `Loci`, and raise `TypeError`
for anything else, naming these readers. Build the table once with the
reader that fits your input, then pass it on.

```python
peaks & df
# -> TypeError: &, -, | and ^ take a Loci, a Pairs, a Genes, a join (a @ b), a gb.Block, a Locus or a region string, not DataFrame; build a table with Loci.read / Loci.from_frame / Loci.from_records
peaks.overlap_any(gb.Loci.from_frame(df).slop(500))
# -> array([ True, False, False, False, False,  True, False])
```

---

## Rows, columns and indexing
{: .sec-green }

`L[i]` is a `LocusView`: a read-only `Locus` (`chrom`, `start`, `end`,
`strand`, `uid`, `length`, `center`, `overlaps`, `distance_to`) whose fields
read the columns. Nothing is copied, and extra columns are one attribute away.

```python
peaks = gb.Loci.read("peaks.bed", keep=True)
peaks[0]
# -> Locus[0](chr1:900-1100(+))
peaks[0].chrom, peaks[0].start, peaks[0].name, peaks[0].score, peaks[0].row
# -> ('chr1', 900, 'p1', 10.0, 0)
for l in peaks.head(2):
    print(l.uid, l.length, l.center)
# -> chr1:900-1100(+) 200 1000
# -> chr1:1900-2100(-) 200 2000
```

`L[key]` dispatches on the key:

| Key | Returns |
|---|---|
| `L[3]` | the row as a `LocusView` |
| `L['start']`, `L['score']` | the column as a numpy array (`chrom` / `start` / `end` / `strand` or any extra column) |
| `L['chr1:900-1100(+)']` | the row with that uid |
| `L[['chr2:500-600(+)', 'chr1:900-1100(+)']]` | those rows, in that order, as a `Loci` |
| `L[mask]`, `L[[0, 2]]`, `L[1:3]` | a new `Loci` of those rows (`L.take(idx)` does the same); a repeated row raises `ValueError` |

```python
peaks["start"][:3], peaks["name"][:3]
# -> (array([ 900, 1900, 4900]), array(['p1', 'p2', 'p3'], dtype=object))
peaks[peaks["score"] > 40].to_records()
# -> [('chr1', 10900, 11100, '-'), ('chr2', 500, 600, '+'), ('chr2', 5000, 5100, '+')]
peaks[["chr2:500-600(+)", "chr1:900-1100(+)"]].to_records()
# -> [('chr2', 500, 600, '+'), ('chr1', 900, 1100, '+')]
"chr1:900-1100(+)" in peaks, peaks.row("chr1:900-1100(+)")
# -> (True, 0)
```

`L['name'] = values` adds or replaces a column: one value per row, or a scalar
broadcast to every row. The arrays a table holds are read-only, so compute a
new array and assign it; writing into a column (`L['score'][0] = 1`) raises
`ValueError: assignment destination is read-only`. Coordinates cannot be
assigned — build a new `Loci` (with `slop`, `resize`, or from the arrays)
instead.

```python
peaks["log_score"] = np.log10(peaks["score"])
peaks["set"] = "atac"
peaks.columns
# -> ['chrom', 'start', 'end', 'strand', 'name', 'score', 'log_score', 'set']
peaks["score"][0] = 1.0
# -> ValueError: assignment destination is read-only
```

Derived columns are properties: `L.chroms` (names), `L.strand` (symbols),
`L.centers`, `L.lengths`, `L.uid` (`chrom:start-end(strand)`, built once),
`L.names` (`chrom:start-end`, the scATAC region name), `L.uids` (`{uid: row}`).

`head(n)`, `tail(n)` return a `Loci`; `describe()` a one-column summary:

```python
peaks.describe()
# ->                              value
# -> rows                             7
# -> chromosomes                      2
# -> bases covered (merged)        1100
# -> length min                     100
# -> length 25%                   100.0
# -> length median                200.0
# -> length 75%                   200.0
# -> length max                     200
# -> length mean             157.142857
# -> strand + / - / .         4 / 2 / 1
# -> genome-sorted                 True
```

---

## Set algebra
{: .sec-green }

The operators work on **overlap**: a row of `a` is kept when it overlaps at
least one row of `b` under the half-open rule (`s1 < e2 and s2 < e1`, same
chromosome). Book-ended intervals (`[100, 200)` and `[200, 300)`) do not
overlap. Rows come back whole, in their original order, with their columns.
Strand is ignored.

<figure class="gb-fig"><div class="gb-fig-body">
{% include diagrams/loci-setops.svg %}
</div><figcaption>
<strong>Set operators keep whole rows.</strong> <code>a &amp; b</code> keeps each row of <code>a</code> that touches any row of <code>b</code>; <code>a - b</code> keeps the rest. Neither clips, splits or reorders an interval, so a mask over <code>a</code> (<code>a.overlap_any(b)</code>) gives the same rows. <code>(a + b).merge()</code> is the one call here that changes coordinates: overlapping or book-ended rows fuse into one.
</figcaption></figure>

```python
a = gb.Loci.from_records([("chr1", 100, 200), ("chr1", 300, 400), ("chr1", 500, 600), ("chr2", 0, 100)])
b = gb.Loci.from_records([("chr1", 200, 300), ("chr1", 350, 360), ("chr2", 50, 60)])

(a & b).to_records()        # rows of a that overlap b          (bedtools intersect -u)
# -> [('chr1', 300, 400, '.'), ('chr2', 0, 100, '.')]
(a - b).to_records()        # rows of a that overlap nothing in b (bedtools intersect -v)
# -> [('chr1', 100, 200, '.'), ('chr1', 500, 600, '.')]
(a | b).to_records()        # union: every row of a, then the rows of b that overlap no row of a
# -> [('chr1', 100, 200, '.'), ('chr1', 300, 400, '.'), ('chr1', 500, 600, '.'), ('chr2', 0, 100, '.'), ('chr1', 200, 300, '.')]
(a ^ b).to_records()        # (a - b), then (b - a)
# -> [('chr1', 100, 200, '.'), ('chr1', 500, 600, '.'), ('chr1', 200, 300, '.')]
(a + b).to_records()        # every row of both
# -> [('chr1', 100, 200, '.'), ('chr1', 300, 400, '.'), ('chr1', 500, 600, '.'), ('chr2', 0, 100, '.'), ('chr1', 200, 300, '.'), ('chr1', 350, 360, '.'), ('chr2', 50, 60, '.')]
```

| Operator | Method | Meaning |
|---|---|---|
| `a & b` | `a.overlaps(b)` | rows of `a` overlapping any row of `b` |
| `a - b` | `a.difference(b)` | rows of `a` overlapping no row of `b` |
| `a | b` | `a.union(b)` | union of sites: the rows of `a`, then the rows of `b` that overlap no row of `a`, so each site appears once; the columns of both are kept, NaN where a side lacks one |
| `a + b` | | every row of `a`, then every row of `b`: an interval on both sides appears once (with `a`'s values); the columns of both are kept, NaN where a side lacks one; `merge()` fuses overlapping rows |
| `a ^ b` | | rows of either set that do not overlap the other |

Two calls return arrays instead of a table:

```python
a.overlap_any(b)            # bool per row of a
# -> array([False,  True, False,  True])
a.overlap_pairs(b)          # (rows of a, rows of b) for every overlapping pair, sorted
# -> (array([1, 3]), array([1, 2]))
```

`overlap_pairs` is what you want when one row can hit several;
`overlap_any` is the mask behind `&` and `-`.

### Overlap rules

`overlaps`, `overlap_any`, `overlap_rows` and `difference` take `mode=`:
`"any"` (the default, at least one shared base), `"center"` (the row's centre
lies in an interval of the query) or `"fraction"` with `min_fraction=` (one
interval of the query covers at least that fraction of the row, as bedtools
`intersect -f`). The operators `&` and `-` use `"any"`. To widen the query,
`slop` it first.

```python
c = gb.Loci.from_records([("chr1", 0, 100), ("chr1", 180, 260)])
q = gb.Loci.from_records([("chr1", 40, 200)])
c.overlap_any(q), c.overlap_any(q, mode="center"), c.overlap_any(q, mode="fraction", min_fraction=0.5)
# -> (array([ True,  True]), array([ True, False]), array([ True, False]))
c.overlap_any(q.slop(100), mode="center")
# -> array([ True,  True])
```

A zero-length row `[p, p)` is the point between two bases. It overlaps
`[s, e)` only when `s < p < e`, so a point at the edge of an interval, or two
points at the same place, do not overlap. Under `"center"` its centre is `p`,
and it is in `[s, e)` when `s <= p < e`.

```python
pts = gb.Loci.from_records([("chr1", 100, 100), ("chr1", 150, 150)])
pts.overlap_any(gb.Loci.from_records([("chr1", 100, 200)])), pts.overlap_rows("chr1:100-200", mode="center")
# -> (array([False,  True]), array([0, 1]))
```

### Counts, covered bases, subtract, complement

These work on bases rather than whole rows (bedtools `intersect -c`,
`coverage`, `subtract`, `complement`):

```python
a.count_overlaps(b)         # rows of b overlapping each row of a
# -> array([0, 1, 0, 1])
a.coverage(b)               # bases of each row of a that b covers (b's overlaps counted once)
# -> array([ 0, 10,  0, 10])
a.subtract(b).to_records()  # each row of a minus the bases b covers: a cut row becomes its pieces
# -> [('chr1', 100, 200, '.'), ('chr1', 300, 350, '.'), ('chr1', 360, 400, '.'), ('chr1', 500, 600, '.'), ('chr2', 0, 50, '.'), ('chr2', 60, 100, '.')]
a.complement({"chr1": 1000, "chr2": 200}).to_records()    # the genome a does not cover
# -> [('chr1', 0, 100, '.'), ('chr1', 200, 300, '.'), ('chr1', 400, 500, '.'), ('chr1', 600, 1000, '.'), ('chr2', 100, 200, '.')]
```

`subtract` keeps each piece's strand and columns and adds `source_row` (the row
of `a` it came from); `a - b` (`difference`) is different: it drops the rows of
`a` that touch `b` and keeps the others whole. `complement` takes the
chromosome sizes from its argument (`chrom_sizes=`) or from the Assembly. All
four run on the genome axis with a few sorted searches, whatever the number of
rows; [Benchmarks]({{ '/benchmarks/' | relative_url }}) has the timings.

---

## slop, resize, sort, merge
{: .sec-green }

```python
a.slop(50).to_records()                    # ± n bp on each side, clipped at 0
# -> [('chr1', 50, 250, '.'), ('chr1', 250, 450, '.'), ('chr1', 450, 650, '.'), ('chr2', 0, 150, '.')]
a.resize(20).to_records()                  # a 20 bp window around each centre
# -> [('chr1', 140, 160, '.'), ('chr1', 340, 360, '.'), ('chr1', 540, 560, '.'), ('chr2', 40, 60, '.')]

u = gb.Loci.from_records([("chr10", 5, 6), ("chr2", 5, 6), ("chr1", 9, 10), ("chr1", 1, 2), ("chrX", 0, 1)])
u.is_sorted
# -> False
u.sort().to_records()                      # natural chromosome order, then start, end, strand
# -> [('chr1', 1, 2, '.'), ('chr1', 9, 10, '.'), ('chr2', 5, 6, '.'), ('chr10', 5, 6, '.'), ('chrX', 0, 1, '.')]

m = gb.Loci.from_records([("chr1", 10, 20, "+"), ("chr1", 20, 30, "-"), ("chr1", 25, 28), ("chr1", 40, 50, "-"), ("chr2", 0, 5)])
m.merge().to_records()                     # overlapping or book-ended rows fuse
# -> [('chr1', 10, 30, '+'), ('chr1', 40, 50, '-'), ('chr2', 0, 5, '.')]
```

`slop` and `resize` clip at 0, and at the chromosome end when the table's
`Assembly` holds sizes (`Assembly.from_sizes`, `Assembly.from_fasta`, or
`assembly.set_sizes(...)`). A table holds each interval once, so two rows that
the call would turn into one interval raise `ValueError`; `merge()` them
first.

```python
p = gb.Loci.from_records([("chr1", 0, 10), ("chr1", 5, 10)])
p.slop(20)
# -> ValueError: slop: rows 0 and 1 would both become chr1:0-30(.); a Loci holds each interval once: merge() first
p.merge().slop(20).to_records()
# -> [('chr1', 0, 30, '.')]
```

`merge()` has bedtools-merge semantics: overlapping **or book-ended** rows fuse
into one; the result is sorted, carries the strand of the first row of each
block, and drops the extra columns. It does not need sorted input. Chaining is
idiomatic:

```python
cre = gb.Loci.read("peaks.bed").slop(100).merge()
```

`sort()` returns a new table in genome order and marks it sorted. The rows of
one chromosome are a mask away:

```python
peaks.is_sorted, peaks.take(peaks.codes == peaks.assembly["chr2"]).to_records()
# -> (True, [('chr2', 500, 600, '+'), ('chr2', 5000, 5100, '+')])
```

---

## nearest
{: .sec-green }

`q.nearest(r)` returns two arrays aligned to the rows of `q`: the row of `r`
that is nearest, and the distance. Strand is ignored.

```python
q = gb.Loci.from_records([("chr1", 100, 110), ("chr1", 200, 210), ("chr1", 150, 155), ("chr3", 0, 10)])
r = gb.Loci.from_records([("chr1", 110, 120), ("chr1", 150, 160)])
rows, dist = q.nearest(r)
rows, dist
# -> (array([ 0,  1,  1, -1]), array([ 0, 40,  0, -1]))
```

| Case | row | distance |
|---|---|---|
| the query overlaps a row of `r` | the overlapping row with the lowest start | `0` |
| book-ended (`[100, 110)` next to `[110, 120)`) | that row | `0` |
| a gap | the closer of the left and right neighbour (the left one on an exact tie) | the gap in bases (`[200, 210)` to `[150, 160)` is 40) |
| nothing on the query's chromosome | `-1` | `-1` |

<figure class="gb-fig"><div class="gb-fig-body">
{% include diagrams/loci-nearest.svg %}
</div><figcaption>
<strong><code>nearest()</code> measures the gap between interval ends.</strong> <code>q[0] = [100, 110)</code> is book-ended with <code>r[0] = [110, 120)</code>: row 0, distance 0. <code>q[2] = [150, 155)</code> lies inside <code>r[1]</code>: row 1, distance 0. <code>q[1] = [200, 210)</code> touches nothing; the gap to <code>r[1]</code> is 200 − 160 = 40 and the gap to <code>r[0]</code> would be 80, so the closer row wins (the left one on an exact tie). <code>q[3]</code> is on chr3, where <code>r</code> has no rows: row −1, distance −1. Both output arrays are in <code>q</code>'s row order.
</figcaption></figure>

Distances are gaps between interval ends, not centre-to-centre. Rows with
`-1` must be masked before indexing `r`:

```python
hit = rows >= 0
r_uid = np.where(hit, r.uid[np.maximum(rows, 0)], "")
r_uid
# -> array(['chr1:110-120(.)', 'chr1:150-160(.)', 'chr1:150-160(.)', ''],
#          dtype=object)
```

[`Genes.nearest`]({{ '/guide/genes/' | relative_url }}) answers the same
question against the genes of an annotation.

---

## Single-region lookups
{: .sec-green }

`overlaps` returns the rows overlapping **one** region as a `Loci`;
`overlap_rows` returns their row numbers. The region is a string or a
`Locus` (a row of another table included); a tuple raises `TypeError` — build
`gb.Locus(chrom, start, end)`. What the lookup reads is built on the first
call and kept with the table, so repeated lookups cost a few binary searches
each.

```python
peaks.overlaps("chr1:1,000-2,000").to_records()
# -> [('chr1', 900, 1100, '+'), ('chr1', 1900, 2100, '-')]
peaks.overlap_rows(gb.Locus("chr1", 1000, 2000))
# -> array([0, 1])
peaks.overlaps("chr1:4.9-5.1 kb").to_records()
# -> [('chr1', 4900, 5100, '+')]
peaks.overlap_rows("chr9:1-100")           # an unknown chromosome is simply empty
# -> array([], dtype=int64)
genes_like = gb.Loci.from_records([("chr1", 0, 3000), ("chr2", 0, 1000)])
[peaks.overlap_rows(g).tolist() for g in genes_like]       # one lookup per row of another table
# -> [[0, 1], [5]]
```

Region strings take thousands separators and `kb` / `Mb` units on either
number: `'chr1:1,000-2,000'`, `'chr8:127.7-128.1 Mb'`, `'chr2:5kb-12kb'`.
`gb.Locus.parse(text)` gives the `Locus` for one.

---

## Chromosome naming styles
{: .sec-green }

UCSC names chromosomes `chr1 ... chrX, chrM`; Ensembl names them `1 ... X,
MT`. When two tables (or a table and a FASTA, a bigWig or a `chrom_sizes`)
use different styles, the call raises `ValueError` naming both styles and the
fix, instead of finding no overlap. Rename one side once with
`rename_chroms`; `Assembly.match_names` gives the mapping.

```python
ens = gb.Loci.from_records([("1", 1000, 1050), ("2", 0, 10_000)])
peaks & ens
# -> ValueError: chromosome names in another naming style: Ensembl style (1, 2) against UCSC style (chr1, chr2); rename them first with Loci.rename_chroms({'1': 'chr1', '2': 'chr2'})
verdict, mapping = peaks.assembly.match_names(ens.assembly.names)
verdict, mapping
# -> ('rename', {'1': 'chr1', '2': 'chr2'})
(peaks & ens.rename_chroms(mapping)).uid.tolist()
# -> ['chr1:900-1100(+)', 'chr2:500-600(+)', 'chr2:5000-5100(+)']
```

`rename_chroms` returns a table on a new `Assembly`; the original table and its
`Assembly` are unchanged.

---

## Tiles
{: .sec-green }

Uniform windows over a chromosome or a genome, for binning signal or counting
overlaps. The last tile of each chromosome is clipped to its length. Sizes come
from a `{chrom: length}` dict, a `.chrom.sizes` path, a pandas Series, a
`Assembly`, or anything with a `chromsizes` mapping.

```python
gb.Loci.tile_genome({"chr1": 1000, "chr2": 250}, 400).to_records()
# -> [('chr1', 0, 400, '.'), ('chr1', 400, 800, '.'), ('chr1', 800, 1000, '.'), ('chr2', 0, 250, '.')]
gb.Loci.tile_genome("genome.chrom.sizes", 5000)
# -> Loci(n=6, chroms=2)
gb.Loci.tile_genome(gb.Assembly.from_fasta("genome.fa"), 5000, chroms=["chr2"]).to_records()
# -> [('chr2', 0, 5000, '.'), ('chr2', 5000, 8000, '.')]
gb.Loci.tile("chr2", 3000, "genome.chrom.sizes").to_records()     # one chromosome; a length works too
# -> [('chr2', 0, 3000, '.'), ('chr2', 3000, 6000, '.'), ('chr2', 6000, 8000, '.')]
```

---

## Sequences
{: .sec-green }

`sequences` fetches the bases of every row — or of `center ± r` — from a FASTA
path (its `.fai` is used when present, else built; a `.gz` / `.bgz` file is
read into memory) or a `{chrom: seq}` dict. Windows are clipped to the
chromosome, so a sequence can come back shorter; `strand=True`
reverse-complements `-` rows; `upper=True` upper-cases. `gc` gives the GC
fraction of the same windows.

```python
seqs = peaks.sequences("genome.fa")
[len(s) for s in seqs[:3]]
# -> [200, 200, 200]
site = gb.Loci.from_records([("chr1", 1000, 1012, "-")])
site.sequences("genome.fa"), site.sequences("genome.fa", strand=True)
# -> (['ACGTACGTACGT'], ['ACGTACGTACGT'])
peaks.sequences("genome.fa", r=5)[:2]      # 10 bp around each centre
# -> ['TCAGCACGTA', 'TGATGTTGTG']
peaks.gc("genome.fa", r=50)[:3]
# -> array([0.54, 0.41, 0.45])
```

`to_fasta(path, fasta, r=None)` writes them as FASTA with uids as headers.
`gb.read_fasta(path)` reads a FASTA into a `{chrom: str}` dict you can pass
around, and `gb.Assembly.from_fasta(path)` reads chromosome names and sizes:

```python
peaks.to_fasta("peaks.fa", "genome.fa", r=10)
# -> 'peaks.fa'
gb.Assembly.from_fasta("genome.fa").sizes
# -> {'chr1': 20000, 'chr2': 8000}
```

---

## Liftover
{: .sec-green }

`liftover` maps a table to another assembly through a UCSC chain file
(pyliftover: `pip install pyliftover`). Each end that lands in a chain gap walks
inward by up to `1 - min_match` of the interval length before giving up, the
UCSC base-fraction rule. Rows that do not lift are dropped; the new table's
`source_row` column says where each row came from, so other arrays can be
subset to match.

```python
lifted = peaks.liftover("t.chain", min_match=0.95)
# -> [INFO] liftover: 7 → 5 (2 dropped, min_match=0.95)
lifted["source_row"], peaks["name"][lifted["source_row"]]
# -> (array([0, 1, 2, 3, 4]), array(['p1', 'p2', 'p3', 'p4', 'p5'], dtype=object))
```

---

## Save, load, convert
{: .sec-green }

`save` writes parquet (Arrow); `load` reads it back onto any `Assembly`. Extra
columns round-trip, including nulls in text columns. `to_bed` writes BED6 —
the name is `cols[name]` or the uid, the score `cols[score]` or 0:

```python
peaks.save("peaks.parquet")
gb.Loci.load("peaks.parquet").equals(peaks, cols=True)
# -> True
peaks.to_bed("peaks6.bed", name="name", score="score")
# -> 'peaks6.bed'
print(peaks.to_bed().splitlines()[0])            # no path: the text
# -> chr1	900	1100	chr1:900-1100(+)	0	+
```

Readers and writers, in and out (see
[Interoperability]({{ '/interoperability/' | relative_url }}) for the details
and what copies):

| Library | In | Out |
|---|---|---|
| pandas | `Loci.from_frame(df)` | `L.to_pandas()` — `chrom` and `strand` categorical, extra columns follow; `uid=True` adds the uid |
| polars | `Loci.from_frame(df)` (lazy frames too) | `L.to_polars()` |
| pyarrow | `Loci.from_frame(table)` | `L.to_arrow()` — dictionary-encoded `chrom` / `strand` |
| bioframe | `Loci.from_frame(df)` | `L.to_pandas()`, which bioframe reads as it is |
| pyranges | `Loci.from_pyranges(gr)` | `pr.PyRanges(df)` on `L.to_pandas()` with its columns named `Chromosome / Start / End / Strand` |
| pybedtools | `Loci.from_bedtool(bt)` | `pybedtools.BedTool(L.to_bed(path))` |
| AnnData | `Loci.from_anndata(adata)` | `AnnData(X, var=L.to_pandas().set_index(L.names))` — loci as `var` |
| numpy | `Loci(codes, starts, ends, strands, assembly=assembly)` | `L.to_numpy()` — a structured array; `np.asarray(L)` |
| records | `Loci.from_records`, `from_uids` | `L.to_records()` — `(chrom, start, end, strand)` tuples |
| BED | `Loci.read(path)` | `L.to_bed(path)` |
| bedGraph, VCF | `Loci.read(path)` | — |
| parquet | `Loci.load(path)` | `L.save(path)` |

```python
peaks.to_pandas().dtypes.tolist()[:4]
# -> [CategoricalDtype(categories=['chr1', 'chr2'], ordered=False, categories_dtype=object), dtype('int64'), dtype('int64'), CategoricalDtype(categories=['.', '+', '-'], ordered=False, categories_dtype=object)]
import anndata
X = np.random.default_rng(0).random((3, len(peaks)))
anndata.AnnData(X, var=peaks.to_pandas().set_index(peaks.names))
# -> AnnData object with n_obs × n_vars = 3 × 7
# ->     var: 'chrom', 'start', 'end', 'strand', 'name', 'score', 'log_score', 'set'
# ->     layers: None
```

And through the protocols, with no conversion call at all:

```python
import duckdb, polars as pl
pl.DataFrame(peaks).shape
# -> (7, 8)
duckdb.sql("select chrom, count(*) n from peaks group by chrom order by chrom").fetchall()
# -> [('chr1', 5), ('chr2', 2)]
```

---

## Example: a CRE catalogue
{: .sec-green }

```python
import numpy as np
import genomeblocks as gb

assembly = gb.Assembly.from_sizes("genome.chrom.sizes")       # one Assembly for every table
atac    = gb.Loci.read("atac.narrowPeak", keep=["signalValue"], assembly=assembly)
h3k27ac = gb.Loci.read("H3K27ac.bed", assembly=assembly)
h3k4me1 = gb.Loci.read("H3K4me1.bed", assembly=assembly)

# CRE = ATAC peak widened by 100 bp, merged
cre = atac.slop(100).merge()

# tiers by mark presence
active   = cre & h3k27ac
primed   = (cre & h3k4me1) - h3k27ac
inactive = cre - h3k27ac - h3k4me1

# one label column on the catalogue, by row: compute the array, then assign it
tier = np.full(len(cre), "inactive", dtype=object)
tier[cre.overlap_any(h3k4me1)] = "primed"
tier[cre.overlap_any(h3k27ac)] = "active"
cre["tier"] = tier

cre.to_bed("cre.bed", name="tier")
cre.save("cre.parquet")
```

The label column lines up with the rows, so the catalogue answers questions
on it directly: `cre.where("tier == 'active'")` keeps the active elements,
`cre & snps` the elements that carry a variant, and
`cre["ac"] = cre.measure(gb.Signal.read("h3k27ac.bw"))` adds the signal of a
bigWig to the same rows. See
[Combining tables]({{ '/guide/combine/' | relative_url }}).

---

## See also
{: .sec-green }

- [Loci API]({{ '/api/loci/' | relative_url }}) — every method and argument.
- [Locus API]({{ '/api/locus/' | relative_url }}) — the one-interval class and region parsing.
- [Design: Loci]({{ '/design/loci/' | relative_url }}) — how the kernels and the kept layers work.
- [Concepts]({{ '/concepts/' | relative_url }}) — tables, the `Assembly`, rows as the join key, coordinates.
- [Combining tables]({{ '/guide/combine/' | relative_url }}) — a `Loci` against other datasets: `&`, `-`, joins with `@`, `measure`.
- [Interoperability]({{ '/interoperability/' | relative_url }}).

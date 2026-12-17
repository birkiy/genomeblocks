---
title: loci
parent: API Reference
layout: default
nav_order: 2
---

# `genomeblocks.loci`
{: .no_toc }

Genomic intervals as a table of numpy columns on a shared
[`Assembly`](#assembly): `codes` (int32 chromosome code), `starts` (int64,
0-based), `ends` (int64, exclusive), `strands` (int8: 0 `.`, 1 `+`, 2 `-`) and
`cols`, the extra columns aligned to the rows. A `Loci` holds each interval
`(chrom, start, end, strand)` once, and every array it holds is read-only. The
row number is the join key. An annotation vector, a column a
[`Genome`]({{ '/api/genome/' | relative_url }}) measures, or any other array
computed from a `Loci` has one row per interval, in this order. See the
[Loci guide]({{ '/guide/loci/' | relative_url }}) for the workflow and
[Design: loci]({{ '/design/loci/' | relative_url }}) for the kernels behind
the interval operations.
{: .fs-5 .fw-300 }

```python
import numpy as np
import genomeblocks as gb
from genomeblocks import Loci, Assembly, Locus
```

Arguments that take a set of intervals (`overlap_pairs`, `nearest`,
`count_overlaps`, `+`, ...) take a `Loci`. Any other type raises
`TypeError` naming `Loci.read`, `Loci.from_frame` and `Loci.from_records`.
`overlaps`, `overlap_any`, `overlap_rows` and `difference` also take one
region: a region string such as `"chr1:1,000-2,000"` or a
[`Locus`]({{ '/api/locus/' | relative_url }}). The operators `&`, `-`, `|`,
`^` and `@` take more kinds of object: see [Set operators](#set-operators) and
[Without a genome](#without-a-genome). When the other table holds
another `Assembly`, the call re-codes it onto this table's `Assembly` after the
[naming check](#the-naming-check). Two assemblies whose labels differ
(`Assembly(name="hg19")` and `"hg38"`) do not combine: every operation between
them raises `ValueError` naming both.

The examples use a seven-row BED6 (`peaks.bed`, chr1 and chr2, columns
`name` and `score`), a `genome.chrom.sizes` of 20 kb (chr1) and 8 kb (chr2),
and a synthetic `genome.fa` with the same two chromosomes.

## Table of contents
{: .no_toc .text-delta }

1. TOC
{:toc}

---

## `Loci`
{: .sec-navy }

```python
Loci(codes=(), starts=(), ends=(), strands=None, *, assembly=None, cols=None, filename=None,
     is_sorted=None, on_duplicate="raise")
```

| Argument | Default | Meaning |
|---|---|---|
| `codes` | `()` | Chromosome codes into `assembly`. |
| `starts`, `ends` | `()` | 0-based half-open coordinates. |
| `strands` | `None` | int8 strand codes; `None` means every row is `.`. |
| `assembly` | `None` | The `Assembly` the codes point into, shared as given; `None` creates an empty one. |
| `cols` | `None` | `{name: array}` of extra columns, one value per row. A key `chrom`, `start`, `end` or `strand` raises `ValueError`. |
| `filename` | `None` | Stored as is. |
| `is_sorted` | `None` | Sortedness flag, trusted without a check; `None` computes it when asked. |
| `on_duplicate` | `"raise"` | A row that repeats an earlier row's `(chrom, start, end, strand)`: `"raise"` raises `ValueError`, `"first"` keeps the first row of each interval and drops the others with their `cols` values. |

The constructor checks three things. Columns must have one value per row.
Every row must have `0 <= start <= end`: a violation raises `ValueError`
naming the number of offending rows and the first one by its 0-based input
row number. No interval may appear twice, unless `on_duplicate="first"`: the
error names the number of rows that repeat an earlier row, the uid and row
number of the first one, and the fix. The coordinate check runs first, on
every input row.

Every array is stored read-only. An input that is already a read-only array of
the right dtype is shared; anything else is copied once and the copy is marked
read-only, so no array you can still write is held by the table. You rarely
call the constructor: the readers below build a `Loci` from files, frames and
records.

```python
assembly = Assembly(["chr1", "chr2"])
Loci([0, 0, 1], [5, 50, 10], [9, 60, 20], [1, 0, 2], assembly=assembly).to_records()
# -> [('chr1', 5, 9, '+'), ('chr1', 50, 60, '.'), ('chr2', 10, 20, '-')]
Loci([0, 0, 0], [5, 50, 5], [9, 60, 9], assembly=assembly)
# -> ValueError: 1 row repeats an earlier interval; the first is chr1:5-9(.) (row 2). A Loci holds each interval once: pass on_duplicate='first' to keep the first row of each interval
Loci([0, 0, 0], [5, 50, 5], [9, 60, 9], assembly=assembly, on_duplicate="first").to_records()
# -> [('chr1', 5, 9, '.'), ('chr1', 50, 60, '.')]
Loci([0, 0], [5, 60], [9, 50], assembly=assembly)
# -> ValueError: 1 row with end < start or start < 0; the first is row 1: chr1:60-50
cre = Loci.read("peaks.bed", keep=True)
cre
# -> Loci(n=7, chroms=2, sorted, cols=[name, score])
cre.columns, cre.shape
# -> (['chrom', 'start', 'end', 'strand', 'name', 'score'], (7, 6))
```

### Construction

Every reader takes `assembly=` (names are added to that `Assembly`) and, except
`tile` and `tile_genome`, `on_duplicate=`.

| Method | Signature | One line |
|---|---|---|
| `Loci.read` | `read(filename, *, assembly=None, sort=True, keep=False, on_duplicate="raise")` | Read a BED / narrowPeak / broadPeak, bedGraph or VCF file (`.gz` too); rows sorted into genome order unless `sort=False`. |
| `Loci.from_frame` | `from_frame(df, chrom=None, start=None, end=None, strand=None, *, keep=True, assembly=None, on_duplicate="raise")` | From a table (pandas, polars eager or lazy, pyarrow, bioframe or PyRanges frame, dict of columns, narwhals frame); columns found by name; row order kept. |
| `Loci.from_pandas`, `from_polars`, `from_arrow`, `from_bioframe` | `from_polars(df, **kw)`, ... | The same as `from_frame`. |
| `Loci.from_pyranges` | `from_pyranges(gr, **kw)` | From a PyRanges. |
| `Loci.from_bedtool` | `from_bedtool(bt, **kw)` | From a pybedtools `BedTool`: a BedTool on a file is read from the file in file order, every extra column kept. |
| `Loci.from_anndata` | `from_anndata(adata, axis="var", **kw)` | The regions of an AnnData axis, in its order: chrom / start / end columns when present, else parsed from names such as `chr1:100-200`, `chr1-100-200`, `chr1_100_200`. |
| `Loci.from_records` | `from_records(items, *, assembly=None, on_duplicate="raise")` | From `Locus` objects, `(chrom, start, end[, strand])` tuples, region strings or uids, in order. |
| `Loci.from_uids` | `from_uids(uids, *, assembly=None, on_duplicate="raise")` | From `chrom:start-end(strand)` strings (what `uid` makes). |
| `Loci.tile` | `tile(chrom, size, chrom_sizes, *, assembly=None)` | Tiles of `size` bp over one chromosome; the last tile is clipped. |
| `Loci.tile_genome` | `tile_genome(chrom_sizes, size, chroms=None, *, assembly=None)` | Tiles over every chromosome of `chrom_sizes`, or over `chroms` in that order. |
| `Loci.load` | `load(path, *, assembly=None, on_duplicate="raise")` | Read back a parquet file written by [`save`](#persistence). |

For a BED-like file, `read` always reads coordinates and strand (column 6 when present).
`keep=True` also keeps the other columns under their BED / narrowPeak / BED12
names (`name`, `score`, `signalValue`, `pValue`, `qValue`, `peak`, ...); a
list keeps the named columns, and a string keeps the one column of that name.
A mapping keeps its keys and names each column by its value, as in
`keep={"signalValue": "signal"}`. A name that is not a column of the file
raises `ValueError` listing the columns the file can keep. A mapping also
raises for a new name given to two columns and for a new name that is
`chrom`, `start`, `end` or `strand`. `score`, `signalValue`, `pValue` and `qValue`
are float, `peak`, `thickStart`, `thickEnd` and `blockCount` are int, and the
other kept columns are strings. Leading blank lines and lines starting with
`#`, `track` or `browser` are skipped. A column-name header line is not:
it raises `ValueError` for a start that is not an integer. `.gtf` / `.gff`
and `.bedpe` files are refused with a pointer to `Genes.read` / `Pairs.read`.

```python
Loci.read("peaks.bed", keep=["name"]).columns
# -> ['chrom', 'start', 'end', 'strand', 'name']
Loci.read("peaks.bed", keep={"name": "peak_id"}).columns
# -> ['chrom', 'start', 'end', 'strand', 'peak_id']
Loci.read("peaks.bed", keep=["name", "signalValue"])
# -> ValueError: peaks.bed: keep= names 'signalValue', not a column this file can keep; it has 'name', 'score' (chrom, start, end and strand are always read)
Loci.read("peaks.bed", sort=False).is_sorted, Loci.read("peaks.bed").is_sorted
# -> (True, True)
Loci.read("genes.gtf")
# -> ValueError: this is a gene annotation: use Genes.read()
from pathlib import Path
Path("header.bed").write_text("chrom\tstart\tend\nchr1\t1\t5\n")
Loci.read("header.bed")
# -> ValueError: header.bed: cannot read as a tab-separated BED-like table (column 2): conversion from `str` to `i64` failed in column 'c1' for 1 out of 2 values: ["start"]. Header lines must start with '#', 'track' or 'browser'; a file with a column-name header is read as a frame: Loci.from_frame(polars.read_csv(path, separator='\t'))
Path("twice.bed").write_text("chr1\t5\t9\nchr1\t50\t60\nchr1\t5\t9\n")
Loci.read("twice.bed")
# -> ValueError: twice.bed: 1 row repeats an earlier interval; the first is chr1:5-9(.) (row 2). A Loci holds each interval once: pass on_duplicate='first' to keep the first row of each interval
Loci.read("twice.bed", on_duplicate="first")
# -> Loci(n=2, chroms=1, sorted)
```

The extension picks the format.

**bedGraph** (`.bedGraph`, `.bdg`, `.gz` too). Column 4 is the float column
`value`. No column is read as a strand, so every row is `.`. `keep=True`
keeps `value` and any further columns as `col5`, `col6`, ...

**VCF** (`.vcf`, `.vcf.gz`, `.vcf.bgz`). One row per record. The row is the
one base at POS, `start = POS - 1` and `end = POS`, whatever the length of
REF. A deletion sits at its first base, and a multi-allelic record is one row
whose `alt` reads `"T,G"`. The strand is `.`. `keep` takes these names.

| Name | Column | dtype |
|---|---|---|
| `id`, `ref`, `alt`, `filter` | ID, REF, ALT, FILTER | object; `.` is `None` |
| `qual` | QUAL | float64; `.` is NaN |
| an INFO key, spelled as in the file | the value of `KEY=value` in INFO | from the `##INFO` header, below |

| `##INFO` declaration | dtype | Missing value |
|---|---|---|
| `Number=1,Type=Integer` | int64, or float64 when a record lacks the key or holds a non-integer | NaN |
| `Number=1,Type=Float` | float64 | NaN |
| `Type=Flag` | bool | `False` |
| any other `Number` or `Type` | object, as written (`"0.1,0.05"`) | `None` |
| no declaration | float64 when every value is a number, bool when the key only occurs as a flag, object otherwise | NaN, `False`, `None` |

`keep=True` keeps `id`, `ref`, `alt`, `qual`, `filter` and every INFO key the
header declares (the keys the records use when it declares none). A mapping
takes the same names as keys and renames them, as in
`keep={"id": "rsid", "P": "pvalue"}`. A key that
the header does not declare and no record holds raises `ValueError` listing
the declared keys. Two records at one position repeat an interval. They
raise `ValueError` unless `on_duplicate="first"` keeps the first, and the
message points to `gb.Variants.read`, which reads every record. FORMAT and
the sample columns are not read: `Loci.read` reads the sites of a VCF, one
row per line at POS, and
[`gb.Variants.read`]({{ '/api/genome/' | relative_url }}#gbvariantsreadsource--samplesnone-keepfalse-fieldsnone-withinnone)
reads its alleles, one record per alternate allele a sample carries.
[`read_vcf`]({{ '/api/backends/' | relative_url }}#read_vcf) is the reader
underneath.

```python
Path("cpgs.bedGraph").write_text("chr1\t1000\t1001\t0.85\nchr2\t540\t541\t1.0\nchr1\t1060\t1061\t0.10\n")
Loci.read("cpgs.bedGraph", keep=True).to_pandas()
# ->   chrom  start   end strand  value
#    0  chr1   1000  1001      .   0.85
#    1  chr1   1060  1061      .   0.10
#    2  chr2    540   541      .   1.00
Path("gwas.vcf").write_text(
    "##fileformat=VCFv4.2\n"
    '##INFO=<ID=P,Number=1,Type=Float,Description="p-value">\n'
    '##INFO=<ID=N,Number=1,Type=Integer,Description="samples">\n'
    '##INFO=<ID=AF,Number=A,Type=Float,Description="allele frequency">\n'
    '##INFO=<ID=SOMATIC,Number=0,Type=Flag,Description="somatic">\n'
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n"
    "chr1\t1001\trs1\tA\tG\t50\tPASS\tP=3e-9;N=120;AF=0.3\tGT\t0/1\n"
    "chr1\t2051\trs2\tACT\tA\t.\tPASS\tP=0.2;N=118\tGT\t0/0\n"
    "chr1\t10501\trs3\tC\tT,G\t99\tq10\tP=1e-12;N=130;AF=0.1,0.05;SOMATIC\tGT\t1/2\n")
v = Loci.read("gwas.vcf", keep=True)
v.columns
# -> ['chrom', 'start', 'end', 'strand', 'id', 'ref', 'alt', 'qual', 'filter', 'P', 'N', 'AF', 'SOMATIC']
{k: a.dtype for k, a in v.cols.items()}
# -> {'id': dtype('O'), 'ref': dtype('O'), 'alt': dtype('O'), 'qual': dtype('float64'), 'filter': dtype('O'), 'P': dtype('float64'), 'N': dtype('int64'), 'AF': dtype('O'), 'SOMATIC': dtype('bool')}
v.to_pandas()[["start", "end", "ref", "alt", "qual", "AF", "SOMATIC"]]
# ->    start    end  ref  alt  qual        AF  SOMATIC
#    0   1000   1001    A    G  50.0       0.3    False
#    1   2050   2051  ACT    A   NaN      None    False
#    2  10500  10501    C  T,G  99.0  0.1,0.05     True
Loci.read("gwas.vcf", keep=["id", "rsid"])
# -> ValueError: gwas.vcf: no record has the INFO key 'rsid'; the header declares: P, N, AF, SOMATIC
```

`from_frame` finds the coordinate columns case-insensitively among
`chrom / chromosome / chr / seqnames / #chrom / ...`, `start / chromStart /
begin / txStart`, `end / chromEnd / stop / txEnd` and `strand`, or takes the
first three columns of a header-less text + int + int frame; otherwise it
raises naming the accepted spellings. `keep=True` keeps every other column.
Nulls in `chrom`, `start` or `end` raise `ValueError`.

```python
import pandas as pd
df = pd.DataFrame({"Chromosome": ["chr2", "chr1"], "Start": [5, 100], "End": [9, 200], "gene": ["a", "b"]})
L = Loci.from_frame(df)
L, L.to_records(), list(L.cols)
# -> (Loci(n=2, chroms=2, cols=[gene]), [('chr2', 5, 9, '.'), ('chr1', 100, 200, '.')], ['gene'])
Loci.from_frame(df, chrom="Chromosome", keep=False).columns
# -> ['chrom', 'start', 'end', 'strand']
Loci.from_frame(pd.DataFrame([["chr1", 5, 9, "x"]])).to_records()       # header-less: by position
# -> [('chr1', 5, 9, '.')]
```

```python
Loci.from_records([("chr1", 5, 15, "+"), "chr2:100-200", Locus("chr1", 50, 60)]).uid
# -> array(['chr1:5-15(+)', 'chr2:100-200(.)', 'chr1:50-60(.)'], dtype=object)
Loci.from_uids(["chr1:5-15(+)", "chr2:100-200(.)"]).to_records()
# -> [('chr1', 5, 15, '+'), ('chr2', 100, 200, '.')]
Loci.tile("chr1", 5000, {"chr1": 20_000, "chr2": 8_000}).to_records()
# -> [('chr1', 0, 5000, '.'), ('chr1', 5000, 10000, '.'), ('chr1', 10000, 15000, '.'), ('chr1', 15000, 20000, '.')]
Loci.tile_genome("genome.chrom.sizes", 5000)
# -> Loci(n=6, chroms=2)
Loci.tile_genome("genome.chrom.sizes", 5000, chroms=["chr2"]).to_records()
# -> [('chr2', 0, 5000, '.'), ('chr2', 5000, 8000, '.')]
```

`chrom_sizes` is a length (for `tile`), a `{chrom: length}` dict, a
`.chrom.sizes` path, a pandas Series, an `Assembly` with sizes, or anything with a
`chromsizes` mapping.

### Copies and selections

| Method | Signature | One line |
|---|---|---|
| `take` | `take(idx) -> Loci` | Rows `idx` (int array, bool mask, slice or list) as a new `Loci`; slices and masks keep the sortedness flag. A repeated row raises `ValueError`; a tuple raises `TypeError`. |
| `copy` | `copy() -> Loci` | A new table holding the same read-only arrays, the same `Assembly`, `filename` and sortedness flag. |
| `equals` | `equals(other, cols=False) -> bool` | Same rows (chromosome, start, end, strand) in the same order; `cols=True` also compares the extra columns (NaN equals NaN). |
| `head`, `tail` | `head(n=5)`, `tail(n=5) -> Loci` | The first / last `n` rows, sharing memory with `self`. |

A slice (and so `head` and `tail`) shares memory with the table; a mask or an
index array copies the selected rows. Sharing is safe because nothing can
write into the arrays. To repeat values, index the arrays (`values[rows]`),
not the table: a table cannot hold one interval twice.

```python
cre.take([0, 1]).to_records()
# -> [('chr1', 900, 1100, '+'), ('chr1', 1900, 2100, '-')]
cre.take(cre["score"] > 50).uid.tolist()
# -> ['chr2:500-600(+)', 'chr2:5000-5100(+)']
cre.take([0, 1]).equals(cre.head(2)), cre.copy().equals(cre, cols=True)
# -> (True, True)
np.shares_memory(cre.head(3).starts, cre.starts), np.shares_memory(cre.copy().starts, cre.starts)
# -> (True, True)
cre.take([0, 0])
# -> ValueError: row 0 is taken more than once: a Loci holds each interval once. To repeat values, index the arrays, not the table (values[rows])
```

---

## Like a table
{: .sec-green }

| Name | Returns | One line |
|---|---|---|
| `len(L)`, `bool(L)` | `int`, `bool` | Rows; an empty `Loci` is falsy. |
| `L.shape` | `(rows, columns)` | Like a DataFrame. |
| `L.columns` | `list` | `['chrom', 'start', 'end', 'strand']` + the extra columns. |
| `L.head(n)`, `L.tail(n)` | `Loci` | First / last `n` rows. |
| `L.describe()`, `L.summary()` | `DataFrame` | Rows, chromosomes, bases covered (merged), length quartiles, strand counts, genome-sorted flag. |
| `L['start']`, `L['score']` | `ndarray` | A core column (`chrom` decoded, `strand` as symbols) or an extra column. `start`, `end` and the extra columns are the table's own read-only arrays. |
| `L['score'] = values` | | Add or replace a column (one value per row, or a scalar broadcast). A core column name raises `KeyError`. A table that is a block of a `Genome` adds a column and refuses to replace one (`ValueError`). Replace it with `genome.column(block, name, values, overwrite=True)`, or on `L.copy()`. |
| `L[i]` | `LocusView` | Row `i` (negative counts from the end) as a read-only [`Locus`]({{ '/api/locus/' | relative_url }}) reading the columns. |
| `L['chr1:900-1100(+)']` | `LocusView` | The row with that uid. |
| `L[mask]`, `L[rows]`, `L[a:b]`, `L[[uid, ...]]` | `Loci` | A selection (`take`). |
| `uid in L`, `locus in L` | `bool` | Membership by uid. |
| `L.row(uid)` | `int` | Row number of a uid. |
| `for locus in L` | `LocusView` | Iterate the rows. |
| `L.to_numpy()`, `np.asarray(L)` | structured array | `chrom, start, end, strand` + extra columns. |
| `L._repr_html_()` | | Head / tail table in Jupyter and VS Code. |
| `__arrow_c_stream__`, `__dataframe__`, `__narwhals_dataframe__` | | `pl.DataFrame(L)`, `pa.table(L)`, `duckdb.sql("... from L")`, seaborn, plotly and altair take a `Loci` as is. |

A `Loci` holds each interval once, so a uid names exactly one row and `L[uid]`,
`L.row(uid)` and `uid in L` are exact.

```python
cre.head(2)
# -> Loci(n=2, chroms=1, sorted, cols=[name, score])
cre.describe()
# ->                             value
#    rows                             7
#    chromosomes                      2
#    bases covered (merged)        1100
#    length min                     100
#    length 25%                   100.0
#    length median                200.0
#    length 75%                   200.0
#    length max                     200
#    length mean             157.142857
#    strand + / - / .         4 / 2 / 1
#    genome-sorted                 True
cre["start"][:3], cre["name"][:3]
# -> (array([ 900, 1900, 4900]), array(['p1', 'p2', 'p3'], dtype=object))
```

```python
cre[0], cre["chr1:900-1100(+)"], cre.row("chr1:900-1100(+)")
# -> (Locus[0](chr1:900-1100(+)), Locus[0](chr1:900-1100(+)), 0)
cre[["chr2:500-600(+)", "chr1:900-1100(+)"]].uid.tolist()        # uids select rows, in that order
# -> ['chr2:500-600(+)', 'chr1:900-1100(+)']
cre[cre["score"] > 40].to_records()
# -> [('chr1', 10900, 11100, '-'), ('chr2', 500, 600, '+'), ('chr2', 5000, 5100, '+')]
len(cre[1:3]), len(cre[[0, 2]])
# -> (2, 2)
"chr1:900-1100(+)" in cre, Locus("chr1", 900, 1100, "+") in cre
# -> (True, True)
for l in cre.head(2):
    print(l, l.name)
# -> Locus[0](chr1:900-1100(+)) p1
#    Locus[1](chr1:1900-2100(-)) p2
```

```python
np.asarray(cre)[:2]
# -> array([('chr1',  900, 1100, '+', 'p1', 10.), ('chr1', 1900, 2100, '-', 'p2', 20.)],
#          dtype=[('chrom', 'O'), ('start', '<i8'), ('end', '<i8'), ('strand', 'O'), ('name', 'O'), ('score', '<f8')])
import polars as pl, pyarrow as pa, duckdb
pl.DataFrame(cre).shape, pa.table(cre).num_rows
# -> ((7, 6), 7)
duckdb.sql("select chrom, count(*) n from cre group by chrom order by chrom").fetchall()
# -> [('chr1', 5), ('chr2', 2)]
```

### Read-only arrays

`codes`, `starts`, `ends`, `strands` and every `cols` array are numpy arrays
with `writeable=False`. Writing into one raises numpy's `ValueError:
assignment destination is read-only`, and the four coordinate attributes and
`assembly` have no setter. So a table's cached uids, its sortedness flag and
what it keeps for interval work never go stale, and a slice cannot change its
parent. Columns are replaced, never edited: `L["x"] = arr` adds or replaces a
column of that table only, and the caller's `arr` stays writable (a writable
input is copied once). To change coordinates, build a new table: `slop`,
`resize`, or `Loci(codes, new_starts, new_ends, strands, assembly=L.assembly)`.

```python
t = cre.copy()
t["score2"] = t["score"] * 2                    # a new column, computed then assigned
t["flag"] = True                                # a scalar is broadcast
t.columns, cre.columns
# -> (['chrom', 'start', 'end', 'strand', 'name', 'score', 'score2', 'flag'], ['chrom', 'start', 'end', 'strand', 'name', 'score'])
t["score"][0] = 5.0
# -> ValueError: assignment destination is read-only
t.starts[0] = 850
# -> ValueError: assignment destination is read-only
t["start"] = np.zeros(7)
# -> KeyError: "'start' is a coordinate; build a new Loci instead"
t.starts = np.zeros(7, dtype=np.int64)
# -> AttributeError: Loci.starts cannot be assigned: build a new table (slop, resize, rename_chroms, or Loci(codes, starts, ends, strands, assembly=...))
t[0].start = 850
# -> AttributeError: cannot set 'start': a LocusView is read-only. Build a new table (L.slop(n), L.resize(width), or Loci(codes, new_starts, new_ends, strands, assembly=L.assembly)); view.copy() gives a Locus you can edit
Loci(t.codes, t.starts - 50, t.ends, t.strands, assembly=t.assembly, cols=t.cols).to_records()[:2]
# -> [('chr1', 850, 1100, '+'), ('chr1', 1850, 2100, '-')]
```

---

## Coordinates and derived columns
{: .sec-green }

The stored arrays are attributes; everything else is derived on access (`uid`
and `uids` are built once and kept).

| Name | Type | One line |
|---|---|---|
| `codes`, `starts`, `ends`, `strands` | `int32`, `int64`, `int64`, `int8` arrays | The stored columns, read-only, no setter. |
| `cols` | `Props` of read-only arrays | The extra columns, in insertion order. |
| `assembly` | `Assembly` | Chromosome names ↔ codes (+ sizes); no setter. |
| `filename` | `str` or `None` | Where the table was read from. |
| `chroms` | `object` array | Chromosome name per row (`assembly.decode(codes)`). |
| `strand` | `object` array | `'.'`, `'+'`, `'-'` per row. |
| `centers` | `int64` array | `(start + end) // 2`. |
| `lengths` | `int64` array | `end - start`. |
| `uid` | `object` array | `chrom:start-end(strand)` per row. |
| `names` | `object` array | `chrom:start-end` per row, the region name AnnData / scATAC tools use. |
| `uids` | `dict` | `uid -> row`, one row per uid. |
| `is_sorted` | `bool` | Rows in genome order: natural chromosome order, then start, end and strand (`.` < `+` < `-`). |

`chroms`, `strand`, `centers`, `lengths` and `names` are new, writable arrays
on each access. The rows of one chromosome are a mask away:
`L.take(L.codes == L.assembly["chr2"])`.

```python
cre.chroms[:3], cre.codes[:3], cre.starts[:3], cre.ends[:3], cre.strands[:3], cre.strand[:3]
# -> (array(['chr1', 'chr1', 'chr1'], dtype=object), array([0, 0, 0], dtype=int32),
#     array([ 900, 1900, 4900]), array([1100, 2100, 5100]), array([1, 2, 1], dtype=int8),
#     array(['+', '-', '+'], dtype=object))
cre.centers[:3], cre.lengths[:3]
# -> (array([1000, 2000, 5000]), array([200, 200, 200]))
cre.uid[:2].tolist(), cre.names[:2].tolist(), cre.uids["chr2:500-600(+)"]
# -> (['chr1:900-1100(+)', 'chr1:1900-2100(-)'], ['chr1:900-1100', 'chr1:1900-2100'], 5)
cre.assembly, cre.is_sorted
# -> (Assembly(2 chroms: chr1, chr2), True)
cre.take(cre.codes == cre.assembly["chr2"]).uid.tolist()
# -> ['chr2:500-600(+)', 'chr2:5000-5100(+)']
```

### `Assembly`

```python
Assembly(names=(), sizes=None, name=None)
Assembly.from_sizes(sizes, name=None)      # {chrom: length}, a .chrom.sizes path, a Series, an Assembly
Assembly.from_fasta(fasta, name=None)      # names and lengths from a FASTA path or a {chrom: str} dict
Assembly.from_bigwig(bigwig, name=None)    # names and lengths from a bigWig header, or several (genome.data("h3k27ac"))
```

Chromosome names ↔ integer codes, plus sizes when known. Codes are
append-only (`encode` adds unseen names and never renumbers); `rank[code]` is
the position in natural sort order (chr1, chr2, ..., chr10, chrX), which is
what `sort` uses, so results never depend on the order names were first
seen. Tables made from one another share one `Assembly` object; tables read
separately get their own, and an operation between two of them re-codes the
right-hand side onto the left one's `Assembly`. Pass `assembly=assembly` to several
readers to share one from the start. Two `Assembly` objects compare by
identity.

| Name | One line |
|---|---|
| `names`, `code` | `list` of names (index = code) and `{name: code}`. |
| `sizes`, `size(name)`, `set_sizes(sizes)` | A copy of `{chrom: length}` for the chromosomes whose size is known; one size or `None`; add or overwrite sizes (returns the `Assembly`). |
| `encode(values)`, `decode(codes)` | Names → int32 codes (adding unseen names) / codes → names. |
| `rank` | `rank[code]` = position in natural order. |
| `match_names(names)` | `(verdict, mapping)`: `"same"`, or `"rename"` with the map from another naming style (`1`, `MT`) to this one's (`chr1`, `chrM`). |
| `is_primary(names)` | `bool` per name: a number, `X`, `Y`, `M` or `MT` after an optional `chr`. |
| `name in assembly`, `assembly[name]`, `len(assembly)` | Membership, code lookup (`KeyError` for an unknown name), number of chromosomes. |

```python
assembly = Assembly.from_sizes("genome.chrom.sizes")
assembly, assembly.sizes
# -> (Assembly(2 chroms: chr1, chr2), {'chr1': 20000, 'chr2': 8000})
a = Loci.read("peaks.bed", assembly=assembly); b = Loci.from_records(["chr1:1,000-2,000"], assembly=assembly)
a.assembly is b.assembly
# -> True
h = Assembly(["chr2", "chr1"])
h.rank, h.encode(["chr1", "chrX"]), h.names
# -> (array([1, 0]), array([1, 2], dtype=int32), ['chr2', 'chr1', 'chrX'])
assembly.match_names(["1", "2", "MT"]), assembly.is_primary(["chr1", "chrUn_KI270302v1", "MT"])
# -> (('rename', {'1': 'chr1', '2': 'chr2'}), array([ True, False,  True]))
```

### The naming check

Wherever two sets of chromosome names meet (two tables, a table and a region,
a reader given an `assembly=` that already codes names, a FASTA, a
`chrom_sizes`), one rule applies. A naming-style mismatch (`chr1` against
`1`, `chrM` against `MT`) raises `ValueError` naming both styles and the fix,
`rename_chroms(mapping)`. Under one style, rows on chromosomes outside a known
chromosome list (a FASTA's names, a `chrom_sizes`, or the sizes the left
table's `Assembly` holds) give one `UserWarning` with their count, and the call
goes on.

| Method | Signature | One line |
|---|---|---|
| `rename_chroms` | `rename_chroms(mapping) -> Loci` | The same rows on a **new** `Assembly` whose names follow `mapping` (old → new); sizes move with the names. Two chromosomes mapped to one name raise `ValueError`. |

```python
ens = Loci.from_records([("1", 1000, 1050), ("2", 0, 10_000)])
cre & ens
# -> ValueError: chromosome names in another naming style: Ensembl style (1, 2) against UCSC style (chr1, chr2); rename them first with Loci.rename_chroms({'1': 'chr1', '2': 'chr2'})
ens2 = ens.rename_chroms(cre.assembly.match_names(ens.assembly.names)[1])
ens2.to_records(), (cre & ens2).uid.tolist()
# -> ([('chr1', 1000, 1050, '.'), ('chr2', 0, 10000, '.')], ['chr1:900-1100(+)', 'chr2:500-600(+)', 'chr2:5000-5100(+)'])
```

---

## Interval operations
{: .sec-green }

Intervals are half-open: `[s1, e1)` and `[s2, e2)` overlap when they share a
chromosome and `s1 < e2 and s2 < e1`. Book-ended intervals do not overlap (but
`merge` fuses them, as bedtools does). A zero-length row `[p, p)` overlaps
`[s, e)` only when `s < p < e`. Strand is ignored by every interval
operation. Row numbers in the results refer to `self` and to the other table
as passed. Every operation runs on the genomeblocks numpy kernels.

| Method | Signature | Returns |
|---|---|---|
| `overlaps` | `overlaps(x, *, mode="any", min_fraction=None) -> Loci` | The rows of `self` that overlap `x` (bedtools `intersect -u`), kept whole; `L & x` is `overlaps(x)`. |
| `overlap_any` | `overlap_any(x, *, mode="any", min_fraction=None)` | `bool[len(self)]`: the mask behind `overlaps` and `difference`. |
| `overlap_rows` | `overlap_rows(region, *, mode="any", min_fraction=None)` | `int64` row numbers overlapping one region, ascending. |
| `difference` | `difference(x, *, mode="any", min_fraction=None) -> Loci` | The rows of `self` that do not overlap `x` (bedtools `intersect -v`); `L - x` is `difference(x)`. |
| `overlap_pairs` | `overlap_pairs(other)` | `(rows of self, rows of other)` for every overlapping pair, sorted by (self row, other row). |
| `count_overlaps` | `count_overlaps(o)` | `int64[len(self)]`: the number of rows of `o` overlapping each row (bedtools `intersect -c`). |
| `coverage` | `coverage(o)` | `int64[len(self)]`: the bases of each row covered by `o`, overlapping rows of `o` counted once (divide by `lengths` for the fraction). |
| `subtract` | `subtract(o) -> Loci` | Each row minus the bases `o` covers (bedtools `subtract`): a cut row becomes one row per piece, with its strand, its columns and `cols['source_row']`; a fully covered row and every zero-length row disappear. |
| `complement` | `complement(chrom_sizes=None) -> Loci` | The parts of each sized chromosome no row covers (bedtools `complement`), from `chrom_sizes` or the sizes `self.assembly` holds; sorted. |
| `nearest` | `nearest(other)` | `(row in other, distance)` per row: 0 for an overlap or a book-ended neighbour, else the gap in bases; `(-1, -1)` when `other` has nothing on that chromosome. |
| `merge` | `merge() -> Loci` | Overlapping or book-ended rows fused, sorted; each block takes the strand of its first row; extra columns dropped. |
| `slop` | `slop(n) -> Loci` | Every row widened by `n` bp on each side, clipped at 0 and at the chromosome size when `self.assembly` holds it; columns kept. |
| `resize` | `resize(width) -> Loci` | A window of `width` bp around each centre (`start = center - width // 2`), clipped as `slop`; strand and columns kept. |
| `sort` | `sort() -> Loci` | Rows in genome order: natural chromosome order, start, end, strand; columns follow. |

`x` in `overlaps`, `overlap_any` and `difference` is a `Loci` or one region:
a region string (`"chr1:1,000-2,000"`, `"chr8:127.7-128.1 Mb"`), a `Locus`
(a row `L[i]` of another table included) or any object with a string `chrom`,
`start` and `end`. `overlap_rows` takes only the region form. A tuple, a list
or a frame raises `TypeError`; build `Locus(chrom, start, end)` for one region
or a `Loci` for many. A region's chromosome is looked up by name and is not
added to `self.assembly`: an unknown one in the table's naming style matches
nothing.

`mode` chooses the overlap rule; strand never counts.

| `mode` | A row of `self` is in when |
|---|---|
| `"any"` (default) | it shares at least one base with an interval of `x` (half-open). |
| `"center"` | its centre `(start + end) // 2` lies in an interval `[s, e)` of `x`: `s <= center < e`. |
| `"fraction"` | one interval of `x` covers at least `min_fraction` of its length, `0 < min_fraction <= 1` (bedtools `intersect -f`). A zero-length row is never in. For the fraction covered by the union of `x`, use `coverage(x) / lengths`. |

```python
cre.overlap_rows("chr1:1,000-2,000"), cre.overlap_rows(Locus("chr1", 1000, 2000)), cre.overlap_rows("chr9:0-5")
# -> (array([0, 1]), array([0, 1]), array([], dtype=int64))
cre.overlaps("chr1:1,000-2,000").to_records()
# -> [('chr1', 900, 1100, '+'), ('chr1', 1900, 2100, '-')]
cre.overlap_rows(("chr1", 1000, 2000))
# -> TypeError: expected a Loci, a region string ('chr1:1,000-2,000') or a Locus, not tuple: build Locus(chrom, start, end) for one region, or a table with Loci.read / Loci.from_frame / Loci.from_records
other = Loci.from_records([("chr1", 1000, 1050), ("chr2", 0, 10_000)])
cre.overlap_any(other)
# -> array([ True, False, False, False, False,  True,  True])
cre.overlap_pairs(other)
# -> (array([0, 5, 6]), array([0, 1, 1]))
(cre & other).uid.tolist(), (cre - other).uid.tolist()
# -> (['chr1:900-1100(+)', 'chr2:500-600(+)', 'chr2:5000-5100(+)'], ['chr1:1900-2100(-)', 'chr1:4900-5100(+)', 'chr1:9950-10050(.)', 'chr1:10900-11100(-)'])
cre.overlap_any(other, mode="center"), cre.overlap_any(other, mode="fraction", min_fraction=0.5)
# -> (array([ True, False, False, False, False,  True,  True]), array([False, False, False, False, False,  True,  True]))
cre.overlap_any(other, slop=100)
# -> TypeError: Loci.overlap_any() got an unexpected keyword argument 'slop'
cre.overlap_any(other.slop(1000)).sum()                 # widen the query instead
# -> np.int64(4)
```

The zero-length rule, on rows of one table against a region and against a
`Loci`:

```python
z = Loci.from_records([("chr1", 100, 100), ("chr1", 150, 150), ("chr1", 200, 200)])
z.overlap_rows("chr1:100-200"), z.overlap_rows("chr1:100-200", mode="center")
# -> (array([1]), array([0, 1]))
z.count_overlaps(Loci.from_records([("chr1", 100, 200), ("chr1", 150, 150)]))
# -> array([0, 1, 0])
```

```python
c = Loci.from_records([("chr1", 0, 100), ("chr1", 300, 400), ("chr1", 500, 600)])
d = Loci.from_records([("chr1", 50, 120), ("chr1", 90, 110), ("chr1", 350, 360)])
c.count_overlaps(d), c.coverage(d)
# -> (array([2, 1, 0]), array([50, 10,  0]))
c.subtract(d).to_records(), c.subtract(d)["source_row"]
# -> ([('chr1', 0, 50, '.'), ('chr1', 300, 350, '.'), ('chr1', 360, 400, '.'), ('chr1', 500, 600, '.')], array([0, 1, 1, 2]))
c.complement({"chr1": 1000}).to_records()
# -> [('chr1', 100, 300, '.'), ('chr1', 400, 500, '.'), ('chr1', 600, 1000, '.')]
c.complement()
# -> ValueError: complement needs chromosome sizes: pass chrom_sizes= or use an Assembly with sizes
```

```python
q = Loci.from_records([("chr1", 100, 110), ("chr1", 200, 210), ("chr3", 0, 10)])
r = Loci.from_records([("chr1", 110, 120), ("chr1", 150, 160)])
q.nearest(r)                      # book-ended -> 0; 40 bp gap; nothing on chr3
# -> (array([ 0,  1, -1]), array([ 0, 40, -1]))
m = Loci.from_records([("chr1", 10, 20, "+"), ("chr1", 20, 30, "-"), ("chr1", 40, 50, "-"), ("chr2", 0, 5)])
m.merge().to_records()
# -> [('chr1', 10, 30, '+'), ('chr1', 40, 50, '-'), ('chr2', 0, 5, '.')]
Loci.from_records([("chr10", 5, 6), ("chr2", 5, 6), ("chr1", 9, 10)]).sort().chroms
# -> array(['chr1', 'chr2', 'chr10'], dtype=object)
```

`slop` and `resize` clip windows at 0 and at the chromosome size when
`self.assembly` holds sizes. Two rows that would become one interval raise
`ValueError` naming the rows, the interval and the fix (`merge()` first): for
`slop`, rows that share an end and both clip at 0, or share a start and both
clip at the chromosome end; for `resize`, rows with the same chromosome,
centre and strand, or windows that clipping brings together. A negative `n`
shrinks rows; one that would end before its start raises `ValueError`.

```python
s = Loci.read("peaks.bed", assembly=Assembly.from_sizes("genome.chrom.sizes"))
s.slop(1000).to_records()[:2], s.slop(1000).to_records()[-1]
# -> ([('chr1', 0, 2100, '+'), ('chr1', 900, 3100, '-')], ('chr2', 4000, 6100, '+'))
s.resize(10).to_records()[:2]
# -> [('chr1', 995, 1005, '+'), ('chr1', 1995, 2005, '-')]
Loci.from_records([("chr1", 0, 10), ("chr1", 5, 10)]).slop(20)
# -> ValueError: slop: rows 0 and 1 would both become chr1:0-30(.); a Loci holds each interval once: merge() first
Loci.from_records([("chr1", 0, 10), ("chr1", 2, 8)]).resize(4)
# -> ValueError: resize: rows 0 and 1 would both become chr1:3-7(.); a Loci holds each interval once: merge() first
```

---

## Set operators
{: .sec-green }

| Operator | Method | Result |
|---|---|---|
| `a & b` | `a.overlaps(b)` | Rows of `a` overlapping any row of `b`, kept whole. |
| `a - b` | `a.difference(b)` | Rows of `a` overlapping no row of `b`. |
| `a | b` | `a.union(b)` | Union, each site once: the rows of `a`, then the rows of `b` that overlap no row of `a` (`a + (b - a)`, so `len(a | b) == len(a) + len(b - a)`). |
| `a ^ b` | | The rows of `a` that overlap no row of `b`, then the rows of `b` that overlap no row of `a`. |
| `a + b` | | Concatenation: every row of `a`, then every row of `b`; an interval both hold (chromosome, start, end and strand) is kept once, as the row of `a`. |
| `a @ b` | | A join, see [Without a genome](#without-a-genome). Inside a [`Chain`]({{ '/api/genome/' | relative_url }}) expression, `a @ genome.loops` is this table seen through the pairs block `loops` of the genome, as in `genome.cre & a @ genome.loops`. |

The operators never clip intervals: `a & b` returns whole rows of `a`, with
their columns. The right-hand side of `&` and `-` is a `Loci`, a region string,
a `Locus`, a [`Genes`]({{ '/api/genes/' | relative_url }}) (the promoter of
each gene, as a `Genome` places gene records: 1,000 bases on each side of the
start of its canonical, else longest, transcript), a
[`Pairs`]({{ '/api/bedpe/' | relative_url }}) (either anchor of a loop), a
join (the rows it reaches: `a & p @ loops` is the rows of `a` at the other end
of the loops of `p`, since `@` binds tighter than `&`) or a `gb.Block` (the
positions its records stand at). `|` and `^` take the same kinds, as the
intervals they stand at; `a + b` takes a `Loci` only. `|`, `^` and `+` keep the
columns of both sides: a column one side lacks is NaN on its rows (integers and
booleans become float, text becomes object). Half-open rule: `[10, 20)`
and `[20, 30)` share no base, so `&` is empty, while `merge` fuses them.

```python
len(cre & other), len(cre - other), len(cre | other), len(cre ^ other), len(cre + other)
# -> (3, 4, 7, 4, 9)
(cre + other)["name"].tolist()           # `other` has no name: NaN on its rows
# -> ['p1', 'p2', 'p3', 'p4', 'p5', 'p6', 'p7', nan, nan]
len(cre | cre.head(3)), (cre | cre.head(3)).equals(cre)     # an interval on both sides appears once
# -> (7, True)
a = Loci.from_records([("chr1", 10, 20)]); b = Loci.from_records([("chr1", 20, 30)])
len(a & b), (a | b).merge().to_records()
# -> (0, [('chr1', 10, 30, '.')])
```

```python
loops, genes = gb.Pairs.read("loops.bedpe"), gb.Genes.read("genes.gtf")
(cre & loops).uid.tolist()                         # either anchor of a loop
# -> ['chr1:900-1100(+)', 'chr1:1900-2100(-)', 'chr1:4900-5100(+)', 'chr1:10900-11100(-)', 'chr2:500-600(+)', 'chr2:5000-5100(+)']
(cre - genes)["name"].tolist()                     # no gene promoter
# -> ['p3', 'p6', 'p7']
(cre & cre.take([0]) @ loops)["name"].tolist()     # at the other end of the loops of p1
# -> ['p3', 'p6']
(cre & "chr1:1,000-6,000")["name"].tolist(), (cre | Locus("chr2", 7000, 7100)).uid.tolist()[-1]
# -> (['p1', 'p2', 'p3'], 'chr2:7000-7100(.)')
Loci.from_records([("chr1", 1, 2)], assembly=Assembly(name="hg19")) & Loci.from_records([("chr1", 1, 2)], assembly=Assembly(name="hg38"))
# -> ValueError: the two objects are on different assemblies, 'hg19' and 'hg38': coordinates of one genome build do not compare with those of another (lift one over first, Loci.liftover)
```

---

## Without a genome
{: .sec-green }

A `Loci` answers questions with the other objects directly; no
[`Genome`]({{ '/api/genome/' | relative_url }}) is needed. Each object knows
its `Assembly`, and every operation between two objects checks it.

| Name | Signature | One line |
|---|---|---|
| `@` | `a @ b`, `a @ loops`, `a @ loops @ b` | A join, as a [`Chain`]({{ '/api/genome/' | relative_url }}): `a @ b` pairs overlapping rows; `a @ loops @ b` pairs the rows of `a` and `b` that a loop joins, in both orientations of the loop; `a @ loops` reads to the other ends of the loops (their anchors). A `Genes` stands at its promoters, a `gb.Block` at its positions; longer routes walk on. |
| `where` | `where(expr=None, **equals) -> Loci` | The rows for which an expression over the columns holds (`length` included), or a boolean mask; `column=value` keywords test equality, and a list or array value means "is in". |
| `measure` | `measure(handle, **options) -> ndarray` | The signal of every row. `handle` is a `gb.Signal` or a bigWig path; the options (`stat`, `r`, `missing`, `workers`, `verbose`) and their precedence (the call, then the handle, then the default) are those of `Genome.measure`, and the files are read in parallel as it reads them. Nothing is kept: `L[name] = L.measure(...)` keeps it. |
| `profile` | `profile(handle, *, bins, **options) -> ndarray` | `(rows, bins)`, a `-` row read 5' to 3', as `Genome.profile`. |
| `sample` | `sample(n, seed=None) -> Loci` | `n` rows drawn without replacement, in table order. |
| `shuffle` | `shuffle(seed=None, *, chroms=None) -> Loci` | The same intervals (lengths, strands, columns, row order) at uniformly random places of the assembly, inside chromosome bounds and each interval once. Needs the chromosome sizes of the `Assembly`; `chroms` keeps to some chromosomes. |
| `attach` | `attach(table, on) -> Loci` | A new table with the columns of a DataFrame, a `gb.Table` or a dict of arrays, matched on the key column `on`. A row whose key the table lacks gets NaN; a key the table holds twice, or a column the table already has, raises `ValueError`. |
| `top` | `top(n, by) -> Loci` | The `n` rows with the highest `by`, highest first, with their columns: `by` is a number column (`length` included) or an array of one number per row. NaN is never on top; ties keep table order. |
| `indicator` | `indicator(column) -> (csr_array, ndarray)` | The rows grouped by the values of `column`: a scipy `csr_array` of one row per row and one column per distinct value (sorted), 1 where the row holds it, and the values in column order. A missing value is in no column. `(cre @ calls).array() @ M` sums per group. |

A join has `len` (its pairs of rows), and `count()`, `sum(col)`, `max(col)`,
`min(col)` and `mean(col)` give a numpy array with one value per row of the
object it starts from (0 for a row joined to nothing; NaN from `max`, `min`
and `mean`). `collect()` is its table, `array()` its scipy sparse array,
`join @ values` the product of that array with a numpy array, and `where` and
`top` keep some of its pairs or rows. `join[name] = values` adds a column
with one value per joined pair, in the order of `collect()`, which `sum`,
`where` and `collect` then read, and `join.measure(contacts)` gives the
contacts between the two rows of each joined pair (a join of two steps).
`&` and `-` with a join on the left give the rows of the object it starts from.

`by=` names another step of the route to reduce for, the step the join ends on
included: `(cre @ loops @ genes).count(by="genes")` counts, per gene, the
distinct rows of `cre` it is joined to, and `sum`, `max`, `min` and `mean` reduce
per row of that step the same way. A number column of a `Pairs` or a `gb.Block`
written as an attribute weighs the join: `cre @ loops.score @ cre` is
`cre @ loops @ cre` whose `array()`, `sum()` and `@ values` read `loops.score`
(as `array("score")` and `sum("score")` do), and `cre @ calls.dosage` reads the
dosage of each record. A join has one weight; a second raises `ValueError`.

Steps are labelled by kind, left to right: `loci`, `loci_2`, ... for tables,
`genes` and `promoters` for a `Genes`, `anchors` for the other ends of
`a @ loops`, `records` and `positions` for a `gb.Block`, and `pairs` (`pairs_2`)
for the loops a join went through. In `sum`, `where` and `collect` a column
whose name one step alone has is written bare (`sum("cf_16h")`); a name that
several steps have is written `label.column` (`sum("pairs.score")`). The
columns of the loops in a join are the sums over the loops that join the two
rows, with `n`, the number of those loops, and `d`, the distance between the
two rows' midpoints. A pair of rows of one table (`a @ loops @ a`) is listed in
both orientations, since each row has its own value in a reduction;
`collect(once=True)` lists it once.

```python
j = cre @ loops @ cre
len(j), j.count(), j.sum("pairs.score"), j.max("pairs.score")
# -> (8, array([2, 1, 1, 0, 1, 2, 1]), array([6., 3., 5., 0., 3., 3., 2.]), array([ 5.,  3.,  5., nan,  3.,  2.,  2.]))
j.sum("score")
# -> ValueError: 'score' is a column of 3 steps of the join ('loci', 'loci_2', 'pairs'); name the step before it, as loci.score
j.collect(once=True)[["loci", "loci_2", "loci.name", "loci_2.name", "pairs.score", "n", "d"]]
# ->    loci  loci_2 loci.name loci_2.name  pairs.score  n       d
#    0     0       2        p1          p3          5.0  1  4000.0
#    1     0       5        p1          p6          1.0  1     inf
#    2     1       4        p2          p5          3.0  1  9000.0
#    3     5       6        p6          p7          2.0  1  4500.0
j.where("d < 5000").collect()[["loci.name", "loci_2.name", "d"]]
# ->   loci.name loci_2.name       d
#    0        p1          p3  4000.0
#    1        p3          p1  4000.0
#    2        p6          p7  4500.0
#    3        p7          p6  4500.0
(cre @ loops).count(), len(cre @ loops)            # the other ends of the loops
# -> (array([2, 1, 1, 0, 1, 2, 1]), 8)
(cre @ loops @ genes).count(by="genes"), (cre @ loops.score @ cre).sum()    # per gene; weighted by loops.score
# -> (array([3, 1, 0]), array([6., 3., 5., 0., 3., 3., 2.]))
cre.top(3, "score")["name"].tolist()
# -> ['p7', 'p6', 'p5']

cre["signal"] = cre.measure("signal.bw")           # signal.bw: data on chr1 only
cre["signal"].round(2)
# -> array([8.88, 3.03, 8.29, 5.32, 7.06,  nan,  nan])
cre.where('signal > 4 and chrom == "chr1"', strand=["+", "-"])["name"].tolist()
# -> ['p1', 'p3', 'p5']
cre.where(cre["score"] > 30)["name"].tolist()
# -> ['p4', 'p5', 'p6', 'p7']
cre.profile(gb.Signal.read("signal.bw"), r=500, bins=4).round(2)[:2]
# -> array([[7.75, 7.65, 6.03, 4.43],
#           [6.68, 3.47, 4.25, 5.74]])
cre.sample(3, seed=1)["name"].tolist()
# -> ['p3', 'p4', 'p6']
sized = Loci.read("peaks.bed", assembly=Assembly.from_sizes("genome.chrom.sizes"))
sized.shuffle(seed=0).to_records()[:3]
# -> [('chr2', 3817, 4017, '+'), ('chr1', 17834, 18034, '-'), ('chr1', 14311, 14511, '+')]
cre.shuffle(seed=0)
# -> ValueError: shuffle places the intervals at random positions of the assembly and needs its chromosome sizes; this table's Assembly holds none. Read the table with assembly=gb.Assembly.from_sizes(...) (or Assembly.from_fasta)
import pandas as pd
cre.attach(pd.DataFrame({"name": ["p1", "p3", "p9"], "tpm": [5.0, 0.5, 1.0]}), on="name")["tpm"]
# -> array([5. , nan, 0.5, nan, nan, nan, nan])
cre.attach(pd.DataFrame({"name": ["p1", "p1"], "x": [1, 2]}), on="name")
# -> ValueError: attach(on='name'): the key 'p1' is in the table 2 times; a key names one row
```

---

## Converters
{: .sec-purple }

`to_arrow` is the source of every table protocol (`__arrow_c_stream__`,
`__dataframe__`, `__narwhals_dataframe__`), of `to_polars` and of `save`.
Its `start` and `end` columns share memory with `starts` / `ends`; the
pandas frame is a copy. `Loci.from_*` are the reverse directions (above).

| Method | Returns | Notes |
|---|---|---|
| `to_pandas(uid=False)` | `DataFrame` | `chrom` (categorical, used chromosomes in natural order), `start`, `end` (int64), `strand` (categorical over `.`, `+`, `-`), the extra columns, `uid` when asked. bioframe's column names. |
| `to_polars()` | `polars.DataFrame` | Through Arrow. |
| `to_arrow()` | `pyarrow.Table` | `chrom` / `strand` as dictionary arrays; NaN / None in object columns become Arrow nulls. |
| `to_numpy()` | structured array | Also `np.asarray(L)`. |
| `to_records()` | `list` | `(chrom, start, end, strand)` tuples of Python `str` / `int`. |

Other libraries take one of these. bioframe and seaborn read the pandas frame;
pyranges reads a pandas frame with its own column names; AnnData takes
`var=L.to_pandas()`; DuckDB, polars and pyarrow read the Arrow stream
directly. For BED and FASTA files see [Persistence](#persistence) and
[Sequences](#sequences-and-liftover).

```python
cre.to_pandas().head(3)
# ->   chrom  start   end strand name  score
#    0  chr1    900  1100      +   p1   10.0
#    1  chr1   1900  2100      -   p2   20.0
#    2  chr1   4900  5100      +   p3   30.0
cre.to_pandas(uid=True).columns.tolist()
# -> ['chrom', 'start', 'end', 'strand', 'name', 'score', 'uid']
dict(cre.to_polars().schema)
# -> {'chrom': Categorical, 'start': Int64, 'end': Int64, 'strand': Categorical, 'name': String, 'score': Float64}
cre.to_arrow().schema.names, np.shares_memory(cre.to_arrow().column("start").to_numpy(), cre.starts)
# -> (['chrom', 'start', 'end', 'strand', 'name', 'score'], True)
cre.to_records()[:2]
# -> [('chr1', 900, 1100, '+'), ('chr1', 1900, 2100, '-')]
import bioframe as bf
bf.cluster(cre.to_pandas(), min_dist=1000)["cluster"].tolist()
# -> [0, 0, 1, 2, 2, 3, 4]
import anndata as ad
A = ad.AnnData(np.zeros((3, len(cre))), var=cre.to_pandas().set_index(cre.names))
Loci.from_anndata(A).equals(cre)
# -> True
```

---

## Persistence
{: .sec-purple }

| Method | Signature | One line |
|---|---|---|
| `save` | `save(path)` | Parquet of `to_arrow()` (every column, dictionary-encoded chrom / strand). The sortedness flag and `filename` are not stored. |
| `Loci.load` | `load(path, *, assembly=None, on_duplicate="raise")` | Reads it back in file order onto any `Assembly`; sets `filename`. |
| `to_bed` | `to_bed(path=None, *, name=None, score=None)` | BED6 text (returned, or written to `path`): name = `cols[name]` or the uid, score = `cols[score]` or 0. |
| `to_fasta` | `to_fasta(path, fasta, r=None, *, strand=False, **kw)` | The rows' sequences as FASTA, headers = uids (see [Sequences](#sequences-and-liftover)). |

```python
cre.save("cre.parquet")
Loci.load("cre.parquet").equals(cre, cols=True), Loci.load("cre.parquet").filename
# -> (True, 'cre.parquet')
cre.to_bed().splitlines()[:2]
# -> ['chr1\t900\t1100\tchr1:900-1100(+)\t0\t+', 'chr1\t1900\t2100\tchr1:1900-2100(-)\t0\t-']
cre.to_bed(name="name", score="score").splitlines()[:2]
# -> ['chr1\t900\t1100\tp1\t10.0\t+', 'chr1\t1900\t2100\tp2\t20.0\t-']
cre.to_bed("cre.bed", name="name")
# -> 'cre.bed'
Loci.read("cre.bed", keep=True).columns
# -> ['chrom', 'start', 'end', 'strand', 'name', 'score']
```

Pickling works and drops the cached uids and what the table keeps for
interval work; they are rebuilt on first use.

```python
import pickle
pickle.loads(pickle.dumps(cre)).equals(cre)
# -> True
```

---

## Sequences and liftover
{: .sec-purple }

`fasta` is a FASTA path or a `{chrom: str}` dict. A plain path is read through
its `.fai` index (built when missing), a `.gz` / `.bgz` path is loaded into
memory, and a source opened from a path is closed before the call returns.
Rows on a chromosome in another naming style than the FASTA raise
`ValueError`; rows on a chromosome the FASTA lacks get `""` (or NaN) and one
`UserWarning` with their count.

| Method | Signature | One line |
|---|---|---|
| `sequences` | `sequences(fasta, r=None, *, strand=False, upper=False) -> list[str]` | The bases of every row, or of `[center - r, center + r)`, clipped to the chromosome. `strand=True` reverse-complements `-` rows (IUPAC codes complemented, case kept); `upper=True` upper-cases. |
| `gc` | `gc(fasta, r=None) -> ndarray` | `float64` per row: (G + C) / (A + C + G + T) over the same window, soft-masked bases included; NaN when no base is called. |
| `to_fasta` | `to_fasta(path, fasta, r=None, *, strand=False, width=60, upper=False) -> path` | Write the sequences as FASTA, one `>uid` record per row. |
| `liftover` | `liftover(chain_file, *, assembly=None, min_match=0.95, verbose=True) -> Loci` | Lift to another assembly with a UCSC chain file (needs `pyliftover`): the rows that lift, with all their columns, on the target assembly. Rows that do not lift are dropped; `cols['source_row']` says which row each came from (it replaces a `source_row` the table had). |

```python
cre.sequences("genome.fa", r=5)[:3]
# -> ['TCAGCACGTA', 'TGATGTTGTG', 'CGTTAGGAAG']
cre.sequences("genome.fa", r=5, strand=True)[1]           # row 1 is on '-': reverse complement
# -> 'CACAACATCA'
cre.gc("genome.fa").round(3)
# -> array([0.545, 0.42 , 0.48 , 0.51 , 0.535, 0.49 , 0.53 ])
cre.to_fasta("cre.fa", "genome.fa", r=10)
# -> 'cre.fa'
Loci.from_records([("chr1", 0, 10), ("chr3", 0, 10)]).sequences("genome.fa")
# -> UserWarning: 1 row on chromosomes the FASTA lacks (chr3): their sequence is ''
#    ['TCTCTACTTA', '']
```

`liftover` walks each end inward by up to `1 - min_match` of the length when
it falls in a chain gap (UCSC's base-fraction rule) and keeps a row only when
both ends land on one chromosome and strand. The result is on a new `Assembly`
holding the target chromosome sizes the chain file states, labelled `assembly=`
(`"hg38"`), else the target of a file named `<from>To<To>.over.chain[.gz]`
(`hg19ToHg38.over.chain.gz` gives `"hg38"`), else unlabelled; `assembly=` may
also be an `Assembly`, which the rows are then put on. Two rows that lift to one
interval raise `ValueError` (`merge()` first).

```python
# t.chain maps chr1 onto chrA shifted by +10,000 and says nothing about chr2
out = cre.liftover("t.chain")
# -> [INFO] liftover: 7 → 5 (2 dropped, min_match=0.95)
out, out.assembly.name, out.assembly.sizes, out.to_records()[:2], out["source_row"]
# -> (Loci(n=5, chroms=1, cols=[name, score, source_row]), None, {'chrA': 30000}, [('chrA', 10900, 11100, '+'), ('chrA', 11900, 12100, '-')], array([0, 1, 2, 3, 4]))
```

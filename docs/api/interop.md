---
title: interop
parent: API Reference
layout: default
nav_order: 10
---

# `genomeblocks.interop`
{: .no_toc }

The functions behind the `Loci` readers and writers that talk to other
libraries. `Loci.from_frame`, `from_pyranges`, `from_bedtool` and
`from_anndata` call the readers on this page, and `Loci.to_pandas`,
`to_arrow`, `sequences`, `gc`, `to_fasta` and `liftover` call the writers.
Frames are read as 0-based half-open intervals (BED / bioframe / pyranges
convention) and row order is always kept, so a frame's rows, an AnnData's
`var` and the resulting `Loci` line up one to one. See
[Interoperability]({{ '/interoperability/' | relative_url }}) for the overview
and [Design: tables]({{ '/design/tables/' | relative_url }}) for the protocols.
{: .fs-5 .fw-300 }

```python
import numpy as np, pandas as pd
from pathlib import Path
import genomeblocks as gb
from genomeblocks import interop
```

| Library / format | In | Out |
|---|---|---|
| BED / narrowPeak / broadPeak | `Loci.read(path)` | `L.to_bed(path)` |
| bedGraph, VCF | `Loci.read(path)` | — |
| parquet | `Loci.load(path)` | `L.save(path)` |
| pandas, polars, pyarrow, bioframe, narwhals frames | `Loci.from_frame(df)` | `L.to_pandas()`, `L.to_polars()`, `L.to_arrow()`, the Arrow / interchange protocols |
| pyranges | `Loci.from_pyranges(gr)` | `pr.PyRanges(df)` on a pandas frame with pyranges' column names |
| pybedtools | `Loci.from_bedtool(bt)` | `pybedtools.BedTool(L.to_bed(path))` |
| AnnData (scATAC) | `Loci.from_anndata(adata)` | `AnnData(var=L.to_pandas())` |
| FASTA | `Assembly.from_fasta`, `L.sequences(fasta)` | `L.to_fasta(path, fasta)` |
| UCSC chain files | — | `L.liftover(chain)` |
| seaborn, matplotlib | — | `sns.*plot(data=t, x=..., ...)`, `plt.scatter(L["a"], L["b"])`, `t.melt(columns, id=...)` ([Plotting](#plotting)) |

The examples use the seven-row `peaks.bed` (`cre`, columns `name` and
`score`) and a synthetic `genome.fa`.

## Table of contents
{: .no_toc .text-delta }

1. TOC
{:toc}

---

## Into Loci
{: .sec-green }

| Function | Signature | One line |
|---|---|---|
| `frame` | `frame(obj) -> narwhals.DataFrame | None` | An eager narwhals frame for anything table-like, else `None`. |
| `loci_from_frame` | `loci_from_frame(df, chrom=None, start=None, end=None, strand=None, *, keep=True, assembly=None, on_duplicate="raise")` | `Loci.from_frame`: any table `frame` takes, columns found by name or given, row order kept. |
| `loci_from_pyranges` | `loci_from_pyranges(gr, **kw)` | `Loci.from_pyranges`. |
| `loci_from_bedtool` | `loci_from_bedtool(bt, **kw)` | `Loci.from_bedtool`. |
| `loci_from_anndata` | `loci_from_anndata(adata, axis="var", *, assembly=None, keep=True, on_duplicate="raise")` | `Loci.from_anndata`: the regions of one axis, from chrom / start / end columns when present, else parsed from names like `chr1:100-200`, `chr1-100-200`, `chr1_100_200`. |

Every reader builds the table through the `Loci` constructor, so it checks
coordinates (`0 <= start <= end`), refuses a repeated interval unless
`on_duplicate="first"`, and, given an `assembly=` that already codes names, runs
the naming check (see [Loci]({{ '/api/loci/' | relative_url }}#the-naming-check)).
Every reader copies out of its input: changing the frame afterwards does not
change the table.

### `frame`

```python
frame(obj) -> narwhals.DataFrame | None
```

An eager [narwhals](https://narwhals-dev.github.io/narwhals/) DataFrame for
anything table-like, else `None`: pandas, polars (lazy frames are collected),
pyarrow, modin, cuDF, DuckDB and the other frames narwhals knows; PyRanges
and pybedtools objects (through their pandas view); dicts of equal-length
columns; numpy structured arrays; and any object that speaks the Arrow C
stream (`__arrow_c_stream__`) or dataframe interchange (`__dataframe__`)
protocol. This is the one place genomeblocks branches on the type of a frame;
from here on everything is a narwhals frame. A dict with a scalar value raises
`TypeError`, and a dict of columns of different lengths raises `ValueError`.

```python
cre = gb.Loci.read("peaks.bed", keep=True)
df = cre.to_pandas()
import polars as pl
f = interop.frame(df)
type(f).__name__, f.shape
# -> ('DataFrame', (7, 6))
interop.frame(pl.from_pandas(df).lazy()).shape, interop.frame(cre.to_numpy()).columns
# -> ((7, 6), ['chrom', 'start', 'end', 'strand', 'name', 'score'])
interop.frame({"a": [1, 2]}).shape, interop.frame(object())
# -> ((2, 1), None)
interop.frame({"a": 1})
# -> TypeError: a dict of columns needs an array per key, but ['a'] hold scalars; expected e.g. {'chrom': [...], 'start': [...], 'end': [...]}
```

### `loci_from_frame`

Column names are matched case-insensitively: chromosome `chrom /
chromosome / chr / seqnames / seqname / seqid / contig / #chrom / ...`,
start `start / chromStart / begin / start_position / txStart`, end `end /
chromEnd / stop / end_position / txEnd`, strand `strand` (`+` and `1` are `+`,
`-` and `-1` are `-`, anything else is `.`). `chrom=` / `start=` / `end=` /
`strand=` name them explicitly. A frame with none of these but a text column
followed by two integer columns (`read_csv(header=None)` on a BED) is read by
position. Missing values in the three coordinate columns raise `ValueError`;
a named column that is missing raises `KeyError`.

```python
L = interop.loci_from_frame(pd.DataFrame({"c": ["chr1"], "s": [1], "e": [9], "x": [2.0]}), chrom="c", start="s", end="e")
L, L.cols
# -> (Loci(n=1, chroms=1, cols=[x]), {'x': array([2.])})
for x in (df, pl.from_pandas(df), pl.from_pandas(df).lazy(), cre.to_arrow(), cre.to_numpy(), df.to_dict("list")):
    assert interop.loci_from_frame(x).equals(cre, cols=True)
interop.loci_from_frame(pd.DataFrame({"chrom": ["chr1", None], "start": [1, 2], "end": [5, 6]}))
# -> ValueError: column 'chrom' has 1 missing value(s) in 2 rows; chrom, start and end must be complete — drop or fill those rows first
interop.loci_from_frame(pd.DataFrame({"chrom": ["chr1"], "start": [1], "end": [9]}), chrom="nope")
# -> KeyError: "column 'nope' not found; columns are ['chrom', 'start', 'end']"
interop.loci_from_frame(pd.DataFrame({"a": ["chr1"], "b": ["x"], "c": [1]}))
# -> ValueError: expected columns for the chromosome, start and end, e.g. chrom/start/end (bioframe), Chromosome/Start/End (pyranges), seqnames/start/end or chr/chromStart/chromEnd — or pass chrom=, start=, end= to name them; got columns ['a', 'b', 'c']
interop.loci_from_frame(pd.DataFrame({"chrom": ["chr1", "chr1"], "start": [1, 1], "end": [5, 5]}))
# -> ValueError: 1 row repeats an earlier interval; the first is chr1:1-5(.) (row 1). A Loci holds each interval once: pass on_duplicate='first' to keep the first row of each interval
```

```python
import pyranges as pr, pybedtools
gr = pr.PyRanges(df.rename(columns={"chrom": "Chromosome", "start": "Start", "end": "End", "strand": "Strand"}))
interop.loci_from_pyranges(gr).equals(cre, cols=True)
# -> True
interop.loci_from_bedtool(pybedtools.BedTool(cre.to_bed("cre6.bed", name="name", score="score"))).columns
# -> ['chrom', 'start', 'end', 'strand', 'name', 'score']
```

### `loci_from_anndata`

```python
import anndata as ad
A = ad.AnnData(np.zeros((2, 3)), var=pd.DataFrame(index=["chr1:1-2", "chr1_3_4", "chr2-5-6"]))
interop.loci_from_anndata(A).to_records()
# -> [('chr1', 1, 2, '.'), ('chr1', 3, 4, '.'), ('chr2', 5, 6, '.')]
A2 = ad.AnnData(np.zeros((3, 2)), obs=pd.DataFrame({"chrom": ["chr1"] * 3, "start": [1, 2, 3], "end": [5, 6, 7]}, index=list("abc")))
interop.loci_from_anndata(A2, axis="obs").to_records()
# -> [('chr1', 1, 5, '.'), ('chr1', 2, 6, '.'), ('chr1', 3, 7, '.')]
interop.loci_from_anndata(ad.AnnData(np.zeros((1, 1)), var=pd.DataFrame(index=["peak1"])))
# -> ValueError: cannot read a region from the var name 'peak1': expected chr1:100-200, chr1-100-200 or chr1_100_200 names, or chrom/start/end columns in .var
```

---

## Out of Loci
{: .sec-green }

`Loci.to_pandas` and `Loci.to_arrow` call these two. `chrom` goes out as a
categorical / dictionary column whose categories are the chromosomes the rows
use, in natural order, and `strand` as a categorical over `.`, `+`, `-`, so
pandas, polars and Arrow keep the small-integer representation.

| Function | Returns | One line |
|---|---|---|
| `loci_to_pandas(L, uid=False)` | `DataFrame` | `chrom` (categorical), `start`, `end` (int64), `strand` (categorical), the extra columns, `uid` when asked. |
| `loci_to_arrow(L)` | `pyarrow.Table` | Dictionary-encoded `chrom` / `strand`; NaN / None in object columns become Arrow nulls; `start` / `end` share memory with the table. The source of `__arrow_c_stream__`, `__dataframe__`, `__narwhals_dataframe__`, `to_polars` and `save`. |

Other libraries take one of these: bioframe and seaborn read the pandas
frame, pyranges reads a pandas frame renamed to its column names, AnnData takes
it as `var`, and polars, pyarrow and DuckDB read the Arrow stream.

```python
interop.loci_to_pandas(cre).dtypes.to_dict()
# -> {'chrom': CategoricalDtype(categories=['chr1', 'chr2'], ordered=False, categories_dtype=object), 'start': dtype('int64'), 'end': dtype('int64'),
#     'strand': CategoricalDtype(categories=['.', '+', '-'], ordered=False, categories_dtype=object), 'name': dtype('O'), 'score': dtype('float64')}
interop.loci_to_arrow(cre).schema
# -> chrom: dictionary<values=string, indices=int32, ordered=0>
#    start: int64
#    end: int64
#    strand: dictionary<values=string, indices=int8, ordered=0>
#    name: string
#    score: double
import bioframe as bf
bf.cluster(cre.to_pandas(), min_dist=1000).shape            # straight into bioframe
# -> (7, 9)
a = ad.AnnData(np.ones((2, 7)), obs=pd.DataFrame(index=["s1", "s2"]), var=cre.to_pandas().set_index(cre.names))
a, a.var.index[:2].tolist()
# -> (AnnData object with n_obs × n_vars = 2 × 7
#         var: 'chrom', 'start', 'end', 'strand', 'name', 'score'
#         layers: None, ['chr1:900-1100', 'chr1:1900-2100'])
```

---

## Sequences
{: .sec-purple }

`fasta` is a FASTA path or a `{chrom: str}` dict. A plain path is read through
its `.fai` index (built when missing), a `.gz` / `.bgz` path is loaded into
memory, and a source opened from a path is closed before the call returns.
Rows on a chromosome in another naming style than the FASTA raise
`ValueError`; rows on a chromosome the FASTA lacks get `""` (or NaN in `gc`)
and one `UserWarning` with their count.

| Function | Signature | One line |
|---|---|---|
| `sequences` | `sequences(L, fasta, r=None, *, strand=False, upper=False) -> list[str]` | `Loci.sequences`: the bases of every row, or of `center ± r`, clipped to the chromosome; `strand=True` reverse-complements `-` rows; `upper=True` upper-cases. |
| `gc` | `gc(L, fasta, r=None) -> ndarray` | `Loci.gc`: (G + C) / (A + C + G + T) per row, either case; NaN when no base is called. |
| `windows` | `windows(L, r=None) -> (starts, ends)` | The windows `sequences` reads: the rows themselves, or `center - r`, `center + r`, before clipping. |
| `revcomp` | `revcomp(s) -> str` | Reverse complement, IUPAC-aware (R/Y, K/M, B/V, D/H swap; S, W, N stay); case is kept. |
| `write_fasta` | `write_fasta(L, path, fasta, r=None, *, strand=False, width=60, **kw) -> path` | `Loci.to_fasta`: `>uid` headers, `width` bases per line. |

```python
interop.revcomp("ACGTN"), interop.revcomp("acgtRYBD")
# -> ('NACGT', 'HVRYacgt')
interop.windows(cre.head(2)), interop.windows(cre.head(2), r=10)
# -> ((array([ 900, 1900]), array([1100, 2100])), (array([ 990, 1990]), array([1010, 2010])))
interop.sequences(cre, "genome.fa", r=5)
# -> ['TCAGCACGTA', 'TGATGTTGTG', 'CGTTAGGAAG', 'TCTCAACCGG', 'GCGCCGGGTC', 'CGTAATCTCC', 'TTGGCTGATT']
interop.sequences(gb.Loci.from_records([("chr1", 1000, 1012, "-")]), "genome.fa", strand=True)
# -> ['ACGTACGTACGT']
interop.sequences(gb.Loci.from_records([("chr1", 19_990, 20_050)]), "genome.fa")   # clipped at the chromosome end
# -> ['AGACCATCTG']
interop.sequences(cre.head(2), {"chr1": "N" * 20000}, r=2), interop.gc(cre.head(2), {"chr1": "N" * 20000})
# -> (['NNNN', 'NNNN'], array([nan, nan]))
interop.write_fasta(cre, "out.fa", "genome.fa", r=10, width=30)
# -> 'out.fa'
Path("out.fa").read_text().splitlines()[:2]
# -> ['>chr1:900-1100(+)', 'GCTGATCAGCACGTACGTAC']
```

---

## Liftover
{: .sec-purple }

```python
liftover(L, chain_file, *, assembly=None, min_match=0.95, verbose=True) -> Loci
```

UCSC-style liftover through `pyliftover` (`pip install pyliftover`; the
`LiftOver` object of the last chain file is cached). Each end that falls in a
chain gap walks inward by up to `1 - min_match` of the interval length before
giving up (UCSC's base-fraction rule); a row is kept when both ends land on
one chromosome and strand. A stranded row is looked up on its own strand and
an unstranded row on `+`. Rows that do not lift are dropped; the rows that
lift keep all their columns, and `cols['source_row']` says which row of `L`
each came from (it replaces a `source_row` that `L` had). The result is on a
new `Assembly` holding the target chromosome sizes the chain file states,
labelled `assembly=` (a name), else the target of a file named
`<from>To<To>.over.chain[.gz]` (`hg19ToHg38.over.chain.gz` gives `"hg38"`), else
unlabelled; `assembly=` may also be an `Assembly`, which the rows are then put
on. Two rows that lift to the same interval raise `ValueError` (`merge()`
first). This is `Loci.liftover`.

```python
# a chain that maps chr1 onto chrA shifted by +10,000 and says nothing about chr2
Path("t.chain").write_text("chain 1000 chr1 20000 + 0 20000 chrA 30000 + 10000 30000 1\n20000\n\n")
out = interop.liftover(cre, "t.chain")
# -> [INFO] liftover: 7 → 5 (2 dropped, min_match=0.95)
out, out.to_records()[:2], out["source_row"]
# -> (Loci(n=5, chroms=1, cols=[name, score, source_row]), [('chrA', 10900, 11100, '+'), ('chrA', 11900, 12100, '-')], array([0, 1, 2, 3, 4]))
out.assembly is cre.assembly, out.assembly.sizes, out["name"]
# -> (False, {'chrA': 30000}, array(['p1', 'p2', 'p3', 'p4', 'p5'], dtype=object))
```

---

## Plotting
{: .sec-purple }

seaborn and matplotlib take every table (`Loci`, `Pairs`, `Genes`, a `Chain`)
as it is, with no conversion by hand. seaborn reads a table given as `data=`
through the dataframe interchange protocol (`__dataframe__`), so `x=`, `y=`,
`hue=` and the other variables name its columns. A column of a `Loci` or a
`Pairs` (`L["score"]`) is a numpy array, which matplotlib takes directly.

| Call | Takes |
|---|---|
| `sns.scatterplot(data=t, x="a", y="b", hue="klass")`, `sns.histplot(data=t, x="a")`, `sns.boxplot(data=t, x="klass", y="a")`, `sns.kdeplot(data=t, x="a")`, `sns.lineplot(data=t, ...)` | Any table. |
| `plt.scatter(t["a"], t["b"])`, `plt.plot(t["a"])`, `plt.scatter("a", "b", data=t)` | `Loci` and `Pairs`, where `t["a"]` is a column. On a `Genes`, `t["KLK3"]` is a gene; on a `Chain`, `t[value]` filters by its key. |
| `sns.kdeplot(values)` | A 1-D array, such as a column or the counts of a join. |
| `sns.lineplot(data=t.melt(["0m", "30m", "4h"], id="klass"), x="variable", y="value", hue="klass")` | Any table: several columns drawn as one series. |

Called with a table alone, without `x=` or `y=`, seaborn builds
`pandas.DataFrame(table)`. pandas has no protocol for building a frame from
another table, so that call fails. Name the column instead: write
`sns.kdeplot(data=t, x="a")` or `sns.kdeplot(t["a"])`.

```python
import matplotlib.pyplot as plt, seaborn as sns
pro = gb.Loci.from_records([("chr1", 1000 * i, 1000 * i + 500) for i in range(6)])
pro["klass"] = np.array(["high", "low"] * 3, object)
pro["0m"] = np.array([5.0, 1.0, 6.0, 2.0, 7.0, 1.5])
pro["30m"] = np.array([8.0, 1.0, 9.0, 2.5, 9.5, 1.0])
pro["4h"] = np.array([12.0, 1.5, 14.0, 2.0, 13.0, 2.0])
ax = sns.scatterplot(data=pro, x="0m", y="4h", hue="klass")
np.asarray(ax.collections[0].get_offsets())[:2]
# -> array([[ 5. , 12. ],
#           [ 1. ,  1.5]])
np.asarray(plt.scatter(pro["0m"], pro["4h"]).get_offsets())[:2]
# -> array([[ 5. , 12. ],
#           [ 1. ,  1.5]])
```

### `melt`

```python
t.melt(columns, id=None, variable="variable", value="value") -> pandas.DataFrame
```

A time series or any other set of measurements is often held as one column
per point (`0m`, `30m`, `4h`). `melt` turns those columns into one long table.
Each row of the table and each column named gives one row of the result. The
column's name goes in `variable` and its value in `value`, and the `id`
columns (one name or a list) are repeated alongside. Every table has `melt`.
It returns a pandas DataFrame, equal to `t.to_pandas().melt(id_vars=id,
value_vars=columns, var_name=variable, value_name=value)`, because its rows
are no longer rows of the table. Only the columns named are converted. A name
that is not a column raises `KeyError`.

```python
long = pro.melt(["0m", "30m", "4h"], id="klass")
long.shape, long.head(3)
# -> ((18, 3),
#       klass variable  value
#     0  high       0m    5.0
#     1   low       0m    1.0
#     2  high       0m    6.0)
ax = sns.lineplot(data=long, x="variable", y="value", hue="klass", errorbar=None, ax=plt.figure().gca())
[line.get_ydata().tolist() for line in ax.lines[:2]]          # the mean of each class at each time
# -> [[6.0, 8.833333333333334, 13.0], [1.5, 1.5, 1.8333333333333333]]
pro.melt(["0m", "1h"])
# -> KeyError: "melt: no column '1h' (columns: ['chrom', 'start', 'end', 'strand', 'klass', '0m', '30m', '4h'])"
```

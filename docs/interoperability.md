---
title: Interoperability
parent: Advanced
layout: default
nav_order: 1
permalink: /interoperability/
---

# Interoperability
{: .no_toc }

genomeblocks tables go in and out of the Python ecosystem without glue code.
Each kind of input has a named reader on the class (`Loci.make`,
`Loci.from_frame`, `Loci.from_anndata`, ...), and the functions that do the
work take the resulting table. Every container converts back out to pandas,
polars and Arrow, and speaks the Arrow and dataframe protocols, so polars,
DuckDB, seaborn, plotly and altair take it as it is.
{: .fs-5 .fw-300 }

## Table of contents
{: .no_toc .text-delta }

1. TOC
{:toc}

---

## Two rules
{: .sec-navy }

**Conversion is explicit and happens once.** Readers are lenient: a pandas or
polars frame, a pyarrow Table, a bioframe or PyRanges object, a dict of
columns or a file path all have a reader, and column names may be `chrom` /
`chr` / `Chromosome` / `seqnames`. Internally there is one representation:
numpy columns on one `Assembly`, 0-based half-open, strict names, one row per
interval. A function that takes a set of intervals takes a `Loci` and raises
`TypeError` naming the readers for anything else; a function that takes one
region takes a region string or a `Locus`. Outputs are explicit too:
`to_pandas()`, `to_polars()`, `to_arrow()` and the format writers on every
container.

**Row order is kept.** A frame's rows, an AnnData's `var`, a parquet file's
rows and the resulting `Loci` line up one to one. Only `Loci.make` sorts (into
genome order, unless `sort=False`).

```python
import numpy as np
import pandas as pd
import genomeblocks as gb

df = pd.DataFrame({"chrom": ["chr1", "chr1", "chr2"], "start": [900, 1900, 500],
                   "end": [1100, 2100, 600], "name": ["p1", "p2", "p6"],
                   "score": [10.0, 20.0, 60.0]})
L = gb.Loci.from_frame(df)
L                    # -> Loci(n=3, chroms=2, cols=[name, score])
L.columns            # -> ['chrom', 'start', 'end', 'strand', 'name', 'score']
L.to_polars().shape  # -> (3, 6)   the same rows, chrom and strand as categoricals
```

<figure class="gb-fig"><div class="gb-fig-body">
{% include diagrams/interop-path.svg %}
</div><figcaption>
<strong>In through one reader and narwhals, out through Arrow.</strong> You call a reader once: <code>Loci.from_frame</code> (or <code>from_polars</code>, <code>from_arrow</code>, <code>from_bioframe</code>, <code>from_pyranges</code>, <code>from_bedtool</code>). Inside it, <code>interop.frame</code> turns the frame — pandas, polars (lazy too), pyarrow, DuckDB, bioframe, PyRanges, a BedTool not backed by a file, a dict or a structured array — into one eager narwhals DataFrame, and <code>loci_from_frame</code> finds the chromosome, start, end and strand columns by name and casts them into the numpy columns of a <code>Loci</code>. From there on, functions take the object; a frame handed to one raises <code>TypeError</code> naming the readers. On the way out, <code>to_arrow</code> wraps the numeric columns without copying, and the Arrow C stream, interchange and narwhals protocols give polars, DuckDB, seaborn, plotly and altair that table as it is; <code>to_pandas</code>, <code>to_numpy</code>, <code>to_records</code>, <code>to_bed</code> and <code>save</code> copy.
</figcaption></figure>

---

## In: one reader per kind of input
{: .sec-green }

| Input | Reader |
|---|---|
| a BED / narrowPeak / broadPeak file (`.gz` too) | `Loci.make(path)`, sorted into genome order; `sort=False` keeps file order |
| a bedGraph or VCF file (`.gz` too; `.vcf.bgz`) | `Loci.make(path)`: a bedGraph's 4th column is `value`; a VCF record is the one base at POS |
| a parquet file written by `save` | `Loci.load(path)` |
| pandas DataFrame, polars DataFrame or LazyFrame, pyarrow Table | `Loci.from_frame(df)` (also `from_pandas`, `from_polars`, `from_arrow`) |
| a bioframe frame | `Loci.from_bioframe(df)` |
| a PyRanges (0.x or 1.x) | `Loci.from_pyranges(gr)` |
| a pybedtools `BedTool` | `Loci.from_bedtool(bt)`: a BedTool on a file is read from the file, in file order |
| a dict of equal-length columns, a numpy structured array | `Loci.from_frame(d)` |
| any object with `__arrow_c_stream__` or `__dataframe__` (DuckDB relations, modin, cuDF, ...) | `Loci.from_frame(obj)`, through narwhals |
| an AnnData | `Loci.from_anndata(adata, axis="var")`: chrom / start / end columns, else parsed from the names |
| `Locus` objects, `(chrom, start, end[, strand])` tuples, region strings, uids | `Loci.from_records(items)`, `Loci.from_uids(uids)` |
| numpy arrays of codes, starts and ends | `Loci(codes, starts, ends, strands, assembly=assembly)` |
| a `.chrom.sizes` file, a FASTA, a bigWig | `Assembly.from_sizes(path)`, `Assembly.from_fasta(path)`, `Assembly.from_bigwig(path)` (or the paths of a signal handle, `genome.data("h3k27ac")`), then `Loci.tile_genome(...)` |

Every reader takes `assembly=` (to code chromosomes on a shared `Assembly`) and,
except `tile` / `tile_genome`, `on_duplicate=` (`"raise"`, the default, or
`"first"` to keep the first row of a repeated interval). `keep=True` (the
default of the frame readers) keeps every other column; a list keeps those and a string keeps one;
a mapping keeps its keys under the names given as values;
`keep=False` keeps only the coordinates. A name the file or the table does
not have raises `ValueError`.

```python
import polars as pl, pyarrow as pa
for x in (pl.from_pandas(df), pl.from_pandas(df).lazy(), pa.Table.from_pandas(df),
          df.to_dict("list"), df.to_records(index=False)):
    assert gb.Loci.from_frame(x).equals(L, cols=True)

gb.Loci.from_records([("chr1", 900, 1100), "chr1:1,900-2,100", L[2]]).to_records()
# -> [('chr1', 900, 1100, '.'), ('chr1', 1900, 2100, '.'), ('chr2', 500, 600, '.')]

import duckdb
gb.Loci.from_frame(duckdb.sql("select * from df where score > 15"))          # a DuckDB relation
# -> Loci(n=2, chroms=2, cols=[name, score])
L.save("peaks.parquet")
gb.Loci.from_frame(pl.scan_parquet("peaks.parquet").filter(pl.col("score") > 15))   # lazy polars
# -> Loci(n=2, chroms=2, cols=[name, score])
gb.Loci.make("peaks.bed") & df
# -> TypeError: expected a Loci, a region string ('chr1:1,000-2,000') or a Locus, not DataFrame: build Locus(chrom, start, end) for one region, or a table with Loci.make / Loci.from_frame / Loci.from_records
```

### Column names: lenient on input, strict internally

Names are matched case-insensitively against these spellings:

| Field | Accepted names |
|---|---|
| chromosome | `chrom`, `chromosome`, `chr`, `seqnames`, `seqname`, `seqid`, `contig`, `#chrom`, `chrom_name`, `chromosome_name`, `ref`, `reference` |
| start | `start`, `chromStart`, `begin`, `start_position`, `txStart` |
| end | `end`, `chromEnd`, `stop`, `end_position`, `txEnd` |
| strand | `strand` (`+` and `1` are `+`, `-` and `-1` are `-`; anything else is `.`) |

So bioframe (`chrom/start/end`), PyRanges (`Chromosome/Start/End/Strand`), UCSC
(`#chrom/chromStart/chromEnd`), R (`seqnames`) and GTF-style (`seqname`)
frames all read without renaming. A frame with none of these names but a text
column and two integer columns first (`pd.read_csv(path, header=None)` on a
BED) is read by position. Anything else raises and names the accepted
spellings; `chrom=`, `start=`, `end=`, `strand=` name the columns explicitly.

```python
for cols in (("Chromosome", "Start", "End"), ("seqnames", "start", "end"),
             ("#chrom", "chromStart", "chromEnd"), ("chr", "begin", "stop")):
    d = pd.DataFrame({cols[0]: ["chr1"], cols[1]: [5], cols[2]: [9]})
    assert gb.Loci.from_frame(d).to_records() == [("chr1", 5, 9, ".")]

gb.Loci.from_frame(pd.DataFrame({"contig": ["chr1"], "lo": [5], "hi": [9]}), start="lo", end="hi")
# -> Loci(n=1, chroms=1)
gb.Loci.from_frame(pd.DataFrame({"a": ["chr1"], "b": ["x"], "c": [1]}))
# -> ValueError: expected columns for the chromosome, start and end, e.g. chrom/start/end (bioframe), Chromosome/Start/End (pyranges), seqnames/start/end or chr/chromStart/chromEnd — or pass chrom=, start=, end= to name them; got columns ['a', 'b', 'c']
```

Inside, the columns are always `chrom`, `start`, `end`, `strand` (plus the
kept columns under their own names), and every output uses those names.
Coordinates are 0-based half-open, the BED / bioframe / pyranges convention;
a frame with GTF-style 1-based starts goes to `Genes.from_frame`, which
converts.

{: .warning }
> Missing chromosomes or coordinates are an error, not a silent drop:
> `column 'chrom' has 1 missing value(s) in 2 rows; chrom, start and end must be
> complete — drop or fill those rows first`. So are rows with `end < start`
> or `start < 0`, and an interval that appears twice (unless
> `on_duplicate="first"`).

### Chromosome naming styles

Wherever two sets of chromosome names meet (two tables, a table and a FASTA, a
bigWig or a `chrom_sizes`), a naming-style mismatch (`chr1` against
`1`, `chrM` against `MT`) raises `ValueError` naming both styles and the fix.
Rename a table once with `rename_chroms`; `Assembly.match_names` gives the
mapping:

```python
ens = gb.Loci.from_frame(pd.DataFrame({"chrom": ["1", "2"], "start": [1000, 0], "end": [1050, 1000]}))
mapping = L.assembly.match_names(ens.assembly.names)[1]
mapping, (L & ens.rename_chroms(mapping)).uid.tolist()
# -> ({'1': 'chr1', '2': 'chr2'}, ['chr1:900-1100(.)', 'chr2:500-600(.)'])
```

### Files

| Format | Read with | Notes |
|---|---|---|
| BED, narrowPeak, broadPeak (`.gz`) | `Loci.make(path)` | blank, `#`, `track`, `browser` lines skipped; `keep=True` names the standard columns (`name`, `score`, `signalValue`, `pValue`, `qValue`, `peak`) |
| bedGraph (`.bedGraph`, `.bdg`, `.gz`) | `Loci.make(path)` | column 4 is the float column `value` |
| VCF (`.vcf`, `.vcf.gz`, `.vcf.bgz`) | `Loci.make(path)` | one row per record on the base at POS; `keep=` names `id`, `ref`, `alt`, `qual`, `filter` and INFO keys, typed by the `##INFO` header; FORMAT and samples not read |
| CSV / TSV with a header row | `Loci.from_frame(pl.read_csv(path, separator=...))` | any column names `from_frame` recognises |
| parquet (`Loci.save`) | `Loci.load(path)` | chrom / strand are dictionary columns |
| BEDPE (`.gz`) | `Pairs.make(path)` | six anchor columns, then name, score, strand1, strand2 |
| GTF / GFF3 (`.gz`), GENCODE / Ensembl / RefSeq | `Genes.make(path)` | 1-based starts become 0-based |
| UCSC genePred (refGene, refFlat, knownGene) | `Genes.make_ucsc(path)` | already 0-based |
| FASTA (`.fai` built when missing; `.gz` / `.bgz` read into memory) | `Loci.sequences`, `Loci.gc`, `gb.read_fasta`, `Assembly.from_fasta` | a path or a `{chrom: str}` dict |
| bigWig | a `Genome` handle (`genome.measure`), `Genes.promoter_signal`, `Genes.select_isoforms` | a path for a `Genome`; paths, a `{name: path}` dict or open pybigtools handles for `Genes` |
| `.cool`, `.mcool` | a `Genome` handle (`genome.measure` on a relation or a pairs block) | a path. `"file.mcool::resolutions/5000"` names one matrix of the file |
| `.pairs`, `.allValidPairs`, gzip too | a `Genome` handle (`genome.measure` on a relation or a pairs block) | a path. HiC-Pro, Juicer medium and 4DN layouts are read as they are |
| `.chrom.sizes` | `Assembly.from_sizes`, `Loci.tile_genome` | also a dict, a Series or an `Assembly` |
| UCSC chain | `Loci.liftover` | needs pyliftover |

```python
cre = gb.Loci.make("peaks.bed", keep=True)                              # genome order, name and score kept
gb.Loci.from_frame(pl.read_csv("peaks.tsv", separator="\t"))            # chrom,start,end header
# -> Loci(n=7, chroms=2, cols=[name, score])
gb.Loci.load("peaks.parquet")                                           # what L.save() wrote
# -> Loci(n=3, chroms=2, cols=[name, score])
```

---

## Out: every container converts
{: .sec-green }

| Container | Table it exposes | Converters |
|---|---|---|
| `Loci` | chrom, start, end, strand + extra columns | `to_pandas(uid=False)`, `to_polars`, `to_arrow`, `to_numpy`, `to_records`, `to_bed(path, name=, score=)`, `to_fasta(path, fasta)`, `save(path)` (parquet) |
| `Genes` | one of its record tables (`"genes"` by default; `"transcripts"`, `"links"`); the interval tables `spans`, `tss`, `features` are `Loci` | `to_pandas(table)`, `to_polars(table)`, `to_arrow(table)`, `to_gtf(path)`, `to_bed12(path)`, `save(dir)` |
| `Pairs` | the BEDPE table | `to_pandas`, `to_polars`, `to_arrow`, `to_numpy`, `to_bedpe(path)`, `save(path)`; `P.anchors` is a `Loci` |
| `Chain` | the rows a question over a `Genome` selects, with `row` first and the columns `count` and `sum` add | `to_pandas(at=None)`, `to_polars`, `to_arrow`, `np.asarray(chain)`, and `collect()` for the routes |

Every container also has `shape`, `columns`, `head()`, `tail()`,
`describe()`, a short `repr` and an HTML table in notebooks. A chain has the
same except `describe()`, and its `repr` shows the route before the rows. A
`Genome` itself is not a table. Its answers are chains.

```python
L.to_pandas().dtypes.to_dict()
# -> {'chrom': CategoricalDtype(categories=['chr1', 'chr2'], ordered=False, categories_dtype=object), 'start': dtype('int64'), 'end': dtype('int64'), 'strand': CategoricalDtype(categories=['.', '+', '-'], ordered=False, categories_dtype=object), 'name': dtype('O'), 'score': dtype('float64')}
L.to_arrow().schema.types
# -> [DictionaryType(dictionary<values=string, indices=int32, ordered=0>), DataType(int64), DataType(int64), DictionaryType(dictionary<values=string, indices=int8, ordered=0>), DataType(string), DataType(double)]
print(L.to_bed(name="name", score="score"))
# -> chr1	900	1100	p1	10.0	.
#    chr1	1900	2100	p2	20.0	.
#    chr2	500	600	p6	60.0	.
```

---

## Protocols: hand the table over without converting
{: .sec-green }

Every container implements `__arrow_c_stream__` (the Arrow PyCapsule
interface), `__dataframe__` (the dataframe interchange protocol) and
`__narwhals_dataframe__`, all built from its `to_arrow()`; `Loci` also
implements `__array__`, `__len__`, `__iter__` and `__getitem__`. Libraries
that look for these take the object directly:

```python
import narwhals as nw
pl.DataFrame(L).shape                              # -> (3, 6)   Arrow C stream
pa.table(L).num_rows                               # -> 3
pd.api.interchange.from_dataframe(L).shape         # -> (3, 6)   interchange protocol
duckdb.sql("select chrom, count(*) n, avg(score) s from L group by chrom order by chrom").fetchall()
# -> [('chr1', 2, 15.0), ('chr2', 1, 60.0)]
nw.from_native(L, eager_only=True).shape           # -> (3, 6)
np.asarray(L)["start"]                             # -> array([ 900, 1900,  500])

import seaborn as sns, plotly.express as px, altair as alt
sns.scatterplot(data=L, x="start", y="score")
px.scatter(L, x="start", y="score", color="chrom")
alt.Chart(L).mark_point().encode(x="start:Q", y="score:Q")
```

The same holds for `Genes` (its genes table), `Pairs` (one BEDPE row per
loop) and a chain (the rows it selects). `duckdb.sql("select count(*) from P where chrom1 = chrom2")` counts the
cis loops of a `Pairs`.

{: .note }
> altair 6 reads frames through narwhals and cannot consume
> interchange-only objects, which is why the containers also expose
> `__narwhals_dataframe__`.

---

## Library by library
{: .sec-navy }

| Library / object | In | Out |
|---|---|---|
| **pandas** DataFrame | `Loci.from_frame(df)`, `Genes.from_frame(gtf_df)`, `Pairs.from_frame(bedpe_df)`, a table block of a `Genome` | `to_pandas()` on every container; `Loci.to_pandas(uid=True)` adds the uid; `chain.to_pandas()`, `chain.collect()` |
| **polars** DataFrame / LazyFrame | the same readers (a LazyFrame is collected once) | `to_polars()` (through Arrow; numeric columns are not copied) |
| **pyarrow** Table | the same readers, `Loci.from_arrow` | `to_arrow()`, `save()` (parquet) |
| **bioframe** | `Loci.from_bioframe(df)` | `L.to_pandas()`: bioframe's column names (`chrom`, `start`, `end`), read by every `bioframe` function |
| **pyranges** 0.x / 1.x | `Loci.from_pyranges(gr)`, `Genes.from_frame(pr.read_gtf(path))` | `pr.PyRanges(df)` on `L.to_pandas()` renamed to `Chromosome / Start / End / Strand` |
| **pybedtools** `BedTool` | `Loci.from_bedtool(bt)`: a BedTool on a BED-like file is read from the file (header lines skipped, file order kept, extra columns kept); others through their frame | `pybedtools.BedTool(L.to_bed(path))` |
| **AnnData** (scATAC) | `Loci.from_anndata(adata, axis='var')`: chrom / start / end columns, else names `chr1:100-200`, `chr1-100-200`, `chr1_100_200` | `AnnData(X, var=L.to_pandas().set_index(L.names))` |
| **pybigtools** | the bigWig reader; open handles in `Genes.promoter_signal` and `Genes.select_isoforms` | — |
| **h5py** | the reader of a `.cool` / `.mcool` handle | — |
| **duckdb, seaborn, plotly, altair, marimo** | — | take any container as is through the protocols |
| **R / anything that reads parquet** | — | `save()` on `Loci`, `Genes`, `Pairs` |

### pandas, polars, pyarrow

```python
G = gb.Genes.make("genes.gtf")
G.to_pandas("transcripts").columns.tolist()
# -> ['chrom', 'start', 'end', 'strand', 'tss_start', 'transcript_id', 'gene', 'gene_id', 'gene_name', 'span', 'tss']
P = gb.Pairs.make("loops.bedpe")
pl.DataFrame(P).shape                 # -> (4, 10)
duckdb.sql("select count(*) from P where chrom1 = chrom2").fetchall()     # -> [(3,)]
```

### bioframe and pyranges

```python
import bioframe as bf, pyranges as pr
bf.merge(L.to_pandas(), min_dist=1000)[["chrom", "start", "end", "n_intervals"]].values.tolist()
# -> [['chr1', 900, 2100, 2], ['chr2', 500, 600, 1]]
gb.Loci.from_bioframe(L.to_pandas()).equals(L, cols=True)       # -> True

names = {"chrom": "Chromosome", "start": "Start", "end": "End", "strand": "Strand"}
gr = pr.PyRanges(L.to_pandas().rename(columns=names))            # a PyRanges, extra columns included
gb.Loci.from_pyranges(gr).equals(L, cols=True)                  # -> True (L is sorted)
G2 = gb.Genes.from_frame(pr.read_gtf("genes.gtf"))              # 0-based Starts, as PyRanges stores them
G2.spans.equals(G.spans)                                        # -> True
```

### pybedtools

```python
import pybedtools
bt = pybedtools.BedTool(L.to_bed("peaks6.bed", name="name", score="score"))   # a BED6 on disk
open(bt.fn).read().splitlines()[0]    # -> 'chr1\t900\t1100\tp1\t10.0\t.'
gb.Loci.from_bedtool(bt).equals(L)    # -> True
```

{: .note }
> `pybedtools` writes temporary files for its own operations; point
> `pybedtools.set_tempdir()` (or `TMPDIR`) at a project directory before the
> first call.

### AnnData

```python
import anndata
ad = anndata.AnnData(np.arange(6, dtype=float).reshape(2, 3), obs=pd.DataFrame(index=["s1", "s2"]),
                     var=L.to_pandas().set_index(L.names))
ad.var.index.tolist()                 # -> ['chr1:900-1100', 'chr1:1900-2100', 'chr2:500-600']
gb.Loci.from_anndata(ad).equals(L, cols=True)                   # -> True

peaks = anndata.AnnData(np.zeros((1, 2)), var=pd.DataFrame(index=["chr1-100-200", "chr3_5_9"]))
gb.Loci.from_anndata(peaks).to_records()
# -> [('chr1', 100, 200, '.'), ('chr3', 5, 9, '.')]
```

### bigWig and FASTA sources

```python
import pybigtools
v, _ = G.promoter_signal({"ATAC": "signal2.bw"}, r=200)
v_open, _ = G.promoter_signal({"ATAC": pybigtools.open("signal2.bw", "r")}, r=200)
np.array_equal(v, v_open)                         # -> True

cre.sequences(gb.read_fasta("genome.fa")) == cre.sequences("genome.fa")    # a {chrom: str} dict
# -> True
```

A bigWig is a path, a `{name: path}` dict or an open pybigtools handle; a
FASTA is a path or a `{chrom: str}` dict. A source that genomeblocks opens from
a path is closed before the call returns; one you pass in is left open. A
bigWig handle of a `Genome` is a path, which `genome.measure` opens and closes.

---

## What copies and what does not
{: .sec-navy }

A `Loci` owns its columns, and they are read-only. Every reader copies out of
the input, so a table you pass is never aliased: changing the frame afterwards
does not change the `Loci`, and `L["score"] = ...` does not change your frame.
Arrays shared within genomeblocks (slices, `head`, `copy`, the columns `slop`
keeps) are safe to share because nothing can write into them; see
[Concepts → Tables]({{ '/design/tables/' | relative_url }}).

| Converter | Copies? | Why |
|---|---|---|
| `from_frame` and every `from_*` | yes | starts and ends are cast to int64, chromosomes are encoded to codes |
| `to_arrow()` | **no** for start, end and numeric extra columns | pyarrow wraps the numpy buffers; chrom / strand are small dictionary arrays; object columns become Arrow strings (copied, `None` / `NaN` → null) |
| `to_polars()` | **no** for the numeric columns | built from `to_arrow()` |
| `__arrow_c_stream__`, `__dataframe__`, `__narwhals_dataframe__` | as `to_arrow()` | |
| `to_pandas()` | yes | pandas copies into its blocks; chrom and strand are categoricals |
| `to_numpy()`, `to_records()` | yes | a structured array / a list of tuples |
| `save()` / `load()` | to and from disk | parquet |

```python
np.shares_memory(L.starts, L.to_arrow().column("start").to_numpy())   # -> True
np.shares_memory(L.starts, L.to_polars()["start"].to_numpy())         # -> True
np.shares_memory(L.starts, L.to_pandas()["start"].to_numpy())         # -> False
np.shares_memory(df["start"].to_numpy(), gb.Loci.from_frame(df).starts)  # -> False
```

---

## Round-trip rules
{: .sec-navy }

`from_X(L.to_X())` gives back the same rows, in the same order, with the same
extra columns, for pandas, polars (eager and lazy), pyarrow, bioframe,
pyranges (sorted input), AnnData, parquet, BED and records. What each format
keeps:

| Format | Coordinates and strand | Extra columns | Order |
|---|---|---|---|
| pandas, polars, pyarrow, parquet | all; `.` strands kept | all, dtypes kept (`None` / `NaN` in object columns survive as nulls) | kept |
| bioframe (through `to_pandas`) | all | all | kept |
| pyranges | all; `.` rows kept in `Strand` | all | grouped by chromosome on pyranges 0.x, see below |
| pybedtools (through `to_bed`) | all | `name` and `score` only (BED6) | kept |
| AnnData `var` | all | all, as `var` columns | kept |
| BED (`to_bed` / `Loci.make`) | all | `name` and `score` by choice | `Loci.make` sorts; `sort=False` keeps |
| records / uids | all | none | kept |
| `Genes.to_gtf` → `Genes.make` | 0-based ↔ 1-based handled | gene_id, transcript_id, gene_name, gene_type, exon_number | — |
| `Pairs.to_bedpe` → `Pairs.make` | both anchors and strands | name, score | kept |

Chromosome names round-trip as given (`chr1` stays `chr1`, `1` stays `1`); a
`Assembly` only maps names to codes.

### The pyranges 0.x row-order caveat

pyranges 0.x stores one DataFrame per chromosome (and strand), so a PyRanges
hands rows back grouped by chromosome, in the order the chromosomes were first
seen. Rows within a chromosome keep their order. Sort the `Loci` first when
the row order matters, or go through pandas / polars, which keep it:

```python
U = gb.Loci.from_records([("chr2", 500, 600), ("chr1", 900, 1100), ("chr1", 100, 200)])
gb.Loci.from_pyranges(pr.PyRanges(U.to_pandas().rename(columns=names))).to_records()
# -> [('chr1', 900, 1100, '.'), ('chr1', 100, 200, '.'), ('chr2', 500, 600, '.')]
gb.Loci.from_frame(U.to_pandas()).equals(U)                          # -> True
```

{: .tip }
> Everything computed from a `Loci` (labels, nearest genes, a column a `Genome`
> measures) is aligned to its rows. Convert the `Loci` last, or carry the uid
> (`to_pandas(uid=True)`) when you must reorder.

---

## Worked examples
{: .sec-purple }

### scATAC peaks: AnnData in, signal back into AnnData

```python
import anndata, numpy as np
adata = anndata.read_h5ad("atac.h5ad")             # var names like chr1:100-200
peaks = gb.Loci.from_anndata(adata)                # var order kept
genome = gb.Genome("scATAC")
genome.add("peaks", peaks)
genome.add("h3k27ac", "k27ac.bw")
genome.measure("peaks", "h3k27ac")                   # the mean signal over each peak
adata.var["H3K27ac"] = genome["peaks"].to_pandas()["h3k27ac"].to_numpy()   # row i is var i
adata.var
# ->                  H3K27ac
#    chr1:900-1100   6.598316
#    chr1:4900-5100  5.051164
#    chr2:500-600    2.000000
#    chr1:1900-2100  8.553426
```

`from_anndata` keeps the order of `var`, so the column goes back without a
join.

### polars and bioframe in one pipeline

```python
import polars as pl, bioframe as bf
cre = gb.Loci.from_frame(pl.scan_csv("peaks.tsv", separator="\t").filter(pl.col("score") > 25))
rows, dist = cre.nearest(gb.Genes.make("genes.gtf").tss)        # (row in the TSS table, distance)
cre["tss_distance"] = dist
report = bf.cluster(cre.to_pandas(), min_dist=1000)             # bioframe's clustering
tidy = cre.to_polars().with_columns(pl.col("tss_distance").log1p().alias("log_d"))
tidy.select("name", "tss_distance").rows()
# -> [('p3', 2899), ('p4', 949), ('p5', 0), ('p6', 19400), ('p7', 14900)]
```

Related pages: [Loci guide]({{ '/guide/loci/' | relative_url }}),
[Genome guide]({{ '/guide/genome/' | relative_url }}),
[API → interop]({{ '/api/interop/' | relative_url }}),
[Concepts → Tables]({{ '/design/tables/' | relative_url }}).

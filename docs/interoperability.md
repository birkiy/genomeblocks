---
title: Interoperability
layout: default
nav_order: 4.5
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
numpy columns on one `Genome`, 0-based half-open, strict names, one row per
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
| a parquet file written by `save` | `Loci.load(path)` |
| pandas DataFrame, polars DataFrame or LazyFrame, pyarrow Table | `Loci.from_frame(df)` (also `from_pandas`, `from_polars`, `from_arrow`) |
| a bioframe frame | `Loci.from_bioframe(df)` |
| a PyRanges (0.x or 1.x) | `Loci.from_pyranges(gr)` |
| a pybedtools `BedTool` | `Loci.from_bedtool(bt)`: a BedTool on a file is read from the file, in file order |
| a dict of equal-length columns, a numpy structured array | `Loci.from_frame(d)` |
| any object with `__arrow_c_stream__` or `__dataframe__` (DuckDB relations, modin, cuDF, ...) | `Loci.from_frame(obj)`, through narwhals |
| an AnnData | `Loci.from_anndata(adata, axis="var")`: chrom / start / end columns, else parsed from the names |
| `Locus` objects, `(chrom, start, end[, strand])` tuples, region strings, uids | `Loci.from_records(items)`, `Loci.from_uids(uids)` |
| numpy arrays of codes, starts and ends | `Loci(codes, starts, ends, strands, genome=g)` |
| a `.chrom.sizes` file, a FASTA | `Genome.from_sizes(path)`, `Genome.from_fasta(path)`, then `Loci.tile_genome(...)` |

Every reader takes `genome=` (to code chromosomes on a shared `Genome`) and,
except `tile` / `tile_genome`, `on_duplicate=` (`"raise"`, the default, or
`"first"` to keep the first row of a repeated interval). `keep=True` (the
default of the frame readers) keeps every other column; a list keeps those;
`keep=False` keeps only the coordinates.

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
bigWig, a cooler or a `chrom_sizes`), a naming-style mismatch (`chr1` against
`1`, `chrM` against `MT`) raises `ValueError` naming both styles and the fix.
Rename a table once with `rename_chroms`; `Genome.match_names` gives the
mapping:

```python
ens = gb.Loci.from_frame(pd.DataFrame({"chrom": ["1", "2"], "start": [1000, 0], "end": [1050, 1000]}))
mapping = L.genome.match_names(ens.genome.names)[1]
mapping, (L & ens.rename_chroms(mapping)).uid.tolist()
# -> ({'1': 'chr1', '2': 'chr2'}, ['chr1:900-1100(.)', 'chr2:500-600(.)'])
```

### Files

| Format | Read with | Notes |
|---|---|---|
| BED, narrowPeak, broadPeak (`.gz`) | `Loci.make(path)` | blank, `#`, `track`, `browser` lines skipped; `keep=True` names the standard columns (`name`, `score`, `signalValue`, `pValue`, `qValue`, `peak`) |
| CSV / TSV with a header row | `Loci.from_frame(pl.read_csv(path, separator=...))` | any column names `from_frame` recognises |
| parquet (`Loci.save`) | `Loci.load(path)` | chrom / strand are dictionary columns |
| BEDPE (`.gz`) | `Pairs.make(path)` | six anchor columns, then name, score, strand1, strand2 |
| GTF / GFF3 (`.gz`), GENCODE / Ensembl / RefSeq | `Genes.make(path)` | 1-based starts become 0-based |
| UCSC genePred (refGene, refFlat, knownGene) | `Genes.make_ucsc(path)` | already 0-based |
| 4DN `.pairs`, HiC-Pro allValidPairs, Juicer medium | `Loci.count_pairs`, `count_pairs_2d`, `bedpe.read_pairs_chunks` | format detected from the first data line |
| FASTA (`.fai` built when missing; `.gz` / `.bgz` read into memory) | `Loci.sequences`, `Loci.gc`, `gb.read_fasta`, `Genome.from_fasta` | a path or a `{chrom: str}` dict |
| bigWig | `Loci.signal`, `genomeblocks.browser` | paths, a `{name: path}` dict, or open pybigtools handles |
| `.chrom.sizes` | `Genome.from_sizes`, `Loci.tile_genome` | also a dict, a Series or a cooler |
| `.mcool` / `.cool` | `Contacts.open`, `Architecture.add_mcool` | through cooler |
| BAM | `genomeblocks.bam`, `genomeblocks.browser` | through pysam |
| UCSC chain | `Loci.liftover` | needs pyliftover |
| JASPAR, jaspar16, TRANSFAC, uniprobe, MEME | `gb.load_motifs(path, format=...)` | a `Library` |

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
| `Loci` | chrom, start, end, strand + extra columns | `to_pandas(uid=False)`, `to_polars`, `to_arrow`, `to_numpy`, `to_records`, `to_bed(path, name=, score=)`, `to_fasta(path, fasta)`, `to_bigwig(path, values)`, `save(path)` (parquet) |
| `Genes` | one of its tables (`"genes"` by default; `"transcripts"`, `"links"`, `"spans"`, `"tss"`, `"features"`) | `to_pandas(table)`, `to_polars(table)`, `to_arrow(table)`, `to_gtf(path)`, `to_bed12(path)`, `save(dir)` |
| `Pairs` | the BEDPE table | `to_pandas`, `to_polars`, `to_arrow`, `to_numpy`, `to_bedpe(path)`, `save(path)`; `P.anchors` is a `Loci` |
| `Architecture` | the edge table (src, tgt, uid1, uid2, chrom1, chrom2, cis + edge columns) | `to_pandas` / `edges_frame`, `to_polars`, `to_arrow`, `vertices_frame`, `to_scipy(weight)`, `graph()` (graph-tool), `save(dir)` |
| `Atlas` | one row per track | `to_pandas`, `to_polars`, `to_arrow`, `save(path)` |
| `Expression` | the expression matrix | `to_pandas(layer, long=)`, `to_polars`, `to_arrow`, `save(path)` |
| `Library` (motifs) | name, description, width, consensus | `to_pandas`, `to_polars`, `to_arrow`, `to_meme(path)`, `to_jaspar(path)` |

Every container also has `shape`, `columns`, `head()`, `tail()`,
`describe()`, a short `repr` and an HTML table in notebooks.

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

The same holds for `Genes` (its genes table), `Pairs`, `Architecture` (its
edge table), `Atlas` (its track table), `Expression` and `Library`:
`duckdb.sql("select count(*) from A where cis")` counts the cis edges of an
Architecture.

{: .note }
> altair 6 reads frames through narwhals and cannot consume
> interchange-only objects, which is why the containers also expose
> `__narwhals_dataframe__`.

---

## Library by library
{: .sec-navy }

| Library / object | In | Out |
|---|---|---|
| **pandas** DataFrame | `Loci.from_frame(df)`, `Genes.from_frame(gtf_df)`, `Pairs.from_frame(bedpe_df)`, `Architecture.from_frame(loci, edges_df)` | `to_pandas()` on every container; `Loci.to_pandas(uid=True)` adds the uid |
| **polars** DataFrame / LazyFrame | the same readers (a LazyFrame is collected once) | `to_polars()` (through Arrow; numeric columns are not copied) |
| **pyarrow** Table | the same readers, `Loci.from_arrow` | `to_arrow()`, `save()` (parquet) |
| **bioframe** | `Loci.from_bioframe(df)` | `L.to_pandas()`: bioframe's column names (`chrom`, `start`, `end`), read by every `bioframe` function |
| **pyranges** 0.x / 1.x | `Loci.from_pyranges(gr)`, `Genes.from_frame(pr.read_gtf(path))` | `pr.PyRanges(df)` on `L.to_pandas()` renamed to `Chromosome / Start / End / Strand` |
| **pybedtools** `BedTool` | `Loci.from_bedtool(bt)`: a BedTool on a BED-like file is read from the file (header lines skipped, file order kept, extra columns kept); others through their frame | `pybedtools.BedTool(L.to_bed(path))` |
| **AnnData** (scATAC) | `Loci.from_anndata(adata, axis='var')`: chrom / start / end columns, else names `chr1:100-200`, `chr1-100-200`, `chr1_100_200`; `Expression.from_anndata` | `AnnData(X, var=L.to_pandas().set_index(L.names))`; `interop.cube_to_anndata(S, L, tracks)` |
| **Biopython** | `Bio.motifs` objects in `load_motifs` | — |
| **lightmotif** | the motif scanning engine; lightmotif motif objects in `load_motifs` | — |
| **xarray** | — | `interop.cube_to_xarray(S, L, tracks, flank=)`: `(region, track, bin)` with chrom / start / end coordinates and bin centres in bp |
| **pybigtools** | open handles anywhere a bigWig path goes (`Loci.signal`, `browser`, `call_se`) | `Loci.to_bigwig`, `signal.write_bigwig` write with pybigtools |
| **pysam** | BAM files in `genomeblocks.bam` | — |
| **cooler** | `.cool` / `.mcool` files through `Contacts` | — |
| **scipy.sparse** | `Architecture.from_scipy(loci, M)` | `A.to_scipy(weight)`: a symmetric matrix over the rows |
| **graph-tool** | — | `A.graph()`: the graph-tool graph (vertex *i* = row *i*), built on demand |
| **duckdb, seaborn, plotly, altair, marimo** | — | take any container as is through the protocols |
| **R / anything that reads parquet** | — | `save()` on `Loci`, `Genes`, `Pairs`, `Architecture`, `Atlas`, `Expression` |

### pandas, polars, pyarrow

```python
G = gb.Genes.make("genes.gtf")
G.to_pandas("transcripts").columns.tolist()
# -> ['chrom', 'start', 'end', 'strand', 'tss_start', 'transcript_id', 'gene', 'gene_id', 'gene_name', 'span', 'tss']
P = gb.Pairs.make("loops.bedpe")
pl.DataFrame(P).shape                 # -> (4, 10)
A = gb.Architecture.make(cre, P, r=100, verbose=False)
A.to_pandas().columns.tolist()
# -> ['src', 'tgt', 'uid1', 'uid2', 'chrom1', 'chrom2', 'cis', 'w', 'd']
B = gb.Architecture.from_frame(A.loci, A.edges_frame())      # src/tgt rows, or uid1/uid2
B.src.tolist() == A.src.tolist() and B.tgt.tolist() == A.tgt.tolist()   # -> True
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

### Biopython and motifs

```python
from Bio import motifs as bm
lib = gb.load_motifs("motifs.jaspar")                # Library(2 motifs: M1, M2)
with open("motifs.jaspar") as fh:
    bio = list(bm.parse(fh, "jaspar"))               # Biopython's own parser
gb.load_motifs(bio).names                            # -> ['M1', 'M2']
M = cre.scan_motifs_matrix("genome.fa", bio, r=50, threshold=7.0, norm=False)
M.shape, M.index.name                                # -> ((7, 2), 'uid')
```

`load_motifs` also takes lightmotif motifs, a `{name: matrix}` dict (4 x W or
W x 4, counts or probabilities) or bare arrays (`motif1`, `motif2`, ...).

### xarray and signal cubes

`Loci.signal` returns a `(rows, tracks, bins)` numpy cube aligned to the
rows. Three converters give it coordinates:

```python
from genomeblocks import interop
S = cre.signal("signal2.bw", n_bins=10, flank=250, verbose=False)   # (7, 1, 10) float32
da = interop.cube_to_xarray(S, cre, ["ATAC"], flank=250)
da.dims                                # -> ('region', 'track', 'bin')
da.coords["bin"].values[:3]            # -> array([-225., -175., -125.])   bin centres in bp
da.mean("bin").to_pandas().shape       # -> (7, 1)   per-region means, indexed by region name

interop.cube_to_pandas(S, cre, ["ATAC"]).shape     # -> (7, 10)   (track, bin) columns
interop.cube_to_anndata(S, cre, ["ATAC"]).shape    # -> (1, 7)    tracks as obs, loci as var
```

### bigWig and FASTA sources

```python
import pybigtools
S1 = cre.signal({"ATAC": pybigtools.open("signal2.bw", "r")}, n_bins=10, flank=250, verbose=False)
np.allclose(S, S1)                                # -> True

cre.sequences(gb.read_fasta("genome.fa")) == cre.sequences("genome.fa")    # a {chrom: str} dict
# -> True
```

A bigWig is a path, a `{name: path}` dict or an open pybigtools handle; a
FASTA is a path or a `{chrom: str}` dict. A source that genomeblocks opens from
a path is closed before the call returns; one you pass in is left open.

### Graph libraries

```python
import scipy.sparse.csgraph as csg
A.ep["w"] = [5.0, 3.0, 2.0, 1.0]      # replace the edge column (add_mcool fills it from a .cool)
M = A.to_scipy("w")                   # symmetric CSR over the rows; to_scipy(None) is 1 per edge
csg.connected_components(M, directed=False)[1]          # -> array([0, 1, 0, 2, 1, 0, 0], dtype=int32)
gb.Architecture.from_scipy(A.loci, M).ep["w"].tolist()  # -> [5.0, 3.0, 2.0, 1.0]
g = A.graph()                         # a graph-tool Graph: vertex i = row i, edge columns as edge properties
g.num_vertices(), g.num_edges()       # -> (7, 4)   every row of A.loci is a vertex
```

---

## What copies and what does not
{: .sec-navy }

A `Loci` owns its columns, and they are read-only. Every reader copies out of
the input, so a table you pass is never aliased: changing the frame afterwards
does not change the `Loci`, and `L["score"] = ...` does not change your frame.
Arrays shared within genomeblocks (slices, `head`, `copy`, the columns `slop`
keeps) are safe to share because nothing can write into them; see
[Design → Tables]({{ '/design/tables/' | relative_url }}).

| Converter | Copies? | Why |
|---|---|---|
| `from_frame` and every `from_*` | yes | starts and ends are cast to int64, chromosomes are encoded to codes |
| `to_arrow()` | **no** for start, end and numeric extra columns | pyarrow wraps the numpy buffers; chrom / strand are small dictionary arrays; object columns become Arrow strings (copied, `None` / `NaN` → null) |
| `to_polars()` | **no** for the numeric columns | built from `to_arrow()` |
| `__arrow_c_stream__`, `__dataframe__`, `__narwhals_dataframe__` | as `to_arrow()` | |
| `to_pandas()` | yes | pandas copies into its blocks; chrom and strand are categoricals |
| `to_numpy()`, `to_records()` | yes | a structured array / a list of tuples |
| `cube_to_xarray` | **no** | the DataArray wraps the cube |
| `cube_to_pandas`, `cube_to_anndata` | yes / reduced | reshaped or aggregated over bins |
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
| `Architecture.edges_frame` → `from_frame` | vertex rows (or uids) | numeric edge columns | canonical (sorted into cis blocks) |

Chromosome names round-trip as given (`chr1` stays `chr1`, `1` stays `1`); a
`Genome` only maps names to codes.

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
> Everything computed from a `Loci` (a signal cube, a motif matrix, labels, an
> Architecture's vertex columns) is aligned to its rows. Convert the `Loci`
> last, or carry the uid (`to_pandas(uid=True)`) when you must reorder.

---

## Worked examples
{: .sec-purple }

### scATAC peaks: AnnData in, signal back into AnnData

```python
import anndata, numpy as np
adata = anndata.read_h5ad("atac.h5ad")             # var names like chr1:100-200
peaks = gb.Loci.from_anndata(adata)                # var order kept
S = peaks.signal({"H3K27ac": "k27ac.bw"}, n_bins=1, span=True, verbose=False)
adata.var["H3K27ac"] = S[:, 0, 0]                  # row i of S is var i
adata.varm["H3K27ac_profile"] = peaks.signal("k27ac.bw", n_bins=50, flank=1000, verbose=False)[:, 0, :]
adata.varm["H3K27ac_profile"].shape
# -> (4, 50)
```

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

### An Architecture as a sparse matrix, and back

```python
import scipy.sparse.csgraph as csg
A = gb.Architecture.make(gb.Loci.make("peaks.bed", keep=True), gb.Pairs.make("loops.bedpe"), r=100, verbose=False)
M = A.to_scipy(None)                               # 1 per edge, symmetric, row i = vertex i
hops = csg.shortest_path(M, unweighted=True, directed=False)
A.vp["hops_from_0"] = hops[0]                      # back as a vertex column
A.vertices_frame()[["chrom", "start", "end", "hops_from_0"]].values.tolist()
# -> [['chr1', 900, 1100, 0.0], ['chr1', 1900, 2100, inf], ['chr1', 4900, 5100, 1.0], ['chr1', 10900, 11100, inf], ['chr2', 500, 600, 1.0], ['chr2', 5000, 5100, 2.0]]
```

Related pages: [Loci guide]({{ '/guide/loci/' | relative_url }}),
[API → interop]({{ '/api/interop/' | relative_url }}),
[Design → Tables]({{ '/design/tables/' | relative_url }}).

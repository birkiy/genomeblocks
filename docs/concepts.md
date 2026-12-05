---
title: Concepts
layout: default
nav_order: 4
has_children: true
has_toc: false
permalink: /concepts/
---

# Concepts
{: .no_toc }

The model behind `genomeblocks` and the rules it is built on. Read this before the guides. It explains why the API looks the way it does, and the pages under it show how each table works inside.
{: .fs-5 .fw-300 }

## Table of contents
{: .no_toc .text-delta }

1. TOC
{:toc}

The examples run on the small files that the [Quickstart]({{ '/quickstart/' | relative_url }}#0-the-example-files) writes. Outputs follow `# ->`.

---

## A relational model for regulatory genomic data
{: .sec-green }

Almost every regulatory genomics dataset is a projection onto the genome. Peaks, signals, motifs, and variants land on the linear sequence in 1D. Loops and contact maps land on pairs of positions in 3D. Gene records and expression have no position of their own and reach the genome through a start site. A real question crosses several of these projections, and underneath the formats it always has the same shape. It selects some elements, follows how they relate to elements of another dataset, and counts what it finds. Yet each dataset arrives in its own format with its own tool, package, and table. As a result, this shared genomic shape is buried in hand-written joins on names and coordinate strings, rewritten for every analysis.

Genomeblocks makes that shape the interface. It first abstracts the data into one row-based model. Each distinct interval is a row in a table along the linear genome, and its row number is its key. A 1D dataset is a set of rows or a matrix on those rows. A 3D dataset is a set of row pairs. Anything without a position is a record that points to a row. Every object in the library follows this rule, so a join is array indexing, and a new analysis is a few array operations instead of a pipeline of files. It then abstracts the analysis. Datasets become blocks. Blocks meet by overlap, by a shared key, or through loops, and any other relation is declared once. Any question is then an expression over blocks, written with three operators that keep the rows that meet another block, drop them, or join the two, with filters and aggregates beside them. The operators see only rows and relations, so the same expression works whatever assay sits behind a block.

The rest of this page takes the two abstractions in turn. First the row rule that every table follows, then blocks and the operators that ask questions of them.

---

## The package at a glance
{: .sec-navy }

<figure class="gb-fig"><div class="gb-fig-body">
{% include diagrams/overview.svg %}
</div><figcaption>
<strong>Cell, tables, core, engines, and the way in and out.</strong> A <code>Cell</code> holds tables as named blocks and answers questions over them with three operators. A bigWig and a contact matrix are blocks without rows, measured onto the rows of the others. Two blocks meet by overlap, through a <code>Pairs</code> block, on a key column or by a column of row numbers. The <em>core</em> is three classes. <code>Genome</code> maps chromosome names to integer codes, <code>Loci</code> holds each interval once as read-only numpy columns, and a <code>Locus</code> is one row read from them. Two <em>tables</em> are built on these three. <code>Genes</code> is three record tables pointing by row into three interval tables, and <code>Pairs</code> holds loops that point to rows of one anchor table. Whole-set work runs on one library per family, with no engine argument. The libraries are the numpy interval kernels, pybigtools, the <code>.fai</code> + mmap FASTA reader, polars, scipy's sparse matrices and h5py. One reader per kind of input builds a table once. Tables leave through <code>to_*</code> methods, writers and the Arrow and dataframe protocols.
</figcaption></figure>

---

## The row rule
{: .sec-green }

| A dataset that is | Becomes | In the library |
|---|---|---|
| a set of intervals on the genome | rows of a table, each distinct interval once | `Loci` |
| a measurement on those intervals | a column, or a matrix with one row per row | a column of a `Loci` or of a block |
| pairs of positions | pairs of row numbers of one table | `Pairs` |
| a contact map | a value on each pair of rows that a pairs block joins | a column of those pairs, measured from a contacts block |
| something without a position | a record with a column of row numbers | the tables of a `Genes`, a records block |

### An interval is a row

A `Loci` is four numpy columns on a `Genome`, plus named columns.

```python
import genomeblocks as gb

cre = gb.Loci.make("atac.narrowPeak", keep=["name", "signalValue"])
cre.codes        # -> array([0, 0, 0, 0, 0, 0], dtype=int32)                    chromosome codes of the Genome
cre.starts       # -> array([ 11000,  31000,  51700,  71800, 121000, 151000])   0-based
cre.ends         # -> array([ 11600,  31600,  52400,  72300, 121500, 151600])   exclusive
cre.strands      # -> array([0, 0, 0, 0, 0, 0], dtype=int8)                     0 '.', 1 '+', 2 '-'
list(cre.cols)   # -> ['name', 'signalValue']
```

The row number is the key. Nothing is looked up by name or by a coordinate string. Row *i* of a `Loci` is row *i* of every column computed from it. The uid, written `chr19:11000-11600(.)`, names one row for lookups and exports, and the tables do not rely on it.

### A join is array indexing

Relating two tables gives two arrays of row numbers. Any column of either table is then one indexing step away.

```python
sites = gb.Loci.make("gwas.vcf", keep=["id", "P"])

rows, hits = sites.overlap_pairs(cre)      # row of sites, row of cre, for every overlap
rows, hits                                 # -> (array([0, 1, 3]), array([0, 1, 4]))
cre["name"][hits]                          # -> array(['e1', 'e2', 'e3'], dtype=object)
sites["P"][rows]                           # -> array([3.e-12, 4.e-09, 2.e-03])
```

A filter is a boolean mask over the rows.

```python
mask = cre["signalValue"] > 10             # -> array([ True,  True,  True,  True, False, False])
cre.take(mask)                             # -> Loci(n=4, chroms=1, sorted, cols=[name, signalValue])
```

### Each interval once

A `Loci` never holds two rows with the same chromosome, start, end and strand. That is what makes a row number a key. A repeat raises, or keeps the first row when asked.

```python
try:
    gb.Loci.from_records([("chr19", 100, 200), ("chr19", 100, 200)])
except ValueError as error:
    print(error)
# -> 1 row repeats an earlier interval; the first is chr19:100-200(.) (row 1). A Loci holds each
# -> interval once: pass on_duplicate='first' to keep the first row of each interval

gb.Loci.from_records([("chr19", 100, 200), ("chr19", 100, 200)], on_duplicate="first")
# -> Loci(n=1, chroms=1)
```

A dataset with several records at one interval is a set of records that point to rows, which is the next case.

### A record points to a row

A gene has no single position. A `Genes` holds gene and transcript records, and each record holds row numbers of interval tables.

```python
genes = gb.Genes.make("genes.gtf")

genes.genes["gene_name"]     # -> array(['KLK3', 'KLK2', 'KLK4'], dtype=object)
genes.genes["tss"]           # -> array([0, 1, 2])   rows of genes.tss
genes.tss.starts[genes.genes["tss"]]
# -> array([52000, 72000, 95999])
genes.transcripts["gene"]    # -> array([0, 1, 2])   rows of genes.genes
```

Two transcripts that start at the same base share one row of `genes.tss`. Expression is the same case. It is a column on the gene records, and it reaches the genome through the `tss` pointer.

### A loop is a pair of rows

A `Pairs` holds each anchor once in one `Loci`, and a loop is two row numbers of it.

```python
loops = gb.Pairs.make("loops.bedpe")

loops.a, loops.b                          # -> (array([0, 1, 1, 4]), array([2, 2, 3, 5]))
loops.anchors.starts[loops.a]             # -> array([ 10000,  30000,  30000, 120000])
loops.anchors.starts[loops.b]             # -> array([ 50000,  50000,  70000, 150000])
```

---

## Blocks and questions
{: .sec-purple }

The row rule makes every dataset look the same. A `Cell` then makes every question look the same.

```python
cell = gb.Cell("LNCaP", genome="hg38")
cell.add("cre", cre)                                # a block is a table under a name
cell.add("genes", genes)                            # gene records, and one promoter each
cell.add("snps", sites, key="id")
cell.add("loops", loops)

klk3 = cell.snps & (cell.cre & cell.genes["KLK3"] @ cell.loops)    # a question is an expression over blocks
klk3.to_pandas()["id"].tolist()
# -> ['rs1', 'rs2']
```

- A **block** is one of six kinds. Intervals, points, records, pairs, signal and contacts. A `Genes` gives two blocks, the gene records and their promoters.
- Two blocks **meet** row by row, and nothing has to be declared for it. Two blocks with positions meet by overlap. A pairs block named between two blocks joins the rows at its two ends. A table with a key meets a table that holds that column, and a gene record stands at its promoter. `cell.relate` declares the rest, such as a column of row numbers.
- A **question** is an expression of three operators. `a & b` keeps the rows of `a` that meet a row of `b`, `a - b` keeps the rows of `a` that meet none, and `a @ b` is the pairs of rows that meet. `count` and `sum` reduce a join to one value per row, and `|` and `^` combine rows. A question is a table, and each step computes its rows as it is written.

The question above reads from the inside out. `cell.genes["KLK3"] @ cell.loops` is the gene seen through the loops at its promoter, `cell.cre & ...` keeps the regions those loops reach, and `cell.snps & ...` keeps the variants in those regions. The operators see rows only. The question does not know that `cre` came from ATAC-seq or that `loops` came from HiChIP. The [Cell guide]({{ '/guide/cell/' | relative_url }}) covers every operator.

Every step returns a table, a numpy array or a frame, and the next step takes it unchanged. A question is the table of its rows, or of its pairs for a join. Each operator returns a new question and computes its rows as it is written, and `collect` gives the routes.

---

## The rules every call follows
{: .sec-navy }

### One `Genome` per table, checked on contact

Each table carries a `Genome` that maps chromosome names to integer codes. Two tables read from two files have two `Genome` objects. When they meet, one is re-coded onto the other, so there is no session-wide genome to set up.

```python
cre.genome                      # -> Genome(1 chroms: chr19)
cre.genome is sites.genome      # -> False
len(cre & sites)                # -> 3
```

Where two sets of chromosome names meet, they are checked. Another naming style raises and names the fix. Rows on chromosomes the other side lacks give one warning with their count. The same check runs between two tables, a table and a region, a table and a FASTA, the start windows of a `Genes` and a bigWig, and a block and a contact matrix. A mismatch never turns silently into an empty result.

```python
ensembl = gb.Loci.from_records([("19", 11_100, 11_200)])
try:
    cre & ensembl
except ValueError as error:
    print(error)
# -> chromosome names in another naming style: Ensembl style (19) against UCSC style (chr19);
# -> rename them first with Loci.rename_chroms({'19': 'chr19'})

cre & ensembl.rename_chroms({"19": "chr19"})
# -> Loci(n=1, chroms=1, sorted, cols=[name, signalValue])
```

### Coordinates are 0-based and half-open

Every table stores `[start, end)` as BED does, `Genes` included. A GTF start becomes `start - 1` while parsing. A VCF record at POS becomes `[POS - 1, POS)`. A gene and a peak therefore compare directly.

A start site is the one base `[t, t + 1)` on the strand, with `t = start` on `+` and `t = end - 1` on `-`.

```python
genes["KLK3"].tss, genes["KLK4"].tss
# -> (Locus(chrom='chr19', start=52000, end=52001, strand='+'),
# ->  Locus(chrom='chr19', start=95999, end=96000, strand='-'))
genes.promoters(1000).to_records()
# -> [('chr19', 51000, 53001, '+'), ('chr19', 71000, 73001, '+'), ('chr19', 94999, 97000, '-')]
```

<figure class="gb-fig"><div class="gb-fig-body">
{% include diagrams/coords-tss.svg %}
</div><figcaption>
<strong>0-based, half-open, and the start site rule on one axis.</strong> <code>[2, 6)</code> covers bases 2, 3, 4, 5 and has 6 − 2 = 4 of them. A gene's start site is one base, <code>[8, 9)</code> at the start of a '+' gene and <code>[22, 23)</code> at <code>end − 1</code> of a '−' gene.
</figcaption></figure>

Two intervals overlap when `s1 < e2 and s2 < e1`.

### Inputs are objects

An argument that takes intervals takes a `Loci`. Loops are a `Pairs`, genes are a `Genes`, and one region is a string such as `"chr19:10,000-40,000"` or a `Locus`. A table is built once at the edge of an analysis.

| Build a `Loci` from | With |
|---|---|
| a BED, narrowPeak, broadPeak, bedGraph or VCF file, gzip too | `Loci.make(path)` |
| a pandas, polars or pyarrow frame | `Loci.from_frame(df)` |
| a bioframe frame, a PyRanges, a BedTool, an AnnData | `from_bioframe`, `from_pyranges`, `from_bedtool`, `from_anndata` |
| `(chrom, start, end)` items, region strings, `Locus` objects | `Loci.from_records(items)` |

Anything else raises `TypeError` naming these constructors, so no call guesses what a path, a frame or a tuple was meant to be.

```python
cre.overlap_rows("chr19:10,000-40,000")     # -> array([0, 1])
cre.overlap_rows("chr19:0.01-0.04 Mb")      # -> array([0, 1])
try:
    cre.overlap_rows(("chr19", 0, 2000))
except TypeError as error:
    print(error)
# -> expected a Loci, a region string ('chr1:1,000-2,000') or a Locus, not tuple: build
# -> Locus(chrom, start, end) for one region, or a table with Loci.make / Loci.from_frame / Loci.from_records
```

### Arrays are read-only

Every array a table holds is read-only. A column is replaced, never edited in place. Slices and copies can then share memory, and the indexes a table builds on first use never go stale. Arrays that a call returns are new and yours to write.

```python
try:
    cre["signalValue"][0] = 0
except ValueError as error:
    print(error)
# -> assignment destination is read-only

peaks = cre.copy()                                   # a copy shares the arrays
peaks["signalValue"] = peaks["signalValue"] * 2      # replace the column
peaks["signalValue"]                                 # -> array([24., 50., 80., 36., 12., 18.])
cre["signalValue"]                                   # -> array([12., 25., 40., 18.,  6.,  9.])
```

A table that is a block of a cell keeps the columns it has, because chains were chosen on them. A new column can still be added to it. An existing column is replaced through the cell, with `cell.column("cre", "signalValue", values, overwrite=True)`, or on a copy as above.

### Tables leave as frames

Every table has explicit converters, and other libraries take a table as it is through the Arrow and dataframe protocols. Each table implements `__arrow_c_stream__`, `__dataframe__` and `__narwhals_dataframe__`, and `Loci` also `__array__`, so polars, DuckDB, seaborn, plotly and altair read it directly. `shape`, `columns`, `head()`, `describe()` and `_repr_html_` make it behave like a frame in a notebook.

```python
import polars as pl

cre.to_pandas().shape                                   # -> (6, 6)
pl.DataFrame(cre).shape                                 # -> (6, 6)
gb.Loci.from_frame(cre.to_polars()).equals(cre)         # -> True
```

| Method | Returns |
|---|---|
| `to_pandas()`, `to_polars()`, `to_arrow()` | a DataFrame or a pyarrow Table |
| `to_records()`, `to_numpy()` | tuples, or a structured array |
| `to_bed(path)`, `save(path)` | a BED file, or parquet |

`Pairs` adds `to_bedpe`. `Genes` adds `to_pandas(table)`, `to_gtf` and `to_bed12`. See [Interoperability]({{ '/interoperability/' | relative_url }}).

### Set algebra on intervals

Operators on two `Loci` are set operations by overlap, and each returns a table.

| Operator | Result |
|---|---|
| `a & b` | rows of `a` that overlap `b` |
| `a - b` | rows of `a` that overlap nothing in `b` |
| `a | b` | the union, each interval once |
| `a ^ b` | rows of either that overlap nothing in the other |

```python
(cre & sites)["name"]                           # -> array(['e1', 'e2', 'e3'], dtype=object)
(cre - genes.promoters(1000))["name"]           # -> array(['e1', 'e2', 'e3', 'e4'], dtype=object)
```

The blocks of a `Cell` take the same four operators, with the methods `having`, `lacking` and `either` for `&`, `-` and `|`. Two interval blocks compare by overlap there too, and the answer is rows of the block on the left.

```python
(cell.cre - cell.promoters).to_pandas()["name"].tolist()      # -> ['e1', 'e2', 'e3', 'e4']
```

### One engine per family, and no global state

Intervals run on the numpy kernels of genomeblocks, text files on polars, bigWig on pybigtools and contact matrices on h5py. No call takes an engine argument, and no result depends on what else is installed. Nothing has to be configured before the first call. See [Backends]({{ '/backends/' | relative_url }}). FASTA is read through an indexed reader (`.fai` and mmap), and the relations of a `Cell` are scipy sparse matrices.

`import genomeblocks` is light. Public names load on first use, and pandas, polars and scipy are imported inside the calls that need them.

---

## How each table works inside
{: .sec-navy }

The pages under Concepts draw the mechanism of one table each. They show what it stores, the path data takes through it, and why each step costs what it does.

| Page | What it explains |
|---|---|
| [Tables]({{ '/design/tables/' | relative_url }}) | columns and codes, the shared `Genome`, records that point to intervals, parquet |
| [Loci & Locus]({{ '/design/loci/' | relative_url }}) | set algebra on the genome-wide axis, the interval kernels, single-region lookups |
| [Genes]({{ '/design/genes/' | relative_url }}) | GTF and GFF3 into linked interval and record tables, 0-based coordinates, region labels, supported isoforms |
| [BEDPE & pairs]({{ '/design/bedpe/' | relative_url }}) | the `Pairs` table, with each anchor once, loops by row and selections on the anchors |

The `Cell` that relates the tables is covered in the [User Guide]({{ '/guide/cell/' | relative_url }}) and the [API Reference]({{ '/api/cell/' | relative_url }}). The engines and the conversions are under Advanced, in [Backends]({{ '/backends/' | relative_url }}) and [Interoperability]({{ '/interoperability/' | relative_url }}). The [Benchmarks]({{ '/benchmarks/' | relative_url }}) page measures them.

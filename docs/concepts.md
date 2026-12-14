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

## Genomic blocks
{: .sec-green }

A genomic block is any dataset that sits on the genome, together with whatever else it holds. The first half is fixed and the second is free. A block of peaks sits on positions and holds a score. A block of variants sits on positions and holds a p-value. A block of loops sits on two positions and holds a contact count. What they hold differs. How they sit on the genome is all the library needs to know to let them work together.

| Object | Sits on the genome as | Carries |
|---|---|---|
| `Loci` | positions, one base or many | any column |
| `Pairs` | two positions, a mapping between two sets of loci | any column. Loops are one case. A link from a variant to a gene is another |
| `Genes` | start sites, gene bodies and exons | gene and transcript records |
| a table | nothing of its own. It reaches the genome through a key into another block | any column |
| a handle | every position. It is a bigWig, a contact matrix or a file of read pairs on disk | a value that `genome.measure` reads onto the rows of other blocks |

The list is open. `gb.Block(records, at=positions)` makes a block of any records that stand somewhere on the genome, and a class of your own becomes one through a `__genomeblock__` method. A `Genes` is added to a genome by that same route. [A block of your own]({{ '/guide/genome/' | relative_url }}#a-block-of-your-own) shows both.

An `Assembly` and a `Locus` support them. An `Assembly` holds the chromosome names and sizes that positions are written in, and a `Locus` is one position.

Blocks that are put in one `Genome` work together. The algebra acts on where blocks sit, and the columns they carry come along. So a question can cross peaks, variants, loops, genes and an expression table, and filter or sum on any column of any of them.

The rest of this page shows how a block is stored, how blocks meet in a genome, and the rules every call follows.

---

## The package at a glance
{: .sec-navy }

<figure class="gb-fig"><div class="gb-fig-body">
{% include diagrams/overview.svg %}
</div><figcaption>
<strong>Genome, blocks, core, engines, and the way in and out.</strong> A <code>Genome</code> holds datasets as named blocks and answers questions over them with three operators. A block sits on positions (<code>loci</code>), on two positions (<code>pairs</code>) or on none of its own (<code>table</code>). A bigWig and a contact matrix are handles, measured onto the rows of the other blocks. Two blocks meet by overlap, through a <code>Pairs</code> block, on a key column or by a column of row numbers. The <em>core</em> is three classes. <code>Assembly</code> maps chromosome names to integer codes, <code>Loci</code> holds each position once as read-only numpy columns, and a <code>Locus</code> is one row read from them. Two more objects are built on these three. <code>Genes</code> is a gene model, three record tables pointing by row into three tables of positions. <code>Pairs</code> holds two positions per row as two pointers into one anchor table. Whole-set work runs on one library per family, with no engine argument. The libraries are the numpy interval kernels, pybigtools, the <code>.fai</code> + mmap FASTA reader, polars, scipy's sparse matrices and h5py. One reader per kind of input builds a table once. Tables leave through <code>to_*</code> methods, writers and the Arrow and dataframe protocols.
</figcaption></figure>

---

## Inside a block
{: .sec-green }

A block is stored as a table, and a row number is its key. This is what makes a join between two blocks a matter of array indexing.

| A dataset that | Is stored as | In the library |
|---|---|---|
| sits on positions | rows of a table, each distinct position once | `Loci` |
| measures those positions | a column, with one value per row | a column of a `Loci` or of a block |
| sits on two positions | two row numbers of one table of positions | `Pairs` |
| is a contact map | a value on each pair of rows that a pairs block joins | a column of those pairs, measured from a handle |
| has no position | a table with a key, or with a column of row numbers | the tables of a `Genes`, a table block |

### A position is a row

A `Loci` is four numpy columns on an `Assembly`, plus named columns.

```python
import genomeblocks as gb

cre = gb.Loci.read("atac.narrowPeak", keep=["name", "signalValue"])
cre.codes        # -> array([0, 0, 0, 0, 0, 0], dtype=int32)                    chromosome codes of the Assembly
cre.starts       # -> array([ 11000,  31000,  51700,  71800, 121000, 151000])   0-based
cre.ends         # -> array([ 11600,  31600,  52400,  72300, 121500, 151600])   exclusive
cre.strands      # -> array([0, 0, 0, 0, 0, 0], dtype=int8)                     0 '.', 1 '+', 2 '-'
list(cre.cols)   # -> ['name', 'signalValue']
```

The row number is the key. Nothing is looked up by name or by a coordinate string. Row *i* of a `Loci` is row *i* of every column computed from it. The uid, written `chr19:11000-11600(.)`, names one row for lookups and exports, and the tables do not rely on it.

### A join is array indexing

Relating two tables gives two arrays of row numbers. Any column of either table is then one indexing step away.

```python
sites = gb.Loci.read("gwas.vcf", keep=["id", "P"])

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
genes = gb.Genes.read("genes.gtf")

genes.genes["gene_name"]     # -> array(['KLK3', 'KLK2', 'KLK4'], dtype=object)
genes.genes["tss"]           # -> array([0, 1, 2])   rows of genes.tss
genes.tss.starts[genes.genes["tss"]]
# -> array([52000, 72000, 95999])
genes.transcripts["gene"]    # -> array([0, 1, 2])   rows of genes.genes
```

Two transcripts that start at the same base share one row of `genes.tss`. Expression has no position either. It is a table keyed by `gene_name`, and it reaches the genome through the gene records and their `tss` pointer.

### A loop is a pair of rows

A `Pairs` holds each anchor once in one `Loci`, and a loop is two row numbers of it.

```python
loops = gb.Pairs.read("loops.bedpe")

loops.a, loops.b                          # -> (array([0, 1, 1, 4]), array([2, 2, 3, 5]))
loops.anchors.starts[loops.a]             # -> array([ 10000,  30000,  30000, 120000])
loops.anchors.starts[loops.b]             # -> array([ 50000,  50000,  70000, 150000])
```

---

## The genome and its algebra
{: .sec-purple }

Every block is stored the same way. A `Genome` then makes every question look the same.

```python
genome = gb.Genome("LNCaP", assembly="hg38")
genome.add("cre", cre)                                # a block under a name
genome.add("genes", genes)                            # gene records, and one promoter each
genome.add("snps", sites, key="id")
genome.add("loops", loops)

klk3 = genome.snps & (genome.cre & genome.genes["KLK3"] @ genome.loops)    # a question is an expression over blocks
klk3.to_pandas()["id"].tolist()
# -> ['rs1', 'rs2']
```

- A **block** is anything that can say how it reaches the genome. `genome.blocks` gives that as `loci`, `pairs`, `table` or `handle`. A `Genes` gives two blocks, the gene table and one promoter per gene.
- Two blocks **meet** row by row, and nothing has to be declared for it. Two blocks with positions meet by overlap. A pairs block named between two blocks joins the rows at its two ends. A table with a key meets a table that holds that column, and a gene record stands at its promoter. `genome.relate` declares the rest, such as a column of row numbers.
- A **question** is an expression of three operators. `a & b` keeps the rows of `a` that meet a row of `b`, `a - b` keeps the rows of `a` that meet none, and `a @ b` is the pairs of rows that meet. `count` and `sum` reduce a join to one value per row, and `|` and `^` combine rows. A question is a table, and each step computes its rows as it is written.

The question above reads from the inside out. `genome.genes["KLK3"] @ genome.loops` is the gene seen through the loops at its promoter, `genome.cre & ...` keeps the regions those loops reach, and `genome.snps & ...` keeps the variants in those regions. The operators see rows only. The question does not know that `cre` came from ATAC-seq or that `loops` came from HiChIP. The [Genome guide]({{ '/guide/genome/' | relative_url }}) covers every operator.

Every step returns a table, a numpy array or a frame, and the next step takes it unchanged. A question is the table of its rows, or of its pairs for a join. Each operator returns a new question and computes its rows as it is written, and `collect` gives the routes.

---

## The rules every call follows
{: .sec-navy }

### One `Assembly` per table, checked on contact

Each table carries an `Assembly` that maps chromosome names to integer codes. Two tables read from two files have two `Assembly` objects. When they meet, one is re-coded onto the other, so there is no session-wide genome to set up.

```python
cre.assembly                      # -> Assembly(1 chroms: chr19)
cre.assembly is sites.assembly      # -> False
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
| a BED, narrowPeak, broadPeak, bedGraph or VCF file, gzip too | `Loci.read(path)` |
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
# -> Locus(chrom, start, end) for one region, or a table with Loci.read / Loci.from_frame / Loci.from_records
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

A table that is a block of a genome keeps the columns it has, because chains were chosen on them. A new column can still be added to it. An existing column is replaced through the genome, with `genome.column("cre", "signalValue", values, overwrite=True)`, or on a copy as above.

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

The blocks of a `Genome` take the same four operators, with the methods `having`, `lacking` and `either` for `&`, `-` and `|`. Two loci blocks compare by overlap there too, and the answer is rows of the block on the left.

```python
(genome.cre - genome.promoters).to_pandas()["name"].tolist()      # -> ['e1', 'e2', 'e3', 'e4']
```

### One engine per family, and no global state

Intervals run on the numpy kernels of genomeblocks, text files on polars, bigWig on pybigtools, contact matrices on h5py and read pairs on pyarrow's CSV reader. No call takes an engine argument, and no result depends on what else is installed. Nothing has to be configured before the first call. See [Backends]({{ '/backends/' | relative_url }}). FASTA is read through an indexed reader (`.fai` and mmap), and the relations of a `Genome` are scipy sparse matrices.

`import genomeblocks` is light. Public names load on first use, and pandas, polars and scipy are imported inside the calls that need them.

---

## How each table works inside
{: .sec-navy }

The pages under Concepts draw the mechanism of one table each. They show what it stores, the path data takes through it, and why each step costs what it does.

| Page | What it explains |
|---|---|
| [Tables]({{ '/design/tables/' | relative_url }}) | columns and codes, the shared `Assembly`, records that point to intervals, parquet |
| [Loci & Locus]({{ '/design/loci/' | relative_url }}) | set algebra on the genome-wide axis, the interval kernels, single-region lookups |
| [Genes]({{ '/design/genes/' | relative_url }}) | GTF and GFF3 into linked interval and record tables, 0-based coordinates, region labels, supported isoforms |
| [BEDPE & pairs]({{ '/design/bedpe/' | relative_url }}) | the `Pairs` table, with each anchor once, loops by row and selections on the anchors |

The `Genome` that relates the tables is covered in the [User Guide]({{ '/guide/genome/' | relative_url }}) and the [API Reference]({{ '/api/genome/' | relative_url }}). The engines and the conversions are under Advanced, in [Backends]({{ '/backends/' | relative_url }}) and [Interoperability]({{ '/interoperability/' | relative_url }}). The [Benchmarks]({{ '/benchmarks/' | relative_url }}) page measures them.

---
title: Design
layout: default
nav_order: 8
has_children: true
has_toc: false
permalink: /design/
---

# Design
{: .no_toc }

How genomeblocks works inside: what each table stores, the path data takes
through it, and why each step costs what it does. Every page draws the
mechanism. The [User Guide]({{ '/guide/' | relative_url }}) and [API Reference]({{ '/api/' | relative_url }}) cover how to
call it, and the [Benchmarks]({{ '/benchmarks/' | relative_url }}) page measures it.
{: .fs-5 .fw-300 }

## The package at a glance
{: .sec-navy }

<figure class="gb-fig"><div class="gb-fig-body">
{% include diagrams/overview.svg %}
</div><figcaption>
<strong>Cell, tables, core, engines, and the way in and out.</strong> A <code>Cell</code> holds tables as named blocks, the relations between their rows and chains that walk them. A bigWig and a contact matrix are blocks without rows, measured onto the rows of the others. A relation is made by overlap, through a <code>Pairs</code> block, on a shared column or by a column of row numbers. The <em>core</em> is three classes. <code>Genome</code> maps chromosome names to integer codes, <code>Loci</code> holds each interval once as read-only numpy columns, and a <code>Locus</code> is one row read from them. Two <em>tables</em> are built on these three. <code>Genes</code> is three record tables pointing by row into three interval tables, and <code>Pairs</code> holds loops that point to rows of one anchor table. Whole-set work runs on one library per family, with no engine argument. The libraries are the numpy interval kernels, pybigtools, the <code>.fai</code> + mmap FASTA reader, polars, scipy's sparse matrices and h5py. One reader per kind of input builds a table once. Tables leave through <code>to_*</code> methods, writers and the Arrow and dataframe protocols.
</figcaption></figure>

```python
import genomeblocks as gb                          # imports no submodule

cre   = gb.Loci.make("peaks.bed", keep=True)      # tables
genes = gb.Genes.make("genes.gtf")
loops = gb.Pairs.make("loops.bedpe")

cell = gb.Cell("demo")                             # blocks
cell["cre"] = cre
cell["loops"] = loops
cell["promoters"] = genes.promoters(1000)
cell.add("genes", genes.genes, key="gene_name")
cell.relate("cre", "promoters", by="loops")       # relations: pairs of rows
cell.relate("genes", "promoters", rows="tss")
cell["cre"].where("score >= 30").to("promoters").to("genes").rows()   # a chain
# -> array([0])
```

## Principles
{: .sec-navy }

**The row number is the join key.** Row *i* of a `Loci` is row *i* of every
column computed from it, such as a label vector or a column a `Cell` adds. A
relation of a `Cell` is a set of `(row of a, row of b)` pairs. A transcript
record points to its gene record by row, and a loop points to its two anchors
by row. Joining a result back to its intervals is array indexing. The uid
(`chr1:100-200(+)`) names one row for lookups and exports. The tables do not
rely on it.

**Each interval once.** A `Loci` never holds the same `(chrom, start, end,
strand)` twice, so a uid names exactly one row. Data that repeat an interval
are records that point to it: the genes and transcripts of a `Genes` point
to rows of its interval tables, and the loops of a `Pairs` to rows of
`P.anchors`.

**One Genome per family of tables.** Chromosomes are stored as small
integer codes into the table's `Genome`. Tables built from one another share
it; tables read separately each get their own, and an operation between two
of them re-codes the second onto the first through a small lookup
(`Loci._check`). There is no session-wide dictionary and no required setup.

**The naming check.** The same check runs wherever two sets of chromosome
names meet. That is two tables, a table and a region, a table and a FASTA,
the start windows of a `Genes` and a bigWig, or a block and a contact matrix.
Names in another style (`chr1` against `1`) raise `ValueError` naming
`Loci.rename_chroms`, and rows on names the other side lacks give one
`UserWarning` with their count. A mismatch never turns silently into an
empty result.

**Inputs are objects.** An argument that takes intervals takes a `Loci`,
loops a `Pairs`, and a single region a region string or a `Locus`. Anything
else raises `TypeError` naming the constructor to call
(`Loci.make`, `Loci.from_frame`, `Loci.from_records`). Tables leave through
explicit `to_*` methods and the Arrow / dataframe protocols. Nothing deep in
the package branches on an input type.

**Read-only arrays.** Every array a table holds is read-only. Columns are
replaced, never edited, so slices, views and copies share memory safely and
caches built on the arrays never go stale. Arrays a call returns are new and
writable.

**One engine per family.** Intervals run on genomeblocks' numpy kernels,
bigWigs on pybigtools, contact matrices on h5py, FASTA on an indexed reader
(`.fai` + mmap), text files on polars, and the relations of a `Cell` on
scipy's sparse matrices. No call
takes an engine argument. See [Backends]({{ '/backends/' | relative_url }}).

**Protocols, not adapters.** Every table implements `__arrow_c_stream__`,
`__dataframe__` and `__narwhals_dataframe__` (and `Loci` `__array__`), so
polars, DuckDB, seaborn, plotly and altair take it as it is. `shape`,
`columns`, `head()`, `describe()` and `_repr_html_` make it behave like a
frame in a notebook.

**Lazy imports.** `import genomeblocks` imports nothing but the names table
and resolves `gb.Loci` and the rest on first use. pandas, pyarrow, narwhals,
scipy, polars, pybigtools and h5py are imported by the module or function
that needs them. The import costs milliseconds, and a pipeline pays only for
what it calls.

**Chainable results.** Every step returns a table, a numpy array or a frame,
and the next step accepts it unchanged. A `Cell` chain is the table of its rows. Each verb
returns a new chain and computes its rows as it is written, and `collect`
gives the routes.

## Module pages
{: .sec-navy }

| Page | What it explains |
|---|---|
| [Tables]({{ '/design/tables/' | relative_url }}) | columns and codes, the shared Genome, records that point to intervals, parquet |
| [Loci & Locus]({{ '/design/loci/' | relative_url }}) | set algebra on the genome-wide axis, the interval kernels, single-region lookups |
| [Genes]({{ '/design/genes/' | relative_url }}) | GTF / GFF3 → linked interval and record tables, 0-based coordinates, region labels, supported isoforms |
| [BEDPE & pairs]({{ '/design/bedpe/' | relative_url }}) | the `Pairs` table: each anchor once, loops by row, selections on the anchors |

The engines and the conversions have their own pages outside this section:
[Backends]({{ '/backends/' | relative_url }}) and
[Interoperability]({{ '/interoperability/' | relative_url }}).
The `Cell` that relates the tables is described in the
[User Guide]({{ '/guide/cell/' | relative_url }}) and the
[API Reference]({{ '/api/cell/' | relative_url }}).

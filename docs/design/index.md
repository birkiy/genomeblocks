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
<strong>Drawing, analyses, tables, core, engines, and the way in and out.</strong> The <em>core</em> is three classes: <code>Genome</code> maps chromosome names to integer codes, <code>Loci</code> holds each interval once as read-only numpy columns, and a <code>Locus</code> is one row read from them. The <em>tables</em> are built on these three: <code>Genes</code> (three record tables pointing by row into three interval tables), <code>Expression</code>, <code>Pairs</code> (loops pointing to rows of one anchor table), <code>Contacts</code> (one <code>.cool</code> / <code>.mcool</code> at one resolution), <code>Architecture</code> (vertices are <code>Loci</code> rows, edges a table) and <code>Atlas</code> (an exact interval index, four layers and a remainder per chromosome). The <em>analyses</em> (<code>signal</code>, <code>motifs</code>, the loop callers, <code>se</code>, <code>stats</code>, <code>hichip</code>, <code>bam</code>) take those tables as objects, and the <em>plot</em> and viewer modules (<code>signal_draw</code>, <code>motifs_draw</code>, <code>architecture_draw</code>, <code>browserview</code>, <code>igv</code>, <code>View</code>) read their results. Whole-set work runs on one library per family, with no engine argument: the numpy interval kernels, pybigtools, lightmotif, the <code>.fai</code> + mmap FASTA reader, polars, cooler and graph-tool. One reader per kind of input builds a table once; tables leave through <code>to_*</code> methods, writers and the Arrow and dataframe protocols.
</figcaption></figure>

```python
import genomeblocks as gb                          # imports no submodule

cre   = gb.Loci.make("peaks.bed", keep=True)      # tables
genes = gb.Genes.make("genes.gtf")
A = (gb.Architecture.make(cre, gb.Pairs.make("loops.bedpe"), r=100)   # objects in: a Loci and a Pairs
       .add_mcool("hic.mcool", resolution=1000)    # cooler, through Contacts
       .annotate(genes))
A.components()                                     # graph-tool
# -> array([ 0,  1,  0, -1,  1,  0,  0])
A.draw("chr1:0-12 kb")                             # drawing
```

## Principles
{: .sec-navy }

**The row number is the join key.** Row *i* of a `Loci` is row *i* of the
signal cube, the motif matrix, the label vector and every `Architecture`
vertex column computed from it; a transcript record points to its gene
record by row; an edge is `(src row, tgt row)`. Joining a result back to its
intervals is array indexing. The uid (`chr1:100-200(+)`) names one row for
lookups and exports; the tables do not rely on it.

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

**The naming check.** Wherever two sets of chromosome names meet (two
tables, a region and a file, a table and a bigWig, BAM, FASTA, cooler or
pairs file), names in another style (`chr1` against `1`) raise `ValueError`
naming `Loci.rename_chroms`, and rows on names the other side lacks give
one `UserWarning` with their count. A mismatch never turns silently into an
empty result.

**Inputs are objects.** An argument that takes intervals takes a `Loci`,
loops a `Pairs`, genes a `Genes`, and a single region a region string or a
`Locus`. Anything else raises `TypeError` naming the constructor to call
(`Loci.make`, `Loci.from_frame`, `Loci.from_records`). Tables leave through
explicit `to_*` methods and the Arrow / dataframe protocols. Nothing deep in
the package branches on an input type.

**Read-only arrays.** Every array a table holds is read-only. Columns are
replaced, never edited, so slices, views and copies share memory safely and
caches built on the arrays never go stale. Arrays a call returns are new and
writable.

**One engine per family.** Intervals run on genomeblocks' numpy kernels,
bigWigs on pybigtools, motif scans on lightmotif, text files on polars,
contact matrices on cooler and graphs on graph-tool. No call takes an engine
argument. See [Backends]({{ '/backends/' | relative_url }}).

**Protocols, not adapters.** Every table implements `__arrow_c_stream__`,
`__dataframe__` and `__narwhals_dataframe__` (and `Loci` `__array__`), so
polars, DuckDB, seaborn, plotly and altair take it as it is. `shape`,
`columns`, `head()`, `describe()` and `_repr_html_` make it behave like a
frame in a notebook.

**Lazy imports.** `import genomeblocks` imports nothing but the names table
and resolves `gb.Loci` and the rest on first use. pandas, pyarrow, narwhals,
scipy, matplotlib and every engine are imported inside the function that
needs them, so the import costs milliseconds and a pipeline pays only for
what it calls.

**Processing and drawing are separate modules.** `signal_draw`,
`motifs_draw`, `architecture_draw`, `browserview`, `view` and `igv` read
results; nothing in a processing module imports matplotlib. Each figure has
a numeric twin that returns the table it draws.

**Chainable results.** Every step returns a table, a numpy array or a frame,
and the next step accepts it unchanged.

## Module pages
{: .sec-navy }

| Page | What it explains |
|---|---|
| [Tables]({{ '/design/tables/' | relative_url }}) | columns and codes, the shared Genome, records that point to intervals, the edge table and its views, parquet |
| [Loci & Locus]({{ '/design/loci/' | relative_url }}) | set algebra on the genome-wide axis, the interval kernels, single-region lookups |
| [Genes]({{ '/design/genes/' | relative_url }}) | GTF / GFF3 → linked interval and record tables, 0-based coordinates, region labels, supported isoforms |
| [Signal]({{ '/design/signal/' | relative_url }}) | bigWig → signal cube, the base-exact bin rule, process-parallel extraction |
| [Motifs]({{ '/design/motifs/' | relative_url }}) | one library, block scanning of many windows × many motifs with lightmotif |
| [BEDPE & pairs]({{ '/design/bedpe/' | relative_url }}) | the `Pairs` table, contact matrices and streaming Hi-C pair counts |
| [Atlas]({{ '/design/atlas/' | relative_url }}) | an interval index over many tracks and exact GIGGLE counts |
| [Architecture]({{ '/design/architecture/' | relative_url }}) | the contact-graph pipeline, weights, genes, hubs and graph-tool |
| [Browser]({{ '/design/browser/' | relative_url }}) | one axis per track, a table and a drawer per track kind |

The engines and the conversions have their own pages outside this section:
[Backends]({{ '/backends/' | relative_url }}) and
[Interoperability]({{ '/interoperability/' | relative_url }}).

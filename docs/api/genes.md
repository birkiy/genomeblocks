---
title: genes
parent: API Reference
layout: default
nav_order: 3
---

# `genomeblocks.genes`
{: .no_toc }

A gene annotation as three record tables and three interval tables on one
`Assembly`. The record tables `genes`, `transcripts` and `links` are `Props`:
dicts of numpy columns with attribute access (`G.genes.gene_name` is
`G.genes["gene_name"]`). The interval
tables `spans`, `tss` and `features` are
[`Loci`]({{ '/api/loci/' | relative_url }}) that hold each interval once.
Records point to intervals, and to each other, by row number. Coordinates are
0-based and half-open, as in every other table: a GTF's 1-based start becomes
`start - 1` once, while the file is parsed. See the
[Genes guide]({{ '/guide/genes/' | relative_url }}) for the workflow and
[Design: genes]({{ '/design/genes/' | relative_url }}) for the model.
{: .fs-5 .fw-300 }

```python
import numpy as np
import genomeblocks as gb
from genomeblocks import Genes
from genomeblocks.genes import GeneView, LABELS, KINDS, tss_base
```

The examples use a 20-line GTF, `genes.gtf`, with three genes: `GENE_A`
(chr1:1000-5000, `+`, isoforms `T1` with three exons and `T1b` with one),
`GENE_B` (chr1:10000-11000, `-`) and `GENE_C` (chr2:20000-30000, `+`). The
peaks are a seven-row BED6 file, `peaks.bed`, and the signal a bigWig with
values on chr1 only, `signal.bw`.

## Table of contents
{: .no_toc .text-delta }

1. TOC
{:toc}

---

## The six tables
{: .sec-navy }

<figure class="gb-fig"><div class="gb-fig-body">{% include diagrams/genes-model.svg %}</div><figcaption><strong>Three record tables point by row number into three <code>Loci</code> of distinct intervals.</strong> <code>Genes.read</code> reads the GTF with polars, takes one off each 1-based start and stores every interval once. The pointer columns <code>genes.span</code>, <code>genes.tss</code>, <code>transcripts.gene</code>, <code>transcripts.span</code>, <code>transcripts.tss</code>, <code>links.transcript</code> and <code>links.feature</code> hold int64 row numbers. GENE_A and its isoform T1 have the same body, so both point to <code>spans</code> row 0; exon 2 of T1 and its second CDS piece cover the same bases, so links 1 and 4 both point to <code>features</code> row 1. <code>spans</code>, <code>tss</code> and <code>features</code> share one <code>Assembly</code>.</figcaption></figure>

| Table | Type | Columns | One row per |
|---|---|---|---|
| `G.genes` | `Props` | `gene_id`, `gene_name`, `gene_type` (object); `strand` (int8: 0 `.`, 1 `+`, 2 `-`); `span` (int64 row of `spans`); `tss` (int64 row of `tss`). After `select_isoforms`: `canonical` (int64 transcript row, `-1` = none). | gene record |
| `G.cols` | `Props` | The gene columns without the strand and the pointer columns: `gene_id`, `gene_name`, `gene_type` and every column added with `G[name] = values` or `attach`. Read-only; set a column with `G[name] = values`. | gene record |
| `G.transcripts` | `Props` | `transcript_id` (object); `gene` (int64 row of `genes`); `span` (int64 row of `spans`); `tss` (int64 row of `tss`). After `select_isoforms`: `tss_score` (float64, NaN = not scored), `tss_support` (bool). | transcript record |
| `G.links` | `Props` | `transcript` (int64 row of `transcripts`); `feature` (int64 row of `features`); `kind` (int8, see `KINDS`); `exon_number` (int32, 0 = missing) | exon, CDS or UTR record of one transcript |
| `G.spans` | `Loci` | none | distinct gene or transcript body |
| `G.tss` | `Loci` | none | distinct 1-bp start of a gene record or a transcript, strand kept |
| `G.features` | `Loci` | none | distinct exon, CDS or UTR interval |

Records that share an interval point to the same row. Isoforms that share an
exon share a `features` row. A gene body equal to one of its transcripts'
bodies is one `spans` row. A gene record and a transcript that start at the
same base share a `tss` row. Because no interval table repeats an interval,
uid lookups on `spans`, `tss` and `features` are exact.

Every column of a record table is a read-only numpy array. All columns of one
record table have the same length, and `len()` of a `Props` counts its
columns, not its records: the number of genes is `len(G)`, of transcripts
`len(G.transcripts.transcript_id)`, of links `len(G.links.feature)`. The
index columns (`span`, `tss`, `gene`, `transcript`, `feature`) cannot be
replaced or deleted; other columns can be added or replaced
(`G.genes["x"] = arr` stores a read-only copy).

**The gene TSS.** `genes.tss[g]` is the start of the gene record as the file
states it: `[start, start + 1)` of the gene body on `+` and unstranded genes,
`[end - 1, end)` on `-` genes. `transcripts.tss[k]` is the start of
transcript `k` by the same rule. After `select_isoforms`, `genes.tss[g]`
points to the start of the chosen transcript.

```python
G = Genes.read("genes.gtf")
G
# -> Genes(3 genes, 4 transcripts, 7 exons)
G.genes.gene_name, G.genes.span, G.genes.tss
# -> (array(['GENE_A', 'GENE_B', 'GENE_C'], dtype=object), array([0, 1, 2]), array([0, 1, 2]))
G.transcripts.transcript_id, G.transcripts.gene, G.transcripts.span
# -> (array(['T1', 'T1b', 'T2', 'T3'], dtype=object), array([0, 0, 1, 2]), array([0, 3, 1, 2]))
G.links.kind, G.links.feature
# -> (array([0, 0, 0, 1, 1, 1, 2, 3, 0, 0, 0, 0, 1], dtype=int8), array([ 0,  1,  2,  3,  1,  4,  5,  6,  7,  8,  9, 10, 11]))
len(G.spans), len(G.tss), len(G.features)
# -> (4, 4, 12)
G.spans[G.genes.span[0]], G.tss[G.genes.tss[1]]
# -> (Locus[0](chr1:1000-5000(+)), Locus[1](chr1:10999-11000(-)))
G.genes.tss[0] = 3
# -> ValueError: assignment destination is read-only
```

`GENE_A` and its transcript `T1` share their body and their start (row 0 of
`spans` and of `tss`). `T1`'s second exon and its second CDS piece cover the
same interval and share `features` row 1.

### Module constants and helpers

| Name | Value | One line |
|---|---|---|
| `KINDS` | `('exon', 'CDS', '5UTR', '3UTR', 'UTR')` | The name of each code `links.kind` holds, in code order. Code 4 is a generic `UTR` that was not resolved to 5′ or 3′; the readers never produce it. |
| `LABELS` | `array(['Intergenic', 'Intronic', 'Exonic', '3UTR', '5UTR', 'Promoter-TSS'], dtype=object)` | Region labels, indexed by what `labels()` returns. |
| `tss_base(starts, ends, strands)` | int64 array | The 0-based TSS base per row: `start` on `+` and unstranded rows, `end - 1` where `strands == 2`. Inputs of different lengths raise numpy's `ValueError`. |

```python
tss_base([10, 10], [20, 20], [1, 2])
# -> array([10, 19])
```

---

## `Genes`
{: .sec-navy }

```python
Genes(genes, transcripts, links, spans, tss, features, *, filename=None)
```

The constructor takes the three record tables (a `Props` or a `dict` of
columns each) and the three interval tables. The readers below build these
for you. The constructor stores each record column read-only, sharing an
array that is already read-only and of the right dtype and copying any other
once.

| Raises | When |
|---|---|
| `TypeError` | A record table is not a `dict` / `Props`, or an interval table is not a `Loci`. |
| `ValueError` | A required column is absent; the columns of one record table differ in length; an index column holds a row out of range (a negative row included; only `canonical` may hold `-1`); the three `Loci` are not on one `Assembly` object. |

A `Genes` is immutable: no method changes it, and `select_isoforms`, `take`
and `overlaps` return new objects. As a table it is its `genes` frame
(`to_pandas("genes")`): `len`, `shape`, `columns`, `head()`, `tail()` and the
Arrow / dataframe / narwhals protocols read that frame. Iterating a `Genes`
yields one [`GeneView`](#geneviewlocus) per gene.

```python
Genes({}, {}, {}, G.spans, G.tss, G.features)
# -> ValueError: Genes: the genes table lacks the column(s) ['gene_id', 'gene_name', 'gene_type', 'strand', 'span', 'tss']; build with Genes.read / read_ucsc / from_frame
G.columns, G.shape, len(G)
# -> (['chrom', 'start', 'end', 'strand', 'tss_start', 'gene_id', 'gene_name', 'gene_type', 'span', 'tss'], (3, 10), 3)
G.describe()
# ->                                  value
#    genes                                3
#    transcripts                          4
#    exons                                7
#    CDS                                  4
#    UTR                                  2
#    spans                                4
#    tss                                  4
#    features                            12
#    chromosomes                          2
#    gene types                           2
#    canonical isoforms        not selected
#    coordinates         0-based, half-open
G.counts()
# -> {'genes': 3, 'transcripts': 4, 'exons': 7, 'CDS': 4, 'UTR': 2}
```

`describe()` (alias `summary()`) counts records (`genes`, `transcripts`, and
the links by kind: `exons`, `CDS`, `UTR`) and distinct intervals (`spans`,
`tss`, `features`). `counts()` returns the record counts as a dict; isoforms
that share an exon count it once each.

### Reading

| Method | Signature | One line |
|---|---|---|
| `Genes.read` | `read(filename, *, gene_name_key="gene_name", gene_type_key="gene_type", assembly=None, chr_map=None, cre=None, bw=None, r=1000, kw=None)` | Parse a GTF or GFF3 (GENCODE, Ensembl, RefSeq; `.gz` too). |
| `Genes.read_ucsc` | `read_ucsc(filename, *, assembly=None, chr_map=None, keep_alt_contigs=False, cre=None, bw=None, r=1000, kw=None)` | Parse a UCSC genePred table (refGene, ncbiRefSeq, knownGene, genePredExt, refFlat; with or without the leading `bin` column). |
| `Genes.from_frame` | `from_frame(df, *, one_based=None, assembly=None)` | Build from a GTF-like table with one row per gene, transcript, exon, CDS or UTR record. |
| `Genes.load` | `load(path, *, assembly=None)` | Read a directory written by [`save`](#conversions-and-persistence). |

Every reader returns a new `Genes`. Records stay in file order; the interval
tables are in order of first use by the records, not sorted by position. A
repeated interval never raises: records simply point to the same row.
`assembly` is the `Assembly` to encode chromosome names on (a new one when
`None`); the readers add the file's names to it.

**`read`** reads the file with polars. It decides GFF3 by the extension
(`.gff3`, `.gff`) or, failing that, by the first record's attribute column
(`key=value` without quotes). Records of feature `gene` and `transcript`
build the gene and transcript records; `exon`, `CDS`, `five_prime_UTR`,
`three_prime_UTR` and `UTR` become links, and other feature types
(`start_codon`, ...) are ignored. A generic `UTR` is resolved to 5′ or 3′
against the transcript's CDS. The first `gene` record of a `gene_id` wins.
A transcript whose `gene_id` has no `gene` record gets a gene record of its
own (`gene_name = gene_id`, `gene_type = ''`), with the body, strand and start
of its first transcript. A feature whose transcript has no `transcript`
record is dropped. GFF3 links follow `ID` / `Parent` (the `gene:` and
`transcript:` prefixes are stripped) and take `gene_id`, `transcript_id`,
`gene_name` and `gene_type` when present, else `ID`, `Name` and `biotype` /
`gene_biotype`. `gene_name_key` / `gene_type_key` name the attributes that
hold the symbol and the biotype. `chr_map` renames chromosomes before they
are encoded (`{'1': 'chr1'}`; unmapped names are kept). When `cre` or `bw`
is given, `read` returns `select_isoforms(cre, bw, r=r, **kw)` of the parsed
annotation (`kw` is a dict of its other keywords).

```python
Genes.read("genes.gtf", chr_map={"chr1": "1"}).spans.chroms
# -> array(['1', '1', 'chr2', '1'], dtype=object)
peak = gb.Loci.from_records([("chr1", 1900, 2100)])
Genes.read("genes.gtf", cre=peak, r=200, kw={"verbose": False}).genes.canonical
# -> array([1, 2, 3])
```

**`read_ucsc`** reads a genePred or refFlat table, which is already 0-based.
It finds the layout from the position of the strand column and raises
`ValueError` when the file is neither (for example a GTF). It keeps one gene
per symbol and primary chromosome (the symbol is refFlat's first column,
genePredExt's `name2`, else the transcript name); `gene_id` and `gene_name`
are the symbol and `gene_type` is `''`. The gene body spans its transcripts.
Copies of a symbol on another chromosome (alt haplotypes) are skipped, unless
`keep_alt_contigs=True` keeps them as separate genes whose `gene_id` and
`gene_name` are `SYMBOL__chrom`. A transcript id repeated within one gene gets
a `__2`, `__3`, ... suffix. Exons are the blocks; CDS pieces are the exons
cut to `[cdsStart, cdsEnd)` and UTR pieces the parts outside it. Only lines
that start with `#` are skipped.

```python
open("refFlat.txt", "w").write("GENE_A\tNM_1\tchr1\t+\t1000\t5000\t1100\t4300\t3\t1000,2000,4000,\t1200,2500,5000,\n")
u = Genes.read_ucsc("refFlat.txt")
u, u.counts(), u.spans.to_records()
# -> (Genes(1 genes, 1 transcripts, 3 exons), {'genes': 1, 'transcripts': 1, 'exons': 3, 'CDS': 3, 'UTR': 2}, [('chr1', 1000, 5000, '+')])
Genes.read_ucsc("genes.gtf")
# -> ValueError: genes.gtf: expected a UCSC genePred table: [bin] name chrom strand txStart txEnd cdsStart cdsEnd exonCount exonStarts exonEnds [...] (refGene, ncbiRefSeq, knownGene, genePredExt) or refFlat (geneName name chrom strand ...); for GTF / GFF3 use Genes.read()
```

**`from_frame`** takes any table that pandas, polars, pyarrow or PyRanges
can give, with one GTF record per row, and builds the tables with the same
rules as `read`. Columns are matched by name, ignoring case: the chromosome
(`chromosome`, `chrom`, `seqname`, `seqnames`, `seqid`, `chr`), the feature
type (`feature`, `type`, `feature_type`), `start`, `end`, optional `strand`
(missing strand is `.`), `gene_id`, `transcript_id`, optional `gene_name`,
`gene_type` (else `gene_biotype`) and `exon_number`. It raises `ValueError`
when the chromosome, feature, start or end column is missing, or when
`gene_id` or `transcript_id` is missing or entirely null. `one_based` says
whether the starts are 1-based (then shifted by −1); `None` treats PyRanges
objects and a column named exactly `Start` as 0-based and anything else as
1-based. The result's `filename` is `None`.

```python
import pandas as pd
df = pd.read_csv("genes.gtf", sep="\t", header=None,
                 names=["chrom", "src", "feature", "start", "end", "score", "strand", "frame", "attr"])
for k in ("gene_id", "transcript_id", "gene_name"):
    df[k] = df["attr"].str.extract(rf'{k} "([^"]+)"')
Genes.from_frame(df).spans[0]                       # 1-based starts, converted
# -> Locus[0](chr1:1000-5000(+))
```

### Lookups

| Name | Returns | One line |
|---|---|---|
| `G[key]` | `GeneView` | One gene by `gene_name`, `gene_id` or row (`int`; negative rows count from the end). In `&`, `-` and `@` it is the `Genes` of that one gene, standing at its promoter: `cre & G["KLK3"]`, `G["KLK3"] @ loops @ cre`. |
| `key in G` | `bool` | `True` when the key names at least one gene. |
| `G.rows(names, *, missing=None)` | int64 array | One gene row per key, in key order; ready for `take` and for indexing per-gene arrays. |
| `G.find(pattern)` | `list[GeneView]` | Genes whose `gene_name` contains `pattern`, ignoring case (plain substring, not a regex). |
| `for g in G` | `GeneView` | One view per gene, in row order. |

A string key resolves in two steps. A `gene_id` equal to the key gives that
gene. Otherwise the candidates are the genes whose `gene_name` equals the key
ignoring case, and those whose `gene_id` equals it ignoring case and a
version suffix on either side. The version rule removes a trailing `.N` and
keeps a following `_PAR_Y`, so `ENSG00000002586.20_PAR_Y` matches
`ENSG00000002586_PAR_Y` and not the X copy `ENSG00000002586`. One candidate
gives its row. Two or more raise `KeyError` listing every candidate
(`gene_id`, `gene_name`, body uid). No candidate raises `KeyError` with up to
three close matches. `rows(..., missing=-1)` turns a key with no candidate
into `-1`; an ambiguous key raises also then. An integer row out of range
raises `IndexError`.

```python
G["GENE_B"], G["gene_b"], G["G2.4"]
# -> (Gene(GENE_B, chr1:10,000-11,000(-), lncRNA), Gene(GENE_B, chr1:10,000-11,000(-), lncRNA), Gene(GENE_B, chr1:10,000-11,000(-), lncRNA))
G[-1]
# -> Gene(GENE_C, chr2:20,000-30,000(+), protein_coding)
"GENE_C" in G, "nope" in G
# -> (True, False)
G.rows(["GENE_A", "g2"]), G.rows(["GENE_A", "nope"], missing=-1)
# -> (array([0, 1]), array([ 0, -1]))
[g.gene_name for g in G.find("gene_")]
# -> ['GENE_A', 'GENE_B', 'GENE_C']
G["GENE"]
# -> KeyError: "no gene named 'GENE' (gene_name or gene_id); close matches: GENE_C, GENE_B, GENE_A"
```

### Subsets: `take`, `overlaps`

| Method | Signature | One line |
|---|---|---|
| `take` | `take(rows) -> Genes` | A new `Genes` of the selected genes (int rows in the given order, or a bool mask of length `len(G)`), with their transcripts and links and only the intervals they use. |
| `overlaps` | `overlaps(region) -> Genes` | `take` of the genes whose body overlaps `region` by at least 1 bp (strand ignored), in record order. |

`take` renumbers every index column and keeps `filename` and the `Assembly`. It
covers every gene filter, for example
`G.take(G.genes.gene_type == "protein_coding")` or
`G.take(G.rows(["MYC", "TP53"]))`. A per-gene array of `G` lines up with the
result as `values[rows]` (or `values[mask]`). A repeated row raises
`ValueError`, a mask of the wrong length `ValueError`, and a row out of range
`IndexError`.

`overlaps` takes a region string (`"chr1:1,000-2,000"`), a `Locus` or a
`Loci` (any of its rows counts). It tests gene bodies only: a transcript that
reaches outside the region is kept whole, and a gene whose body misses the
region is left out even if one of its transcripts reaches into it. An empty
`Genes` comes back when nothing overlaps.

```python
pc = G.take(G.genes.gene_type == "protein_coding")
pc, pc.genes.gene_name, len(pc.features)
# -> (Genes(2 genes, 3 transcripts, 5 exons), array(['GENE_A', 'GENE_C'], dtype=object), 10)
G.take([2, 0]).genes.gene_name
# -> array(['GENE_C', 'GENE_A'], dtype=object)
G.overlaps("chr1:4,500-10,500").genes.gene_name
# -> array(['GENE_A', 'GENE_B'], dtype=object)
G.overlaps(gb.Loci.read("peaks.bed")).genes.gene_name
# -> array(['GENE_A', 'GENE_B'], dtype=object)
```

### Promoters: `promoters`, `promoter_signal`

| Method | Signature | Returns |
|---|---|---|
| `promoters` | `promoters(r=1000, by=None) -> Loci` | One window `[t - r, t + r + 1)` per `tss` row, in `tss` row order, strand kept, end clipped at the chromosome size when the `Assembly` has sizes. Each window carries the gene columns of the gene that starts there (`gene_id`, `gene_name`, `gene_type`, added columns) and `transcript_id`. With `by`, one window per gene, at the start of the transcript with the highest `by`. |
| `promoter_signal` | `promoter_signal(bigwigs, *, r=1000, agg="mean", pick="max", workers=None) -> (values, transcript)` | Per gene and track the value of one start window, and the transcript row that window belongs to. |

No promoter window is stored on a `Genes`: every call that uses one takes `r`
(default 1,000 bp). A gene's window is row `G.genes.tss[g]` of
`promoters(r)`, a transcript's row `G.transcripts.tss[k]`. The promoters of
genes alone are `P.take(np.unique(G.genes.tss))`, and per-gene values come
from per-window values as `values[G.genes.tss]`. Two windows of distinct
starts can collide only on a chromosome shorter than `2r + 1` bp; `promoters`
then raises the `ValueError` of `Loci.slop`.

A window carries the gene that starts there and the transcript it stands on: the gene's canonical, else longest, transcript when that one starts there, else its lowest transcript row that does (None for a gene record without a transcript there). Two genes that start at one base and strand share a window, which carries the lower gene row. So `promoters(r)` meets other objects with the gene names on its rows, as in `(G.promoters(500) @ loops @ cre).collect()`.

In a [join]({{ '/api/chain/' | relative_url }}) and in `&` and `-`, a `Genes`
stands at one promoter window per gene, 1,000 bases on each side of the start
of its canonical, else longest, transcript; a join walks the steps `genes` and
`promoters`. For another window, use `promoters(r)` as a `Loci`.

`promoter_signal` takes one bigWig or several: a path, an open pybigtools
handle, a list of them, or a `{name: path}` dict (tracks in its order). Both
returned arrays have shape `(len(G), n_tracks)` and are aligned to the gene
records. `values` (float64) is the window value, kept at float32 precision. `transcript` (int64) is the
transcript row whose start window gave it, `-1` where the window is the gene
record's own start. `workers` reads the bigWigs in that many processes, and
the default chooses the number from the number of windows read, as
[`Loci.measure`]({{ '/api/handles/' | relative_url }}#parallel-reading) does, with the same values for every number of
workers; a handle on an open pybigtools reader reads in one process only.

| `pick` | Window read per gene |
|---|---|
| `"max"` | The gene's transcript whose start window has the highest value, per track (ties: the lowest transcript row). A gene without transcripts reads its own start. |
| `"gene"` | The gene's start, row `G.genes.tss[g]`, for every track. `transcript` is `G.genes.canonical[g]` after `select_isoforms`, else `-1`. |

`agg` is the statistic over the window (`'mean'`, `'min'`, `'max'`, `'sum'`,
`'std'`, `'coverage'`). It is taken over the bases of the window that have
data: bases without data and bases outside the chromosome are left out, so
`mean` is the sum over the covered bases divided by their number, and a
window with no data at all reads 0. Each distinct start the call needs is
read once per track, one base-exact read of the bigWig handle per window. A
`pick` other than `"max"` or `"gene"` raises `ValueError`. The
bigWig's chromosome names meet the annotation's through the naming check: a
naming-style mismatch (`chr1` against `1`) raises `ValueError`, and windows on
chromosomes the bigWig lacks give a `UserWarning` with the count and read 0.

```python
P = G.promoters(1000)
P.to_pandas()
# ->   chrom  start    end strand gene_id gene_name       gene_type transcript_id
#    0  chr1      0   2001      +      G1    GENE_A  protein_coding            T1
#    1  chr1   9999  12000      -      G2    GENE_B          lncRNA            T2
#    2  chr2  19000  21001      +      G3    GENE_C  protein_coding            T3
#    3  chr1   1000   3001      +      G1    GENE_A  protein_coding           T1b
P.take(np.unique(G.genes.tss)).to_records()
# -> [('chr1', 0, 2001, '+'), ('chr1', 9999, 12000, '-'), ('chr2', 19000, 21001, '+')]
values, transcript = G.promoter_signal("signal.bw", r=200)
# -> UserWarning: rows on chromosomes a bigWig lacks stay 0: 1 on track 0 (chr2)
values.round(3), transcript
# -> (array([[6.182],
#           [4.184],
#           [0.   ]]), array([[0],
#           [2],
#           [3]]))
G.promoter_signal({"ATAC": "signal.bw"}, r=200, pick="gene")[0].round(3)
# -> UserWarning: rows on chromosomes a bigWig lacks stay 0: 1 on track 0 (chr2)
# -> array([[6.182],
#           [4.184],
#           [0.   ]])
```

`promoters(r, by="tpm")` picks one transcript per gene by a number column of
the transcripts (one added with [`attach`](#joins-columns-and-measurements)): the one with
the highest value, ties to the longer transcript, then the lower row. The
window keeps the meaning of `r` and lies at the start of that transcript on
its strand, and the rows carry the gene columns, `transcript_id` and the
`by` value, in genome order. A gene with no value on any transcript stands
at the start of its canonical, else its longest, transcript (where it stands
in `&`, `-` and `@`), with NaN; a gene without a transcript at its own
start. Two genes whose windows fall on one interval and strand give one row,
that of the higher value.

```python
import pandas as pd
G2 = G.attach(pd.DataFrame({"transcript_id": ["T1", "T1b", "T3"], "tpm": [1.0, 5.0, 2.0]}), on="transcript_id")
G2.promoters(r=100, by="tpm").to_pandas()[["chrom", "start", "end", "strand", "gene_name", "transcript_id", "tpm"]]
# ->   chrom  start    end strand gene_name transcript_id  tpm
#    0  chr1   1900   2101      +    GENE_A           T1b  5.0
#    1  chr1  10899  11100      -    GENE_B            T2  NaN
#    2  chr2  19900  20101      +    GENE_C            T3  2.0
G2.promoters(r=100, by="gene_type")
# -> ValueError: promoters(by='gene_type'): the transcripts have no column 'gene_type'; they have 'transcript_id', 'gene', 'span', 'tss', 'tpm'; it is a gene column, and by= picks a transcript per gene
```

### Joins, columns and measurements

A `Genes` combines with the other objects directly. Where it meets positions
it stands at one promoter per gene: 1,000 bases on each side of the start of
its canonical, else longest, transcript.

| Name | Signature | One line |
|---|---|---|
| `G[name] = values` | | Add or replace a gene column, one value per gene, read as `G.cols[name]`. `G["KLK3"]` still reads a gene. The columns the annotation is built on raise `KeyError`. |
| `&`, `-` | `G & x`, `G - x` | The genes whose promoter meets `x` (`&`), or meets nothing of it (`-`), as `take` builds them. `x` takes the kinds [`Loci & x`]({{ '/api/loci/' | relative_url }}#set-operators) takes. |
| `@` | `G @ x` | A [join]({{ '/api/chain/' | relative_url }}) starting from the genes, through their promoters: `(G @ loops @ cre).count()` is the elements each promoter loops to. Its steps are `genes`, `promoters`, then the rest. |
| `where` | `where(expr=None, **equals) -> Genes` | The genes for which an expression over the gene columns (`gene_id`, `gene_name`, `gene_type`, `strand` as `+` / `-`, the `chrom`, `start` and `end` of the body, any column added) holds, or a boolean mask; `column=value` keywords test equality, a list or array value means "is in". |
| `measure` | `measure(handle, **options) -> ndarray` | The signal at the promoter of every gene; options as [`Loci.measure`]({{ '/api/handles/' | relative_url }}). For other windows, measure `promoters(...)`. |
| `attach` | `attach(table, on) -> Genes` | A new `Genes` with the columns of a DataFrame, a `gb.Table` or a dict of arrays: matched on a transcript column (`transcript_id`) they are transcript columns, on a gene column (`gene_name`, `gene_id`) gene columns. A record whose key the table lacks gets NaN; a key the table holds twice raises `ValueError`. |
| `top` | `top(n, by) -> Genes` | The `n` genes with the highest `by` (a number column of the genes, such as one added with `G[name] = values`, or an array of one number per gene), highest first, as `take` builds them; NaN is never on top. |
| `indicator` | `indicator(column, levels=None) -> (csr_array, ndarray)` | The genes grouped by the values of a gene column (`G.indicator("gene_type")`), as [`Loci.indicator`]({{ '/api/loci/' | relative_url }}#joins-columns-and-measurements). |

```python
cre = gb.Loci.read("peaks.bed", keep=True)
(G & cre).cols["gene_name"], (G - cre).cols["gene_name"]
# -> (array(['GENE_A', 'GENE_B'], dtype=object), array(['GENE_C'], dtype=object))
G.where(gene_type="protein_coding", strand="+").cols["gene_name"]
# -> array(['GENE_A', 'GENE_C'], dtype=object)
G2["rank"] = np.array([3, 1, 2])
G2.where("rank < 3").cols["gene_name"]
# -> array(['GENE_B', 'GENE_C'], dtype=object)
G.measure("signal.bw").round(2)                    # signal.bw: data on chr1 only
# -> UserWarning: 1 genes lie on chromosomes signal.bw lacks (chr2): they get NaN
# -> array([5.61, 5.47,  nan])
loops = gb.Pairs.read("loops.bedpe")
(G @ loops @ cre).count()
# -> array([3, 1, 0])
(G @ loops @ cre).collect()[["genes", "gene_name", "promoters", "loci", "name"]]
# ->    genes gene_name  promoters  loci name
#    0      0    GENE_A          0     2   p3
#    1      0    GENE_A          0     4   p5
#    2      0    GENE_A          0     5   p6
#    3      1    GENE_B          1     1   p2
G.attach(pd.DataFrame({"gene_name": ["GENE_C"], "x": [4.0]}), on="gene_name").cols["x"]
# -> array([nan, nan,  4.])
(cre & G["GENE_A"])["name"], (cre & G["GENE_A"] @ loops)["name"]   # at the promoter of GENE_A; at the other end of its loops
# -> (array(['p1', 'p2'], dtype=object), array(['p3', 'p5', 'p6'], dtype=object))
(G["GENE_A"] @ loops @ cre).count()
# -> array([3])
```

### Annotation: `annot`, `labels`, `annotations`, `nearest`

| Name | Signature | Returns |
|---|---|---|
| `annot` | property → `dict[str, Loci]` | `body`: the distinct gene bodies, unmerged, in `spans` row order. `exon`, `utr5`, `utr3`: the `features` of that kind, merged (sorted, strand of the first fused row). Built on first use and cached. |
| `labels` | `labels(L, *, r=1000) -> int8 array` | One code per row of `L`, an index into `LABELS`. |
| `annotations` | `annotations(L, *, r=1000) -> DataFrame` | `uid` and `annotation` (the label as text), one row per row of `L`. |
| `nearest` | `nearest(L, *, max_distance=None) -> DataFrame` | The nearest gene start per row of `L`: `gene`, `gene_name`, signed `distance`. |

`L` is a `Loci`; anything else raises `TypeError` naming `Loci.read` /
`Loci.from_frame`. A `Loci` on another `Assembly` is re-encoded onto the
annotation's `Assembly`. Its chromosome names meet the annotation's through
the naming check: a naming-style mismatch raises `ValueError` naming both
styles and `Loci.rename_chroms`, and rows on chromosomes the annotation
lacks give one `UserWarning` with the count (they are Intergenic, or have no
nearest gene). Strand is ignored and `L` need not be sorted.

**`labels`** gives each row the highest-priority class it overlaps by at
least 1 bp: **Promoter-TSS > 5UTR > 3UTR > Exonic > Intronic > Intergenic**.
The Promoter-TSS class is the windows `promoters(r)` of the gene starts
(`np.unique(G.genes.tss)`), built on each call; after `select_isoforms` these
are the chosen transcripts' starts. A row inside a gene body that touches no
exon is Intronic.

**`nearest`** returns a pandas `DataFrame` with one row per row of `L`, in
`L` order:

| Column | dtype | Meaning |
|---|---|---|
| `gene` | int64 | The gene row, `-1` where there is none. |
| `gene_name` | object | `G.genes.gene_name[gene]`, `None` where there is none. |
| `distance` | float64 | Signed distance from the row to the gene's start, NaN where there is none. |

The starts searched are the gene starts `np.unique(G.genes.tss)`. The
absolute distance is the gap between the row and the start: 0 when the start
lies inside the row or touches it, otherwise the number of bases between
them. The sign follows the gene's strand: negative when the row lies upstream
of the start, positive downstream. Ties follow `Loci.nearest`: a start inside
the row beats a neighbour, and of two neighbours at the same gap the left one
wins. Among genes that share the chosen start, the lowest gene row is
reported. Rows on a chromosome without gene starts, and rows whose nearest
start is farther than `max_distance`, get `(-1, None, NaN)`.

```python
G.annot.keys(), G.annot["exon"].to_records()
# -> (dict_keys(['body', 'exon', 'utr5', 'utr3']), [('chr1', 1000, 1200, '+'), ('chr1', 2000, 5000, '+'), ('chr1', 10000, 10400, '-'), ('chr1', 10600, 11000, '-'), ('chr2', 20000, 30000, '+')])
cre = gb.Loci.read("peaks.bed")
G.labels(cre)
# -> array([5, 5, 3, 5, 5, 0, 0], dtype=int8)
G.annotations(cre)
# ->                    uid    annotation
#    0     chr1:900-1100(+)  Promoter-TSS
#    1    chr1:1900-2100(-)  Promoter-TSS
#    2    chr1:4900-5100(+)          3UTR
#    3   chr1:9950-10050(.)  Promoter-TSS
#    4  chr1:10900-11100(-)  Promoter-TSS
#    5      chr2:500-600(+)    Intergenic
#    6    chr2:5000-5100(+)    Intergenic
G.labels(cre, r=100)                        # narrower windows: two rows fall into exons
# -> array([5, 2, 3, 2, 5, 0, 0], dtype=int8)
G.nearest(cre)
# ->    gene gene_name  distance
#    0     0    GENE_A       0.0
#    1     0    GENE_A     899.0
#    2     0    GENE_A    3899.0
#    3     1    GENE_B     949.0
#    4     1    GENE_B       0.0
#    5     2    GENE_C  -19400.0
#    6     2    GENE_C  -14900.0
G.nearest(cre, max_distance=1000).gene.tolist()
# -> [0, 0, -1, 1, 1, -1, -1]
G.labels(cre.to_pandas())
# -> TypeError: L must be a Loci, got DataFrame; build one with Loci.read / Loci.from_frame
```

### `select_isoforms`

```python
G.select_isoforms(cre=None, bw=None, *, r=1000, agg="max", min_signal=0.0, min_frac=0.5,
                  rank="longest", collapse=True, workers=None, verbose=True) -> Genes
```

Returns a new `Genes` whose genes point at the isoform the cells use; `G`
itself is unchanged. A transcript is a *candidate* when its start window
(row `transcripts.tss[k]` of `promoters(r)`) overlaps a peak in `cre`; with
`cre=None` every transcript is a candidate. With `bw`, the candidates'
windows are scored as `promoter_signal` reads them (`agg` over the window,
the highest value over the bigWigs), and a candidate is *supported* when its
score is `> min_signal` and `>= min_frac` × the best candidate score of its
gene. Per gene the winner is the longest supported transcript
(`rank="longest"`, body length) or the strongest (`rank="signal"`), the other
key breaking ties, then the `transcript_id`. A gene with no supported
transcript falls back to all of its own, so every gene with a transcript gets
one.

| Argument | Default | Meaning |
|---|---|---|
| `cre` | `None` | Peaks: a `Loci`, or a list / tuple of `Loci` (concatenated and merged). Anything else raises `TypeError`. |
| `bw` | `None` | bigWigs: a path, an open pybigtools handle, a list of them, or a `{name: path}` dict. |
| `r` | `1000` | Half-window of the start windows. |
| `agg` | `"max"` | Statistic over the window, as in `promoter_signal`. |
| `min_signal`, `min_frac` | `0.0`, `0.5` | The support rule with `bw`. |
| `rank` | `"longest"` | `"longest"` or `"signal"`; anything else raises `ValueError`. |
| `collapse` | `True` | Also point each gene's `span` at its winner's body. |
| `workers` | `None` | Read the bigWigs in that many processes, as `promoter_signal` does; `None` chooses from the number of windows read. The result does not depend on it. |
| `verbose` | `True` | Print one `[INFO]` summary line. |

The result shares `spans`, `tss`, `features` and `links` with `G` and has new
record tables. `transcripts` gains `tss_score` (NaN = not scored) and
`tss_support`. `genes` gains `canonical` (the winner's transcript row, `-1`
for a gene without transcripts), and `genes.tss` points to the winner's
start; with `collapse=True`, `genes.span` points to the winner's body too. No
coordinate is rewritten and no transcript is removed: the gene's own body and
start stay rows of `spans` and `tss`. Because the choice depends on the
transcript records only, running it again on a selected `Genes` gives the
same choice. It raises `ValueError` when neither `cre` nor `bw` is given.
When no transcript of any gene is supported it gives a `UserWarning`. Peaks
and bigWigs meet the annotation's chromosome names through the naming check,
as in `labels`.

```python
S = G.select_isoforms(peak, r=200)                           # a peak at T1b's start
# -> [INFO] Isoform support: 1/3 genes with an open TSS (1/4 isoforms), 2 fell back to the longest isoform.
S.genes.canonical, S.transcripts.tss_support, S.transcripts.tss_score
# -> (array([1, 2, 3]), array([False,  True, False, False]), array([nan, nan, nan, nan]))
S["GENE_A"], S["GENE_A"].canonical, S["GENE_A"].tss
# -> (Gene(GENE_A, chr1:2,000-5,000(+), protein_coding), 'T1b', Locus(chrom='chr1', start=2000, end=2001, strand='+'))
G["GENE_A"], G["GENE_A"].tss                                 # the source is unchanged
# -> (Gene(GENE_A, chr1:1,000-5,000(+), protein_coding), Locus(chrom='chr1', start=1000, end=1001, strand='+'))
S.to_pandas("genes")[["gene_name", "start", "end", "tss_start", "canonical"]]
# ->   gene_name  start    end  tss_start canonical
#    0    GENE_A   2000   5000       2000       T1b
#    1    GENE_B  10000  11000      10999        T2
#    2    GENE_C  20000  30000      20000        T3
G.select_isoforms(peak, r=200, collapse=False, verbose=False)["GENE_A"].tss
# -> Locus(chrom='chr1', start=2000, end=2001, strand='+')
S2 = G.select_isoforms(peak, {"ATAC": "signal.bw"}, r=200, rank="signal", verbose=False)
S2.transcripts.tss_score.round(3)                            # only the candidate is scored
# -> array([  nan, 7.036,   nan,   nan])
```

### `representative`

```python
G.representative(*, canonical=True) -> int64 array
```

One transcript row per gene record, `-1` for a gene without transcripts: the
canonical one when `select_isoforms` has run and `canonical=True`, else the
longest by body length (ties: the lowest row). Mask with `rep >= 0` before
indexing, because `-1` reads the last transcript. These are the transcripts
`to_bed12` writes.

```python
G.representative(), S.representative(), S.representative(canonical=False)
# -> (array([0, 2, 3]), array([1, 2, 3]), array([0, 2, 3]))
```

### Conversions and persistence

| Method | Signature | One line |
|---|---|---|
| `to_pandas` | `to_pandas(table="genes") -> DataFrame` | One record table with the coordinates of the interval each record points to joined in. |
| `to_polars`, `to_arrow` | `to_polars(table="genes")`, `to_arrow(table="genes")` | The same frame as polars / pyarrow (a copy). |
| `to_gtf` | `to_gtf(path) -> path` | Write a GTF (1-based starts): gene lines, then transcript lines, then link lines, each in record order. |
| `to_bed12` | `to_bed12(path=None, *, canonical=True)` | One BED12 line per gene with a transcript: its representative transcript, exons as blocks, the CDS as the thick part. |
| `save` | `save(path)` | Write a directory of six parquet files and `meta.json`. |
| `Genes.load` | `load(path, *, assembly=None)` | Read it back. |
| `head`, `tail` | `head(n=5)`, `tail(n=5) -> DataFrame` | First / last rows of `to_pandas("genes")`. |

`table` is `"genes"`, `"transcripts"` or `"links"`; any other name raises
`ValueError`. Every frame starts with `chrom`, `start`, `end`, `strand` of
the interval the record points to, then the record columns, with the links
spelled out:

| `table` | Columns after the coordinates |
|---|---|
| `"genes"` | `tss_start`, `gene_id`, `gene_name`, `gene_type`, `span`, `tss`; after `select_isoforms` `canonical` as the transcript id (`None` where `-1`) |
| `"transcripts"` | `tss_start`, `transcript_id`, `gene`, `gene_id`, `gene_name`, `span`, `tss`; then `tss_score`, `tss_support` when present |
| `"links"` | `kind` as a GTF feature name (`exon`, `CDS`, `five_prime_UTR`, `three_prime_UTR`, `UTR`), `exon_number`, `transcript`, `transcript_id`, `gene_id`, `feature` |

The interval tables convert as any `Loci`: `G.spans.to_pandas()`,
`G.tss.to_pandas()`, `G.features.to_pandas()`.

```python
G.head(2)[["chrom", "start", "end", "strand", "tss_start", "gene_id", "gene_name"]]
# ->   chrom  start    end strand  tss_start gene_id gene_name
#    0  chr1   1000   5000      +       1000      G1    GENE_A
#    1  chr1  10000  11000      -      10999      G2    GENE_B
G.to_pandas("transcripts")[["start", "end", "tss_start", "transcript_id", "gene_name", "span", "tss"]]
# ->    start    end  tss_start transcript_id gene_name  span  tss
#    0   1000   5000       1000            T1    GENE_A     0    0
#    1   2000   5000       2000           T1b    GENE_A     3    3
#    2  10000  11000      10999            T2    GENE_B     1    1
#    3  20000  30000      20000            T3    GENE_C     2    2
G.to_pandas("links").head(4)[["start", "end", "kind", "exon_number", "transcript_id", "feature"]]
# ->    start   end  kind  exon_number transcript_id  feature
#    0   1000  1200  exon            1            T1        0
#    1   2000  2500  exon            2            T1        1
#    2   4000  5000  exon            3            T1        2
#    3   1100  1200   CDS            1            T1        3
G.to_polars("links").shape, G.to_arrow("transcripts").num_rows
# -> ((13, 10), 4)
import polars as pl
pl.DataFrame(G).shape                       # the protocols read the genes frame
# -> (3, 10)
G.to_pandas("exons")
# -> ValueError: table must be 'genes', 'transcripts' or 'links', got 'exons'
```

`to_gtf` writes the source `genomeblocks`, score and frame `.`, and the
attributes `gene_id`, `gene_name`, `gene_type` (genes), plus `transcript_id`
(transcripts), or `gene_id`, `transcript_id`, `gene_name`, `exon_number`
(links). A shared interval is written once per record that points to it, so
the file reads back with `read` to the same tables. Columns added by
`select_isoforms` are not written; after `collapse=True` the gene lines carry
the winner's body.

`to_bed12` returns the text (lines joined by `\n`) when `path` is `None`,
else writes it and returns `path`. Lines are in gene-row order: the
transcript body, `gene_name`, score 0, strand, the CDS span as thickStart /
thickEnd (`end, end` when non-coding), itemRgb 0, and the transcript's exons
as blocks.

`save` writes `genes.parquet`, `transcripts.parquet`, `links.parquet`,
`spans.parquet`, `tss.parquet`, `features.parquet` and `meta.json` (`filename`,
the format `genomeblocks.Genes/3`, the coordinate convention), overwriting
files of the same name. `load` restores records, rows, column dtypes and the
columns `select_isoforms` adds. It raises `ValueError` for a directory of
another format (rebuild it with `read` and `save`) and `FileNotFoundError`
for a missing file.

```python
G.to_bed12().splitlines()
# -> ['chr1\t1000\t5000\tGENE_A\t0\t+\t1100\t4300\t0\t3\t200,500,1000\t0,1000,3000',
#     'chr1\t10000\t11000\tGENE_B\t0\t-\t11000\t11000\t0\t2\t400,400\t0,600',
#     'chr2\t20000\t30000\tGENE_C\t0\t+\t20100\t29900\t0\t1\t10000\t0']
G.to_gtf("out.gtf")
# -> 'out.gtf'
open("out.gtf").readline()
# -> 'chr1\tgenomeblocks\tgene\t1001\t5000\t.\t+\t.\tgene_id "G1"; gene_name "GENE_A"; gene_type "protein_coding";\n'
Genes.read("out.gtf").genes.tss.tolist() == G.genes.tss.tolist()
# -> True
import os
S.save("genes_dir")
sorted(os.listdir("genes_dir"))
# -> ['features.parquet', 'genes.parquet', 'links.parquet', 'meta.json', 'spans.parquet', 'transcripts.parquet', 'tss.parquet']
Genes.load("genes_dir"), Genes.load("genes_dir").genes.canonical
# -> (Genes(3 genes, 4 transcripts, 7 exons), array([1, 2, 3]))
```

---

## `GeneView(Locus)`
{: .sec-navy }

```python
GeneView(genes: Genes, i: int)          # made by G[key], iteration and find; not built by hand
```

One gene record as a [`Locus`]({{ '/api/locus/' | relative_url }}) whose
coordinates are its body, `G.spans` row `G.genes.span[i]`. The view holds the
`Genes` and the row only. Every field is a read-only property; assigning one
raises `AttributeError`. Equality and hashing are those of `Locus` (by
`uid`), so two genes with the same body compare equal.

| Name | Type | One line |
|---|---|---|
| `row` | `int` | The gene row. |
| `chrom`, `start`, `end`, `strand` | `str`, `int`, `int`, `str` | The gene body. |
| `gene_id`, `gene_name`, `gene_type` | `str` | From the gene record. |
| `tss` | `Locus` | `G.tss` row `G.genes.tss[i]`: the 1-bp start of the gene record, or of the chosen transcript after `select_isoforms`. |
| `transcripts` | int64 array | The gene's transcript rows, ascending (empty for a gene without transcripts). |
| `exons` | `Loci` | The gene's distinct exons, in `features` row order: an exon shared by several isoforms is one row. |
| `canonical` | `str` or `None` | `transcript_id` of `genes.canonical[i]`; `None` before `select_isoforms` or for a gene without transcripts. |
| `uid`, `length`, `center`, `overlaps`, `distance_to`, `sequence`, `copy` | | Inherited from `Locus`; `copy()` returns a plain `Locus`. |

```python
g = G["GENE_A"]
g, type(g).__name__, g.row
# -> (Gene(GENE_A, chr1:1,000-5,000(+), protein_coding), 'GeneView', 0)
g.gene_id, g.gene_name, g.gene_type, g.tss, g.canonical
# -> ('G1', 'GENE_A', 'protein_coding', Locus(chrom='chr1', start=1000, end=1001, strand='+'), None)
g.transcripts, G.transcripts.transcript_id[g.transcripts]
# -> (array([0, 1]), array(['T1', 'T1b'], dtype=object))
g.exons.to_records()                        # T1's three exons and T1b's one
# -> [('chr1', 1000, 1200, '+'), ('chr1', 2000, 2500, '+'), ('chr1', 4000, 5000, '+'), ('chr1', 2000, 5000, '+')]
G["GENE_B"].exons.to_records()
# -> [('chr1', 10000, 10400, '-'), ('chr1', 10600, 11000, '-')]
for gv in G:
    print(gv)
# -> Gene(GENE_A, chr1:1,000-5,000(+), protein_coding)
#    Gene(GENE_B, chr1:10,000-11,000(-), lncRNA)
#    Gene(GENE_C, chr2:20,000-30,000(+), protein_coding)
```

{: .tip }
Whole-annotation work belongs on the tables, not on views. The starts of all
genes are `G.tss.take(np.unique(G.genes.tss))`, the representative
transcripts' bodies `G.spans.take(np.unique(G.transcripts.span[rep[rep >= 0]]))`
with `rep = G.representative()`, and every CDS interval
`G.features.take(np.unique(G.links.feature[G.links.kind == 1]))`.

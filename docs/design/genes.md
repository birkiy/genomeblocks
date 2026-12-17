---
title: Genes
parent: Concepts
layout: default
nav_order: 2
---

# Genes
{: .no_toc }

`Genes` parses a GTF, GFF3 or UCSC genePred table into three record tables
that point by row into three tables of distinct intervals, in the same
0-based half-open coordinates as every other table. Promoter windows, region
labels, nearest genes and isoform selection are vectorised queries on those
tables.
{: .fs-5 .fw-300 }

1. TOC
{:toc}

## Records point to intervals
{: .sec-navy }

<figure class="gb-fig"><div class="gb-fig-body">
{% include diagrams/genes-model.svg %}
</div><figcaption>
<strong>Three record tables, three interval tables, linked by row number.</strong> <code>genes</code>, <code>transcripts</code> and <code>links</code> are <code>Props</code> of numpy columns; their pointer columns (<code>genes.span</code>, <code>genes.tss</code>, <code>transcripts.gene</code>, <code>transcripts.span</code>, <code>transcripts.tss</code>, <code>links.transcript</code>, <code>links.feature</code>) hold row numbers into <code>genes</code>, <code>transcripts</code> or the <code>Loci</code> <code>spans</code>, <code>tss</code> and <code>features</code>, which share one <code>Assembly</code> and hold each interval once. <code>read</code> reads the file with polars and applies <code>start − 1</code> once while parsing. Records that share an interval point to one row: GENE_A and T1 to <code>spans</code> row 0, an exon and a CDS piece of T1 to <code>features</code> row 1.
</figcaption></figure>

An annotation repeats intervals. Isoforms share exons, a gene body is often
the body of one of its transcripts, and a gene record and a transcript often
start at the same base. A table of intervals in genomeblocks never holds the
same `(chrom, start, end, strand)` twice, so uid lookups and set operations
are exact. `Genes` therefore keeps the records and the intervals apart:

| Record table (`Props`) | Columns | Points to |
|---|---|---|
| `genes` | `gene_id`, `gene_name`, `gene_type`, `strand` (+ `canonical` after isoform selection) | `span` → `spans`, `tss` → `tss` |
| `transcripts` | `transcript_id` (+ `tss_score`, `tss_support`) | `gene` → `genes`, `span` → `spans`, `tss` → `tss` |
| `links` | `kind` (int8: 0 exon, 1 CDS, 2 5′UTR, 3 3′UTR), `exon_number` | `transcript` → `transcripts`, `feature` → `features` |

| Interval table (`Loci`) | Holds, once each |
|---|---|
| `spans` | gene and transcript bodies |
| `tss` | 1-bp starts of gene records and transcripts, strand kept |
| `features` | exon, CDS and UTR intervals |

Records that share an interval point to the same row, and the pointer columns
are int64 row numbers. A `kind` lives on the link, not on the interval, so one
`features` row can be an exon of one transcript and a CDS piece of another.
On GENCODE v38 basic the three interval tables hold 124,175 bodies for
172,481 gene and transcript records, 111,391 starts for 172,481 records, and
545,541 features for 1,580,709 links.

```python
import numpy as np
import genomeblocks as gb

genes = gb.Genes.read("genes.gtf")
genes
# -> Genes(3 genes, 4 transcripts, 7 exons)
G, T, K = genes.genes, genes.transcripts, genes.links
G.span, T.span                                  # GENE_A and T1 share body row 0
# -> (array([0, 1, 2]), array([0, 3, 1, 2]))
K.feature, K.kind                               # link 4 (a CDS piece) reuses feature row 1 (an exon)
# -> (array([ 0,  1,  2,  3,  1,  4,  5,  6,  7,  8,  9, 10, 11]), array([0, 0, 0, 1, 1, 1, 2, 3, 0, 0, 0, 0, 1], dtype=int8))
genes.spans.assembly is genes.tss.assembly is genes.features.assembly
# -> True
```

**Read-only and immutable.** Every column of a record table is a read-only
numpy array, and the pointer columns cannot be replaced or deleted (the error
names the fix: build a new `Genes`). No method changes a `Genes`:
`select_isoforms`, `take` and `overlaps` return new objects. A view, a cached
index and a result can therefore share these arrays without copying, and a
cache (the lookup index, the annotation sets) never goes stale. Other columns
can be added to a record table; the stored array is a read-only copy.

```python
G.tss[0] = 3
# -> ValueError: assignment destination is read-only
G["tss"] = np.zeros(3, np.int64)
# -> ValueError: 'tss': frozen key of this Props; it cannot be rebound or removed, build a new owner object instead: build a new Genes (select_isoforms, take, or the Genes constructor)
```

**Order.** Records are in file order: genes are the first record of each
`gene_id`, then genes made for transcripts without a `gene` record. Interval
rows are in order of first use, the gene records first, then the transcript
records (for `features`, the links). Nothing is sorted by position, so a
result aligned to the records lines up with the file.

## From file lines to six tables
{: .sec-navy }

Every reader works the same way. It reads the records into columns, encodes
chromosome names on the `Assembly`, and makes each interval table distinct with
one lexsort over `(chromosome, start, end, strand)`; every record then stores
the row of its interval. A repeated interval is therefore never an error. The
constructor checks that every pointer is in range, that the columns of one
record table have one length, and that the three `Loci` share one `Assembly`.

- **GTF / GFF3** (`Genes.read`) is read once with polars into a frame of
  `chrom, feature, start, end, strand` plus one column per attribute. GFF3 is
  told apart by the extension or by the attribute column (`key=value` against
  `key "value"`); its links follow `ID` / `Parent`, and GENCODE's `gene_id` /
  `transcript_id` attributes are used when present, else `ID` / `Name` /
  `biotype` (Ensembl, RefSeq). Ensembl's `rank=` is read as the exon number,
  and a generic `UTR` is resolved to 5′ or 3′ by its position relative to the
  transcript's CDS. Features link to transcripts on (`gene_id`,
  `transcript_id`), so a `transcript_id` that appears under two genes builds.
- **UCSC genePred** (`Genes.read_ucsc`: refGene, ncbiRefSeq, knownGene,
  genePredExt, refFlat, with or without the leading `bin` column) is already
  0-based. The layout is found from the strand column, exons come from the
  `exonStarts` / `exonEnds` lists, and CDS / UTR pieces are cut from them with
  `cdsStart` / `cdsEnd`.
- **A GTF-like frame** (`Genes.from_frame`: `pyranges.read_gtf`, gtfparse, a
  polars or pandas frame) is converted to a polars frame and built by the same
  code as `read`. `one_based` is decided from the input (PyRanges and a
  column named `Start` are 0-based) unless given.
- `chr_map` renames chromosomes before they are encoded; `gene_name_key` /
  `gene_type_key` pick the attribute names (GENCODE defaults); transcripts
  whose gene has no `gene` record get a gene record of their own.

## Starts and promoter windows
{: .sec-navy }

A start is the 1-bp interval `[t, t + 1)` with `t = start` on `+` (and
unstranded) and `t = end − 1` on `−` (`genes.tss_base`). A gene's start is
that of the gene record as the file states it, `genes.tss[G.tss[g]]`; a
transcript's is `genes.tss[T.tss[k]]`. A gene record of a filtered annotation
can start upstream of every transcript the filter keeps (7,101 of 60,649 genes
in GENCODE v38 basic). The gene TSS stays where the annotation puts it, and
`select_isoforms` moves it to a chosen transcript's start when asked.

`promoters(r)` is `genes.tss.slop(r)`: one window per `tss` row, in row
order, carrying the gene columns of the gene that starts there and the
`transcript_id` it stands on. The window is an argument of every call that uses one and is never
stored, so a result cannot be computed with a window the caller did not ask
for. A per-window value becomes a per-gene value through the pointer column,
`values[G.tss]`; the reverse direction needs a reduction, because genes can
share a start.

```python
genes["GENE_A"].tss, genes["GENE_B"].tss
# -> (Locus(chrom='chr1', start=1000, end=1001, strand='+'), Locus(chrom='chr1', start=10999, end=11000, strand='-'))
P = genes.promoters(500)
P.take(np.unique(G.tss)).to_records()           # the gene starts' windows
# -> [('chr1', 500, 1501, '+'), ('chr1', 10499, 11500, '-'), ('chr2', 19500, 20501, '+')]
```

`promoter_signal(bigwigs, r=, agg=, pick=)` reads each distinct start window it
needs once per bigWig through pybigtools, and indexes per gene from the
per-window values. A window without data reads 0. `pick="max"` takes, per
track, the transcript whose window is highest. `pick="gene"` takes the gene's
own start.

## Finding genes
{: .sec-navy }

`genes[key]`, `key in genes` and `rows(keys)` share one lookup index, built on
first use: the exact `gene_id`, the case-folded `gene_name`, and the
case-folded `gene_id` without its version suffix, each mapping to gene rows. A
key that equals a `gene_id` resolves there; otherwise all candidates by name
and by unversioned id are collected. One candidate gives its row; several
raise `KeyError` listing them, so a duplicated symbol never resolves silently
to whichever gene came last. `take(rows)` builds a new `Genes` from gene rows
and renumbers the pointers; it carries the transcripts and links of those
genes and only the intervals they use.

`genes[key]` returns a `GeneView`: a `Locus` whose coordinates are read from
`spans` row `G.span[i]`, with the TSS, the transcript rows and the distinct
exons one attribute away. The view stores the `Genes` and the row only.

```python
g = genes["GENE_A"]
g, g.row, g.transcripts, len(g.exons)
# -> (Gene(GENE_A, chr1:1,000-5,000(+), protein_coding), 0, array([0, 1]), 4)
```

## Labelling regions: the annotation sets
{: .sec-navy }

<figure class="gb-fig"><div class="gb-fig-body">
{% include diagrams/genes-annot.svg %}
</div><figcaption>
<strong>The highest-priority class wins.</strong> <code>labels(cres, r=)</code> tests every CRE against the promoter windows of the gene starts, built on each call from <code>r</code>, then the four cached sets <code>annot['utr5']</code>, <code>annot['utr3']</code>, <code>annot['exon']</code> and <code>annot['body']</code>, and labels it with the first set it touches in that order; a CRE that touches none is <em>Intergenic</em>. The label is a code into <code>LABELS</code>.
</figcaption></figure>

`genes.annot` is a dict of four `Loci`, built on first access and cached:
`body` is the distinct gene bodies (`spans` rows used by `G.span`), and
`exon`, `utr5`, `utr3` are the `features` rows of that kind, merged. None of
them depends on a window, so the cache never goes stale. `labels(L, r=)`
builds the promoter set on each call, from the windows of the gene starts,
merged.

```python
cre = gb.Loci.read("peaks.bed")
{k: len(v) for k, v in genes.annot.items()}
# -> {'body': 3, 'exon': 5, 'utr5': 1, 'utr3': 1}
genes.labels(cre)                               # int8 codes into genes.LABELS
# -> array([5, 5, 3, 5, 5, 0, 0], dtype=int8)
genes.labels(cre, r=100)
# -> array([5, 2, 3, 2, 5, 0, 0], dtype=int8)
```

`labels` writes the codes in increasing priority (body → exon → utr3 → utr5
→ promoter), so the last write is the highest class: five vectorised
`overlap_any` calls against merged sets, whatever the number of CREs.

`nearest(L, max_distance=)` is one `Loci.nearest` call against the distinct
gene starts (`tss` rows `np.unique(G.tss)`). The gap it returns becomes signed
by the gene's strand (negative upstream), and the lowest gene row is reported
among genes that share the chosen start. The answer has one row per row of
`L`, `(-1, None, NaN)` where there is no gene start on the chromosome or none
within `max_distance`.

```python
genes.nearest(cre).tail(3)
# ->    gene gene_name  distance
#    4     1    GENE_B       0.0
#    5     2    GENE_C  -19400.0
#    6     2    GENE_C  -14900.0
```

Both meet `L` through the naming check of `Loci`: a naming-style mismatch
raises, and rows on chromosomes the annotation lacks give one warning with
their count.

## Picking the isoform your cells use
{: .sec-navy }

<figure class="gb-fig"><div class="gb-fig-body">
{% include diagrams/genes-isoforms.svg %}
</div><figcaption>
<strong>Open chromatin decides the TSS.</strong> An isoform is <em>supported</em> when its start window (± <code>r</code>) overlaps a peak. When bigWigs are also given, its window signal must exceed <code>min_signal</code> and reach <code>min_frac</code> of the gene's best. The longest supported isoform becomes canonical (<code>rank="signal"</code> picks the strongest instead). The gene's start, and with <code>collapse=True</code> its body, then point to it, and every downstream label and nearest-gene call reads them.
</figcaption></figure>

`select_isoforms(cre, bw, r=, ...)` is one pass over the transcript records:

1. the start windows of all transcripts are rows of `promoters(r)`, and one
   `overlap_any` against the peaks (a `Loci`, or a list of `Loci` merged)
   gives the candidates;
2. with `bw`, each distinct candidate window is read once per bigWig and
   scored by its highest value over the bigWigs. The support rule is then
   applied with a `maximum.at` per gene.
3. the winner per gene is the first row of a `lexsort` on (gene, −length,
   −score, transcript id), or (gene, −score, −length, ...) for
   `rank="signal"`; genes with no supported isoform fall back to all of
   theirs, so every gene with a transcript gets a canonical one.

The result is a new `Genes` on the same interval tables and links, with new
record tables: `transcripts` gains `tss_score` (NaN = not scored) and
`tss_support`; `genes` gains `canonical` (transcript row, `-1` = none), and
its `tss` pointer, with `collapse=True` its `span` pointer too, moves to the
winner's rows. No coordinate is rewritten, and the gene record's own body and
start remain rows of `spans` and `tss`, so the source object and every array
aligned to its records stay valid.

```python
S = genes.select_isoforms(gb.Loci.from_records([("chr1", 1900, 2100)]), r=200, verbose=False)
S.genes.canonical, S.transcripts.tss_support
# -> (array([1, 2, 3]), array([False,  True, False, False]))
G.span, S.genes.span                            # GENE_A now points to T1b's body (row 3)
# -> (array([0, 1, 2]), array([3, 1, 2]))
S.spans is genes.spans
# -> True
S.representative(), S.representative(canonical=False)
# -> (array([1, 2, 3]), array([0, 2, 3]))
```

`representative()` (canonical when selected, else the longest, `-1` for a
gene without transcripts) is what `to_bed12` writes.

## Exports and persistence
{: .sec-navy }

| Call | Gives |
|---|---|
| `to_pandas(table)`, `to_polars(table)`, `to_arrow(table)` | one record table (`genes`, `transcripts`, `links`) with the coordinates of the pointed-to interval joined in and the pointers kept (`transcripts` gains `gene_id` / `gene_name`, `links` the `kind` name, `transcript_id`, `gene_id`) |
| `spans.to_pandas()`, `tss.to_pandas()`, `features.to_pandas()` | the interval tables, as any `Loci` |
| `cols["gene_name"]`, `G["x"] = values` | a gene column as a numpy array (`gene_id`, `gene_name`, `gene_type` and the columns added with `attach` or by assignment), one value per gene record |
| `to_gtf(path)` | a GTF again, 1-based (`start + 1`): genes, then transcripts, then links; a shared interval is written once per record, so `read` reads it back to the same tables |
| `to_bed12(path=None, canonical=True)` | one BED12 line per gene from its representative transcript; exons as blocks, CDS as the thick part |
| `save(dir)` / `Genes.load(dir)` | six parquet files plus `meta.json` (format `genomeblocks.Genes/3`, source filename, coordinates) |
| `shape`, `columns`, `head()`, protocols | the genes frame, through `TableMixin` |

```python
S.to_bed12().splitlines()[0]
# -> 'chr1\t2000\t5000\tGENE_A\t0\t+\t5000\t5000\t0\t1\t3000\t0'
S.save("genes_tables")
gb.Genes.load("genes_tables").genes.canonical
# -> array([1, 2, 3])
import polars as pl
pl.DataFrame(S).shape
# -> (3, 11)
```

## Costs
{: .sec-navy }

- **Parsing** is one polars read with attribute extraction, then one lexsort
  per interval table; the Python side only assembles finished columns, so a
  GENCODE GTF takes seconds.
- **The annotation sets** are three `merge` calls and one `take`, built once
  per `Genes`.
- **Labelling** is five `overlap_any` calls over all CREs at once, plus one
  `merge` of the promoter windows; the nearest gene is one `Loci.nearest`.
- **Gene windows** (`overlaps` with a region) read the kept layers of `spans`:
  a few bisects per layer, so one long gene body does not widen every lookup.
- **Isoform selection** is one `overlap_any` over the distinct transcript
  starts plus one bigWig summary per distinct candidate window and bigWig
  when `bw` is given.
- **Memory:** intervals shared by records are stored once; a record costs its
  pointer columns (8 bytes each) and its id columns (object arrays).

Measured numbers are on the [Benchmarks]({{ '/benchmarks/' | relative_url }}) page.

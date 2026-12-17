---
title: Genes
parent: User Guide
layout: default
nav_order: 3
---

# Genes
{: .no_toc }

Gene annotations parsed from GTF / GFF3 or UCSC genePred, in the same 0-based
coordinates as every other table, with the tools that tie CREs to genes:
promoter windows, promoter signal, region classes, the nearest gene, and
isoform selection from your own ATAC data.
{: .fs-5 .fw-300 }

## Table of contents
{: .no_toc .text-delta }

1. TOC
{:toc}

---

## What it is
{: .sec-navy }

A `Genes` object holds three record tables and three interval tables on one
`Assembly`. The record tables say what the annotation contains; the interval
tables hold each interval once; records point to intervals, and to each other,
by row number.

| Table | Kind | One row per | Points to |
|---|---|---|---|
| `genes.genes` | records (`Props`) | gene: `gene_id`, `gene_name`, `gene_type`, `strand` | `span` → `spans`, `tss` → `tss` |
| `genes.transcripts` | records (`Props`) | transcript: `transcript_id` | `gene` → `genes`, `span` → `spans`, `tss` → `tss` |
| `genes.links` | records (`Props`) | exon / CDS / UTR of one transcript: `kind`, `exon_number` | `transcript` → `transcripts`, `feature` → `features` |
| `genes.spans` | intervals (`Loci`) | distinct gene or transcript body | |
| `genes.tss` | intervals (`Loci`) | distinct 1-bp start | |
| `genes.features` | intervals (`Loci`) | distinct exon / CDS / UTR interval | |

<figure class="gb-fig"><div class="gb-fig-body">
{% include diagrams/genes-model.svg %}
</div><figcaption>
<strong>Records point to intervals by row number.</strong> <code>genes.transcripts.gene[k]</code> is the row of transcript <em>k</em>'s gene, <code>genes.genes.span[g]</code> the row of gene <em>g</em>'s body in <code>genes.spans</code>, and <code>genes.links.feature[j]</code> the row of link <em>j</em>'s interval in <code>genes.features</code>. GENE_A and T1 have the same body and point to the same <code>spans</code> row; an exon of T1 and a CDS piece with the same bases point to the same <code>features</code> row. The GTF's 1-based starts lose one on the way in, so every interval table compares directly with your peaks.
</figcaption></figure>

A `Props` is a dict of numpy columns with attribute access:
`genes.genes.gene_name` is `genes.genes["gene_name"]`. The columns are
read-only arrays. Isoforms that share an exon point to the same `features`
row, and a gene whose body equals one of its transcripts' bodies points to the
same `spans` row, so no interval is stored twice and every interval table
answers uid lookups exactly.

`genes.cols` reads the gene columns, as `Loci.cols` and `Pairs.cols` do:
`genes.cols["gene_name"]` holds one value per gene, and so does any column
added with `attach` on a gene key or assigned with `genes["x"] = values`.

The examples on this page use a small GTF, `genes.gtf`, with three genes:
`GENE_A` (chr1:1000-5000, `+`, isoforms `T1` with three exons and `T1b` with
one), `GENE_B` (chr1:10000-11000, `-`) and `GENE_C` (chr2:20000-30000, `+`).
The peaks are a seven-row BED6 file, `peaks.bed`, and the signal a bigWig with
values on chr1 only, `signal.bw`.

```python
import numpy as np
import genomeblocks as gb

genes = gb.Genes.read("genes.gtf")
genes
# -> Genes(3 genes, 4 transcripts, 7 exons)
genes.counts()
# -> {'genes': 3, 'transcripts': 4, 'exons': 7, 'CDS': 4, 'UTR': 2}
genes.transcripts.transcript_id, genes.transcripts.gene
# -> (array(['T1', 'T1b', 'T2', 'T3'], dtype=object), array([0, 0, 1, 2]))
genes.spans.to_records()            # three gene bodies (equal to T1, T2, T3) and T1b's body
# -> [('chr1', 1000, 5000, '+'), ('chr1', 10000, 11000, '-'), ('chr2', 20000, 30000, '+'), ('chr1', 2000, 5000, '+')]
```

**Coordinates.** Every table is 0-based, half-open. A GTF / GFF3 record
`start end` (1-based, closed) is stored as `[start - 1, end)`; UCSC genePred
tables are already 0-based and are stored as they are. Gene bodies, exons and
promoters therefore compare directly with peaks.

**The TSS rule.** A start is the 1-bp interval `[t, t + 1)` on the record's
strand, with `t = start` on `+` (and unstranded) and `t = end - 1` on `-`. A
gene's TSS is the start of the gene record as the file states it:
`genes.tss[genes.genes.tss[g]]`.

```python
genes["GENE_A"].tss                 # GTF: chr1 1001-5000 (+)  ->  [1000, 5000)
# -> Locus(chrom='chr1', start=1000, end=1001, strand='+')
genes["GENE_B"].tss                 # GTF: chr1 10001-11000 (-) -> [10000, 11000)
# -> Locus(chrom='chr1', start=10999, end=11000, strand='-')
genes.tss[genes.genes.tss[1]]
# -> Locus[1](chr1:10999-11000(-))
```

<figure class="gb-fig"><div class="gb-fig-body">
{% include diagrams/genes-tss-rule.svg %}
</div><figcaption>
<strong>The TSS is the 1-bp interval <code>[t, t+1)</code>, with <code>t = start</code> on '+' and <code>t = end − 1</code> on '−'.</strong> A GTF row <code>1001 5000 +</code> is stored as <code>[1000, 5000)</code>: the 1-based start loses one, the end stays. Its TSS is <code>[1000, 1001)</code> at the left edge. A '−' gene <code>10001 11000</code> is stored as <code>[10000, 11000)</code> and its TSS is <code>[10999, 11000)</code>, the last base, at the right edge. No promoter window is stored: <code>genes.promoters(r)</code> builds <code>[t − r, t + r + 1)</code> around that base on each call, <code>[0, 2001)</code> and <code>[9999, 12000)</code> for <code>r = 1000</code>, clipped at 0 and at a chromosome size the <code>Assembly</code> holds. The 1-bp boxes are drawn wider than scale.
</figcaption></figure>

As a table, the object is its genes frame, `to_pandas("genes")`: `len`,
`shape`, `columns`, `head()`, `tail()` and the Arrow / dataframe protocols
read it. That frame starts with the body coordinates, then `tss_start` and the
record columns. `describe()` counts records and distinct intervals.
Iterating the object yields one `GeneView` per gene (below).

```python
genes.shape, genes.columns
# -> ((3, 10), ['chrom', 'start', 'end', 'strand', 'tss_start', 'gene_id', 'gene_name', 'gene_type', 'span', 'tss'])
genes.head()[["chrom", "start", "end", "strand", "tss_start", "gene_id", "gene_name", "gene_type"]]
# ->   chrom  start    end strand  tss_start gene_id gene_name       gene_type
#    0  chr1   1000   5000      +       1000      G1    GENE_A  protein_coding
#    1  chr1  10000  11000      -      10999      G2    GENE_B          lncRNA
#    2  chr2  20000  30000      +      20000      G3    GENE_C  protein_coding
genes.describe()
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
```

---

## Parsing GTF / GFF3: `Genes.read`
{: .sec-navy }

```python
genes = gb.Genes.read("genes.gtf")
```

| arg | default | meaning |
|---|---|---|
| `gene_name_key`, `gene_type_key` | `'gene_name'`, `'gene_type'` | the attributes that hold the symbol and the biotype in a GTF (Ensembl GTFs use `gene_biotype`) |
| `chr_map` | `None` | rename chromosomes while parsing: `{'1': 'chr1', 'MT': 'chrM'}` |
| `assembly` | `None` | an `Assembly` to share with other tables |
| `cre`, `bw`, `r`, `kw` | `None`, `None`, `1000`, `None` | run `select_isoforms` right after parsing ([below](#picking-the-isoform-your-cells-use-select_isoforms)) |

The file is read with polars. The format is decided by the extension
(`.gtf`, `.gff`, `.gff3`, each also `.gz`) or, failing that, by the attribute
column of the first record. Records of type `gene` and `transcript` build the
gene and transcript records; `exon`, `CDS`, `five_prime_UTR`,
`three_prime_UTR` and the generic `UTR` become links. A generic `UTR` is
classed 5′ or 3′ from its position relative to the transcript's CDS. Other
feature types (`start_codon`, `Selenocysteine`, ...) are ignored. A repeated
`gene_id` keeps its first record. A transcript whose gene has no `gene`
record gets a gene record made from it. A repeated interval is never an
error: the records simply point to the same row.

The three common sources parse without options except `chr_map`:

| Source | File | Gene id / symbol / type | Links |
|---|---|---|---|
| GENCODE GTF | `gencode.v44.annotation.gtf` | `gene_id`, `gene_name`, `gene_type` | `transcript_id` attribute |
| GENCODE GFF3 | `gencode.v44.annotation.gff3` | `gene_id`, `gene_name`, `gene_type` attributes (the `ID` is the fallback) | `ID` / `Parent`; `exon_number` |
| Ensembl GTF | `Homo_sapiens.GRCh38.110.gtf` | `gene_id`, `gene_name`, `gene_biotype` → pass `gene_type_key="gene_biotype"` | `transcript_id`; chromosomes `1`, `2`, `X` → `chr_map` |
| Ensembl GFF3 | `Homo_sapiens.GRCh38.110.gff3` | `ID=gene:ENSG...`, `Name`, `biotype` (the `gene:` / `transcript:` prefixes are stripped) | `ID` / `Parent`; `rank` as the exon number |
| RefSeq GFF3 | `GCF_000001405.40_GRCh38.p14_genomic.gff` | `ID=gene-TP53`, `Name`, `gene_biotype`; transcripts take `transcript_id` (`NM_...`) | `ID` / `Parent`; `NC_000001.11` names → `chr_map` |

```python
ens = gb.Genes.read("Homo_sapiens.GRCh38.110.gtf", chr_map={"1": "chr1", "2": "chr2"},
                    gene_type_key="gene_biotype")
refseq = gb.Genes.read("GCF_000001405.40_GRCh38.p14_genomic.gff", chr_map={"NC_000001.11": "chr1"})
```

{: .warning }
> Peaks and bigWigs you compare with the annotation are checked against its
> chromosome names (the names after `chr_map`). A naming-style mismatch, such
> as `chr1` peaks against an Ensembl annotation read without `chr_map`, raises
> a `ValueError` that names both styles and `Loci.rename_chroms`. Rows on
> chromosomes the annotation lacks give a `UserWarning` with their count.

---

## Parsing UCSC tables: `Genes.read_ucsc`
{: .sec-navy }

UCSC genePred dumps — `refGene.txt`, `ncbiRefSeq.txt`, `knownGene.txt`,
`refFlat.txt`, plain genePred and genePredExt — are one transcript per line
with the exon starts and ends as comma lists. The layout is found from the
position of the strand column, with or without the leading `bin` column.

```python
open("refFlat.txt", "w").write(
    "GENE_A\tNM_1\tchr1\t+\t1000\t5000\t1100\t4300\t3\t1000,2000,4000,\t1200,2500,5000,\n"
    "GENE_B\tNR_2\tchr1\t-\t10000\t11000\t11000\t11000\t2\t10000,10600,\t10400,11000,\n")
ref = gb.Genes.read_ucsc("refFlat.txt")
ref
# -> Genes(2 genes, 2 transcripts, 5 exons)
ref.to_pandas("transcripts")[["chrom", "start", "end", "strand", "transcript_id", "gene_id", "gene_name"]]
# ->   chrom  start    end strand transcript_id gene_id gene_name
#    0  chr1   1000   5000      +          NM_1  GENE_A    GENE_A
#    1  chr1  10000  11000      -          NR_2  GENE_B    GENE_B
```

- Genes are built from the transcripts: one gene per symbol and chromosome
  (`name2` in refGene / ncbiRefSeq / genePredExt, `geneName` in refFlat;
  knownGene and plain genePred have no symbol, so the transcript name is
  used), spanning its transcripts, keyed by the symbol. `gene_type` is empty:
  the tables carry none.
- CDS and UTR links are cut from the exons with `cdsStart` / `cdsEnd`; a
  non-coding transcript (`cdsStart == cdsEnd`) gets exons only. `exon_number`
  counts from the 5′ end, so it runs backwards on `-`.
- Copies of a symbol on another chromosome (alt haplotypes such as
  `chr6_GL000251v2_alt`) are **skipped**; `keep_alt_contigs=True` keeps them
  as separate genes whose `gene_id` and `gene_name` are `SYMBOL__chrom`.
- A transcript id repeated within one gene (MHC paralogs) gets a `__2`,
  `__3` suffix, so nothing is dropped silently.
- Only lines that start with `#` are skipped.
- `chr_map`, `assembly`, `cre` / `bw` / `r` / `kw` work as in `read`.

A GTF handed to `read_ucsc` raises a `ValueError` that names `Genes.read`.

---

## From a frame: `Genes.from_frame`
{: .sec-navy }

A GTF-like frame — one row per gene / transcript / exon / CDS / UTR record —
from `pyranges.read_gtf`, gtfparse, a polars frame or a DataFrame you parsed
yourself. Columns are found by name, ignoring case: the chromosome
(`Chromosome`, `seqname`, `chrom`, ...), the feature type (`Feature`, `type`),
`Start`, `End`, `Strand`, `gene_id`, `transcript_id`, `gene_name`,
`gene_type` / `gene_biotype` and `exon_number`. `gene_id` and `transcript_id`
are required: they link the records. The tables are built with the same rules
as `read`.

```python
import pyranges as pr
gr = pr.read_gtf("genes.gtf")
fg = gb.Genes.from_frame(gr)
fg.genes.gene_id, fg.spans.to_records() == genes.spans.to_records()
# -> (array(['G1', 'G2', 'G3'], dtype=object), True)
```

`one_based` says whether starts are GTF-style. By default a PyRanges object
(or a frame with a column named exactly `Start`) is taken as 0-based and
anything else as 1-based; pass `one_based=True` / `False` to be explicit.

---

## Looking up genes
{: .sec-navy }

`genes[key]` with a gene name, a gene id or a row number returns a `GeneView`:
a `Locus` whose coordinates are the gene body, with the gene's attributes,
TSS, transcripts and exons one attribute away.

```python
g = genes["GENE_A"]                 # or genes["G1"], genes[0]
g
# -> Gene(GENE_A, chr1:1,000-5,000(+), protein_coding)
g.row, g.gene_id, g.gene_type, g.uid, g.length
# -> (0, 'G1', 'protein_coding', 'chr1:1000-5000(+)', 4000)
g.tss
# -> Locus(chrom='chr1', start=1000, end=1001, strand='+')
g.transcripts                       # transcript rows of this gene
# -> array([0, 1])
genes.transcripts.transcript_id[g.transcripts]
# -> array(['T1', 'T1b'], dtype=object)
g.exons.to_records()                # every distinct exon of its isoforms
# -> [('chr1', 1000, 1200, '+'), ('chr1', 2000, 2500, '+'), ('chr1', 4000, 5000, '+'), ('chr1', 2000, 5000, '+')]
g.canonical is None                 # the transcript_id chosen by select_isoforms, else None
# -> True
```

A name lookup forgives case and version suffixes. A key that equals a
`gene_id` gives that gene. Otherwise the key matches a `gene_name` ignoring
case, or a `gene_id` ignoring case and a version suffix (`ENSG00000141510.17`
and `ensg00000141510` find the same gene; GENCODE's `_PAR_Y` genes stay
apart from their X copies). A key that matches two or more genes raises
`KeyError` listing them, so a duplicated symbol never resolves silently to one
of its genes; use the `gene_id` then. A key that matches nothing raises
`KeyError` with up to three close matches.

```python
genes["gene_b"], genes["G2.7"]
# -> (Gene(GENE_B, chr1:10,000-11,000(-), lncRNA), Gene(GENE_B, chr1:10,000-11,000(-), lncRNA))
"GENE_C" in genes, "nope" in genes
# -> (True, False)
genes.rows(["GENE_A", "G2"])        # gene rows for names / ids, in key order
# -> array([0, 1])
genes.rows(["GENE_A", "nope"], missing=-1)
# -> array([ 0, -1])
genes["GENE"]
# -> KeyError: "no gene named 'GENE' (gene_name or gene_id); close matches: GENE_C, GENE_B, GENE_A"
[x.gene_name for x in genes]
# -> ['GENE_A', 'GENE_B', 'GENE_C']
genes.find("gene_")                 # substring match on the name, case-insensitive
# -> [Gene(GENE_A, chr1:1,000-5,000(+), protein_coding), Gene(GENE_B, chr1:10,000-11,000(-), lncRNA), Gene(GENE_C, chr2:20,000-30,000(+), protein_coding)]
```

For whole-table work read the gene columns: `genes.cols["gene_type"]` is a
numpy array, and `genes.transcripts.gene` tells you which gene row each
transcript belongs to.

---

## Choosing genes: `take` and `overlaps`
{: .sec-navy }

`take(rows)` builds a new `Genes` of the chosen genes (rows, or a boolean mask
over the genes) with their transcripts and links and only the intervals they
use. It covers every gene filter. `overlaps(region)` keeps the genes whose
body overlaps a region string, a `Locus` or a `Loci`.

```python
pc = genes.take(genes.cols["gene_type"] == "protein_coding")
pc, pc.cols["gene_name"]
# -> (Genes(2 genes, 3 transcripts, 5 exons), array(['GENE_A', 'GENE_C'], dtype=object))
genes.take(genes.rows(["GENE_C", "GENE_A"])).cols["gene_name"]
# -> array(['GENE_C', 'GENE_A'], dtype=object)
genes.overlaps("chr1:4,500-10,500").cols["gene_name"]
# -> array(['GENE_A', 'GENE_B'], dtype=object)
```

A per-gene array of `genes` lines up with the result as `values[rows]` or
`values[mask]`.

---

## TSS and promoters
{: .sec-navy }

The starts are a `Loci` already: `genes.tss` holds every distinct start of a
gene record or a transcript, and the index columns say whose start each row
is. `promoters(r)` returns the window `[t - r, t + r + 1)` around every `tss`
row, in the same row order, with the columns of its gene (`gene_id`,
`gene_name`, `gene_type` and any added gene column) and the `transcript_id`
whose start it is. The window is given per call and nothing is stored.

```python
genes.tss.to_records()
# -> [('chr1', 1000, 1001, '+'), ('chr1', 10999, 11000, '-'), ('chr2', 20000, 20001, '+'), ('chr1', 2000, 2001, '+')]
gene_starts = genes.tss.take(np.unique(genes.genes.tss))      # the gene starts only
gene_starts.to_records()
# -> [('chr1', 1000, 1001, '+'), ('chr1', 10999, 11000, '-'), ('chr2', 20000, 20001, '+')]
coding = genes.genes.tss[genes.cols["gene_type"] == "protein_coding"]
genes.tss.take(np.unique(coding)).to_records()
# -> [('chr1', 1000, 1001, '+'), ('chr2', 20000, 20001, '+')]
P = genes.promoters(1000)
P.to_pandas()
# ->   chrom  start    end strand gene_id gene_name       gene_type transcript_id
# -> 0  chr1      0   2001      +      G1    GENE_A  protein_coding            T1
# -> 1  chr1   9999  12000      -      G2    GENE_B          lncRNA            T2
# -> 2  chr2  19000  21001      +      G3    GENE_C  protein_coding            T3
# -> 3  chr1   1000   3001      +      G1    GENE_A  protein_coding           T1b
P.take(np.unique(genes.genes.tss)).to_records()
# -> [('chr1', 0, 2001, '+'), ('chr1', 9999, 12000, '-'), ('chr2', 19000, 21001, '+')]
```

To go from a per-window value to a per-gene value, index with the pointer
column: `values[genes.genes.tss]` gives one value per gene from one value per
`tss` row (or per `promoters(r)` row). Going the other way needs care,
because several genes can share a start.

```python
n_peaks = P.count_overlaps(gb.Loci.read("peaks.bed"))    # one count per tss row
n_peaks[genes.genes.tss]                                 # one count per gene
# -> array([2, 2, 0])
```

### Genes in a join

A `Genes` takes part in set algebra and joins as it is. A gene stands at its
promoter, so `genes @ cre` joins each gene to the peaks around its start, and
the same count per gene comes back as a numpy array, one value per gene.

```python
cre = gb.Loci.read("peaks.bed")
(genes @ cre).count()
# -> array([2, 2, 0])
(genes @ cre).collect()[["gene_name", "promoters.start", "promoters.end", "loci"]]
# ->   gene_name  promoters.start  promoters.end  loci
# -> 0    GENE_A                0           2001     0
# -> 1    GENE_A                0           2001     1
# -> 2    GENE_B             9999          12000     3
# -> 3    GENE_B             9999          12000     4
```

The window is 1,000 bases on each side of the start. The start is that of
the canonical transcript when isoforms were selected, and else that of the
transcript with the longest body. `GENE_A` has two isoforms. After
`select_isoforms` picks `T1b`, its window moves to the start of `T1b`.

```python
picked = genes.select_isoforms(gb.Loci.from_records([("chr1", 2500, 2600)]), verbose=False)
picked.genes["canonical"]                 # -> array([1, 2, 3])   transcript rows
(picked @ cre).collect()[["gene_name", "promoters.start", "promoters.end", "loci"]]
# ->   gene_name  promoters.start  promoters.end  loci
# -> 0    GENE_A             1000           3001     0
# -> 1    GENE_A             1000           3001     1
# -> 2    GENE_B             9999          12000     3
# -> 3    GENE_B             9999          12000     4
```

A gene record without a transcript uses its own start, and two genes that
start at the same base share one window.

`promoters(r=, by=)` chooses the start by a value of the transcripts: `by`
names a transcript column, such as expression attached by `transcript_id`, and
the transcript with the highest value gives the start. It returns a `Loci` of
one window per gene, with the gene columns.

```python
import pandas as pd
tpm = pd.DataFrame({"transcript_id": ["T1", "T1b", "T2", "T3"], "tpm": [1.0, 5.0, 3.0, 2.0]})
windows = genes.attach(tpm, on="transcript_id").promoters(r=1000, by="tpm")
windows.to_pandas()[["chrom", "start", "end", "strand", "gene_name", "transcript_id", "tpm"]]
# ->   chrom  start    end strand gene_name transcript_id  tpm
# -> 0  chr1   1000   3001      +    GENE_A           T1b  5.0
# -> 1  chr1   9999  12000      -    GENE_B            T2  3.0
# -> 2  chr2  19000  21001      +    GENE_C            T3  2.0
```

[Combining tables]({{ '/guide/combine/' | relative_url }}) has the rest.

### Signal at promoters: `promoter_signal`

`promoter_signal(bigwigs, r=1000, agg="mean", pick="max")` reads one start
window per gene and track. With `pick="max"` it takes, per track, the gene's
transcript whose window has the highest value; with `pick="gene"` the gene's
own start. It returns two arrays of shape `(genes, tracks)`: the values, and
the transcript row each value came from (`-1` for the gene record's own
start). Each distinct start is read once.

```python
values, transcript = genes.promoter_signal("signal.bw", r=200)
# -> UserWarning: rows on chromosomes a bigWig lacks stay 0: 1 on track 0 (chr2)
values.round(3), transcript
# -> (array([[6.182],
#           [4.184],
#           [0.   ]]), array([[0],
#           [2],
#           [3]]))
```

The bigWig has no data on chr2, so `GENE_C` reads 0, and the call warns that
one window lies on a chromosome the bigWig lacks. `agg` is taken over the
bases of the window that have data, so a `mean` is not diluted by gaps in the
track.

---

## Annotating loci
{: .sec-navy }

### The annotation sets

`genes.annot` is a dict of `Loci` built on first use and cached: the raw
material of the region classes. They are ordinary tables you can intersect
with.

| Key | Content |
|---|---|
| `annot['body']` | the distinct gene bodies |
| `annot['exon']` | all exons of all isoforms, merged |
| `annot['utr5']`, `annot['utr3']` | all 5′ / 3′ UTRs, merged |

The promoter windows are not in `annot`: they depend on `r`, so they come from
`promoters(r)` on each call.

```python
genes.annot["exon"].to_records()
# -> [('chr1', 1000, 1200, '+'), ('chr1', 2000, 5000, '+'), ('chr1', 10000, 10400, '-'), ('chr1', 10600, 11000, '-'), ('chr2', 20000, 30000, '+')]
cre = gb.Loci.read("peaks.bed")
prom = genes.promoters(1000).take(np.unique(genes.genes.tss))
cre.subtract(prom).to_records()                     # the parts of the peaks away from gene starts
# -> [('chr1', 2001, 2100, '-'), ('chr1', 4900, 5100, '+'), ('chr1', 9950, 9999, '.'), ('chr2', 500, 600, '+'), ('chr2', 5000, 5100, '+')]
```

### Region class per locus: `labels` / `annotations`

```python
genes.annotations(cre)
# ->                    uid    annotation
#    0     chr1:900-1100(+)  Promoter-TSS
#    1    chr1:1900-2100(-)  Promoter-TSS
#    2    chr1:4900-5100(+)          3UTR
#    3   chr1:9950-10050(.)  Promoter-TSS
#    4  chr1:10900-11100(-)  Promoter-TSS
#    5      chr2:500-600(+)    Intergenic
#    6    chr2:5000-5100(+)    Intergenic
```

`annotations(L, r=1000)` returns a DataFrame (`uid`, `annotation`);
`labels(L, r=1000)` the same thing as an int8 code per row, indexing
`genomeblocks.genes.LABELS` (`Intergenic`, `Intronic`, `Exonic`, `3UTR`,
`5UTR`, `Promoter-TSS`), which is what you store as a column. The
highest-priority class a row overlaps wins: **Promoter-TSS > 5UTR > 3UTR >
Exonic > Intronic > Intergenic**. A row inside a gene body that touches no exon
is Intronic. `L` must be a `Loci`; a frame or a path raises `TypeError`
naming `Loci.read` / `Loci.from_frame`.

<figure class="gb-fig"><div class="gb-fig-body">
{% include diagrams/genes-annot.svg %}
</div><figcaption>
<strong>The first set a CRE touches names it.</strong> <code>labels()</code> tests each row against the promoter windows of the gene starts (rows of <code>promoters(r)</code>, built on each call), then the cached sets <code>genes.annot['utr5']</code>, <code>['utr3']</code>, <code>['exon']</code> and <code>['body']</code>; the first hit wins, so a CRE on a promoter is <em>Promoter-TSS</em> even when it also lies in an exon, and one inside a body that touches no exon is <em>Intronic</em>. <code>r</code> sets the width of the first set and so moves the first boundary.
</figcaption></figure>

```python
from genomeblocks.genes import LABELS
LABELS[genes.labels(cre)]
# -> array(['Promoter-TSS', 'Promoter-TSS', '3UTR', 'Promoter-TSS',
#           'Promoter-TSS', 'Intergenic', 'Intergenic'], dtype=object)
LABELS[genes.labels(cre, r=100)]
# -> array(['Promoter-TSS', 'Exonic', '3UTR', 'Exonic', 'Promoter-TSS',
#           'Intergenic', 'Intergenic'], dtype=object)
```

`r` is the one knob: with ±1 kb promoters four of the rows are promoter; with
±100 bp two of them fall into exons.

### Nearest gene: `nearest`

`nearest(L, max_distance=None)` gives, for every row of `L` in order, the gene
whose start is nearest: its row, its name, and the signed distance from the
row to the start. The distance is 0 when the start lies inside the row or
touches it, otherwise the number of bases between them. It is negative when
the row lies upstream of the gene (below a `+` gene's start, above a `-`
gene's) and positive downstream. A row with no gene start on its chromosome,
or none within `max_distance`, gets `(-1, None, NaN)`.

```python
genes.nearest(cre)
# ->    gene gene_name  distance
#    0     0    GENE_A       0.0
#    1     0    GENE_A     899.0
#    2     0    GENE_A    3899.0
#    3     1    GENE_B     949.0
#    4     1    GENE_B       0.0
#    5     2    GENE_C  -19400.0
#    6     2    GENE_C  -14900.0
genes.nearest(cre, max_distance=1000)
# ->    gene gene_name  distance
#    0     0    GENE_A       0.0
#    1     0    GENE_A     899.0
#    2    -1      None       NaN
#    3     1    GENE_B     949.0
#    4     1    GENE_B       0.0
#    5    -1      None       NaN
#    6    -1      None       NaN
```

<figure class="gb-fig"><div class="gb-fig-body">
{% include diagrams/genes-nearest-tss.svg %}
</div><figcaption>
<strong><code>nearest</code> measures to the gene start and signs the gap by the gene's strand.</strong> The seven peaks above against the three gene starts. GENE_A's start lies inside row 0 and GENE_B's inside row 4: distance 0. Rows 1 and 2 lie above GENE_A's '+' start, downstream, so 899 and 3899 are positive; row 3 lies below GENE_B's '−' start, which is downstream on '−', so 949 is positive. Rows 5 and 6 lie below GENE_C's '+' start, upstream: −19400 and −14900. With <code>max_distance=1000</code> the rows farther than 1000 bp (2, 5 and 6) get <code>(-1, None, NaN)</code>.
</figcaption></figure>

The starts searched are the gene starts (`genes.genes.tss`); after
`select_isoforms` they are the chosen transcripts' starts. Among genes that
share the nearest start, the lowest gene row is reported. A row that fits
none can be dropped with `.query("gene >= 0")`.

---

## Picking the isoform your cells use: `select_isoforms`
{: .sec-navy }

A gene record in a GTF spans the **union** of its isoforms, so it starts at
the most upstream *annotated* isoform. For a gene with a long, rarely used
isoform that start can sit tens of kilobases from the promoter that is open in
your cell type, which skews promoter labels and nearest-gene calls.

`select_isoforms` keeps the isoforms whose start window (TSS ± `r`) overlaps a
peak in `cre` and, with `bw`, carries signal; it then points each gene at one
of them. It returns a new `Genes` and leaves the one you called it on as it
was.

<figure class="gb-fig"><div class="gb-fig-body">
{% include diagrams/genes-isoforms.svg %}
</div><figcaption>
<strong>Your open chromatin picks the TSS.</strong> Each isoform's TSS ± <code>r</code> is tested against the peaks (and, with <code>bw</code>, must carry signal above <code>min_signal</code> and <code>min_frac</code> of the gene's best); the longest supported isoform becomes <code>canonical</code> (<code>rank="signal"</code> takes the strongest instead). The gene's TSS points to it, and with <code>collapse=True</code> its body too. Unsupported isoforms stay in <code>transcripts</code>; a gene with none keeps its longest.
</figcaption></figure>

```python
peaks = gb.Loci.from_records([("chr1", 1900, 2100)])     # open over T1b's start, not T1's
selected = genes.select_isoforms(peaks, r=200)
# -> [INFO] Isoform support: 1/3 genes with an open TSS (1/4 isoforms), 2 fell back to the longest isoform.
selected["GENE_A"], selected["GENE_A"].canonical, selected["GENE_A"].tss
# -> (Gene(GENE_A, chr1:2,000-5,000(+), protein_coding), 'T1b', Locus(chrom='chr1', start=2000, end=2001, strand='+'))
genes["GENE_A"].tss                                      # the source is unchanged
# -> Locus(chrom='chr1', start=1000, end=1001, strand='+')
selected.to_pandas("genes")[["gene_name", "start", "end", "tss_start", "canonical"]]
# ->   gene_name  start    end  tss_start canonical
#    0    GENE_A   2000   5000       2000       T1b
#    1    GENE_B  10000  11000      10999        T2
#    2    GENE_C  20000  30000      20000        T3
```

| arg | default | meaning |
|---|---|---|
| `cre` | `None` | peaks: a `Loci`, or a list of `Loci` (merged) |
| `bw` | `None` | a bigWig path or open pybigtools handle, a list of them, or a `{name: path}` dict; a start keeps its **highest** score across them |
| `r` | `1000` | half-window of the start windows |
| `agg` | `'max'` | the bigWig statistic over the window |
| `min_signal` | 0.0 | a supported start must score above this |
| `min_frac` | 0.5 | ... and at least this fraction of its gene's best start score |
| `rank` | `'longest'` | the winner among supported isoforms: the longest, or `'signal'` for the strongest (the other breaks ties, then the transcript id) |
| `collapse` | `True` | also point the gene body at the winner |
| `workers` | `None` | read the bigWigs in that many processes, chosen from the number of windows read unless given; the same scores for any number |
| `verbose` | `True` | the `[INFO]` line |

Either evidence argument works alone: peaks gate first, then the signal cut.
The readers run it for you when given `cre` or `bw`:

```python
atac = gb.Loci.read("peaks.bed")
genes_atac = gb.Genes.read("genes.gtf", cre=atac, bw="signal.bw", r=200)
# -> [INFO] Isoform support: 2/3 genes with an open TSS (3/4 isoforms), 1 fell back to the longest isoform.
genes_atac.genes.canonical
# -> array([0, 2, 3])
```

What the result holds:

- `transcripts.tss_support` — bool per isoform; `transcripts.tss_score` — the
  window score (NaN when no bigWig was given or the isoform was not a
  candidate).
- `genes.canonical` — the chosen transcript **row** per gene (`-1` for a gene
  without transcripts); `selected["TP53"].canonical` gives its id.
- `genes.tss` points to the winner's start, so `labels()`, `nearest()`,
  `GeneView.tss` and the promoter windows of the genes follow the supported
  isoform. With `collapse=True`, `genes.span` points to the winner's body too,
  and so do `annot['body']` and `overlaps`. `annot['exon' / 'utr5' / 'utr3']`
  still pool every isoform.
- **Nothing is dropped and nothing is rewritten.** Every isoform stays in
  `transcripts`, and the gene record's own body and start stay rows of
  `spans` and `tss`. Genes with no supported isoform fall back to all of
  theirs, so every gene with a transcript gets a canonical one.

When no isoform of any gene is supported, `select_isoforms` gives a
`UserWarning` and every gene keeps its top isoform by `rank`.

`representative()` returns one transcript row per gene — the canonical one
when selected, else the longest, `-1` for a gene without transcripts — and is
what `to_bed12` writes:

```python
genes.representative(), selected.representative(), selected.representative(canonical=False)
# -> (array([0, 2, 3]), array([1, 2, 3]), array([0, 2, 3]))
```

---

## Export
{: .sec-navy }

`to_pandas(table)`, `to_polars(table)` and `to_arrow(table)` give one record
table, `'genes'`, `'transcripts'` or `'links'`, with the coordinates of the
interval each record points to joined in, and the links spelled out:
transcripts gain `gene_id` / `gene_name`, links gain the `kind` name,
`transcript_id` and `gene_id`. The interval tables convert as any `Loci`
(`genes.features.to_pandas()`).

```python
genes.to_pandas("links").head(4)[["chrom", "start", "end", "kind", "exon_number", "transcript_id", "gene_id"]]
# ->   chrom  start   end  kind  exon_number transcript_id gene_id
#    0  chr1   1000  1200  exon            1            T1      G1
#    1  chr1   2000  2500  exon            2            T1      G1
#    2  chr1   4000  5000  exon            3            T1      G1
#    3  chr1   1100  1200   CDS            1            T1      G1
```

The genes frame also flows through the protocols: `pl.DataFrame(genes)`,
`duckdb.sql("select * from genes")`.

```python
genes.to_gtf("out.gtf")              # 1-based GTF: genes, then transcripts, then links
print(genes.to_bed12().splitlines()[0])    # one BED12 line per gene: its representative isoform
# -> chr1	1000	5000	GENE_A	0	+	1100	4300	0	3	200,500,1000	0,1000,3000
selected.save("genes_dir")           # six parquet files + meta.json
gb.Genes.load("genes_dir").genes.canonical
# -> array([1, 2, 3])
```

`to_bed12(path=None, canonical=True)` writes to `path` when given, else
returns the text; `canonical=False` always draws the longest isoform.
`to_gtf` writes each shared interval once per record that points to it, so
the file reads back with `read` to the same tables. Saved tables load onto any
`Assembly` (`load(path, assembly=assembly)`) with the columns of `select_isoforms` and
the source filename restored.

---

## End-to-end: annotate CREs and write a table
{: .sec-navy }

```python
import genomeblocks as gb
from genomeblocks.genes import LABELS

cre   = gb.Loci.read("atac.narrowPeak")
genes = gb.Genes.read("gencode.v44.annotation.gtf", cre=cre, bw="atac.bw")   # isoforms with an open TSS

near = genes.nearest(cre)
cre["annot"] = LABELS[genes.labels(cre, r=1000)]
cre["gene"] = near["gene_name"].fillna("").to_numpy(object)
cre["distance"] = near["distance"].to_numpy()

cre.to_pandas(uid=True).to_csv("cre_annotated.csv", index=False)
cre.save("cre_annotated.parquet")                     # columns included
```

Three columns, one per row of the catalogue. Filter or group the rows by
region class or by gene with `cre.where(...)`, or carry them into joins.

---

## See also
{: .sec-navy }

- [Genes API]({{ '/api/genes/' | relative_url }}) — every method and argument.
- [Design: Genes]({{ '/design/genes/' | relative_url }}) — the six-table model and the parsers.
- [Loci]({{ '/guide/loci/' | relative_url }}) — the tables underneath.
- [Combining tables]({{ '/guide/combine/' | relative_url }}) — genes against peaks, loops and variant calls, through their promoters.

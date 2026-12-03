---
title: Home
layout: default
nav_order: 1
description: "A relational model for regulatory genomic data. Datasets are blocks of rows, relations join them, and a question is a chain of six verbs."
permalink: /
---

<div class="gb-eyebrow-row">
  <span class="gb-eyebrow">v3.0 · MIT</span>
  <button type="button" class="gb-install-chip" onclick="gbCopyInstall(this)" title="Copy to clipboard">
    <span class="chip-text">pip install genomeblocks</span>
    <span class="copy-icon" aria-hidden="true">⧉</span>
  </button>
</div>

# genomeblocks
{: .fs-9 }

A relational model for regulatory genomic data
{: .fs-6 .fw-300 }

Almost every regulatory genomics dataset is a projection onto the genome. Peaks, signals, motifs, and variants land on the linear sequence in 1D. Loops and contact maps land on pairs of positions in 3D. Gene records and expression have no position of their own and reach the genome through a start site. A real question crosses several of these projections, and underneath the formats it always has the same shape. It selects some elements, follows how they relate to elements of another dataset, and counts what it finds. Yet each dataset arrives in its own format with its own tool, package, and table. As a result, this shared genomic shape is buried in hand-written joins on names and coordinate strings, rewritten for every analysis.

Genomeblocks makes that shape the interface. It first abstracts the data into one row-based model. Each distinct interval is a row in a table along the linear genome, and its row number is its key. A 1D dataset is a set of rows or a matrix on those rows. A 3D dataset is a set of row pairs. Anything without a position is a record that points to a row. Every object in the library follows this rule, so a join is array indexing, and a new analysis is a few array operations instead of a pipeline of files. It then abstracts the analysis. Datasets become blocks, and the user relates them once, by overlap, through loops, or by a row pointer. Any question is then a path across related blocks, written as a chain of six verbs that start at a block, filter, hop, test for a link, aggregate, and combine sets. The verbs see only rows and relations, so the same chain works whatever assay sits behind a block.

[Quickstart →]({{ '/quickstart/' | relative_url }}){: .btn .btn-primary .fs-5 .mb-4 .mb-md-0 .mr-2 }
[View on GitHub](https://github.com/birkiy/genomeblocks){: .btn .fs-5 .mb-4 .mb-md-0 }

---

## Example
{: .sec-green }

Which GWAS variants sit in a regulatory element that loops to the promoter of KLK3? The example runs on the small files that the [Quickstart]({{ '/quickstart/' | relative_url }}) writes.

```python
import genomeblocks as gb

# datasets become tables of rows
cre   = gb.Loci.make("atac.narrowPeak", keep=["name"])     # intervals
genes = gb.Genes.make("genes.gtf")                         # gene records that point to intervals
sites = gb.Loci.make("gwas.vcf", keep=["id", "P"])         # one-base rows
loops = gb.Pairs.make("loops.bedpe")                       # pairs of rows

# tables become the blocks of one cell
cell = gb.Cell("LNCaP", genome="hg38")
cell["cre"]       = cre
cell["promoters"] = genes.promoters(1000)
cell["snps"]      = sites
cell.add("genes", genes.genes, key="gene_name")
cell["loops"]     = loops
cell["h3k27ac"]   = "h3k27ac.bw"
cell["hic"]       = "hic.cool"

# blocks are related once
cell.relate("snps", "cre", by="overlap")
cell.relate("cre", "promoters", by="loops")
cell.relate("cre", "cre", by="loops")
cell.relate("genes", "promoters", rows="tss")
# the same four in one call: cell.relate("snps & cre", "cre > promoters @ loops", "cre > cre @ loops", "genes ~ promoters @ tss")
cell.measure("cre", "h3k27ac", stat="mean")
cell.measure(("cre", "cre"), "hic", resolution=5000)

# a question is a path across related blocks, in two spellings
cell.snps >> cell.cre >> cell.promoters @ "loops" >> cell.genes["KLK3"]
cell.genes["KLK3"].to("promoters").to("cre", via="loops").to("snps")
# Chain(LNCaP: genes [gene_name='KLK3'] -tss-> promoters -loops-> cre -overlap-> snps)
# 2 rows of snps
#  row chrom  start   end strand  id            P
#    0 chr19  11300 11301      . rs1 3.000000e-12
#    1 chr19  31200 31201      . rs2 4.000000e-09

# contacts are a column of the edges, so a hop can filter on them
cell.cre.where(name="p_klk3").to("cre", where="hic >= 10")
# Chain(LNCaP: cre [name='p_klk3'] -loops[hic >= 10]-> cre)
# 2 rows of cre
#  row chrom  start   end strand name  h3k27ac
#    0 chr19  11000 11600      .   e1     14.0
#    1 chr19  31000 31600      .   e2     22.0
```

<div class="gb-stage-rail">
  <div class="gb-stage green">
    <span class="gb-stage-num">1</span>
    <span><strong>Rows.</strong> Each dataset becomes a table whose row number is the key.</span>
  </div>
  <div class="gb-stage purple">
    <span class="gb-stage-num">2</span>
    <span><strong>Blocks and relations.</strong> Tables get names in a <code>Cell</code> and are related once.</span>
  </div>
  <div class="gb-stage navy">
    <span class="gb-stage-num">3</span>
    <span><strong>Chains.</strong> A question is a path across related blocks, written with six verbs.</span>
  </div>
</div>

---

## The model
{: .sec-navy }

### Rows
{: .no_toc }

| Object | Rows | What it holds | Guide |
|---|---|---|---|
| `Loci` | one distinct interval | chromosome, start, end and strand as numpy columns, plus any named column. The row number is the key | [Loci]({{ '/guide/loci/' | relative_url }}) |
| `Pairs` | one pair of intervals | two row pointers `a` and `b` into one `Loci` of anchors, plus columns such as `score` | [Pairs]({{ '/guide/bedpe/' | relative_url }}) |
| `Genes` | one gene record | gene, transcript and feature records that point by row into three `Loci` (`spans`, `tss`, `features`) | [Genes]({{ '/guide/genes/' | relative_url }}) |
| `Genome` | one chromosome | names, integer codes and sizes that the tables of one analysis share | [Concepts]({{ '/concepts/' | relative_url }}) |
| `Locus` | none | one interval, written `chr1:1,000-2,000` | [Locus API]({{ '/api/locus/' | relative_url }}) |

### Blocks
{: .no_toc }

A `Cell` holds named blocks of six kinds.

| Kind | What it is | Set it from |
|---|---|---|
| intervals | rows on the genome | a `Loci` |
| points | one-base rows | a `Loci` whose rows are one base long |
| records | rows with columns and no position | a dict of columns, a DataFrame or a `Genes` table |
| pairs | pairs of rows | a `Pairs` |
| signal | a value along the genome | a bigWig path, read into a column by `cell.measure` |
| contacts | a value for each pair of positions | a `.cool` or `.mcool` path, read into a column of pairs of rows by `cell.measure` |

### Relations
{: .no_toc }

`cell.relate` declares a relation between the rows of two blocks. A chain walks it in either direction.

| Relation | Spelling | Meaning |
|---|---|---|
| overlap | `by="overlap"` | rows that share a base |
| pairs | `by="loops"` | rows joined by a pair of that pairs block, one end on each |
| shared column | `on="rsid"` | rows with the same value in a column both blocks hold |
| row pointer | `rows="tss"` | a column of one block holds row numbers of the other |

The edges of a relation through a pairs block carry the sum of each numeric pair column, the number of pairs `n` and the distance `d` between the two rows. `cell.measure` adds the contacts of a matrix as one more edge column, and `to`, `having` and `lacking` filter on them with `where=`.

### Six verbs
{: .no_toc }

| Verb | Spelling | What it does |
|---|---|---|
| start | `cell["cre"]` or `cell.cre` | stands on a block |
| filter | `where("h3k27ac > 10")` | keeps the rows a condition holds for |
| hop | `to("promoters")` or `>>` | moves to the related rows of another block |
| test for a link | `having(...)`, `lacking(...)` | keeps rows with or without a link, without moving |
| aggregate | `count()`, `sum("loops.score")` | counts or sums what each starting row reaches |
| combine sets | `a & b`, `a - b`, `a | b`, `a ^ b` | set algebra on the rows of two chains (`both`, `minus`, `either`) |

A chain is the table of the rows it reaches. Each verb computes its rows as it is written, so a wrong name raises on its own line. It prints its rows and converts with `to_pandas`, `to_polars` and `to_arrow`. `rows` gives the row numbers, and `collect` gives the routes. The [Cell guide]({{ '/guide/cell/' | relative_url }}) walks through every verb.

### Files and frames
{: .no_toc }

| In | Out |
|---|---|
| `Loci.make` reads BED, narrowPeak, broadPeak, bedGraph and VCF, gzip too | `to_bed(path)`, `save(path)` as parquet |
| `Pairs.make` reads BEDPE | `to_bedpe(path)`, `save(path)` |
| `Genes.make` reads GTF and GFF3, `Genes.make_ucsc` reads genePred tables | `to_gtf(path)`, `to_bed12(path)`, `save(path)` |
| `Loci.from_frame` and `Pairs.from_frame` take pandas, polars and Arrow tables. `Loci` also reads bioframe, PyRanges, pybedtools and AnnData objects | `to_pandas()`, `to_polars()`, `to_arrow()` |
| a bigWig path set as a signal block | a column of an interval block, through `cell.measure` |
| a `.cool` or `.mcool` path set as a contacts block | a column of the edges of a relation or of a pairs block, through `cell.measure` |

Where two sets of chromosome names meet, names in another style (`chr1` against `1`) raise `ValueError` naming `Loci.rename_chroms`. See [Interoperability]({{ '/interoperability/' | relative_url }}).

---

## Documentation map
{: .sec-navy }

| Section | When to read it |
|---|---|
| [Installation]({{ '/installation/' | relative_url }}) | The requirements and the extras. |
| [Quickstart]({{ '/quickstart/' | relative_url }}) | One short path end to end on small files, with the outputs. |
| [Concepts]({{ '/concepts/' | relative_url }}) | The row rule, blocks, relations and chains, and the rules every call follows. |
| [User Guide → Cell]({{ '/guide/cell/' | relative_url }}) | Blocks, relations and the six verbs in depth. |
| [User Guide → Loci]({{ '/guide/loci/' | relative_url }}) | Interval tables and their algebra. |
| [User Guide → Genes]({{ '/guide/genes/' | relative_url }}) | Gene records, promoters and isoform selection. |
| [User Guide → Pairs]({{ '/guide/bedpe/' | relative_url }}) | Loops as pairs of rows. |
| [Interoperability]({{ '/interoperability/' | relative_url }}) | Every constructor and every `to_*` exit, with round trips. |
| [Backends]({{ '/backends/' | relative_url }}) | The library each family of operations runs on. |
| [API Reference]({{ '/api/' | relative_url }}) | Full signatures. |
| [Design]({{ '/design/' | relative_url }}) | How each module works inside. |
| [Benchmarks]({{ '/benchmarks/' | relative_url }}) | Timings against other tools. |
| [Release Notes]({{ '/release-notes/' | relative_url }}) | What changed in 3.0 for a user of 2.0, and the older releases. |
| [Credits]({{ '/credits/' | relative_url }}) | Upstream libraries and how to cite them. |

---

## Citing
{: .sec-navy }

If `genomeblocks` is useful in your work, please cite the GitHub repository.

```
Altintas, U. B. (2024). genomeblocks: a relational model for regulatory genomic data.
https://github.com/birkiy/genomeblocks
```

`genomeblocks` stands on several upstream libraries. The [Credits]({{ '/credits/' | relative_url }}) page lists them with BibTeX.

---

## License

MIT. See [LICENSE](https://github.com/birkiy/genomeblocks/blob/main/LICENSE).

<script>
function gbCopyInstall(btn) {
  var text = btn.querySelector('.chip-text').textContent;
  if (navigator.clipboard) { navigator.clipboard.writeText(text); }
  var icon = btn.querySelector('.copy-icon');
  var original = icon.textContent;
  icon.textContent = '✓';
  btn.classList.add('copied');
  setTimeout(function() {
    icon.textContent = original;
    btn.classList.remove('copied');
  }, 1400);
}
</script>

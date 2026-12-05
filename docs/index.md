---
title: Home
layout: default
nav_order: 1
description: "A relational model for regulatory genomic data. Datasets are blocks of rows, and a question is an expression of three operators over them."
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

Genomeblocks makes that shape the interface. It first abstracts the data into one row-based model. Each distinct interval is a row in a table along the linear genome, and its row number is its key. A 1D dataset is a set of rows or a matrix on those rows. A 3D dataset is a set of row pairs. Anything without a position is a record that points to a row. Every object in the library follows this rule, so a join is array indexing, and a new analysis is a few array operations instead of a pipeline of files. It then abstracts the analysis. Datasets become blocks. Blocks meet by overlap, by a shared key, or through loops, and any other relation is declared once. Any question is then an expression over blocks, written with three operators that keep the rows that meet another block, drop them, or join the two, with filters and aggregates beside them. The operators see only rows and relations, so the same expression works whatever assay sits behind a block.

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
cell.add("cre", cre)
cell.add("genes", genes)                                   # gene records, and one promoter each
cell.add("snps", sites, key="id")
cell.add("loops", loops)
cell.add("h3k27ac", "h3k27ac.bw")
cell.add("hic", "hic.cool")
cell.measure("cre", "h3k27ac", stat="mean")
cell.measure(("cre", "cre", "loops"), "hic", resolution=5000)

# blocks meet by overlap, by key, or through the pairs block named between them
cell.snps & (cell.cre & cell.genes["KLK3"] @ cell.loops)
cell.snps.having(cell.cre.having(cell.genes["KLK3"].join(cell.loops)))
# Chain(LNCaP: snps [& (cre [& ((genes [gene_name='KLK3'] @ promoters)) @ loops])])
# 2 rows of snps
#  row chrom  start   end strand  id            P
#    0 chr19  11300 11301      . rs1 3.000000e-12
#    1 chr19  31200 31201      . rs2 4.000000e-09

# a join is the pairs of rows that meet, and count and sum reduce it per row
(cell.genes @ cell.loops @ cell.cre).sum("loops.score").top(2)
# Chain(LNCaP: genes + loops_score (genes @ promoters @ loops @ cre) [top 2])
# 2 rows of genes
#  row chrom  start   end strand  tss_start gene_id gene_name      gene_type  loops_score
#    0 chr19  52000 58000      +      52000      G1      KLK3 protein_coding         13.0
#    1 chr19  72000 77000      +      72000      G2      KLK2 protein_coding          3.0

# contacts are a column of the joined pairs, so a join can filter on them
(cell.cre.where(name="p_klk3") @ cell.loops @ cell.cre).where("loops.hic >= 10").collect(cre="name", cre_2="name")
#    cre cre.name  loops.score  loops.n  loops.d  loops.hic  cre_2 cre_2.name
# 0    2   p_klk3          8.0        1  40750.0       30.0      0         e1
# 1    2   p_klk3          5.0        1  20750.0       20.0      1         e2
```

<div class="gb-stage-rail">
  <div class="gb-stage green">
    <span class="gb-stage-num">1</span>
    <span><strong>Rows.</strong> Each dataset becomes a table whose row number is the key.</span>
  </div>
  <div class="gb-stage purple">
    <span class="gb-stage-num">2</span>
    <span><strong>Blocks.</strong> Tables get names in a <code>Cell</code>, and the cell reads how their rows meet.</span>
  </div>
  <div class="gb-stage navy">
    <span class="gb-stage-num">3</span>
    <span><strong>Questions.</strong> A question is an expression of three operators, <code>&amp;</code>, <code>-</code> and <code>@</code>.</span>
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

| Kind | What it is | Add it from |
|---|---|---|
| intervals | rows on the genome | a `Loci` |
| points | one-base rows | a `Loci` whose rows are one base long |
| records | rows with columns and no position | a DataFrame or a dict of columns |
| pairs | pairs of rows | a `Pairs` |
| signal | a value along the genome | a bigWig path, read into a column by `cell.measure` |
| contacts | a value for each pair of positions | a `.cool` or `.mcool` path, read into a column of pairs of rows by `cell.measure` |

A `Genes` gives two blocks, the gene records and one promoter window per gene. A path is read by its extension.

### How blocks meet
{: .no_toc }

Two blocks meet row by row, and the cell reads how from the blocks.

| Blocks | Meet by | Spelling |
|---|---|---|
| two blocks with positions | overlap, rows that share a base | `cell.cre & cell.snps` |
| two blocks with positions and a pairs block | a pair with one end on each row | `cell.cre @ cell.loops @ cell.promoters` |
| a table with a key, and a table that holds that column | equal values in the column | `cell.genes & cell.expression` |
| gene records and a block with positions | the promoter of each gene | `cell.genes & cell.cpgs` |
| anything else | what `cell.relate` declares | `cell.relate("gwas", "snps", by=("rsid", "id"))`, `rows="peak"`, `by="loops", r=2500` |

The pairs of rows that a pairs block joins carry the sum of each numeric pair column, the number of pairs `n` and the distance `d` between the two rows. `cell.measure` adds the contacts of a matrix as one more column, and `where("loops.hic >= 10")` on a join filters on them.

### Questions
{: .no_toc }

A question is an expression over blocks, written with three operators and a few methods.

| Step | Spelling | What it does |
|---|---|---|
| start | `cell.cre` or `cell["cre"]` | stands for every row of a block |
| filter | `where("h3k27ac > 10")`, `cell.genes["KLK3"]` | keeps the rows a condition holds for |
| keep rows | `a & b` or `a.having(b)` | the rows of `a` that meet a row of `b` |
| drop rows | `a - b` or `a.lacking(b)` | the rows of `a` that meet no row of `b` |
| join | `a @ b`, `a @ cell.loops @ b` or `a.join(...)` | the pairs of rows that meet |
| aggregate | `count()`, `sum("loops.score")`, `top(n)` | one value per row of the block a join starts from |
| combine | `a | b`, `a ^ b` | the rows of either, or of either that the other does not match |

The answer of `&`, `-`, `|` and `^` is always rows of the block on the left. Each step computes its rows as it is written, so a wrong name raises on its own line. A question prints its rows and converts with `to_pandas`, `to_polars` and `to_arrow`. A join is the table of its pairs, `rows` gives the row numbers, and `collect` gives the routes. The [Cell guide]({{ '/guide/cell/' | relative_url }}) walks through every operator.

### Files and frames
{: .no_toc }

| In | Out |
|---|---|
| `Loci.make` reads BED, narrowPeak, broadPeak, bedGraph and VCF, gzip too | `to_bed(path)`, `save(path)` as parquet |
| `Pairs.make` reads BEDPE | `to_bedpe(path)`, `save(path)` |
| `Genes.make` reads GTF and GFF3, `Genes.make_ucsc` reads genePred tables | `to_gtf(path)`, `to_bed12(path)`, `save(path)` |
| `Loci.from_frame` and `Pairs.from_frame` take pandas, polars and Arrow tables. `Loci` also reads bioframe, PyRanges, pybedtools and AnnData objects | `to_pandas()`, `to_polars()`, `to_arrow()` |
| a bigWig path added as a signal block | a column of an interval block, through `cell.measure` |
| a `.cool` or `.mcool` path added as a contacts block | a column of the pairs of rows that a pairs block joins, or of the pairs block, through `cell.measure` |

Where two sets of chromosome names meet, names in another style (`chr1` against `1`) raise `ValueError` naming `Loci.rename_chroms`. See [Interoperability]({{ '/interoperability/' | relative_url }}).

---

## Documentation map
{: .sec-navy }

| Section | When to read it |
|---|---|
| [Installation]({{ '/installation/' | relative_url }}) | The requirements and the extras. |
| [Quickstart]({{ '/quickstart/' | relative_url }}) | One short path end to end on small files, with the outputs. |
| [Concepts]({{ '/concepts/' | relative_url }}) | The row rule, blocks and the three operators, and the rules every call follows. |
| [User Guide → Cell]({{ '/guide/cell/' | relative_url }}) | Blocks, the three operators, how blocks meet, aggregates and routes, in depth. |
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

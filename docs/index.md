---
title: Home
layout: default
nav_order: 1
description: "A relational model for regulatory genomic data. Any dataset that sits on the genome is a block, and three operators ask questions across blocks."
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

genomeblocks puts the datasets of regulatory genomics into one algebra. A genomic block is any dataset that sits on the genome, together with whatever else it holds. A Loci is a set of positions, a Pairs maps two sets of positions onto each other, and a Genes is a gene model. A table without positions is a block too, and it reaches the genome through a key. Blocks that are put in one Genome work together. Three operators keep the rows that meet another block, drop them, or join the two, and every column a block carries can filter the answer or be summed over it.

[Quickstart →]({{ '/quickstart/' | relative_url }}){: .btn .btn-primary .fs-5 .mb-4 .mb-md-0 .mr-2 }
[View on GitHub](https://github.com/birkiy/genomeblocks){: .btn .fs-5 .mb-4 .mb-md-0 }

---

## Example
{: .sec-green }

Which GWAS variants sit in a regulatory element that loops to the promoter of KLK3? The example runs on the small files that the [Quickstart]({{ '/quickstart/' | relative_url }}) writes.

```python
import genomeblocks as gb

# each dataset becomes a block
cre   = gb.Loci.make("atac.narrowPeak", keep=["name"])     # positions, with a name each
genes = gb.Genes.make("genes.gtf")                         # a gene model
sites = gb.Loci.make("gwas.vcf", keep=["id", "P"])         # positions again, one base each
loops = gb.Pairs.make("loops.bedpe")                       # two positions per loop

# blocks go into one genome
genome = gb.Genome("LNCaP", assembly="hg38")
genome.add("cre", cre)
genome.add("genes", genes)                                   # gene records, and one promoter each
genome.add("snps", sites, key="id")
genome.add("loops", loops)
genome.add("h3k27ac", "h3k27ac.bw")
genome.add("hic", "hic.cool")
genome.measure(genome.cre, genome.h3k27ac, stat="mean", name="ac")       # kept, and a name: genome.ac
genome.measure(genome.cre @ genome.loops @ genome.cre, genome.hic(resolution=5000), name="contact")

# blocks meet by overlap, by key, or through the pairs block named between them
genome.snps & (genome.cre & genome.genes["KLK3"] @ genome.loops)
genome.snps.having(genome.cre.having(genome.genes["KLK3"].join(genome.loops)))
# Chain(LNCaP: snps [& (cre [& ((genes [gene_name='KLK3'] @ promoters)) @ loops])])
# 2 rows of snps
#  row chrom  start   end strand  id            P
#    0 chr19  11300 11301      . rs1 3.000000e-12
#    1 chr19  31200 31201      . rs2 4.000000e-09

# a join is the pairs of rows that meet, and count and sum reduce it per row
(genome.genes @ genome.loops @ genome.cre).sum("loops.score").top(2)
# Chain(LNCaP: genes + loops_score (genes @ promoters @ loops @ cre) [top 2])
# 2 rows of genes
#  row chrom  start   end strand  tss_start gene_id gene_name      gene_type  loops_score
#    0 chr19  52000 58000      +      52000      G1      KLK3 protein_coding         13.0
#    1 chr19  72000 77000      +      72000      G2      KLK2 protein_coding          3.0

# contacts are a column of the joined pairs, so a join can filter on them
(genome.cre.where(name="p_klk3") @ genome.loops @ genome.cre).where("loops.contact >= 10").collect(cre="name", cre_2="name")
#    cre cre.name  loops.score  loops.n  loops.d  loops.contact  cre_2 cre_2.name
# 0    2   p_klk3          8.0        1  40750.0       30.0      0         e1
# 1    2   p_klk3          5.0        1  20750.0       20.0      1         e2
```

<div class="gb-stage-rail">
  <div class="gb-stage green">
    <span class="gb-stage-num">1</span>
    <span><strong>Blocks.</strong> Each dataset becomes a block. It sits on the genome and keeps whatever else it holds.</span>
  </div>
  <div class="gb-stage purple">
    <span class="gb-stage-num">2</span>
    <span><strong>Genome.</strong> Blocks get names in a <code>Genome</code>, and the genome reads how they meet.</span>
  </div>
  <div class="gb-stage navy">
    <span class="gb-stage-num">3</span>
    <span><strong>Algebra.</strong> A question is an expression of three operators, <code>&amp;</code>, <code>-</code> and <code>@</code>.</span>
  </div>
</div>

---

## The model
{: .sec-navy }

### Genomic blocks
{: .no_toc }

A genomic block is any dataset that sits on the genome, together with whatever else it holds. Three objects cover the ways a dataset can sit there.

| Object | Sits on the genome as | Carries | Guide |
|---|---|---|---|
| `Loci` | positions, one base or many | any column, such as a name, a score or a p-value | [Loci]({{ '/guide/loci/' | relative_url }}) |
| `Pairs` | two positions | any column, such as a loop score or an effect size. It maps two sets of loci onto each other, so loops are one case and a link from a variant to a gene is another | [Pairs]({{ '/guide/bedpe/' | relative_url }}) |
| `Genes` | start sites, gene bodies and exons | gene and transcript records | [Genes]({{ '/guide/genes/' | relative_url }}) |

Two more objects support them. An `Assembly` holds the chromosome names and sizes that positions are written in, and a `Locus` is one position, written `chr1:1,000-2,000`.

### Anything can be a block
{: .no_toc }

A `Genome` holds named blocks. What makes something a block is how it reaches the genome.

| A block that | Is added from | `genome.blocks` says |
|---|---|---|
| sits on positions | a `Loci`, or the path of a BED, narrowPeak, bedGraph or VCF file | `loci` |
| sits on two positions | a `Pairs`, or the path of a BEDPE file | `pairs` |
| has no position of its own | a DataFrame, a dict of columns, or the path of a TSV or CSV file. It reaches the genome through a key | `table` |
| is a gene model | a `Genes`, or the path of a GTF file. It gives the gene table and one promoter per gene | `table` and `loci` |
| is of your own making | a `gb.Block(records, at=positions)`, or an object of your own class that has a `__genomeblock__` method. The records stand at their positions, as gene records stand at their promoter | `table` and `loci` |
| has a value everywhere | a bigWig path, a `.cool` / `.mcool` path or a `.pairs` / `.allValidPairs` path. It is a handle, and `genome.measure` reads it onto the rows of other blocks | `handle` |

A block keeps every column it came with. A table of your own with `chrom`, `start` and `end` columns becomes a block of positions through `Loci.from_frame`, and the same holds for `Pairs.from_frame`. Records that share positions, or that point into another block, become a block through `gb.Block`. [A block of your own]({{ '/guide/genome/' | relative_url }}#a-block-of-your-own) shows how.

### How blocks meet
{: .no_toc }

Two blocks meet row by row, and the genome reads how from the blocks.

| Blocks | Meet by | Spelling |
|---|---|---|
| two blocks with positions | overlap, rows that share a base | `genome.cre & genome.snps` |
| two blocks with positions and a pairs block | a pair with one end on each row | `genome.cre @ genome.loops @ genome.promoters` |
| a table with a key, and a table that holds that column | equal values in the column | `genome.genes & genome.expression` |
| gene records and a block with positions | the promoter of each gene | `genome.genes & genome.cpgs` |
| anything else | what `genome.relate` declares | `genome.relate("gwas", "snps", by=("rsid", "id"))`, `rows="peak"`, `by="loops", r=2500` |

The pairs of rows that a pairs block joins carry the sum of each numeric pair column, the number of pairs `n` and the distance `d` between the two rows. `genome.measure(..., name=)` keeps the contacts of a matrix as one more column, and `where("loops.contact >= 10")` on a join filters on them.

### Questions
{: .no_toc }

A question is an expression over blocks, written with three operators and a few methods.

| Step | Spelling | What it does |
|---|---|---|
| start | `genome.cre` or `genome["cre"]` | stands for every row of a block |
| filter | `where("ac > 10")`, `genome.genes["KLK3"]` | keeps the rows a condition holds for |
| keep rows | `a & b` or `a.having(b)` | the rows of `a` that meet a row of `b` |
| drop rows | `a - b` or `a.lacking(b)` | the rows of `a` that meet no row of `b` |
| join | `a @ b`, `a @ genome.loops @ b` or `a.join(...)` | the pairs of rows that meet |
| aggregate | `count()`, `sum("loops.score")`, `top(n)` | one value per row of the block a join starts from |
| combine | `a | b`, `a ^ b` | the rows of either, or of either that the other does not match |

The answer of `&`, `-`, `|` and `^` is always rows of the block on the left. Each step computes its rows as it is written, so a wrong name raises on its own line. A question prints its rows and converts with `to_pandas`, `to_polars` and `to_arrow`. A join is the table of its pairs, `rows` gives the row numbers, and `collect` gives the routes. The [Genome guide]({{ '/guide/genome/' | relative_url }}) walks through every operator.

### Files and frames
{: .no_toc }

| In | Out |
|---|---|
| `Loci.make` reads BED, narrowPeak, broadPeak, bedGraph and VCF, gzip too | `to_bed(path)`, `save(path)` as parquet |
| `Pairs.make` reads BEDPE | `to_bedpe(path)`, `save(path)` |
| `Genes.make` reads GTF and GFF3, `Genes.make_ucsc` reads genePred tables | `to_gtf(path)`, `to_bed12(path)`, `save(path)` |
| `Loci.from_frame` and `Pairs.from_frame` take pandas, polars and Arrow tables. `Loci` also reads bioframe, PyRanges, pybedtools and AnnData objects | `to_pandas()`, `to_polars()`, `to_arrow()` |
| a bigWig path added as a handle | a column of a loci block, through `genome.measure` |
| a `.cool` or `.mcool` path added as a handle | a column of the pairs of rows that a pairs block joins, or of the pairs block, through `genome.measure` |
| a `.pairs` or `.allValidPairs` path added as a handle | the same columns, counted from the read pairs at base-pair resolution |

Where two sets of chromosome names meet, names in another style (`chr1` against `1`) raise `ValueError` naming `Loci.rename_chroms`. See [Interoperability]({{ '/interoperability/' | relative_url }}).

---

## Documentation map
{: .sec-navy }

| Section | When to read it |
|---|---|
| [Installation]({{ '/installation/' | relative_url }}) | The requirements and the extras. |
| [Quickstart]({{ '/quickstart/' | relative_url }}) | One short path end to end on small files, with the outputs. |
| [Concepts]({{ '/concepts/' | relative_url }}) | The model, the rules every call follows, and how each table works inside. |
| [User Guide → Genome]({{ '/guide/genome/' | relative_url }}) | Blocks, the three operators, how blocks meet, aggregates and routes, in depth. |
| [User Guide → Loci]({{ '/guide/loci/' | relative_url }}) | Positions on the genome and their algebra. |
| [User Guide → Genes]({{ '/guide/genes/' | relative_url }}) | Gene records, promoters and isoform selection. |
| [User Guide → Pairs]({{ '/guide/bedpe/' | relative_url }}) | Links between two sets of loci, such as loops. |
| [API Reference]({{ '/api/' | relative_url }}) | Full signatures. |
| [Benchmarks]({{ '/benchmarks/' | relative_url }}) | Timings against other tools. |
| [Advanced → Interoperability]({{ '/interoperability/' | relative_url }}) | Every constructor and every `to_*` exit, with round trips. |
| [Advanced → Backends]({{ '/backends/' | relative_url }}) | The library each family of operations runs on. |
| [Advanced → Release Notes]({{ '/release-notes/' | relative_url }}) | What changed in 3.0 for a user of 2.0, and the older releases. |
| [Advanced → Credits]({{ '/credits/' | relative_url }}) | Upstream libraries and how to cite them. |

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

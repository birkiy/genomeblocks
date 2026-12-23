---
title: Home
layout: default
nav_order: 1
description: "A relational model for regulatory genomic data. Each dataset is one object, and operators ask questions across them."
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

genomeblocks puts the datasets of regulatory genomics into one algebra. Each dataset is one object that carries its assembly and every column it came with. A Loci is a set of positions, a Pairs maps two sets of positions onto each other, and a Genes is a gene model. Operators keep the rows of one object that meet another, drop them, or join the two, directly or through pairs. Signal tracks and contact maps are measured onto rows, and a join reduces to one value per row, so every column can filter an answer or be summed over it.

[Quickstart →]({{ '/quickstart/' | relative_url }}){: .btn .btn-primary .fs-5 .mb-4 .mb-md-0 .mr-2 }
[View on GitHub](https://github.com/birkiy/genomeblocks){: .btn .fs-5 .mb-4 .mb-md-0 }

---

## Example
{: .sec-green }

Which GWAS variants sit in a regulatory element that loops to the promoter of KLK3? The example runs on the small files that the [Quickstart]({{ '/quickstart/' | relative_url }}) writes.

```python
import genomeblocks as gb

# each dataset is one object
cre   = gb.Loci.read("atac.narrowPeak", keep=["name"])     # positions, with a name each
genes = gb.Genes.read("genes.gtf")                         # a gene model
snps  = gb.Loci.read("gwas.vcf", keep=["id", "P"])         # positions again, one base each
loops = gb.Pairs.read("loops.bedpe")                       # two positions per loop

# & keeps the rows that meet, and @ reads through the loops to their other ends;
# a gene meets other objects at its promoter
(snps & (cre & genes["KLK3"] @ loops)).to_pandas()
#    chrom  start    end strand   id             P
# 0  chr19  11300  11301      .  rs1  3.000000e-12
# 1  chr19  31200  31201      .  rs2  4.000000e-09

# a join is the pairs of rows that meet, and count and sum reduce it per row
per_gene = genes @ loops @ cre
per_gene.sum("score")                                      # one value per gene: KLK3, KLK2, KLK4
# array([13.,  3.,  0.])

# signal and contacts are measured onto rows, and an assignment keeps the values
cre["ac"] = cre.measure(gb.Signal.read("h3k27ac.bw"), stat="mean")
pairs = cre.where(name="p_klk3") @ loops @ cre
pairs["contact"] = pairs.measure(gb.Contacts.read("hic.cool", resolution=5000))
pairs.where("contact >= 10").collect()[["loci.name", "loci_2.name", "loci_2.ac", "score", "contact"]]
#   loci.name loci_2.name  loci_2.ac  score  contact
# 0    p_klk3          e1       14.0    8.0     30.0
# 1    p_klk3          e2       22.0    5.0     20.0
```

<div class="gb-stage-rail">
  <div class="gb-stage green">
    <span class="gb-stage-num">1</span>
    <span><strong>Objects.</strong> Each dataset is one object. It carries its assembly and keeps whatever else it holds.</span>
  </div>
  <div class="gb-stage purple">
    <span class="gb-stage-num">2</span>
    <span><strong>Algebra.</strong> Operators combine objects: <code>&amp;</code> and <code>-</code> keep or drop rows, and <code>@</code> joins.</span>
  </div>
  <div class="gb-stage navy">
    <span class="gb-stage-num">3</span>
    <span><strong>Numbers.</strong> Signal and contacts are measured onto rows, and a join reduces to one value per row.</span>
  </div>
</div>

---

## The model
{: .sec-navy }

### Objects
{: .no_toc }

Each dataset is one object. It carries the assembly its positions are written in and every column it came with. Three objects cover the ways a dataset can sit on the genome.

| Object | Sits on the genome as | Carries | Guide |
|---|---|---|---|
| `Loci` | positions, one base or many, each interval once | any column, such as a name, a score or a p-value | [Loci]({{ '/guide/loci/' | relative_url }}) |
| `Pairs` | two positions | any column, such as a loop score or an effect size. It maps two sets of loci onto each other, so loops are one case and a link from a variant to a gene is another | [Pairs]({{ '/guide/bedpe/' | relative_url }}) |
| `Genes` | start sites, gene bodies and exons. It meets other objects at the promoter of each gene | gene and transcript records | [Genes]({{ '/guide/genes/' | relative_url }}) |

Two more objects support them. An `Assembly` holds the chromosome names and sizes that positions are written in, and a `Locus` is one position, written `chr1:1,000-2,000`.

### Records, tables and handles
{: .no_toc }

Not every dataset is one row per position.

| A dataset that | Is | Comes from |
|---|---|---|
| holds several records at one position, such as copy-number segments per patient | records: a table with the same verbs as a `Loci`, standing at its positions. A sample is one more column | `gb.Block(table, at=("chrom", "start", "end"))`, or a subclass of `gb.Block` for a kind of records of your own |
| holds the alleles of many samples | records, one per allele a sample carries | `gb.Variants.read("calls.vcf.gz")` |
| holds motif hits | records at the sites of the hits | `cre.scan(motifs, fasta="hg38.fa")` |
| has no position of its own, such as an expression table | a `Table`. Its columns reach an object with positions through a key | `gb.Table.read("expression.tsv")`, then `genes.attach(table, on="gene_name")` |
| has a value everywhere | a handle on a bigWig, a `.cool` / `.mcool` matrix, or a `.pairs` / `.allValidPairs` file. The file is read when it is measured | `gb.Signal.read(path)`, `gb.Contacts.read(path, resolution=)` |

A table of your own with `chrom`, `start` and `end` columns becomes positions through `Loci.from_frame`, and the same holds for `Pairs.from_frame`. A set of datasets is a plain dict, such as `{"lncap": gb.Loci.read(...), "pc3": gb.Loci.read(...)}`. [Combining tables]({{ '/guide/combine/' | relative_url }}) shows records of your own.

### How objects meet
{: .no_toc }

Two objects meet row by row, and the objects say how.

| Objects | Meet by | Spelling |
|---|---|---|
| two objects with positions | overlap, rows that share a base | `cre & snps` |
| two objects with positions and a `Pairs` | a pair with one end on each row | `cre @ loops @ genes` |
| a `Genes` and an object with positions | the promoter of each gene | `genes & cpgs`, `cre & genes["KLK3"]` |
| records and an object with positions | the positions the records stand at | `cre & calls` |
| an object and a table without positions | equal values in a key column, once, as new columns | `genes.attach(expression, on="gene_name")` |

Two objects on differently labelled assemblies do not combine, and the operator raises. The pairs of rows that a `Pairs` joins carry the sum of each numeric pair column, the number of pairs `n` and the distance `d` between the two rows.

### Questions
{: .no_toc }

A question is an expression over objects, written with operators and a few methods.

| Step | Spelling | What it does |
|---|---|---|
| columns | `t["x"]`, `t["x"] = values`, `genes.cols["tpm"]`, `t.indicator("sample", levels=)` | read or set a column; a sparse matrix of rows by the values of a column |
| filter | `where("ac > 10")`, `where(name="e1")`, `top(n, "ac")` | keeps the rows a condition holds for |
| keep rows | `a & b` | the rows of `a` that meet a row of `b` |
| drop rows | `a - b` | the rows of `a` that meet no row of `b` |
| combine | `a \| b`, `a ^ b`, `a + b` | the union, each site once; the rows of either that meet none of the other; every row of both |
| join | `a @ b`, `a @ loops @ b` | the pairs of rows that meet |
| reduce | `count()`, `sum("score")`, `max`, `min`, `mean` | a numpy array, one value per row of the object a join starts from |
| measure | `cre.measure(signal)`, `cre.profile(signal, bins=)`, `pairs.measure(contacts)` | a numpy array. Nothing is stored until it is assigned as a column |

The answer of `&` and `-` is always rows of the object on the left, with its columns. `|` and `^` combine the rows of two objects, and `+` puts two objects of one kind together. Each step computes its rows as it is written, so a wrong name raises on its own line. A join is the table of its pairs: `where` filters them, the reductions give one value per row, `collect` returns them as a DataFrame and `array` as a scipy sparse array. [Combining tables]({{ '/guide/combine/' | relative_url }}) walks through every operator.

### Files and frames
{: .no_toc }

| In | Out |
|---|---|
| `Loci.read` reads BED, narrowPeak, broadPeak, bedGraph and VCF, gzip too | `to_bed(path)`, `save(path)` as parquet |
| `Pairs.read` reads BEDPE | `to_bedpe(path)`, `save(path)` |
| `Genes.read` reads GTF and GFF3, `Genes.read_ucsc` reads genePred tables | `to_gtf(path)`, `to_bed12(path)`, `save(path)` |
| `Loci.from_frame` and `Pairs.from_frame` take pandas, polars and Arrow tables. `Loci` also reads bioframe, PyRanges, pybedtools and AnnData objects | `to_pandas()`, `to_polars()`, `to_arrow()` |
| `gb.Signal.read` on a bigWig | one value per row through `measure`, or rows × bins through `profile` |
| `gb.Contacts.read` on a `.cool` or `.mcool` file | the contacts between the two anchors of each loop, or between the two rows of each pair of a join, through `measure` |
| `gb.Contacts.read` on a `.pairs` or `.allValidPairs` file | the same values, counted from the read pairs at base-pair resolution |

Where two sets of chromosome names meet, names in another style (`chr1` against `1`) raise `ValueError` naming `Loci.rename_chroms`. See [Interoperability]({{ '/interoperability/' | relative_url }}).

Four optional modules build on the same objects. `genomeblocks.motifs` reads MEME and JASPAR libraries and scans them with MOODS, `genomeblocks.enrich` ranks thousands of public interval sets by their overlap with a query, `genomeblocks.features` puts any annotation of a set of regions in one matrix and compares two groups of them, and `genomeblocks.norm` computes TMM factors and counts per million across samples.

---

## Documentation map
{: .sec-navy }

| Section | When to read it |
|---|---|
| [Installation]({{ '/installation/' | relative_url }}) | The requirements and the extras. |
| [Quickstart]({{ '/quickstart/' | relative_url }}) | One short path end to end on small files, with the outputs. |
| [Concepts]({{ '/concepts/' | relative_url }}) | The model, the rules every call follows, and how each table works inside. |
| [User Guide → Combining tables]({{ '/guide/combine/' | relative_url }}) | The operators, joins, reductions, measuring and records, in depth. |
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

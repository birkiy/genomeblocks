genomeblocks: a relational model for regulatory genomic data
============================================================

Almost every regulatory genomics dataset is a projection onto the genome. Peaks, signals, motifs, and variants land on the linear sequence in 1D. Loops and contact maps land on pairs of positions in 3D. Gene records and expression have no position of their own and reach the genome through a start site. A real question crosses several of these projections, and underneath the formats it always has the same shape. It selects some elements, follows how they relate to elements of another dataset, and counts what it finds. Yet each dataset arrives in its own format with its own tool, package, and table. As a result, this shared genomic shape is buried in hand-written joins on names and coordinate strings, rewritten for every analysis.

Genomeblocks makes that shape the interface. It first abstracts the data into one row-based model. Each distinct interval is a row in a table along the linear genome, and its row number is its key. A 1D dataset is a set of rows or a matrix on those rows. A 3D dataset is a set of row pairs. Anything without a position is a record that points to a row. Every object in the library follows this rule, so a join is array indexing, and a new analysis is a few array operations instead of a pipeline of files. It then abstracts the analysis. Datasets become blocks, and the user relates them once, by overlap, through loops, or by a row pointer. Any question is then a path across related blocks, written as a chain of six verbs that start at a block, filter, hop, test for a link, aggregate, and combine sets. The verbs see only rows and relations, so the same chain works whatever assay sits behind a block.

📖 **Documentation** is at [birkiy.github.io/genomeblocks](https://birkiy.github.io/genomeblocks/). Start with the [quickstart](https://birkiy.github.io/genomeblocks/quickstart/).

Example
-------

Which GWAS variants sit in a regulatory element that loops to the promoter of KLK3? The example runs on the small files that the [quickstart](https://birkiy.github.io/genomeblocks/quickstart/) writes.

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

# blocks are related once
cell.relate("snps", "cre", by="overlap")
cell.relate("cre", "promoters", by="loops")
cell.relate("cre", "cre", by="loops")
cell.relate("genes", "promoters", rows="tss")
cell.measure("cre", "h3k27ac", stat="mean")

# a question is a path across related blocks, in three spellings
cell.path("snps", "cre", ("promoters", "loops"), "genes").where(gene_name="KLK3")
cell.snps >> "cre" >> ("promoters", "loops") >> cell.genes["KLK3"]
cell.genes["KLK3"].to("promoters").to("cre", via="loops").to("snps").collect()
#    row  chrom  start    end strand   id             P
# 0    0  chr19  11300  11301      .  rs1  3.000000e-12
# 1    1  chr19  31200  31201      .  rs2  4.000000e-09

# the same blocks answer the next question
cell.genes.to("promoters").to("cre").sum("loops.score").top(2).collect()
#    row gene_id gene_name       gene_type  strand  span  tss  loops_score
# 0    0      G1      KLK3  protein_coding       1     0    0         13.0
# 1    1      G2      KLK2  protein_coding       1     1    1          3.0
```

A chain is a plan. Nothing is computed until `collect`, `rows` or `paths` runs it.

The model
---------

A `Cell` holds named blocks of five kinds.

| Kind | What it is | Set it from |
|---|---|---|
| intervals | rows on the genome | a `Loci` |
| points | one-base rows | a `Loci` whose rows are one base long |
| records | rows with columns and no position | a dict of columns, a DataFrame or a `Genes` table |
| pairs | pairs of rows | a `Pairs` |
| signal | a value along the genome | a bigWig path, read into a column by `cell.measure` |

`cell.relate` declares a relation between the rows of two blocks.

| Relation | Spelling | Meaning |
|---|---|---|
| overlap | `by="overlap"` | rows that share a base |
| pairs | `by="loops"` | rows joined by a pair of that pairs block, one end on each |
| shared column | `on="rsid"` | rows with the same value in a column both blocks hold |
| row pointer | `rows="tss"` | a column of one block holds row numbers of the other |

A question is a chain of six verbs.

| Verb | Spelling | What it does |
|---|---|---|
| start | `cell["cre"]` or `cell.cre` | stands on a block |
| filter | `where("h3k27ac > 10")` | keeps the rows a condition holds for |
| hop | `to("promoters")` or `>>` | moves to the related rows of another block |
| test for a link | `having(...)`, `lacking(...)` | keeps rows with or without a link, without moving |
| aggregate | `count()`, `sum("loops.score")` | counts or sums what each starting row reaches |
| combine sets | `minus`, `both`, `either` | set algebra on the rows of two chains |

Files are read by `Loci.make` (BED, narrowPeak, broadPeak, bedGraph, VCF), `Pairs.make` (BEDPE) and `Genes.make` (GTF, GFF3). Frames come in through `Loci.from_frame` and `Pairs.from_frame`, which take pandas, polars and Arrow tables. `Loci` also reads bioframe, PyRanges, pybedtools and AnnData objects. Every table goes back out with `to_pandas`, `to_polars` and `to_arrow`.

Install
-------

```bash
pip install genomeblocks
```

That installs every requirement, which is numpy, pandas, pyarrow, narwhals, scipy, polars and pybigtools. Python 3.10 or newer is needed.

```bash
pip install "genomeblocks[all]"
```

The `all` extra adds anndata and pyliftover for `Loci.from_anndata` and `Loci.liftover`.

Coming from 2.x
---------------

Version 3 ships the data model and nothing else. The contact graph, the track atlas, signal heatmaps, motif scanning, super-enhancer calling and the viewers of 2.x are not part of it. They remain in 2.0.1, which installs with `pip install "genomeblocks<3"`. The [release notes](https://birkiy.github.io/genomeblocks/release-notes/) list what changed for the objects that stay.

License
-------

MIT. See [LICENSE](LICENSE).

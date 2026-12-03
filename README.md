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

# the same blocks answer the next question
cell.genes.to("promoters").to("cre").sum("loops.score").top(2)
# Chain(LNCaP: genes + loops_score (genes -tss-> promoters -loops-> cre) [top 2])
# 2 rows of genes
#  row gene_id gene_name      gene_type  strand  span  tss  loops_score
#    0      G1      KLK3 protein_coding       1     0    0         13.0
#    1      G2      KLK2 protein_coding       1     1    1          3.0

# contacts are a column of the edges, so a hop can filter on them
cell.cre.where(name="p_klk3").to("cre", where="hic >= 10")
# Chain(LNCaP: cre [name='p_klk3'] -loops[hic >= 10]-> cre)
# 2 rows of cre
#  row chrom  start   end strand name  h3k27ac
#    0 chr19  11000 11600      .   e1     14.0
#    1 chr19  31000 31600      .   e2     22.0
```

A chain is the table of the rows it reaches. Each verb computes its rows as it is written, so a wrong name raises on its own line, and a chain keeps its rows when the cell changes later. It prints, has a `len`, and goes out with `to_pandas`, `to_polars` and the dataframe protocols. `collect` returns the routes instead, one row for each, or each combination of the blocks it names.

The model
---------

A `Cell` holds named blocks of six kinds.

| Kind | What it is | Set it from |
|---|---|---|
| intervals | rows on the genome | a `Loci` |
| points | one-base rows | a `Loci` whose rows are one base long |
| records | rows with columns and no position | a dict of columns, a DataFrame or a `Genes` table |
| pairs | pairs of rows | a `Pairs` |
| signal | a value along the genome | a bigWig path, read into a column by `cell.measure` |
| contacts | a value for each pair of positions | a `.cool` or `.mcool` path, read into a column of pairs of rows by `cell.measure` |

`cell.relate` declares a relation between the rows of two blocks.

| Relation | Spelling | Meaning |
|---|---|---|
| overlap | `by="overlap"` | rows that share a base |
| pairs | `by="loops"` | rows joined by a pair of that pairs block, one end on each |
| shared column | `on="rsid"` | rows with the same value in a column both blocks hold |
| row pointer | `rows="tss"` | a column of one block holds row numbers of the other |

The edges of a relation through a pairs block carry the sum of each numeric pair column, the number of pairs `n` and the distance `d` between the two rows. `cell.measure` adds the contacts of a matrix as one more edge column, and `to`, `having` and `lacking` filter on them with `where=`.

A question is a chain of six verbs.

| Verb | Spelling | What it does |
|---|---|---|
| start | `cell["cre"]` or `cell.cre` | stands on a block |
| filter | `where("h3k27ac > 10")` | keeps the rows a condition holds for |
| hop | `to("promoters")` or `>>` | moves to the related rows of another block |
| test for a link | `having(...)`, `lacking(...)` | keeps rows with or without a link, without moving |
| aggregate | `count()`, `sum("loops.score")` | counts or sums what each starting row reaches |
| combine sets | `a & b`, `a - b`, `a \| b`, `a ^ b` | set algebra on the rows of two chains (`both`, `minus`, `either`) |

Files are read by `Loci.make` (BED, narrowPeak, broadPeak, bedGraph, VCF), `Pairs.make` (BEDPE) and `Genes.make` (GTF, GFF3). Frames come in through `Loci.from_frame` and `Pairs.from_frame`, which take pandas, polars and Arrow tables. `Loci` also reads bioframe, PyRanges, pybedtools and AnnData objects. Every table goes back out with `to_pandas`, `to_polars` and `to_arrow`.

Install
-------

```bash
pip install genomeblocks
```

That installs every requirement, which is numpy, pandas, pyarrow, narwhals, scipy, polars, pybigtools and h5py. Python 3.10 or newer is needed.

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

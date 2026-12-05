genomeblocks: a relational model for regulatory genomic data
============================================================

Almost every regulatory genomics dataset is a projection onto the genome. Peaks, signals, motifs, and variants land on the linear sequence in 1D. Loops and contact maps land on pairs of positions in 3D. Gene records and expression have no position of their own and reach the genome through a start site. A real question crosses several of these projections, and underneath the formats it always has the same shape. It selects some elements, follows how they relate to elements of another dataset, and counts what it finds. Yet each dataset arrives in its own format with its own tool, package, and table. As a result, this shared genomic shape is buried in hand-written joins on names and coordinate strings, rewritten for every analysis.

Genomeblocks makes that shape the interface. It first abstracts the data into one row-based model. Each distinct interval is a row in a table along the linear genome, and its row number is its key. A 1D dataset is a set of rows or a matrix on those rows. A 3D dataset is a set of row pairs. Anything without a position is a record that points to a row. Every object in the library follows this rule, so a join is array indexing, and a new analysis is a few array operations instead of a pipeline of files. It then abstracts the analysis. Datasets become blocks. Blocks meet by overlap, by a shared key, or through loops, and any other relation is declared once. Any question is then an expression over blocks, written with three operators that keep the rows that meet another block, drop them, or join the two, with filters and aggregates beside them. The operators see only rows and relations, so the same expression works whatever assay sits behind a block.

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

`a & b` keeps the rows of `a` that meet a row of `b`, `a - b` keeps the rows that meet none, and `a @ b` joins the two. The answer of `&` and `-` is always rows of the block on the left. Each step computes its rows as it is written, so a wrong name raises on its own line, and a question keeps its rows when the cell changes later. A question is a table. It prints, has a `len`, and goes out with `to_pandas`, `to_polars` and the dataframe protocols. A join is the table of its pairs, and `collect` returns the routes through every block it walks.

The model
---------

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

Two blocks meet row by row, and the cell reads how from the blocks.

| Blocks | Meet by | Spelling |
|---|---|---|
| two blocks with positions | overlap, rows that share a base | `cell.cre & cell.snps` |
| two blocks with positions and a pairs block | a pair with one end on each row | `cell.cre @ cell.loops @ cell.promoters` |
| a table with a key, and a table that holds that column | equal values in the column | `cell.genes & cell.expression` |
| gene records and a block with positions | the promoter of each gene | `cell.genes & cell.cpgs` |
| anything else | what `cell.relate` declares | `cell.relate("gwas", "snps", by=("rsid", "id"))`, `rows="peak"`, `by="loops", r=2500` |

The pairs of rows that a pairs block joins carry the sum of each numeric pair column, the number of pairs `n` and the distance `d` between the two rows. `cell.measure` adds the contacts of a matrix as one more column, and `where("loops.hic >= 10")` on a join filters on them.

A question is an expression over blocks.

| Step | Spelling | What it does |
|---|---|---|
| start | `cell.cre` or `cell["cre"]` | stands for every row of a block |
| filter | `where("h3k27ac > 10")`, `cell.genes["KLK3"]` | keeps the rows a condition holds for |
| keep rows | `a & b` or `a.having(b)` | the rows of `a` that meet a row of `b` |
| drop rows | `a - b` or `a.lacking(b)` | the rows of `a` that meet no row of `b` |
| join | `a @ b`, `a @ cell.loops @ b` or `a.join(...)` | the pairs of rows that meet |
| aggregate | `count()`, `sum("loops.score")`, `top(n)` | one value per row of the block a join starts from |
| combine | `a \| b`, `a ^ b` | the rows of either, or of either that the other does not match |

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

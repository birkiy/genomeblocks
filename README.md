genomeblocks: a relational model for regulatory genomic data
============================================================

genomeblocks puts the datasets of regulatory genomics into one algebra. A genomic block is any dataset that sits on the genome, together with whatever else it holds. A Loci is a set of positions, a Pairs maps two sets of positions onto each other, and a Genes is a gene model. A table without positions is a block too, and it reaches the genome through a key. Blocks that are put in one Genome work together. Three operators keep the rows that meet another block, drop them, or join the two, and every column a block carries can filter the answer or be summed over it.

📖 **Documentation** is at [birkiy.github.io/genomeblocks](https://birkiy.github.io/genomeblocks/). Start with the [quickstart](https://birkiy.github.io/genomeblocks/quickstart/).

Example
-------

Which GWAS variants sit in a regulatory element that loops to the promoter of KLK3? The example runs on the small files that the [quickstart](https://birkiy.github.io/genomeblocks/quickstart/) writes.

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

`a & b` keeps the rows of `a` that meet a row of `b`, `a - b` keeps the rows that meet none, and `a @ b` joins the two. The answer of `&` and `-` is always rows of the block on the left. Each step computes its rows as it is written, so a wrong name raises on its own line, and a question keeps its rows when the genome changes later. A question is a table. It prints, has a `len`, and goes out with `to_pandas`, `to_polars` and the dataframe protocols. A join is the table of its pairs, and `collect` returns the routes through every block it walks.

The model
---------

A genomic block is any dataset that sits on the genome, together with whatever else it holds. A `Genome` holds named blocks, and what makes something a block is how it reaches the genome.

| A block that | Is added from | `genome.blocks` says |
|---|---|---|
| sits on positions | a `Loci`, or the path of a BED, narrowPeak, bedGraph or VCF file | `loci` |
| sits on two positions | a `Pairs`, or the path of a BEDPE file | `pairs` |
| has no position of its own | a DataFrame, a dict of columns, or the path of a TSV or CSV file. It reaches the genome through a key | `table` |
| is a gene model | a `Genes`, or the path of a GTF file. It gives the gene table and one promoter per gene | `table` and `loci` |
| is of your own making | a `gb.Block(records, at=positions)`, or an object of your own class that has a `__genomeblock__` method | `table` and `loci` |
| has a value everywhere | a bigWig path, a `.cool` / `.mcool` path or a `.pairs` / `.allValidPairs` path. It is a handle, and `genome.measure` reads it onto the rows of other blocks | `handle` |

A block keeps every column it came with. A table of your own with `chrom`, `start` and `end` columns becomes a block of positions through `Loci.from_frame`, and the same holds for `Pairs.from_frame`. Records that share positions, or that point into another block, become a block through `gb.Block`.

Two blocks meet row by row, and the genome reads how from the blocks.

| Blocks | Meet by | Spelling |
|---|---|---|
| two blocks with positions | overlap, rows that share a base | `genome.cre & genome.snps` |
| two blocks with positions and a pairs block | a pair with one end on each row | `genome.cre @ genome.loops @ genome.promoters` |
| a table with a key, and a table that holds that column | equal values in the column | `genome.genes & genome.expression` |
| gene records and a block with positions | the promoter of each gene | `genome.genes & genome.cpgs` |
| anything else | what `genome.relate` declares | `genome.relate("gwas", "snps", by=("rsid", "id"))`, `rows="peak"`, `by="loops", r=2500` |

The pairs of rows that a pairs block joins carry the sum of each numeric pair column, the number of pairs `n` and the distance `d` between the two rows. `genome.measure(..., name=)` keeps the contacts of a matrix as one more column, and `where("loops.contact >= 10")` on a join filters on them.

A question is an expression over blocks.

| Step | Spelling | What it does |
|---|---|---|
| start | `genome.cre` or `genome["cre"]` | stands for every row of a block |
| filter | `where("ac > 10")`, `genome.genes["KLK3"]` | keeps the rows a condition holds for |
| keep rows | `a & b` or `a.having(b)` | the rows of `a` that meet a row of `b` |
| drop rows | `a - b` or `a.lacking(b)` | the rows of `a` that meet no row of `b` |
| join | `a @ b`, `a @ genome.loops @ b` or `a.join(...)` | the pairs of rows that meet |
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

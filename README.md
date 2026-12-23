genomeblocks: a relational model for regulatory genomic data
============================================================

genomeblocks puts the datasets of regulatory genomics into one algebra. Each dataset is one object that carries its assembly and every column it came with. A Loci is a set of positions, a Pairs maps two sets of positions onto each other, and a Genes is a gene model. Operators keep the rows of one object that meet another, drop them, or join the two, directly or through pairs. Signal tracks and contact maps are measured onto rows, and a join reduces to one value per row, so every column can filter an answer or be summed over it.

📖 **Documentation** is at [birkiy.github.io/genomeblocks](https://birkiy.github.io/genomeblocks/). Start with the [quickstart](https://birkiy.github.io/genomeblocks/quickstart/).

Example
-------

Which GWAS variants sit in a regulatory element that loops to the promoter of KLK3? The example runs on the small files that the [quickstart](https://birkiy.github.io/genomeblocks/quickstart/) writes.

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

`a & b` keeps the rows of `a` that meet a row of `b`, `a - b` keeps the rows that meet none, and `a @ b` joins the two. The answer of `&` and `-` is always rows of the object on the left, with its columns. Each step computes its rows as it is written, so a wrong name raises on its own line. A join is the table of its pairs of rows: `count`, `sum`, `max`, `min` and `mean` reduce it to one value per row of the object it starts from, and `collect` returns its pairs as a DataFrame with the columns of every step.

The model
---------

Each dataset is one object. It carries the assembly its positions are written in and every column it came with. A set of datasets is a plain dict, such as `{"lncap": gb.Loci.read(...), "pc3": gb.Loci.read(...)}`.

| Object | Holds | Comes from |
|---|---|---|
| `Loci` | positions, each interval once, with any columns | `Loci.read` (BED, narrowPeak, broadPeak, bedGraph, VCF), `Loci.from_frame` |
| `Pairs` | two positions per row, such as loops or links from a variant to a gene | `Pairs.read` (BEDPE), `Pairs.from_frame`, `Pairs.link(table, a, b, on=)` |
| `Genes` | a gene model. It meets other objects at the promoter of each gene | `Genes.read` (GTF, GFF3) |
| records | several records at one position, such as copy-number segments per patient, the alleles of a VCF per sample, or motif hits | `gb.Block(table, at=("chrom", "start", "end"))`, `gb.Variants.read(vcf)`, `loci.scan(motifs, fasta=)`. A kind of records of your own is a subclass of `gb.Block` |
| `Table` | columns without positions | `gb.Table.read`. Its columns reach a positioned object through `attach(table, on=key)` |
| `Signal`, `Contacts` | a value everywhere: a bigWig, a `.cool` / `.mcool` matrix, or the read pairs of a `.pairs` / `.allValidPairs` file | `gb.Signal.read`, `gb.Contacts.read`. The file is read when it is measured |

Two objects meet row by row.

| Objects | Meet by | Spelling |
|---|---|---|
| two objects with positions | overlap, rows that share a base | `cre & snps` |
| two objects with positions and a `Pairs` | a pair with one end on each row | `cre @ loops @ genes` |
| a `Genes` and an object with positions | the promoter of each gene | `genes & cpgs`, `cre & genes["KLK3"]` |
| an object and a table without positions | equal values in a key column, once, as new columns | `genes.attach(expression, on="gene_name")` |

Two objects on differently labelled assemblies do not combine: the operator raises.

| Step | Spelling | What it does |
|---|---|---|
| columns | `t["x"]`, `t["x"] = values`, `genes.cols["tpm"]`, `t.indicator("sample", levels=)` | read or set a column; a sparse matrix of rows by the values of a column |
| filter | `where("ac > 10")`, `where(name="e1")`, `top(n, "ac")` | keeps the rows a condition holds for |
| keep rows | `a & b` | the rows of `a` that meet a row of `b` |
| drop rows | `a - b` | the rows of `a` that meet no row of `b` |
| combine | `a \| b`, `a ^ b`, `a + b` | the union, each site once; the rows of either that meet none of the other; every row of both |
| join | `a @ b`, `a @ loops @ b` | the pairs of rows that meet |
| reduce | `count()`, `sum("score")`, `max`, `min`, `mean` | a numpy array, one value per row of the object a join starts from |
| measure | `cre.measure(signal)`, `cre.profile(signal, bins=)`, `pairs.measure(contacts)` | a numpy array; assign it as a column to keep it |

Files are read by `Loci.read` (BED, narrowPeak, broadPeak, bedGraph, VCF), `Pairs.read` (BEDPE) and `Genes.read` (GTF, GFF3). Frames come in through `Loci.from_frame` and `Pairs.from_frame`, which take pandas, polars and Arrow tables. `Loci` also reads bioframe, PyRanges, pybedtools and AnnData objects. Every table goes back out with `to_pandas`, `to_polars` and `to_arrow`.

Four optional modules build on the same objects: `genomeblocks.motifs` scans motif libraries with MOODS, `genomeblocks.enrich` ranks thousands of public interval sets by their overlap with a query, `genomeblocks.features` puts any annotation of a set of regions in one matrix and compares two groups of them, and `genomeblocks.norm` computes TMM factors and counts per million across samples.

Install
-------

```bash
pip install genomeblocks
```

That installs every requirement, which is numpy, pandas, pyarrow, narwhals, scipy, polars, pybigtools and h5py. Python 3.10 or newer is needed.

```bash
pip install "genomeblocks[all]"
```

The `all` extra adds anndata and pyliftover for `Loci.from_anndata` and `Loci.liftover`. Motif scanning needs MOODS (`pip install MOODS-python`).

Coming from 2.x
---------------

Version 3 ships the data model and its optional modules. The contact graph, the track atlas, signal heatmaps, super-enhancer calling and the viewers of 2.x are not part of it. They remain in 2.0.1, which installs with `pip install "genomeblocks<3"`. The [release notes](https://birkiy.github.io/genomeblocks/release-notes/) list what changed for the objects that stay.

License
-------

MIT. See [LICENSE](LICENSE).

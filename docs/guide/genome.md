---
title: Genome
parent: User Guide
layout: default
nav_order: 1
permalink: /guide/genome/
---

# Genome
{: .no_toc }

A `Genome` holds named blocks on one assembly: the datasets of a cell type, a sample or a cohort. Three operators ask questions of them. `a & b` keeps the rows of `a` that meet `b`, `a - b` keeps the rows that meet none, and `a @ b` joins the two.
{: .fs-5 .fw-300 }

## Table of contents
{: .no_toc .text-delta }

1. TOC
{:toc}

The examples run on the small files that the [Quickstart]({{ '/quickstart/' | relative_url }}#0-the-example-files) writes. Outputs follow `# ->`.

---

## The idea
{: .sec-green }

A question about regulation selects some elements, follows how they relate to elements of another dataset, and counts what it finds. A `Genome` writes that shape down directly.

- A **block** is one dataset under a name. It sits on the genome and keeps whatever else it holds. Its rows are numbered, and the row number is the key.
- Two blocks **meet** row by row. Rows with positions meet by overlap, a pairs block joins the rows at its two ends, and tables meet on a key column. The genome reads how from the blocks themselves.
- A **question** is an expression over blocks. `&` and `-` answer with rows of the block on the left, and `@` answers with the pairs of rows that meet. Each step is computed as it is written.

No operator knows which assay produced a block. A question written for ATAC peaks works on ChIP peaks, and a question written for HiChIP loops works on any other set of pairs.

---

## Blocks
{: .sec-green }

Read the files, then give each dataset a name with `genome.add`.

```python
import pandas as pd
import genomeblocks as gb

cre   = gb.Loci.read("atac.narrowPeak", keep=["name", "signalValue"])
genes = gb.Genes.read("genes.gtf")
sites = gb.Loci.read("gwas.vcf", keep=["id", "P"])
cpgs  = gb.Loci.read("cpgs.bedGraph", keep=True)
loops = gb.Pairs.read("loops.bedpe")

genome = gb.Genome("LNCaP", assembly="hg38")
genome.add("cre", cre)
genome.add("genes", genes)                                   # two blocks, genes and promoters
genome.add("snps", sites, key="id")
genome.add("cpgs", cpgs)
genome.add("loops", loops)
genome.add("expression", "expression.tsv", key="gene_name")  # a path is read by its extension
genome.add("h3k27ac", "h3k27ac.bw")
genome.add("hic", "hic.cool")

genome.blocks
# -> {'cre': 'loci', 'genes': 'table', 'promoters': 'loci', 'snps': 'loci', 'cpgs': 'loci',
# ->  'loops': 'pairs', 'expression': 'table', 'h3k27ac': 'handle', 'hic': 'handle'}
```

`genome.blocks` says how each block sits on the genome. A block keeps every column it came with, whatever it sits on.

Every kind is read the same way, with `.read` on its class.

| Read with | Gives |
|---|---|
| `gb.Loci.read(path)` | intervals |
| `gb.Pairs.read(path)` | pairs of intervals |
| `gb.Genes.read(path)` | gene records |
| `gb.Variants.read(path)` | variant records of samples |
| `gb.Table.read(path)` | records with no position |
| `gb.Signal.read(path)` | a value per base, stays on disk |
| `gb.Contacts.read(path)` | a value per pair of positions, stays on disk |
| `gb.Block(data, at=)` | records of your own |

A plain path given to `genome.add` is read by the reader its extension names, so `genome.add("expression", "expression.tsv", key="gene_name")` is `genome.add("expression", gb.Table.read("expression.tsv"), key="gene_name")`.

| A block that | Add it from | `genome.blocks` says | Rows |
|---|---|---|---|
| sits on positions | a `Loci`, of single bases or longer intervals | `loci` | one per distinct position |
| sits on two positions | a `Pairs` | `pairs` | one per pair of positions |
| has no position of its own | a `gb.Table`, a DataFrame or a dict of columns | `table` | one per record. It reaches the genome through a key |
| is a gene model | a `Genes` | `table` and `loci` | one block of gene records and one block of promoters. See [Genes and promoters](#genes-and-promoters) |
| is of your own making | a `gb.Block`, or an object with a `__genomeblock__` method | `table` and `loci` | one block of records and one block of the positions they stand at. See [A block of your own](#a-block-of-your-own) |
| has a value everywhere | a bigWig path or a list of them, a `.cool` or `.mcool` path, or a `.pairs` or `.allValidPairs` path, or one of these with its options stated, `gb.Signal.read(...)` or `gb.Contacts.read(...)` | `handle` | none. `genome.measure` reads a bigWig onto the rows of a loci block, and a contact matrix or read pairs onto the pairs of rows that a pairs block joins. `genome.h3k27ac` is the handle |

A few rules keep a genome consistent.

- A block is added once. Questions rest on its rows, so adding an existing name raises `ValueError`.
- `key` names the column that `genome.genes["KLK3"]` looks a value up in. It is also the column that other tables meet this one by.
- A path is read by its extension. `.gtf`, `.gff` and `.gff3` go to `Genes.read`, `.bedpe` to `Pairs.read`, `.tsv`, `.txt` and `.csv` to `Table.read`, and any other path to `Loci.read`, a `.vcf` as its sites. A bigWig path, a `.cool` or `.mcool` path and a `.pairs` or `.allValidPairs` path (gzipped or not) are kept as they are, as handles.
- Options of the reader go after the data, as in `genome.add("cre", "atac.narrowPeak", keep=["name"])`. Reader options with data that is not a path raise `TypeError`.
- `genome[name] = data` is a short form of `genome.add(name, data)`.
- `genome.data(name)` returns the object that was stored.
- `assembly` is a label. A block whose `Assembly` carries another name is refused.

### Measure a handle, and name what is kept

`genome.measure(target, handle)` reads a handle onto a block and returns the values, one per row, as a new array. Nothing is kept unless you give the result a name: `name=` keeps it as a column of the block, and the name is then a name of the genome, as the block names are. A contact matrix and read pairs are measured on pairs of rows instead, as [Contacts](#contacts) shows. `genome.column` adds any array with one value per row.

```python
v = genome.measure(genome.cre, genome.h3k27ac)                          # an array, one value per row; nothing kept
genome.measure(genome.cre, genome.h3k27ac, stat="mean", name="ac")      # kept as the column "ac"
genome.measure(genome.cre, genome.h3k27ac(stat="max"), name="ac_max")   # the handle called with its options
genome.column("cre", "width", cre.lengths)

genome.cre.columns
# -> ['row', 'chrom', 'start', 'end', 'strand', 'name', 'signalValue', 'ac', 'ac_max', 'width']
cre.columns
# -> ['chrom', 'start', 'end', 'strand', 'name', 'signalValue']
"ac" in genome, genome.ac.where("ac > 15").rows()                       # -> (True, array([1, 2, 3]))
```

`genome.ac` is the block with the column as its weight, `genome.cre.ac`, ready to use in a question, and `genome.cre.where("ac > 15")` reads the column as it reads any other. The target and the handle are the blocks themselves. Their names work too, as `genome.measure("cre", "h3k27ac", name="ac")`, and a relation is named `("cre", "promoters", "loops")`. A handle called with options, `genome.h3k27ac(stat="max", r=500)`, is the same file with those options; the block keeps its own. `gb.Signal.read("h3k27ac.bw", stat="max")` and `gb.Contacts.read("hic.cool", resolution=5000)` state the options when the file is added, and an option given to `measure` wins over the one the handle states.

The genome says how each kept column was made, in `genome.measured` and when it prints.

```python
genome.measured[["on", "column", "kind", "stat", "says"]]
# ->     on  column         kind  stat                                    says
# -> 0  cre      ac       signal  mean  mean of h3k27ac (1 file) over each row
# -> 1  cre  ac_max       signal   max   max of h3k27ac (1 file) over each row
# -> 2  cre   width  set by hand  None                             set by hand
```

A name the block already has raises, and so does a name of a block or of another kept measurement, before any file is read. Replacing a column is said with `overwrite=True`.

```python
try:
    genome.column("cre", "width", cre.lengths // 2)
except ValueError as error:
    print(error)
# -> column 'width' of block 'cre' exists; pass overwrite=True to replace it. Chains written before keep their rows, which were chosen on the old values

wide = genome.cre.where("width >= 600")
len(wide)                                                          # -> 4
genome.column("cre", "width", cre.lengths // 2, overwrite=True)
len(wide), len(genome.cre.where("width >= 600"))                    # -> (4, 0)
genome.column("cre", "width", cre.lengths, overwrite=True)
```

A question written before the replacement keeps its rows. They were chosen on the old values, and its table now shows the new ones. `genome.measure` follows the same rule, and `overwrite=True` replaces a kept measurement on the same target only.

The stored table follows the same rule. Once `cre` is a block, `cre["signalValue"] = values` raises and names `genome.column("cre", "signalValue", values, overwrite=True)`. A new column can still be added to the table, and `cre.copy()` gives a table that is free of the genome.

The columns live in the genome. The stored `Loci` is not changed. `stat` is `mean`, `min`, `max`, `sum`, `std` or `coverage` over the bases of each row, and a row without data gets NaN, or the value `missing=` gives. Several bigWig paths in one handle are averaged with NaN left out, so `missing=0` counts a file without data as 0. `r=500` reads the 500 bases on each side of each row's midpoint in place of the row, and two rows that share a midpoint each get that window. A large read runs in several processes, up to 8 and no more than the cpus this process may use, and `workers=16` asks for sixteen. The values are the same, bit for bit, for any number. `verbose=False` leaves out the warning for rows on chromosomes a file lacks.

Some rows of a block are read alone when nothing is kept, as `genome.measure(genome.cre.where("width >= 600"), genome.h3k27ac)`, one value per row of the chain. Records that stand at positions are measured through them. `genome.measure(genome.genes, genome.h3k27ac(r=2500))` reads the 2.5 kb around each gene's promoter midpoint and gives the value to the gene record, so two genes that share a start each get it and no gene-to-promoter map is kept by hand. The records of a `gb.Block(..., at=)` are measured the same way.

`genome.profile` reads the signal of every row in bins, as an array of rows by bins. A row on the `-` strand reads 5' to 3'. With `name=` the array is kept as a profile of the block, read with `genome.<name>` or `chain.column(name)`. A profile is not a column of a table, so `where` and `sum` do not take it.

```python
p = genome.profile(genome.cre, genome.h3k27ac(r=1000), bins=4)          # 4 bins over the 2 kb around each midpoint
p.shape                                                            # -> (6, 4)
```

---

## Three operators
{: .sec-navy }

`genome.cre` and `genome["cre"]` stand for every row of a block. A block whose name holds spaces, as `genome["H3K27ac ChIP"]`, is reached only the second way, and an expression writes such a name in backticks, as in `` where("`H3K27ac ChIP` > 5") ``. `where` keeps the rows for which an expression over the columns holds, and `chain[value]` looks a value up in the key column.

```python
genome.cre.where("ac > 15 and start < 60_000").rows()           # -> array([1, 2])
genome.cre.where("chrom == 'chr19' and length > 600").rows()    # -> array([2])
genome.cre.where(name="e2").rows()                              # -> array([1])     a keyword tests equality
genome.cre.where(name=["e1", "e3"]).rows()                      # -> array([0, 4])  a list tests membership
genome.genes["KLK3"].rows()                                     # -> array([0])     the key column
genome.genes[["KLK3", "KLK4"]].rows()                           # -> array([0, 2])
genome.cre.where(name=["e1", "e3"]).column("name")              # -> array(['e1', 'e3'], dtype=object)
genome.cre.where("ac > 15 and start < 60_000").mask()           # -> array([False,  True,  True, False, False, False])
```

A loci block also has `chrom`, `start`, `end`, `strand` and `length`. Every step returns a new value and computes its rows as it is written, so a wrong block or column name raises on the line that names it.

### Keep rows with `&`

`a & b` keeps the rows of `a` that meet a row of `b`. The answer is rows of `a`, the block on the left. Printing shows the question, then the rows.

```python
genome.cre & genome.snps
# -> Chain(LNCaP: cre [& snps])
# -> 3 rows of cre
# ->  row chrom  start    end strand name  signalValue   ac  ac_max  width
# ->    0 chr19  11000  11600      .   e1         12.0 14.0    14.0    600
# ->    1 chr19  31000  31600      .   e2         25.0 22.0    22.0    600
# ->    4 chr19 121000 121500      .   e3          6.0  1.5     1.5    500

(genome.snps & genome.cre).to_pandas()["id"].tolist()                  # -> ['rs1', 'rs2', 'rs4']
(genome.cre & genome.snps.where("P < 5e-8")).rows()                    # -> array([0, 1])
genome.cre.having(genome.snps).rows()                                  # -> array([0, 1, 4])   the same as a method
```

### Drop rows with `-`

`a - b` keeps the rows of `a` that meet no row of `b`.

```python
(genome.cre - genome.promoters).to_pandas()["name"].tolist()           # -> ['e1', 'e2', 'e3', 'e4']
genome.cre.lacking(genome.promoters).rows()                            # -> array([0, 1, 4, 5])
(genome.cre - genome.promoters & genome.snps).rows()                     # -> array([0, 1, 4])   off every promoter, with a SNP
```

### Join with `@`

`a @ b` is the pairs of rows that meet, one row of `a` and one row of `b`. A join is a table of its pairs.

```python
genome.snps @ genome.cre
# -> Chain(LNCaP: snps @ cre)
# -> 3 pairs of snps and cre
# ->  snps snps.id snps.chrom  snps.start  snps.end  cre cre.chrom  cre.start  cre.end
# ->     0     rs1      chr19       11300     11301    0     chr19      11000    11600
# ->     1     rs2      chr19       31200     31201    1     chr19      31000    31600
# ->     3     rs4      chr19      121100    121101    4     chr19     121000   121500

len(genome.snps.join(genome.cre))                                      # -> 3   the same as a method
```

A join reads on through more blocks, as `a @ b @ c`. It is what `count`, `sum` and `collect` work on, as [Aggregates](#aggregates) and [Routes](#routes-with-collect) show.

### Through a pairs block

A pairs block is named between the two blocks it joins. One end of a pair meets a row of `a`, and the other end meets a row of `b`.

```python
genome.cre @ genome.loops @ genome.promoters
# -> Chain(LNCaP: cre @ loops @ promoters)
# -> 3 pairs of cre and promoters
# ->  cre cre.chrom  cre.start  cre.end  loops.score  loops.n  loops.d  promoters promoters.chrom  promoters.start  promoters.end
# ->    0     chr19      11000    11600          8.0        1  40700.0          0           chr19            51000          53001
# ->    1     chr19      31000    31600          5.0        1  20700.0          0           chr19            51000          53001
# ->    1     chr19      31000    31600          3.0        1  40700.0          1           chr19            71000          73001

genome.cre.join(genome.loops, genome.promoters).rows()                   # -> array([0, 1])   the same as a method
```

Left open, `a @ genome.loops` is `a` seen through its pairs. `(a @ genome.loops) & b` and `a & b @ genome.loops` both keep the rows of `a` that a pair joins to a row of `b`. `@` binds tighter than `&` and `-`, so the second needs no brackets.

```python
((genome.cre @ genome.loops) & genome.promoters).rows()                  # -> array([0, 1])   regions that loop to a promoter
(genome.cre & genome.promoters @ genome.loops).rows()                    # -> array([0, 1])
(genome.promoters - genome.cre @ genome.loops).rows()                    # -> array([2])      promoters with no looping region
(genome.cre - genome.promoters & genome.promoters @ genome.loops).rows()   # -> array([0, 1])   off every promoter, looped to one
```

`where` on an open join filters the pairs it is closed with. The expression names columns of the pairs, each written after the name of the pairs block, as [Pairs tables](#pairs-tables) shows.

```python
((genome.cre @ genome.loops).where("loops.d < 30_000") & genome.promoters).rows()   # -> array([1])      a loop shorter than 30 kb to a promoter
(genome.promoters - (genome.cre @ genome.loops).where("loops.d < 30_000")).rows()   # -> array([1, 2])   promoters with no such loop
```

A block meets itself only through a pairs block. `genome.cre @ genome.loops @ genome.cre` joins the regions at the two ends of each loop, and a region is never joined to itself.

### A join inside `&` and `-`

A join on the left of `&` or `-` answers with the rows of the block it starts from. A join on the right is tested on the rows it ends on. The answer of `&`, `-`, `|` and `^` is always rows of the block on the left.

```python
((genome.cre @ genome.loops @ genome.cre) & genome.snps).rows()            # -> array([2, 3, 5])   regions that loop to a region with a SNP
((genome.cre @ genome.loops @ genome.cre) - genome.snps).rows()            # -> array([0, 1, 4])   regions that loop to no such region
((genome.snps @ genome.cre) - genome.cre.where(name="e1")).to_pandas()["id"].tolist()   # -> ['rs2', 'rs3', 'rs4']

near = (genome.cre @ genome.loops @ genome.promoters).where("loops.d < 30_000")
(genome.promoters - near).rows()                                     # -> array([1, 2])      promoters with no loop shorter than 30 kb
```

`-` also keeps the rows that the join reaches nothing from. `rs3` sits in no region and is kept. `near` ends on the promoters, so the promoters are tested against the rows it ends on. It asks the question of the open join above, `genome.promoters - (genome.cre @ genome.loops).where("loops.d < 30_000")`, and gives the same rows.

### The operators and their methods

| Operator | Method | Answer |
|---|---|---|
| `a & b` | `a.having(b)` | the rows of `a` that meet a row of `b` |
| `a - b` | `a.lacking(b)` | the rows of `a` that meet no row of `b` |
| `a @ b` | `a.join(b)` | the pairs of rows of `a` and `b` that meet |
| `a @ genome.loops @ b` | `a.join(genome.loops, b)` | the pairs of rows that a pair of `loops` joins |
| `a | b` | `a.either(b)` | the rows of either |
| `a ^ b` | | the rows of either that the other does not match |

Python sets the order of the operators. `@` binds tighter than `-`, and `-` binds tighter than `&`. So `genome.promoters - genome.cre @ genome.loops` is `genome.promoters - (genome.cre @ genome.loops)`, and `a & b - c` is `a & (b - c)`. Write `(a & b) - c` for the rows of `a & b` that miss `c`.

```python
expressed = genome.genes & genome.expression.where("tpm > 1")
(expressed - genome.cpgs.where("value > 0.8")).to_pandas()["gene_name"].tolist()      # -> ['KLK3']
```

Without the brackets, `genome.expression.where("tpm > 1") - genome.cpgs.where(...)` comes first. A table and a loci block do not meet by themselves, so that raises `ValueError`.

### Combine rows with `|` and `^`

`a | b` is the rows of either, and `a ^ b` the rows of either that the other does not match. On one block they combine rows.

```python
strong   = genome.cre.where("ac > 15")
with_snp = genome.cre & genome.snps

(strong & with_snp).rows()        # -> array([1])
(strong - with_snp).rows()        # -> array([2, 3])
(strong | with_snp).rows()        # -> array([0, 1, 2, 3, 4])
(strong ^ with_snp).rows()        # -> array([0, 2, 3, 4])
```

Two genomes compare the same way. Loci blocks compare by overlap and tables by key, with nothing declared. `|` then makes a new table, the rows on the left followed by the rows on the right that match none of them.

```python
vcap = gb.Genome("VCaP", assembly="hg38")
vcap.add("cre", gb.Loci.from_records([("chr19", 11_200, 11_900), ("chr19", 51_800, 52_300), ("chr19", 180_000, 180_500)]))

(genome.cre - vcap.cre).to_pandas()["name"].tolist()       # -> ['e2', 'p_klk2', 'e3', 'e4']   open here only
(genome.cre & vcap.cre).to_pandas()["name"].tolist()       # -> ['e1', 'p_klk3']
len(genome.cre | vcap.cre)                                 # -> 7
```

`@` joins blocks of one genome, and a join between two genomes raises `ValueError`. `|` and `^` combine rows, so a join on either side of them raises too. Genomes whose `assembly` labels differ are not combined.

### A Loci that is not a block

A `Loci` that is not a block of the genome can stand where a block stands. The genome holds what several questions share, and a set of positions for a single test is passed in directly.

```python
ar = gb.Loci.from_records([("chr19", 11_100, 11_300), ("chr19", 121_200, 121_400)])    # two sites, read from anywhere

(genome.cre & ar).to_pandas()["name"].tolist()                       # -> ['e1', 'e3']   regions that overlap a site
(genome.cre - ar).to_pandas()["name"].tolist()                       # -> ['e2', 'p_klk3', 'p_klk2', 'e4']
genome.cre.having(ar).rows()                                         # -> array([0, 4])
(genome.promoters & ar @ genome.loops).rows()                          # -> array([0])   promoters that loop to a site
(genome.genes & ar @ genome.loops).to_pandas()["gene_name"].tolist()   # -> ['KLK3']
```

A join can end on the `Loci`. It is called `loci` in the table of pairs.

```python
genome.promoters @ genome.loops @ ar
# -> Chain(LNCaP: promoters @ loops @ loci)
# -> 1 pair of promoters and loci
# ->  promoters promoters.chrom  promoters.start  promoters.end  loops.score  loops.n  loops.d  loci loci.chrom  loci.start  loci.end
# ->          0           chr19            51000          53001          8.0        1  40800.0     0      chr19       11100     11300
```

A join can start from the `Loci` too, with the pairs block after it.

```python
(ar @ genome.loops @ genome.cre).rows()                                # -> array([2, 5])   regions that loop to a site
```

What to know about a `Loci` that is not a block.

- It must be on the assembly of the genome. A `Loci` whose `Assembly` carries another name raises `ValueError`, and so does another naming style of the chromosomes.
- The test and the join are by overlap, or through the pairs block named with `@`.
- `|` and `^` make the union of the block and the `Loci`, as they do for two genomes.
- Nothing is added to the genome. The match is made again each time the expression is written, while a block keeps what it has built. A block also has a name, which `collect`, `to_pandas(at=)` and `sum("block.column")` use. Add what several questions share.

---

## How blocks meet
{: .sec-purple }

Nothing has to be declared for the common cases. The genome reads how two blocks meet from the blocks.

| Blocks | Meet by | Example |
|---|---|---|
| two blocks with positions | overlap, rows that share a base | `genome.cre & genome.snps` |
| two blocks with positions and the pairs block between them | a pair with one end on each row | `genome.cre @ genome.loops @ genome.promoters` |
| a table with a `key`, and a table that holds that column | equal values in the column | `genome.genes & genome.expression` |
| gene records and a block with positions | the promoter of each gene | `genome.genes & genome.cpgs` |
| two blocks of records that stand at positions | where they stand: their positions overlap, or are one row of one loci block | `genome.genes & genome.calls` |

A table of eQTL records holds `id`, the key of `snps`, and `gene_name`, the key of `genes`. It meets both with nothing declared.

```python
eqtl = pd.DataFrame({"id": ["rs1", "rs2", "rs2"], "gene_name": ["KLK3", "KLK2", "KLK4"], "beta": [0.4, -0.2, 0.1]})
genome.add("eqtl", eqtl)

(genome.eqtl & genome.snps.where("P < 5e-8")).rows()                   # -> array([0, 1, 2])
(genome.genes & (genome.eqtl & genome.snps["rs1"])).to_pandas()["gene_name"].tolist()   # -> ['KLK3']
```

A relation read from the blocks is built the first time a question needs it, and then kept.

### Declaring with `relate`

`genome.relate(a, b, ...)` declares how two blocks meet where the blocks do not say it.

```python
motifs = pd.DataFrame({"motif": ["AR", "FOXA1", "AR"], "peak": [2, 2, 0]})      # rows of cre
gwas   = pd.DataFrame({"rsid": ["rs1", "rs3"], "trait": ["prostate cancer", "height"]})
genome.add("motifs", motifs)
genome.add("gwas", gwas)

genome.relate("motifs", "cre", rows="peak")
genome.relate("gwas", "snps", by=("rsid", "id"))

(genome.cre & genome.motifs.where(motif="AR")).rows()                  # -> array([0, 2])
(genome.cre & (genome.snps & genome.gwas.where(trait="prostate cancer"))).rows()   # -> array([0])
```

| Argument | The rows that meet | Name of the relation |
|---|---|---|
| `by="rsid"` | rows with the same value in a column both blocks hold | the column |
| `by=("rsid", "id")` | rows whose value in the column of `a` equals the value in the column of `b` | `"rsid=id"` |
| `rows="peak"` | a column of one block holds row numbers of the other, with `-1` for none | the column |
| `by="loops", r=2500` | a pair of the pairs block `loops` with one end on each row. With `r`, a row meets an end when it overlaps the window of `r` bases on each side of the end's midpoint | the pairs block |

What to know about relations.

- `a` and `b` take block names or the blocks themselves, as in `genome.relate(genome.gwas, genome.snps, by=("rsid", "id"))`.
- Two blocks have one relation of their own, and one more for each pairs block. A declared relation takes the place of the one read from the blocks.
- A table that can meet another by two key columns raises `ValueError` and asks for `relate(..., by=)`.
- A relation is walked in both directions. `genome.motifs @ genome.cre` and `genome.cre @ genome.motifs` use the same one.
- A relation that holds columns set or measured on it is not replaced. `relate` raises `ValueError` then, as [The anchor window](#the-anchor-window) shows. Declare a relation before you add columns to it. A relation that questions have only used is replaced.

```python
genome.relations
# -> [('genes', 'promoters', 'promoter'), ('motifs', 'cre', 'peak'), ('gwas', 'snps', 'rsid=id')]
```

`genome.relations` lists the declared relations. The first came with the genes, and the other two were declared above. The relations the genome reads from its blocks are not listed, since they hold whether or not a question has used them.

---

## Genes and promoters
{: .sec-purple }

`genome.add("genes", genes)` with a `Genes` adds two blocks. `genes` is a table with one record per gene, with `gene_name` as the key. `promoters` is a loci block with one window per gene, 1,000 bases on each side of the start of its transcript.

```python
genome.promoters.to_pandas()
# ->    row  chrom  start    end strand
# -> 0    0  chr19  51000  53001      +
# -> 1    1  chr19  71000  73001      +
# -> 2    2  chr19  94999  97000      -
```

A gene record has no position of its own. It stands at its promoter wherever a question meets it with positions, and it meets other tables by its key.

```python
(genome.genes & genome.cpgs.where("value > 0.8")).to_pandas()["gene_name"].tolist()          # -> ['KLK2']
(genome.cre & genome.genes["KLK3"] @ genome.loops).to_pandas()["name"].tolist()                # -> ['e1', 'e2']
(genome.cre & genome.genes).to_pandas()["name"].tolist()                                     # -> ['p_klk3', 'p_klk2']
(genome.genes & genome.expression.where("tpm > 1")).to_pandas()["gene_name"].tolist()        # -> ['KLK3', 'KLK2']
```

The second line is the regions that loop to the promoter of KLK3, and the third the regions in a promoter window. The gene records keep the coordinates of the gene body as columns, for `where`. They take no part in overlap.

The promoters block is set by `promoters=`.

| Argument | Promoters |
|---|---|
| `promoters=1000` | the window of 1,000 bases on each side of the start, the default |
| `promoters=(2000, 500)` | 2,000 bases upstream and 500 downstream, on the strand of the gene |
| `promoters=None` | no promoters block. The gene records meet tables by key only |

The start is that of the canonical transcript when isoforms were selected with `Genes.select_isoforms`, and else that of the transcript with the longest body. A gene record without a transcript uses its own start. Two genes that start at the same base share one window.

A `Genes` added under another name gives `<name>_promoters`. A block named `promoters` that is already in the genome is used as it is, when it holds the key column. It then meets the gene records by that column.

---

## A block of your own
{: .sec-green }

Gene records are not the only records that stand somewhere on the genome. Motif hits stand in peaks. The variant calls of many samples stand at the same few bases. The guides of a CRISPR screen stand at their targets. `gb.Block` makes a block of any of them. It takes the table of records and `at`, which says where each record stands.

```python
hits = pd.DataFrame({"tf":     ["AR", "FOXA1", "AR", "HOXB13"],
                     "region": [0, 0, 1, 4],                          # rows of cre
                     "score":  [11.2, 9.4, 8.1, 7.7]})
genome.add("hits", gb.Block(hits, at="cre", rows="region", key="tf"))

genome.blocks["hits"]                                                   # -> 'table'
(genome.hits & genome.snps.where("P < 5e-8")).to_pandas()["tf"].tolist()  # -> ['AR', 'FOXA1', 'AR']
(genome.cre & genome.hits["AR"]).to_pandas()["name"].tolist()             # -> ['e1', 'e2']
(genome.genes & genome.hits["AR"] @ genome.loops).to_pandas()["gene_name"].tolist()    # -> ['KLK3', 'KLK2']
(genome.hits["AR"] @ genome.loops.score @ genome.genes).sum(0)              # -> array([13.,  3.,  0.])
```

The records stand at their rows of `cre`, the way gene records stand at their promoter. So they meet every block that has positions, other records that stand somewhere included, and a pairs block joins them. The third question is the genes that loop to a region with an AR hit, and the last is the loop score each gene receives from AR hits. Every column of the table is still there for `where`, and `key` works as it does for any table. Two blocks of records that share a key column, or that `relate` joined, meet by that instead of by where they stand.

`at` takes one of four things.

| `at` | Where a record stands |
|---|---|
| the name of a loci block of the genome, or the block itself, with `rows=` | at the row of that block that `rows` gives. `rows` is a column of the table or an array of row numbers, with `-1` for a record that stands nowhere |
| a `Loci`, with `rows=` | the same. The `Loci` comes into the genome as the block `<name>_loci`, or under the name that `place=` gives. A `Loci` that is a block already keeps its name |
| a `Loci`, without `rows` | at the row with its own number. The table and the `Loci` have the same length |
| `("chrom", "start", "end")` | at the position that its own columns give. A fourth name is a strand column. Each distinct position is kept once, as the block `<name>_loci` |

The last form is for records that repeat a position, which a `Loci` refuses.

```python
calls = pd.DataFrame({"chrom": ["chr19"] * 4, "start": [11300, 11300, 31200, 121100], "end": [11301, 11301, 31201, 121101],
                      "sample": ["P1", "P2", "P2", "P1"], "genotype": ["0/1", "1/1", "0/1", "0/1"]})
genome.add("calls", gb.Block(calls, at=("chrom", "start", "end"), key="sample"))

len(genome.calls), len(genome.calls_loci)                                 # -> (4, 3)
(genome.cre & genome.calls["P2"]).to_pandas()["name"].tolist()            # -> ['e1', 'e2']
(genome.calls & genome.cre.where(name="e1")).to_pandas()["sample"].tolist()          # -> ['P1', 'P2']
```

Variant calls usually come as a VCF, with one sample column per patient. `gb.Variants.read` reads it as a `gb.Variants`, such a block. Each record is one alternate allele that a sample carries. It stands at the reference bases that the allele changes, and `sample` is the key. `Loci.read` reads the sites of a VCF, one row per line at POS. `Variants.read` reads the alleles.

```python
from pathlib import Path
Path("cohort.vcf").write_text(
    "##fileformat=VCFv4.2\n"
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tP1\tP2\tP3\n"
    "chr19\t11301\t.\tA\tG\t.\tPASS\t.\tGT\t0/1\t1/1\t0/0\n"
    "chr19\t31201\t.\tCAG\tC,CA\t.\tPASS\t.\tGT\t1/2\t./.\t0|2\n"
    "chr19\t121101\t.\tT\tTA\t.\tPASS\t.\tGT\t0/0\t0/0\t0/1\n")
cohort = gb.Variants.read("cohort.vcf")
genome.add("cohort", cohort)

pd.DataFrame(cohort.data)[["sample", "start", "end", "pos", "ref", "alt", "type", "dosage"]]
# ->   sample   start     end     pos  ref alt       type  dosage
#    0     P1   11300   11301   11301    A   G        snv       1
#    1     P2   11300   11301   11301    A   G        snv       2
#    2     P1   31201   31203   31201  CAG   C   deletion       1
#    3     P1   31202   31203   31201  CAG  CA   deletion       1
#    4     P3   31202   31203   31201  CAG  CA   deletion       1
#    5     P3  121100  121101  121101    T  TA  insertion       1
(genome.cre & genome.cohort["P3"]).to_pandas()["name"].tolist()          # -> ['e2', 'e3']
```

The genotype `1/2` gives two records, one per allele, and `dosage` counts the copies of the allele. Homozygous reference and missing genotypes give none, so the records are the genotype matrix without its zeros. `ref`, `alt` and `pos` are as the file writes them. `start` and `end` come from the alleles cut to their shortest form, so the deletion `CAG>CA` stands at the one base it deletes. `samples=` chooses sample columns. `keep=` and `fields=` add INFO and FORMAT keys, and a key with one value per allele gives the record's own value. `within=` keeps the records that overlap a `Loci` and drops the rest as the file is read. A mapping `{sample: path}` reads one file per sample, as in `gb.Variants.read({"P1": "p1.vcf.gz", "P2": "p2.vcf.gz"}, samples="TUMOR")`.

A class of your own becomes a block when it has a `__genomeblock__` method. `genome.add` calls it and adds what it returns, which is a `gb.Block`, or a `Loci`, a `Pairs` or a table as it is.

```python
class Screen:
    """A CRISPRi screen: one record per guide, and the windows the guides target."""

    def __init__(self, guides, targets):
        self.guides, self.targets = guides, targets

    def __genomeblock__(self):
        return gb.Block(self.guides, at=self.targets, rows="target", key="guide")


targets = gb.Loci.from_frame(pd.DataFrame({"chrom": ["chr19", "chr19"], "start": [11200, 121200], "end": [11400, 121400]}))
guides  = pd.DataFrame({"guide": ["g1", "g2", "g3"], "target": [0, 0, 1], "effect": [-0.8, -0.6, 0.1]})
genome.add("screen", Screen(guides, targets))

(genome.cre & genome.screen.where("effect < -0.5")).to_pandas()["name"].tolist()     # -> ['e1']
genes.__genomeblock__()                                               # -> Block(dict, at=Loci[3], key='gene_name')
```

A `Genes` is a block in the same way, as the last line shows. Its method gives the gene records standing at their promoters.

What to know about a block of your own.

- The records are a `table` block. Their positions are a `loci` block that can be asked on its own, as `genome.calls_loci`.
- `genome.relations` lists the relation between the two, named `position`.
- `at` is one position per record. A dataset that sits on two positions is a `Pairs`, and a `Pairs` carries its own columns.
- A record with `-1` stands nowhere. It meets no block with positions, and `-` keeps it.
- `genome.relate(a, b, rows=...)` relates two blocks that are already in the genome and leaves the records where they are. They meet the other block and no more. `gb.Block` makes them stand at their positions, so they meet everything.

---

## Pairs tables
{: .sec-navy }

A join is the table of its pairs. Each pair gives the row of the block the join starts from and the row of the block it ends on, each with its key and its coordinates. When the two blocks are joined directly, the columns of the pair come between them. A block met twice is named `name_2` the second time.

```python
genome.measure(genome.cre @ genome.loops @ genome.cre, genome.hic(resolution=5000), name="contact")
cc = genome.cre @ genome.loops @ genome.cre
cc
# -> Chain(LNCaP: cre @ loops @ cre)
# -> 8 pairs of cre and cre
# ->  cre cre.chrom  cre.start  cre.end  loops.score  loops.n  loops.d  loops.contact  cre_2 cre_2.chrom  cre_2.start  cre_2.end
# ->    0     chr19      11000    11600          8.0        1  40750.0           30.0      2       chr19        51700      52400
# ->    1     chr19      31000    31600          5.0        1  20750.0           20.0      2       chr19        51700      52400
# ->    1     chr19      31000    31600          3.0        1  40750.0            5.0      3       chr19        71800      72300
# ->    2     chr19      51700    52400          8.0        1  40750.0           30.0      0       chr19        11000      11600
# ->    2     chr19      51700    52400          5.0        1  20750.0           20.0      1       chr19        31000      31600
# ->    3     chr19      71800    72300          3.0        1  40750.0            5.0      1       chr19        31000      31600
# ->    4     chr19     121000   121500          2.0        1  30050.0            8.0      5       chr19       151000     151600
# ->    5     chr19     151000   151600          2.0        1  30050.0            8.0      4       chr19       121000     121500
```

A pair of rows that a pairs block joins carries columns of its own.

| Column | Value |
|---|---|
| each numeric column of the pairs, such as `score` | the sum over the pairs that join the two rows |
| `n` | the number of those pairs |
| `d` | the distance between the midpoints of the two rows, `inf` when they lie on two chromosomes |

`genome.measure(..., name=)` keeps the contacts of a matrix, as `contact` above, and `genome.column` adds any array. See [Contacts](#contacts). The kept name stands for the join weighted by it, so `genome.contact` is `genome.cre @ genome.loops.contact @ genome.cre`, and `genome.contact.sum()` sums the contacts per region.

`where` on a join keeps the rows of the block it ends on. An expression that names columns of the pairs, each written after the name of the pairs block, filters the pairs instead.

```python
cc.where("ac > 20").rows()                                          # -> array([1, 2])   rows the join ends on
cc.where("loops.d < 35_000").rows()                                 # -> array([1, 2, 4, 5])
((genome.cre @ genome.loops).where("loops.d < 35_000") @ genome.cre).rows()   # -> array([1, 2, 4, 5])   the same, on the open join
cc.where("loops.d < 35_000 and loops.contact >= 10").rows("cre")    # -> array([1, 2])   rows it starts from
(genome.cre.where(name="e2") @ genome.loops @ genome.cre).where("loops.contact >= 10").rows()   # -> array([2])
cc.where("loops.d == inf").rows()                                   # -> array([], dtype=int64)   the toy locus is one chromosome
```

On an open join, `where` keeps the filter for the pairs the join is closed with. One `where` names columns of the pairs or columns of the block, not both. Two `where` calls filter both.

| Call | Returns |
|---|---|
| `len(join)`, `join.shape`, `join.columns` | what a DataFrame of the pairs gives |
| `join.to_pandas()`, `join.to_polars()`, `join.to_arrow()` | the pairs as a table |
| `join.rows(at=None)` | the row numbers of one block of the join, by default the one it ends on, that lie on a complete route |
| `join.to_pandas(at="cre")` | the selected rows of one block as a table |

A row is selected when it lies on a complete route. A filter at the end of a join therefore narrows every block before it.

---

## Aggregates
{: .sec-navy }

`count`, `sum`, `max`, `min` and `mean` reduce a join to one value per row of the block it starts from. The result is the rows of that block with one more column.

```python
per_gene = genome.genes @ genome.loops @ genome.cre

per_gene.count().to_pandas()[["gene_name", "count"]]
# ->   gene_name  count
# -> 0      KLK3      2
# -> 1      KLK2      1
# -> 2      KLK4      0
```

`sum` adds a column over the distinct rows each starting row is joined to. The column is one of four things.

```python
per_gene.sum("ac").to_pandas()[["gene_name", "ac"]]                                  # a column of the block the join ends on
# ->   gene_name    ac
# -> 0      KLK3     36.0
# -> 1      KLK2     22.0
# -> 2      KLK4      0.0

per_gene.sum("loops.score", name="score").to_pandas()[["gene_name", "score"]]        # a column of the pairs
# ->   gene_name  score
# -> 0      KLK3     13.0
# -> 1      KLK2      3.0
# -> 2      KLK4      0.0

(per_gene @ genome.snps).sum("cre.ac").to_pandas()[["gene_name", "cre_ac"]]          # a column of another block of the join
# ->   gene_name  cre_ac
# -> 0      KLK3    36.0
# -> 1      KLK2    22.0
# -> 2      KLK4     0.0

per_gene.sum("cre.ac * loops.score", name="abc").to_pandas()[["gene_name", "abc"]]   # an expression, summed per route
# ->   gene_name    abc
# -> 0      KLK3  222.0
# -> 1      KLK2   66.0
# -> 2      KLK4    0.0
```

Each row and each pair counts once per starting row, however many routes lead to it. An expression is summed over the distinct routes through the blocks it names, and needs `name`. NaN adds 0.

`by=` names another block of the join to aggregate on, and `name=` names the column.

```python
route = genome.snps @ genome.cre @ genome.loops @ genome.genes
route.count(by="cre", name="n_genes").to_pandas()[["name", "n_genes"]]
# ->   name  n_genes
# -> 0   e1        1
# -> 1   e2        2
# -> 2   e3        0
```

The new column behaves like any other. `where` filters on it, and `top` keeps the highest rows.

```python
per_gene.count().where("count >= 2").to_pandas()[["gene_name", "count"]]
# ->   gene_name  count
# -> 0      KLK3      2

cc.sum("loops.score").top(2).to_pandas()[["name", "loops_score"]]
# ->      name  loops_score
# -> 0  p_klk3         13.0
# -> 1      e1          8.0
```

`max`, `min` and `mean` take the same columns as `sum` and reduce the same rows and pairs. A row joined to nothing has no value, so it gets NaN, not 0, and NaN values are left out. On a join with a weight they reduce the weight, as `sum()` does.

```python
(genome.genes @ genome.loops @ genome.ac).max().to_pandas()[["gene_name", "cre_ac"]]   # the strongest region looped to each gene
# ->   gene_name  cre_ac
# -> 0      KLK3    22.0
# -> 1      KLK2    22.0
# -> 2      KLK4     NaN
per_gene.mean("ac").column("ac")                               # -> array([18., 22., nan])
```

`count`, `sum`, `max`, `min` and `mean` on the rows of one block raise `ValueError`, and so does a join left open after a pairs block.

---

## A join as a sparse array
{: .sec-navy }

A join is also a matrix, with one row per row of the block it starts from and one column per row of the block it ends on. `genome.loops.score` picks a numeric column of a pairs block as the weight of a join through it. `array()` hands the join to scipy as a sparse array (`csr_array`), and from there it is plain linear algebra. `np.asarray(join)` is not this array: it is the table of the join.

```python
import numpy as np

w = genome.cre @ genome.loops.score @ genome.cre
m = w.array()
m.shape, m.nnz                    # -> ((6, 6), 8)
m.toarray()[1]                    # -> array([0., 0., 5., 3., 0., 0.])
w.sum(1)                          # -> array([ 8.,  8., 13.,  3.,  2.,  2.])   row sums, one per row of cre
w.sum(0)                          # -> array([ 8.,  8., 13.,  3.,  2.,  2.])   column sums, one per row of cre_2
m @ np.ones(6)                    # -> array([ 8.,  8., 13.,  3.,  2.,  2.])
```

An entry is the sum of the weight over the pairs that join the two rows, each pair once. A block joined to itself gives a symmetric array with an empty diagonal. `sum(1)` and `sum(0)` are the row sums and the column sums as numpy arrays, and `max(1)`, `min(1)` and `mean(1)` (or `0`) reduce the stored entries the same way. `sum()` without a column sums the weight too, and gives the rows of the left block with the column `loops_score`, as `sum("loops.score")` does.

```python
w.sum().to_pandas()["loops_score"].tolist()                    # -> [8.0, 8.0, 13.0, 3.0, 2.0, 2.0]
```

Without a weight an entry is 1 where two rows are joined. `array("loops.contact")` names the weight when the array is asked for, and `genome.contact.array()` is that array.

```python
cc.array().toarray()[1]                                       # -> array([0, 0, 1, 1, 0, 0], dtype=int8)
cc.array("loops.contact").toarray()[1]                        # -> array([ 0.,  0., 20.,  5.,  0.,  0.])
```

A longer join gives the array between its two ends. Gene records stand at their promoters, so this one is genes by regions. Multiplied by a column of `cre`, it gives the `abc` column of [Aggregates](#aggregates), and the join multiplies the same way without asking for the array.

```python
g = (genome.genes @ genome.loops.score @ genome.cre).array()
g.toarray()
# -> array([[8., 5., 0., 0., 0., 0.],
# ->        [0., 3., 0., 0., 0., 0.],
# ->        [0., 0., 0., 0., 0., 0.]])
g @ genome.cre.to_pandas()["ac"].to_numpy()                      # -> array([222.,  66.,   0.])
gc = genome.genes @ genome.loops.score @ genome.cre
a = genome.cre.column("ac")
gc @ a                                                           # -> array([222.,  66.,   0.])   the same product
```

On a sparse array `@` is the matrix product and `*` multiplies entry by entry: `C * a` weighs each entry by the value of its column, and `C @ a` sums those per row. A reduction along an axis is a 1-D numpy array.

```python
C = gc.array()
(C * a).toarray()
# -> array([[112., 110.,   0.,   0.,   0.,   0.],
# ->        [  0.,  66.,   0.,   0.,   0.,   0.],
# ->        [  0.,   0.,   0.,   0.,   0.,   0.]])
(C * a).sum(axis=1)                                              # -> array([222.,  66.,   0.])   = C @ a
```

`join @ values` takes one value per row of the block the join ends on and gives one per row of the block it starts from, and `values @ join` goes the other way. It is the plain product, so a NaN value stays NaN where it is used, where `sum` leaves NaN out.

`genome.array("cre", "cre", "loops", weight="score")` gives the same array as `w.array()`. It reads the pairs of two blocks that a pairs block joins, whole. `join.array()` takes a join of any length, and keeps only the rows the join was written with. `array()` on the rows of one block, or on a join left open after a pairs block, raises `ValueError`. The weight can also be a column of a block of the join, as [A cohort](#a-cohort) shows.

---

## A cohort
{: .sec-navy }

A cohort is three blocks: the variant calls of every patient, the patients, and the elements the question is about. The calls come from one VCF with a column per patient. `vcf_samples` lists those columns, so the patients table holds every patient of the file, also one without a single variant.

```python
from genomeblocks.backends.tables import vcf_samples

Path("tumors.vcf").write_text(
    "##fileformat=VCFv4.2\n"
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tP1\tP2\tP3\tP4\n"
    "chr19\t11301\t.\tA\tG\t.\tPASS\t.\tGT\t0/1\t1/1\t0/0\t./.\n"
    "chr19\t31201\t.\tCAG\tC,CA\t.\tPASS\t.\tGT\t1/2\t0/0\t0|2\t0/0\n"
    "chr19\t52001\t.\tG\tA\t.\tPASS\t.\tGT\t0/0\t0/1\t./.\t0/0\n"
    "chr19\t72001\t.\tC\tT\t.\tPASS\t.\tGT\t0/0\t1/1\t0/1\t./.\n"
    "chr19\t96001\t.\tT\tTA\t.\tPASS\t.\tGT\t0/1\t0/0\t0/0\t0/0\n"
    "chr19\t200001\t.\tG\tT\t.\tPASS\t.\tGT\t0/0\t0/0\t0/1\t0/0\n")

study = gb.Genome("tumors", assembly="hg38")
study.add("cre", cre)
study.add("genes", genes)
study.add("calls", gb.Variants.read("tumors.vcf"))
study.add("patients", {"sample": vcf_samples("tumors.vcf")}, key="sample")

len(study.calls), len(study.patients)                                         # -> (10, 4)
(study.cre & study.calls).to_pandas()["name"].tolist()                        # -> ['e1', 'e2', 'p_klk3', 'p_klk2']
(study.patients & (study.calls & study.cre)).to_pandas()["sample"].tolist()   # -> ['P1', 'P2', 'P3']
```

The first question is the regions that carry a variant, and the second the patients that carry one in a region. P4 carries none.

The patients are a table of their own, so grouping the calls by patient is a join onto it. `study.cre @ study.calls @ study.patients` joins each region to the patients whose calls lie in it, and its `array()` is the carrier matrix, regions by patients. `study.calls.dosage` chooses the dosage of the calls as the weight of the join, and the array is then the burden: per region and patient, the summed dosage of the calls.

```python
(study.cre @ study.calls @ study.patients).array().toarray()
# -> array([[1, 1, 0, 0],
# ->        [1, 0, 1, 0],
# ->        [0, 1, 0, 0],
# ->        [0, 1, 1, 0],
# ->        [0, 0, 0, 0],
# ->        [0, 0, 0, 0]], dtype=int8)

burden = study.cre @ study.calls.dosage @ study.patients
burden.array().toarray()
# -> array([[1., 2., 0., 0.],
# ->        [2., 0., 1., 0.],
# ->        [0., 1., 0., 0.],
# ->        [0., 2., 1., 0.],
# ->        [0., 0., 0., 0.],
# ->        [0., 0., 0., 0.]])
```

The genotype `1/2` of P1 in `e2` gives two records, one per allele, so the burden of P1 in `e2` is 2, and P2 carries two copies of the variant in `e1`. A call counts once for a region and a patient however many routes lead to it. Any number column of a block of the join can be the weight. It is written on the block it belongs to, as `study.calls.dosage` or `study.cre.signalValue`, or named when the matrix is asked for: `array("calls.dosage")` is the same matrix, and `array("calls")` counts the calls. `sum()` without a column sums the weight per region, each call once.

```python
(study.cre @ study.calls @ study.patients).array("calls").toarray()[1]     # -> array([2, 0, 1, 0])
burden.sum().to_pandas()[["name", "calls_dosage"]]
# ->      name  calls_dosage
# -> 0      e1           3.0
# -> 1      e2           3.0
# -> 2  p_klk3           1.0
# -> 3  p_klk2           3.0
# -> 4      e3           0.0
# -> 5      e4           0.0
```

The same question through the promoters of a few genes asks whether the promoters of AR-regulated genes carry variants, and in which patients. The genes are a table keyed by `gene_name`, which meets the gene records on that column. A gene record stands at its promoter and a call at its bases, so the two meet where those overlap.

```python
study.add("AR targets", {"gene_name": ["KLK3", "KLK2"]}, key="gene_name")
targets = study.genes & study["AR targets"]

(study.genes & study.calls).to_pandas()["gene_name"].tolist()      # -> ['KLK3', 'KLK2', 'KLK4']
(targets & study.calls).to_pandas()["gene_name"].tolist()          # -> ['KLK3', 'KLK2']
(study.calls & targets).to_pandas()[["sample", "pos", "alt", "dosage"]]
# ->   sample    pos alt  dosage
# -> 0     P2  52001   A       1
# -> 1     P2  72001   T       2
# -> 2     P3  72001   T       1
(targets @ study.calls.dosage @ study.patients).array().toarray()
# -> array([[0., 1., 0., 0.],
# ->        [0., 2., 1., 0.],
# ->        [0., 0., 0., 0.]])
```

Every promoter carries a variant, and both AR targets do. P2 carries one copy at KLK3 and two at KLK2, and P3 one at KLK2. The variant of P1 at the promoter of KLK4 is left out, since KLK4 is not a target, and its row of the matrix is empty.

A genotype with no called allele (`./.`) is not an allele, so the calls leave it out. A patient without a call in a region is then either called there without a variant, or not called there at all. `gb.Variants.read(path, genotypes="missing")` reads the genotypes with no called allele as a block of their own, one record per line and patient standing at the bases of REF, and that block tells the two apart.

```python
study.add("uncalled", gb.Variants.read("tumors.vcf", genotypes="missing"))
e1 = study.cre.where(name="e1")

(study.patients & (study.calls & e1)).to_pandas()["sample"].tolist()                          # -> ['P1', 'P2']
(study.patients & (study.uncalled & e1)).to_pandas()["sample"].tolist()                       # -> ['P4']
(study.patients - (study.calls & e1) - (study.uncalled & e1)).to_pandas()["sample"].tolist()  # -> ['P3']
(study.cre @ study.uncalled @ study.patients).array().toarray()
# -> array([[0, 0, 0, 1],
# ->        [0, 0, 0, 0],
# ->        [0, 0, 1, 0],
# ->        [0, 0, 0, 1],
# ->        [0, 0, 0, 0],
# ->        [0, 0, 0, 0]], dtype=int8)
```

In `e1`, P1 and P2 carry the variant, P4 was not called, and P3 is the one patient known to carry none. The last matrix says where each patient was not called: P4 in `e1` and `p_klk2`, P3 in `p_klk3`.

---

## Routes with `collect`
{: .sec-navy }

A join gives the pairs of its two ends. `collect` gives every block walked, one row per route.

```python
q = genome.snps.where("P < 5e-8") @ genome.cre @ genome.loops @ expressed

q.rows()                                   # -> array([0, 1])   genes
q.rows("cre")                              # -> array([0, 1])   regions on a complete route
q.to_pandas(at="cre")["name"].tolist()     # -> ['e1', 'e2']
```

Gene records are reached through their promoters, so `promoters` is a block of the route too. Each block of the route gives a column of row numbers, a block with a key gives `block.key`, and a join through a pairs block gives the columns of the pair after the block it leaves.

```python
q.collect()
# ->    snps snps.id  cre  loops.score  loops.n  loops.d  promoters  genes genes.gene_name
# -> 0     0     rs1    0          8.0        1  40700.0          0      0            KLK3
# -> 1     1     rs2    1          5.0        1  20700.0          0      0            KLK3
# -> 2     1     rs2    1          3.0        1  40700.0          1      1            KLK2
```

Naming blocks keeps those blocks, and each combination of their rows comes once. Blocks that are not next to each other on the route are joined through the rows between them. The columns of a pair come only when both of its blocks are in the table.

```python
q.collect("snps", "genes")
# ->    snps snps.id  genes genes.gene_name
# -> 0     0     rs1      0            KLK3
# -> 1     1     rs2      0            KLK3
# -> 2     1     rs2      1            KLK2
```

A keyword names a block and chooses its columns. The two forms mix, and the table reads along the route whatever the order the blocks are named in.

```python
q.collect("promoters", "genes", snps="id", cre="name")
# ->    snps snps.id  cre cre.name  loops.score  loops.n  loops.d  promoters  genes genes.gene_name
# -> 0     0     rs1    0       e1          8.0        1  40700.0          0      0            KLK3
# -> 1     1     rs2    1       e2          5.0        1  20700.0          0      0            KLK3
# -> 2     1     rs2    1       e2          3.0        1  40700.0          1      1            KLK2
```

Routes are a DataFrame, so a condition between two ends of a route is one more line of pandas. This keeps the eQTL records whose variant sits in a region that loops to the promoter of the same gene.

```python
t = (genome.eqtl @ genome.snps @ genome.cre @ genome.loops @ genome.genes).collect("genes", eqtl=["id", "gene_name"])
t[t["eqtl.gene_name"] == t["genes.gene_name"]]
# ->    eqtl eqtl.id eqtl.gene_name  genes genes.gene_name
# -> 0     0     rs1           KLK3      0            KLK3
# -> 2     1     rs2           KLK2      1            KLK2
```

A question is a value. It holds the rows it had when it was written. When the genome gains a column later, a question written before can filter on it. A question is a table and not a sequence of rows, so `iter(chain)` raises `TypeError`.

---

## Contacts
{: .sec-purple }

A contact matrix gives a value to a pair of positions, and so do the read pairs of a Hi-C or HiChIP run. In a genome each is a handle, like a bigWig. It has no rows of its own, and `genome.measure` reads it onto pairs of rows, either the pairs of rows that a pairs block joins or the pairs of the pairs block itself.

### The contact matrix

A `.cool` or `.mcool` path added to a genome is a handle on a contact matrix. The file is opened when it is measured. An `.mcool` holds one matrix per resolution, and `"file.mcool::resolutions/5000"` names one group of it. The quickstart's `hic.cool` is a 5 kb matrix with one pixel at each loop.

```python
genome.blocks["hic"]                                   # -> 'handle'
genome.hic                                             # -> <handle 'hic': contacts (matrix), hic.cool>
genome.hic(resolution=5000)                            # -> <handle 'hic': contacts (matrix), hic.cool, resolution 5,000>
```

`genome.hic` is the handle, and calling it with options gives the same file with those options, for one measurement. `genome.add("hic5k", gb.Contacts.read("hic.cool", resolution=5000))` adds a handle that states them, and the printed genome shows them after the file.

### Measure on joined rows

`genome.measure(a @ genome.loops @ b, contacts, name=...)` gives one value per pair of rows that `loops` joins, and keeps it as a column of those pairs under the name, a name of the genome. `cre` and `cre` were measured in [Pairs tables](#pairs-tables). The regions and the promoters are measured the same way, under a name of their own, since a name is kept once.

```python
genome.measure(genome.cre @ genome.loops @ genome.promoters, genome.hic(resolution=5000), name="contact_p")

genome.edges("cre", "promoters", "loops")
# ->    cre  promoters  score  n        d  contact_p
# -> 0    0          0    8.0  1  40700.0       30.0
# -> 1    1          0    5.0  1  20700.0       20.0
# -> 2    1          1    3.0  1  40700.0        5.0
```

The value of a pair is one pixel of the matrix. Its row is the bin of one row's midpoint and its column the bin of the other's. It is the count the file stores there, and 0 where the file stores no pixel.

| Argument | Effect |
|---|---|
| `resolution` | picks the matrix of an `.mcool`. It may be left out for a file with one resolution |
| `balance=True` | multiplies the count by the `weight` of the two bins. A string names another column of the bin table. A bin without a valid weight gives NaN |
| `share=True` | divides each pixel equally among the pairs that fall in it, and gives 0 to a pair whose two rows fall in one bin. Summed over the pairs, each pixel then counts once |
| `name` | keeps the values as a column of the genome under that name. Without it they are returned and nothing is kept |

A row on a chromosome the file lacks gives NaN, with one warning that counts the pairs. Chromosome names in another style than the file's raise `ValueError`.

The column is summed and listed like any other column of the pairs. This sums the contacts of the loops that reach each gene.

```python
per_gene.sum("loops.contact_p").to_pandas()[["gene_name", "loops_contact_p"]]
# ->   gene_name  loops_contact_p
# -> 0      KLK3             50.0
# -> 1      KLK2              5.0
# -> 2      KLK4              0.0
```

`per_gene` was written before `contact_p` was measured on the regions and the promoters. It reads the column all the same, because the column lives in the genome. A join of other blocks through `loops` does not read it: `genome.cre @ genome.loops.contact_p @ genome.cre` raises and names the measurement to make between the regions.

### Measure on a pairs block

On a pairs block, contacts give a column of that block. Each pair reads the pixel of the midpoints of its two ends.

```python
genome.measure(genome.loops, genome.hic(resolution=5000), name="pixel")
genome.loops.where("pixel >= 10").to_pandas()[["name", "score", "pixel"]]
# ->   name  score  pixel
# -> 0   l1    8.0   30.0
# -> 1   l2    5.0   20.0
```

A column of the pairs block is a column of the pairs, as `score` is: every join through `loops` sums it over the pairs that join two rows, so `loops.pixel` is in `genome.edges("cre", "promoters", "loops")` too.

### Read pairs

A `.pairs` or `.allValidPairs` path, gzipped or not, is a handle on read pairs, the valid pairs of a Hi-C or HiChIP run. `genome.measure` counts the read pairs between two rows straight from the file, at base-pair resolution and with no bins. An end of a read pair belongs to the row that holds it, else to the nearest row within `flank` bases, else to no row. The value of two rows is the number of read pairs with one end belonging to each. The quickstart's `hichip.allValidPairs` holds thirteen read pairs.

```python
genome.add("hichip", "hichip.allValidPairs")
genome.measure(genome.cre @ genome.loops @ genome.promoters, genome.hichip(flank=500), name="reads")
genome.edges("cre", "promoters", "loops")[["cre", "promoters", "contact_p", "reads"]]
# ->    cre  promoters  contact_p  reads
# -> 0    0          0       30.0    6.0
# -> 1    1          0       20.0    4.0
# -> 2    1          1        5.0    2.0
```

`e2` and the promoter of KLK2 hold two read pairs. One of them has an end at base 30,800, 200 bases left of `e2`, which belongs to `e2` within 500 bases. The read pair with both ends in `e1`, 200 bases apart, is left out.

| Argument | Effect |
|---|---|
| `flank` | how far, in bases, an end outside every row may lie from the row it belongs to. A tie goes to the left row. It has no default, and `flank=0` counts inside the rows only |
| `min_distance` | leaves out a cis read pair whose ends are fewer bases apart, the short-range signal. 1,000 by default. Trans read pairs count |
| `name` | keeps the values as a column of the genome under that name |

The counts are raw: a read pair counts for at most one pair of rows of a block, and nothing is shared, split or divided. Every row of a block competes for the ends, also rows in no pair, so rows that overlap raise `ValueError`. For a relation of two blocks, as here, an end is placed among the regions and, apart from that, among the promoters. `resolution`, `balance` and `share` belong to a contact matrix and raise `TypeError` on read pairs. HiC-Pro allValidPairs, Juicer medium and 4DN `.pairs` files are read as they are, told apart by their header or their first line.

The printed genome lists every kept measurement under its block or relation, with the recipe that made it.

```python
print(genome)
# -> Genome 'LNCaP' (hg38): 20 blocks, 7 declared relations
# ->   cre            loci       6 rows
# ->     ac  mean of h3k27ac (1 file) over each row
# ->     ac_max  max of h3k27ac (1 file) over each row
# ->     width  set by hand
# ->   ...
# ->   loops          pairs      4 rows
# ->     pixel  pixel of hic at 5,000 between the two ends of each pair, raw
# ->   ...
# ->   cre -- cre  by loops
# ->     contact  pixel of hic at 5,000 between the two rows, raw
# ->   cre -- promoters  by loops
# ->     contact_p  pixel of hic at 5,000 between the two rows, raw
# ->     reads  read pairs of hichip between the two rows, flank 500, cis pairs under 1,000 bases left out, raw
```

### The anchor window

A row meets an end of a pair when it overlaps the end's interval. With `r=` it meets the end when it overlaps the window of `r` bases on each side of the end's midpoint. That suits pairs whose ends are bins of a fixed size, or single bases. `r` is declared with `relate`, before any column is set or measured on those pairs. In `genome` the pairs of `cre` and `cre` already hold `contact`, so the declaration raises.

```python
try:
    genome.relate("cre", "cre", by="loops", r=1000)
except ValueError as error:
    print(error)
# -> the relation 'loops' of 'cre' and 'cre' already holds 'contact', set or measured on it; declare a relation before columns are added to it
```

A new genome takes the declaration.

```python
narrow = gb.Genome("LNCaP", assembly="hg38")
narrow.add("cre", cre)
narrow.add("loops", loops)
narrow.relate("cre", "cre", by="loops", r=1000)
narrow.edges("cre", "cre", "loops")
# ->    cre  cre_2  score  n        d
# -> 0    0      2    8.0  1  40750.0
# -> 1    1      2    5.0  1  20750.0
# -> 2    1      3    3.0  1  40750.0
```

The pair of `e3` and `e4` is gone. The window of the loop end near `e3` is 121,500 to 123,500, and `e3` ends at 121,500, so the two no longer overlap. `narrow.cre @ narrow.loops @ narrow.cre` uses the declared relation.

### Joined rows as a table and a sparse array

`genome.edges(a, b, "loops")` is a DataFrame with one row per pair of rows that `loops` joins. The two row columns are named after the blocks. A block joined to itself gives `cre` and `cre_2`, the lower row first, then the columns of the pairs. `genome.array(a, b, "loops", weight=None)` is the same as a scipy sparse array (`csr_array`) over the rows of `a` and `b`. It holds 1 for every pair, or the column `weight`, and a block joined to itself gives a symmetric array. It is the array of `genome.a @ genome.loops @ genome.b`, which [A join as a sparse array](#a-join-as-a-sparse-array) writes as `join.array()`. Two blocks that meet without a pairs block are named as `(a, b)`, as in `genome.edges("motifs", "cre")`.

```python
m = genome.array("cre", "cre", "loops", weight="contact")
m.shape, m.nnz                        # -> ((6, 6), 8)
m.toarray()[2]                        # -> array([30., 20.,  0.,  0.,  0.,  0.])
```

`genome.column((a, b, "loops"), name, values)` sets a column of those pairs. `values` holds one value per pair, in the order of `genome.edges`. A name the pairs already have raises unless `overwrite=True` is passed. A column set by hand is not a name of the genome, so the regions and the promoters can each hold a column of the same name.

### Functions on contact columns

`genomeblocks.contacts` holds two functions on plain columns. `observed_over_expected(value, distance)` divides each value by the value expected at its distance. For pairs on one chromosome that is a power law `C * distance ** -alpha` fitted to them, and for pairs on two chromosomes the mean of their values. A pair without a usable expectation gets 0. The fit needs 3 pairs at 2 distances, and a warning says when it cannot be made. `fit=True` also returns `alpha` and `C`.

```python
from genomeblocks.contacts import observed_over_expected, rank_cutoff

e = genome.edges("cre", "cre", "loops")
genome.column(("cre", "cre", "loops"), "oe", observed_over_expected(e["contact"], e["d"]))
genome.edges("cre", "cre", "loops").round(2)
# ->    cre  cre_2  score  n        d  contact  pixel    oe
# -> 0    0      2    8.0  1  40750.0     30.0   30.0  1.97
# -> 1    1      2    5.0  1  20750.0     20.0   20.0  1.20
# -> 2    1      3    3.0  1  40750.0      5.0    5.0  0.33
# -> 3    4      5    2.0  1  30050.0      8.0    8.0  0.50
cc.where("loops.oe > 1").rows()        # -> array([0, 1, 2])
```

`e1` and `p_klk3` are 40.75 kb apart and hold the most contacts, about twice what their distance predicts.

`rank_cutoff(values)` ranks the positive values from the highest and returns `(cutoff, order)`. `order` holds their positions in rank order, and the first `cutoff` of them lie beyond the ROSE inflection point of the ranked curve, the first point where its slope reaches 1: every value at or above the value there, so equal values are kept together whatever their order. `descending=False` ranks from the lowest, `slope=` sets another slope, and `ties="drop"` leaves out the equal values at the cut (`ties="split"` cuts them by their order).

```python
strength = genome.contact.sum().to_pandas()
cutoff, order = rank_cutoff(strength["loops_contact"])
strength["name"].to_numpy()[order[:cutoff]]
# -> array(['p_klk3', 'e1', 'e2'], dtype=object)
```

`p_klk3` and the two regions that loop to it stand out from the rest.

---

## One question, any assay
{: .sec-green }

A question names blocks, never file formats. A function over a genome therefore works on every genome that has blocks of those names.

```python
def variants_reaching(genome, gene):
    return genome.snps & (genome.cre & genome.genes[gene] @ genome.loops)

variants_reaching(genome, "KLK2").to_pandas()["id"].tolist()      # -> ['rs2']
```

Swap the peaks behind `cre`, or the loops behind `loops`, and the function is unchanged.

---

## When something is wrong
{: .sec-navy }

Errors name the fix.

| Situation | What the error says |
|---|---|
| a block name as a string, as in `genome.cre & "snps"` | the block to write, `genome.snps` |
| `>>`, the hop of earlier versions | that `@` joins and `&` keeps rows |
| two blocks that do not meet by themselves | how blocks meet, and the `relate` call to add |
| two tables that can meet by two key columns | the two columns, and `relate(..., by=)` |
| a block joined to itself without a pairs block | `genome.cre @ genome.loops @ genome.cre`, or `("cre", "cre", "loops")` for `edges` and `measure` |
| a third name in `measure` or `edges` that is not a pairs block | that the block is not a pairs block |
| `relate` on a relation that holds columns set or measured on it | the columns, and to declare a relation before columns are added to it |
| a pairs block tested as a block, as in `genome.cre & genome.loops` | the join to write, `genome.cre @ genome.loops @ b` |
| a pairs block filtered before a join | to filter the joined pairs instead |
| an unknown column in `where` | the columns of the block, or of the pairs |
| one `where` on columns of the pairs and of the block | to filter each in its own `where` |
| `count` or `sum` on rows of one block, or on a join left open | the join to write |
| reader options with data that is not a path | that the options belong to a file reader |
| a contact matrix measured on a loci block | to measure a relation of that block, `genome.measure((a, b, ...), ...)` |
| `measure(..., name=)` with a name the genome has (a block, another kept measurement, a column of the target) | what the name already is, before any file is read |
| a filtered join, or some rows of a block with `name=`, given to `measure` | to measure the whole relation or block, then filter with `where`, or to leave `name=` out |
| a handle used as rows, as in `genome.cre & genome.hic` | that a handle is read onto rows with `genome.measure` or `genome.profile` |
| an `.mcool` with several resolutions and no `resolution=` | the resolutions the file holds |
| read pairs measured without `flank=` | the rule an end follows, and that `flank=0` counts inside the rows only |
| an option of a contact matrix on read pairs, or the other way round | the options of the handle given |

See the [Genome API]({{ '/api/genome/' | relative_url }}) for every signature.

---
title: Cell
parent: User Guide
layout: default
nav_order: 1
permalink: /guide/cell/
---

# Cell
{: .no_toc }

A `Cell` holds the datasets of one cell type as named blocks, the relations between their rows, and answers questions as chains of six verbs.
{: .fs-5 .fw-300 }

## Table of contents
{: .no_toc .text-delta }

1. TOC
{:toc}

The examples run on the small files that the [Quickstart]({{ '/quickstart/' | relative_url }}#0-the-example-files) writes. Outputs follow `# ->`.

---

## The idea
{: .sec-green }

A question about regulation selects some elements, follows how they relate to elements of another dataset, and counts what it finds. A `Cell` writes that shape down directly.

- A **block** is one dataset under a name. Its rows are numbered, and the row number is the key.
- A **relation** is the set of row pairs of two blocks. It is declared once.
- A **chain** starts at a block and walks relations. It is the table of the rows it reaches, and each step is computed as it is written.

No verb knows which assay produced a block. A chain written for ATAC peaks works on ChIP peaks, and a chain written for HiChIP loops works on any other set of pairs.

---

## Blocks
{: .sec-green }

Read the files, then give each table a name.

```python
import pandas as pd
import genomeblocks as gb

cre   = gb.Loci.make("atac.narrowPeak", keep=["name", "signalValue"])
genes = gb.Genes.make("genes.gtf")
sites = gb.Loci.make("gwas.vcf", keep=["id", "P"])
cpgs  = gb.Loci.make("cpgs.bedGraph", keep=True)
loops = gb.Pairs.make("loops.bedpe")

cell = gb.Cell("LNCaP", genome="hg38")
cell["cre"]       = cre
cell["promoters"] = genes.promoters(1000)
cell["snps"]      = sites
cell["cpgs"]      = cpgs
cell["loops"]     = loops
cell["h3k27ac"]   = "h3k27ac.bw"
cell["hic"]       = "hic.cool"
cell.add("genes", pd.DataFrame(genes.genes).merge(pd.read_table("expression.tsv")), key="gene_name")

cell.blocks
# -> {'cre': 'intervals', 'promoters': 'intervals', 'snps': 'points', 'cpgs': 'points',
# ->  'loops': 'pairs', 'h3k27ac': 'signal', 'hic': 'contacts', 'genes': 'records'}
```

The kind of a block follows from what you set.

| Kind | Set it from | Rows |
|---|---|---|
| intervals | a `Loci` | one per distinct interval |
| points | a `Loci` whose rows are all one base long | one per site |
| records | a dict of columns, a DataFrame or a table of a `Genes` | one per record, with no position |
| pairs | a `Pairs` | one per pair of intervals |
| signal | a bigWig path, or a list of paths | none. It is measured on an interval block |
| contacts | a `.cool` or `.mcool` path | none. It is measured on a relation or on a pairs block |

A few rules keep a cell consistent.

- A block is set once. Relations and chains rest on its rows, so setting an existing name raises `ValueError`.
- `cell.add(name, data, key=...)` is the long form of `cell[name] = data`. The `key` names the column that `cell.genes["KLK3"]` looks a value up in.
- `cell.data(name)` returns the object that was stored.
- A `Genes` is not one block. Add its tables instead, which are `genes.genes` as records and `genes.promoters(r)` as intervals.
- A file path is read first. `Loci.make` reads BED, narrowPeak, bedGraph and VCF, `Pairs.make` reads BEDPE and `Genes.make` reads GTF and GFF3. Only a bigWig path and a `.cool` or `.mcool` path are set as they are.
- `genome` is a label. A block whose `Genome` carries another name is refused.

### Columns added through the cell

`cell.measure` reads a signal block over every row of an interval block and keeps the result as a column of that block. `cell.column` adds any array with one value per row. A contacts block is measured on pairs of rows instead, as [Contacts](#contacts) shows.

```python
cell.measure("cre", "h3k27ac", stat="mean")                        # column "h3k27ac"
cell.measure("cre", "h3k27ac", stat="max", name="h3k27ac_max")
cell.column("cre", "width", cre.lengths)

cell.cre.columns
# -> ['row', 'chrom', 'start', 'end', 'strand', 'name', 'signalValue', 'h3k27ac', 'h3k27ac_max', 'width']
cre.columns
# -> ['chrom', 'start', 'end', 'strand', 'name', 'signalValue']
```

A name the block already has raises. Replacing a column is said with `overwrite=True`.

```python
try:
    cell.column("cre", "width", cre.lengths // 2)
except ValueError as error:
    print(error)
# -> column 'width' of block 'cre' exists; pass overwrite=True to replace it. Chains written before keep their rows, which were chosen on the old values

wide = cell.cre.where("width >= 600")
len(wide)                                                          # -> 4
cell.column("cre", "width", cre.lengths // 2, overwrite=True)
len(wide), len(cell.cre.where("width >= 600"))                    # -> (4, 0)
cell.column("cre", "width", cre.lengths, overwrite=True)
```

A chain written before the replacement keeps its rows. They were chosen on the old values, and its table now shows the new ones. `cell.measure` follows the same rule and checks the name before it reads a file.

The stored table follows the same rule. Once `cre` is a block, `cre["signalValue"] = values` raises and names `cell.column("cre", "signalValue", values, overwrite=True)`. A new column can still be added to the table, and `cre.copy()` gives a table that is free of the cell.

The columns live in the cell. The stored `Loci` is not changed. `stat` is `mean`, `min`, `max`, `sum`, `std` or `coverage` over the bases of each row, and a row without data gets NaN. Several bigWig paths in one signal block are averaged.

---

## Relations
{: .sec-purple }

`cell.relate(a, b, ...)` takes two block names and exactly one of `by`, `on` and `rows`.

```python
cell.relate("snps", "cre", by="overlap")
cell.relate("cpgs", "promoters", by="overlap")
cell.relate("cre", "promoters", by="overlap")
cell.relate("cre", "promoters", by="loops")
cell.relate("cre", "cre", by="loops")
cell.relate("genes", "promoters", rows="tss")

eqtl = pd.DataFrame({"id": ["rs1", "rs2", "rs2"], "gene_name": ["KLK3", "KLK2", "KLK4"], "beta": [0.4, -0.2, 0.1]})
cell["eqtl"] = eqtl
cell.relate("eqtl", "snps", on="id")
cell.relate("eqtl", "genes", on="gene_name")
```

| Argument | The rows it relates | Name of the relation |
|---|---|---|
| `by="overlap"` | rows of two interval blocks that share a base | `"overlap"` |
| `by="loops"` | a row of `a` and a row of `b` joined by a pair of the pairs block `loops`. One end of the pair overlaps each row. With `r=`, the row overlaps the window of `r` bases on each side of the end's midpoint instead | the pairs block |
| `on="id"` | rows with the same value in a column both blocks hold | the column |
| `rows="tss"` | a column of one block holds row numbers of the other, with `-1` for none | the column |

### Relations as strings

`relate` also takes relations written as strings, several in one call. `&` is overlap, `>` goes through the pairs block named after `@`, and `~` is the column named after `@`.

```python
again = gb.Cell("LNCaP", genome="hg38")
for name in ("cre", "promoters", "snps", "cpgs", "loops"):
    again[name] = cell.data(name)
again.add("genes", cell.data("genes"), key="gene_name")
again["eqtl"] = eqtl

again.relate("snps & cre", "cpgs & promoters", "cre & promoters",
             "cre > promoters @ loops", "cre > cre @ loops",
             "genes ~ promoters @ tss", "eqtl ~ snps @ id", "eqtl ~ genes @ gene_name")
again.relations == cell.relations      # -> True
```

| String | Keyword form |
|---|---|
| `"snps & cre"` | `relate("snps", "cre", by="overlap")` |
| `"cre > promoters @ loops"` | `relate("cre", "promoters", by="loops")` |
| `"eqtl ~ snps @ id"` | `relate("eqtl", "snps", on="id")`, because both blocks hold `id` |
| `"genes ~ promoters @ tss"` | `relate("genes", "promoters", rows="tss")`, because only `genes` holds `tss` |

A call declares all of its relations or none. If one string is wrong, the cell is left as it was. `r=` applies to every `>` relation of the call. A block name cannot hold a space or any of `@ > ~ & |`, since those write a relation.

What to know about relations.

- A relation is walked in both directions. `cell.snps.to("cre")` and `cell.cre.to("snps")` use the same one.
- A relation through a pairs block carries edge columns. Each numeric column of the pairs is summed over the pairs that join two rows, `n` counts them and `d` is the distance between the midpoints of the two rows. A chain reads them as `"loops.score"`, `"loops.n"` and `"loops.d"`.
- A block is related to itself only through a pairs block. `cell.relate("cre", "cre", by="loops")` links regions that a loop joins, and a region is never linked to itself.
- Two blocks may be related in more than one way. `cre` and `promoters` are related by overlap and by loops above, so a hop between them names one, with `@` or with `via=`.
- A relation is computed the first time a chain uses it, and then kept.

```python
cell.relations
# -> [('snps', 'cre', 'overlap'), ('cpgs', 'promoters', 'overlap'), ('cre', 'promoters', 'overlap'),
# ->  ('cre', 'promoters', 'loops'), ('cre', 'cre', 'loops'), ('genes', 'promoters', 'tss'),
# ->  ('eqtl', 'snps', 'id'), ('eqtl', 'genes', 'gene_name')]
```

---

## The six verbs
{: .sec-navy }

Every verb returns a new chain and computes its rows as it is written. A wrong block, relation or column name raises on the line that names it.

### Start at a block

`cell["cre"]` and `cell.cre` both start a chain that holds every row of the block. Printing a chain shows its route, then the rows it selects.

```python
cell.snps.to("cre")
# -> Chain(LNCaP: snps -overlap-> cre)
# -> 3 rows of cre
# ->  row chrom  start    end strand name  signalValue  h3k27ac  h3k27ac_max  width
# ->    0 chr19  11000  11600      .   e1         12.0     14.0         14.0    600
# ->    1 chr19  31000  31600      .   e2         25.0     22.0         22.0    600
# ->    4 chr19 121000 121500      .   e3          6.0      1.5          1.5    500
```

### Filter with `where`

`where` takes an expression over the columns of the block. An interval block also has `chrom`, `start`, `end`, `strand` and `length`.

```python
cell.cre.where("h3k27ac > 15 and start < 60_000").rows()      # -> array([1, 2])
cell.cre.where("chrom == 'chr19' and length > 600").rows()    # -> array([2])
cell.cre.where(name="e2").rows()                              # -> array([1])     a keyword tests equality
cell.cre.where(name=["e1", "e3"]).rows()                      # -> array([0, 4])  a list tests membership
cell.genes["KLK3"].rows()                                     # -> array([0])     the key column
cell.genes[["KLK3", "KLK4"]].rows()                           # -> array([0, 2])
```

### Hop with `to`

`to` moves to the rows of a related block that are linked to the current rows.

```python
cell.snps.to("cre").rows()                                       # -> array([0, 1, 4])
cell.cre.to("snps").rows()                                       # -> array([0, 1, 3])
cell.cre.where(name="e2").to("promoters", via="loops").rows()    # -> array([0, 1])
```

`to`, `having` and `lacking` also take `where=`, a condition on the edges of the hop. [Contacts](#contacts) shows it on edge columns.

`>>` is a short spelling. It takes a block name or another chain. With a chain it hops to that chain's block and keeps only its rows.

`@` names the relation of a hop. `cell.promoters @ "loops"` is the promoters reached through the loops, and it reads after `>>` without brackets because `@` binds tighter.

```python
(cell.snps >> cell.cre >> cell.promoters @ "loops" >> cell.genes).rows()                    # -> array([0, 1])
(cell.snps >> cell.cre >> cell.promoters @ "loops" >> cell.genes["KLK2"]).rows("snps")      # -> array([1])
(cell.cre.where(name="e2") >> cell.promoters @ "overlap").rows()                            # -> array([], dtype=int64)
```

The same hop has three other spellings. All four give the same rows.

```python
e2 = cell.cre.where(name="e2")
(e2 >> cell.promoters @ "loops").rows()          # -> array([0, 1])
(e2 >> "promoters @ loops").rows()               # -> array([0, 1])   the name and the relation in one string
(e2 >> ("promoters", "loops")).rows()            # -> array([0, 1])   a (block, via) tuple
e2.to("promoters", via="loops").rows()           # -> array([0, 1])
```

### Test for a link with `having` and `lacking`

`having` keeps the rows that are linked to a related block. `lacking` keeps the rows that are not. The chain does not move.

```python
cell.cre.having("snps").rows()                                   # -> array([0, 1, 4])
cell.cre.having(cell.snps.where("P < 5e-8")).rows()              # -> array([0, 1])   linked to rows of a chain
cell.promoters.lacking("cre", via="loops").rows()                # -> array([2])
cell.promoters.lacking(cell.cre @ "loops").rows()                # -> array([2])      the same, with @
```

### Aggregate with `count` and `sum`

An aggregate answers a question per row of an earlier block of the route. By default that is the block the chain started at. The result is a chain that stands on that block and carries a new column.

```python
per_gene = cell.genes.to("promoters").to("cre", via="loops")

per_gene.count().to_pandas()[["gene_name", "count"]]
# ->   gene_name  count
# -> 0      KLK3      2
# -> 1      KLK2      1
# -> 2      KLK4      0
```

`sum` adds a column over the distinct rows each starting row reaches. The column is one of three things.

```python
per_gene.sum("h3k27ac").to_pandas()[["gene_name", "h3k27ac"]]                    # a column of the current block
# ->   gene_name  h3k27ac
# -> 0      KLK3     36.0
# -> 1      KLK2     22.0
# -> 2      KLK4      0.0

per_gene.sum("loops.score", name="contact").to_pandas()[["gene_name", "contact"]]    # an edge column of a hop
# ->   gene_name  contact
# -> 0      KLK3     13.0
# -> 1      KLK2      3.0
# -> 2      KLK4      0.0

per_gene.to("snps").sum("cre.h3k27ac").to_pandas()[["gene_name", "cre_h3k27ac"]]     # a column of an earlier block
# ->   gene_name  cre_h3k27ac
# -> 0      KLK3         36.0
# -> 1      KLK2         22.0
# -> 2      KLK4          0.0
```

Each row and each edge counts once per starting row, however many routes lead to it. `by=` names another block of the route to aggregate on, and `name=` names the column.

```python
route = cell.snps.to("cre").to("promoters", via="loops").to("genes")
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

cell.cre.to("cre").sum("loops.score").top(2).to_pandas()[["name", "loops_score"]]
# ->      name  loops_score
# -> 0  p_klk3         13.0
# -> 1      e1          8.0
```

### Combine sets with `&`, `-`, `|` and `^`

Two chains on the same block combine as sets of rows. `a & b` is `a.both(b)`, `a - b` is `a.minus(b)` and `a | b` is `a.either(b)`. `a ^ b` keeps the rows of either chain that the other does not select.

```python
strong   = cell.cre.where("h3k27ac > 15")
with_snp = cell.cre.having("snps")

(strong & with_snp).rows()        # -> array([1])
(strong - with_snp).rows()        # -> array([2, 3])
(strong | with_snp).rows()        # -> array([0, 1, 2, 3, 4])
(strong ^ with_snp).rows()        # -> array([0, 2, 3, 4])
```

Two chains on different tables compare by overlap when both are interval blocks, and by key when both are records. No relation has to be declared for it. That holds for two blocks of one cell and for two cells.

`&` and `-` also test a relation. A chain marked with `@` on the right names it, so the same two operators cover overlap and loops. `a & b @ "loops"` is `a.having(b @ "loops")` and `a - b @ "loops"` is `a.lacking(b @ "loops")`.

```python
(cell.promoters & cell.cre @ "loops").rows()                         # -> array([0, 1])   promoters that loop to a region
(cell.promoters - cell.cre @ "loops").rows()                         # -> array([2])
(cell.cre - cell.promoters & cell.promoters @ "loops").rows()        # -> array([0, 1])   off every promoter, looped to one
```

`|` and `^` join rows and raise on a chain marked with `@`.

```python
(cell.cre & cell.promoters).to_pandas()["name"].tolist()     # -> ['p_klk3', 'p_klk2']   regions in a promoter window

vcap = gb.Cell("VCaP", genome="hg38")
vcap["cre"] = gb.Loci.from_records([("chr19", 11_200, 11_900), ("chr19", 51_800, 52_300), ("chr19", 180_000, 180_500)])

(cell.cre - vcap.cre).to_pandas()["name"].tolist()       # -> ['e2', 'p_klk2', 'e3', 'e4']   open here only
(cell.cre & vcap.cre).to_pandas()["name"].tolist()       # -> ['e1', 'p_klk3']
len(cell.cre | vcap.cre)                                 # -> 7   every region here, then the VCaP ones that match none
```

Cells whose `genome` labels differ are not combined.

### Tables that are not blocks

A `Loci` that is not a block of the cell can stand where a chain stands. The cell holds what several questions share, and a table for a single test is passed in directly.

```python
ar = gb.Loci.from_records([("chr19", 11_100, 11_300), ("chr19", 121_200, 121_400)])    # two sites, read from anywhere

(cell.cre & ar).to_pandas()["name"].tolist()        # -> ['e1', 'e3']   regions that overlap a site
(cell.cre - ar).to_pandas()["name"].tolist()        # -> ['e2', 'p_klk3', 'p_klk2', 'e4']
cell.cre.having(ar).rows()                          # -> array([0, 4])   the same test as a method
```

`&`, `-`, `having` and `lacking` test overlap with the table. `ar @ "loops"` tests the rows that a pair of the pairs block `loops` joins to the table, and `ar @ ("loops", "d < 1e6")` filters those edges.

```python
(cell.promoters & ar @ "loops").rows()                                                    # -> array([0])
((cell.promoters & ar @ "loops") >> cell.genes).to_pandas()["gene_name"].tolist()         # -> ['KLK3']
```

A hop can land on the table. It is called `loci` on the route.

```python
cell.promoters >> ar @ "loops"
# -> Chain(LNCaP: promoters -loops-> loci)
# -> 1 row of loci
# ->  row chrom  start   end strand
# ->    0 chr19  11100 11300      .
```

What to know about a table that is not a block.

- It must be on the genome of the cell. A table whose `Genome` carries another name raises `ValueError`, and so does another naming style of the chromosomes.
- The result is a chain of the cell. It hops along the declared relations and combines with other chains.
- `|` and `^` make the union of the two tables, as they do for two cells.
- Nothing is added to the cell.

Declaring is the encouraged way. A declared relation is built once and every chain reuses it, while a table that is passed in is matched again each time the expression is written. A declared block also has a name, which `collect`, `to_pandas(at=)` and `sum("block.column")` use. Declare what several questions share, and pass in a table for a single test or a last hop.

---

## The table of a chain
{: .sec-navy }

| Call | Returns |
|---|---|
| `chain`, `print(chain)` | the route, the number of rows and the rows |
| `chain.to_pandas(at=None)` | the selected rows of one block of the route as a DataFrame with `row`, the block's columns and the aggregate columns |
| `len(chain)`, `chain.shape`, `chain.columns`, `chain.head(n)`, `chain.tail(n)` | what a DataFrame of those rows gives |
| `chain.to_polars()`, `chain.to_arrow()`, `pl.DataFrame(chain)`, `pa.table(chain)` | the same table in polars or Arrow |
| `chain.rows(at=None)` | the selected row numbers at one block of the route |
| `chain.collect()` | every complete route, one row per route, with every block walked |
| `chain.collect("snps", "genes")` | each combination of rows of the named blocks, once |
| `chain.collect(snps="id", cre=["chrom", "start", "end"])` | the same, with the columns of each block chosen |

A chain is the rows of the block it stands on, each once. `collect` is the one call that returns more than one block.

A chain is a value. It holds the rows it had when it was written. When the cell gains a column later, a chain written before can filter on it. A column is replaced only with `overwrite=True`. A chain written before the replacement keeps its rows, and a chain written after sees the new column. The values that a table shows are the cell's own, read when the table is made.

A chain is not a sequence of rows, so `iter(chain)` raises `TypeError`. `chain[value]` looks a value up in the key column.

A row is selected when it lies on a complete route. Filtering at the end of a chain therefore narrows every earlier block.

```python
q = (cell.snps.where("P < 5e-8")
         .to("cre")
         .to("promoters", via="loops")
         .to("genes").where("tpm > 1"))

q.rows()                                   # -> array([0, 1])   genes
q.rows("cre")                              # -> array([0, 1])   regions on a complete route
q.to_pandas(at="cre")["name"].tolist()     # -> ['e1', 'e2']
```

`collect` lists the routes. Each block of the route gives a column of row numbers, a block with a key gives `block.key`, and a hop through pairs gives its edge columns after the block it leaves.

```python
q.collect()
# ->    snps  cre  loops.score  loops.n  loops.d  promoters  genes genes.gene_name
# -> 0     0    0          8.0        1  40700.0          0      0            KLK3
# -> 1     1    1          5.0        1  20700.0          0      0            KLK3
# -> 2     1    1          3.0        1  40700.0          1      1            KLK2
```

Naming blocks keeps those blocks, and each combination of their rows comes once. Blocks that are not next to each other on the route are joined through the rows between them. The edge columns of a hop come only when both of its blocks are in the table.

```python
q.collect("snps", "genes")
# ->    snps  genes genes.gene_name
# -> 0     0      0            KLK3
# -> 1     1      0            KLK3
# -> 2     1      1            KLK2
```

A keyword names a block and chooses its columns. The two forms mix, and the table reads along the route whatever the order the blocks are named in.

```python
q.collect("promoters", "genes", snps="id", cre="name")
# ->    snps snps.id  cre cre.name  loops.score  loops.n  loops.d  promoters  genes genes.gene_name
# -> 0     0     rs1    0       e1          8.0        1  40700.0          0      0            KLK3
# -> 1     1     rs2    1       e2          5.0        1  20700.0          0      0            KLK3
# -> 2     1     rs2    1       e2          3.0        1  40700.0          1      1            KLK2
```

A block met twice on a route is named `name_2` the second time.

```python
(cell.cre.having("snps") >> cell.cre.where("h3k27ac > 15")).collect(cre="name", cre_2="name")
# ->    cre cre.name  loops.score  loops.n  loops.d  cre_2 cre_2.name
# -> 0    0       e1          8.0        1  40750.0      2     p_klk3
# -> 1    1       e2          5.0        1  20750.0      2     p_klk3
# -> 2    1       e2          3.0        1  40750.0      3     p_klk2
```

Routes are a DataFrame, so a condition between two ends of a route is one more line of pandas. This keeps the eQTL records whose variant sits in a region that loops to a promoter of the same gene.

```python
t = (cell.eqtl >> "snps" >> "cre" >> "promoters @ loops" >> "genes").collect("genes", eqtl=["id", "gene_name"])
t[t["eqtl.gene_name"] == t["genes.gene_name"]]
# ->    eqtl eqtl.id eqtl.gene_name  genes genes.gene_name
# -> 0     0     rs1           KLK3      0            KLK3
# -> 2     1     rs2           KLK2      1            KLK2
```

---

## Contacts
{: .sec-purple }

A contact matrix gives a value to a pair of positions. In a cell it is a block without rows, like signal. `cell.measure` reads it onto pairs of rows, either the edges of a relation or the pairs of a pairs block.

### The contacts block

A `.cool` or `.mcool` path set in a cell is a contacts block. The file is opened when it is measured. An `.mcool` holds one matrix per resolution, and `"file.mcool::resolutions/5000"` names one group of it. The quickstart's `hic.cool` is a 5 kb matrix with one pixel at each loop.

```python
cell.blocks["hic"]                                   # -> 'contacts'
```

### Measure on a relation

`cell.measure((a, b), contacts)` gives one value per edge of the relation and keeps it as an edge column, named after the contacts block. `(a, b, via)` names the relation when the two blocks have more than one.

```python
cell.measure(("cre", "cre"), "hic", resolution=5000)
cell.measure(("cre", "promoters", "loops"), "hic", resolution=5000)

cell.edges("cre", "cre")
# ->    cre  cre_2  score  n        d   hic
# -> 0    0      2    8.0  1  40750.0  30.0
# -> 1    1      2    5.0  1  20750.0  20.0
# -> 2    1      3    3.0  1  40750.0   5.0
# -> 3    4      5    2.0  1  30050.0   8.0
```

The value of an edge is one pixel of the matrix. Its row is the bin of one row's midpoint and its column the bin of the other's. It is the count the file stores there, and 0 where the file stores no pixel.

| Argument | Effect |
|---|---|
| `resolution` | picks the matrix of an `.mcool`. It may be left out for a file with one resolution |
| `balance=True` | multiplies the count by the `weight` of the two bins. A string names another column of the bin table. A bin without a valid weight gives NaN |
| `share=True` | divides each pixel equally among the edges that fall in it, and gives 0 to an edge whose two rows fall in one bin. Summed over the edges, each pixel then counts once |
| `name` | names the column. The default is the name of the contacts block |

A row on a chromosome the file lacks gives NaN, with one warning that counts the edges. Chromosome names in another style than the file's raise `ValueError`.

The edge column is summed and listed like any other. This sums the contacts of the loops that reach each gene.

```python
per_gene.sum("loops.hic").to_pandas()[["gene_name", "loops_hic"]]
# ->   gene_name  loops_hic
# -> 0      KLK3       50.0
# -> 1      KLK2        5.0
# -> 2      KLK4        0.0
```

### Measure on a pairs block

On a pairs block, contacts give a column of that block. Each pair reads the pixel of the midpoints of its two ends.

```python
cell.measure("loops", "hic", resolution=5000)
cell.loops.where("hic >= 10").to_pandas()[["name", "score", "hic"]]
# ->   name  score   hic
# -> 0   l1    8.0  30.0
# -> 1   l2    5.0  20.0
```

### Edge columns

A relation through a pairs block carries three kinds of edge columns. `cell.measure` and `cell.column` add more.

| Column | Value per edge |
|---|---|
| each numeric column of the pairs, such as `score` | the sum over the pairs that join the two rows |
| `n` | the number of those pairs |
| `d` | the distance between the midpoints of the two rows, `inf` when they lie on two chromosomes |

### Filter on edges

`to`, `having` and `lacking` take `where=`, an expression over the edge columns. Only the edges for which it holds are walked or counted. In a `>>` step it is the third item of the tuple.

```python
cell.cre.to("cre", where="d < 35_000").rows()                       # -> array([1, 2, 4, 5])
cell.cre.having("cre", where="hic >= 10").rows()                    # -> array([0, 1, 2])
cell.cre.lacking("cre", where="hic >= 10").rows()                   # -> array([3, 4, 5])
(cell.cre.where(name="e2") >> ("cre", "loops", "d < 35_000 and hic >= 10")).rows()   # -> array([2])
```

`d == inf` keeps the edges between two chromosomes. The toy locus has none.

```python
cell.cre.to("cre", where="d == inf").rows()                         # -> array([], dtype=int64)
```

### The anchor window

A row meets an end of a pair when it overlaps the end's interval. With `r=` it meets the end when it overlaps the window of `r` bases on each side of the end's midpoint. That suits pairs whose ends are bins of a fixed size, or single bases.

```python
narrow = gb.Cell("LNCaP", genome="hg38")
narrow["cre"], narrow["loops"] = cre, loops
narrow.relate("cre", "cre", by="loops", r=1000)
narrow.edges("cre", "cre")
# ->    cre  cre_2  score  n        d
# -> 0    0      2    8.0  1  40750.0
# -> 1    1      2    5.0  1  20750.0
# -> 2    1      3    3.0  1  40750.0
```

The edge of `e3` and `e4` is gone. The window of the loop end near `e3` is 121,500 to 123,500, and `e3` ends at 121,500, so the two no longer overlap.

### A relation as a table and a matrix

`cell.edges(a, b, via=None)` is the relation as a DataFrame with one row per edge. The two row columns are named after the blocks. A block related to itself gives `cre` and `cre_2`, the lower row first, then the edge columns. `cell.matrix(a, b, via=None, weight=None)` is the relation as a scipy CSR matrix over the rows of `a` and `b`. It holds 1 for every edge, or the edge column `weight`, and a block related to itself gives a symmetric matrix.

```python
m = cell.matrix("cre", "cre", weight="hic")
m.shape, m.nnz                        # -> ((6, 6), 8)
m.toarray()[2]                        # -> array([30., 20.,  0.,  0.,  0.,  0.])
```

`cell.column((a, b), name, values)` sets an edge column. `values` holds one value per edge, in the order of `cell.edges`. A name the relation already has raises unless `overwrite=True` is passed. Two relations can each hold a column of the same name.

### Functions on contact columns

`genomeblocks.contacts` holds two functions on plain columns. `observed_over_expected(value, distance)` divides each value by the value expected at its distance. For edges on one chromosome that is a power law `C * distance ** -alpha` fitted to them, and for edges between two chromosomes the mean of their values. An edge without a usable expectation gets 0. The fit needs 3 edges at 2 distances, and a warning says when it cannot be made. `fit=True` also returns `alpha` and `C`.

```python
from genomeblocks.contacts import observed_over_expected, knee

e = cell.edges("cre", "cre")
cell.column(("cre", "cre"), "oe", observed_over_expected(e["hic"], e["d"]))
cell.edges("cre", "cre").round(2)
# ->    cre  cre_2  score  n        d   hic    oe
# -> 0    0      2    8.0  1  40750.0  30.0  1.97
# -> 1    1      2    5.0  1  20750.0  20.0  1.20
# -> 2    1      3    3.0  1  40750.0   5.0  0.33
# -> 3    4      5    2.0  1  30050.0   8.0  0.50
cell.cre.to("cre", where="oe > 1").rows()        # -> array([0, 1, 2])
```

`e1` and `p_klk3` are 40.75 kb apart and hold the most contacts, about twice what their distance predicts.

`knee(values)` ranks the positive values from the highest and returns `(cutoff, order)`. `order` holds their positions in rank order, and the first `cutoff` of them lie beyond the knee of the ranked curve. `descending=False` ranks from the lowest.

```python
strength = cell.cre.to("cre").sum("loops.hic").to_pandas()
cutoff, order = knee(strength["loops_hic"])
strength["name"].to_numpy()[order[:cutoff]]
# -> array(['p_klk3', 'e1', 'e2'], dtype=object)
```

`p_klk3` and the two regions that loop to it stand out from the rest.

---

## One chain, any assay
{: .sec-green }

A chain names blocks and relations, never file formats. A function over a cell therefore works on every cell that has blocks of those names.

```python
def variants_reaching(cell, gene):
    return cell.genes[gene].to("promoters").to("cre", via="loops").to("snps")

variants_reaching(cell, "KLK2").to_pandas()["id"].tolist()      # -> ['rs2']
```

Swap the peaks behind `cre`, or the loops behind `loops`, and the function is unchanged.

---

## When something is wrong
{: .sec-navy }

Errors name the fix.

| Situation | What the error says |
|---|---|
| two blocks related in more than one way, and no `via=` | the names `via=` takes |
| a hop between unrelated blocks | what the block is related to, and the `relate` call to add |
| an unknown column in `where` | the columns of the block |
| a path string set as a block | the reader for that file type |
| a table with `chrom`, `start` and `end` related by overlap as records | `Loci.from_frame` |
| `by=`, `on=` and `rows=` given together, or none | that exactly one is needed |
| an unknown column in an edge filter | the edge columns of the relation |
| a contacts block measured on an interval block | to name a relation, `cell.measure((a, b), ...)` |
| an `.mcool` with several resolutions and no `resolution=` | the resolutions the file holds |

See the [Cell API]({{ '/api/cell/' | relative_url }}) for every signature.

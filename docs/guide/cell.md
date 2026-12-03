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
- A **chain** starts at a block and walks relations. It is a plan that runs when you ask for a result.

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
cell.add("genes", pd.DataFrame(genes.genes).merge(pd.read_table("expression.tsv")), key="gene_name")

cell.blocks
# -> {'cre': 'intervals', 'promoters': 'intervals', 'snps': 'points', 'cpgs': 'points',
# ->  'loops': 'pairs', 'h3k27ac': 'signal', 'genes': 'records'}
```

The kind of a block follows from what you set.

| Kind | Set it from | Rows |
|---|---|---|
| intervals | a `Loci` | one per distinct interval |
| points | a `Loci` whose rows are all one base long | one per site |
| records | a dict of columns, a DataFrame or a table of a `Genes` | one per record, with no position |
| pairs | a `Pairs` | one per pair of intervals |
| signal | a bigWig path, or a list of paths | none. It is measured on an interval block |

A few rules keep a cell consistent.

- A block is set once. Relations and chains rest on its rows, so setting an existing name raises `ValueError`.
- `cell.add(name, data, key=...)` is the long form of `cell[name] = data`. The `key` names the column that `cell.genes["KLK3"]` looks a value up in.
- `cell.data(name)` returns the object that was stored.
- A `Genes` is not one block. Add its tables instead, which are `genes.genes` as records and `genes.promoters(r)` as intervals.
- A file path is read first. `Loci.make` reads BED, narrowPeak, bedGraph and VCF, `Pairs.make` reads BEDPE and `Genes.make` reads GTF and GFF3. Only a bigWig path is set as it is.
- `genome` is a label. A block whose `Genome` carries another name is refused.

### Columns added through the cell

`cell.measure` reads a signal block over every row of an interval block and keeps the result as a column of that block. `cell.column` adds any array with one value per row.

```python
cell.measure("cre", "h3k27ac", stat="mean")                        # column "h3k27ac"
cell.measure("cre", "h3k27ac", stat="max", name="h3k27ac_max")
cell.column("cre", "width", cre.lengths)

list(cell.cre.collect().columns)
# -> ['row', 'chrom', 'start', 'end', 'strand', 'name', 'signalValue', 'h3k27ac', 'h3k27ac_max', 'width']
cre.columns
# -> ['chrom', 'start', 'end', 'strand', 'name', 'signalValue']
```

The columns live in the cell. The stored `Loci` is not changed. `stat` is `mean`, `min`, `max`, `sum`, `std` or `coverage` over the bases of each row, and a row without data gets NaN. Several bigWig paths in one signal block are averaged.

---

## Relations
{: .sec-purple }

`cell.relate(a, b, ...)` takes exactly one of `by`, `on` and `rows`.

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
| `by="loops"` | a row of `a` and a row of `b` joined by a pair of the pairs block `loops`. One end of the pair overlaps each row | the pairs block |
| `on="id"` | rows with the same value in a column both blocks hold | the column |
| `rows="tss"` | a column of one block holds row numbers of the other, with `-1` for none | the column |

What to know about relations.

- A relation is walked in both directions. `cell.snps.to("cre")` and `cell.cre.to("snps")` use the same one.
- A relation through a pairs block carries edge columns. Each numeric column of the pairs is summed over the pairs that join two rows, and `n` counts them. A chain reads them as `"loops.score"` and `"loops.n"`.
- A block is related to itself only through a pairs block. `cell.relate("cre", "cre", by="loops")` links regions that a loop joins, and a region is never linked to itself.
- Two blocks may be related in more than one way. `cre` and `promoters` are related by overlap and by loops above, so a hop between them names one with `via=`.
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

Every verb returns a new chain and computes nothing. `rows`, `collect` and `paths` run the chain.

### Start at a block

`cell["cre"]` and `cell.cre` both start a chain that holds every row of the block.

```python
cell.snps.to("cre")
# -> Chain(LNCaP: snps -overlap-> cre)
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

`>>` is a short spelling. It takes a block name, a `(block, via)` tuple, or another chain. With a chain it hops to that chain's block and keeps only its rows.

```python
(cell.snps >> "cre" >> ("promoters", "loops") >> "genes").rows()                     # -> array([0, 1])
(cell.snps >> "cre" >> ("promoters", "loops") >> cell.genes["KLK2"]).rows("snps")    # -> array([1])
```

`cell.path` writes the same route as a list of blocks.

```python
cell.path("snps", "cre", ("promoters", "loops"), "genes").where(gene_name="KLK2").rows("snps")
# -> array([1])
```

### Test for a link with `having` and `lacking`

`having` keeps the rows that are linked to a related block. `lacking` keeps the rows that are not. The chain does not move.

```python
cell.cre.having("snps").rows()                                   # -> array([0, 1, 4])
cell.cre.having(cell.snps.where("P < 5e-8")).rows()              # -> array([0, 1])   linked to rows of a chain
cell.promoters.lacking("cre", via="loops").rows()                # -> array([2])
```

### Aggregate with `count` and `sum`

An aggregate answers a question per row of an earlier block of the route. By default that is the block the chain started at. The result is a chain that stands on that block and carries a new column.

```python
per_gene = cell.genes.to("promoters").to("cre", via="loops")

per_gene.count().collect()[["gene_name", "count"]]
# ->   gene_name  count
# -> 0      KLK3      2
# -> 1      KLK2      1
# -> 2      KLK4      0
```

`sum` adds a column over the distinct rows each starting row reaches. The column is one of three things.

```python
per_gene.sum("h3k27ac").collect()[["gene_name", "h3k27ac"]]                    # a column of the current block
# ->   gene_name  h3k27ac
# -> 0      KLK3     36.0
# -> 1      KLK2     22.0
# -> 2      KLK4      0.0

per_gene.sum("loops.score", name="contact").collect()[["gene_name", "contact"]]    # an edge column of a hop
# ->   gene_name  contact
# -> 0      KLK3     13.0
# -> 1      KLK2      3.0
# -> 2      KLK4      0.0

per_gene.to("snps").sum("cre.h3k27ac").collect()[["gene_name", "cre_h3k27ac"]]     # a column of an earlier block
# ->   gene_name  cre_h3k27ac
# -> 0      KLK3         36.0
# -> 1      KLK2         22.0
# -> 2      KLK4          0.0
```

Each row and each edge counts once per starting row, however many routes lead to it. `by=` names another block of the route to aggregate on, and `name=` names the column.

```python
route = cell.snps.to("cre").to("promoters", via="loops").to("genes")
route.count(by="cre", name="n_genes").collect()[["name", "n_genes"]]
# ->   name  n_genes
# -> 0   e1        1
# -> 1   e2        2
# -> 2   e3        0
```

The new column behaves like any other. `where` filters on it, and `top` keeps the highest rows.

```python
per_gene.count().where("count >= 2").collect()[["gene_name", "count"]]
# ->   gene_name  count
# -> 0      KLK3      2

cell.cre.to("cre").sum("loops.score").top(2).collect()[["name", "loops_score"]]
# ->      name  loops_score
# -> 0  p_klk3         13.0
# -> 1      e1          8.0
```

### Combine sets with `both`, `minus` and `either`

Two chains on the same block combine as sets of rows.

```python
strong   = cell.cre.where("h3k27ac > 15")
with_snp = cell.cre.having("snps")

strong.both(with_snp).rows()        # -> array([1])
strong.minus(with_snp).rows()       # -> array([2, 3])
strong.either(with_snp).rows()      # -> array([0, 1, 2, 3, 4])
```

Two chains on different tables compare by overlap when both are interval blocks, and by key when both are records. That is how two cells are compared.

```python
vcap = gb.Cell("VCaP", genome="hg38")
vcap["cre"] = gb.Loci.from_records([("chr19", 11_200, 11_900), ("chr19", 51_800, 52_300), ("chr19", 180_000, 180_500)])

cell.cre.minus(vcap.cre).collect()["name"].tolist()       # -> ['e2', 'p_klk2', 'e3', 'e4']   open here only
cell.cre.both(vcap.cre).collect()["name"].tolist()        # -> ['e1', 'p_klk3']
len(cell.cre.either(vcap.cre).rows())                     # -> 7   every region here, then the VCaP ones that match none
```

Cells whose `genome` labels differ are not combined.

---

## Running a chain
{: .sec-navy }

| Call | Returns |
|---|---|
| `chain.rows(at=None)` | the selected row numbers at one block of the route |
| `chain.collect(at=None)` | those rows as a DataFrame with `row`, the block's columns and the aggregate columns |
| `chain.paths(cols=None)` | every complete route, one row per route |

A row is selected when it lies on a complete route. Filtering at the end of a chain therefore narrows every earlier block.

```python
q = (cell.snps.where("P < 5e-8")
         .to("cre")
         .to("promoters", via="loops")
         .to("genes").where("tpm > 1"))

q.rows()                                   # -> array([0, 1])   genes
q.rows("cre")                              # -> array([0, 1])   regions on a complete route
q.collect("cre")["name"].tolist()          # -> ['e1', 'e2']
```

`paths` lists the routes. Each block of the route gives a column of row numbers, a block with a key gives `block.key`, a hop through pairs gives its edge columns, and `cols=` asks for more.

```python
q.paths(cols={"snps": ["id"], "cre": ["name"]})
# ->    snps snps.id  cre cre.name  loops.score  loops.n  promoters  genes genes.gene_name
# -> 0     0     rs1    0       e1          8.0        1          0      0            KLK3
# -> 1     1     rs2    1       e2          5.0        1          0      0            KLK3
# -> 2     1     rs2    1       e2          3.0        1          1      1            KLK2
```

A block met twice on a route is named `name_2` the second time.

```python
(cell.cre.having("snps") >> cell.cre.where("h3k27ac > 15")).paths(cols={"cre": ["name"], "cre_2": ["name"]})
# ->    cre cre.name  loops.score  loops.n  cre_2 cre_2.name
# -> 0    0       e1          8.0        1      2     p_klk3
# -> 1    1       e2          5.0        1      2     p_klk3
# -> 2    1       e2          3.0        1      3     p_klk2
```

Routes are a DataFrame, so a condition between two ends of a route is one more line of pandas. This keeps the eQTL records whose variant sits in a region that loops to a promoter of the same gene.

```python
t = cell.path("eqtl", "snps", "cre", ("promoters", "loops"), "genes").paths(cols={"eqtl": ["id", "gene_name"]})
t[t["eqtl.gene_name"] == t["genes.gene_name"]][["eqtl.id", "eqtl.gene_name", "loops.score"]]
# ->   eqtl.id eqtl.gene_name  loops.score
# -> 0     rs1           KLK3          8.0
# -> 2     rs2           KLK2          3.0
```

---

## One chain, any assay
{: .sec-green }

A chain names blocks and relations, never file formats. A function over a cell therefore works on every cell that has blocks of those names.

```python
def variants_reaching(cell, gene):
    return cell.genes[gene].to("promoters").to("cre", via="loops").to("snps")

variants_reaching(cell, "KLK2").collect()["id"].tolist()      # -> ['rs2']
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

See the [Cell API]({{ '/api/cell/' | relative_url }}) for every signature.

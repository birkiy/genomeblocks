---
title: cell
parent: API Reference
layout: default
nav_order: 1
---

# `genomeblocks.cell`
{: .no_toc }

A `Cell` holds the tables of one cell type under names (its **blocks**), the **relations** between their rows, and answers questions as lazy **chains** that walk from block to block. Nothing is joined by name or by coordinate string. A relation is the distinct pairs of rows of two blocks, and a hop follows it in either direction. The [Cell guide]({{ '/guide/cell/' | relative_url }}) works through every member on an example.
{: .fs-5 .fw-300 }

## Table of contents
{: .no_toc .text-delta }

1. TOC
{:toc}

---

## `Cell`
{: .sec-navy }

```python
Cell(name, genome=None)
```

```python
cell = gb.Cell("LNCaP", genome="hg19")

cell["cre"]       = peaks                          # a Loci: intervals
cell["promoters"] = annot.promoters(1000)          # a Loci
cell["snps"]      = sites                          # a Loci of 1-base rows: points
cell.add("genes", annot.genes, key="gene_name")    # records: columns, no positions
cell["loops"]     = hichip                         # a Pairs: pairs of intervals
cell["h3k27ac"]   = "h3k27ac.bw"                   # a bigWig path (or a list of them): signal

cell.relate("snps", "cre", by="overlap")
cell.relate("cre", "promoters", by="loops")        # edges carry loops.score
cell.relate("genes", "promoters", rows="tss")
cell.measure("cre", "h3k27ac", stat="mean")
```

`genome` is the name of the assembly. A block whose `Genome` carries another name raises `ValueError`, and so does a set operation between two cells whose names differ.

### Blocks

| Kind | Stored object | Rows |
|---|---|---|
| `intervals` | a `Loci` | one per interval |
| `points` | a `Loci` whose rows are all one base long | one per site |
| `records` | a `Props`, a dict of equal-length columns or a DataFrame | one per record; no positions |
| `pairs` | a `Pairs` | one per pair of intervals |
| `signal` | a bigWig path, or a list of paths (averaged) | none: measured on an interval block |

| Member | Does |
|---|---|
| `cell[name] = data`, `cell.add(name, data, *, key=None)` | Add a block. A block is set once: setting an existing name raises `ValueError`. `key` names the column that `cell[name][value]` looks values up in. A `Genes` raises `TypeError` naming its tables (`genes.genes`, `genes.promoters(r)`), and a path that is not a bigWig raises `TypeError` naming the reader (`Loci.make`, `Pairs.make`, `Genes.make`). |
| `cell[name]`, `cell.name` | A [`Chain`](#chain) standing on the block. A signal block raises `TypeError`. |
| `cell.data(name)` | The stored object. |
| `cell.blocks` | `{name: kind}` in the order added. |
| `cell.column(block, name, values)` | Add or replace a column of a block (one value per row). The column is kept in the cell; the stored object is not changed. |
| `cell.measure(block, signal, *, stat="mean", name=None)` | Summarise a signal block over every row of an interval block, as a column named after the signal block. `stat` is a statistic of the bigWig handle (`mean`, `min`, `max`, `sum`, `std`, `coverage`) over the bases of the row; rows without data get NaN. A file whose chromosomes are named in another style raises `ValueError` naming `Loci.rename_chroms`, and so does a file that shares no chromosome with the block. Rows on chromosomes the file lacks get NaN, with one `UserWarning` that counts them. |

### Relations

```python
cell.relate(a, b, *, by=None, on=None, rows=None)
```

Exactly one of `by`, `on`, `rows`:

| Argument | The rows related | Name (for `via=`) |
|---|---|---|
| `by="overlap"` | rows of two interval blocks that share a base | `"overlap"` |
| `by=<pairs block>` | a row of `a` and a row of `b` joined by a pair: one end of the pair overlaps each. The edge carries the pairs' numeric columns, summed over the pairs that join the two rows (each pair once), and their number in `n`. `a` and `b` may be the same block. | the pairs block |
| `on=<column>` | rows with the same value in a column both blocks hold | the column |
| `rows=<column>` | a column of one block holding row numbers of the other (`-1`: none) | the column |

A relation is computed on first use and kept. Two blocks may be related in
several ways (by overlap and through loops); a hop then needs `via=`.
`cell.relations` lists `(a, b, name)`.

### Paths

| Member | Does |
|---|---|
| `cell.path(*blocks)` | `cell.path("snps", "cre", "genes")` is `cell["snps"].to("cre").to("genes")`; a `(block, via)` tuple picks the relation of a hop. |

---

## `Chain`
{: .sec-navy }

A chain is a plan. Every method below returns a new chain and computes
nothing; `collect`, `rows` and `paths` run it. The class is exported as `gb.Chain`.

| Verb | Does |
|---|---|
| `.where(expr)`, `.where(column=value)` | Keep the rows for which an expression over the block's columns holds (`"h3k27ac > 10 and chrom == 'chr8'"`). An interval block also has `chrom`, `start`, `end`, `strand` and `length`. |
| `chain[value]` | Keep the rows whose key column holds `value` (or one of a list). |
| `.to(block, via=None)` | Hop to a related block: the rows linked to the current rows. |
| `.having(y, via=None)`, `.lacking(y, via=None)` | Keep the rows that do, or do not, have a link to block `y` (or to the rows of a chain standing on it), without moving. |
| `.count(by=None, name="count")` | Per row of block `by` (default: where the chain started), the number of distinct rows of the current block it reaches. The result stands on `by`; rows that reach nothing get 0. |
| `.sum(col, by=None, name=None)` | The same, summing `col`: a column of the current block, `"block.column"` of another block of the route, or `"relation.column"` of a hop (`"loops.score"`). Each row, and each edge, counts once per row of `by`. |
| `.top(n, col=None)` | The `n` rows with the highest `col` (default: the column of the last `count` / `sum`). |
| `.both(other)`, `.minus(other)` | Rows also selected, or not selected, by another chain. On another table (another block, or another cell) rows are compared by overlap (interval blocks) or by key (records). |
| `.either(other)` | Rows selected by either chain. On another table the result is a new table: this chain's rows, then the rows of `other` that match none of them. |
| `chain >> step` | `chain.to(step)` for a block name or a `(block, via)` tuple; for another chain, hop to its block and keep its rows. |

| Running | Returns |
|---|---|
| `.rows(at=None)` | Row numbers selected at block `at` of the route (default: where the chain stands): the rows that lie on a complete route. |
| `.collect(at=None)` | Those rows as a DataFrame: `row`, the block's columns and the columns computed by `count` / `sum`. |
| `.paths(cols=None)` | Every complete route, one row per route: the row number at each block (a block met twice is `name_2`), `block.key` for blocks with a key, the edge columns of each hop as `relation.column`, and the columns asked for in `cols={block: [columns]}`. |

```python
# Which SNPs can reach KLK3? Three ways to write one route.
cell.path("snps", "cre", "promoters", "genes").where(gene_name="KLK3").collect("snps")
cell.snps >> "cre" >> "promoters" >> cell.genes["KLK3"]
cell["genes"].where("gene_name == 'KLK3'").to("promoters").to("cre").to("snps")

cell["cre"].having("snps")                                  # CREs that carry a SNP
cell["promoters"].lacking("cre")                            # promoters with no looping CRE
cell["genes"].to("promoters").to("cre").count()             # CREs looping to each gene
cell["genes"].to("promoters").to("cre").sum("loops.score", by="genes").top(20)
lncap["cre"].minus(vcap["cre"])                             # two cells, compared by overlap

(cell["snps"].where("p < 5e-8")
     .to("cre").where("h3k27ac > 10")
     .to("promoters")
     .to("genes").where("tpm > 1")
     .paths())
```

Errors name the fix: an unknown column lists the block's columns, two
unrelated blocks list what the block is related to, and two blocks related
in more than one way list the names `via=` takes. A record table with
`chrom`, `start` and `end` columns that is related by overlap names
`Loci.from_frame`.

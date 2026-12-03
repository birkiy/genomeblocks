---
title: cell
parent: API Reference
layout: default
nav_order: 1
---

# `genomeblocks.cell`
{: .no_toc }

A `Cell` holds the tables of one cell type under names (its **blocks**), the **relations** between their rows, and answers questions as **chains** that walk from block to block. Nothing is joined by name or by coordinate string. A relation is the distinct pairs of rows of two blocks, and a hop follows it in either direction. The [Cell guide]({{ '/guide/cell/' | relative_url }}) works through every member on an example.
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
cell["hic"]       = "LNCaP.mcool"                  # a .cool / .mcool path: contacts

cell.relate("snps", "cre", by="overlap")
cell.relate("cre", "promoters", by="loops")        # edges carry loops.score, loops.n and loops.d
cell.relate("genes", "promoters", rows="tss")
cell.measure("cre", "h3k27ac", stat="mean")        # a column of cre
cell.measure(("cre", "promoters"), "hic", resolution=5000)   # an edge column of cre -- promoters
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
| `contacts` | a `.cool` or `.mcool` path, with or without a `::group` suffix | none, measured on a relation or on a pairs block |

| Member | Does |
|---|---|
| `cell[name] = data`, `cell.add(name, data, *, key=None)` | Add a block. A block is set once: setting an existing name raises `ValueError`. `key` names the column that `cell[name][value]` looks values up in. A `Genes` raises `TypeError` naming its tables (`genes.genes`, `genes.promoters(r)`), and a path that is neither a bigWig nor a `.cool` / `.mcool` raises `TypeError` naming the reader (`Loci.make`, `Pairs.make`, `Genes.make`). |
| `cell[name]`, `cell.name` | A [`Chain`](#chain) standing on the block. A signal or contacts block has no rows and raises `TypeError`. |
| `cell.data(name)` | The stored object. While it is a block, the table refuses to replace or remove one of its columns in place (`ValueError` naming `cell.column(..., overwrite=True)`). A new column can be added to it, and a copy is free of the cell. |
| `cell.blocks` | `{name: kind}` in the order added. |
| `cell.column(block, name, values, *, overwrite=False)` | Add a column of a block (one value per row). The column is kept in the cell; the stored object is not changed. `block` may be a relation, `(a, b)` or `(a, b, via)`. The column is then an edge column with one value per edge, in the order of `cell.edges`. A name the block or the relation already has raises `ValueError`. `overwrite=True` replaces the column. A chain written before keeps its rows, which were chosen on the old values, and its table shows the new ones. |
| `cell.measure(block, signal, *, stat=None, name=None, resolution=None, balance=False, share=False, overwrite=False)` | Turn a block without rows into a column, named after the measured block unless `name` is given. See [Measure](#measure). |

### Measure

```python
cell.measure(block, signal, *, stat=None, name=None, resolution=None, balance=False, share=False, overwrite=False)
```

A name the block or the relation already has raises `ValueError` before any file is read. `overwrite=True` replaces the column, as in `cell.column`. The same name on two relations is two columns.

| Measured block | `block` | Result |
|---|---|---|
| signal | an interval block | A column of that block. `stat` is a statistic of the bigWig handle (`mean`, `min`, `max`, `sum`, `std`, `coverage`, default `mean`) over the bases of the row. Rows without data get NaN. Several files are averaged. |
| contacts | a relation, `(a, b)` or `(a, b, via)`, of two blocks with positions | An edge column of that relation. |
| contacts | a pairs block | A column of that block. The two rows of a pair are its two ends. |

The value read from contacts is the pixel (bin of one row's midpoint, bin of the other's) of the matrix at `resolution`, as the file stores it, and 0 where no pixel is stored.

| Argument | Block | Meaning |
|---|---|---|
| `stat` | signal | The statistic, `mean` by default. |
| `name` | both | The name of the new column. The default is the name of the measured block. |
| `resolution` | contacts | The bin size of the matrix to read. It may be left out for a file with one resolution. An `.mcool` with several raises `ValueError` naming them. |
| `balance` | contacts | `True` multiplies the count by the `weight` of the two bins. A string names another column of the bin table, as [`CoolerHandle.pixels`]({{ '/api/backends/' | relative_url }}#coolerhandle) reads it. A bin without a valid weight gives NaN. |
| `share` | contacts | `True` divides each pixel equally among the edges (or pairs) that fall in it, and gives 0 to one whose two rows fall in one bin. |

`stat` on a contacts block raises `TypeError`, and so do `resolution`, `balance` and `share` on a signal block, a relation measured with a signal block and an interval block measured with a contacts block. A file whose chromosomes are named in another style raises `ValueError` naming `Loci.rename_chroms`, and so does a bigWig that shares no chromosome with the block. Rows on chromosomes the file lacks get NaN, with one `UserWarning` that counts them. `measure` returns the cell.

### Relations

```python
cell.relate(*blocks, by=None, on=None, rows=None, r=None)
```

`blocks` is two block names with exactly one of `by`, `on` and `rows`, or one or more relations written as strings.

```python
cell.relate("cre", "promoters", by="loops")                       # one relation, with a keyword
cell.relate("snps & cre", "cre > cre @ loops", "genes ~ promoters @ tss", "eqtl ~ snps @ id")
```

| String | Is |
|---|---|
| `"a & b"` | `relate(a, b, by="overlap")` |
| `"a > b @ pairs"` | `relate(a, b, by=pairs)`. The name after `@` is required. |
| `"a ~ b @ column"` | `relate(a, b, on=column)` when both blocks hold the column, and `relate(a, b, rows=column)` when one of them does. |

A call with strings declares all of its relations or none. `r` then applies to every `>` relation of the call, and raises `ValueError` when the call has none. Strings mixed with `by`, `on` or `rows`, or with a bare block name, raise `ValueError`. A block name cannot hold a space or any of `@ > ~ & |`.

The keywords are these.

| Argument | The rows related | Name (for `via=`) |
|---|---|---|
| `by="overlap"` | rows of two interval blocks that share a base | `"overlap"` |
| `by=<pairs block>` | a row of `a` and a row of `b` joined by a pair, one end of the pair meeting each. A row meets an end when it overlaps the end's interval, or with `r` when it overlaps the window of `r` bases on each side of the end's midpoint. `a` and `b` may be the same block. | the pairs block |
| `on=<column>` | rows with the same value in a column both blocks hold | the column |
| `rows=<column>` | a column of one block holding row numbers of the other (`-1`: none) | the column |

`r` is a positive number of bases and goes with `by=<pairs block>` only. Anything else raises `ValueError`.

Each edge of a relation through a pairs block carries three kinds of edge columns.

| Edge column | Value |
|---|---|
| each numeric column of the pairs (`score`) | the sum over the pairs that join the two rows, each pair once |
| `n` | the number of those pairs |
| `d` | the distance between the midpoints of the two rows, `inf` when they lie on two chromosomes |

`cell.measure` and `cell.column` add more. A chain reads an edge column as `"loops.score"` in `sum` and `collect`, and as `score` in the `where=` of a hop.

A relation is computed on first use and kept. Two blocks may be related in several ways, by overlap and through loops for example. A hop between them then names the relation, as `chain @ "loops"` or with `via=`.

| Member | Does |
|---|---|
| `cell.relations` | `(a, b, name)` of every relation, in the order declared. |
| `cell.edges(a, b, via=None)` | The relation as a DataFrame with one row per edge. Its columns are the row of `a`, the row of `b`, then the edge columns. The two row columns are named after the blocks. A block related to itself gives `name` and `name_2`, the lower row first. |
| `cell.matrix(a, b, via=None, weight=None)` | The relation as a scipy CSR matrix over (rows of `a`, rows of `b`). It holds 1 (int8) for every edge, or the edge column `weight` (float64). A block related to itself gives a symmetric matrix. An unknown `weight` raises `ValueError` naming the edge columns. |
| `cell.column((a, b), name, values, *, overwrite=False)` | Add an edge column, one value per edge in the order of `edges`. A name the relation already has raises `ValueError` unless `overwrite=True`. A filter written after a replacement sees the new values. |

---

## `Chain`
{: .sec-navy }

A chain is the rows of the block it stands on, each once. Every verb below returns a new chain and computes its rows as it is written, so a wrong block, relation or column name raises on the line that names it. A chain is a value. It holds the rows it had when it was written. A column the cell gains later can be used by any chain, and a column replaced with `overwrite=True` shows in a chain written after that. The values that a table shows are the cell's own, read when the table is made. The class is exported as `gb.Chain`.

| Verb | Does |
|---|---|
| `.where(expr)`, `.where(column=value)` | Keep the rows for which an expression over the block's columns holds (`"h3k27ac > 10 and chrom == 'chr8'"`). An interval block also has `chrom`, `start`, `end`, `strand` and `length`. |
| `chain[value]` | Keep the rows whose key column holds `value` (or one of a list). |
| `.to(block, via=None, where=None)` | Hop to a related block: the rows linked to the current rows. `block` is a block name, `"block @ relation"`, or a chain standing on the block, whose rows the hop keeps. `via` names the relation when the two blocks have several. `where` keeps the edges for which an expression over the relation's edge columns holds (`"d < 1e6 and hic >= 10"`, or `"d == inf"` for the edges between two chromosomes). |
| `.having(other, via=None, where=None)`, `.lacking(other, via=None, where=None)` | Keep the rows that do, or do not, have a link to block `other` (or to the rows of a chain standing on it), without moving. `where` counts only the edges for which it holds. |
| `.count(by=None, name="count")` | Per row of block `by` (default: where the chain started), the number of distinct rows of the current block it reaches. The result stands on `by`; rows that reach nothing get 0. |
| `.sum(col, by=None, name=None)` | The same, summing `col`: a column of the current block, `"block.column"` of another block of the route, or `"relation.column"` of a hop (`"loops.score"`). Each row, and each edge, counts once per row of `by`. NaN adds 0. |
| `.top(n, col=None)` | The `n` rows with the highest `col` (default: the column of the last `count` / `sum`). |
| `.both(other)`, `a & b` | Rows also selected by another chain. On another table (another block of the cell, or another cell) rows are compared by overlap (interval blocks) or by key (records), with no relation declared. |
| `.minus(other)`, `a - b` | Rows not selected by another chain, compared the same way. |
| `a & b @ "relation"`, `a - b @ "relation"` | The rows of `a` that do, or do not, have a link to the rows of `b` through that relation. They are `a.having(b @ "relation")` and `a.lacking(b @ "relation")`, and `@ ("relation", "d < 1e6")` filters the edges. `a | b @ ...` and `a ^ b @ ...` raise `ValueError`. |
| `.either(other)`, `a | b` | Rows selected by either chain. On another table the result is a new table: this chain's rows, then the rows of `other` that match none of them. |
| `a ^ b` | The rows of either chain that the other does not match. |
| `a & loci`, `a - loci`, `.having(loci)`, `.lacking(loci)`, `a >> loci` | A `Loci` that is not a block of the cell stands where a chain stands. The test or the hop is by overlap. `loci @ "pairs block"` goes through a pairs block of the cell, and `loci @ ("pairs block", "d < 1e6")` filters its edges. The table is called `loci` on the route. Nothing is added to the cell and the match is made again each time, so a table several questions share is better declared. A table on another genome raises `ValueError`. `a | loci` and `a ^ loci` make the union of the two tables. |
| `chain >> step` | `chain.to(step)` for a block name, `"block @ relation"` or another chain. For a chain, hop to its block and keep its rows. A `(block, via)` or `(block, via, where)` tuple gives those arguments to `to`. |
| `chain @ "relation"` | The same chain, marked with the relation a hop to it goes through. `>>`, `to`, `having` and `lacking` read the mark, so `cell.cre >> cell.promoters @ "loops"` is `cell.cre.to("promoters", via="loops")`. `@` binds tighter than `>>`. `chain @ ("relation", "d < 1e6")` adds a filter on the edge columns. A name that is not a relation of the chain's block raises `ValueError`, and a mark that disagrees with `via=` or `where=` does too. |

| The table | Returns |
|---|---|
| `repr(chain)`, `print(chain)`, `._repr_html_()` | The route, `N rows of <block>` and the rows, the first and last five of a longer table. |
| `.to_pandas(at=None)` | The rows selected at block `at` of the route as a DataFrame, by default where the chain stands. Its columns are `row`, the block's columns and the columns computed by `count` / `sum`. |
| `len(chain)`, `.shape`, `.columns`, `.head(n=5)`, `.tail(n=5)` | As on the DataFrame of `to_pandas()`. |
| `.to_polars()`, `.to_arrow()`, `np.asarray(chain)` | The same table in polars, Arrow or numpy. The Arrow C stream, dataframe interchange and narwhals protocols hand it over as it is, so `pl.DataFrame(chain)` and `pa.table(chain)` work. |
| `.rows(at=None)` | Row numbers selected at block `at` of the route (default: where the chain stands): the rows that lie on a complete route. |
| `.collect()` | Every complete route as a DataFrame, one row per route. It is the one call that returns more than one block. Each block gives its row number in a column named after it (a block met twice is `name_2`), `block.key` when it has a key, and the columns computed by `count` / `sum`. Each hop gives its edge columns as `relation.column`, after the block it leaves. |
| `.collect("snps", "genes")` | Each combination of rows of the named blocks, once. Blocks that are not next to each other on the route are joined through the rows between them. The edge columns of a hop come only when both of its blocks are named. |
| `.collect(snps="id", cre=["chrom", "start"])` | The same, and a keyword chooses the columns of its block. That block gives its row number and those columns as `block.column`. The two forms mix. The table reads along the route whatever the order the blocks are named in. A name that is not a block of the route raises `ValueError`. |
| `iter(chain)` | Raises `TypeError`. A chain is a table and not a sequence of rows, and `chain[value]` is a key lookup. |

```python
# Which SNPs can reach KLK3? Two ways to write one route.
cell.snps >> cell.cre >> cell.promoters @ "loops" >> cell.genes["KLK3"]
cell["genes"].where("gene_name == 'KLK3'").to("promoters").to("cre").to("snps")

cell["cre"].having("snps")                                  # CREs that carry a SNP
cell["promoters"].lacking("cre")                            # promoters with no looping CRE
cell["genes"].to("promoters").to("cre").count()             # CREs looping to each gene
cell["genes"].to("promoters").to("cre").sum("loops.score", by="genes").top(20)
cell["cre"].to("promoters", where="d < 1e6 and hic >= 10")  # promoters in contact through near loops
cell["cre"] - cell["promoters"]                             # CREs outside every promoter, by overlap
lncap["cre"] - vcap["cre"]                                  # two cells, compared by overlap

(cell["snps"].where("p < 5e-8")
     .to("cre").where("h3k27ac > 10")
     .to("promoters")
     .to("genes").where("tpm > 1")
     .collect())
```

Errors name the fix: an unknown column lists the block's columns, two
unrelated blocks list what the block is related to, and two blocks related
in more than one way list the names `via=` takes. A record table with
`chrom`, `start` and `end` columns that is related by overlap names
`Loci.from_frame`. An unknown column in an edge filter lists the edge
columns of the relation.

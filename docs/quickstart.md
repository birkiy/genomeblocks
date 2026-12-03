---
title: Quickstart
layout: default
nav_order: 3
---

# Quickstart
{: .no_toc }

One short path through `genomeblocks`. Read each dataset as a table of rows, name the tables as blocks of a `Cell`, relate the blocks once, and ask questions as chains.
{: .fs-5 .fw-300 }

The outputs after `# ->` come from the small files that the first block writes. Swap in your own files and nothing else changes.

## Table of contents
{: .no_toc .text-delta }

1. TOC
{:toc}

---

## 0. The example files

The files describe a toy locus on chr19 with three genes, six accessible regions, four loops, four GWAS variants, three CpGs, an H3K27ac track, a contact matrix and an expression table.

<details markdown="block">
<summary>A block that writes the example files into the working directory</summary>

```python
from pathlib import Path
import pybigtools
from genomeblocks.backends.cooler import write_cool

def gene(name, gid, start, end, strand):                      # 1-based, inclusive, as a GTF is
    tag = f'gene_id "{gid}"; gene_name "{name}"; gene_type "protein_coding";'
    rows = [("gene", tag), ("transcript", f'{tag} transcript_id "{gid}.1";'),
            ("exon", f'{tag} transcript_id "{gid}.1"; exon_number "1";')]
    return "".join(f"chr19\tdemo\t{kind}\t{start}\t{end}\t.\t{strand}\t.\t{attrs}\n" for kind, attrs in rows)

Path("genes.gtf").write_text(gene("KLK3", "G1", 52_001, 58_000, "+") + gene("KLK2", "G2", 72_001, 77_000, "+")
                             + gene("KLK4", "G3", 90_001, 96_000, "-"))
Path("atac.narrowPeak").write_text(                           # chrom start end name score strand signalValue p q summit
    "chr19\t11000\t11600\te1\t0\t.\t12.0\t-1\t-1\t300\n"
    "chr19\t31000\t31600\te2\t0\t.\t25.0\t-1\t-1\t300\n"
    "chr19\t51700\t52400\tp_klk3\t0\t.\t40.0\t-1\t-1\t300\n"
    "chr19\t71800\t72300\tp_klk2\t0\t.\t18.0\t-1\t-1\t250\n"
    "chr19\t121000\t121500\te3\t0\t.\t6.0\t-1\t-1\t250\n"
    "chr19\t151000\t151600\te4\t0\t.\t9.0\t-1\t-1\t300\n")
Path("loops.bedpe").write_text(                               # two 5 kb anchors, a name and a score
    "chr19\t10000\t15000\tchr19\t50000\t55000\tl1\t8\n"
    "chr19\t30000\t35000\tchr19\t50000\t55000\tl2\t5\n"
    "chr19\t30000\t35000\tchr19\t70000\t75000\tl3\t3\n"
    "chr19\t120000\t125000\tchr19\t150000\t155000\tl4\t2\n")
Path("gwas.vcf").write_text(
    '##fileformat=VCFv4.2\n##INFO=<ID=P,Number=1,Type=Float,Description="association p-value">\n'
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
    "chr19\t11301\trs1\tA\tG\t.\tPASS\tP=3e-12\n"
    "chr19\t31201\trs2\tC\tT\t.\tPASS\tP=4e-09\n"
    "chr19\t60001\trs3\tG\tA\t.\tPASS\tP=1e-20\n"
    "chr19\t121101\trs4\tT\tC\t.\tPASS\tP=2e-03\n")
Path("cpgs.bedGraph").write_text("chr19\t51500\t51501\t0.05\nchr19\t52300\t52301\t0.10\nchr19\t72100\t72101\t0.92\n")
Path("expression.tsv").write_text("gene_name\ttpm\nKLK3\t850.0\nKLK2\t310.0\nKLK4\t0.4\n")
pybigtools.open("h3k27ac.bw", "w").write({"chr19": 200_000}, [                  # (chrom, start, end, value)
    ("chr19", 11_000, 11_600, 14.0), ("chr19", 31_000, 31_600, 22.0), ("chr19", 51_700, 52_400, 35.0),
    ("chr19", 71_800, 72_300, 16.0), ("chr19", 121_000, 121_500, 1.5), ("chr19", 151_000, 151_600, 3.0)])
write_cool("hic.cool", {"chr19": 200_000}, 5_000,                                # 40 bins of 5 kb
           bin1=[2, 6, 6, 24], bin2=[10, 10, 14, 30], count=[30, 20, 5, 8])      # one pixel per loop
```

</details>

---

## 1. Datasets become rows
{: .sec-green }

Every reader returns a table whose row number is the key.

```python
import genomeblocks as gb

cre = gb.Loci.make("atac.narrowPeak", keep=["name", "signalValue"])
cre
# -> Loci(n=6, chroms=1, sorted, cols=[name, signalValue])

cre.to_pandas()
# ->    chrom   start     end strand    name  signalValue
# -> 0  chr19   11000   11600      .      e1         12.0
# -> 1  chr19   31000   31600      .      e2         25.0
# -> 2  chr19   51700   52400      .  p_klk3         40.0
# -> 3  chr19   71800   72300      .  p_klk2         18.0
# -> 4  chr19  121000  121500      .      e3          6.0
# -> 5  chr19  151000  151600      .      e4          9.0
```

A `Loci` holds each interval once. Its coordinates and its columns are numpy arrays in row order.

```python
cre[1]                      # -> Locus[1](chr19:31000-31600(.))
cre.starts[:3]              # -> array([11000, 31000, 51700])
cre["signalValue"]          # -> array([12., 25., 40., 18.,  6.,  9.])
```

A VCF becomes one-base rows, and a bedGraph becomes rows with a float column named `value`.

```python
sites = gb.Loci.make("gwas.vcf", keep=["id", "P"])
sites.to_pandas()
# ->    chrom   start     end strand   id             P
# -> 0  chr19   11300   11301      .  rs1  3.000000e-12
# -> 1  chr19   31200   31201      .  rs2  4.000000e-09
# -> 2  chr19   60000   60001      .  rs3  1.000000e-20
# -> 3  chr19  121100  121101      .  rs4  2.000000e-03

cpgs = gb.Loci.make("cpgs.bedGraph", keep=True)
cpgs["value"]               # -> array([0.05, 0.1 , 0.92])
```

Two tables meet by rows. A join is a pair of row arrays, and a filter is a mask.

```python
cre.overlap_any(sites)              # -> array([ True,  True, False, False,  True, False])
sites.overlap_pairs(cre)            # -> (array([0, 1, 3]), array([0, 1, 4]))   rows of sites, rows of cre
cre.overlap_rows("chr19:30,000-60,000")   # -> array([1, 2])
(cre & sites)["name"]               # -> array(['e1', 'e2', 'e3'], dtype=object)
```

See the [Loci guide]({{ '/guide/loci/' | relative_url }}).

---

## 2. Records point to rows
{: .sec-green }

A gene has no single position. A `Genes` keeps gene records that point by row number into tables of distinct intervals.

```python
import pandas as pd

genes = gb.Genes.make("genes.gtf")
genes
# -> Genes(3 genes, 3 transcripts, 3 exons)

pd.DataFrame(genes.genes)
# ->   gene_id gene_name       gene_type  strand  span  tss
# -> 0      G1      KLK3  protein_coding       1     0    0
# -> 1      G2      KLK2  protein_coding       1     1    1
# -> 2      G3      KLK4  protein_coding       2     2    2

genes.promoters(1000).to_pandas()        # the start sites, widened by 1 kb, in the row order of genes.tss
# ->    chrom  start    end strand
# -> 0  chr19  51000  53001      +
# -> 1  chr19  71000  73001      +
# -> 2  chr19  94999  97000      -
```

The `tss` column of a gene record is a row number of `genes.tss`, so following the pointer is array indexing.

```python
genes.tss[genes.genes["tss"][0]]         # -> Locus[0](chr19:52000-52001(+))
genes["KLK3"]                            # -> Gene(KLK3, chr19:52,000-58,000(+), protein_coding)
```

See the [Genes guide]({{ '/guide/genes/' | relative_url }}).

---

## 3. Loops are pairs of rows
{: .sec-purple }

A `Pairs` holds each anchor once in one `Loci`. A loop is two row numbers of that table, plus its own columns.

```python
loops = gb.Pairs.make("loops.bedpe")
loops
# -> Pairs(n=4, anchors=6, cis=4, trans=0, cols=[name, score])

loops.a, loops.b            # -> (array([0, 1, 1, 4]), array([2, 2, 3, 5]))   rows of loops.anchors
loops["score"]              # -> array([8., 5., 3., 2.])
```

See the [Pairs guide]({{ '/guide/bedpe/' | relative_url }}).

---

## 4. Tables become blocks
{: .sec-purple }

A `Cell` gives each table a name. The kind of a block follows from what is set.

```python
cell = gb.Cell("LNCaP", genome="hg38")

cell["cre"]       = cre                         # intervals
cell["promoters"] = genes.promoters(1000)       # intervals
cell["snps"]      = sites                       # points
cell["cpgs"]      = cpgs                        # points
cell["loops"]     = loops                       # pairs
cell["h3k27ac"]   = "h3k27ac.bw"                # signal
cell["hic"]       = "hic.cool"                  # contacts

expression = pd.read_table("expression.tsv")    # gene_name, tpm
cell.add("genes", pd.DataFrame(genes.genes).merge(expression), key="gene_name")    # records
```

Expression has no position, so it is a column of the gene records. The `key` names the column that `cell.genes["KLK3"]` looks a value up in. A signal block and a contacts block have no rows. They are measured onto the rows of other blocks.

---

## 5. Blocks are related once
{: .sec-purple }

A relation is the set of row pairs of two blocks. It is declared once and walked in either direction. One call declares several, each written as a string.

```python
cell.relate("snps & cre",                  # & is overlap: rows that share a base
            "cpgs & promoters",
            "cre & promoters",
            "cre > promoters @ loops",     # > goes through a pairs block: one end of a loop on each row
            "cre > cre @ loops",
            "genes ~ promoters @ tss")     # ~ is a column: here a column of row numbers
cell.measure("cre", "h3k27ac", stat="mean")          # the signal becomes a column of cre
cell.measure(("cre", "cre"), "hic", resolution=5000) # the contacts become a column of the relation

cell
# -> Cell 'LNCaP' (hg38): 8 blocks, 6 relations
# ->   cre            intervals  6 rows
# ->   promoters      intervals  3 rows
# ->   snps           points     4 rows
# ->   cpgs           points     3 rows
# ->   loops          pairs      4 rows
# ->   h3k27ac        signal     1 file(s)
# ->   hic            contacts   hic.cool
# ->   genes          records    3 rows  key=gene_name
# ->   snps -- cre  by overlap
# ->   cpgs -- promoters  by overlap
# ->   cre -- promoters  by overlap
# ->   cre -- promoters  by loops
# ->   cre -- cre  by loops
# ->   genes -- promoters  by tss
```

Two blocks may hold more than one relation. `cre` and `promoters` are related by overlap and by loops here, so a hop between them names one. `cell.promoters @ "loops"` is the promoters reached through the loops, and `.to("promoters", via="loops")` is the same hop with a keyword.

A relation through loops carries a value per edge. `score` is summed over the loops that join two rows, `n` counts those loops and `d` is the distance between the midpoints of the two rows. `hic` is the pixel of the contact matrix at those two midpoints.

```python
cell.edges("cre", "cre")
# ->    cre  cre_2  score  n        d   hic
# -> 0    0      2    8.0  1  40750.0  30.0
# -> 1    1      2    5.0  1  20750.0  20.0
# -> 2    1      3    3.0  1  40750.0   5.0
# -> 3    4      5    2.0  1  30050.0   8.0
```

---

## 6. A question is a chain
{: .sec-navy }

A chain starts at a block and applies verbs. Each verb computes its rows as it is written, and the chain is the table of those rows. Printing a chain shows its route and the rows it selects.

**Filter** with `where`, and **hop** with `to`.

```python
cell.cre.where("h3k27ac > 15")
# -> Chain(LNCaP: cre [h3k27ac > 15])
# -> 3 rows of cre
# ->  row chrom  start   end strand   name  signalValue  h3k27ac
# ->    1 chr19  31000 31600      .     e2         25.0     22.0
# ->    2 chr19  51700 52400      . p_klk3         40.0     35.0
# ->    3 chr19  71800 72300      . p_klk2         18.0     16.0

cell.snps.where("P < 5e-8").to("cre")
# -> Chain(LNCaP: snps [P < 5e-8] -overlap-> cre)
# -> 2 rows of cre
# ->  row chrom  start   end strand name  signalValue  h3k27ac
# ->    0 chr19  11000 11600      .   e1         12.0     14.0
# ->    1 chr19  31000 31600      .   e2         25.0     22.0
```

A hop can walk some of its edges only. `where=` on `to` is an expression over the edge columns of the relation.

```python
cell.cre.where(name="p_klk3").to("cre", where="hic >= 10")      # regions in strong contact with the KLK3 promoter
# -> Chain(LNCaP: cre [name='p_klk3'] -loops[hic >= 10]-> cre)
# -> 2 rows of cre
# ->  row chrom  start   end strand name  signalValue  h3k27ac
# ->    0 chr19  11000 11600      .   e1         12.0     14.0
# ->    1 chr19  31000 31600      .   e2         25.0     22.0
```

**Test for a link** with `having` and `lacking`. The chain stays on its block.

```python
# distal regions that loop to a promoter
cell.cre.lacking(cell.promoters @ "overlap").having(cell.promoters @ "loops")
# -> Chain(LNCaP: cre [lacking promoters @ overlap] [having promoters @ loops])
# -> 2 rows of cre
# ->  row chrom  start   end strand name  signalValue  h3k27ac
# ->    0 chr19  11000 11600      .   e1         12.0     14.0
# ->    1 chr19  31000 31600      .   e2         25.0     22.0

# expressed genes with a methylated CpG in a promoter
methylated = cell.promoters.having(cell.cpgs.where("value > 0.8"))
cell.genes.where("tpm > 1").having(methylated)
# -> Chain(LNCaP: genes [tpm > 1] [having (promoters [having (cpgs [value > 0.8]) @ overlap]) @ tss])
# -> 1 row of genes
# ->  row gene_id gene_name      gene_type  strand  span  tss   tpm
# ->    1      G2      KLK2 protein_coding       1     1    1 310.0
```

**Aggregate** with `count` and `sum`. The result stands on the block the chain started at.

```python
per_gene = cell.genes >> cell.promoters >> cell.cre @ "loops"

per_gene.count().to_pandas()[["gene_name", "count"]]
# ->   gene_name  count
# -> 0      KLK3      2
# -> 1      KLK2      1
# -> 2      KLK4      0

per_gene.sum("loops.score").top(2).to_pandas()[["gene_name", "loops_score"]]
# ->   gene_name  loops_score
# -> 0      KLK3         13.0
# -> 1      KLK2          3.0
```

**Combine sets** with `-`, `&`, `|` and `^`. The first three are `minus`, `both` and `either`, and `^` keeps the rows of either chain that the other does not match. Between two blocks `&` and `-` test overlap, or the relation named with `@`, so `cell.cre - cell.promoters & cell.promoters @ "loops"` is the distal regions that loop to a promoter.

```python
cell.cre.having("snps") - cell.cre.where("h3k27ac > 15")
# -> Chain(LNCaP: cre [having snps @ overlap] [minus (cre [h3k27ac > 15])])
# -> 2 rows of cre
# ->  row chrom  start    end strand name  signalValue  h3k27ac
# ->    0 chr19  11000  11600      .   e1         12.0     14.0
# ->    4 chr19 121000 121500      .   e3          6.0      1.5

cell.cre & cell.promoters          # regions in a promoter window: two interval blocks compare by overlap
# -> Chain(LNCaP: cre [both promoters])
# -> 2 rows of cre
# ->  row chrom  start   end strand   name  signalValue  h3k27ac
# ->    2 chr19  51700 52400      . p_klk3         40.0     35.0
# ->    3 chr19  71800 72300      . p_klk2         18.0     16.0
```

A long question is one path. A chain gives the rows of its last block. `collect` gives every block of the route, one row per route, and keywords choose the columns of a block.

```python
q = (cell.snps.where("P < 5e-8")
         .to("cre")
         .to("promoters", via="loops")
         .to("genes").where("tpm > 1"))
q
# -> Chain(LNCaP: snps [P < 5e-8] -overlap-> cre -loops-> promoters -tss-> genes [tpm > 1])
# -> 2 rows of genes
# ->  row gene_id gene_name      gene_type  strand  span  tss   tpm
# ->    0      G1      KLK3 protein_coding       1     0    0 850.0
# ->    1      G2      KLK2 protein_coding       1     1    1 310.0

q.collect("promoters", "genes", snps="id", cre="name")
# ->    snps snps.id  cre cre.name  loops.score  loops.n  loops.d  promoters  genes genes.gene_name
# -> 0     0     rs1    0       e1          8.0        1  40700.0          0      0            KLK3
# -> 1     1     rs2    1       e2          5.0        1  20700.0          0      0            KLK3
# -> 2     1     rs2    1       e2          3.0        1  40700.0          1      1            KLK2
```

The same route reads from the other end, and `>>` is a short spelling of `to`.

```python
cell.genes["KLK3"] >> cell.promoters >> cell.cre @ "loops" >> cell.snps
# -> Chain(LNCaP: genes [gene_name='KLK3'] -tss-> promoters -loops-> cre -overlap-> snps)
# -> 2 rows of snps
# ->  row chrom  start   end strand  id            P
# ->    0 chr19  11300 11301      . rs1 3.000000e-12
# ->    1 chr19  31200 31201      . rs2 4.000000e-09

(cell.snps >> "cre" >> ("promoters", "loops") >> cell.genes["KLK3"]).rows("snps")
# -> array([0, 1])
```

See the [Cell guide]({{ '/guide/cell/' | relative_url }}).

---

## 7. Results leave as frames
{: .sec-navy }

A chain is a table. `len`, `shape` and `columns` describe it, `to_pandas`, `to_polars` and `to_arrow` convert it, and polars and pyarrow take it as it is. `rows` gives the row numbers and `collect` the routes. Every other table converts itself too.

```python
import polars as pl

strong = cell.cre.where("h3k27ac > 15")
len(strong), strong.shape
# -> (3, (3, 8))
strong.to_pandas()["name"].tolist()
# -> ['e2', 'p_klk3', 'p_klk2']
pl.DataFrame(strong).columns
# -> ['row', 'chrom', 'start', 'end', 'strand', 'name', 'signalValue', 'h3k27ac']

cre.to_pandas()
cre.to_polars()
cre.to_arrow()
loops.to_pandas()
genes.to_pandas()

gb.Loci.from_frame(cre.to_polars()).equals(cre)      # -> True
```

See [Interoperability]({{ '/interoperability/' | relative_url }}).

---

## Where next

| Page | What it covers |
|---|---|
| [Concepts]({{ '/concepts/' | relative_url }}) | The row rule, blocks, relations and chains |
| [Cell guide]({{ '/guide/cell/' | relative_url }}) | Every verb with its rules |
| [Loci guide]({{ '/guide/loci/' | relative_url }}) | Interval tables and their algebra |
| [Genes guide]({{ '/guide/genes/' | relative_url }}) | Gene records, promoters and isoform selection |
| [Pairs guide]({{ '/guide/bedpe/' | relative_url }}) | Loops as pairs of rows |
| [API Reference]({{ '/api/' | relative_url }}) | Full signatures |

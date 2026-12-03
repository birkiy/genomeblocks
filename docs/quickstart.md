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

The files describe a toy locus on chr19 with three genes, six accessible regions, four loops, four GWAS variants, three CpGs, an H3K27ac track and an expression table.

<details markdown="block">
<summary>A block that writes the example files into the working directory</summary>

```python
from pathlib import Path
import pybigtools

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

expression = pd.read_table("expression.tsv")    # gene_name, tpm
cell.add("genes", pd.DataFrame(genes.genes).merge(expression), key="gene_name")    # records
```

Expression has no position, so it is a column of the gene records. The `key` names the column that `cell.genes["KLK3"]` looks a value up in.

---

## 5. Blocks are related once
{: .sec-purple }

A relation is the set of row pairs of two blocks. It is declared once and walked in either direction.

```python
cell.relate("snps", "cre", by="overlap")             # rows that share a base
cell.relate("cpgs", "promoters", by="overlap")
cell.relate("cre", "promoters", by="overlap")
cell.relate("cre", "promoters", by="loops")          # one end of a loop on each row
cell.relate("cre", "cre", by="loops")
cell.relate("genes", "promoters", rows="tss")        # a column of row numbers
cell.measure("cre", "h3k27ac", stat="mean")          # the signal becomes a column of cre

cell
# -> Cell 'LNCaP' (hg38): 7 blocks, 6 relations
# ->   cre            intervals  6 rows
# ->   promoters      intervals  3 rows
# ->   snps           points     4 rows
# ->   cpgs           points     3 rows
# ->   genes          records    3 rows  key=gene_name
# ->   loops          pairs      4 rows
# ->   h3k27ac        signal     1 file(s)
# ->   snps -- cre  by overlap
# ->   cpgs -- promoters  by overlap
# ->   cre -- promoters  by overlap
# ->   cre -- promoters  by loops
# ->   cre -- cre  by loops
# ->   genes -- promoters  by tss
```

Two blocks may hold more than one relation. `cre` and `promoters` are related by overlap and by loops here, so a hop between them names one with `via=`.

---

## 6. A question is a chain
{: .sec-navy }

A chain starts at a block and applies verbs. It is a plan, and `collect`, `rows` or `paths` run it.

**Filter** with `where`, and **hop** with `to`.

```python
cell.cre.where("h3k27ac > 15").collect()[["row", "name", "h3k27ac"]]
# ->    row    name  h3k27ac
# -> 0    1      e2     22.0
# -> 1    2  p_klk3     35.0
# -> 2    3  p_klk2     16.0

cell.snps.where("P < 5e-8").to("cre").collect()[["row", "name"]]
# ->    row name
# -> 0    0   e1
# -> 1    1   e2
```

**Test for a link** with `having` and `lacking`. The chain stays on its block.

```python
# distal regions that loop to a promoter
cell.cre.lacking("promoters", via="overlap").having("promoters", via="loops").collect()[["row", "name"]]
# ->    row name
# -> 0    0   e1
# -> 1    1   e2

# expressed genes with a methylated CpG in a promoter
methylated = cell.promoters.having(cell.cpgs.where("value > 0.8"))
cell.genes.where("tpm > 1").having(methylated).collect()[["gene_name", "tpm"]]
# ->   gene_name    tpm
# -> 0      KLK2  310.0
```

**Aggregate** with `count` and `sum`. The result stands on the block the chain started at.

```python
per_gene = cell.genes.to("promoters").to("cre", via="loops")

per_gene.count().collect()[["gene_name", "count"]]
# ->   gene_name  count
# -> 0      KLK3      2
# -> 1      KLK2      1
# -> 2      KLK4      0

per_gene.sum("loops.score").top(2).collect()[["gene_name", "loops_score"]]
# ->   gene_name  loops_score
# -> 0      KLK3         13.0
# -> 1      KLK2          3.0
```

**Combine sets** with `minus`, `both` and `either`.

```python
cell.cre.having("snps").minus(cell.cre.where("h3k27ac > 15")).collect()[["row", "name"]]
# ->    row name
# -> 0    0   e1
# -> 1    4   e3
```

A long question is one path. `paths` returns every complete route with the row at each block.

```python
q = (cell.snps.where("P < 5e-8")
         .to("cre")
         .to("promoters", via="loops")
         .to("genes").where("tpm > 1"))
q
# -> Chain(LNCaP: snps [P < 5e-8] -overlap-> cre -loops-> promoters -tss-> genes [tpm > 1])

q.collect()[["row", "gene_name", "tpm"]]
# ->    row gene_name    tpm
# -> 0    0      KLK3  850.0
# -> 1    1      KLK2  310.0

q.paths(cols={"snps": ["id"], "cre": ["name"]})
# ->    snps snps.id  cre cre.name  loops.score  loops.n  promoters  genes genes.gene_name
# -> 0     0     rs1    0       e1          8.0        1          0      0            KLK3
# -> 1     1     rs2    1       e2          5.0        1          0      0            KLK3
# -> 2     1     rs2    1       e2          3.0        1          1      1            KLK2
```

The same route reads from the other end, and `>>` is a short spelling of `to`.

```python
cell.genes["KLK3"].to("promoters").to("cre", via="loops").to("snps").collect()[["row", "id", "P"]]
# ->    row   id             P
# -> 0    0  rs1  3.000000e-12
# -> 1    1  rs2  4.000000e-09

(cell.snps >> "cre" >> ("promoters", "loops") >> cell.genes["KLK3"]).rows("snps")
# -> array([0, 1])
```

See the [Cell guide]({{ '/guide/cell/' | relative_url }}).

---

## 7. Results leave as frames
{: .sec-navy }

`collect` and `paths` return pandas DataFrames. Every table also converts itself.

```python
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

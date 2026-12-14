---
title: Quickstart
layout: default
nav_order: 3
---

# Quickstart
{: .no_toc }

One short path through `genomeblocks`. Read each dataset as a block, put the blocks in a `Genome`, and ask questions with three operators.
{: .fs-5 .fw-300 }

The outputs after `# ->` come from the small files that the first block writes. Swap in your own files and nothing else changes.

## Table of contents
{: .no_toc .text-delta }

1. TOC
{:toc}

---

## 0. The example files

The files describe a toy locus on chr19 with three genes, six accessible regions, four loops, four GWAS variants, three CpGs, an H3K27ac track, a contact matrix, the read pairs of a HiChIP run and an expression table.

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
Path("hichip.allValidPairs").write_text("".join(              # HiC-Pro: read chrom1 pos1 strand1 chrom2 pos2 strand2
    f"r{k}\tchr19\t{p1}\t+\tchr19\t{p2}\t-\n" for k, (p1, p2) in enumerate(
        [(11101, 52101)] * 6 + [(31201, 52301)] * 4 + [(31301, 72001), (30801, 72101), (11201, 11401)])))
```

</details>

---

## 1. Positions are a Loci
{: .sec-green }

A dataset that sits on positions is a `Loci`. It keeps every column it came with, and its row number is the key.

```python
import genomeblocks as gb

cre = gb.Loci.read("atac.narrowPeak", keep=["name", "signalValue"])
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
sites = gb.Loci.read("gwas.vcf", keep=["id", "P"])
sites.to_pandas()
# ->    chrom   start     end strand   id             P
# -> 0  chr19   11300   11301      .  rs1  3.000000e-12
# -> 1  chr19   31200   31201      .  rs2  4.000000e-09
# -> 2  chr19   60000   60001      .  rs3  1.000000e-20
# -> 3  chr19  121100  121101      .  rs4  2.000000e-03

cpgs = gb.Loci.read("cpgs.bedGraph", keep=True)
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

## 2. A gene model is a Genes
{: .sec-green }

A gene has no single position. A `Genes` keeps gene records that point by row number into tables of distinct intervals.

```python
import pandas as pd

genes = gb.Genes.read("genes.gtf")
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

## 3. Two positions are a Pairs
{: .sec-purple }

A `Pairs` maps two sets of positions onto each other, and loops are one case. It holds each anchor once in one `Loci`. A loop is two row numbers of that table, plus its own columns.

```python
loops = gb.Pairs.read("loops.bedpe")
loops
# -> Pairs(n=4, anchors=6, cis=4, trans=0, cols=[name, score])

loops.a, loops.b            # -> (array([0, 1, 1, 4]), array([2, 2, 3, 5]))   rows of loops.anchors
loops["score"]              # -> array([8., 5., 3., 2.])
```

See the [Pairs guide]({{ '/guide/bedpe/' | relative_url }}).

---

## 4. Blocks go into a genome
{: .sec-purple }

A `Genome` gives each block a name, and printing it shows how each block sits on the genome.

```python
genome = gb.Genome("LNCaP", assembly="hg38")

genome.add("cre", cre)                                        # loci
genome.add("genes", genes)                                    # gene records, and their promoters
genome.add("snps", sites, key="id")                           # loci of one base each
genome.add("cpgs", cpgs)                                      # loci
genome.add("loops", loops)                                    # pairs
genome.add("expression", "expression.tsv", key="gene_name")   # a table, read from the file
genome.add("h3k27ac", "h3k27ac.bw")                           # a handle on a bigWig
genome.add("hic", "hic.cool")                                 # a handle on a contact matrix

genome
# -> Genome 'LNCaP' (hg38): 9 blocks, 1 declared relation
# ->   cre            loci       6 rows
# ->   genes          table      3 rows  key=gene_name
# ->   promoters      loci       3 rows
# ->   snps           loci       4 rows  key=id
# ->   cpgs           loci       3 rows
# ->   loops          pairs      4 rows
# ->   expression     table      3 rows  key=gene_name
# ->   h3k27ac        handle     signal, 1 file(s)
# ->   hic            handle     contacts (matrix), hic.cool
# ->   genes -- promoters  by promoter
```

A `Genes` gives two blocks. `genes` holds the gene records with `gene_name` as the key, and `promoters` holds one window per gene, 1 kb on each side of its start. Expression has no position of its own, so it is a table. It reaches the genome through its key, `gene_name`, which the gene records hold. Its path is read by the extension. The `key` names the column that `genome.genes["KLK3"]` looks a value up in, and the column that other tables meet this one by. A bigWig and a contact matrix are handles. They have no rows, and `genome.measure` reads them onto the rows of other blocks.

---

## 5. Blocks meet by themselves
{: .sec-purple }

Nothing has to be declared. Two blocks with positions meet by overlap. A table with a key meets a table that holds that column, so `expression` meets `genes` on `gene_name`. A gene record stands at its promoter. A pairs block joins the rows at its two ends, and it is named where it is used, as in `genome.cre @ genome.loops @ genome.promoters`.

`genome.measure` reads a handle onto the rows of a block or onto the pairs of rows of a join, and `name=` keeps what it reads in the genome under that name. `genome.hic(resolution=5000)` is the contact matrix read at 5 kb.

```python
genome.measure(genome.cre, genome.h3k27ac, stat="mean", name="ac")                                     # a column of cre
genome.measure(genome.cre @ genome.loops @ genome.cre, genome.hic(resolution=5000), name="contact")    # of the pairs of cre that loops join
genome.measure(genome.cre @ genome.loops @ genome.promoters, genome.hic(resolution=5000), name="contact_p")
```

A pair of rows that loops join carries values. `score` is summed over the loops that join the two rows, `n` counts those loops and `d` is the distance between the midpoints of the two rows. `contact` is the pixel of the contact matrix at those two midpoints.

```python
genome.edges("cre", "cre", "loops")
# ->    cre  cre_2  score  n        d  contact
# -> 0    0      2    8.0  1  40750.0     30.0
# -> 1    1      2    5.0  1  20750.0     20.0
# -> 2    1      3    3.0  1  40750.0      5.0
# -> 3    4      5    2.0  1  30050.0      8.0
```

`genome.relate` declares how two blocks meet when the blocks do not say it, such as a column named differently in each. The [Genome guide]({{ '/guide/genome/' | relative_url }}#declaring-with-relate) shows it.

---

## 6. A question is an expression
{: .sec-navy }

Three operators ask the questions. `a & b` keeps the rows of `a` that meet a row of `b`, `a - b` keeps the rows of `a` that meet none, and `a @ b` joins the two into pairs of rows. Each step computes its rows as it is written. Printing shows the question, then the rows.

**Filter** with `where`.

```python
genome.cre.where("ac > 15")
# -> Chain(LNCaP: cre [ac > 15])
# -> 3 rows of cre
# ->  row chrom  start   end strand   name  signalValue   ac
# ->    1 chr19  31000 31600      .     e2         25.0 22.0
# ->    2 chr19  51700 52400      . p_klk3         40.0 35.0
# ->    3 chr19  71800 72300      . p_klk2         18.0 16.0
```

**Keep rows** with `&` and **drop rows** with `-`. The answer is always rows of the block on the left.

```python
genome.cre & genome.snps.where("P < 5e-8")
# -> Chain(LNCaP: cre [& (snps [P < 5e-8])])
# -> 2 rows of cre
# ->  row chrom  start   end strand name  signalValue   ac
# ->    0 chr19  11000 11600      .   e1         12.0 14.0
# ->    1 chr19  31000 31600      .   e2         25.0 22.0

(genome.cre - genome.promoters).to_pandas()["name"].tolist()
# -> ['e1', 'e2', 'e3', 'e4']
```

A pairs block on the right tests through it. `@` binds tighter than `&` and `-`, so no brackets are needed around it.

```python
# distal regions that loop to a promoter
(genome.cre - genome.promoters) & genome.promoters @ genome.loops
# -> Chain(LNCaP: cre [- promoters] [& promoters @ loops])
# -> 2 rows of cre
# ->  row chrom  start   end strand name  signalValue   ac
# ->    0 chr19  11000 11600      .   e1         12.0 14.0
# ->    1 chr19  31000 31600      .   e2         25.0 22.0

# expressed genes with a methylated CpG in a promoter
expressed = genome.genes & genome.expression.where("tpm > 1")
(expressed & genome.cpgs.where("value > 0.8")).to_pandas()["gene_name"].tolist()
# -> ['KLK2']
```

**Join** with `@`. A join is a table of its pairs, one row of the block it starts from and one row of the block it ends on. A gene is joined through its promoter.

```python
per_gene = genome.genes @ genome.loops @ genome.cre
per_gene
# -> Chain(LNCaP: genes @ promoters @ loops @ cre)
# -> 3 pairs of genes and cre
# ->  genes genes.gene_name  cre cre.chrom  cre.start  cre.end
# ->      0            KLK3    0     chr19      11000    11600
# ->      0            KLK3    1     chr19      31000    31600
# ->      1            KLK2    1     chr19      31000    31600
```

**Aggregate** with `count` and `sum`. They reduce a join to one value per row of the block it starts from.

```python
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

`where` on a join filters the joined pairs when it names their columns.

```python
(genome.cre.where(name="p_klk3") @ genome.loops @ genome.cre).where("loops.contact >= 10")      # regions in strong contact with the KLK3 promoter
# -> Chain(LNCaP: cre [name='p_klk3'] @ loops[contact >= 10] @ cre)
# -> 2 pairs of cre and cre
# ->  cre cre.chrom  cre.start  cre.end  loops.score  loops.n  loops.d  loops.contact  cre_2 cre_2.chrom  cre_2.start  cre_2.end
# ->    2     chr19      51700    52400          8.0        1  40750.0           30.0      0       chr19        11000      11600
# ->    2     chr19      51700    52400          5.0        1  20750.0           20.0      1       chr19        31000      31600

genome.contact.top(1)                  # the kept measurement by its name: the join weighted by it
# -> Chain(LNCaP: cre + loops_contact (cre @ loops.contact @ cre) [top 1])
# -> 1 row of cre
# ->  row chrom  start   end strand   name  signalValue   ac  loops_contact
# ->    2 chr19  51700 52400      . p_klk3         40.0 35.0           50.0
```

**Combine** with `|` and `^`. `a | b` is the rows of either, and `a ^ b` the rows of either that the other does not match.

```python
((genome.cre & genome.snps) | genome.cre.where("ac > 15")).to_pandas()["name"].tolist()
# -> ['e1', 'e2', 'p_klk3', 'p_klk2', 'e3']
((genome.cre & genome.snps) ^ genome.cre.where("ac > 15")).to_pandas()["name"].tolist()
# -> ['e1', 'p_klk3', 'p_klk2', 'e3']
```

A long question is one join. `collect` gives every block of the route, one row per route, and keywords choose the columns of a block.

```python
q = genome.snps.where("P < 5e-8") @ genome.cre @ genome.loops @ expressed

q.collect("promoters", "genes", snps="id", cre="name")
# ->    snps snps.id  cre cre.name  loops.score  loops.n  loops.d  loops.contact_p  promoters  genes genes.gene_name
# -> 0     0     rs1    0       e1          8.0        1  40700.0             30.0          0      0            KLK3
# -> 1     1     rs2    1       e2          5.0        1  20700.0             20.0          0      0            KLK3
# -> 2     1     rs2    1       e2          3.0        1  40700.0              5.0          1      1            KLK2
```

The variants that reach one gene are rows of `snps`. Each operator has a method of the same meaning, `having` for `&`, `lacking` for `-` and `join` for `@`.

```python
genome.snps & (genome.cre & genome.genes["KLK3"] @ genome.loops)
# -> Chain(LNCaP: snps [& (cre [& ((genes [gene_name='KLK3'] @ promoters)) @ loops])])
# -> 2 rows of snps
# ->  row chrom  start   end strand  id            P
# ->    0 chr19  11300 11301      . rs1 3.000000e-12
# ->    1 chr19  31200 31201      . rs2 4.000000e-09

genome.snps.having(genome.cre.having(genome.genes["KLK3"].join(genome.loops))).rows()
# -> array([0, 1])
```

See the [Genome guide]({{ '/guide/genome/' | relative_url }}).

---

## 7. Results leave as frames
{: .sec-navy }

A question is a table. `len`, `shape` and `columns` describe it, `to_pandas`, `to_polars` and `to_arrow` convert it, and polars and pyarrow take it as it is. A join is the table of its pairs. `rows` gives the row numbers and `collect` the routes. Every other table converts itself too.

```python
import polars as pl

strong = genome.cre.where("ac > 15")
len(strong), strong.shape
# -> (3, (3, 8))
strong.to_pandas()["name"].tolist()
# -> ['e2', 'p_klk3', 'p_klk2']
pl.DataFrame(strong).columns
# -> ['row', 'chrom', 'start', 'end', 'strand', 'name', 'signalValue', 'ac']
len(per_gene), per_gene.columns
# -> (3, ['genes', 'genes.gene_name', 'cre', 'cre.chrom', 'cre.start', 'cre.end'])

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
| [Concepts]({{ '/concepts/' | relative_url }}) | Genomic blocks, how they are stored, and the three operators |
| [Genome guide]({{ '/guide/genome/' | relative_url }}) | Every operator with its rules |
| [Loci guide]({{ '/guide/loci/' | relative_url }}) | Positions on the genome and their algebra |
| [Genes guide]({{ '/guide/genes/' | relative_url }}) | Gene records, promoters and isoform selection |
| [Pairs guide]({{ '/guide/bedpe/' | relative_url }}) | Links between two sets of loci, such as loops |
| [API Reference]({{ '/api/' | relative_url }}) | Full signatures |

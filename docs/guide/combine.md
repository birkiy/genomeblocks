---
title: Combining tables
parent: User Guide
layout: default
nav_order: 1
permalink: /guide/combine/
---

# Combining tables
{: .no_toc }

Each dataset is one object: peaks, genes, loops, variant calls, a bigWig. Operators ask questions across them. `a & b` keeps the rows of `a` that meet `b`, `a - b` keeps the rows that meet none, and `a @ b` joins the two.
{: .fs-5 .fw-300 }

## Table of contents
{: .no_toc .text-delta }

1. TOC
{:toc}

The examples run on the small files that the [Quickstart]({{ '/quickstart/' | relative_url }}#0-the-example-files) writes. Outputs follow `# ->`.

---

## Datasets are objects
{: .sec-green }

Read each file with `.read` on its class and hold the result in a variable.

```python
import numpy as np
import pandas as pd
import genomeblocks as gb

cre   = gb.Loci.read("atac.narrowPeak", keep=["name", "signalValue"])
genes = gb.Genes.read("genes.gtf")
snps  = gb.Loci.read("gwas.vcf", keep=["id", "P"])
cpgs  = gb.Loci.read("cpgs.bedGraph", keep=True)
loops = gb.Pairs.read("loops.bedpe")
expression = gb.Table.read("expression.tsv")
h3k27ac = gb.Signal.read("h3k27ac.bw")
hic     = gb.Contacts.read("hic.cool")

cre, loops, genes
# -> (Loci(n=6, chroms=1, sorted, cols=[name, signalValue]), Pairs(n=4, anchors=6, cis=4, trans=0, cols=[name, score]), Genes(3 genes, 3 transcripts, 3 exons))
```

| Read with | Gives |
|---|---|
| `gb.Loci.read(path)` | intervals, each once, with any columns |
| `gb.Pairs.read(path)` | two positions per row, such as loops |
| `gb.Genes.read(path)` | a gene model. A gene stands at its promoter |
| `gb.Variants.read(path)` | the alleles that the samples of a VCF carry |
| `gb.Block(table, at=...)` | records of your own, several at one position if need be |
| `gb.Table.read(path)` | a table without positions |
| `gb.Signal.read(path)` | a value per base. The file stays on disk until it is measured |
| `gb.Contacts.read(path)` | a value per pair of positions. The file stays on disk until it is measured |

Each object keeps every column it came with and carries its own assembly. Several datasets of one kind go in a plain dict.

```python
vcap = gb.Loci.from_records([("chr19", 11_200, 11_900), ("chr19", 51_800, 52_300), ("chr19", 180_000, 180_500)])
peaks = {"LNCaP": cre, "VCaP": vcap}
{line: len(p & snps) for line, p in peaks.items()}
# -> {'LNCaP': 3, 'VCaP': 1}
```

No operator knows which assay produced an object. A question written for ATAC peaks works on ChIP peaks, and one written for HiChIP loops works on any other pairs.

---

## Keep and drop rows
{: .sec-navy }

`a & b` keeps the rows of `a` that overlap a row of `b`, and `a - b` keeps the rows that overlap none. The answer is always rows of `a`, the object on the left, with all its columns.

```python
(cre & snps)["name"].tolist()                       # -> ['e1', 'e2', 'e3']
(cre - snps)["name"].tolist()                       # -> ['p_klk3', 'p_klk2', 'e4']
(snps & cre)["id"].tolist()                         # -> ['rs1', 'rs2', 'rs4']
(cre & snps.where("P < 5e-8"))["name"].tolist()     # -> ['e1', 'e2']
```

The right-hand side may be any object with positions.

| Right-hand side | A row of `a` meets it when it overlaps |
|---|---|
| a `Loci` | a row |
| a `Genes`, or one gene as `genes["KLK3"]` | the promoter of a gene |
| a `Pairs` | either anchor of a pair |
| records (`gb.Block`, `gb.Variants`) | the position of a record |
| a join (`b @ ...`) | a row the join reaches, see [Joins](#joins-with-) |
| a `gb.Locus` or a region string | that region |

```python
(cre & genes)["name"].tolist()                                 # -> ['p_klk3', 'p_klk2']
(cre & genes["KLK3"])["name"].tolist()                         # -> ['p_klk3']
(cre & loops)["name"].tolist()                                 # -> ['e1', 'e2', 'p_klk3', 'p_klk2', 'e3', 'e4']
(cre & "chr19:0-40,000")["name"].tolist()                      # -> ['e1', 'e2']
(cre - gb.Locus("chr19:100,000-200,000"))["name"].tolist()     # -> ['e1', 'e2', 'p_klk3', 'p_klk2']
(genes & cpgs.where("value > 0.8")).cols["gene_name"]         # -> array(['KLK2'], dtype=object)
(loops & snps.where("P < 5e-8"))["name"].tolist()              # -> ['l1', 'l2', 'l3']
```

The answer has the type of the left object: genes give a `Genes`, pairs give a `Pairs` and records give records. A gene meets by its promoter, the window of 1,000 bases on each side of the start of its canonical transcript, or of its longest one when no isoform was selected. `genes["KLK3"]` is the one gene, and it meets by its promoter too. A pair meets by either anchor. Between two `Pairs`, the operators compare loop by loop: two loops meet when both anchors overlap.

### Combine rows with `|`, `^` and `+`

`a | b` is a union. It gives the rows of `a`, then the rows of `b` that overlap no row of `a`, so each site appears once. `a ^ b` gives the rows of each that overlap none of the other. `a + b` puts every row of both together, and an interval that is in both is kept once.

```python
strong   = cre.where("signalValue > 15")
with_snp = cre & snps

(strong | with_snp)["name"].tolist()      # -> ['e2', 'p_klk3', 'p_klk2', 'e1', 'e3']
(strong ^ with_snp)["name"].tolist()      # -> ['p_klk3', 'p_klk2', 'e1', 'e3']
(strong + with_snp)["name"].tolist()      # -> ['e2', 'p_klk3', 'p_klk2', 'e1', 'e3']
```

The two cell lines of the dict compare the same way. A column that one side lacks is empty (NaN) on the rows of the other.

```python
(cre | vcap).to_pandas()
# ->    chrom   start     end strand    name  signalValue
# -> 0  chr19   11000   11600      .      e1         12.0
# -> 1  chr19   31000   31600      .      e2         25.0
# -> 2  chr19   51700   52400      .  p_klk3         40.0
# -> 3  chr19   71800   72300      .  p_klk2         18.0
# -> 4  chr19  121000  121500      .      e3          6.0
# -> 5  chr19  151000  151600      .      e4          9.0
# -> 6  chr19  180000  180500      .     NaN          NaN
len(cre + vcap)                           # -> 9
(cre - vcap)["name"].tolist()             # -> ['e2', 'p_klk2', 'e3', 'e4']   open in LNCaP only
```

`|` and `^` take the same right-hand sides as `&`. `+` takes an object of the same kind: two `Loci`, two `Pairs`, or two sets of records. These three belong to tables, so a join on the left takes none of them.

---

## Joins with `@`
{: .sec-navy }

`a @ b` is a join: the pairs of rows that meet, one row of `a` and one row of `b`. It prints as a table of its pairs.

```python
snps @ cre
# -> Chain(loci @ loci_2)
# -> 3 pairs of loci and loci_2
# ->  loci loci.chrom  loci.start  loci.end loci.strand  id            P  loci_2 loci_2.chrom  loci_2.start  loci_2.end loci_2.strand name  signalValue
# ->     0      chr19       11300     11301           . rs1 3.000000e-12       0        chr19         11000       11600             .   e1         12.0
# ->     1      chr19       31200     31201           . rs2 4.000000e-09       1        chr19         31000       31600             .   e2         25.0
# ->     3      chr19      121100    121101           . rs4 2.000000e-03       4        chr19        121000      121500             .   e3          6.0
```

Each step of a join has a label for its kind: `loci`, then `loci_2` for a second `Loci`, `pairs`, `genes`, `promoters`, `anchors`, `records`, `positions`. The columns of a step are written after its label, as `loci.start`.

### Through pairs

Pairs named between two objects join them. A row of `a` and a row of `b` are joined when one anchor of a pair overlaps the first and the other anchor overlaps the second.

```python
cre @ loops @ genes
# -> Chain(loci @ pairs @ promoters @ genes)
# -> 3 pairs of loci and genes
# ->  loci loci.chrom  loci.start  loci.end loci.strand name  signalValue  score  n       d  promoters promoters.chrom  promoters.start  promoters.end promoters.strand  genes genes.chrom  genes.start  genes.end genes.strand  tss_start gene_id gene_name      gene_type
# ->     0      chr19       11000     11600           .   e1         12.0    8.0  1 40700.0          0           chr19            51000          53001                +      0       chr19        52000      58000            +      52000      G1      KLK3 protein_coding
# ->     1      chr19       31000     31600           .   e2         25.0    5.0  1 20700.0          0           chr19            51000          53001                +      0       chr19        52000      58000            +      52000      G1      KLK3 protein_coding
# ->     1      chr19       31000     31600           .   e2         25.0    3.0  1 40700.0          1           chr19            71000          73001                +      1       chr19        72000      77000            +      72000      G2      KLK2 protein_coding
```

A join row is a pair of rows, here a region and a gene. It carries the columns of the pairs that join them.

| Column | Value |
|---|---|
| each number column of the pairs, such as `score` | the sum over the pairs that join the two rows |
| `n` | the number of those pairs |
| `d` | the distance between the midpoints of the two rows, `inf` when they lie on two chromosomes |

A gene is reached through its promoter, so `promoters` is a step of the join. `a @ L @ a` joins an object to itself, the rows at the two ends of each pair, and never a row to itself. A longer route reads on, as `snps @ cre @ loops @ genes`.

A row meets an anchor where they overlap. For anchors that are bins of a fixed size, or single bases, `loops.resize(r)` gives the same loops with anchors of `r` bases on each side of each anchor's midpoint.

```python
len(cre @ loops @ cre), len(cre @ loops.resize(1000) @ cre)   # -> (8, 6)
```

The pair of `e3` and `e4` is gone: the resized anchor near `e3` runs from 121,500 to 123,500, and `e3` ends at 121,500.

### Left open

`a @ loops` stops at the pairs. It is the rows of `a` seen through the pairs, each joined to the anchor at the other end.

```python
cre @ loops
# -> Chain(loci @ pairs)
# -> 8 pairs of loci and anchors
# ->  loci loci.chrom  loci.start  loci.end loci.strand   name  signalValue  score  n       d  anchors anchors.chrom  anchors.start  anchors.end anchors.strand
# ->     0      chr19       11000     11600           .     e1         12.0    8.0  1 41200.0        2         chr19          50000        55000              .
# ->     1      chr19       31000     31600           .     e2         25.0    5.0  1 21200.0        2         chr19          50000        55000              .
# ->     1      chr19       31000     31600           .     e2         25.0    3.0  1 41200.0        3         chr19          70000        75000              .
# ->     2      chr19       51700     52400           . p_klk3         40.0    8.0  1 39550.0        0         chr19          10000        15000              .
# ->     2      chr19       51700     52400           . p_klk3         40.0    5.0  1 19550.0        1         chr19          30000        35000              .
# ->     3      chr19       71800     72300           . p_klk2         18.0    3.0  1 39550.0        1         chr19          30000        35000              .
# ->     4      chr19      121000    121500           .     e3          6.0    2.0  1 31250.0        5         chr19         150000       155000              .
# ->     5      chr19      151000    151600           .     e4          9.0    2.0  1 28800.0        4         chr19         120000       125000              .
```

### A join inside `&` and `-`

A join on the left of `&` or `-` answers with rows of the object it starts from. A join on the right is tested on the rows it reaches. `@` binds tighter than `&` and `-`, so `cre & genes @ loops` needs no brackets.

```python
((cre @ loops) & genes)["name"].tolist()           # -> ['e1', 'e2']   regions that loop to a promoter
(cre & genes @ loops)["name"].tolist()             # -> ['e1', 'e2']   the same
(cre & genes["KLK2"] @ loops)["name"].tolist()     # -> ['e2']   regions that loop to the promoter of KLK2
((cre - genes) & genes @ loops)["name"].tolist()   # -> ['e1', 'e2']   off every promoter, looped to one
(cre & (cre @ loops @ snps))["name"].tolist()      # -> ['e1', 'e2', 'e3']   regions that loop to a SNP
```

Python sets the order of the operators. `@` binds tighter than `-`, and `-` binds tighter than `&`. So `a & b - c` is `a & (b - c)`. Write `(a & b) - c` for the rows of `a & b` that miss `c`.

---

## Reduce a join
{: .sec-navy }

`count`, `sum`, `max`, `min` and `mean` reduce a join to a numpy array, one value per row of the object it starts from.

```python
gc = genes @ loops @ cre
gc.count()                       # -> array([2, 1, 0])
gc.sum("signalValue")            # -> array([37., 25.,  0.])
gc.sum("score")                  # -> array([13.,  3.,  0.])
gc.max("signalValue")            # -> array([25., 25., nan])
gc.mean("signalValue")           # -> array([18.5, 25. ,  nan])
gc.count(by="loci")              # -> array([1, 2, 0, 0, 0, 0])   per region
```

KLK3 loops to `e1` and `e2`, KLK2 to `e2`, and KLK4 to nothing. `sum` gives 0 to a row joined to nothing, and `max`, `min` and `mean` give NaN. NaN values are left out. `by=` names the label of the last step, and the join is then reduced per row of that object.

A column that only one step has is written bare, as `signalValue` above. A name that two steps share is written after the label of its step.

```python
cc = cre @ loops @ cre
cc.sum("loci_2.signalValue")                 # -> array([40., 58., 37., 25.,  9.,  6.])   signal of the regions each one loops to
cc.where("d < 30_000").count()               # -> array([0, 1, 1, 0, 0, 0])
cc.where("loci_2.signalValue > 30").count()  # -> array([1, 1, 0, 0, 0, 0])
```

`where` on a join keeps the join rows for which the expression holds. It reads the same columns as `sum`.

### Every column with `collect`

`collect()` is the join as a DataFrame, one row per join row, with the columns of every step. `collect(once=True)` lists each unordered pair of one object once.

```python
cc.collect(once=True)[["loci", "loci.name", "loci_2.name", "score", "d"]]
# ->    loci loci.name loci_2.name  score        d
# -> 0     0        e1      p_klk3    8.0  40750.0
# -> 1     1        e2      p_klk3    5.0  20750.0
# -> 2     1        e2      p_klk2    3.0  40750.0
# -> 3     4        e3          e4    2.0  30050.0

t = (snps.where("P < 5e-8") @ cre @ loops @ genes).collect()
t[["id", "name", "score", "gene_name"]]
# ->     id name  score gene_name
# -> 0  rs1   e1    8.0      KLK3
# -> 1  rs2   e2    5.0      KLK3
# -> 2  rs2   e2    3.0      KLK2
```

The columns `loci`, `loci_2`, `genes` and so on hold row numbers of each object. From here a condition between two ends of a route is one more line of pandas.

### A join as a sparse array

A join is also a matrix, with one row per row of the object it starts from and one column per row of the object it ends on. `array()` gives it as a scipy sparse array (`csr_array`). A number column written after the pairs, as `loops.score`, is the weight of the join, and `array()` and `sum()` then read it.

```python
w = cre @ loops.score @ cre
m = w.array()
type(m).__name__, m.shape, m.nnz        # -> ('csr_array', (6, 6), 8)
m.toarray()[1]                          # -> array([0., 0., 5., 3., 0., 0.])
w.sum()                                 # -> array([ 8.,  8., 13.,  3.,  2.,  2.])
cc.array().toarray()[1]                 # -> array([0, 0, 1, 1, 0, 0], dtype=int8)
cc.array("score").toarray()[1]          # -> array([0., 0., 5., 3., 0., 0.])
```

An entry is the weight summed over the pairs that join the two rows, each pair once. Without a weight it is 1. An object joined to itself gives a symmetric array with an empty diagonal. `array("score")` names the weight when the array is asked for.

From there it is plain linear algebra. Genes by regions, times the signal of each region, gives the summed signal of the regions each gene contacts, weighted by loop score. `join @ values` is the same product without asking for the array, and `values @ join` goes the other way.

```python
C = (genes @ loops.score @ cre).array()
C.toarray()
# -> array([[8., 5., 0., 0., 0., 0.],
# ->        [0., 3., 0., 0., 0., 0.],
# ->        [0., 0., 0., 0., 0., 0.]])
a = cre["signalValue"]
C @ a                                   # -> array([221.,  75.,   0.])
(genes @ loops.score @ cre) @ a         # -> array([221.,  75.,   0.])
(C * a).toarray()                       # each entry weighed by the signal of its region
# -> array([[ 96., 125.,   0.,   0.,   0.,   0.],
# ->        [  0.,  75.,   0.,   0.,   0.,   0.],
# ->        [  0.,   0.,   0.,   0.,   0.,   0.]])
```

On a sparse array `@` is the matrix product and `*` multiplies entry by entry. The product is plain arithmetic, so a NaN value stays NaN where it is used, where `sum` leaves it out.

---

## Measure signal and contacts
{: .sec-purple }

A handle names a file and how it is read: `gb.Signal.read` for bigWigs, `gb.Contacts.read` for a contact matrix or read pairs. Nothing is opened until an object measures it. `measure` returns a numpy array and stores nothing. Assign the array as a column to keep it.

### Signal

`loci.measure(signal)` gives one value per row.

```python
cre.measure(h3k27ac)                                   # -> array([14. , 22. , 35. , 16. ,  1.5,  3. ])
cre["ac"] = cre.measure(h3k27ac)
cre.where("ac > 15")["name"].tolist()                  # -> ['e2', 'p_klk3', 'p_klk2']

covered = gb.Signal.read("h3k27ac.bw", stat="coverage", r=500)
cre.measure(covered)                                   # -> array([0.6, 0.6, 0.7, 0.5, 0.5, 0.6])
cre.measure(covered, r=1000)                           # -> array([0.3 , 0.3 , 0.35, 0.25, 0.25, 0.3 ])
```

| Option | Effect |
|---|---|
| `stat` | `mean` (the default), `min`, `max`, `sum`, `std` or `coverage` over the bases of each row |
| `r` | reads the `r` bases on each side of each row's midpoint, in place of the row |
| `missing` | the value for a row without data, NaN by default |

The options go to `gb.Signal.read` once, or to `measure` per call, and an option given in the call wins. Several bigWig paths in one handle, `gb.Signal.read(["rep1.bw", "rep2.bw"])`, are averaged with NaN left out. A large read runs in several processes, and the values are the same for any number of them.

`profile` reads each row in bins, as an array of rows by bins. A row on the `-` strand reads 5' to 3'. `gb.Locus(...).profile` reads one region.

```python
p = cre.profile(h3k27ac, r=1000, bins=4, missing=0)
p.shape                                                # -> (6, 4)
p[:2]
# -> array([[ 0., 14., 14.,  0.],
# ->        [ 0., 22., 22.,  0.]])
gb.Locus("chr19:51,000-53,000").profile(h3k27ac, bins=4)   # -> array([nan, 35., 35., nan])
genes.measure(h3k27ac, r=2500)                         # -> array([35., 16., nan])
```

A gene is measured at its promoter, and records at their positions, one value per gene or record.

### Contacts

On pairs, `measure` reads the contact between the two anchors of each pair. On a join through pairs, it reads the contact between the two joined rows, one value per join row. A value per join row can be set as a column of the join and then reduced like any other column.

```python
loops.measure(hic)                                     # -> array([30., 20.,  5.,  8.])
loops["pixel"] = loops.measure(hic)
loops.where("pixel >= 10")["name"].tolist()            # -> ['l1', 'l2']

promoters = genes.promoters(r=1000)
cp = cre @ loops @ promoters
cp.measure(hic)                                        # -> array([30., 20.,  5.])
cp["contact"] = cp.measure(hic)
cp.sum("contact")                                      # -> array([30., 25.,  0.,  0.,  0.,  0.])
cp.collect()[["name", "gene_name", "contact"]]
# ->   name gene_name  contact
# -> 0   e1      KLK3     30.0
# -> 1   e2      KLK3     20.0
# -> 2   e2      KLK2      5.0
cp.measure(gb.Contacts.read("hichip.allValidPairs", flank=500))   # -> array([6., 4., 2.])
```

A value is read between the two ends of a join of two steps. A join to genes has three (`loci`, `promoters`, `genes`), so contacts with genes are measured on their promoter windows: `genes.promoters(r)` is a `Loci` of the windows around the gene and transcript starts, with the gene columns and `transcript_id`, so each value comes with its gene.

The value from a contact matrix is one pixel. Its row is the bin of one row's midpoint and its column the bin of the other's. It is the count the file stores there, and 0 where the file stores no pixel. Read pairs, the valid pairs of a Hi-C or HiChIP run, are counted straight from the file, at base-pair resolution and with no bins. An end of a read pair belongs to the row that holds it, else to the nearest row within `flank` bases, else to no row. The value of two rows is the number of read pairs with one end belonging to each. The counts are raw: nothing is shared, split or divided.

| Option | For | Effect |
|---|---|---|
| `resolution` | a matrix | picks the matrix of an `.mcool`. A file with one resolution needs none |
| `balance` | a matrix | `True` multiplies the count by the `weight` of the two bins. A string names another column of the bin table |
| `share` | a matrix | divides each pixel equally among the pairs that fall in it, so each pixel counts once in a sum |
| `flank` | read pairs | how far an end outside every row may lie from the row it belongs to. It has no default. `flank=0` counts inside the rows only |
| `min_distance` | read pairs | leaves out a read pair whose ends lie fewer bases apart on one chromosome, 1,000 by default |

`"file.mcool::resolutions/5000"` names one group of an `.mcool`. HiC-Pro allValidPairs, Juicer medium and 4DN `.pairs` files are read as they are.

---

## Records
{: .sec-green }

A `Loci` holds each interval once. Records are for data with several rows at one position, or rows that stand at the rows of another object: motif hits in peaks, the variant calls of many patients, the guides of a CRISPR screen. A record is a table row with all its columns, and it stands at a position. It takes the same verbs as a `Loci`.

`gb.Block(table, at=...)` makes records of a table. `at` is a `Loci` with `rows=`, a column of row numbers of it (`-1` for a record that stands nowhere), or the position columns of the table itself.

```python
hits = pd.DataFrame({"tf": ["AR", "FOXA1", "AR", "HOXB13"], "region": [0, 0, 1, 4], "score": [11.2, 9.4, 8.1, 7.7]})
hits = gb.Block(hits, at=cre, rows="region")
len(hits), len(hits.at)                                        # -> (4, 6)
(hits & snps.where("P < 5e-8"))["tf"].tolist()                 # -> ['AR', 'FOXA1', 'AR']
(cre & hits.where(tf="AR"))["name"].tolist()                   # -> ['e1', 'e2']
(genes & hits.where(tf="AR") @ loops).cols["gene_name"]        # -> array(['KLK3', 'KLK2'], dtype=object)
(genes @ loops.score @ hits.where(tf="AR")).sum()              # -> array([13.,  3.,  0.])
```

The last line is the loop score each gene receives from AR hits. `hits.at` is the `Loci` the records stand at.

```python
calls = pd.DataFrame({"chrom": ["chr19"] * 4, "start": [11300, 11300, 31200, 121100], "end": [11301, 11301, 31201, 121101],
                      "sample": ["P1", "P2", "P2", "P1"], "genotype": ["0/1", "1/1", "0/1", "0/1"]})
calls = gb.Block(calls, at=("chrom", "start", "end"))
len(calls), len(calls.at)                                      # -> (4, 3)
(cre & calls.where(sample="P2"))["name"].tolist()              # -> ['e1', 'e2']
(calls & cre.where(name="e1"))["sample"].tolist()              # -> ['P1', 'P2']
```

Four records stand at three positions. A sample is a column like any other.

### Variant calls of a cohort

`gb.Variants.read` reads a VCF with one sample column per patient. Each record is one alternate allele that a sample carries, standing at the reference bases it changes. `Loci.read` reads the sites of a VCF, one row per line. `Variants.read` reads the alleles.

```python
from pathlib import Path
Path("tumors.vcf").write_text(
    "##fileformat=VCFv4.2\n"
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tP1\tP2\tP3\tP4\n"
    "chr19\t11301\t.\tA\tG\t.\tPASS\t.\tGT\t0/1\t1/1\t0/0\t./.\n"
    "chr19\t31201\t.\tCAG\tC,CA\t.\tPASS\t.\tGT\t1/2\t0/0\t0|2\t0/0\n"
    "chr19\t52001\t.\tG\tA\t.\tPASS\t.\tGT\t0/0\t0/1\t./.\t0/0\n"
    "chr19\t72001\t.\tC\tT\t.\tPASS\t.\tGT\t0/0\t1/1\t0/1\t./.\n"
    "chr19\t96001\t.\tT\tTA\t.\tPASS\t.\tGT\t0/1\t0/0\t0/0\t0/0\n"
    "chr19\t200001\t.\tG\tT\t.\tPASS\t.\tGT\t0/0\t0/0\t0/1\t0/0\n")
tumors = gb.Variants.read("tumors.vcf")
tumors.to_pandas()[["sample", "start", "end", "pos", "ref", "alt", "type", "dosage"]]
# ->   sample   start     end     pos  ref alt       type  dosage
# -> 0     P1   11300   11301   11301    A   G        snv       1
# -> 1     P2   11300   11301   11301    A   G        snv       2
# -> 2     P1   31201   31203   31201  CAG   C   deletion       1
# -> 3     P1   31202   31203   31201  CAG  CA   deletion       1
# -> 4     P3   31202   31203   31201  CAG  CA   deletion       1
# -> 5     P2   52000   52001   52001    G   A        snv       1
# -> 6     P2   72000   72001   72001    C   T        snv       2
# -> 7     P3   72000   72001   72001    C   T        snv       1
# -> 8     P1   96000   96001   96001    T  TA  insertion       1
# -> 9     P3  200000  200001  200001    G   T        snv       1
```

The genotype `1/2` gives two records, one per allele, and `dosage` counts the copies of the allele. Homozygous reference and missing genotypes give none. `start` and `end` come from the alleles cut to their shortest form, so the deletion `CAG>CA` stands at the one base it deletes. `samples=` chooses sample columns, `keep=` and `fields=` add INFO and FORMAT keys, and `within=` keeps only the records that overlap a `Loci`.

A per-patient matrix is a product. `indicator("sample", levels=patients)` gives a sparse matrix of records by patients, one column per patient in the order given, and the join of regions and records times that matrix counts the records of each patient in each region. With `tumors.dosage` as the weight, it sums their dosage.

```python
(cre & tumors)["name"].tolist()          # -> ['e1', 'e2', 'p_klk3', 'p_klk2']
patients = ["P1", "P2", "P3", "P4"]     # the sample columns of the file
M, samples = tumors.indicator("sample", levels=patients)
((cre @ tumors).array() @ M).toarray()
# -> array([[1, 1, 0, 0],
# ->        [2, 0, 1, 0],
# ->        [0, 1, 0, 0],
# ->        [0, 1, 1, 0],
# ->        [0, 0, 0, 0],
# ->        [0, 0, 0, 0]], dtype=int8)
((cre @ tumors.dosage).array() @ M).toarray()
# -> array([[1., 2., 0., 0.],
# ->        [2., 0., 1., 0.],
# ->        [0., 1., 0., 0.],
# ->        [0., 2., 1., 0.],
# ->        [0., 0., 0., 0.],
# ->        [0., 0., 0., 0.]])
```

P1 carries two alleles in `e2`, and P2 two copies of the variant in `e1`. P4 carries no variant, and its column is all zeros. Without `levels`, the columns are the distinct values the records hold, sorted, so P4 would have no column.

The same product through genes asks whether the promoters of AR-regulated genes carry variants, and in which patients.

```python
targets = genes.where(gene_name=["KLK3", "KLK2"])
(targets & tumors).cols["gene_name"]                     # -> array(['KLK3', 'KLK2'], dtype=object)
(tumors & targets).to_pandas()[["sample", "pos", "alt", "dosage"]]
# ->   sample    pos alt  dosage
# -> 0     P2  52001   A       1
# -> 1     P2  72001   T       2
# -> 2     P3  72001   T       1
((targets @ tumors.dosage).array() @ M).toarray()
# -> array([[0., 1., 0., 0.],
# ->        [0., 2., 1., 0.]])
```

A genotype with no called allele (`./.`) is not an allele, so the calls leave it out. `genotypes="missing"` reads those genotypes as records of their own, standing at the bases of REF. They tell a patient called without a variant from a patient not called at all. With the same `levels`, their matrix has the same columns as the matrix of the calls.

```python
uncalled = gb.Variants.read("tumors.vcf", genotypes="missing")
uncalled.to_pandas()[["sample", "start", "end"]]
# ->   sample  start    end
# -> 0     P4  11300  11301
# -> 1     P3  52000  52001
# -> 2     P4  72000  72001
U, _ = uncalled.indicator("sample", levels=patients)
((cre @ uncalled).array() @ U).toarray()
# -> array([[0, 0, 0, 1],
# ->        [0, 0, 0, 0],
# ->        [0, 0, 1, 0],
# ->        [0, 0, 0, 1],
# ->        [0, 0, 0, 0],
# ->        [0, 0, 0, 0]], dtype=int8)
```

In `e1`, P1 and P2 carry the variant, P4 was not called, and P3 is the one patient known to carry none.

### A kind of records of your own

A subclass of `gb.Block` is a kind of records with a name of its own. A subset keeps the class.

```python
class Screen(gb.Block):
    """A CRISPRi screen: one record per guide, standing at the window it targets."""

windows = gb.Loci.from_records([("chr19", 11_200, 11_400), ("chr19", 121_200, 121_400)])
guides  = pd.DataFrame({"guide": ["g1", "g2", "g3"], "target": [0, 0, 1], "effect": [-0.8, -0.6, 0.1]})
screen  = Screen(guides, at=windows, rows="target")
(cre & screen.where("effect < -0.5"))["name"].tolist()   # -> ['e1']
type(screen.where("effect < -0.5")).__name__             # -> 'Screen'
```

---

## Tables without positions
{: .sec-green }

A `gb.Table`, a DataFrame or a dict of columns has no position, so it meets nothing by itself. `attach(table, on=key)` matches its rows to an object by a key column and gives a new object with the columns of the table. A key the object has and the table lacks gets NaN.

```python
genes = genes.attach(expression, on="gene_name")
genes.cols["tpm"]                                                           # -> array([8.5e+02, 3.1e+02, 4.0e-01])
(genes.where("tpm > 1") - cpgs.where("value > 0.8")).cols["gene_name"]      # -> array(['KLK3'], dtype=object)
```

On a `Genes`, a key of the gene records (such as `gene_name`) adds columns to the genes, read with `genes.cols[...]`, and a key of the transcripts (`transcript_id`) adds them to the transcripts.

A table of key pairs, such as eQTL results, becomes pairs with `gb.Pairs.link`. Each row gives a pair from every row of `a` with its first key to every row of `b` with its second. The columns of the table are columns of the pairs.

```python
eqtl = pd.DataFrame({"id": ["rs1", "rs2", "rs2"], "gene_name": ["KLK3", "KLK2", "KLK4"], "beta": [0.4, -0.2, 0.1]})
qtl = gb.Pairs.link(eqtl, snps, genes, on=("id", "gene_name"))
qtl.to_pandas()[["chrom1", "start1", "end1", "start2", "end2", "id", "gene_name", "beta"]]
# ->   chrom1  start1   end1  start2   end2   id gene_name  beta
# -> 0  chr19   11300  11301   51000  53001  rs1      KLK3   0.4
# -> 1  chr19   31200  31201   71000  73001  rs2      KLK2  -0.2
# -> 2  chr19   31200  31201   94999  97000  rs2      KLK4   0.1
(genes @ qtl @ snps).sum("beta")                         # -> array([ 0.4, -0.2,  0.1])
(cre & genes["KLK2"] @ qtl)["name"].tolist()            # -> ['e2']
```

A gene stands at its promoter, so the second anchor of each pair is a promoter window. A row of the table whose key matches nothing gives no pair, and a warning counts those rows.

---

## Choose rows
{: .sec-green }

`where` keeps the rows for which an expression over the columns holds. A keyword tests equality, and a list tests membership. `top(n, by)` keeps the `n` rows with the highest values of a column or of an array, highest first. `sample(n, seed=)` draws rows at random, in table order.

```python
cre.where("signalValue > 10 and start < 60_000")["name"].tolist()   # -> ['e1', 'e2', 'p_klk3']
cre.where(name=["e1", "e3"])["name"].tolist()            # -> ['e1', 'e3']
cre.top(2, "signalValue")["name"].tolist()               # -> ['p_klk3', 'e2']
cre.top(2, -cre.lengths)["name"].tolist()                # -> ['p_klk2', 'e3']   the two shortest
loops.top(2, "score")["name"].tolist()                   # -> ['l1', 'l2']
cre.sample(3, seed=1)["name"].tolist()                   # -> ['e2', 'p_klk3', 'e3']
```

A `Loci` also has `chrom`, `start`, `end`, `strand` and `length` in an expression, and pairs have `chrom1` to `end2` and `distance`.

`shuffle(seed=)` places each interval at a random position of its assembly, keeping its length, strand and columns. It needs the chromosome sizes, so the table is read with an `Assembly` that holds them.

```python
hg38 = gb.Assembly.from_sizes({"chr19": 58_617_616}, name="hg38")
cre38 = gb.Loci.read("atac.narrowPeak", keep=["name"], assembly=hg38)
background = cre38.shuffle(seed=0)
background.lengths.tolist() == cre38.lengths.tolist()    # -> True
len(snps & background)                                   # -> 0
```

---

## Assemblies
{: .sec-purple }

Each object carries its `Assembly`. Two objects whose assemblies carry different names do not combine: every operator between them raises, and the error says how to fix it. An object without an assembly name combines with any other.

```python
hg19 = gb.Assembly.from_sizes({"chr19": 59_128_983}, name="hg19")
old = gb.Loci.read("gwas.vcf", keep=["id"], assembly=hg19)
try:
    cre38 & old
except ValueError as error:
    print(error)
# -> the two objects are on different assemblies, 'hg38' and 'hg19': coordinates of one genome build do not compare with those of another (lift one over first, Loci.liftover)
len(cre38 & snps)                                        # -> 3
```

---

## One question, any dataset
{: .sec-green }

A question names objects, never file formats. A function of objects therefore works on any dataset of the right kinds.

```python
def variants_reaching(snps, cre, loops, genes, gene):
    return snps & (cre & genes[gene] @ loops)

variants_reaching(snps, cre, loops, genes, "KLK2")["id"].tolist()   # -> ['rs2']
```

Swap the peaks behind `cre`, or the loops behind `loops`, and the function is unchanged. The same holds for every entry of a dict of cell lines.

---

## See also
{: .sec-green }

- [Join API]({{ '/api/chain/' | relative_url }}) — what `@` returns and everything on it.
- [Handles API]({{ '/api/handles/' | relative_url }}) — `gb.Signal`, `gb.Contacts` and the options of `measure` and `profile`.
- [Records API]({{ '/api/records/' | relative_url }}) — `gb.Block`, `gb.Variants` and `gb.Table`.
- [Loci]({{ '/guide/loci/' | relative_url }}), [Genes]({{ '/guide/genes/' | relative_url }}) and [Pairs]({{ '/guide/bedpe/' | relative_url }}) — each object on its own.

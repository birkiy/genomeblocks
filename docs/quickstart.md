---
title: Quickstart
layout: default
nav_order: 3
---

# Quickstart
{: .no_toc }

One short path through `genomeblocks`. Read each dataset as an object, combine objects with operators, measure signal and contacts onto their rows, and reduce a join to one value per row.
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

pd.DataFrame(genes.genes)                # the gene records, with their pointers
# ->   gene_id gene_name       gene_type  strand  span  tss
# -> 0      G1      KLK3  protein_coding       1     0    0
# -> 1      G2      KLK2  protein_coding       1     1    1
# -> 2      G3      KLK4  protein_coding       2     2    2
genes.cols["gene_name"]                  # -> array(['KLK3', 'KLK2', 'KLK4'], dtype=object)

genes.promoters(1000).to_pandas()        # 1 kb on each side of each start site, with the gene columns
# ->    chrom  start    end strand gene_id gene_name       gene_type transcript_id
# -> 0  chr19  51000  53001      +      G1      KLK3  protein_coding          G1.1
# -> 1  chr19  71000  73001      +      G2      KLK2  protein_coding          G2.1
# -> 2  chr19  94999  97000      -      G3      KLK4  protein_coding          G3.1
```

The `tss` column of a gene record is a row number of `genes.tss`, so following the pointer is array indexing. `genes["KLK3"]` is one gene. It prints as a gene, and in an operator it meets other objects at its promoter.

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

narrow = loops.resize(500)  # anchors of 500 bases on each side of each anchor's midpoint
narrow.anchors.to_records()[:2]
# -> [('chr19', 12000, 13000, '.'), ('chr19', 32000, 33000, '.')]
```

See the [Pairs guide]({{ '/guide/bedpe/' | relative_url }}).

---

## 4. Objects combine with operators
{: .sec-purple }

`a & b` keeps the rows of `a` that meet a row of `b`, and `a - b` keeps the rows of `a` that meet none. The answer is always rows of the object on the left, with its columns. The right-hand side may be a `Loci`, a `Genes` (it meets at the promoter of each gene, 1 kb on each side of the start site), one gene such as `genes["KLK3"]`, a `Pairs` (it meets at either anchor), a region string or a `Locus`.

```python
(cre & sites.where("P < 5e-8"))["name"]       # -> array(['e1', 'e2'], dtype=object)
(cre - genes)["name"]                          # -> array(['e1', 'e2', 'e3', 'e4'], dtype=object)
(cre & genes["KLK3"])["name"]                  # -> array(['p_klk3'], dtype=object)
(cre & "chr19:30,000-60,000")["name"]          # -> array(['e2', 'p_klk3'], dtype=object)
```

`genes @ loops` is the genes seen through the loops at their promoters: the rows at the other ends of those loops. On the right of `&` it keeps the rows those loops reach. `@` binds tighter than `&` and `-`, so no brackets are needed around it.

```python
# distal regions that loop to a promoter
((cre - genes) & genes @ loops)["name"]       # -> array(['e1', 'e2'], dtype=object)
```

`a | b` is the rows of `a`, then the rows of `b` that meet no row of `a`, so each site appears once. `a ^ b` is the rows of either that meet none of the other, and `a + b` is every row of both.

```python
strong = cre.where("signalValue > 15")
((cre & sites) | strong)["name"]       # -> array(['e1', 'e2', 'e3', 'p_klk3', 'p_klk2'], dtype=object)
((cre & sites) ^ strong)["name"]       # -> array(['e1', 'e3', 'p_klk3', 'p_klk2'], dtype=object)
len(cre | sites), len(cre + sites)     # -> (7, 10)
```

Each object carries its assembly, and two objects on differently labelled assemblies do not combine. See [Concepts]({{ '/concepts/' | relative_url }}#one-assembly-per-table-checked-on-contact).

---

## 5. A table without positions joins by a key
{: .sec-purple }

Expression has no position of its own. It is a `Table`, and `attach` matches its columns to the rows of an object on a key column that both hold. The gene model then carries `tpm`, and every operator can filter on it.

```python
expression = gb.Table.read("expression.tsv")
genes = genes.attach(expression, on="gene_name")
genes.cols["tpm"]
# -> array([8.5e+02, 3.1e+02, 4.0e-01])

# expressed genes with a methylated CpG in a promoter
expressed = genes.where("tpm > 1")
(expressed & cpgs.where("value > 0.8")).cols["gene_name"]
# -> array(['KLK2'], dtype=object)
```

---

## 6. A join is the pairs of rows that meet
{: .sec-navy }

`a @ b` joins two objects into pairs of rows that overlap, and `a @ loops @ b` into pairs of rows with a loop between them, one end on each. A gene is joined through its promoter. `collect` returns the pairs as a DataFrame with the columns of every step.

```python
per_gene = genes @ loops @ cre
len(per_gene)                                                   # -> 3
per_gene.collect()[["gene_name", "name", "score", "n", "d"]]
# ->   gene_name name  score  n        d
# -> 0      KLK3   e1    8.0  1  40700.0
# -> 1      KLK3   e2    5.0  1  20700.0
# -> 2      KLK2   e2    3.0  1  40700.0
```

A pair of rows that loops join carries the sum of each numeric loop column, here `score`, the number of loops `n` between the two rows and the distance `d` between their midpoints. A column that only one step has is written bare. A name that two steps share is written `label.column`, with labels by kind: `genes`, `promoters`, `pairs`, `loci`, and `loci_2` for a second `Loci`.

**Reduce** with `count`, `sum`, `max`, `min` and `mean`. Each returns a numpy array with one value per row of the object the join starts from, and `by=` reduces per row of the object it ends on. Assign the array to keep it as a column.

```python
per_gene.count()                 # -> array([2, 1, 0])               regions per gene: KLK3, KLK2, KLK4
per_gene.sum("score")            # -> array([13.,  3.,  0.])
per_gene.count(by="loci")        # -> array([1, 2, 0, 0, 0, 0])      genes per region

genes["loop_score"] = per_gene.sum("score")
genes.top(2, "loop_score").cols["gene_name"]
# -> array(['KLK3', 'KLK2'], dtype=object)
```

`where` on a join keeps the pairs a condition holds for, and `array` gives the join as a scipy sparse array, rows of the left object by rows of the right one, weighted by a column when one is named.

```python
per_gene.where("signalValue > 20").collect()[["gene_name", "name", "signalValue"]]
# ->   gene_name name  signalValue
# -> 0      KLK3   e2         25.0
# -> 1      KLK2   e2         25.0

per_gene.array("score").toarray()
# -> array([[8., 5., 0., 0., 0., 0.],
# ->        [0., 3., 0., 0., 0., 0.],
# ->        [0., 0., 0., 0., 0., 0.]])
```

A long question is one join, and `collect` gives one row per route.

```python
q = sites.where("P < 5e-8") @ cre @ loops @ expressed
q.collect()[["id", "name", "score", "gene_name", "tpm"]]
# ->     id name  score gene_name    tpm
# -> 0  rs1   e1    8.0      KLK3  850.0
# -> 1  rs2   e2    5.0      KLK3  850.0
# -> 2  rs2   e2    3.0      KLK2  310.0
```

The variants that reach one gene are rows of `sites`.

```python
(sites & (cre & genes["KLK3"] @ loops))["id"]  # -> array(['rs1', 'rs2'], dtype=object)
```

See [Combining tables]({{ '/guide/combine/' | relative_url }}).

---

## 7. Signal and contacts are measured
{: .sec-navy }

A bigWig is a `Signal` and a contact matrix or a file of read pairs is a `Contacts`. Both are handles: the file is read when it is measured. `measure` returns a numpy array and stores nothing. An assignment keeps the values as a column. Options are stated once on `read` or given to the call, and the call wins, so one handle can be measured several times with different options.

```python
h3k27ac = gb.Signal.read("h3k27ac.bw")
cre.measure(h3k27ac, stat="mean")       # -> array([14. , 22. , 35. , 16. ,  1.5,  3. ])
cre.measure(h3k27ac, stat="coverage", r=1000)    # the share of the 2 kb around each midpoint with data
# -> array([0.3 , 0.3 , 0.35, 0.25, 0.25, 0.3 ])

cre["ac"] = cre.measure(h3k27ac, stat="mean")
cre.where("ac > 15")["name"]            # -> array(['e2', 'p_klk3', 'p_klk2'], dtype=object)

cre.profile(h3k27ac, bins=4, r=500)     # 500 bases on each side of each midpoint, in 4 bins
# -> array([[14. , 14. , 14. , 14. ],
# ->        [22. , 22. , 22. , 22. ],
# ->        [35. , 35. , 35. , 35. ],
# ->        [ nan, 16. , 16. ,  nan],
# ->        [ nan,  1.5,  1.5,  nan],
# ->        [ 3. ,  3. ,  3. ,  3. ]])
```

A contact matrix is measured on a `Pairs`, between the two anchors of each loop, or on a join, between the two rows of each pair. `gb.Contacts.read("hic.cool", resolution=5000)` is the matrix read at 5 kb. Read pairs are counted at base-pair resolution: an end of a read pair belongs to the row that holds it, else to the nearest row within `flank` bases.

```python
hic = gb.Contacts.read("hic.cool", resolution=5000)
loops["contact"] = loops.measure(hic)
loops["contact"]                        # -> array([30., 20.,  5.,  8.])

links = cre @ loops @ genes.promoters(1000)
links["pixel"] = links.measure(hic)
links["reads"] = links.measure(gb.Contacts.read("hichip.allValidPairs", flank=500))
links.collect()[["name", "score", "pixel", "reads"]]
# ->   name  score  pixel  reads
# -> 0   e1    8.0   30.0    6.0
# -> 1   e2    5.0   20.0    4.0
# -> 2   e2    3.0    5.0    2.0

links.where("reads >= 4").collect()["name"].tolist()      # regions in strong contact with a promoter
# -> ['e1', 'e2']
```

---

## 8. Results leave as frames
{: .sec-navy }

Every object is a table. `len`, `shape` and `columns` describe it, `to_pandas`, `to_polars` and `to_arrow` convert it, and polars and pyarrow take it as it is. A join is the table of its pairs, and `collect` returns them.

```python
import polars as pl

strong = cre.where("ac > 15")
len(strong), strong.shape
# -> (3, (3, 7))
pl.DataFrame(strong).columns
# -> ['chrom', 'start', 'end', 'strand', 'name', 'signalValue', 'ac']
len(per_gene), per_gene.collect().shape
# -> (3, (3, 26))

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
| [Concepts]({{ '/concepts/' | relative_url }}) | The objects, how they are stored, and the rules every call follows |
| [Combining tables]({{ '/guide/combine/' | relative_url }}) | Every operator, join, reduction and measurement with its rules |
| [Loci guide]({{ '/guide/loci/' | relative_url }}) | Positions on the genome and their algebra |
| [Genes guide]({{ '/guide/genes/' | relative_url }}) | Gene records, promoters and isoform selection |
| [Pairs guide]({{ '/guide/bedpe/' | relative_url }}) | Links between two sets of loci, such as loops |
| [API Reference]({{ '/api/' | relative_url }}) | Full signatures |

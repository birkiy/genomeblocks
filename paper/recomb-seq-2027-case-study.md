# Androgen receptor wiring in prostate cancer: a case study with genomeblocks

This case study asks 51 questions about one prostate cancer cell line and one cohort of patients:
where the androgen receptor (AR) binds, which genes its binding sites reach through chromatin
loops, which inherited risk variants and tumour mutations fall on that wiring, and how copy number
changes it. Each question is written in words and then as one genomeblocks expression.

The files in `data/` are a small synthetic set, shaped like the files of such a study, so every
line runs in seconds. The notebook `case-study.ipynb` runs this document from top to bottom.

## How genomeblocks sees data

A **genome** holds the datasets of one sample as named **blocks**. Every kind of data is read the
same way, with `gb.<Kind>.read(file)`:

| Kind of data | Read with | One row per |
|---|---|---|
| intervals | `gb.Loci.read` | peak, binding site or single base |
| pairs of intervals | `gb.Pairs.read` | loop |
| gene records | `gb.Genes.read` | gene, standing at its promoter |
| variant records | `gb.Variants.read` | allele that a sample carries |
| records with no position | `gb.Table.read` | row of the table: an expression value, a patient |
| records of your own | `gb.Block(table, at=...)` | record, standing at the interval its columns name |
| a value per base | `gb.Signal.read` | none: the file stays on disk until it is measured |
| a value per pair of positions | `gb.Contacts.read` | none: the file stays on disk until it is measured |

Blocks meet without being told how. Two blocks with positions meet where they overlap. A table
meets another table through a key column they share. A pairs block joins the rows at its two ends.

Questions are written with operators:

| Written | Answer |
|---|---|
| `a & b` | the rows of `a` that meet a row of `b` |
| `a - b` | the rows of `a` that meet none |
| `a @ b` | the pairs of rows that meet: a join. `a @ loops @ b` joins through the loops |
| `a \| b`, `a ^ b` | the rows of either, and the rows of only one |

The answer of `&` and `-` is always rows of the block on the left. A join is reduced to one value
per row of the block it starts from with `count`, `sum`, `max`, `min` and `mean`, and `.array()`
hands it out as a scipy sparse array.

## 1. Read the data

```python
import numpy as np
import pandas as pd
import genomeblocks as gb

genome = gb.Genome("LNCaP", assembly="hg38")
benign = gb.Genome("RWPE1", assembly="hg38")

# read into memory
genome.add("cre",        gb.Loci.read("data/LNCaP_H3K27ac.narrowPeak", keep=["signalValue"]))   # regulatory elements
benign.add("cre",        gb.Loci.read("data/RWPE1_H3K27ac.bed"))
genome.add("tfbs",       gb.Loci.read("data/tfbs.bed", keep=["name"]))        # binding sites of AR, FOXA1, HOXB13, CTCF
genome.add("genes",      gb.Genes.read("data/gencode.gtf"))                   # gene records, and their promoters
genome.add("loops",      gb.Pairs.read("data/LNCaP_hichip.bedpe"))
genome.add("snps",       gb.Loci.read("data/risk_variants.vcf", keep=["id", "P"]), key="id")
genome.add("calls",      gb.Variants.read("data/cohort.vcf.gz"))              # tumour mutations of 30 patients
genome.add("expression", gb.Table.read("data/androgen_vs_vehicle.tsv"), key="gene_name")
genome.add("eqtl",       gb.Table.read("data/gtex_prostate.tsv"))
genome.add("patients",   gb.Table.read("data/clinical.tsv"), key="sample")    # the sample sheet
genome.add("cnv",        gb.Block(gb.Table.read("data/cohort_segments.tsv"),  # copy number segments of the patients
                                  at=("chrom", "start", "end"), key="sample"))
genome.add("cn",         gb.Loci.read("data/LNCaP_copy_number.bedGraph", keep=True))   # copy number of the line itself

# left on disk, each with its rule stated once
genome.add("h3k27ac", gb.Signal.read("data/LNCaP_H3K27ac.bw"))
genome.add("hichip",  gb.Contacts.read("data/LNCaP.pairs.gz", flank=2500))    # read pairs
genome.add("hic",     gb.Contacts.read("data/LNCaP.mcool", resolution=5000))  # contact matrix
```

## 2. Measure

A signal or contacts file is read only when it is measured on rows, and only here. `measure`
returns the values as a numpy array. With `name=` the values are also kept, and the name becomes
part of the genome. Nothing is measured by itself, and nothing is kept without a name.

```python
elements = genome.cre @ genome.loops @ genome.cre                    # pairs of elements joined by a loop

genome.measure(genome.cre, genome.h3k27ac, name="ac")                # mean acetylation of each element
genome.measure(elements, genome.hichip, name="contact")              # read pairs between the two elements
genome.measure(elements, genome.hic,    name="pixel")                # the 5 kb pixel of the contact matrix

v = genome.measure(genome.cre, genome.h3k27ac(r=500, stat="max"))    # other options for one call; not kept
```

The genome says what it holds and how each kept measurement was made, with every default
filled in:

```python
genome
```

```
Genome 'LNCaP' (hg38): 17 blocks, 3 declared relations
  cre            loci       4,000 rows
    ac  mean of h3k27ac (1 file) over each row
  tfbs           loci       2,700 rows
  genes          table      1,500 rows  key=gene_name
  promoters      loci       1,500 rows
  loops          pairs      8,084 rows
  snps           loci       1,000 rows  key=id
  calls          table      11,940 rows  key=sample
  calls_loci     loci       5,999 rows
  expression     table      1,500 rows  key=gene_name
  eqtl           table      600 rows
  patients       table      30 rows  key=sample
  cnv            table      1,035 rows  key=sample
  cnv_loci       loci       1,033 rows
  cn             loci       34 rows
  h3k27ac        handle     signal, 1 file(s)
  hichip         handle     contacts (read pairs), LNCaP.pairs.gz, flank 2,500
  hic            handle     contacts (matrix), LNCaP.mcool, resolution 5,000
  genes -- promoters  by promoter
  calls -- calls_loci  by position
  cnv -- cnv_loci  by position
  cre -- cre  by loops
    contact  read pairs of hichip between the two rows, flank 2,500, cis pairs under 1,000 bases left out, raw
    pixel  pixel of hic at 5,000 between the two rows, raw
```

`genome.measured` gives the same as a table. The three names can now be used anywhere:

- `genome.ac` is the elements, weighted by their acetylation.
- `genome.contact` is the pairs of elements joined by a loop, weighted by their read pairs.
- `genome.loops.contact` is the loops with that weight, to place in a join of your own.

## 3. Names used by several questions

```python
ar      = genome.tfbs.where(name="AR")
induced = genome.genes & genome.expression.where("log2fc > 1 and padj < 0.05")
sig     = genome.snps.where("P < 5e-8")
gc      = genome.genes @ genome.loops @ genome.cre
gain    = genome.cnv.where("log2 > 0.3")
loss    = genome.cnv.where("log2 < -1")
```

`induced` shows a table meeting a table: the gene records and the expression table share the
column `gene_name`, so `&` keeps the genes whose expression row passes the filter.

## A. Elements on the linear genome

**A1. Which regulatory elements are strongly acetylated?**

```python
genome.cre.where("ac > 5")
```

**A2. Which elements are bound by AR, FOXA1 and HOXB13 together?**

```python
genome.cre & ar & genome.tfbs.where(name="FOXA1") & genome.tfbs.where(name="HOXB13")
```

```
Chain(LNCaP: cre [& (tfbs [name='AR'])] [& (tfbs [name='FOXA1'])] [& (tfbs [name='HOXB13'])])
17 rows of cre
 row chrom   start     end strand  signalValue    ac
  13  chr1   96071   96977      .        0.109 0.109
 181  chr1 1608231 1608960      .        2.467 2.467
 194  chr1 1761212 1762137      .        0.297 0.297
 534  chr2  304587  305190      .        3.386 3.386
 813  chr2 2529216 2529592      .        5.925 5.925
...
2476  chr5 3838550 3839272      .        0.181 0.181
2630  chr6 1197037 1197241      .        0.613 0.613
3157  chr7 1293059 1293562      .        0.643 0.643
3256  chr7 2179603 2180400      .        2.136 2.136
3586  chr8  687224  687750      .        0.451 0.451
```

The answer is rows of `cre`, the block on the left, with the question printed above them.

**A3. Which AR binding sites lie outside every active element?**

```python
ar - genome.cre
```

**A4. Which elements are active in the tumour line and not in the benign line?**

```python
genome.cre - benign.cre
```

Two genomes are compared by overlap.

**A5. What is the consensus set of elements of the two lines?**

```python
genome.cre | benign.cre
```

**A6. Which elements are specific to one of the two lines?**

```python
genome.cre ^ benign.cre
```

**A7. Which elements are distal, away from every promoter?**

```python
genome.cre - genome.promoters
```

**A8. What does the acetylation signal look like around each transcription factor binding site?**

```python
genome.profile(genome.tfbs, genome.h3k27ac(r=2000), bins=100)
```

`profile` returns an array of sites by bins, here 2 kb on each side of the midpoint in 100 bins.

## B. Wiring through loops

**B1. How many elements loop to each gene?**

```python
gc.count()
```

```
Chain(LNCaP: genes + count (genes @ promoters @ loops @ cre))
1,500 rows of genes
 row chrom   start     end strand  tss_start         gene_id gene_name      gene_type  count
   0  chr5 2265370 2304521      -    2304520 ENSG00000000000      KLK3 protein_coding     10
   1  chr4 1148358 1150538      -    1150537 ENSG00000000001      PTEN protein_coding      5
   2  chr2 2069762 2104415      -    2104414 ENSG00000000002        AR protein_coding      7
   3  chr2  167540  173973      -     173972 ENSG00000000003        G3 protein_coding      1
   4  chr1  998183 1039543      -    1039542 ENSG00000000004        G4 protein_coding      3
...
1495  chr5 3163007 3182491      +    3163007 ENSG00000001495     G1495 protein_coding      1
1496  chr5 2752676 2779849      -    2779848 ENSG00000001496     G1496 protein_coding      2
1497  chr7 3396260 3403729      +    3396260 ENSG00000001497     G1497 protein_coding      4
1498  chr3 1200645 1222541      +    1200645 ENSG00000001498     G1498 protein_coding      6
1499  chr6 2962374 2972499      -    2972498 ENSG00000001499     G1499 protein_coding      0
```

`count()` works on a join. For each row of the block the join starts from, it counts the distinct
rows of the block the join ends on. The last block of the join therefore decides what is counted:

```python
(genome.genes @ genome.loops @ genome.cre).count()       # per gene: its looped elements
(genome.cre @ genome.loops @ genome.genes).count()       # per element: the genes it loops to
```

**B2. Which promoters have no looped element?**

```python
genome.promoters - genome.cre @ genome.loops
```

**B3. Which distal elements loop to a promoter?**

```python
(genome.cre - genome.promoters) & (genome.promoters @ genome.loops)
```

**B4. Which elements loop to one given gene?**

```python
genome.cre & genome.genes["KLK3"] @ genome.loops
```

**B5. Which elements are hubs, with the most contact with other elements?**

```python
genome.contact.sum().top(20)
```

`genome.contact.sum(1)` gives the same totals as a numpy array, one per element.

**B6. Which pairs of AR-bound elements are joined by a loop?**

```python
(genome.cre & ar) @ genome.loops @ (genome.cre & ar)
```

```
Chain(LNCaP: cre [& (tfbs [name='AR'])] @ loops @ cre [& (cre [& (tfbs [name='AR'])])])
166 pairs of cre and cre
 cre cre.chrom  cre.start  cre.end  loops.score  loops.n   loops.d  loops.contact  loops.pixel  cre_2 cre_2.chrom  cre_2.start  cre_2.end
  17      chr1     136650   137195      21.9375        1  163300.0            2.0         40.0     45        chr1       300052     300392
  45      chr1     300052   300392      21.9375        1  163300.0            2.0         40.0     17        chr1       136650     137195
  93      chr1     805535   806148      13.8850        1  592623.0            1.0         26.0    161        chr1      1398191    1398738
  94      chr1     814584   814953      25.2004        1   61809.0            1.0         47.0    102        chr1       876134     877020
 100      chr1     853769   854765       7.1526        1  943249.0            6.0         31.0    200        chr1      1797079    1797954
...
3417      chr7    3397604  3397955      70.9258        1 2848543.0            1.0        100.0   3062        chr7       549125     549348
3608      chr8     846033   846745      47.9004        1  748467.0            4.0          0.0   3709        chr8      1594523    1595190
3709      chr8    1594523  1595190      47.9004        1  748467.0            4.0          0.0   3608        chr8       846033     846745
3836      chr8    2745171  2745958      27.6683        1  776946.0            3.0         44.0   3928        chr8      3522215    3522806
3928      chr8    3522215  3522806      27.6683        1  776946.0            3.0         44.0   3836        chr8      2745171    2745958
```

A join prints its pairs, with the columns of the loops that join them and what was measured on them.
A join of a block with itself lists every pair from both sides, as a symmetric array does, so each
pair of elements appears twice.

**B7. What is the summed activity of the elements that loop to each gene?**

```python
(genome.genes @ genome.loops @ genome.ac).sum().top(20)
```

`genome.ac` carries the acetylation as weight, so the sum adds the acetylation of each looped element once.

**B8. Which looped pairs of elements have read pairs between them that the 5 kb grid misses?**

```python
genome.contact.where("loops.contact >= 5 and loops.pixel == 0")
```

**B9. How many elements does each AR-bound element reach through loops?**

```python
((genome.cre & ar) @ genome.loops @ genome.cre).count()
```

**B10. Which genes loop to the most strongly acetylated element?**

```python
(genome.genes @ genome.loops @ genome.ac).max().top(20)
```

`max`, `min` and `mean` are used like `sum`. A gene with no looped element gets no value (NaN), not 0.

### A join as an array

A join is a sparse array, and a measurement is a numpy array. `.array()` hands out the first, and
from there the rest is ordinary scipy and numpy. `C` is genes by elements with 1 where a loop joins
them, and `a` holds one value per element.

```python
C = gc.array()                     # scipy sparse array, genes x elements
a = genome.cre.column("ac")        # numpy array, one value per element

gc @ a                             # the sums of B7 as an array; the same as C @ a
C * a                              # element-wise: the activity of each looped element, still genes x elements
```

## C. Expression

**C1. Which genes are induced by androgen?**

```python
induced
```

**C2. Which induced genes have AR at their promoter?**

```python
induced & ar
```

Gene records stand at their promoter, so a gene meets a binding site where the promoter overlaps it.

**C3. Which induced genes loop to an AR-bound element?**

```python
induced & (genome.cre & ar) @ genome.loops
```

**C4. Which induced genes are reached by AR through a loop only, with no AR at the promoter?**

```python
(induced - ar) & (genome.cre & ar) @ genome.loops
```

**C5. How many AR-bound elements loop to each gene?**

```python
(genome.genes @ genome.loops @ (genome.cre & ar)).count()
```

## D. Inherited risk variants

**D1. Which genome-wide significant risk variants lie in an AR-bound element?**

```python
sig & (genome.cre & ar)
```

**D2. Which genes can one given risk variant reach, through its element and a loop?**

```python
genome.genes & (genome.cre & genome.snps["rs42"]) @ genome.loops
```

**D3. Which variants can reach one given gene?**

```python
genome.snps & (genome.cre & genome.genes["KLK3"] @ genome.loops)
```

**D4. How many genes does each significant variant reach?**

```python
(sig @ genome.cre @ genome.loops @ genome.genes).count()
```

**D5. What are the full routes from significant variants, through strong elements and loops, to expressed genes?**

```python
(sig @ genome.cre.where("ac > 5") @ genome.loops
     @ (genome.genes & genome.expression.where("tpm > 1"))).collect("genes", snps="id", cre=["chrom", "start", "end"])
```

```
    snps snps.id   cre cre.chrom  cre.start  cre.end  genes genes.gene_name
0     49    rs91   205      chr1    1830288  1830712   1415           G1415
1     87   rs159   378      chr1    3142767  3143511    131            G131
2     87   rs159   378      chr1    3142767  3143511    888            G888
3    200   rs170   858      chr2    2898277  2898860    542            G542
4    242   rs468  1039      chr3     256755   257427    918            G918
5    245    rs70  1047      chr3     285176   286058    812            G812
6    308   rs149  1295      chr3    2227549  2228346    295            G295
7    308   rs149  1295      chr3    2227549  2228346    492            G492
8    377    rs34  1622      chr4     949681   950052   1039           G1039
9    377    rs34  1622      chr4     949681   950052   1094           G1094
10   377    rs34  1622      chr4     949681   950052   1176           G1176
11   509    rs40  2090      chr5     681236   682194   1091           G1091
12   509    rs40  2090      chr5     681236   682194   1304           G1304
13   535   rs324  2219      chr5    1761291  1761868    499            G499
14   569   rs102  2327      chr5    2749702  2750021   1145           G1145
...
```

`collect` lists the routes as a pandas table, with the columns asked for from each block.

**D6. Which genes are eQTL genes of a significant variant that lies in an element?**

```python
genome.genes & (genome.eqtl & (sig & genome.cre))
```

**D7. Which eQTL pairs of a variant and a gene are supported by a loop?**

```python
t = (genome.eqtl @ genome.snps @ genome.cre @ genome.loops @ genome.genes).collect("genes", eqtl=["id", "gene_name"])
t[t["eqtl.gene_name"] == t["genes.gene_name"]]
```

## E. Tumour mutations in a cohort

`genome.patients` is the sample sheet: one row per patient, with clinical columns. Every call
carries its patient in the column `sample`, which is the key of the sheet. `&` with the sheet
keeps patients. `@ genome.patients` means "per patient": `count()` counts patients, and `array()`
has one column per patient, where a patient who carries nothing still has a column, of zeros.

**E1. Which tumour mutations fall in an AR binding site?**

```python
genome.calls & ar
```

**E2. Which patients carry a mutation in an AR binding site?**

```python
genome.patients & (genome.calls & ar)
```

```
Chain(LNCaP: patients [& (calls [& (calls_loci [& (tfbs [name='AR'])])])])
24 rows of patients
 row sample  gleason  psa
   0    P00        6  5.3
   1    P01        7 22.8
   2    P02        6  6.6
   4    P04        9 53.2
   6    P06        9 43.2
...
  24    P24        9 56.2
  25    P25        8 31.1
  27    P27        6 57.4
  28    P28        9 17.5
  29    P29        8 32.4
```

**E3. How many mutations does each binding site hold?**

```python
(genome.tfbs @ genome.calls).count()
```

Grouping the answer by the column `name` compares AR sites with the sites of the other factors.

**E4. Which elements are mutated in the most patients?**

```python
(genome.cre @ genome.calls @ genome.patients).count().top(20)
```

**E5. What is the mutation burden of every element in every patient?**

```python
(genome.cre @ genome.calls.dosage @ genome.patients).array()
```

```
<Compressed Sparse Row sparse array of dtype 'float64'
	with 929 stored elements and shape (4000, 30)>
```

An element-by-patient array of summed allele dosage. `genome.calls.dosage` chooses the column that is summed.

**E6. What is the regulatory mutation burden of every gene in every patient, counted over the elements that loop to the gene?**

```python
(genome.genes @ genome.loops @ genome.cre @ genome.calls.dosage @ genome.patients).array()
```

A gene-by-patient array. A call is counted once per gene, however many looped elements hold it.

**E7. Which patients carry a mutation in an element that loops to an androgen-induced gene?**

```python
genome.patients & (genome.calls & (genome.cre & induced @ genome.loops))
```

**E8. Which high-grade patients carry a mutation in an AR-bound element?**

```python
genome.patients.where("gleason >= 8") & (genome.calls & (genome.cre & ar))
```

**E9. Which elements hold both an inherited risk variant and a tumour mutation?**

```python
genome.cre & genome.snps & genome.calls
```

**E10. Which genes have mutated looped elements in the most patients?**

```python
(genome.genes @ genome.loops @ genome.cre @ genome.calls @ genome.patients).count().top(20)
```

**E11. Which deletions fall in a promoter?**

```python
genome.calls.where(type="deletion") & genome.promoters
```

## F. Copy number

A copy number segment is a record like a variant call: it belongs to a patient and stands at an
interval. It needs no new kind of block and no new operator. `gain` and `loss` are the segments
above and below a threshold of the log2 ratio.

**F1. Which genes are deeply deleted in the most patients?**

```python
(genome.genes @ loss @ genome.patients).count().top(20)
```

**F2. Which patients have a deep deletion of one given gene?**

```python
genome.patients & (loss & genome.genes["PTEN"])
```

**F3. Which patients have a gain of an element that loops to one given gene?**

```python
genome.patients & (gain & (genome.cre & genome.genes["AR"] @ genome.loops))
```

**F4. Which patients lost a looped element of a gene and kept the gene itself?**

```python
(genome.patients & (loss & (genome.cre & genome.genes["PTEN"] @ genome.loops))) - (loss & genome.genes["PTEN"])
```

**F5. What is the copy number of every element in every patient?**

```python
(genome.cre @ genome.cnv.log2 @ genome.patients).array()
```

An element-by-patient array of the log2 ratio. An element that crosses a breakpoint adds the values of both segments.

**F6. Which elements are gained in the most patients?**

```python
(genome.cre @ gain @ genome.patients).count().top(20)
```

The join ends on the sample sheet, so patients are counted. `(genome.cre @ gain).count()` would count segments.

**F7. Which patients have both a mutation in an AR binding site and a gain of one given gene?**

```python
genome.patients & (genome.calls & ar) & (gain & genome.genes["AR"])
```

**F8. Which elements hold a tumour mutation and lie in a deep deletion in some patient?**

```python
genome.cre & genome.calls & loss
```

**F9. Which elements lie in a region the cell line itself has amplified?**

```python
genome.cre & genome.cn.where("value >= 4")
```

Signal and contacts scale with copy number, so this marks the elements whose measured values need care.

**F10. What is the copy number of each element in the cell line?**

```python
(genome.cre @ genome.cn).sum("value", name="cn")
```

## Checked answers

The notebook ends by computing ten of the answers a second way, with plain numpy loops over the
coordinates and no genomeblocks join: A1, B5, B7, B8, B10, E4, E5, E6, F1 and F5. All ten agree.

## About the data

The files in `data/` are synthetic, written by `make_data.py`, so the answers here carry no
biology. They stand for the files of a real study:

| Block | Stands for |
|---|---|
| `cre`, `h3k27ac` | H3K27ac ChIP-seq peaks and signal of the cell line |
| `tfbs` | ChIP-seq peaks of AR, FOXA1, HOXB13 and CTCF |
| `loops`, `hichip`, `hic` | loops, valid read pairs and the contact matrix of an H3K27ac HiChIP experiment |
| `genes` | a gene annotation |
| `expression` | RNA-seq with and without androgen |
| `snps`, `eqtl` | inherited risk variants of prostate cancer, and eQTLs of prostate tissue |
| `calls`, `cnv`, `patients` | somatic mutations and copy number segments of a cohort, and its sample sheet |
| `cn`, `benign.cre` | copy number of the cell line, and the elements of a benign line |

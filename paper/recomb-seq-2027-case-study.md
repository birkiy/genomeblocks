# Androgen receptor wiring in prostate cancer: a case study with genomeblocks

This case study asks 51 questions about one prostate cancer cell line and one cohort of patients:
where the androgen receptor (AR) binds, which genes its binding sites reach through chromatin
loops, which inherited risk variants and tumour mutations fall on that wiring, and how copy number
changes it. Each question is written in words and then as one genomeblocks expression.

The files in `data/` are a small synthetic set, shaped like the files of such a study, so every
line runs in seconds. The notebook `case-study.ipynb` runs this document from top to bottom.

## How genomeblocks sees data

Each dataset is one object, held in a plain Python variable. Every kind of data is read the same
way, with `gb.<Kind>.read(file)`:

| Kind of data | Read with | One row per |
|---|---|---|
| intervals | `gb.Loci.read` | peak, binding site or single base |
| pairs of intervals | `gb.Pairs.read` | loop |
| gene records | `gb.Genes.read` | gene, standing at its promoter |
| variant records | `gb.Variants.read` | allele that a sample carries |
| records of your own | `gb.Block(table, at=...)` | record, standing at the interval its columns name |
| a table without positions | `gb.Table.read` | row of the table: an expression value, a patient |
| a value per base | `gb.Signal.read` | none: the file stays on disk until it is measured |
| a value per pair of positions | `gb.Contacts.read` | none: the file stays on disk until it is measured |

Each object carries its own chromosomes, and two objects with positions meet where they overlap.
A pairs object joins the rows at its two ends. A table without positions meets nothing by
itself: `obj.attach(table, on=key)` matches its rows to an object through a key column, and its
columns become columns of that object. A table that names two things in each row, such as a
variant and a gene, becomes pairs with `gb.Pairs.link`. Datasets of several samples go in a
plain dict, one object per sample.

Questions are written with operators:

| Written | Answer |
|---|---|
| `a & b` | the rows of `a` that meet a row of `b` |
| `a - b` | the rows of `a` that meet none |
| `a @ b` | the pairs of rows that meet: a join. `a @ loops @ b` joins through the loops |
| `a \| b` | the rows of `a`, then the rows of `b` that meet none of them: each site once |
| `a ^ b` | the rows of either that meet none of the other |

The answer of `&` and `-` is always rows of the object on the left, with all its columns. A join
is reduced to one value per row of the object it starts from with `count`, `sum`, `max`, `min`
and `mean`, each a numpy array, and `.array()` hands it out as a scipy sparse array. An array
with one value per row becomes a column with `t["name"] = values`, and `t.top(n, by)` keeps the
`n` rows with the highest values of a column or an array.

## 1. Read the data

```python
import numpy as np
import pandas as pd
import genomeblocks as gb

# read into memory
lines = {"LNCaP": gb.Loci.read("data/LNCaP_H3K27ac.narrowPeak", keep=["signalValue"]),   # regulatory elements
         "RWPE1": gb.Loci.read("data/RWPE1_H3K27ac.bed")}                              # of two cell lines
cre   = lines["LNCaP"]                                                # the tumour line, asked about below
tfbs  = gb.Loci.read("data/tfbs.bed", keep=["name"])                 # binding sites of AR, FOXA1, HOXB13, CTCF
genes = gb.Genes.read("data/gencode.gtf").attach(gb.Table.read("data/androgen_vs_vehicle.tsv"), on="gene_name")
promoters = genes.promoters(r=1000)                                  # 1 kb on each side of each gene start, with the gene columns
loops = gb.Pairs.read("data/LNCaP_hichip.bedpe")
snps  = gb.Loci.read("data/risk_variants.vcf", keep=["id", "P"])     # inherited risk variants
eqtl  = gb.Pairs.link(gb.Table.read("data/gtex_prostate.tsv"), snps, genes, on=("id", "gene_name"))
clinical = gb.Table.read("data/clinical.tsv")                       # the sample sheet: one row per patient
patients = clinical["sample"]                                       # every patient, in the order of the sheet
calls = gb.Variants.read("data/cohort.vcf.gz").attach(clinical, on="sample")   # tumour mutations of the patients
cnv   = gb.Block(gb.Table.read("data/cohort_segments.tsv"), at=("chrom", "start", "end"))   # copy number segments
cn    = gb.Loci.read("data/LNCaP_copy_number.bedGraph", keep=True)   # copy number of the cell line itself

# left on disk, each with its rule stated once
h3k27ac = gb.Signal.read("data/LNCaP_H3K27ac.bw")
hichip  = gb.Contacts.read("data/LNCaP.pairs.gz", flank=2500)        # read pairs
hic     = gb.Contacts.read("data/LNCaP.mcool", resolution=5000)      # contact matrix
```

Two tables without positions were read and matched once, as they were read. The expression
table gives every gene the columns `tpm`, `log2fc` and `padj`, through the gene name. The sample
sheet gives every tumour mutation the columns `gleason` and `psa` of its patient, through the
column `sample`. The eQTL table names a variant and a gene in each row, so it becomes pairs: one
end at the variant, the other at the promoter of the gene.

## 2. Measure

A signal or contacts file is read only when it is measured on rows, and only here. `measure`
returns the values as a numpy array, and nothing is kept unless the array is assigned. On
intervals it gives one value per row. On a join it gives one value per pair of rows: here the
contact between the two elements that a loop joins.

```python
cre["ac"] = cre.measure(h3k27ac)                # mean acetylation of each element

elements = cre @ loops @ cre                     # pairs of elements joined by a loop
elements["contact"] = elements.measure(hichip)   # read pairs between the two elements
elements["pixel"]   = elements.measure(hic)      # the 5 kb pixel of the contact matrix

v = cre.measure(h3k27ac, r=500, stat="max")      # other options for one call; a plain array
```

The join lists its pairs of elements, with the columns of the loops that join them and the two
values measured on each pair:

```python
elements
```

```
Chain(loci @ pairs @ loci)
7,752 pairs of loci and loci
 loci loci.chrom  loci.start  loci.end loci.strand  loci.signalValue  loci.ac   score  n        d  contact  pixel  loci_2 loci_2.chrom  loci_2.start  loci_2.end loci_2.strand  loci_2.signalValue  loci_2.ac
    1       chr1       16666     17480           .             0.396    0.396 62.4568  1 386955.0      4.0   68.0      54         chr1        403684      404372             .               1.255      1.255
    2       chr1       24024     24421           .             1.308    1.308 51.4557  1 834566.0      3.0   68.0     101         chr1        858294      859283             .              15.963     15.963
    3       chr1       27055     27455           .             0.781    0.781 67.6148  1 351155.0      5.0   99.0      52         chr1        378228      378593             .               0.476      0.476
    3       chr1       27055     27455           .             0.781    0.781 53.8809  1 778586.0      2.0   86.0      93         chr1        805535      806148             .               4.383      4.383
    6       chr1       51282     52087           .             0.325    0.325 53.9607  1 565366.0      2.0   75.0      75         chr1        616634      617467             .               0.613      0.613
...
 3938       chr8     3586530   3587052           .             1.609    1.609 82.0976  1 912026.0      1.0   93.0    3822         chr8       2674644     2674887             .               0.541      0.541
 3938       chr8     3586530   3587052           .             1.609    1.609 23.2263  1 790135.0      5.0   49.0    3844         chr8       2796204     2797108             .               0.363      0.363
 3943       chr8     3649589   3650362           .             3.581    3.581 91.2602  1 943245.0      3.0   92.0    3828         chr8       2706275     2707186             .               0.709      0.709
 3948       chr8     3678299   3678825           .             0.630    0.630 18.5036  1 971832.0      4.0   44.0    3828         chr8       2706275     2707186             .               0.709      0.709
 3950       chr8     3690070   3690763           .             8.831    8.831 25.2511  1 754474.0      3.0   51.0    3857         chr8       2935700     2936185             .               2.148      2.148
```

A pair of elements is listed from both sides, as in a symmetric array, so each loop between two
elements gives two rows.

## 3. Names used by several questions

```python
ar      = tfbs.where(name="AR")
induced = genes.where("log2fc > 1 and padj < 0.05")
sig     = snps.where("P < 5e-8")
gc      = genes @ loops @ cre
gain    = cnv.where("log2 > 0.3")
loss    = cnv.where("log2 < -1")
```

`induced` filters the genes on columns that came from the expression table: once attached, they
are columns of the genes like any other.

## A. Elements on the linear genome

**A1. Which regulatory elements are strongly acetylated?**

```python
cre.where("ac > 5")
```

**A2. Which elements are bound by AR, FOXA1 and HOXB13 together?**

```python
cre & ar & tfbs.where(name="FOXA1") & tfbs.where(name="HOXB13")
```

```
Loci(n=17, chroms=8, sorted, cols=[signalValue, ac])
```

The answer is rows of `cre`, the object on the left, with its columns.

**A3. Which AR binding sites lie outside every active element?**

```python
ar - cre
```

**A4. Which elements are active in the tumour line and not in the benign line?**

```python
cre - lines["RWPE1"]
```

Two cell lines are compared by overlap.

**A5. What is the consensus set of elements of the two lines?**

```python
cre | lines["RWPE1"]
```

Each site appears once: the elements of the tumour line, then those of the benign line that meet none of them.

**A6. Which elements are specific to one of the two lines?**

```python
cre ^ lines["RWPE1"]
```

**A7. Which elements are distal, away from every promoter?**

```python
cre - promoters
```

**A8. What does the acetylation signal look like around each transcription factor binding site?**

```python
tfbs.profile(h3k27ac, r=2000, bins=100)
```

`profile` returns an array of sites by bins, here 2 kb on each side of the midpoint in 100 bins.

## B. Wiring through loops

**B1. How many elements loop to each gene?**

```python
gc.count()
```

```
array([10,  5,  7, ...,  4,  6,  0], shape=(1500,))
```

`count()` gives one number per gene, in the order of the genes. For each row of the object the
join starts from, it counts the distinct rows of the object the join ends on. The last object of the
join therefore decides what is counted:

```python
(genes @ loops @ cre).count()       # per gene: its looped elements
(cre @ loops @ genes).count()       # per element: the genes it loops to
```

**B2. Which promoters have no looped element?**

```python
promoters - cre @ loops
```

**B3. Which distal elements loop to a promoter?**

```python
(cre - promoters) & (promoters @ loops)
```

**B4. Which elements loop to one given gene?**

```python
cre & genes["KLK3"] @ loops
```

`genes["KLK3"]` is the one gene, standing at its promoter like every gene record.

**B5. Which elements are hubs, with the most contact with other elements?**

```python
cre.top(20, by=elements.sum("contact"))
```

`elements.sum("contact")` adds, for each element, the read pairs it shares with the elements it loops to.

**B6. Which pairs of AR-bound elements are joined by a loop?**

```python
(cre & ar) @ loops @ (cre & ar)
```

```
Chain(loci @ pairs @ loci_2)
166 pairs of loci and loci_2
 loci loci.chrom  loci.start  loci.end loci.strand  loci.signalValue  loci.ac   score  n         d  loci_2 loci_2.chrom  loci_2.start  loci_2.end loci_2.strand  loci_2.signalValue  loci_2.ac
    2       chr1      136650    137195           .             0.307    0.307 21.9375  1  163300.0       6         chr1        300052      300392             .              11.965     11.965
    6       chr1      300052    300392           .            11.965   11.965 21.9375  1  163300.0       2         chr1        136650      137195             .               0.307      0.307
   10       chr1      805535    806148           .             4.383    4.383 13.8850  1  592623.0      21         chr1       1398191     1398738             .               3.488      3.488
   11       chr1      814584    814953           .             2.761    2.761 25.2004  1   61809.0      15         chr1        876134      877020             .               0.537      0.537
   14       chr1      853769    854765           .             6.044    6.044  7.1526  1  943249.0      27         chr1       1797079     1797954             .               0.577      0.577
...
  454       chr7     3397604   3397955           .             1.727    1.727 70.9258  1 2848543.0     409         chr7        549125      549348             .               0.458      0.458
  481       chr8      846033    846745           .             2.291    2.291 47.9004  1  748467.0     494         chr8       1594523     1595190             .               0.251      0.251
  494       chr8     1594523   1595190           .             0.251    0.251 47.9004  1  748467.0     481         chr8        846033      846745             .               2.291      2.291
  505       chr8     2745171   2745958           .             2.089    2.089 27.6683  1  776946.0     515         chr8       3522215     3522806             .               3.001      3.001
  515       chr8     3522215   3522806           .             3.001    3.001 27.6683  1  776946.0     505         chr8       2745171     2745958             .               2.089      2.089
```

A join prints its pairs, with the columns of the loops that join them. The steps of a join are
labelled by their kind, `loci` and `loci_2` here, and a column that both steps carry is written
with its label (`loci.ac`, `loci_2.ac`).

**B7. What is the summed activity of the elements that loop to each gene?**

```python
genes.top(20, by=gc.sum("ac"))
```

Only the elements carry `ac`, so the column is named bare. The sum adds the acetylation of each looped element once.

**B8. Which looped pairs of elements have read pairs between them that the 5 kb grid misses?**

```python
elements.where("contact >= 5 and pixel == 0")
```

**B9. How many elements does each AR-bound element reach through loops?**

```python
((cre & ar) @ loops @ cre).count()
```

**B10. Which genes loop to the most strongly acetylated element?**

```python
genes.top(20, by=gc.max("ac"))
```

`max`, `min` and `mean` are used like `sum`. A gene with no looped element gets no value (NaN), not 0, and comes last.

### A join as an array

A join is a sparse array, and a measurement is a numpy array. `.array()` hands out the first, and
from there the rest is ordinary scipy and numpy. `C` is genes by elements with 1 where a loop joins
them, and `a` holds one value per element.

```python
C = gc.array()                     # scipy sparse array, genes x elements
a = cre["ac"]                      # numpy array, one value per element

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
induced & (cre & ar) @ loops
```

**C4. Which induced genes are reached by AR through a loop only, with no AR at the promoter?**

```python
(induced - ar) & (cre & ar) @ loops
```

**C5. How many AR-bound elements loop to each gene?**

```python
(genes @ loops @ (cre & ar)).count()
```

## D. Inherited risk variants

**D1. Which genome-wide significant risk variants lie in an AR-bound element?**

```python
sig & (cre & ar)
```

**D2. Which genes can one given risk variant reach, through its element and a loop?**

```python
genes & (cre & snps.where(id="rs42")) @ loops
```

**D3. Which variants can reach one given gene?**

```python
snps & (cre & genes["KLK3"] @ loops)
```

**D4. How many genes does each significant variant reach?**

```python
(sig @ cre @ loops @ genes).count()
```

**D5. What are the full routes from significant variants, through strong elements and loops, to expressed genes?**

```python
(sig @ cre.where("ac > 5") @ loops @ genes.where("tpm > 1")).collect(
    loci="id", loci_2=["chrom", "start", "end"], genes="gene_name")
```

```
    loci     id  loci_2 chrom    start      end  genes gene_name
0     45   rs91      20  chr1  1830288  1830712    724     G1415
1     80  rs159      32  chr1  3142767  3143511     55      G131
2     80  rs159      32  chr1  3142767  3143511    445      G888
3    185  rs170      73  chr2  2898277  2898860    263      G542
4    220  rs468      84  chr3   256755   257427    458      G918
5    223   rs70      85  chr3   285176   286058    407      G812
6    283  rs149     113  chr3  2227549  2228346    134      G295
7    283  rs149     113  chr3  2227549  2228346    232      G492
8    346   rs34     140  chr4   949681   950052    523     G1039
9    346   rs34     140  chr4   949681   950052    545     G1094
10   346   rs34     140  chr4   949681   950052    592     G1176
11   468   rs40     172  chr5   681236   682194    543     G1091
12   468   rs40     172  chr5   681236   682194    660     G1304
13   490  rs324     179  chr5  1761291  1761868    237      G499
14   521  rs102     187  chr5  2749702  2750021    573     G1145
...
```

`collect` lists the routes as a pandas table, with the columns asked for from each step.

**D6. Which genes are eQTL genes of a significant variant that lies in an element?**

```python
genes.where(gene_name=eqtl.where(id=(sig & cre)["id"])["gene_name"])
```

The eQTL pairs are chosen by the names of their variants, and the genes by the names the pairs
carry. A gene stands at its promoter, and the promoters of neighbouring genes can overlap, so
the names keep each eQTL gene apart from its neighbours.

**D7. Which eQTL pairs of a variant and a gene are supported by a loop?**

```python
eqtl & loops
```

Between two pairs objects, `&` meets loop by loop: the variant lies in one anchor of a loop and the promoter of the gene meets the other.

## E. Tumour mutations in a cohort

Every call carries its patient in the column `sample`, and the patient's clinical columns
`gleason` and `psa` from the sample sheet. The patients that answer a question are the distinct
values of that column, `np.unique(...)`. A per-patient array is a product: `M` has one row per
call and one column per patient of the sample sheet, in its order, with 1 where the call belongs
to the patient. `(cre @ calls).array() @ M` then has one row per element and one column per
patient, and a patient who carries nothing still has a column, of zeros.

```python
M, _ = calls.indicator("sample", levels=patients)       # calls x patients, scipy sparse
```

**E1. Which tumour mutations fall in an AR binding site?**

```python
calls & ar
```

**E2. Which patients carry a mutation in an AR binding site?**

```python
np.unique((calls & ar)["sample"])
```

```
array(['P00', 'P01', 'P02', 'P04', 'P06', 'P08', 'P09', 'P10', 'P11',
       'P12', 'P13', 'P14', 'P17', 'P18', 'P19', 'P20', 'P21', 'P22',
       'P23', 'P24', 'P25', 'P27', 'P28', 'P29'], dtype=object)
```

**E3. How many mutations does each binding site hold?**

```python
(tfbs @ calls).count()
```

Grouping the answer by the column `name` compares AR sites with the sites of the other factors.

**E4. Which elements are mutated in the most patients?**

```python
cre.top(20, by=((cre @ calls).array() @ M > 0).sum(1))
```

The product counts the calls of each element in each patient; `> 0` and the row sum turn that into a number of patients.

**E5. What is the mutation burden of every element in every patient?**

```python
(cre @ calls.dosage).array() @ M
```

```
<Compressed Sparse Row sparse array of dtype 'float64'
	with 929 stored elements and shape (4000, 30)>
```

An element-by-patient array of summed allele dosage. `calls.dosage` makes the column `dosage` the weight of the join.

**E6. What is the regulatory mutation burden of every gene in every patient, counted over the elements that loop to the gene?**

```python
(genes @ loops @ cre @ calls.dosage).array() @ M
```

A gene-by-patient array. A call is counted once per gene, however many looped elements hold it.

**E7. Which patients carry a mutation in an element that loops to an androgen-induced gene?**

```python
np.unique((calls & (cre & induced @ loops))["sample"])
```

**E8. Which high-grade patients carry a mutation in an AR-bound element?**

```python
np.unique((calls.where("gleason >= 8") & (cre & ar))["sample"])
```

`gleason` came from the sample sheet, so it filters the calls directly.

**E9. Which elements hold both an inherited risk variant and a tumour mutation?**

```python
cre & snps & calls
```

**E10. Which genes have mutated looped elements in the most patients?**

```python
genes.top(20, by=((genes @ loops @ cre @ calls).array() @ M > 0).sum(1))
```

**E11. Which deletions fall in a promoter?**

```python
calls.where(type="deletion") & promoters
```

## F. Copy number

A copy number segment is a record like a variant call: it carries its patient in the column
`sample` and stands at an interval. It needs no new kind of object and no new operator. `gain` and
`loss` are the segments above and below a threshold of the log2 ratio. Each has its own
segments-by-patients array, with the same columns as `M`: every patient of the sample sheet.

```python
S, _ = cnv.indicator("sample", levels=patients)        # segments x patients
G, _ = gain.indicator("sample", levels=patients)
D, _ = loss.indicator("sample", levels=patients)
```

**F1. Which genes are deeply deleted in the most patients?**

```python
genes.top(20, by=((genes @ loss).array() @ D > 0).sum(1))
```

**F2. Which patients have a deep deletion of one given gene?**

```python
np.unique((loss & genes["PTEN"])["sample"])
```

**F3. Which patients have a gain of an element that loops to one given gene?**

```python
np.unique((gain & (cre & genes["AR"] @ loops))["sample"])
```

**F4. Which patients lost a looped element of a gene and kept the gene itself?**

```python
np.setdiff1d((loss & (cre & genes["PTEN"] @ loops))["sample"], (loss & genes["PTEN"])["sample"])
```

Sets of patients are compared with numpy: `np.setdiff1d` keeps the patients of the first set that are not in the second.

**F5. What is the copy number of every element in every patient?**

```python
(cre @ cnv.log2).array() @ S
```

An element-by-patient array of the log2 ratio. An element that crosses a breakpoint adds the values of both segments.

**F6. Which elements are gained in the most patients?**

```python
cre.top(20, by=((cre @ gain).array() @ G > 0).sum(1))
```

The product goes through the patients, so patients are counted. `(cre @ gain).count()` would count segments.

**F7. Which patients have both a mutation in an AR binding site and a gain of one given gene?**

```python
np.intersect1d((calls & ar)["sample"], (gain & genes["AR"])["sample"])
```

**F8. Which elements hold a tumour mutation and lie in a deep deletion in some patient?**

```python
cre & calls & loss
```

**F9. Which elements lie in a region the cell line itself has amplified?**

```python
cre & cn.where("value >= 4")
```

Signal and contacts scale with copy number, so this marks the elements whose measured values need care.

**F10. What is the copy number of each element in the cell line?**

```python
cre["cn"] = (cre @ cn).sum("value")
```

## Checked answers

The notebook ends by computing fifteen of the answers a second way, from the files themselves:
pandas reads each file, numpy compares every pair of intervals, and no genomeblocks join is used.
The fifteen are A1, B5, B7, B8, B10, D6, D7, E4, E5, E6, E8, F1, F4, F5 and F6. All fifteen agree.

## About the data

The files in `data/` are synthetic, written by `make_data.py`, so the answers here carry no
biology. They stand for the files of a real study:

| Object | Stands for |
|---|---|
| `cre`, `h3k27ac` | H3K27ac ChIP-seq peaks and signal of the cell line |
| `lines["RWPE1"]` | the H3K27ac peaks of a benign line |
| `tfbs` | ChIP-seq peaks of AR, FOXA1, HOXB13 and CTCF |
| `loops`, `hichip`, `hic` | loops, valid read pairs and the contact matrix of an H3K27ac HiChIP experiment |
| `genes` | a gene annotation, with the columns of RNA-seq with and without androgen |
| `snps`, `eqtl` | inherited risk variants of prostate cancer, and eQTLs of prostate tissue |
| `calls`, `cnv`, `clinical` | somatic mutations and copy number segments of a cohort, and its sample sheet, whose columns the calls carry |
| `cn` | copy number of the cell line |

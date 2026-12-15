# Case study for the Results: androgen receptor wiring in prostate cancer

**From androgen receptor (AR) binding to target genes, inherited risk, tumour mutations and copy
number in prostate cancer**, in LNCaP cells plus a patient cohort.

## Status of this version

This version is written in the interface built on the branch `measure-spec` (commit `8c7781a`,
not merged, not pushed). **All 51 questions run as written** on that branch, against synthetic
stand-in files: every code block of this file was executed.

- No real data has been downloaded. Thresholds (`> 5`, `log2fc > 1`, `log2 > 0.3`) and the example
  names (`rs42`, `KLK3`, `PTEN`) are placeholders.
- Questions marked **new spelling** use the measuring interface of this branch. The others use
  only what 3.0.0 already had.

| Piece of the interface | State |
|---|---|
| Every kind read the same way: `gb.Loci.read`, `gb.Pairs.read`, `gb.Genes.read`, `gb.Variants.read`, `gb.Table.read` | built |
| `gb.Signal.read`, `gb.Contacts.read`, a rule stated on the handle | built |
| `genome.hic(resolution=5000)`, a handle with options laid over its rule | built |
| `genome.measure(target, handle, name=...)` with the blocks themselves as target | built |
| A kept measurement as a name of the genome, `genome.ac`, `genome.contact` | built |
| The recipe of every kept measurement in the printout and in `genome.measured` | built |
| `max`, `mean` and `min` beside `count` and `sum` | built |
| A join as a scipy sparse array, `.array()`, and a join times a numpy array, `join @ a` | built |
| Several weights in one join, multiplied as matrices (no question here needs it) | not started |
| A handle type of one's own, by subclassing `gb.Signal` or `gb.Contacts` | not started |

## Why this project

- **Coverage.** It uses every block kind (intervals, loops, gene records, keyed tables, signal,
  contacts, variant calls, copy number segments) and every operator.
- **Continuity.** It has the same block names as the 26-question synthetic benchmark, so the
  benchmark and the case study read as one story.
- **Known answers.** The AR and NKX3-1 risk loci were confirmed by CRISPR interference in LNCaP
  (Giambartolomei et al. 2021, Am J Hum Genet, https://www.cell.com/ajhg/fulltext/S0002-9297(21)00419-5).
- **A published result to reproduce.** It ends on the finding that AR binding sites are highly
  mutated (Morova et al. 2020, Nat Commun, https://www.nature.com/articles/s41467-020-14644-y).

## Data

| Block | Kind | Source | Checked |
|---|---|---|---|
| `cre`, `h3k27ac` | intervals, signal | LNCaP H3K27ac ChIP-seq | source not chosen |
| `tfbs` | intervals with `name` | AR, FOXA1, HOXB13, CTCF ChIP-seq peaks | source not chosen |
| `loops`, `hichip` | pairs, contacts (read pairs) | H3K27ac HiChIP in prostate cell lines (Giambartolomei 2021) | paper exists; not confirmed that valid-pairs files are deposited |
| `hic` | contacts (matrix) | the same HiChIP, binned at 5 kb | to build |
| `genes`, `promoters` | records, intervals | GENCODE | |
| `expression` | table keyed by gene | LNCaP RNA-seq, androgen against vehicle | source not chosen |
| `snps` | single-base intervals | 269 risk variants (Conti 2021, https://pubmed.ncbi.nlm.nih.gov/33398198) or the larger Wang 2023 set (https://doi.org/10.1038/s41588-023-01534-4) | papers exist; file format not checked |
| `eqtl` | table | GTEx prostate | from memory |
| `calls`, `patients` | records keyed by sample, table | whole-genome somatic mutations; the Pan-Cancer Analysis of Whole Genomes (PCAWG) has prostate projects | open access of the calls not confirmed |
| `benign.cre` | second genome | a benign prostate line, e.g. RWPE1 | from memory |
| `cnv` | records keyed by sample | copy number segments of the same cohort (sample, chrom, start, end, log2 ratio) | PCAWG has consensus copy number, from memory; access not confirmed |
| `cn` | intervals with a value | copy number segments of the LNCaP line itself | source not chosen |

## Step 1. Read the data (new spelling)

Every kind of data is stated with `gb.<Kind>.read(file, options)`. Stating it is optional: a plain
path is detected from its extension. `gb.Block` is for records of one's own, as the copy number
segments here: a table that is stood at its positions.

```python
import numpy as np
import genomeblocks as gb

genome = gb.Genome("LNCaP", assembly="hg38")
benign = gb.Genome("RWPE1", assembly="hg38")

# data that is read into memory
genome.add("cre",        gb.Loci.read("LNCaP_H3K27ac.narrowPeak", keep=["signalValue"]))
benign.add("cre",        gb.Loci.read("RWPE1_H3K27ac.narrowPeak"))
genome.add("tfbs",       gb.Loci.read("tfbs.bed", keep=["name"]))        # AR, FOXA1, HOXB13, CTCF, named
genome.add("genes",      gb.Genes.read("gencode.gtf"))                   # gene records and their promoters
genome.add("loops",      gb.Pairs.read("LNCaP_hichip.bedpe"))
genome.add("snps",       gb.Loci.read("risk_variants.vcf", keep=["id", "P"]), key="id")
genome.add("calls",      gb.Variants.read("cohort.vcf"))                 # one record per allele a patient carries
genome.add("expression", gb.Table.read("androgen_vs_vehicle.tsv"), key="gene_name")
genome.add("eqtl",       gb.Table.read("gtex_prostate.tsv"))
genome.add("patients",   gb.Table.read("clinical.tsv"), key="sample")
genome.add("cnv",        gb.Block(gb.Table.read("cohort_segments.tsv"),  # one record per segment of a patient
                                  at=("chrom", "start", "end"), key="sample"))
genome.add("cn",         gb.Loci.read("LNCaP_copy_number.bedGraph", keep=True))   # the line itself, column `value`

# handles: the file stays on disk, and its rule is stated once
genome.add("h3k27ac", gb.Signal.read("LNCaP_H3K27ac.bw"))                    # a value per base
genome.add("hichip",  gb.Contacts.read("LNCaP.allValidPairs", flank=2500))   # read pairs
genome.add("hic",     gb.Contacts.read("LNCaP.mcool", resolution=5000))      # contact matrix
```

## Step 2. Measure (new spelling)

Files are read here and nowhere else. `measure` returns the values as a numpy array. With `name=`
they are also kept and become a name of the genome. Nothing is measured by itself, and nothing is
kept without a name.

```python
elements = genome.cre @ genome.loops @ genome.cre                    # pairs of elements joined by a loop

genome.measure(genome.cre, genome.h3k27ac, name="ac")                # mean acetylation of each element
genome.measure(elements, genome.hichip, name="contact")              # read pairs between the two elements
genome.measure(elements, genome.hic,    name="pixel")                # the 5 kb pixel, for comparison

v = genome.measure(genome.cre, genome.h3k27ac(r=500, stat="max"))    # other options, not kept: an array
```

What was kept can be read back at any time:

```
>>> genome
Genome 'LNCaP' (hg38): 17 blocks
  cre          loci    ...
    ac           mean of h3k27ac (1 file) over each row
  cre -- cre  by loops
    contact      read pairs of hichip between the two rows, flank 2,500, cis pairs under 1,000 bases left out, raw
    pixel        pixel of hic at 5,000 between the two rows, raw

>>> genome.measured          # the same as a table
```

After this step:

- `genome.ac` is the elements weighted by their acetylation.
- `genome.contact` is the pairs of elements joined by a loop, weighted by their read pairs.
- `genome.loops.contact` is the loops with that weight, to place in a join of one's own.

Names used by several questions:

```python
ar      = genome.tfbs.where(name="AR")
induced = genome.genes & genome.expression.where("log2fc > 1 and padj < 0.05")
sig     = genome.snps.where("P < 5e-8")
gc      = genome.genes @ genome.loops @ genome.cre
gain    = genome.cnv.where("log2 > 0.3")
loss    = genome.cnv.where("log2 < -1")
```

## A. Elements on the linear genome

**A1. Which regulatory elements are strongly acetylated?** (new spelling)

```python
genome.cre.where("ac > 5")
```

**A2. Which elements are bound by AR, FOXA1 and HOXB13 together?**

```python
genome.cre & ar & genome.tfbs.where(name="FOXA1") & genome.tfbs.where(name="HOXB13")
```

**A3. Which AR binding sites lie outside every active element?**

```python
ar - genome.cre
```

**A4. Which elements are active in the tumour line and not in the benign line?**

```python
genome.cre - benign.cre
```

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
(new spelling) The answer is an array of sites by bins.

```python
genome.profile(genome.tfbs, genome.h3k27ac(r=2000), bins=100)
```

## B. Wiring through loops

**B1. How many elements loop to each gene?**

```python
gc.count()
```

`count()` works on a join. For each row of the block the join starts from, it counts the distinct
rows of the block the join ends on. What is counted is therefore decided by the last block of the
join, and the answer is the starting rows with a new column, `count`.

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

**B4. Which elements loop to one given gene?** Positive controls: AR and NKX3-1.

```python
genome.cre & genome.genes["KLK3"] @ genome.loops
```

**B5. Which elements are hubs, with the most contact with other elements?** (new spelling)

```python
genome.contact.sum().top(20)
```

`genome.contact.sum(1)` gives the same totals as a numpy array, one per element.

**B6. Which pairs of AR-bound elements are joined by a loop?**

```python
(genome.cre & ar) @ genome.loops @ (genome.cre & ar)
```

**B7. What is the summed activity of the elements that loop to each gene?** (new spelling)

```python
(genome.genes @ genome.loops @ genome.ac).sum().top(20)
```

`genome.ac` is the elements with their acetylation as weight, so the sum per gene adds the
acetylation of each looped element once.

**B8. Which looped pairs of elements have read pairs between them that the 5 kb grid misses?**
(new spelling)

```python
genome.contact.where("loops.contact >= 5 and loops.pixel == 0")
```

**B9. How many elements does each AR-bound element reach through loops?**

```python
((genome.cre & ar) @ genome.loops @ genome.cre).count()
```

**B10. Which genes loop to the most strongly acetylated element?** (new spelling)

```python
(genome.genes @ genome.loops @ genome.ac).max().top(20)
```

`max`, `min` and `mean` are used like `sum`. A gene with no looped element gets no value (NaN),
not 0.

**Leaving the library.** A join is a sparse array, and a measurement is a numpy array. `.array()`
hands out the first, and from there the rest is ordinary scipy and numpy. `C` is genes by elements
with 1 where a loop joins them, and `a` holds one value per element.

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

**D5. What are the full routes from significant variants, through strong elements and loops, to
expressed genes?** (new spelling)

```python
(sig @ genome.cre.where("ac > 5") @ genome.loops
     @ (genome.genes & genome.expression.where("tpm > 1"))).collect("genes", snps="id", cre=["chrom", "start", "end"])
```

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
carries its patient in the column `sample`, which is the key of the sheet. `@ genome.patients`
therefore means "per patient": `count()` counts patients, and `array()` has one column per
patient, where a patient who carries nothing still has a column, of zeros. `&` with the sheet
keeps patients, and `genome.patients.where(...)` chooses them by a clinical column.

**E1. Which tumour mutations fall in an AR binding site?**

```python
genome.calls & ar
```

**E2. Which patients carry a mutation in an AR binding site?**

```python
genome.patients & (genome.calls & ar)
```

**E3. How many mutations does each binding site hold, and do AR sites hold more than the sites of
other factors?** Reproduces Morova 2020; the comparison by factor is a group-by on `name`.

```python
(genome.tfbs @ genome.calls).count()
```

**E4. Which elements are mutated in the most patients?**

```python
(genome.cre @ genome.calls @ genome.patients).count().top(20)
```

**E5. What is the mutation burden of every element in every patient?** An element-by-patient
matrix of summed allele dosage.

```python
(genome.cre @ genome.calls.dosage @ genome.patients).array()
```

**E6. What is the regulatory mutation burden of every gene in every patient, counted over the
elements that loop to the gene?** A gene-by-patient matrix.

```python
(genome.genes @ genome.loops @ genome.cre @ genome.calls.dosage @ genome.patients).array()
```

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
interval. It therefore needs no new block kind and no new operator. `gain` and `loss` are the
segments above and below a threshold of the log2 ratio.

**F1. Which genes are deeply deleted in the most patients?** Expected control: PTEN (from memory,
to be checked).

```python
(genome.genes @ loss @ genome.patients).count().top(20)
```

**F2. Which patients have a deep deletion of one given gene?**

```python
genome.patients & (loss & genome.genes["PTEN"])
```

**F3. Which patients have a gain of an element that loops to one given gene?** The case of
interest is the enhancer upstream of AR.

```python
genome.patients & (gain & (genome.cre & genome.genes["AR"] @ genome.loops))
```

**F4. Which patients lost a looped element of a gene and kept the gene itself?**

```python
(genome.patients & (loss & (genome.cre & genome.genes["PTEN"] @ genome.loops))) - (loss & genome.genes["PTEN"])
```

**F5. What is the copy number of every element in every patient?** An element-by-patient matrix
of the log2 ratio. An element that crosses a breakpoint adds the values of both segments.

```python
(genome.cre @ genome.cnv.log2 @ genome.patients).array()
```

**F6. Which elements are gained in the most patients?**

```python
(genome.cre @ gain @ genome.patients).count().top(20)
```

**F7. Which patients have both a mutation in an AR binding site and a gain of one given gene?**

```python
genome.patients & (genome.calls & ar) & (gain & genome.genes["AR"])
```

**F8. Which elements hold a tumour mutation and lie in a deep deletion in some patient?**

```python
genome.cre & genome.calls & loss
```

**F9. Which elements lie in a region the cell line itself has amplified?** Signal and contacts
scale with copy number, so this marks the elements whose measured values need care.

```python
genome.cre & genome.cn.where("value >= 4")
```

**F10. What is the copy number of each element in the cell line?**

```python
(genome.cre @ genome.cn).sum("value", name="cn")
```

## What was checked

- **All 51 were run** on `measure-spec` (`8c7781a`) on the benchmark's synthetic files plus
  generated stand-ins: a bigWig, a read-pairs file, a 30-sample VCF of 5,999 sites, a patient
  sheet, 1,041 copy number segments of the 30 patients and a segment file for the line, with
  `KLK3` in place of `PTEN` and `AR`. The code blocks were taken from this file and executed in
  order, with only the file names and those gene names replaced.
- **Equal to an independent count:** A1 (a filter on the returned array), B5 (sums over the joined
  pairs), B8 (a filter on the pairs), E4, E5, F1 and F5 (brute-force overlap), and E6 (the sum of
  dosage over the distinct gene and call combinations, so a call is counted once per gene).
- **Equal to `main`:** the measured values themselves (signal, profile, 5 kb pixel, read-pair
  counts) are bit-identical to genomeblocks 3.0.0, and the full test suite of the branch passes
  (2,436 passed, 5 skipped).
- **B7 and B10** equalled brute-force sums and maxima over the looped elements of each gene, and
  `gc @ a` equalled `C @ a`.
- **Only ran, not checked for correctness:** B9, C2–C5, E7–E11, F2–F4 and F6–F9. F10 equalled
  a brute-force count on 3.0.0 and was not rechecked. The ones taken from the benchmark (B1–B4,
  D2, D3, D5–D7) were checked against other libraries, but under the old `Cell` names and before
  this interface.
- **Why the last block of a count matters.** In the synthetic data `(genome.cre @ gain).count()`
  and `(genome.cre @ gain @ genome.patients).count()` differ for 5 elements: the first counts
  segments, the second patients.

## Library problems this exposed

1. **Read pairs between promoters and elements fail.** Counting read pairs raises an error when
   two rows of a block overlap, and promoters of divergent genes do. Still open; no question here
   needs it, since contact is measured between elements.
2. **A column measured on the loops block was not visible in joins.** Fixed on `measure-spec`:
   `genome.loops.contact` is usable wherever a column of the loops file is.

## What the Results section could show

1. **Code size and time on real data.** A subset of the questions (two per group) written also in
   pandas, bioframe and PyRanges, with identical answers.
2. **Positive controls.** B4, D2 and D3 recover the confirmed elements at AR and NKX3-1.
3. **Grid-free contacts.** B8, and the rank agreement between read-pair counts and the 5 kb pixel.
4. **Cohort.** E3 reproduces the excess of mutations at AR sites; E5 and E6 as heat maps.
5. **Copy number.** F1 recovers the known deleted genes; F5 next to E5 shows mutation and copy
   number of the same elements in the same patients.

## Open decisions

- **Cohort.** Which mutation calls can be published from. This decides whether group E is
  reproducible by reviewers.
- **HiChIP.** The public data, or the lab's own LNCaP valid pairs. B8 needs the read pairs either
  way.
- **Counting per patient.** Written here as a join that ends on the sample sheet. Say if a form
  without the sheet is wanted.
- **Copy number values.** The log2 ratio as written here, or absolute copy number, and which
  thresholds define a gain and a deep deletion.
- **Which tumours.** Gain of the AR enhancer is reported in castration-resistant tumours (from
  memory, to be checked), so F3 and F7 need such a cohort; PTEN loss is the control for primary
  tumours.

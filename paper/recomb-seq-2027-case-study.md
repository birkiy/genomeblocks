# Case study for the Results: androgen receptor wiring in prostate cancer

**From androgen receptor (AR) binding to target genes, inherited risk and tumour mutations in
prostate cancer**, in LNCaP cells plus a patient cohort.

Status: all 39 expressions below ran on genomeblocks 3.0.0 (`870a54f`), but only against synthetic
stand-in files. No real data has been downloaded. Thresholds (`> 5`, `log2fc > 1`) and the
example names (`rs42`, `KLK3`) are placeholders from the synthetic data.

## Why this project

- **Coverage.** It uses every block kind (intervals, loops, gene records, keyed tables, signal,
  contacts, variant calls) and every operator.
- **Continuity.** It has the same block names as the 26-question synthetic benchmark, so the
  benchmark and the case study read as one story.
- **Known answers.** The AR and NKX3-1 risk loci were confirmed by CRISPR interference in LNCaP
  (Giambartolomei et al. 2021, Am J Hum Genet, https://www.cell.com/ajhg/fulltext/S0002-9297(21)00419-5).
- **A published result to reproduce.** It ends on the finding that AR binding sites are highly
  mutated (Morova et al. 2020, Nat Commun, https://www.nature.com/articles/s41467-020-14644-y).

## Data

| Block | Kind | Source | Checked |
|---|---|---|---|
| `cre`, `h3k27ac` | intervals, bigWig | LNCaP H3K27ac ChIP-seq | source not chosen |
| `tfbs` | intervals with `name` | AR, FOXA1, HOXB13, CTCF ChIP-seq peaks | source not chosen |
| `loops`, `hichip` | pairs, read pairs | H3K27ac HiChIP in prostate cell lines (Giambartolomei 2021) | paper exists; not confirmed that valid-pairs files are deposited |
| `hic` | contact matrix | the same HiChIP, binned at 5 kb | to build |
| `genes`, `promoters` | records, intervals | GENCODE | |
| `expression` | table keyed by gene | LNCaP RNA-seq, androgen against vehicle | source not chosen |
| `snps` | single-base intervals | 269 risk variants (Conti 2021, https://pubmed.ncbi.nlm.nih.gov/33398198) or the larger Wang 2023 set (https://doi.org/10.1038/s41588-023-01534-4) | papers exist; file format not checked |
| `eqtl` | table | GTEx prostate | from memory |
| `calls`, `patients` | records keyed by sample, table | whole-genome somatic mutations; the Pan-Cancer Analysis of Whole Genomes (PCAWG) has prostate projects | open access of the calls not confirmed |
| `benign.cre` | second genome | a benign prostate line, e.g. RWPE1 | from memory |

## Building the genome

```python
import genomeblocks as gb

genome = gb.Genome("LNCaP", assembly="hg38")
benign = gb.Genome("RWPE1", assembly="hg38")

genome.add("cre", "LNCaP_H3K27ac.narrowPeak", keep=["signalValue"])
benign.add("cre", "RWPE1_H3K27ac.narrowPeak")
genome.add("tfbs", "tfbs.bed", keep=["name"])              # AR, FOXA1, HOXB13, CTCF peaks, named
genome.add("genes", "gencode.gtf")                         # gene records and their promoters
genome.add("expression", "androgen_vs_vehicle.tsv", key="gene_name")
genome.add("loops", "LNCaP_hichip.bedpe")
genome.add("snps", "risk_variants.vcf", keep=["id", "P"], key="id")
genome.add("eqtl", "gtex_prostate.tsv")
genome.add("h3k27ac", "LNCaP_H3K27ac.bw")                  # signal
genome.add("hichip", "LNCaP.allValidPairs")                # read pairs
genome.add("hic", "LNCaP.mcool")                           # contact matrix
genome.add("calls", gb.Block.make("cohort.vcf"))           # or {patient: path} of one file each
genome.add("patients", clinical, key="sample")

genome.measure("cre", "h3k27ac")
genome.measure(("cre", "cre", "loops"), "hichip", flank=2500)    # read pairs, no bins
genome.measure(("cre", "cre", "loops"), "hic", resolution=5000)  # the 5 kb pixel, for comparison
```

Names used by several questions:

```python
ar      = genome.tfbs.where(name="AR")
induced = genome.genes & genome.expression.where("log2fc > 1 and padj < 0.05")
sig     = genome.snps.where("P < 5e-8")
gc      = genome.genes @ genome.loops @ genome.cre
cc      = genome.cre @ genome.loops @ genome.cre
```

## A. Elements on the linear genome

**A1. Which regulatory elements are strongly acetylated?**

```python
genome.cre.where("h3k27ac > 5")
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

```python
genome.profile("tfbs", "h3k27ac", bins=100, r=2000)
```

## B. Wiring through loops

**B1. How many elements loop to each gene?**

```python
gc.count()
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

**B5. Which elements are hubs, with the most contact with other elements?**

```python
cc.sum("loops.hichip").top(20)
```

**B6. Which pairs of AR-bound elements are joined by a loop?**

```python
(genome.cre & ar) @ genome.loops @ (genome.cre & ar)
```

**B7. Which genes receive the most activity by contact from their looped elements?**

```python
(genome.genes @ genome.cre @ genome.loops @ genome.cre).sum("h3k27ac * loops.hichip", name="abc").top(20)
```

**B8. Which looped pairs of elements have read pairs between them that the 5 kb grid misses?**

```python
cc.where("loops.hichip >= 5 and loops.hic == 0")
```

**B9. How many elements does each AR binding site reach through loops?**

```python
(ar @ genome.cre @ genome.loops @ genome.cre).count()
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
(genome.genes @ genome.loops @ (genome.cre & ar)).count(name="ar_elements")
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
(sig @ genome.cre @ genome.loops @ genome.genes).count(name="genes_reached")
```

**D5. What are the full routes from significant variants, through strong elements and loops, to
expressed genes?**

```python
(sig @ genome.cre.where("h3k27ac > 5") @ genome.loops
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
(genome.tfbs @ genome.calls).count(name="mutations")
```

**E4. Which elements are mutated in the most patients?**

```python
(genome.cre @ genome.calls @ genome.patients).count(name="patients").top(20)
```

**E5. What is the mutation burden of every element in every patient?** An element-by-patient
matrix of summed allele dosage.

```python
(genome.cre @ genome.calls.dosage @ genome.patients).matrix()
```

**E6. What is the regulatory mutation burden of every gene in every patient, counted over the
elements that loop to the gene?** A gene-by-patient matrix.

```python
(genome.genes @ genome.loops @ genome.cre @ genome.calls.dosage @ genome.patients).matrix()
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
(genome.genes @ genome.loops @ genome.cre @ genome.calls @ genome.patients).count(name="patients").top(20)
```

**E11. Which deletions fall in a promoter?**

```python
genome.calls.where(type="deletion") & genome.promoters
```

## What was checked

- **All run.** Every expression executed on the benchmark's synthetic files plus generated
  stand-ins: a bigWig, a read-pairs file, a 30-sample VCF of 5,999 sites and a patient table.
- **E5** equals a brute-force count.
- **E6** equals the sum of dosage over the distinct (gene, call) combinations of the collected
  routes, so a call is counted once per gene.
- **Not checked for correctness.** The other new compositions (B7, B9, C2–C5, E7–E11) only ran.
  The ones taken from the benchmark (B1–B4, D2, D3, D5–D7) were checked against other libraries,
  but under the old `Cell` names.

## Two library problems this exposed

1. **Read pairs between promoters and elements fail.**
   `genome.measure(("cre", "promoters", "loops"), "hichip", flank=2500)` raises an error when two
   promoters overlap. This happened in the synthetic data and will happen with real divergent
   genes. B7 works around it by reaching the gene through the element at its promoter.
2. **A column measured on the loops block is not visible in joins.** After
   `genome.measure("loops", "hichip", flank=2500)`, a join through `loops` does not offer
   `loops.hichip`. It has to be measured on the relation, as in the setup above.

## What the Results section could show

1. **Code size and time on real data.** A subset of the questions (two per group) written also in
   pandas, bioframe and PyRanges, with identical answers.
2. **Positive controls.** B4, D2 and D3 recover the confirmed elements at AR and NKX3-1.
3. **Grid-free contacts.** B8, and the rank agreement between read-pair counts and the 5 kb pixel.
4. **Cohort.** E3 reproduces the excess of mutations at AR sites; E5 and E6 as heat maps.

## Open decisions

- **Cohort.** Which mutation calls can be published from. This decides whether group E is
  reproducible by reviewers.
- **HiChIP.** The public data, or the lab's own LNCaP valid pairs. B8 needs the read pairs either
  way.
- **Library.** Whether to fix the two problems above before writing the Results.

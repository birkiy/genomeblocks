---
title: "Full run & figures"
parent: "Example: AR & FOXA1"
layout: default
nav_order: 6
---

{: .note }
> This is the AR & FOXA1 notebook executed end to end with genomeblocks 3.0,
> with its figures and result tables. The previous pages explain the
> *concepts*; this one shows the actual run. Source:
> [`examples/ar_foxa1_lncap/`](https://github.com/birkiy/genomeblocks/tree/main/examples/ar_foxa1_lncap).

# AR & FOXA1 in LNCaP (±DHT)

How the **androgen receptor (AR)** cistrome depends on the pioneer factor
**FOXA1** after androgen (DHT) stimulation in LNCaP cells.

Data are ChIP-Atlas (hg38) peaks + bigwigs — run `./download_data.sh` first.
LNCaP, 0h vs 4h DHT, for FOXA1, AR, and ATAC-seq (two ATAC replicates / condition).

> **Note** — FOXA1 4h peaks use `SRX23002841.05.bed` (matching the FOXA1 4h
> bigwig). The hg38 reference files (genome FASTA, gene GTF, motif database,
> chromosome sizes, ChIP-Atlas peak collection and its metadata) are not
> downloaded by the script: the next cell expects them under `data/ref/`;
> edit the paths for your environment.

## 0. Setup — paths & helpers

```python
import time
import warnings
from contextlib import contextmanager

import numpy as np
import matplotlib.pyplot as plt

import genomeblocks as gb
from genomeblocks import Loci, Genes, Atlas, browser
from genomeblocks.signal_draw import plot_heatmap
from genomeblocks.motifs import scan_motifs_matrix, bootstrap_enrichment


@contextmanager
def timer(label):
    """Print a step's wall-clock time."""
    t0 = time.perf_counter()
    print(f"\u25b6 {label} ...")
    try:
        yield
    finally:
        print(f"\u2713 {label} \u2014 {time.perf_counter() - t0:.1f}s")


# show each warning as one line: its class and message
warnings.formatwarning = lambda message, category, *args, **kwargs: f"{category.__name__}: {message}\n"


# --- downloaded data (see download_data.sh) ---
DATA = "data"
SRX = {
    "FOXA1_0h": "SRX23002839", "FOXA1_4h": "SRX23002841",
    "AR_0h":    "SRX23002834", "AR_4h":    "SRX23002836",
    "ATAC_0h_r1": "SRX23002894", "ATAC_0h_r2": "SRX23002895",
    "ATAC_4h_r1": "SRX23002898", "ATAC_4h_r2": "SRX23002899",
}
PEAK = {k: f"{DATA}/{s}.05.bed" for k, s in SRX.items()}
BW   = {k: f"{DATA}/{s}.bw"     for k, s in SRX.items()}

# --- hg38 references (edit for your environment) ---
REF = f"{DATA}/ref"
GENOME_FA  = f"{REF}/hg38.fa"                                     # with its .fai index
GTF        = f"{REF}/gencode.v49.annotation_protein_coding.gtf"
MOTIF_DB   = f"{REF}/H14CORE_jaspar_format_lightmotif.txt"        # HOCOMOCO v14 core, JASPAR counts
CHROMSIZES = f"{REF}/hg38.chrom.sizes"
ATLAS_META = f"{REF}/hg38_tfs_meta.tsv"                           # id, antigen, class, cell line; no header
ATLAS_DIR  = f"{REF}/ChIP-Atlas"                                  # one <SRX>.20.bed.gz per experiment
```

## 1. Load peaks

```python
with timer("load peak files"):
    peaks = {k: Loci.make(v) for k, v in PEAK.items()}

for k, v in peaks.items():
    print(f"{k:12} {len(v):>8,} peaks")
```

```
▶ load peak files ...
✓ load peak files — 0.9s
FOXA1_0h        8,657 peaks
FOXA1_4h       10,870 peaks
AR_0h             910 peaks
AR_4h           3,645 peaks
ATAC_0h_r1     53,671 peaks
ATAC_0h_r2     62,741 peaks
ATAC_4h_r1     47,780 peaks
ATAC_4h_r2     51,196 peaks
```

## 2. Accessible chromatin — union of ATAC peaks

Join the four ATAC peak sets (both conditions, both reps) with `+`, a set union
that keeps an interval called in two replicates once, and `merge()` overlapping
intervals into one accessible-region set (the result comes back in genome order).

```python
with timer("ATAC union (accessible regions)"):
    accessible = (peaks["ATAC_0h_r1"] + peaks["ATAC_0h_r2"]
                  + peaks["ATAC_4h_r1"] + peaks["ATAC_4h_r2"]).merge()

print(f"accessible regions (merged): {len(accessible):,}")
```

```
▶ ATAC union (accessible regions) ...
✓ ATAC union (accessible regions) — 0.1s
accessible regions (merged): 72,470
```

## 3. AR / FOXA1 binding inside vs outside accessible chromatin

```python
rows = []
for name in ["AR_0h", "AR_4h", "FOXA1_0h", "FOXA1_4h"]:
    s = peaks[name]
    inside = len(s & accessible)              # peaks overlapping accessible
    total = len(s)
    rows.append((name, inside, total - inside))
    print(f"{name:10} {100 * inside / total:5.1f}% inside accessible ({inside:,}/{total:,})")

names = [r[0] for r in rows]
ins   = np.array([r[1] for r in rows])
outs  = np.array([r[2] for r in rows])
fig, ax = plt.subplots(figsize=(5, 3))
ax.bar(names, ins,  label="inside accessible", color="#4c78a8")
ax.bar(names, outs, bottom=ins, label="outside", color="#d6d6d6")
ax.set_ylabel("peaks"); ax.legend(frameon=False, fontsize=8)
ax.set_title("TF binding vs accessibility")
plt.xticks(rotation=30, ha="right"); plt.tight_layout()
```

```
AR_0h       31.2% inside accessible (284/910)
AR_4h       83.0% inside accessible (3,027/3,645)
FOXA1_0h    85.0% inside accessible (7,362/8,657)
FOXA1_4h    88.0% inside accessible (9,561/10,870)
```

![figure]({{ '/assets/images/ar_foxa1/ar_foxa1_lncap_7_1.png' | relative_url }})

## 4. Keep only accessible TF peaks

```python
with timer("filter TF peaks to accessible"):
    F0 = peaks["FOXA1_0h"] & accessible
    F4 = peaks["FOXA1_4h"] & accessible
    A4 = peaks["AR_4h"]    & accessible

print(f"accessible  FOXA1 0h={len(F0):,}  FOXA1 4h={len(F4):,}  AR 4h={len(A4):,}")
```

```
▶ filter TF peaks to accessible ...
✓ filter TF peaks to accessible — 0.0s
accessible  FOXA1 0h=7,362  FOXA1 4h=9,561  AR 4h=3,027
```

## 5. Venn — FOXA1 (0h, 4h) vs AR (4h)

To venn genomic intervals we merge all peaks into a shared region *universe*,
then label each region by which input set overlaps it (`overlap_any` gives one
boolean per universe row; the row numbers are the region ids). From this:

- **AR+F** = AR 4h peaks that overlap FOXA1 (0h or 4h) — FOXA1-dependent AR
- **AR−F** = AR 4h peaks that overlap no FOXA1 peak — FOXA1-independent AR

```python
from matplotlib_venn import venn3

def venn_id_sets(sets):
    """Merge all peaks into a region universe; return one set of region-ids per
    input set (the ids it overlaps) so matplotlib_venn can count the regions."""
    universe = sum(sets[1:], sets[0]).merge()
    return [set(np.flatnonzero(universe.overlap_any(s)).tolist()) for s in sets]

with timer("venn3 membership"):
    ids = venn_id_sets([F0, F4, A4])

fig, ax = plt.subplots(figsize=(5, 5))
venn3(ids, set_labels=["FOXA1 0h", "FOXA1 4h", "AR 4h"], ax=ax)
ax.set_title("Accessible peaks: FOXA1 (0h, 4h) vs AR (4h)")
plt.show()
```

```
▶ venn3 membership ...
✓ venn3 membership — 0.0s
```

![figure]({{ '/assets/images/ar_foxa1/ar_foxa1_lncap_11_1.png' | relative_url }})

```python
with timer("define AR+F / AR-F"):
    F_any = (F0 + F4).merge()            # FOXA1-bound at either timepoint
    ARpF  = A4 & F_any                   # AR 4h that IS FOXA1-bound
    ARmF  = A4 - F_any                   # AR 4h that is NOT FOXA1-bound

print(f"AR+F (FOXA1-dependent): {len(ARpF):,}   AR-F (FOXA1-independent): {len(ARmF):,}")
```

```
▶ define AR+F / AR-F ...
✓ define AR+F / AR-F — 0.0s
AR+F (FOXA1-dependent): 2,515   AR-F (FOXA1-independent): 512
```

## 6. Signal heatmaps across conditions

Extract signal for AR+F and AR−F over all 8 bigwigs, average the two ATAC
replicates per condition (the same averaging the browser does), and draw a
grouped heatmap: ATAC 0h, ATAC 4h, AR 0h, AR 4h, FOXA1 0h, FOXA1 4h.

```python
regions = ARpF + ARmF
groups  = {"AR+F": ARpF, "AR-F": ARmF}

bw_order = ["ATAC_0h_r1", "ATAC_0h_r2", "ATAC_4h_r1", "ATAC_4h_r2",
            "AR_0h", "AR_4h", "FOXA1_0h", "FOXA1_4h"]
bigwigs = [BW[k] for k in bw_order]

with timer("extract signal cube"):
    S = regions.signal(bigwigs, n_bins=200, flank=2000, workers=4)
# signal.tmm(S) would scale each track by its TMM factor; the raw signal is drawn here

# group ATAC replicates by averaging their columns -> 6 conditions
S6 = np.stack([
    S[:, [0, 1], :].mean(1),   # ATAC 0h (rep1+rep2)
    S[:, [2, 3], :].mean(1),   # ATAC 4h (rep1+rep2)
    S[:, 4, :], S[:, 5, :],    # AR 0h, AR 4h
    S[:, 6, :], S[:, 7, :],    # FOXA1 0h, FOXA1 4h
], axis=1)
samples = ["ATAC 0h", "ATAC 4h", "AR 0h", "AR 4h", "FOXA1 0h", "FOXA1 4h"]
vmax = float(np.percentile(S6, 99))
print(f"cube {S.shape} -> {S6.shape}; 99th percentile {vmax:.2f}")

with timer("draw heatmap"):
    axes = plot_heatmap(regions, S6, groups=groups, sets=["AR+F", "AR-F"],
                        samples=samples, vmax=vmax, ymax=vmax, height=2000)
```

```
▶ extract signal cube ...
[INFO] Extracting 8 bigwigs for 3027 loci into 200 bins (span=False, agg='mean', workers=4).
✓ extract signal cube — 2.3s
cube (3027, 8, 200) -> (3027, 6, 200); 99th percentile 9.95
▶ draw heatmap ...
✓ draw heatmap — 0.2s
```

![figure]({{ '/assets/images/ar_foxa1/ar_foxa1_lncap_14_3.png' | relative_url }})

## 7. Genomic annotation of AR+F vs AR−F

```python
with timer("load genes (GTF)"):
    genes = Genes.make(GTF)

with timer("annotate AR+F / AR-F"):
    annot_pf = genes.annotations(ARpF)
    annot_mf = genes.annotations(ARmF)

fig, axes = plt.subplots(1, 2, figsize=(9, 4))
for ax, df, title in [(axes[0], annot_pf, "AR+F"), (axes[1], annot_mf, "AR-F")]:
    vc = df["annotation"].value_counts()
    ax.pie(vc.values, labels=vc.index, autopct="%1.0f%%", textprops={"fontsize": 7})
    ax.set_title(f"{title}  (n={len(df):,})")
plt.tight_layout()
```

```
▶ load genes (GTF) ...
✓ load genes (GTF) — 5.8s
▶ annotate AR+F / AR-F ...
UserWarning: 77 rows of L lie on chromosomes the annotation lacks (chr14_GL000225v1_random, chr14_KI270724v1_random, chr16_KI270728v1_random, ...)
✓ annotate AR+F / AR-F — 0.4s
UserWarning: 2 rows of L lie on chromosomes the annotation lacks (chr22_KI270733v1_random, chrUn_GL000220v1)
```

![figure]({{ '/assets/images/ar_foxa1/ar_foxa1_lncap_16_5.png' | relative_url }})

## 8. Motif enrichment — AR+F vs AR−F

Scan the motif library (HOCOMOCO v14 core, JASPAR count format) over AR+F,
AR−F, and the accessible (ATAC) regions as the background pool, then bootstrap
the log-fold-change. Sorting by `LFC` (= LFC_AR+F − LFC_AR−F) gives motifs
preferential to each set. The scanner reads the windows from the FASTA through
its index and closes the file when it returns; to hold the genome in memory
instead, pass `gb.read_fasta(GENOME_FA)` in place of the path.

```python
# background pool: every accessible region (the bootstrap draws 500 at a time)
pool = accessible

with timer("scan motifs (AR+F, AR-F, pool)"):
    mat_pf   = scan_motifs_matrix(ARpF, GENOME_FA, MOTIF_DB, r=250, workers=8)
    mat_mf   = scan_motifs_matrix(ARmF, GENOME_FA, MOTIF_DB, r=250, workers=8)
    mat_pool = scan_motifs_matrix(pool, GENOME_FA, MOTIF_DB, r=250, workers=8)
print(f"motif matrices: AR+F {mat_pf.shape}, AR-F {mat_mf.shape}, pool {mat_pool.shape}")

with timer("bootstrap enrichment"):
    enr = bootstrap_enrichment({"AR+F": mat_pf, "AR-F": mat_mf},
                               ref=mat_pool, boot=100, sample=500, seed=0)

show = ["Factor", "LFC", "LFC_AR+F", "LFC_AR-F"]
ranked = enr.sort_values("LFC", ascending=False)
print("Top motifs in AR+F (FOXA1-dependent):")
display(ranked.head(10)[show])
print("Top motifs in AR-F (FOXA1-independent):")
display(ranked.tail(10)[show].iloc[::-1])
```

```
▶ scan motifs (AR+F, AR-F, pool) ...
UserWarning: 4 of 72470 windows score 0: 0 on chromosomes missing from the FASTA, 4 running off a chromosome end, 0 holding letters other than A C G T N
✓ scan motifs (AR+F, AR-F, pool) — 10.2s
motif matrices: AR+F (2515, 1595), AR-F (512, 1595), pool (72470, 1595)
▶ bootstrap enrichment ...
✓ bootstrap enrichment — 2.5s
Top motifs in AR+F (FOXA1-dependent):
```

|  | Factor | LFC | LFC_AR+F | LFC_AR-F |
|---|---|---|---|---|
| 1439 | ZN671.H14CORE.0.P.C | 0.210842 | 0.201273 | -0.009569 |
| 1098 | TSH2.H14CORE.0.SG.A | 0.153191 | 0.149330 | -0.003861 |
| 240 | FOXA2.H14CORE.0.PSM.A | 0.126346 | 0.075877 | -0.050469 |
| 242 | FOXA3.H14CORE.0.PS.A | 0.108437 | 0.078202 | -0.030235 |
| 265 | FOXL2.H14CORE.0.PSM.A | 0.096419 | 0.069623 | -0.026797 |
| 266 | FOXM1.H14CORE.0.P.B | 0.091988 | 0.074143 | -0.017846 |
| 271 | FOXP1.H14CORE.0.PS.A | 0.091605 | 0.075136 | -0.016469 |
| 262 | FOXK1.H14CORE.0.PS.A | 0.089239 | 0.056245 | -0.032994 |
| 238 | FOXA1.H14CORE.0.P.B | 0.082882 | 0.052795 | -0.030086 |
| 1513 | ZN800.H14CORE.0.PSG.A | 0.075093 | 0.038774 | -0.036320 |

```
Top motifs in AR-F (FOXA1-independent):
```

|  | Factor | LFC | LFC_AR+F | LFC_AR-F |
|---|---|---|---|---|
| 7 | ANDR.H14CORE.0.P.B | -0.152667 | 0.078639 | 0.231306 |
| 836 | PRGR.H14CORE.0.P.B | -0.091029 | 0.067898 | 0.158927 |
| 293 | GCR.H14CORE.0.PS.A | -0.085528 | 0.034008 | 0.119535 |
| 491 | KLF16.H14CORE.1.P.B | -0.079514 | -0.240093 | -0.160579 |
| 1559 | ZNF48.H14CORE.0.PSG.A | -0.071219 | -0.041029 | 0.030190 |
| 553 | MAZ.H14CORE.1.P.B | -0.070974 | -0.177320 | -0.106346 |
| 1122 | VEZF1.H14CORE.1.P.B | -0.063601 | -0.122012 | -0.058411 |
| 557 | MCR.H14CORE.0.S.B | -0.057377 | 0.027718 | 0.085095 |
| 1121 | VEZF1.H14CORE.0.P.C | -0.056297 | -0.148801 | -0.092504 |
| 506 | KMT2A.H14CORE.0.P.B | -0.053831 | -0.302884 | -0.249053 |

## 9. ChIP-Atlas differential enrichment (GIGGLE)

Index the ChIP-Atlas hg38 peak collection (one track per experiment) as an
`Atlas`, then score every track with GIGGLE, using each region set as the
other's reference, to find TF tracks differentially enriched between AR+F and
AR−F. The counts are exact interval overlaps.

> Building the index over the full ChIP-Atlas collection is the heavy step:
> 33,368 files and 116.7 million intervals took 60 s in our run, and the
> process's memory peaked at 4.3 GB. `atlas.save("chipatlas_hg38")` writes the
> index to a folder and `Atlas.load("chipatlas_hg38")` reads it back in a later
> session.

```python
with timer("build ChIP-Atlas index"):
    atlas = Atlas.make(
        ATLAS_DIR, chrom_sizes=CHROMSIZES,
        meta=ATLAS_META,
        name_pattern=r"([^.]+)",                       # SRX23002840.20.bed.gz -> SRX23002840
        meta_columns=["id", "antigen", "class", "cell_line"],  # meta TSV is header-less
        meta_id_col="id",
    )
print(atlas)

with timer("GIGGLE AR+F vs AR-F"):
    enr_pf = atlas.giggle(ARpF, ref=ARmF)    # enriched in AR+F over AR-F
    enr_mf = atlas.giggle(ARmF, ref=ARpF)    # enriched in AR-F over AR+F

cols = ["name", "antigen", "class", "cell_line", "n_overlaps", "n_ref_overlaps",
        "odds_ratio", "p", "giggle_score"]
print("TF tracks enriched in AR+F (FOXA1-dependent):")
display(enr_pf.head(15)[cols])
print("TF tracks enriched in AR-F (FOXA1-independent):")
display(enr_mf.head(15)[cols])
```

```
▶ build ChIP-Atlas index ...
UserWarning: 1,279,184 rows in 32576 tracks lie on chromosomes chrom_sizes lacks ('chrUn_KI270466v1', 'chrUn_KI270336v1', 'chrUn_KI270337v1', 'chrUn_KI270438v1', 'chrUn_KI270467v1', ...) and are dropped
✓ build ChIP-Atlas index — 59.7s
Atlas(tracks=33368, intervals=116,715,799, genome_size=3,088,286,401)
▶ GIGGLE AR+F vs AR-F ...
UserWarning: query: 77 rows lie on chromosomes the atlas lacks ('chr14_GL000225v1_random', 'chr14_KI270724v1_random', 'chr16_KI270728v1_random', 'chr1_KI270706v1_random', 'chr1_KI270709v1_random', ...) and are dropped
UserWarning: ref: 2 rows lie on chromosomes the atlas lacks ('chr22_KI270733v1_random', 'chrUn_GL000220v1') and are dropped
UserWarning: query: 2 rows lie on chromosomes the atlas lacks ('chr22_KI270733v1_random', 'chrUn_GL000220v1') and are dropped
UserWarning: ref: 77 rows lie on chromosomes the atlas lacks ('chr14_GL000225v1_random', 'chr14_KI270724v1_random', 'chr16_KI270728v1_random', 'chr1_KI270706v1_random', 'chr1_KI270709v1_random', ...) and are dropped
✓ GIGGLE AR+F vs AR-F — 2.1s
TF tracks enriched in AR+F (FOXA1-dependent):
```

|  | name | antigen | class | cell_line | n_overlaps | n_ref_overlaps | odds_ratio | p | giggle_score |
|---|---|---|---|---|---|---|---|---|---|
| 0 | SRX23002840 | FOXA1 | Prostate | LNCAP | 1045 | 0 | 383.708543 | 8.383024e-110 | 936.299029 |
| 1 | SRX23002841 | FOXA1 | Prostate | LNCAP | 850 | 0 | 273.841940 | 7.357507e-85 | 681.243875 |
| 2 | SRX18285237 | FOXA1 | Prostate | LNCAP | 1448 | 27 | 25.300000 | 3.494462e-128 | 594.083650 |
| 3 | SRX062360 | FOXA1 | Prostate | LNCAP | 1285 | 16 | 32.476404 | 6.259295e-117 | 583.494831 |
| 4 | SRX219284 | FOXA1 | Prostate | LNCAP | 1747 | 66 | 16.801521 | 1.276198e-138 | 561.300605 |
| 5 | SRX14353424 | FOXA1 | Prostate | LNCAP | 1594 | 45 | 19.144601 | 3.911072e-132 | 559.647765 |
| 6 | SRX18285235 | FOXA1 | Prostate | LNCAP | 1348 | 22 | 26.312764 | 1.627585e-118 | 555.689530 |
| 7 | SRX18285236 | FOXA1 | Prostate | LNCAP | 1182 | 13 | 33.503981 | 3.127405e-106 | 534.514894 |
| 8 | SRX1885188 | FOXA1 | Prostate | LNCAP | 1641 | 55 | 16.776125 | 9.019178e-130 | 524.997945 |
| 9 | SRX14353423 | FOXA1 | Prostate | LNCAP | 1408 | 30 | 21.225462 | 4.051360e-118 | 517.433301 |
| 10 | SRX1033282 | FOXA1 | Prostate | LNCAP | 1228 | 17 | 27.875390 | 2.670479e-107 | 511.650430 |
| 11 | SRX5577144 | Epitope tags | Prostate | LNCAP | 1413 | 31 | 20.692683 | 1.209508e-117 | 511.051623 |
| 12 | SRX1885187 | FOXA1 | Prostate | LNCAP | 1514 | 42 | 17.883192 | 1.576194e-121 | 502.602259 |
| 13 | SRX18725439 | FOXA1 | Prostate | LNCAP | 1210 | 17 | 27.064513 | 1.468730e-104 | 494.072010 |
| 14 | SRX1212235 | FOXA1 | Prostate | LNCAP | 1505 | 42 | 17.605474 | 4.719946e-120 | 493.765538 |

```
TF tracks enriched in AR-F (FOXA1-independent):
```

|  | name | antigen | class | cell_line | n_overlaps | n_ref_overlaps | odds_ratio | p | giggle_score |
|---|---|---|---|---|---|---|---|---|---|
| 0 | SRX3070471 | NR3C1 | Breast | MCF 10A | 119 | 178 | 3.876609 | 6.862716e-23 | 43.325113 |
| 1 | SRX3070475 | NR3C1 | Breast | MCF 10A | 95 | 136 | 3.888629 | 3.205558e-19 | 36.234773 |
| 2 | SRX3070473 | NR3C1 | Breast | MCF 10A | 96 | 140 | 3.820245 | 7.196103e-19 | 35.082301 |
| 3 | SRX21439743 | ESR1 | Prostate | LNCAP | 357 | 1122 | 2.744085 | 2.695427e-23 | 32.868349 |
| 4 | SRX306516 | AR | Prostate | DU 145 | 134 | 250 | 3.131252 | 2.119704e-19 | 30.750759 |
| 5 | SRX19970679 | AR | Prostate | PC-346C | 137 | 268 | 2.985917 | 1.724321e-18 | 28.033713 |
| 6 | SRX21439744 | ESR1 | Prostate | LNCAP | 275 | 773 | 2.527989 | 1.257025e-20 | 26.626888 |
| 7 | SRX11646086 | AR | Prostate | Prostate | 90 | 148 | 3.331432 | 3.107905e-15 | 25.187141 |
| 8 | SRX1067070 | AR | Prostate | LHSAR | 273 | 777 | 2.469754 | 9.500060e-20 | 24.812029 |
| 9 | SRX8520802 | NR3C1 | Breast | HCC1187 | 138 | 288 | 2.781086 | 1.275455e-16 | 23.454450 |
| 10 | SRX083219 | AR | Prostate | LNCAP | 201 | 500 | 2.530073 | 3.353166e-18 | 23.401539 |
| 11 | SRX1067071 | AR | Prostate | LHSAR | 256 | 717 | 2.426655 | 9.302351e-19 | 23.061616 |
| 12 | SRX083218 | AR | Prostate | LNCAP | 200 | 503 | 2.490630 | 1.067633e-17 | 22.343262 |
| 13 | SRX21439742 | ESR1 | Prostate | LNCAP | 239 | 661 | 2.378569 | 1.269586e-17 | 21.122007 |
| 14 | SRX3070469 | NR3C1 | Breast | MCF 10A | 40 | 46 | 4.441512 | 1.744846e-10 | 20.990477 |

## 10. Browser view — `chr19:50,792,009-50,923,669`

All six conditions as signal tracks (ATAC replicates passed as a **list** of
bigwigs are averaged into one track), their peak calls (the `Loci` tables loaded
in step 1), and gene models. The region string is 0-based, half-open like every
table.

```python
region = "chr19:50,792,009-50,923,669"
tracks = {
    "ATAC 0h":   [BW["ATAC_0h_r1"], BW["ATAC_0h_r2"]],   # list -> averaged
    "ATAC 4h":   [BW["ATAC_4h_r1"], BW["ATAC_4h_r2"]],
    "AR 0h":     BW["AR_0h"],
    "AR 4h":     BW["AR_4h"],
    "FOXA1 0h":  BW["FOXA1_0h"],
    "FOXA1 4h":  BW["FOXA1_4h"],
    "AR 4h peaks":    peaks["AR_4h"],
    "FOXA1 4h peaks": peaks["FOXA1_4h"],
    "genes":     genes,
}
# share the y-axis within each assay so the 0h -> 4h gain is honest
with timer("browser render"):
    fig, axes = browser(region, tracks, bw_n_bins=2000, figsize=(11, None),
                        bw_share=[["ATAC 0h", "ATAC 4h"],
                                  ["AR 0h", "AR 4h"],
                                  ["FOXA1 0h", "FOXA1 4h"]])
```

```
▶ browser render ...
✓ browser render — 0.6s
```

![figure]({{ '/assets/images/ar_foxa1/ar_foxa1_lncap_22_2.png' | relative_url }})

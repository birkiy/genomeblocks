#!/usr/bin/env python3
"""Build case_study_se.ipynb and, by default, execute it (outputs stored in the notebook).

    python examples/case_study_se/make_notebook.py            # build and execute
    python examples/case_study_se/make_notebook.py --no-run   # build without outputs

Executing needs the synthetic benchmark data in benchmarks/data (benchmarks/make_data.py:
chromsizes peaks bw gtf loops hichip_avp, plus the 5 kb .mcool that
benchmarks/bench_architecture.py builds) and MACS3 on PATH or next to the Python
interpreter.
"""
import argparse
from pathlib import Path

import nbformat as nbf

HERE = Path(__file__).resolve().parent
md, code = nbf.v4.new_markdown_cell, nbf.v4.new_code_cell

cells = [
md("""# Case study: HiChIP + ATAC → super-enhancers, prime hubs and a shareable view

genomeblocks 3: every step below is a table of numpy columns whose row number is the join key.

```
chrom sizes ─▶ Genome
ATAC peaks ─▶ CREs        GTF/GFF3 + ATAC bw ─▶ Genes (isoform-fixed)
HiChIP bedpe + mcool ─▶ Architecture ─▶ O/E · genes · prime hubs
HiChIP allValidPairs ─▶ short-range ends ─▶ MACS3 peaks + coverage bigWig ─▶ SEs
                     ─▶ shared / SE-only / prime-only genes ─▶ View (one HTML)
```

This notebook runs on **synthetic hg38-shaped stand-ins** from the benchmark data. The first code cell shows where to put the paths of your own files (for example mESC on mm10)."""),
code("""import os, shutil, sys, time, warnings
from contextlib import contextmanager
import numpy as np, pandas as pd
import matplotlib.pyplot as plt
warnings.filterwarnings("ignore", message=".*(cairo|draw module).*")

import genomeblocks as gb
from genomeblocks import hichip, View
from genomeblocks.se import call_se

@contextmanager
def timer(label):
    t = time.perf_counter(); yield
    print(f"⏱  {label}: {time.perf_counter() - t:,.1f} s")

# ── your files (for example mESC, mm10) ─────────────────────────────────────
# CS, ATAC_BED, ATAC_BW = "mm10.chrom.sizes", "atac_peaks.narrowPeak", "atac.bigWig"
# BEDPE, MCOOL, AVP     = "hichip_H3K27ac.bedpe", "hichip_H3K27ac_5kb.mcool", "hichip_H3K27ac.allValidPairs"
# GTF, GSIZE            = "gencode.vM25.annotation.gtf", "mm"
# ── synthetic stand-ins (benchmarks/make_data.py) ───────────────────────────
D = "../../benchmarks/data/"
CS, ATAC_BED, ATAC_BW = D + "hg38.chrom.sizes", D + "peaks_A_100000.bed", D + "signal_0.bw"
BEDPE, MCOOL, AVP, GTF, GSIZE = D + "loops.bedpe", D + "hic_5kb.mcool", D + "hichip.allValidPairs", D + "genes.gtf", "hs"

RES, STITCH, W, MAXD, QHIC = 5000, 12_500, 5000, 50_000, 10
WORK = "work"; os.makedirs(WORK, exist_ok=True)
MACS3 = shutil.which("macs3") or os.path.join(os.path.dirname(sys.executable), "macs3")
PR_COL, SE_COL = "#DA0000", "#FF6600\""""),
md("## 1 · Genome\nOne chromosome table with sizes, passed to every reader with `genome=`, so all tables share one set of chromosome codes. A file whose chromosome names follow another style (`1` against `chr1`) raises `ValueError` instead of matching nothing."),
code("""genome = gb.Genome.from_sizes(CS, name="synthetic hg38")
genome"""),
md("""## 2 · CREs from ATAC peaks

`Loci.make` reads the peaks in genome order. A `Loci` holds each interval once: a narrowPeak file that repeats an interval for several summits needs `on_duplicate="first"`, which keeps the first row of each."""),
code("""with timer("Loci.make"):
    cre = gb.Loci.make(ATAC_BED, genome=genome, on_duplicate="first")
cre"""),
md("""## 3 · Genes, isoform-fixed

`cre=` and `bw=` run `select_isoforms` on the parsed annotation. A transcript is supported when its start window (TSS ± `W`) overlaps an ATAC peak and its window signal reaches `min_frac` of the best candidate in its gene. Each gene then points at its longest supported isoform; a gene without a supported isoform keeps all of its transcripts as candidates."""),
code("""with timer("Genes.make + select_isoforms"):
    genes = gb.Genes.make(GTF, genome=genome, cre=cre, bw=[ATAC_BW], r=W,
                          kw={"min_frac": 0.5, "rank": "longest", "verbose": True})
plain = gb.Genes.make(GTF, genome=genome)
tss = lambda G: G.tss.starts[G.genes["tss"]]                     # 0-based TSS base of each gene record
moved = np.abs(tss(genes) - tss(plain))
print(f"{(moved > 0).sum():,} of {len(genes):,} genes moved their TSS onto an ATAC-supported isoform "
      f"(median shift {np.median(moved[moved > 0]) / 1e3:.1f} kb)")
g = genes[int(np.argmax(moved))]
print(g, "· canonical:", g.canonical)
genes"""),
md("""## 4 · Architecture: loops → Hi-C weights → O/E → genes → prime hubs

`add_mcool` stores the raw contact of each edge in `ep.w`. This case study ranks CREs by observed / expected contact, so it runs `normalize` (which writes `ep.n`) and passes `"n"` to `annotate` and `prime_hubs`. `prime_hubs` sums `ep.n` per CRE into `vp.strength_n` and marks the CREs above the knee of that strength in `vp.primehub`."""),
code("""with timer("make → add_mcool → normalize → annotate → prime_hubs"):
    A = (gb.Architecture.make(cre, BEDPE, verbose=False)
           .add_mcool(MCOOL, resolution=RES, verbose=False)
           .normalize(verbose=False)
           .annotate(genes, key="n", name="gene_n", verbose=False)
           .prime_hubs("n", gene="gene_n", verbose=False))
HUB = np.asarray(A.vp.primehub)
prime_names = set(A.vp.gene_n[HUB]) - {""}
print(f"{int(HUB.sum()):,} prime CREs ({len(prime_names):,} prime genes by vertex label)")
A"""),
md("""## 5 · HiChIP short-range track, inside genomeblocks

Cis pairs ≤ 1 kb → both 5′ ends → 147 bp fragments → coverage bigWig. `shortrange_ends` returns each distinct end once with its read count in `n_reads`; `write_bed` writes each end once per read (the MACS3 input), and `fragments` → `to_bigwig` weight the coverage by `n_reads`. Peak calling stays with MACS3."""),
code("""with timer("allValidPairs → short-range 5' ends"):
    ends = hichip.shortrange_ends(AVP, max_dist=1000, genome=genome)
print(f"{len(ends):,} distinct ends from {int(ends.cols['n_reads'].sum()):,} read ends")
with timer("MACS3 on the ends"):
    np_path = hichip.macs3(hichip.write_bed(ends, f"{WORK}/sr1kb_ends.bed"), "sr1kb", f"{WORK}/peaks",
                           gsize=GSIZE, exe=MACS3)
with timer("fragments → coverage → bigWig"):
    K27_BW = hichip.to_bigwig(hichip.fragments(ends, 147, genome), f"{WORK}/H3K27ac_HiChIP_shortrange.bw", genome)"""),
md("""## 6 · Super-enhancers (ROSE: stitch 12.5 kb · summed signal · slope-1 knee)

`call_se` stitches peaks within `STITCH` bp, scores each stitched region by its summed signal over the bigWigs, and keeps the regions above the slope-1 knee of the ranked scores. `return_all=True` also returns every stitched region with its `score`."""),
code("""peaks = gb.Loci.make(np_path, genome=genome, keep=["qValue"])
peaks = peaks.take(peaks.cols["qValue"] >= QHIC)                   # -log10 q filter
with timer("call_se"):
    SE, allr = call_se(peaks, [K27_BW], stitch=STITCH, workers=4, verbose=True, return_all=True)

y = np.sort(allr.cols["score"])
fig, ax = plt.subplots(figsize=(5, 3.2))
ax.plot(np.arange(len(y)), y, color="0.3", lw=1.2)
ax.axhline(y[len(y) - len(SE)], color=SE_COL, lw=1, ls="--")
ax.set(xlabel="stitched regions, ranked", ylabel="summed signal", title=f"{len(SE):,} SEs above the knee")
plt.tight_layout()"""),
md("""## 7 · Prime genes, SE genes and their overlap

`gene_anchors` lists, per gene record, the linked CREs whose centre lies in the gene's TSS ± `W` window. A gene is prime when one of its anchor CREs is a prime hub. A gene is an SE gene when it is the nearest gene start, within `MAXD`, of an SE (`Genes.nearest` on the genes with an anchor). The anchor budget of a gene is the summed O/E from its anchor CREs to every partner outside them (`group_contact`)."""),
code("""ga = A.gene_anchors(genes, r=W, mode="center")                   # gene record -> anchor CRE rows
FOOT = {int(g): rows.to_numpy() for g, rows in ga.groupby("gene")["row"]}
U = np.array(sorted(FOOT), np.int64)
PRIME = {g for g, rows in FOOT.items() if HUB[rows].any()}

hit = genes.take(U).nearest(SE, max_distance=MAXD)["gene"].to_numpy()
SEG = set(U[hit[hit >= 0]].tolist())
SETS = {"shared": PRIME & SEG, "SE only": SEG - PRIME, "prime only": PRIME - SEG}

budget = A.group_contact(FOOT, key="n")                           # Σ O/E from the anchors to partners
BUD = pd.Series(budget["contact"].to_numpy(), index=budget["group"].astype(int))
NAME = genes.genes["gene_name"]

print(f"{len(cre):,} CREs ({A.n_loci:,} in the network), {int(HUB.sum()):,} prime CREs; {len(SE):,} SEs "
      f"({int(np.median(SE.lengths)):,} bp median), {int(cre.overlap_any(SE).sum()):,} CREs inside; "
      f"{len(U):,} genes with an anchor CRE, {len(PRIME):,} prime genes, {len(SEG):,} SE genes")
pd.DataFrame({k: [len(v), BUD.reindex(sorted(v)).median()] for k, v in SETS.items()},
             index=["genes", "median anchor budget (Σ O/E)"]).round(1)"""),
md("""## 8 · The view: one HTML file to share

Tracks are added like a figure. Regions are one-click buttons: the top shared, SE-only and prime-only genes by anchor budget. The reader can search any gene, click any CRE, and open trans partners side by side."""),
code("""v = View(A, genes=genes, samples={"mESC": "#46a8e4"}, chrom_sizes=genome, anchor_r=W, anchor_mode="center",
         gene_half=500_000, title="mESC CRE Hubs",
         subtitle="H3K27ac HiChIP + ATAC (synthetic stand-in data). Search a gene, click a CRE to see its partners.")
v.anchor_profile("graph O/E (anchor)")
v.cre_values("node strength (Σ O/E)", {"mESC": A.vp.strength_n})
v.signal("ATAC", {"mESC": ATAC_BW})
v.signal("H3K27ac HiChIP (short-range)", {"mESC": K27_BW})
v.intervals("SE", {"SE (HiChIP short-range)": SE}, color=SE_COL)
v.intervals("prime hubs", {"prime CREs": HUB}, color=PR_COL)
v.cres("CREs (anchor yellow · partners black/grey)")
v.loops({"mESC": "n"})
v.genes()
for kind, gs in SETS.items():
    for g in BUD.reindex(sorted(gs)).sort_values(ascending=False).index[:3]:
        v.region(NAME[g], gene=genes.genes["gene_id"][g], note=f"{kind} · anchor Σ O/E {BUD[g]:.1f}")
v.hubs(A.vp.strength_n, label="strength")
with timer("View.save"):
    parts = v.save(f"{WORK}/mesc_view.html")
pd.Series({k: f"{b / 1e6:.2f} MB" for k, b in parts.items()}).to_frame("embedded")"""),
md("""## On your own data

1. Put the paths of your files in the first code cell and set `GSIZE` (`"mm"` for mouse, `"hs"` for human).
2. Run top to bottom. The short-range step reads the allValidPairs once; peak calling is MACS3.
3. Send `work/mesc_view.html` to anyone. It opens in a browser with no install, and all data is inside the file."""),
]


def build() -> nbf.NotebookNode:
    return nbf.v4.new_notebook(cells=[nbf.from_dict(c) for c in cells], metadata={
        "kernelspec": {"name": "python3", "display_name": "Python 3", "language": "python"},
        "language_info": {"name": "python"}})


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description="Build (and execute) case_study_se.ipynb.")
    ap.add_argument("--no-run", action="store_true", help="write the notebook without executing it")
    nb = build()
    if not ap.parse_args().no_run:
        from nbclient import NotebookClient
        NotebookClient(nb, timeout=1800, kernel_name="python3", resources={"metadata": {"path": str(HERE)}}).execute()
    nbf.write(nb, HERE / "case_study_se.ipynb")
    print("wrote", HERE / "case_study_se.ipynb")

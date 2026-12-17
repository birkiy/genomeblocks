"""Write the small synthetic dataset of the case study into paper/data/.

    python paper/make_data.py <folder with the synthetic benchmark files>

The benchmark folder holds cre.narrowPeak, vcap.bed, tfbs.bed, genes.gtf, loops.bedpe, gwas.vcf,
eqtl.tsv, expression.tsv and hic.mcool. They are copied under the names the case study uses, and
the files the benchmark lacks are made here with a fixed seed: a signal track, read pairs, the
variant calls and copy number segments of 30 patients, their sample sheet, and the copy number of
the cell line. Two genes are given the names PTEN and AR so the examples can name them.
"""
import gzip
import pathlib
import re
import shutil
import sys

import numpy as np
import pandas as pd
import pybigtools

base = pathlib.Path(sys.argv[1])
out = pathlib.Path(__file__).resolve().parent / "data"
out.mkdir(exist_ok=True)
rng = np.random.default_rng(0)

# ── copied, under the names of the case study ──────────────────────────
for src, dst in [("cre.narrowPeak", "LNCaP_H3K27ac.narrowPeak"), ("vcap.bed", "RWPE1_H3K27ac.bed"),
                 ("tfbs.bed", "tfbs.bed"), ("loops.bedpe", "LNCaP_hichip.bedpe"),
                 ("gwas.vcf", "risk_variants.vcf"), ("hic.mcool", "LNCaP.mcool")]:
    shutil.copyfile(base / src, out / dst)

# ── two genes named PTEN and AR: the first two, in file order, with several looped elements ───
cre = pd.read_csv(base / "cre.narrowPeak", sep="\t", header=None)
loops = pd.read_csv(base / "loops.bedpe", sep="\t", header=None)
gtf = (base / "genes.gtf").read_text()
genes = pd.DataFrame(re.findall(r'^(\S+)\t\S+\tgene\t(\d+)\t(\d+)\t\S+\t([+-])\t.*?gene_name "([^"]+)"', gtf, re.M),
                     columns=["chrom", "start", "end", "strand", "name"]).astype({"start": int, "end": int})
genes["tss"] = np.where(genes["strand"] == "+", genes["start"] - 1, genes["end"] - 1)


def looped(g) -> int:
    """How many loops have an end within 1 kb of the start of the gene."""
    lo, hi = g.tss - 1000, g.tss + 1000
    a = (loops[0] == g.chrom) & (loops[1] < hi) & (lo < loops[2])
    b = (loops[3] == g.chrom) & (loops[4] < hi) & (lo < loops[5])
    return int((a | b).sum())


picked = [g.name for g in genes.itertuples() if g.name != "KLK3" and looped(g) >= 3][:2]
renamed = dict(zip(picked, ["PTEN", "AR"]))
for old, new in renamed.items():
    gtf = gtf.replace(f'gene_name "{old}"', f'gene_name "{new}"')
(out / "gencode.gtf").write_text(gtf)

expression = pd.read_csv(base / "expression.tsv", sep="\t")
expression["gene_name"] = expression["gene_name"].replace(renamed)
expression["log2fc"] = rng.normal(0, 1.5, len(expression)).round(3)       # androgen against vehicle
expression["padj"] = (rng.uniform(0, 1, len(expression)) ** 3).round(5)
expression.to_csv(out / "androgen_vs_vehicle.tsv", sep="\t", index=False)

eqtl = pd.read_csv(base / "eqtl.tsv", sep="\t")
eqtl["gene_name"] = eqtl["gene_name"].replace(renamed)
eqtl.to_csv(out / "gtex_prostate.tsv", sep="\t", index=False)

# ── a signal track: the signalValue of each region over its bases ─────────────────
sizes = {c: int(g[2].max()) + 100_000 for c, g in cre.groupby(0)}
chroms = sorted(sizes)
rows = cre.sort_values([0, 1])
apart = rows.groupby(0)[2].shift(1).fillna(0) <= rows[1]
bw = pybigtools.open(str(out / "LNCaP_H3K27ac.bw"), "w")
bw.write(sizes, [(r[0], int(r[1]), int(r[2]), float(r[6])) for r in rows[apart].itertuples(index=False)])
bw.close()

# ── read pairs: 60,000, each with one end in each anchor of a loop ─────────────────
r = loops.iloc[rng.integers(0, len(loops), 60_000)]
p1 = rng.integers(r[1].values, r[2].values) + 1
p2 = rng.integers(r[4].values, r[5].values) + 1
with gzip.open(out / "LNCaP.pairs.gz", "wt") as f:
    f.write("## pairs format v1.0\n#columns: readID chr1 pos1 chr2 pos2 strand1 strand2\n")
    f.write("".join(f"r{n}\t{a}\t{x}\t{b}\t{y}\t+\t-\n"
                    for n, (a, x, b, y) in enumerate(zip(r[0].values, p1, r[3].values, p2))))

# ── a cohort of 30 patients: variant calls, the sample sheet, copy number segments ─────────
samples = [f"P{i:02d}" for i in range(30)]
sites = set()
for _ in range(6000):
    c = chroms[rng.integers(len(chroms))]
    sites.add((c, int(rng.integers(1, sizes[c] - 10))))
with gzip.open(out / "cohort.vcf.gz", "wt") as f:
    f.write('##fileformat=VCFv4.2\n##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n')
    f.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + "\t".join(samples) + "\n")
    for c, p in sorted(sites):
        gt = ["0/0"] * 30
        for s in rng.choice(30, rng.integers(1, 4), replace=False):
            gt[s] = rng.choice(["0/1", "1/1"], p=[.8, .2])
        ref, alt = [("A", "T"), ("C", "G"), ("ACG", "A"), ("A", "ACC")][rng.choice(4, p=[.45, .45, .05, .05])]
        f.write(f"{c}\t{p}\t.\t{ref}\t{alt}\t.\tPASS\t.\tGT\t" + "\t".join(gt) + "\n")

pd.DataFrame({"sample": samples, "gleason": rng.integers(6, 10, 30),
              "psa": rng.uniform(2, 60, 30).round(1)}).to_csv(out / "clinical.tsv", sep="\t", index=False)

segments = []
for s in samples:
    for c, n in sizes.items():
        cuts = np.sort(rng.choice(np.arange(1, n // 1000), rng.integers(2, 6), replace=False)) * 1000
        edges = np.r_[0, cuts, n]
        segments += [(s, c, int(lo), int(hi), float(rng.choice([-2.0, -0.6, 0.0, 0.0, 0.0, 0.5, 1.4])))
                     for lo, hi in zip(edges[:-1], edges[1:])]
segments = pd.DataFrame(segments, columns=["sample", "chrom", "start", "end", "log2"])
segments.to_csv(out / "cohort_segments.tsv", sep="\t", index=False)

line = segments[segments["sample"] == "P00"].drop(columns="sample")          # the copy number of the line itself
line.assign(cn=np.round(2 * 2 ** line["log2"]).astype(int)).drop(columns="log2").to_csv(
    out / "LNCaP_copy_number.bedGraph", sep="\t", header=False, index=False)

print(f"{len(list(out.iterdir()))} files in {out}; genes named {renamed}")

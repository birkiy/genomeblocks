#!/usr/bin/env python3
"""Expression tables: reading quantifications, lining them up with the gene
tables, tximport-style summarising and normalising — genomeblocks against R
(tximport, edgeR, DESeq2) for exactness and time.

Data (generated here, seeded): GENCODE-shaped GTFs from make_data.gtf (20k
genes / ~70k transcripts, and 60k genes / ~210k transcripts), salmon-style
quant.sf files for 6 / 24 (/ 96) samples with version-less transcript ids,
and a featureCounts matrix of the summed gene counts.

  read           Expression.make over N quant.sf files; R tximport(txOut=TRUE)
                 (readr) — same numbers?
  align          E.align(genes=): the id rule over every transcript
  to_genes       to_genes(how) x 3 vs R tximport::summarizeToGene — max |Δ|
  normalise      tmm / size_factors / log_cpm / filter_by_expr vs edgeR
                 calcNormFactors / DESeq2 estimateSizeFactorsForMatrix / cpm /
                 filterByExpr — max |Δ|, disagreements
  featurecounts  one gene x sample file: genomeblocks vs R read.delim /
                 data.table::fread
  real           real RNA-seq: every TMM option (default, each ref=, two trim
                 settings, lib_size= on the filterByExpr-kept genes), CPM and
                 log-CPM (prior 0.5 / 2 / 5, raw and TMM), filter_by_expr (no
                 group, group, normalised library sizes, non-default cut-offs),
                 DESeq2 size factors (estimateSizeFactorsForMatrix and
                 estimateSizeFactors on a DESeqDataSet) on gene count matrices;
                 Expression.make / align / to_genes against tximport (txOut)
                 and summarizeToGene for each countsFromAbundance rule on
                 transcript quantifications — sizes, shared rows, max |Δ|,
                 max relative Δ, Spearman, the cell of the largest Δ, timings.

R: GB_RSCRIPT="/path/Rscript:/other/Rscript" (default: Rscript on PATH); each
R step runs on the first Rscript that has its packages, and is skipped (and
listed) otherwise. GB_BENCH_EXPR="20000x6,60000x24" picks the sizes and
GB_BENCH_PARTS="normalise,featurecounts" re-runs some parts (rows of the
other parts already in results/expression.json are kept).

The real part reads a JSON sample sheet named by GB_EXPR_REAL (kept outside
the repository; results store only its names and descriptions):
  {"count_sets": [{"name", "source", "path" (gene id + sample columns, a
                   featureCounts table included), "group" (one label per
                   sample column, or null)}],
   "tx_sets":    [{"name", "source", "type" (salmon / rsem / kallisto),
                   "files" ({sample: path}), "gtf"}]}
Both sides read the same files; the transcript-to-gene table R gets is the
one of the Genes parsed from "gtf".
"""
from __future__ import annotations

import json
import math
import os
import shutil
import subprocess
import sys
import time
from pathlib import Path

import numpy as np

from common import DATA, RESULTS, Recorder, timeit

from genomeblocks import Expression, Genes

EXPR = DATA / "expression"
EXPR.mkdir(parents=True, exist_ok=True)
SIZES = [tuple(int(v) for v in s.split("x"))
         for s in os.environ.get("GB_BENCH_EXPR", "20000x6,60000x24,60000x96").split(",")]
PARTS = set(os.environ.get("GB_BENCH_PARTS", "read,align,to_genes,normalise,featurecounts,real").split(","))
RSCRIPTS = [p for p in os.environ.get("GB_RSCRIPT", "Rscript").split(":") if p]
REAL = os.environ.get("GB_EXPR_REAL")                    # JSON sample sheet of the real data (outside the repo)
REAL_REPS = 3
PRIORS = (0.5, 2, 5)
TOL = 1e-9                                              # |gb - R| <= TOL * max(|R|, 1) counts as agreement

# ── R side ──────────────────────────────────────────────────────────────────

R_COMMON = r'''
args <- commandArgs(TRUE)
tm <- function(f, n = 3) { ts <- numeric(n); for (i in seq_len(n)) ts[i] <- system.time(f())[["elapsed"]]; ts }
out <- list(versions = list(R = R.version.string))
'''

R_TXIMPORT = R_COMMON + r'''
suppressMessages({ library(tximport); library(data.table) })
dir <- args[1]; outdir <- args[2]; reps <- as.integer(args[3]); do_tx <- args[4] == "1"; do_sf <- args[5] == "1"
samples <- readLines(file.path(dir, "samples.txt"))
files <- file.path(dir, samples, "quant.sf"); names(files) <- samples
tx2gene <- read.delim(file.path(dir, "tx2gene.tsv"), header = FALSE, col.names = c("tx", "gene"))
out$versions$tximport <- as.character(packageVersion("tximport"))
out$versions$readr <- if (requireNamespace("readr", quietly = TRUE)) as.character(packageVersion("readr")) else NA
if (do_tx) {
# read (txOut): the files into transcript-level matrices
out$read <- tm(function() tximport(files, type = "salmon", txOut = TRUE, ignoreTxVersion = TRUE), reps)
txi <- tximport(files, type = "salmon", txOut = TRUE, ignoreTxVersion = TRUE)
fwrite(as.data.table(txi$counts), file.path(outdir, "tx_counts.tsv"), sep = "\t")
fwrite(as.data.table(txi$abundance), file.path(outdir, "tx_abundance.tsv"), sep = "\t")
fwrite(as.data.table(txi$length), file.path(outdir, "tx_length.tsv"), sep = "\t")
writeLines(rownames(txi$counts), file.path(outdir, "tx_ids.txt"))
# summarise: the three countsFromAbundance modes, from the transcript-level object
for (cfa in c("no", "scaledTPM", "lengthScaledTPM")) {
  out[[paste0("summarize_", cfa)]] <- tm(function() summarizeToGene(txi, tx2gene, countsFromAbundance = cfa), reps)
  g <- summarizeToGene(txi, tx2gene, countsFromAbundance = cfa)
  fwrite(as.data.table(g$counts), file.path(outdir, paste0("gene_counts_", cfa, ".tsv")), sep = "\t")
  if (cfa == "no") {
    fwrite(as.data.table(g$length), file.path(outdir, "gene_length.tsv"), sep = "\t")
    fwrite(as.data.table(g$abundance), file.path(outdir, "gene_abundance.tsv"), sep = "\t")
    writeLines(rownames(g$counts), file.path(outdir, "gene_ids.txt"))
  }
}
# the whole thing end to end, as people call it
out$tximport_end_to_end <- tm(function() tximport(files, type = "salmon", tx2gene = tx2gene,
                                                  countsFromAbundance = "lengthScaledTPM", ignoreTxVersion = TRUE), reps)
}
if (do_sf && requireNamespace("DESeq2", quietly = TRUE)) {
  suppressMessages(library(DESeq2))
  out$versions$DESeq2 <- as.character(packageVersion("DESeq2"))
  x <- as.matrix(fread(file.path(dir, "gene_counts.tsv"), header = TRUE), rownames = 1)
  out$size_factors <- tm(function() estimateSizeFactorsForMatrix(x), reps)
  writeLines(format(estimateSizeFactorsForMatrix(x), digits = 15), file.path(outdir, "size_factors.txt"))
}
writeLines(jsonlite::toJSON(out, auto_unbox = TRUE, digits = NA), file.path(outdir, "tximport.json"))
'''

R_EDGER = R_COMMON + r'''
suppressMessages({ library(edgeR); library(data.table) })
dir <- args[1]; outdir <- args[2]; reps <- as.integer(args[3])
out$versions$edgeR <- as.character(packageVersion("edgeR"))
out$versions$data.table <- as.character(packageVersion("data.table"))
x <- as.matrix(fread(file.path(dir, "gene_counts.tsv"), header = TRUE), rownames = 1)
group <- factor(readLines(file.path(dir, "group.txt")))
y <- DGEList(x, group = group)
out$tmm <- tm(function() calcNormFactors(y), reps)
yn <- calcNormFactors(y)
writeLines(format(yn$samples$norm.factors, digits = 15), file.path(outdir, "tmm.txt"))
out$logcpm <- tm(function() cpm(yn, log = TRUE, prior.count = 2), reps)
fwrite(as.data.table(cpm(yn, log = TRUE, prior.count = 2)), file.path(outdir, "logcpm.tsv"), sep = "\t")
out$filter <- tm(function() filterByExpr(y, group = group), reps)
writeLines(as.character(as.integer(filterByExpr(y, group = group))), file.path(outdir, "filter.txt"))
# reading a featureCounts file
fc <- file.path(dir, "featureCounts.txt")
out$fc_read_delim <- tm(function() read.delim(fc, comment.char = "#", check.names = FALSE), reps)
out$fc_fread <- tm(function() fread(fc, skip = 1), reps)
writeLines(jsonlite::toJSON(out, auto_unbox = TRUE, digits = NA), file.path(outdir, "edger.json"))
'''

# real data: every value goes through little-endian float64 files (exact), ids through text files
R_REAL = r'''
suppressMessages({ library(edgeR); library(DESeq2); library(tximport); library(jsonlite) })
args <- commandArgs(TRUE)
job <- fromJSON(args[1], simplifyVector = FALSE)
reps <- as.integer(job$reps)
tm <- function(f) { ts <- numeric(reps); for (i in seq_len(reps)) ts[i] <- system.time(f())[["elapsed"]]; ts }
wb <- function(v, o, name) { con <- file(file.path(o, paste0(name, ".bin")), "wb"); writeBin(as.double(v), con, size = 8L, endian = "little"); close(con) }
# edgeR >= 4 says "calcNormFactors has been renamed to normLibSizes" on every call; same function
calcNormFactors <- function(...) suppressMessages(edgeR::calcNormFactors(...))
out <- list(versions = list(R = R.version.string), counts = list(), tx = list())
for (p in c("edgeR", "limma", "DESeq2", "tximport", "readr", "jsonlite")) out$versions[[p]] <- as.character(packageVersion(p))

read_counts <- function(path) {
  head <- readLines(path, n = 20L)
  skip <- 0L
  while (skip < length(head) && startsWith(head[skip + 1L], "#")) skip <- skip + 1L
  t <- read.delim(path, skip = skip, check.names = FALSE, stringsAsFactors = FALSE, quote = "")
  num <- vapply(t, is.numeric, TRUE)
  num[1] <- FALSE
  if (ncol(t) >= 6 && all(names(t)[2:6] == c("Chr", "Start", "End", "Strand", "Length"))) num[1:6] <- FALSE
  x <- as.matrix(t[, num, drop = FALSE])
  storage.mode(x) <- "double"
  rownames(x) <- as.character(t[[1]])
  x
}

for (cs in job$count_sets) {
  o <- cs$out
  x <- read_counts(cs$path)
  writeLines(rownames(x), file.path(o, "ids.txt"))
  writeLines(colnames(x), file.path(o, "samples.txt"))
  wb(x, o, "counts")
  T <- list()
  T$tmm <- tm(function() calcNormFactors(x))
  wb(calcNormFactors(x), o, "tmm")
  for (k in seq_len(ncol(x))) wb(calcNormFactors(x, refColumn = k), o, paste0("tmm_ref", k - 1L))
  wb(calcNormFactors(x, logratioTrim = 0.2, sumTrim = 0.1), o, "tmm_trim_0.2_0.1")
  wb(calcNormFactors(x, logratioTrim = 0.4, sumTrim = 0), o, "tmm_trim_0.4_0")
  T$size_factors <- tm(function() estimateSizeFactorsForMatrix(x))
  wb(estimateSizeFactorsForMatrix(x), o, "size_factors")
  T$cpm <- tm(function() cpm(x))
  wb(cpm(x), o, "cpm")
  for (p in job$priors) wb(cpm(x, log = TRUE, prior.count = p), o, paste0("log_cpm_p", p))
  group <- if (is.null(cs$group)) NULL else factor(unlist(cs$group))
  y <- calcNormFactors(DGEList(x, group = group))
  wb(cpm(y), o, "cpm_tmm")
  T$log_cpm_tmm <- tm(function() cpm(y, log = TRUE))
  for (p in job$priors) wb(cpm(y, log = TRUE, prior.count = p), o, paste0("log_cpm_tmm_p", p))
  T$filter_nogroup <- tm(function() suppressMessages(filterByExpr(x)))
  keep <- suppressMessages(filterByExpr(x))
  wb(keep, o, "filter_nogroup")
  wb(filterByExpr(y), o, "filter_dgelist")
  if (!is.null(group)) {
    T$filter_group <- tm(function() filterByExpr(x, group = group))
    keep <- filterByExpr(x, group = group)
    wb(keep, o, "filter_group")
    wb(filterByExpr(x, group = group, min.count = 5, min.total.count = 10, large.n = 3, min.prop = 0.5), o, "filter_custom")
  }
  wb(keep, o, "kept")
  wb(calcNormFactors(x[keep, , drop = FALSE], lib.size = colSums(x)), o, "tmm_kept_libsize")
  if (all(x == round(x))) {
    dds <- suppressMessages(DESeqDataSetFromMatrix(x, DataFrame(group = if (is.null(group)) factor(rep("a", ncol(x))) else group),
                                                   if (is.null(group)) ~ 1 else ~ group))
    T$size_factors_dds <- tm(function() estimateSizeFactors(dds))
    wb(sizeFactors(estimateSizeFactors(dds)), o, "size_factors_dds")
  }
  out$counts[[cs$key]] <- T
}

for (ts in job$tx_sets) {
  o <- ts$out
  files <- unlist(ts$files)
  iab <- isTRUE(ts$ignore_after_bar)
  tx2gene <- read.delim(ts$tx2gene, header = FALSE, col.names = c("tx", "gene"), stringsAsFactors = FALSE, quote = "")
  # dropInfReps: tximport otherwise looks for kallisto's bootstrap HDF5 next to abundance.tsv (needs rhdf5)
  rd <- function() suppressMessages(tximport(files, type = ts$type, txOut = TRUE, dropInfReps = TRUE))
  T <- list()
  T$read <- tm(rd)
  txi <- rd()
  ids <- rownames(txi$counts)
  writeLines(ids, file.path(o, "tx_ids.txt"))
  wb(txi$counts, o, "tx_counts"); wb(txi$abundance, o, "tx_abundance"); wb(txi$length, o, "tx_length")
  key <- if (iab) sub("\\|.*", "", ids) else ids
  T$tx_not_in_tx2gene <- sum(!key %in% tx2gene$tx)
  for (cfa in c("no", "scaledTPM", "lengthScaledTPM")) {
    f <- function() suppressMessages(summarizeToGene(txi, tx2gene, ignoreAfterBar = iab, countsFromAbundance = cfa))
    T[[paste0("summarize_", cfa)]] <- tm(f)
    g <- f()
    writeLines(rownames(g$counts), file.path(o, paste0("gene_ids_", cfa, ".txt")))
    wb(g$counts, o, paste0("gene_counts_", cfa)); wb(g$abundance, o, paste0("gene_abundance_", cfa))
    wb(g$length, o, paste0("gene_length_", cfa))
  }
  T$end_to_end <- tm(function() suppressMessages(tximport(files, type = ts$type, tx2gene = tx2gene, ignoreAfterBar = iab,
                                                          countsFromAbundance = "lengthScaledTPM", dropInfReps = TRUE)))
  out$tx[[ts$key]] <- T
}
writeLines(toJSON(out, auto_unbox = TRUE, digits = NA), job$result)
'''


def _rscript_with(packages):
    """The first Rscript on GB_RSCRIPT (or PATH) that has every package; None otherwise."""
    for r in RSCRIPTS:
        exe = shutil.which(r) or (r if os.path.exists(r) else None)
        if not exe:
            continue
        code = "cat(all(sapply(c(%s), requireNamespace, quietly=TRUE)))" % ", ".join(f'"{p}"' for p in packages)
        try:
            ok = subprocess.run([exe, "-e", code], capture_output=True, text=True, timeout=120).stdout.strip()
        except (subprocess.SubprocessError, OSError):
            continue
        if ok.endswith("TRUE"):
            return exe
    return None


def run_r(script_text, name, args, rscript):
    path = EXPR / f"{name}.R"
    path.write_text(script_text)
    t0 = time.perf_counter()
    r = subprocess.run([rscript] + [str(path)] + [str(a) for a in args], capture_output=True, text=True)
    if r.returncode != 0:
        raise RuntimeError(f"{name}.R failed:\n{r.stderr[-3000:]}")
    return time.perf_counter() - t0


def _read_tsv_matrix(path):
    import polars as pl
    return pl.read_csv(path, separator="\t").to_numpy().astype(float)


# ── data ────────────────────────────────────────────────────────────────────

def gtf(n_genes: int) -> Path:
    out = EXPR / f"genes_{n_genes}.gtf"
    if out.exists():
        return out
    sys.path.insert(0, str(Path(__file__).resolve().parent))
    import make_data
    if not (DATA / "hg38.chrom.sizes").exists():
        make_data.chromsizes()
    keep = make_data.DATA
    make_data.DATA = EXPR
    try:
        make_data.gtf(n_genes)
    finally:
        make_data.DATA = keep
    (EXPR / "genes.gtf").rename(out)
    return out


def quants(n_genes: int, n_samples: int, G: Genes) -> Path:
    """salmon-style quant.sf per sample (ids without versions), tx2gene.tsv,
    samples.txt, group.txt, gene_counts.tsv (summed) and featureCounts.txt."""
    d = EXPR / f"salmon_{n_genes}_{n_samples}"
    if (d / "featureCounts.txt").exists():
        return d
    d.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(11)
    T, Gt = G.transcripts, G.genes
    tx_ids = np.array([t.rsplit(".", 1)[0] for t in T["transcript_id"]], dtype=object)
    gene_of = T["gene"]
    n_tx, n_g = len(tx_ids), len(G)
    length = np.clip(rng.lognormal(np.log(1800), 0.7, n_tx), 200, 30_000).round()
    gene_mu = rng.lognormal(3.0, 1.6, n_g)
    share = rng.gamma(1.0, 1.0, n_tx)
    tot = np.zeros(n_g)
    np.add.at(tot, gene_of, share)
    mu_tx = gene_mu[gene_of] * share / tot[gene_of]
    lib = rng.lognormal(0, 0.35, n_samples)
    samples = [f"{'WT' if j < n_samples // 2 else 'KO'}_{j + 1}" for j in range(n_samples)]
    counts = np.empty((n_tx, n_samples))
    for j in range(n_samples):
        m = mu_tx * lib[j]
        counts[:, j] = rng.negative_binomial(8, 8 / (8 + m))
    eff = np.maximum(length - 180, 1.0)[:, None] + rng.uniform(-5, 5, (1, n_samples)).round(2)
    rate = counts / eff
    tpm = rate / rate.sum(axis=0) * 1e6
    for j, s in enumerate(samples):
        (d / s).mkdir(exist_ok=True)
        with open(d / s / "quant.sf", "w") as f:
            f.write("Name\tLength\tEffectiveLength\tTPM\tNumReads\n")
            f.writelines(f"{tx_ids[i]}\t{int(length[i])}\t{eff[i, j]:.3f}\t{tpm[i, j]:.6f}\t{counts[i, j]:.3f}\n"
                         for i in range(n_tx))
    (d / "samples.txt").write_text("\n".join(samples) + "\n")
    (d / "group.txt").write_text("\n".join(s.split("_")[0] for s in samples) + "\n")
    with open(d / "tx2gene.tsv", "w") as f:
        f.writelines(f"{tx_ids[i]}\t{Gt['gene_id'][gene_of[i]]}\n" for i in range(n_tx))
    gc = np.zeros((n_g, n_samples))
    np.add.at(gc, gene_of, counts)
    with open(d / "gene_counts.tsv", "w") as f:
        f.write("gene\t" + "\t".join(samples) + "\n")
        f.writelines(f"{Gt['gene_id'][i]}\t" + "\t".join(str(int(v)) for v in gc[i]) + "\n" for i in range(n_g))
    with open(d / "featureCounts.txt", "w") as f:
        f.write('# Program:featureCounts v2.0.6; Command:"featureCounts" "-a" "genes.gtf"\n')
        f.write("Geneid\tChr\tStart\tEnd\tStrand\tLength\t" + "\t".join(f"bam/{s}.sorted.bam" for s in samples) + "\n")
        span = Gt["span"]
        chroms, starts, ends = G.spans.chroms[span], G.spans.starts[span], G.spans.ends[span]
        strands = G.spans.strand[span]
        f.writelines(f"{Gt['gene_id'][i]}\t{chroms[i]}\t{starts[i] + 1}\t{ends[i]}\t{strands[i]}\t"
                     f"{ends[i] - starts[i]}\t" + "\t".join(str(int(v)) for v in gc[i]) + "\n" for i in range(n_g))
    return d


def diff(a, b):
    a, b = np.asarray(a, float), np.asarray(b, float)
    ok = np.isfinite(a) & np.isfinite(b)
    if a.shape != b.shape or not ok.any():
        return {"max_abs_diff": None, "max_rel_diff": None, "agrees": False}
    d = np.abs(a[ok] - b[ok])
    rel = d / np.maximum(np.abs(b[ok]), 1e-300)
    return {"max_abs_diff": float(d.max()), "max_rel_diff": float(rel.max()), "agrees": bool(d.max() < 1e-6)}


# ── real data ────────────────────────────────────────────────────────────────

def _bin(path, shape=None):
    v = np.fromfile(path, dtype="<f8")
    return v if shape is None else v.reshape(shape, order="F")         # R writes column-major


def _lines(path):
    return Path(path).read_text().splitlines()


def _slug(name):
    return "".join(c if c.isalnum() else "_" for c in name).strip("_").lower()


def compare(a, b, ids=None) -> dict:
    """genomeblocks ``a`` against R ``b`` (same shape): largest absolute and
    relative difference over the cells finite on both sides (relative where R
    is not 0), cells finite or zero on one side only, Spearman's rho, the cell
    of the largest difference, and agreement within TOL."""
    from scipy.stats import spearmanr
    a, b = np.asarray(a, float), np.asarray(b, float)
    if a.shape != b.shape:
        return {"shape_gb": list(a.shape), "shape_r": list(b.shape), "agrees": False}
    fa, fb = np.isfinite(a), np.isfinite(b)
    ok = fa & fb
    d = np.where(ok, np.abs(np.where(ok, a, 0.0) - np.where(ok, b, 0.0)), 0.0)
    nz = ok & (b != 0)
    rel = np.where(nz, d / np.where(nz, np.abs(b), 1.0), 0.0)
    out = {"n_values": int(ok.sum()), "finite_mismatch": int((fa != fb).sum()),
           "zero_mismatch": int((ok & ((a == 0) != (b == 0))).sum()),
           "max_abs_diff": float(d.max()) if d.size else 0.0, "max_rel_diff": float(rel.max()) if d.size else 0.0}
    if ok.sum() > 2 and np.ptp(b[ok]) > 0:
        out["spearman"] = float(spearmanr(a[ok], b[ok]).statistic)
    if d.size and d.max() > 0:
        i = np.unravel_index(int(np.argmax(d)), d.shape)
        out["max_abs_at"] = {"row": str(ids[i[0]]) if ids is not None else int(i[0]),
                             **({"sample_index": int(i[1])} if d.ndim == 2 else {}),
                             "gb": float(a[i]), "r": float(b[i])}
    out["agrees"] = bool(out["finite_mismatch"] == 0 and (d <= TOL * np.maximum(np.where(ok, np.abs(b), 0.0), 1.0)).all())
    return out


def compare_sets(gb_keep, r_keep, ids) -> dict:
    gb_keep, r_keep = np.asarray(gb_keep, bool), np.asarray(r_keep, bool)
    dif = np.flatnonzero(gb_keep != r_keep)
    return {"n_kept_gb": int(gb_keep.sum()), "n_kept_r": int(r_keep.sum()), "n_shared": int((gb_keep & r_keep).sum()),
            "n_differ": int(len(dif)), "identical": bool(len(dif) == 0),
            "differ_examples": [str(ids[i]) for i in dif[:5]]}


def _median(ts):
    return float(np.median(ts)) if ts is not None else None


def real_counts(rec, cs, o, rt):
    """Normalisations of one gene count matrix against edgeR / DESeq2."""
    ids = np.array(_lines(o / "ids.txt"), dtype=object)
    n, m = len(ids), len(_lines(o / "samples.txt"))
    X = _bin(o / "counts.bin", (n, m))
    base = dict(part="real", data="gene counts", dataset=cs["name"], n_genes=n, n_samples=m)

    # both sides read the file; the normalisations then start from the same matrix
    t = timeit(lambda: Expression.make(cs["path"], verbose=False), repeat=REAL_REPS)
    E = Expression.make(cs["path"], verbose=False)
    same = E.shape == (n, m) and list(E.ids) == list(ids) and np.array_equal(E.counts, X)
    rec.add(**base, step="read counts table", genomeblocks="Expression.make(path)",
            R="read.delim (comment lines skipped; numeric columns, featureCounts annotation columns dropped)",
            seconds_gb=t["median"], seconds_r=None, n_rows_gb=len(E), n_samples_gb=E.n_samples, agrees=bool(same),
            **({} if same else {"note": "the two sides parsed different matrices; the steps below use R's matrix"}))
    if not same:
        E = Expression({"counts": X}, [f"s{j}" for j in range(m)], ids=ids, level="gene")
    group = None if cs.get("group") is None else np.asarray(cs["group"], dtype=object)
    if group is not None and len(group) != m:
        raise ValueError(f"{cs['name']}: {len(group)} group labels for {m} samples")

    def R(name, shape=None):
        return _bin(o / f"{name}.bin", shape)

    lib = E.lib_size
    # diagnostic for the TMM-based steps: the same call with correctly rounded library sizes (math.fsum), which
    # is what R's colSums gives (long double accumulation); numpy's pairwise sum can be 1 ulp away on
    # non-integer counts, and TMM's rank trimming can turn that ulp into a different kept set
    lib_x = np.array([math.fsum(c) for c in E.counts.T])
    f_x = E.tmm(lib_size=lib_x)
    exact = {"tmm": lambda: f_x,
             **{f"tmm ref={k}": (lambda k=k: E.tmm(ref=k, lib_size=lib_x)) for k in range(m)},
             "tmm trim_lfc=0.2 trim_mag=0.1": lambda: E.tmm(trim_lfc=0.2, trim_mag=0.1, lib_size=lib_x),
             "tmm trim_lfc=0.4 trim_mag=0": lambda: E.tmm(trim_lfc=0.4, trim_mag=0.0, lib_size=lib_x),
             "tmm lib_size= (filterByExpr-kept genes, whole libraries)":
                 lambda: E.take(np.flatnonzero(kept)).tmm(lib_size=lib_x),
             "cpm (tmm)": lambda: E.cpm(factors=f_x),
             **{f"log_cpm prior={p} (tmm)": (lambda p=p: E.log_cpm(prior=p, factors=f_x)) for p in PRIORS}}
    steps = [("tmm", lambda: E.tmm(), "tmm", "E.tmm()", "calcNormFactors(x)", "tmm")]
    steps += [(f"tmm ref={k}", (lambda k=k: E.tmm(ref=k)), f"tmm_ref{k}", f"E.tmm(ref={k})",
               f"calcNormFactors(x, refColumn={k + 1})", None) for k in range(m)]
    steps += [("tmm trim_lfc=0.2 trim_mag=0.1", lambda: E.tmm(trim_lfc=0.2, trim_mag=0.1), "tmm_trim_0.2_0.1",
               "E.tmm(trim_lfc=0.2, trim_mag=0.1)", "calcNormFactors(x, logratioTrim=0.2, sumTrim=0.1)", None),
              ("tmm trim_lfc=0.4 trim_mag=0", lambda: E.tmm(trim_lfc=0.4, trim_mag=0.0), "tmm_trim_0.4_0",
               "E.tmm(trim_lfc=0.4, trim_mag=0)", "calcNormFactors(x, logratioTrim=0.4, sumTrim=0)", None)]
    kept = R("kept").astype(bool)
    steps.append(("tmm lib_size= (filterByExpr-kept genes, whole libraries)",
                  lambda: E.take(np.flatnonzero(kept)).tmm(lib_size=lib), "tmm_kept_libsize",
                  "E.take(kept).tmm(lib_size=E.lib_size)", "calcNormFactors(x[keep, ], lib.size=colSums(x))", None))
    steps.append(("size_factors", lambda: E.size_factors(), "size_factors", "E.size_factors()",
                  "DESeq2::estimateSizeFactorsForMatrix(x)", "size_factors"))
    if (o / "size_factors_dds.bin").exists():
        steps.append(("size_factors (DESeqDataSet)", lambda: E.size_factors(), "size_factors_dds", "E.size_factors()",
                      "sizeFactors(estimateSizeFactors(DESeqDataSetFromMatrix(x, ...)))", "size_factors_dds"))
    steps.append(("cpm", lambda: E.cpm(), "cpm", "E.cpm()", "cpm(x)", "cpm"))
    steps.append(("cpm (tmm)", lambda: E.cpm(norm="tmm"), "cpm_tmm", 'E.cpm(norm="tmm")',
                  "cpm(calcNormFactors(DGEList(x)))", None))
    for p in PRIORS:
        steps.append((f"log_cpm prior={p}", (lambda p=p: E.log_cpm(prior=p)), f"log_cpm_p{p}",
                      f"E.log_cpm(prior={p})", f"cpm(x, log=TRUE, prior.count={p})", None))
        steps.append((f"log_cpm prior={p} (tmm)", (lambda p=p: E.log_cpm(prior=p, norm="tmm")), f"log_cpm_tmm_p{p}",
                      f'E.log_cpm(prior={p}, norm="tmm")', f"cpm(calcNormFactors(DGEList(x)), log=TRUE, prior.count={p})",
                      "log_cpm_tmm" if p == 2 else None))
    sets = [("filter_by_expr (no group)", lambda: E.filter_by_expr(), "filter_nogroup", "E.filter_by_expr()",
             "filterByExpr(x)", "filter_nogroup"),
            ("filter_by_expr (normalised library sizes)",
             lambda: E.filter_by_expr(group, lib_size=lib * E.tmm()), "filter_dgelist",
             "E.filter_by_expr(group, lib_size=E.lib_size * E.tmm())", "filterByExpr(calcNormFactors(DGEList(x, group=group)))",
             None)]
    if group is not None:
        sets += [("filter_by_expr (group)", lambda: E.filter_by_expr(group), "filter_group", "E.filter_by_expr(group)",
                  "filterByExpr(x, group=group)", "filter_group"),
                 ("filter_by_expr (group, min_count=5, min_total_count=10, large_n=3, min_prop=0.5)",
                  lambda: E.filter_by_expr(group, min_count=5, min_total_count=10, large_n=3, min_prop=0.5),
                  "filter_custom", "E.filter_by_expr(group, min_count=5, min_total_count=10, large_n=3, min_prop=0.5)",
                  "filterByExpr(x, group=group, min.count=5, min.total.count=10, large.n=3, min.prop=0.5)", None)]
    for k, (step, fn, rname, gcall, rcall, timed) in enumerate(steps + sets):
        a = fn()
        tg = timeit(fn, repeat=REAL_REPS)["median"] if timed else None
        tr = _median(rt.get(timed)) if timed else None
        if k >= len(steps):                                         # a kept-gene mask
            cmp = compare_sets(a, R(rname).astype(bool), ids)
        else:
            r = R(rname, (n, m) if a.ndim == 2 else None)
            cmp = compare(a, r, ids if a.ndim == 2 else [f"sample {j}" for j in range(m)])
            if step in exact:
                cx = compare(exact[step](), r)
                cmp["exactly_rounded_lib_sizes"] = {key: cx[key] for key in ("max_abs_diff", "max_rel_diff", "agrees")}
        rec.add(**base, step=step, genomeblocks=gcall, R=rcall, seconds_gb=tg, seconds_r=tr, **cmp)
    return {"n_genes": n, "n_samples": m, "parsed_alike": bool(same), "groups": None if group is None else
            {str(g): int((group == g).sum()) for g in dict.fromkeys(group)}}


def real_tx_prepare(ts, o, genes_cache):
    """genomeblocks side of one transcript set, and the tx2gene table R gets (from the same Genes)."""
    gtf_path = ts["gtf"]
    if gtf_path not in genes_cache:
        t0 = time.perf_counter()
        genes_cache[gtf_path] = (Genes.make(gtf_path), time.perf_counter() - t0)
    G, _ = genes_cache[gtf_path]
    tx = np.asarray(G.transcripts["transcript_id"], dtype=object)
    gid = np.asarray(G.genes["gene_id"], dtype=object)
    with open(o / "tx2gene.tsv", "w") as f:
        f.writelines(f"{t}\t{g}\n" for t, g in zip(tx, gid[G.transcripts["gene"]]))
    E_tx = Expression.make(ts["files"], verbose=False)
    iab = any("|" in str(i) for i in E_tx.ids[:1000])
    return G, E_tx, iab


def real_tx(rec, ts, o, rt, G, gtf_seconds, E_tx):
    """Expression.make / align / to_genes against tximport + summarizeToGene."""
    files = ts["files"]
    m = len(files)
    tx_g = np.asarray(G.transcripts["transcript_id"], dtype=object)
    gid = np.asarray(G.genes["gene_id"], dtype=object)
    dup_g = int(len(gid) - len(set(gid)))
    dup_t = int(len(tx_g) - len(set(tx_g)))
    base = dict(part="real", data="transcript quantifications", dataset=ts["name"], type=ts["type"], n_samples=m,
                n_transcripts_gtf=len(tx_g), n_genes_gtf=len(gid), duplicate_gene_ids_gtf=dup_g,
                duplicate_transcript_ids_gtf=dup_t)

    # read: transcript-level matrices
    t = timeit(lambda: Expression.make(files, verbose=False), repeat=REAL_REPS)
    rid = np.array(_lines(o / "tx_ids.txt"), dtype=object)
    pos = {k: i for i, k in enumerate(E_tx.ids)}
    shared = np.array([k in pos for k in rid])
    gi = np.array([pos[k] for k in rid[shared]], dtype=np.int64)
    rows = {}
    for layer, rname in (("counts", "tx_counts"), ("tpm", "tx_abundance"), ("length", "tx_length")):
        rows[layer] = compare(E_tx.layer(layer)[gi], _bin(o / f"{rname}.bin", (len(rid), m))[shared], rid[shared])
    # tximport sets RSEM effective lengths below 1 to 1 (txi$length[txi$length < 1] <- 1); genomeblocks keeps the
    # file's value. The same comparison with that rule applied on the genomeblocks side isolates it.
    clamp = ts["type"] == "rsem"
    if clamp:
        cx = compare(np.maximum(E_tx.length[gi], 1.0), _bin(o / "tx_length.bin", (len(rid), m))[shared], rid[shared])
        rows["length"]["rsem_lengths_below_1_set_to_1"] = {k: cx[k] for k in ("max_abs_diff", "max_rel_diff", "agrees")}
    rec.add(**base, step="read (transcript level)", genomeblocks="Expression.make(files)",
            R=f'tximport(files, type="{ts["type"]}", txOut=TRUE)', seconds_gb=t["median"],
            seconds_r=_median(rt["read"]), n_rows_gb=len(E_tx), n_rows_r=len(rid), n_shared=int(shared.sum()),
            agrees=all(r["agrees"] for r in rows.values()), **{f"{k}_cmp": v for k, v in rows.items()})

    # align
    t = timeit(lambda: E_tx.align(genes=G, level="transcript", verbose=False), repeat=REAL_REPS)
    A = E_tx.align(genes=G, level="transcript", verbose=False)
    Ac = Expression({**A.layers, "length": np.maximum(A.length, 1.0)}, A.samples, ids=A.ids, names=A.names,
                    rows=A.rows, level="transcript") if clamp else None
    rec.add(**base, step="align to genes.transcripts", genomeblocks="E.align(genes=G, level='transcript')",
            R="tx2gene lookup inside summarizeToGene", seconds_gb=t["median"], seconds_r=None,
            rule=A.meta.get("key_rule"), n_input=len(E_tx), unmatched_gb=int(len(A.unmatched)),
            unmatched_r=int(rt["tx_not_in_tx2gene"]),
            agrees=int(len(A.unmatched)) == int(rt["tx_not_in_tx2gene"]))

    # transcripts to genes, each countsFromAbundance rule, through to_genes and through make(genes=)
    first = {}
    for i, g in enumerate(gid):
        first.setdefault(g, i)
    for how, cfa in (("counts", "no"), ("scaled_tpm", "scaledTPM"), ("length_scaled_tpm", "lengthScaledTPM")):
        g = A.to_genes(how=how, verbose=False)
        t = timeit(lambda: A.to_genes(how=how, verbose=False), repeat=REAL_REPS)
        mk = Expression.make(files, genes=G, how=how, verbose=False)
        make_same = all(np.array_equal(mk.layer(k), g.layer(k), equal_nan=True) for k in ("counts", "tpm", "length"))
        rg = np.array(_lines(o / f"gene_ids_{cfa}.txt"), dtype=object)
        in_gb = np.array([k in first for k in rg])
        gr = np.array([first[k] for k in rg[in_gb]], dtype=np.int64)
        cmp = {}
        for layer, rname in (("counts", "gene_counts"), ("tpm", "gene_abundance"), ("length", "gene_length")):
            r = _bin(o / f"{rname}_{cfa}.bin", (len(rg), m))[in_gb]
            cmp[layer] = compare(g.layer(layer)[gr], r, rg[in_gb])
            if clamp:
                cx = compare(Ac.to_genes(how=how, verbose=False).layer(layer)[gr], r, rg[in_gb])
                cmp[layer]["rsem_lengths_below_1_set_to_1"] = {k: cx[k] for k in ("max_abs_diff", "max_rel_diff", "agrees")}
        quant = ~g.missing
        rec.add(**base, step=f"to_genes ({how})", genomeblocks=f'A.to_genes(how="{how}")',
                R=f'summarizeToGene(txi, tx2gene, countsFromAbundance="{cfa}")', seconds_gb=t["median"],
                seconds_r=_median(rt[f"summarize_{cfa}"]), n_genes_gb=int(quant.sum()), n_genes_r=len(rg),
                n_shared=int(quant[gr].sum()), r_genes_not_in_gtf=int((~in_gb).sum()),
                make_equals_to_genes=bool(make_same), agrees=all(c["agrees"] for c in cmp.values()),
                **{f"{k}_cmp": v for k, v in cmp.items()})
    t = timeit(lambda: Expression.make(files, genes=G, verbose=False), repeat=REAL_REPS)
    rec.add(**base, step="read + align + to_genes (length_scaled_tpm)", genomeblocks="Expression.make(files, genes=G)",
            R=f'tximport(files, type="{ts["type"]}", tx2gene=tx2gene, countsFromAbundance="lengthScaledTPM")',
            seconds_gb=t["median"], seconds_r=_median(rt["end_to_end"]), seconds_gb_genes_make=gtf_seconds)
    return {"n_transcripts_quantified": len(rid), "n_samples": m, "n_transcripts_gtf": len(tx_g), "n_genes_gtf": len(gid)}


def real_part(rec, rscript):
    """Every count set and transcript set of the GB_EXPR_REAL sheet: genomeblocks against R."""
    sheet = json.loads(Path(REAL).read_text())
    work = EXPR / "real"
    work.mkdir(parents=True, exist_ok=True)
    job = {"reps": REAL_REPS, "priors": list(PRIORS), "result": str(work / "r_result.json"),
           "count_sets": [], "tx_sets": []}
    for cs in sheet.get("count_sets", []):
        o = work / ("counts_" + _slug(cs["name"]))
        o.mkdir(exist_ok=True)
        job["count_sets"].append({"key": cs["name"], "path": cs["path"], "group": cs.get("group"), "out": str(o)})
    genes_cache, prepared = {}, {}
    for ts in sheet.get("tx_sets", []):
        o = work / ("tx_" + _slug(ts["name"]))
        o.mkdir(exist_ok=True)
        print(f"  [gb] {ts['name']}: genes + transcript table ...", flush=True)
        prepared[ts["name"]] = real_tx_prepare(ts, o, genes_cache)
        job["tx_sets"].append({"key": ts["name"], "type": ts["type"], "files": ts["files"], "out": str(o),
                               "tx2gene": str(o / "tx2gene.tsv"), "ignore_after_bar": prepared[ts["name"]][2]})
    (work / "job.json").write_text(json.dumps(job, indent=1))
    print("  [R] edgeR / DESeq2 / tximport on the real data ...", flush=True)
    run_r(R_REAL, "expr_real", [work / "job.json"], rscript)
    rj = json.loads((work / "r_result.json").read_text())
    datasets = []
    for cs in sheet.get("count_sets", []):
        info = real_counts(rec, cs, work / ("counts_" + _slug(cs["name"])), rj["counts"][cs["name"]])
        datasets.append({"name": cs["name"], "data": "gene counts", "source": cs.get("source"), **info})
    for ts in sheet.get("tx_sets", []):
        G, E_tx, _ = prepared[ts["name"]]
        info = real_tx(rec, ts, work / ("tx_" + _slug(ts["name"])), rj["tx"][ts["name"]], G,
                       genes_cache[ts["gtf"]][1], E_tx)
        datasets.append({"name": ts["name"], "data": "transcript quantifications", "type": ts["type"],
                         "source": ts.get("source"), **info})
    return rj["versions"], datasets


# ── the bench ────────────────────────────────────────────────────────────────

if __name__ == "__main__":
    rec = Recorder("expression")
    r_versions = {}
    r_tx = _rscript_with(["tximport", "data.table", "jsonlite"])
    r_edger = _rscript_with(["edgeR", "data.table", "jsonlite"])
    print(f"[R] tximport/DESeq2: {r_tx or 'not found'} · edgeR: {r_edger or 'not found'}")
    synthetic = bool(PARTS - {"real"})
    for n_genes, n_samples in (SIZES if synthetic else []):
        reps = 3 if n_samples <= 24 else 1
        G = Genes.make(str(gtf(n_genes)))
        d = quants(n_genes, n_samples, G)
        samples = [ln.strip() for ln in open(d / "samples.txt")]
        glob = [str(d / s / "quant.sf") for s in samples]          # a list keeps this order (a glob sorts)
        n_tx = len(G.transcripts["transcript_id"])
        size = dict(n_genes=len(G), n_transcripts=n_tx, n_samples=n_samples)
        print(f"=== {len(G):,} genes · {n_tx:,} transcripts · {n_samples} samples ===")

        # read
        if "read" in PARTS:
            t = timeit(lambda: Expression.make(glob, verbose=False), repeat=reps, warmup=1)
            rec.add(part="read", step="read quant.sf files", engine="genomeblocks", seconds=t["median"],
                    runs=t["runs"], n=n_tx * n_samples, **size)
        E_tx = Expression.make(glob, verbose=False)

        # align + summarise in genomeblocks
        A = E_tx.align(genes=G, level="transcript", verbose=False)
        if "align" in PARTS:
            t = timeit(lambda: E_tx.align(genes=G, level="transcript", verbose=False), repeat=reps)
            rec.add(part="align", step="align to genes.transcripts", engine="genomeblocks", seconds=t["median"],
                    runs=t["runs"], n=n_tx, rule=A.meta["key_rule"], **size)
        gb_genes = {}
        for how in ("counts", "scaled_tpm", "length_scaled_tpm"):
            gb_genes[how] = A.to_genes(how=how, verbose=False)
            if "to_genes" in PARTS:
                t = timeit(lambda: A.to_genes(how=how, verbose=False), repeat=reps)
                rec.add(part="to_genes", step=f"to_genes ({how})", engine="genomeblocks", seconds=t["median"],
                        runs=t["runs"], n=n_tx, **size)
        if "to_genes" in PARTS:
            t = timeit(lambda: Expression.make(glob, genes=G, verbose=False), repeat=reps)
            rec.add(part="to_genes", step="read + align + to_genes (length_scaled_tpm)", engine="genomeblocks",
                    seconds=t["median"], runs=t["runs"], n=n_tx * n_samples, **size)
        Eg = gb_genes["counts"]

        # normalisation in genomeblocks (on the summed gene counts, as R gets them; log-CPM from TMM factors
        # computed once, as R's cpm() takes them from the DGEList)
        group = np.array([s.split("_")[0] for s in Eg.sample_names])
        norm = {}
        f_tmm = Eg.tmm()
        for step, fn in (("tmm", lambda: Eg.tmm()), ("size_factors", lambda: Eg.size_factors()),
                         ("log_cpm (tmm)", lambda: Eg.log_cpm(factors=f_tmm)),
                         ("filter_by_expr", lambda: Eg.filter_by_expr(group))):
            norm[step] = fn()
            if "normalise" in PARTS:
                t = timeit(fn, repeat=reps)
                rec.add(part="normalise", step=step, engine="genomeblocks", seconds=t["median"], runs=t["runs"],
                        n=len(Eg) * n_samples, **size)

        # featureCounts file
        fc = str(d / "featureCounts.txt")
        if "featurecounts" in PARTS:
            t = timeit(lambda: Expression.make(fc, verbose=False), repeat=reps)
            F = Expression.make(fc, verbose=False)
            rec.add(part="featurecounts", step="read featureCounts matrix", engine="genomeblocks",
                    seconds=t["median"], runs=t["runs"], n=len(F) * n_samples, **size)
            assert np.array_equal(F.take_samples(Eg.sample_names).counts, Eg.counts), \
                "featureCounts matrix differs from the summed counts"

        # R: tximport (+ DESeq2 size factors)
        rout = d / "r_out"
        rout.mkdir(exist_ok=True)
        do_tx = bool(PARTS & {"read", "to_genes"})
        if r_tx and (do_tx or "normalise" in PARTS):
            print(f"  [R] tximport on {n_samples} files ...", flush=True)
            run_r(R_TXIMPORT, "expr_tximport", [d, rout, reps, int(do_tx), int("normalise" in PARTS)], r_tx)
            j = json.loads((rout / "tximport.json").read_text())
            r_versions.update(j["versions"])
        if r_tx and do_tx:
            tx_ids = [ln.strip() for ln in open(rout / "tx_ids.txt")]
            order = np.array([E_tx.row(i) for i in tx_ids])          # R's rows onto ours (same order, checked)
            ex = diff(E_tx.counts[order], _read_tsv_matrix(rout / "tx_counts.tsv"))
            ex_a = diff(E_tx.tpm[order], _read_tsv_matrix(rout / "tx_abundance.tsv"))
            ex_l = diff(E_tx.length[order], _read_tsv_matrix(rout / "tx_length.tsv"))
            if "read" in PARTS:                 # only parts in PARTS may add rows: save() replaces those parts
                rec.add(part="read", step="read quant.sf files", engine="R tximport (txOut)",
                        seconds=float(np.median(j["read"])), runs=j["read"], n=n_tx * n_samples, **size, **ex,
                        max_abs_diff_abundance=ex_a["max_abs_diff"], max_abs_diff_length=ex_l["max_abs_diff"])
            gids = [ln.strip() for ln in open(rout / "gene_ids.txt")]
            gorder = G.rows(gids)
            for how, cfa in (("counts", "no"), ("scaled_tpm", "scaledTPM"), ("length_scaled_tpm", "lengthScaledTPM")):
                rc = _read_tsv_matrix(rout / f"gene_counts_{cfa}.tsv")
                ex = diff(gb_genes[how].counts[gorder], rc)
                extra = {}
                if how == "counts":
                    extra["max_abs_diff_length"] = diff(gb_genes[how].length[gorder], _read_tsv_matrix(rout / "gene_length.tsv"))["max_abs_diff"]
                    extra["max_abs_diff_abundance"] = diff(gb_genes[how].tpm[gorder], _read_tsv_matrix(rout / "gene_abundance.tsv"))["max_abs_diff"]
                k = f"summarize_{cfa}"
                if "to_genes" in PARTS:
                    rec.add(part="to_genes", step=f"to_genes ({how})", engine="R tximport::summarizeToGene",
                            seconds=float(np.median(j[k])), runs=j[k], n=n_tx, **size, **ex, **extra)
            if "to_genes" in PARTS:
                rec.add(part="to_genes", step="read + align + to_genes (length_scaled_tpm)", engine="R tximport",
                        seconds=float(np.median(j["tximport_end_to_end"])), runs=j["tximport_end_to_end"],
                        n=n_tx * n_samples, **size)
        if r_tx and "normalise" in PARTS:
            j = json.loads((rout / "tximport.json").read_text())
            if "size_factors" in j:
                sf = np.array([float(v) for v in open(rout / "size_factors.txt").read().split()])
                rec.add(part="normalise", step="size_factors", engine="R DESeq2", seconds=float(np.median(j["size_factors"])),
                        runs=j["size_factors"], n=len(Eg) * n_samples, **size, **diff(norm["size_factors"], sf))
        if not r_tx:
            rec.add(part="read", step="skipped", engine="R tximport", reason="no Rscript with tximport", **size)

        # R: edgeR + file reading
        if r_edger and PARTS & {"normalise", "featurecounts"}:
            print(f"  [R] edgeR on {len(Eg):,} x {n_samples} ...", flush=True)
            run_r(R_EDGER, "expr_edger", [d, rout, reps], r_edger)
            j = json.loads((rout / "edger.json").read_text())
            r_versions.update(j["versions"])
            if "normalise" in PARTS:
                tmm = np.array([float(v) for v in open(rout / "tmm.txt").read().split()])
                rec.add(part="normalise", step="tmm", engine="R edgeR calcNormFactors", seconds=float(np.median(j["tmm"])),
                        runs=j["tmm"], n=len(Eg) * n_samples, **size, **diff(norm["tmm"], tmm))
                lc = _read_tsv_matrix(rout / "logcpm.tsv")
                rec.add(part="normalise", step="log_cpm (tmm)", engine="R edgeR cpm(log=TRUE)",
                        seconds=float(np.median(j["logcpm"])), runs=j["logcpm"], n=len(Eg) * n_samples, **size,
                        **diff(norm["log_cpm (tmm)"], lc))
                flt = np.array([int(v) for v in open(rout / "filter.txt").read().split()], bool)
                rec.add(part="normalise", step="filter_by_expr", engine="R edgeR filterByExpr",
                        seconds=float(np.median(j["filter"])), runs=j["filter"], n=len(Eg) * n_samples, **size,
                        agrees=bool((flt == norm["filter_by_expr"]).all()),
                        disagreements=int((flt != norm["filter_by_expr"]).sum()))
            if "featurecounts" in PARTS:
                for step, key in (("R read.delim", "fc_read_delim"), ("R data.table::fread", "fc_fread")):
                    rec.add(part="featurecounts", step="read featureCounts matrix", engine=step,
                            seconds=float(np.median(j[key])), runs=j[key], n=len(Eg) * n_samples, **size)
        elif not r_edger:
            rec.add(part="normalise", step="skipped", engine="R edgeR", reason="no Rscript with edgeR", **size)

    meta = {}
    if "real" in PARTS:
        r_real = _rscript_with(["edgeR", "DESeq2", "tximport", "jsonlite"])
        if not REAL:
            print("[real] skipped: GB_EXPR_REAL names no sample sheet")
        elif not r_real:
            print("[real] skipped: no Rscript with edgeR, DESeq2, tximport and jsonlite")
        else:
            versions, datasets = real_part(rec, r_real)
            r_versions.update(versions)
            meta["real"] = {"datasets": datasets, "tolerance": f"|gb - R| <= {TOL:g} * max(|R|, 1)", "reps": REAL_REPS,
                            "rscript": Path(r_real).name}
    if synthetic:
        meta.update(sizes=[{"n_genes": a, "n_samples": b} for a, b in SIZES],
                    rscript={"tximport": Path(r_tx).name if r_tx else None,
                             "edgeR": Path(r_edger).name if r_edger else None})
    prev = RESULTS / "expression.json"
    if prev.exists():                                   # a partial re-run keeps the versions the other parts recorded
        r_versions = {**json.loads(prev.read_text()).get("meta", {}).get("r_versions", {}), **r_versions}
    rec.save(r_versions=r_versions, **meta)

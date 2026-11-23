#!/usr/bin/env python3
"""Super-enhancers: ROSE (github.com/stjude/ROSE) against genomeblocks' se.call_se on one real ChIP-seq sample.

Inputs, from the environment (no path is stored in the results):
  GB_ROSE_BAM       the ChIP BAM ROSE ranks by (sorted, with its .bai)
  GB_ROSE_PEAKS     the constituent peaks (BED / narrowPeak); a repeated interval is kept once on both sides
  GB_ROSE_ANNOT     the gene table both sides read: a UCSC refGene table with a header line, its file name
                    holding "refseq" once (ROSE's rule); genomeblocks reads it with Genes.make_ucsc
  GB_ROSE_HOME      a ROSE checkout (bin/, lib/); run with the python3, Rscript and samtools on PATH
  GB_ROSE_WORK      working folder: the bigWig, ROSE's output folders and logs, R scratch files
  GB_ROSE_CONTROL   optional control BAM: adds ROSE's -c run ("control"); genomeblocks subtracts no control
  GB_ROSE_COMMIT    the ROSE commit run, written to the results
  GB_ROSE_SAMPLE    the sample's public label written to the results (e.g. accessions)
  GB_ROSE_RUN       ROSE runs to (re)start, comma list of tss2500,tss0,control (default: none, reuse the
                    outputs in GB_ROSE_WORK); they run side by side, one process tree each
  GB_ROSE_EXTEND    the bigWig's read extension (default: the median read length + 200, ROSE's -e 200)
  GB_ROSE_TRACE     regions re-counted base by base for the signal trace (default 300)
  GB_BENCH_THREADS  workers for bam_to_bigwig and call_se (default 8)

The bigWig: bam_to_bigwig(bam, bin_size=1, extend=GB_ROSE_EXTEND, normalize="CPM"), default read filter
(unmapped, secondary, QC-fail and supplementary reads left out, duplicates kept as ROSE keeps them).

Runs (ROSE_main.py maps with ROSE_bamToGFF.py -e 200 -r -f 1 -m 1, fixed in ROSE):
  tss2500  ROSE -s 12500 -t 2500 --custom annot   vs call_se(stitch=12500, exclude_tss=2500, tss=G)
  tss0     ROSE -s 12500 -t 0 --custom annot      vs call_se(stitch=12500)
  control  ROSE -s 12500 -t 2500 -c control       vs the tss2500 call_se (genomeblocks has no control)

Per run: the stitched regions (coordinates; differences replayed through a numpy re-implementation of
ROSE's stitching and TSS rules, switching ROSE's rules to genomeblocks' one at a time), the signal per
shared region (ROSE's column against call_se's score; a base-by-base re-count from the BAM on a sample of
regions splits the difference into ROSE's rules), the ranks, the cutoff (each side's rule on its own scores
and on the other side's scores, and the exact minimum ROSE's optimize() searches for), the SE sets, and
the wall time of each side.
"""
from __future__ import annotations

import json
import os
import re
import subprocess
import sys
import time
from pathlib import Path

import numpy as np

from common import Recorder

from genomeblocks import Genes, Genome, Loci
from genomeblocks import se as gse
from genomeblocks.bam import EXCLUDE, bam_to_bigwig

ENV = os.environ
BAM = ENV.get("GB_ROSE_BAM")
PEAKS = ENV.get("GB_ROSE_PEAKS")
ANNOT = ENV.get("GB_ROSE_ANNOT")
HOME = Path(ENV["GB_ROSE_HOME"]) if ENV.get("GB_ROSE_HOME") else None
WORK = Path(ENV["GB_ROSE_WORK"]) if ENV.get("GB_ROSE_WORK") else None
CONTROL = ENV.get("GB_ROSE_CONTROL")
SAMPLE = ENV.get("GB_ROSE_SAMPLE", "sample")
RUN = [r for r in ENV.get("GB_ROSE_RUN", "").split(",") if r]
THREADS = int(ENV.get("GB_BENCH_THREADS", "8"))
TRACE = int(ENV.get("GB_ROSE_TRACE", "300"))
STITCH = 12_500
TSS = 2_500
CONFIGS = {"tss2500": {"tss": TSS, "control": False}, "tss0": {"tss": 0, "control": False},
           "control": {"tss": TSS, "control": True}}
INPUT_NAME = "constituents"                       # ROSE names every output after its input file


# ── ROSE ────────────────────────────────────────────────────────────────────

def rose_version() -> dict:
    out = {"source": "github.com/stjude/ROSE", "commit": ENV.get("GB_ROSE_COMMIT")}
    for prog, arg in (("samtools", "--version"), ("Rscript", "--version"), ("python3", "--version")):
        try:
            r = subprocess.run([prog, arg], capture_output=True, text=True)
            out[prog] = (r.stdout or r.stderr).splitlines()[0].strip()
        except (FileNotFoundError, IndexError):
            out[prog] = None
    return out


def rose_dir(cfg: str) -> Path:
    return WORK / f"rose_{cfg}"


def rose_names(cfg: str) -> dict:
    c = CONFIGS[cfg]
    stitched = f"{INPUT_NAME}_{STITCH / 1000}KB_STITCHED" + ("_TSS_DISTAL" if c["tss"] else "")
    d = rose_dir(cfg)
    return {"all": d / f"{INPUT_NAME}_AllStitched.table.txt", "gff": d / "gff" / f"{stitched}.gff",
            "mapped": d / "mappedGFF" / f"{stitched}_{Path(BAM).name}_MAPPED.gff", "timing": d / "timing.json",
            "log": d / "rose.log"}


def start_rose(cfg: str, peaks_bed: Path):
    c = CONFIGS[cfg]
    d = rose_dir(cfg)
    d.mkdir(parents=True, exist_ok=True)
    for p in rose_names(cfg).values():                    # a stale mapped file would end ROSE's wait at once
        if p.exists():
            p.unlink()
    cmd = ["python3", str(HOME / "bin" / "ROSE_main.py"), "-i", str(peaks_bed),
           "-r", BAM, "-o", str(d) + "/", "-s", str(STITCH), "-t", str(c["tss"]), "--custom", ANNOT]
    if c["control"]:
        cmd += ["-c", CONTROL]
    env = {**ENV, "PATH": f"{HOME / 'bin'}:{ENV['PATH']}", "PYTHONPATH": str(HOME / "lib")}
    log = open(rose_names(cfg)["log"], "w")
    t0 = time.time()
    return cfg, subprocess.Popen(cmd, cwd=d, env=env, stdout=log, stderr=subprocess.STDOUT), t0, log, cmd


def finish_rose(job):
    cfg, p, t0, log, cmd = job
    rc = p.wait()
    t1 = time.time()
    log.close()
    names = rose_names(cfg)
    mapped = names["mapped"]
    timing = {"exit": rc, "seconds": t1 - t0,
              "mapping_seconds": (mapped.stat().st_mtime - t0) if mapped.exists() else None,
              "command": " ".join(["ROSE_main.py"] + [a if not a.startswith("/") else Path(a).name for a in cmd[2:]])}
    names["timing"].write_text(json.dumps(timing, indent=1))
    print(f"[rose {cfg}] exit {rc}, {timing['seconds']:.0f} s", flush=True)


def read_rose(cfg: str) -> dict:
    """ROSE's tables: every stitched region of the GFF (chrY included), the ranked table (chrY dropped by ROSE's
    mapCollection) with the rank-by signal, ROSE's rank, its SE flag, and the cutoff."""
    names = rose_names(cfg)
    gff = [l.rstrip("\n").split("\t") for l in open(names["gff"]) if l.strip()]
    gff_keys = {(r[0], int(r[3]), int(r[4])) for r in gff}
    lines = open(names["all"]).read().splitlines()
    cut = next(float(m.group(1)) for l in lines if (m := re.search(r"Using cutoff of ([-0-9.eE+]+) for", l)))
    body = [l.split("\t") for l in lines if l and not l.startswith("#")]
    head, rows = body[0], body[1:]
    ix = {h: i for i, h in enumerate(head)}
    sig = np.array([float(r[6]) for r in rows])
    if CONFIGS[cfg]["control"]:
        sig = np.maximum(sig - np.array([float(r[7]) for r in rows]), 0.0)
    else:
        sig = np.maximum(sig, 0.0)
    keys = [(r[ix["CHROM"]], int(r[ix["START"]]), int(r[ix["STOP"]])) for r in rows]
    t = json.loads(names["timing"].read_text()) if names["timing"].exists() else {}
    # times from ROSE's own files: its copy of the input GFF is its first write (start), the stitched-region
    # mapping file ends the mapping, the ranked table ends the SE call (geneMapper runs after it)
    t0 = (rose_dir(cfg) / "gff" / f"{INPUT_NAME}.gff").stat().st_mtime
    t["mapping_seconds"] = names["mapped"].stat().st_mtime - t0
    t["se_table_seconds"] = names["all"].stat().st_mtime - t0
    return {"keys": keys, "signal": sig, "rank": np.array([int(float(r[ix["enhancerRank"]])) for r in rows]),
            "super": np.array([int(float(r[ix["isSuper"]])) == 1 for r in rows]), "cutoff": cut,
            "n_loci": np.array([int(r[ix["NUM_LOCI"]]) for r in rows]), "gff_keys": gff_keys, "timing": t}


R_CUTOFF = r'''
src <- readLines(commandArgs(TRUE)[1])
a <- grep("^calculate_cutoff <- function", src); b <- grep("^convert_stitched_to_bed <- function", src) - 1
eval(parse(text = src[a:b]))
v <- scan(commandArgs(TRUE)[2], quiet = TRUE)
v[v < 0] <- 0
co <- calculate_cutoff(v, drawPlot = FALSE)
cat(sprintf("%.17g %d\n", co$absolute, sum(v > co$absolute)))
'''


def rose_cutoff(values: np.ndarray, tag: str) -> tuple[float, int]:
    """ROSE's own calculate_cutoff (sourced from ROSE_callSuper.R) on ``values``: (cutoff, regions above)."""
    r = WORK / "rose_cutoff.R"
    r.write_text(R_CUTOFF)
    v = WORK / f"cutoff_{tag}.txt"
    np.savetxt(v, values, fmt="%.10g")
    out = subprocess.run(["Rscript", str(r), str(HOME / "bin" / "ROSE_callSuper.R"), str(v)], capture_output=True,
                         text=True, check=True).stdout.split()
    return float(out[0]), int(out[1])


def rose_cutoff_exact(values: np.ndarray) -> tuple[int, float, int]:
    """The point ROSE's optimize() looks for, found by trying every x: argmin over x of the number of sorted
    values on or below the slope-(max-min)/n line through (x, v[x]). Returns (x, cutoff, regions above)."""
    v = np.sort(np.maximum(values, 0.0))
    n = len(v)
    slope = (v.max() - v.min()) / n
    i = np.arange(1, n + 1)
    resid = v - slope * i                                  # below the line through x  <=>  resid <= resid[x]
    o = np.sort(resid)
    below = np.searchsorted(o, resid, side="right")
    x = int(np.argmin(below)) + 1                          # first minimum, 1-based as in R
    return x, float(v[x - 1]), int((v > v[x - 1]).sum())


# ── re-implementation of ROSE's region rules (numpy), to replay the differences ─

def ucsc_tss(path: str, *, first_per_id: bool, merge_shared: bool, zero_based: bool) -> dict:
    """{chrom: (tss positions, gene symbols)} of a refGene table, three of ROSE's habits switchable:
    ``first_per_id`` keeps the first row of each transcript id (ROSE's startDict is keyed by id);
    ``merge_shared`` keeps one window per (position, strand), the first in file order (ROSE's LocusCollection
    holds a locus once: genes sharing a TSS count as one, named after the first); ``zero_based=False`` takes
    txEnd on '-' as ROSE does, True the 0-based base txEnd - 1 (genomeblocks' tss)."""
    import pandas as pd
    t = pd.read_csv(path, sep="\t", header=None, skiprows=1, usecols=[1, 2, 3, 4, 5, 12], dtype={1: str, 2: str, 3: str})
    if first_per_id:
        t = t.drop_duplicates(1, keep="first")
    t = t.assign(pos=np.where(t[3] == "-", t[5] - (1 if zero_based else 0), t[4]))
    if merge_shared:
        t = t.drop_duplicates([2, "pos", 3], keep="first")
    pos = t["pos"].to_numpy()
    out = {}
    for c, idx in t.groupby(2).indices.items():
        o = np.argsort(pos[idx], kind="stable")
        out[c] = (pos[idx][o].astype(np.int64), t[12].to_numpy()[idx][o])
    return out


def replay(peaks: list, tss: dict | None, w: int, half_open: bool) -> list:
    """ROSE's regionStitching on (chrom, start, end) peaks: drop peaks a TSS +- w window contains, stitch
    (gap <= STITCH), replace a region whose TSS +- 50 windows name more than two genes by its peaks.
    ``half_open=False``: ROSE's closed windows [T - w, T + w] against the peak's numbers; True: genomeblocks'
    [t - w, t + w + 1) half-open."""
    by = {}
    for c, s, e in peaks:
        by.setdefault(c, []).append((s, e))
    out = []
    for c in sorted(by):
        P = np.array(sorted(by[c]), np.int64).reshape(-1, 2)
        T, names = tss.get(c, (np.zeros(0, np.int64), np.zeros(0, object))) if tss else (np.zeros(0, np.int64), None)
        if w and len(T):
            # contained: T - w <= s and e <= T + w (+1 half-open)  <=>  e - w (-1) <= T <= s + w
            lo = np.searchsorted(T, P[:, 1] - w - (1 if half_open else 0), side="left")
            hi = np.searchsorted(T, P[:, 0] + w, side="right")
            P = P[hi <= lo]
        if not len(P):
            continue
        reach = np.maximum.accumulate(P[:, 1])
        new = np.r_[True, P[1:, 0] - reach[:-1] > STITCH]
        first = np.flatnonzero(new)
        last = np.r_[first[1:], len(P)] - 1
        for a, b in zip(first, last):
            S, E = int(P[a, 0]), int(reach[b])
            if w and len(T):
                # window [T-50, T+50] overlaps [S, E] closed; half-open [t-50, t+51) vs [S, E)
                lo = np.searchsorted(T, S - 50, side="left")
                hi = np.searchsorted(T, E + 50 - (1 if half_open else 0), side="right")
                if len(set(names[lo:hi])) > 2:
                    out += [(c, int(s), int(e)) for s, e in P[a:b + 1]]
                    continue
            out.append((c, S, E))
    return out


# ── signal re-count from the BAM ────────────────────────────────────────────

def recount(bam, chrom: str, start: int, end: int, ext_rose: int, L: int, mmr: float, n_gb: int) -> list:
    """One region's signal under ROSE's rules, then switching them to genomeblocks' one at a time:
    S0 ROSE (bamToGFF -e ext -f 1 -r -m 1 and mapCollection: density rounded to 4 decimals x (end - start)),
    S1 no rounding, S2 no floor (bases read once count), S3 bases [start, end) instead of ROSE's
    start < x < end on 1-based x, S4 ROSE's reads without the extra base its closed [POS, POS + len + e]
    interval gives each read (len(SEQ) + e bases), S5 genomeblocks' reads (aligned span extended to L,
    default flag filter, spliced reads kept), S6 per million reads counted by bam_to_bigwig instead of
    ROSE's flagstat MMR."""
    n = end - start
    dR = np.zeros(n + 1, np.int64)
    dR1 = np.zeros(n + 1, np.int64)
    dG = np.zeros(n + 1, np.int64)

    def add(d, a, b):
        a, b = max(a, start) - start, min(b, end) - start
        if b > a:
            d[a] += 1
            d[b] -= 1
    for r in bam.fetch(chrom, max(0, start - ext_rose - 1), end + ext_rose):    # samtools view chr:(s-e)-(e+e)
        cig = r.cigarstring or ""
        if "N" not in cig:                                  # ROSE drops spliced reads
            s0 = r.reference_start
            ln = len(r.query_sequence) if r.query_sequence else 1          # len(SEQ); '*' has length 1
            if r.flag & 16:
                add(dR, s0 - ext_rose, s0 + ln + 1)       # 1-based [POS - e, POS + len]
                add(dR1, s0 - ext_rose, s0 + ln)
            else:
                add(dR, s0, s0 + ln + ext_rose + 1)       # 1-based [POS, POS + len + e]
                add(dR1, s0, s0 + ln + ext_rose)
    for r in bam.fetch(chrom, max(0, start - L), end + L):
        if r.flag & EXCLUDE:
            continue
        s, e = r.reference_start, r.reference_end
        if r.is_reverse:
            a, b = min(s, e - L), e
        else:
            a, b = s, max(e, s + L)
        add(dG, a, b)
    dR, dR1, dG = np.cumsum(dR)[:n], np.cumsum(dR1)[:n], np.cumsum(dG)[:n]
    inner = dR[:-1]                                         # 1-based start < x < end  =  0-based [start, end - 1)
    s0 = round(float(inner[inner > 1].sum()) / n / mmr, 4) * n
    s1 = float(inner[inner > 1].sum()) / mmr
    s2 = float(inner.sum()) / mmr
    s3 = float(dR.sum()) / mmr
    s4 = float(dR1.sum()) / mmr
    s5 = float(dG.sum()) / mmr
    s6 = float(dG.sum()) * 1e6 / n_gb
    return [s0, s1, s2, s3, s4, s5, s6]


# ── helpers ─────────────────────────────────────────────────────────────────

def keys_of(L: Loci) -> list:
    return list(zip(L.chroms.tolist(), L.starts.tolist(), L.ends.tolist()))


def bp(keys) -> dict:
    by = {}
    for c, s, e in keys:
        by.setdefault(c, []).append((s, e))
    return {c: np.array(sorted(v), np.int64) for c, v in by.items()}


def bp_jaccard(a, b) -> float:
    """Base-pair Jaccard of two sets of disjoint intervals."""
    A, B = bp(a), bp(b)
    inter = 0
    for c in set(A) & set(B):
        x, y = A[c], B[c]
        i = j = 0
        while i < len(x) and j < len(y):
            lo, hi = max(x[i, 0], y[j, 0]), min(x[i, 1], y[j, 1])
            inter += max(0, hi - lo)
            if x[i, 1] < y[j, 1]:
                i += 1
            else:
                j += 1
    tot = sum(int((v[:, 1] - v[:, 0]).sum()) for v in A.values()) + sum(int((v[:, 1] - v[:, 0]).sum()) for v in B.values())
    return inter / (tot - inter) if tot > inter else 1.0


def spearman(x, y) -> float:
    from scipy.stats import spearmanr
    return float(spearmanr(x, y).statistic) if len(x) > 2 else float("nan")


def read_stats(bam_path: str) -> dict:
    """flagstat's mapped count (ROSE's MMR), the reads bam_to_bigwig counts, and the median read length."""
    fs = subprocess.run(["samtools", "flagstat", bam_path], capture_output=True, text=True, check=True).stdout
    mapped = int(next(l for l in fs.splitlines() if "mapped (" in l).split()[0])
    n_gb = int(subprocess.run(["samtools", "view", "-c", "-F", str(EXCLUDE), "-@", "4", bam_path],
                              capture_output=True, text=True, check=True).stdout)
    lens = subprocess.run(f"samtools view {bam_path} | head -200000 | cut -f10 | awk '{{print length($1)}}'",
                          shell=True, capture_output=True, text=True).stdout.split()
    paired = "paired in sequencing" in fs and int(next(l for l in fs.splitlines() if "paired in sequencing" in l).split()[0]) > 0
    return {"flagstat_mapped": mapped, "reads_counted": n_gb, "read_length": int(np.median([int(x) for x in lens])),
            "paired": paired, "mmr": round(mapped / 1e6, 4)}


# ── main ────────────────────────────────────────────────────────────────────

def main():
    import pysam
    missing = [k for k in ("GB_ROSE_BAM", "GB_ROSE_PEAKS", "GB_ROSE_ANNOT", "GB_ROSE_HOME", "GB_ROSE_WORK") if not ENV.get(k)]
    if missing:
        sys.exit(f"validate_rose: set {', '.join(missing)} (see the module notes)")
    WORK.mkdir(parents=True, exist_ok=True)
    rec = Recorder("rose")
    stats = read_stats(BAM)
    ext = int(ENV.get("GB_ROSE_EXTEND", stats["read_length"] + 200))
    print(f"[reads] {stats}, bigWig extension {ext}", flush=True)

    g = Genome()
    raw_rows = sum(1 for l in (__import__("gzip").open(PEAKS, "rt") if PEAKS.endswith(".gz") else open(PEAKS))
                   if l.strip() and not l.startswith(("#", "track", "browser")))
    peaks = Loci.make(PEAKS, genome=g, on_duplicate="first")
    G = Genes.make_ucsc(ANNOT, genome=g, keep_alt_contigs=True)
    peaks_bed = WORK / f"{INPUT_NAME}.bed"             # ROSE's input: the same distinct peaks, unique names
    pk = keys_of(peaks)
    tmp = peaks_bed.with_suffix(f".{os.getpid()}.tmp")    # replaced atomically: another run may be reading it
    with open(tmp, "w") as f:
        for i, (c, s, e) in enumerate(pk):
            f.write(f"{c}\t{s}\t{e}\tpeak_{i + 1}\t0\t.\n")
    tmp.replace(peaks_bed)

    bw = WORK / f"chip_ext{ext}_cpm.bw"
    t0 = time.perf_counter()
    if not bw.exists():
        bam_to_bigwig(BAM, str(bw), extend=ext, normalize="CPM", workers=THREADS)
        bw_seconds = time.perf_counter() - t0
        (WORK / "bigwig_seconds.txt").write_text(f"{bw_seconds}\n")
    bw_seconds = float((WORK / "bigwig_seconds.txt").read_text()) if (WORK / "bigwig_seconds.txt").exists() else None

    gb = {}
    for tss in (TSS, 0):
        kw = {"exclude_tss": tss, "tss": G} if tss else {}
        t0 = time.perf_counter()
        se_, every = gse.call_se(peaks, str(bw), stitch=STITCH, return_all=True, workers=THREADS, **kw)
        gb[tss] = (se_, every, time.perf_counter() - t0)
        print(f"[genomeblocks tss={tss}] {len(every)} stitched, {len(se_)} SEs, {gb[tss][2]:.1f} s", flush=True)

    jobs = [start_rose(cfg, peaks_bed) for cfg in RUN if cfg != "control" or CONTROL]   # after the timed calls
    for job in jobs:
        finish_rose(job)

    tss_variants = {      # ROSE's TSS habits switched to genomeblocks' rules one at a time
        "rose_rules": (ucsc_tss(ANNOT, first_per_id=True, merge_shared=True, zero_based=False), False),
        "genes_at_shared_tss_all_count": (ucsc_tss(ANNOT, first_per_id=True, merge_shared=False, zero_based=False), False),
        "every_transcript_row": (ucsc_tss(ANNOT, first_per_id=False, merge_shared=False, zero_based=False), False),
        "zero_based_half_open_windows": (ucsc_tss(ANNOT, first_per_id=False, merge_shared=False, zero_based=True), True)}
    bamf = pysam.AlignmentFile(BAM, "rb")
    rng = np.random.default_rng(9)
    meta = {"sample": SAMPLE, "rose": rose_version(), "reads": stats,
            "peaks": {"rows": raw_rows, "distinct": len(peaks)},
            "annotation": {"transcript_rows": int(len(G.transcripts["tss"])), "genes": len(G),
                           "rose_tss_windows": int(sum(len(v[0]) for v in tss_variants["rose_rules"][0].values()))},
            "bigwig": {"call": f"bam_to_bigwig(bam, bw, bin_size=1, extend={ext}, normalize='CPM')",
                       "seconds": bw_seconds},
            "genomeblocks_call": "call_se(peaks, bw, stitch=12500[, exclude_tss=2500, tss=Genes.make_ucsc(annot, "
                                 "keep_alt_contigs=True)], return_all=True, workers=%d)" % THREADS,
            "rose_times": "rose_mapping_seconds: ROSE's start (its copy of the input GFF) to the stitched-region "
                          "mapping file of the ChIP BAM; rose_se_table_seconds: to the ranked table (ROSE polls "
                          "its mappers every 5 min and also maps every constituent peak first); geneMapper, "
                          "which runs after the table, is not timed"}

    for cfg, c in CONFIGS.items():
        if not rose_names(cfg)["all"].exists():
            print(f"[{cfg}] no ROSE output; skipped", flush=True)
            continue
        R = read_rose(cfg)
        se_, every, gsec = gb[c["tss"]]
        gk = keys_of(every)
        gidx = {k: i for i, k in enumerate(gk)}
        ridx = {k: i for i, k in enumerate(R["keys"])}
        g_all = set(gk)
        r_gff = R["gff_keys"]
        r_tab = set(R["keys"])
        shared = sorted(r_tab & g_all)
        # stitched regions: ROSE's GFF (before its chrY drop) against genomeblocks; replay the differences
        reg = {"rose_gff": len(r_gff), "rose_table": len(r_tab), "genomeblocks": len(g_all),
               "shared_gff": len(r_gff & g_all), "rose_only_gff": len(r_gff - g_all), "gb_only_gff": len(g_all - r_gff),
               "rose_table_chrY_dropped": sum(1 for k in r_gff if k[0] == "chrY")}
        if c["tss"]:
            steps = {k: replay(pk, T, c["tss"], half_open=h) for k, (T, h) in tss_variants.items()}
        else:
            steps = {"rose_rules": replay(pk, None, 0, False)}
        reg["replay"] = {k: {"regions": len(v), "equal_rose_gff": set(v) == r_gff,
                             "differ_from_rose": len(set(v) ^ r_gff), "differ_from_gb": len(set(v) ^ g_all)}
                         for k, v in steps.items()}
        reg["examples_rose_only"] = sorted(r_gff - g_all)[:5]
        reg["examples_gb_only"] = sorted(g_all - r_gff)[:5]

        # signal on shared regions of the ranked table
        rs = np.array([R["signal"][ridx[k]] for k in shared])
        gs = np.array([every.cols["score"][gidx[k]] for k in shared])
        pos = (rs > 0) & (gs > 0)
        ratio = rs[pos] / gs[pos]
        rel = np.abs(rs - gs) / np.maximum(np.maximum(np.abs(rs), np.abs(gs)), 1e-300)
        sig = {"shared": len(shared), "pearson": float(np.corrcoef(rs, gs)[0, 1]), "spearman": spearman(rs, gs),
               "ratio_rose_over_gb_quantiles": {q: float(np.quantile(ratio, q)) for q in (0, 0.01, 0.1, 0.5, 0.9, 0.99, 1)},
               "max_abs_diff": float(np.max(np.abs(rs - gs))), "max_rel_diff": float(rel.max()),
               "rose_zero": int((rs == 0).sum()), "gb_zero": int((gs == 0).sum())}
        trace = None
        if not c["control"]:
            # base-by-base re-count on a sample: random shared regions, the 10 strongest, the 10 most different
            pick = set(rng.choice(len(shared), min(TRACE, len(shared)), replace=False).tolist())
            pick |= set(np.argsort(-gs)[:10].tolist()) | set(np.argsort(-rel)[:10].tolist())
            pick = sorted(pick)
            S = np.array([recount(bamf, *shared[i], 200, ext, stats["mmr"], stats["reads_counted"]) for i in pick])
            step_names = ["S0_rose_rules", "S1_no_rounding", "S2_no_floor", "S3_bases_start_end",
                          "S4_reads_without_extra_base", "S5_gb_reads", "S6_per_million_counted"]
            ref_r, ref_g = rs[pick], gs[pick]

            def mrel(a, b):
                """Relative change from b to a: |a - b| / max(|a|, |b|) (median, max) and the ratio a / b."""
                d = np.abs(a - b) / np.maximum(np.maximum(np.abs(a), np.abs(b)), 1e-300)
                q = a[b > 0] / b[b > 0]
                return {"median": float(np.median(d)), "max": float(d.max()), "ratio_median": float(np.median(q)),
                        "ratio_min": float(q.min()), "ratio_max": float(q.max())}
            trace = {"regions": len(pick),
                     "S0_vs_rose": mrel(S[:, 0], ref_r), "S6_vs_genomeblocks": mrel(S[:, 6], ref_g),
                     "steps": {step_names[k]: mrel(S[:, k], S[:, k - 1]) for k in range(1, 7)},
                     "rose_vs_genomeblocks": mrel(ref_r, ref_g)}
        # ranks
        rr = np.array([R["rank"][ridx[k]] for k in shared])
        gr = np.array([every.cols["rank"][gidx[k]] for k in shared])
        ranks = {"spearman_rank": spearman(rr, gr), "max_abs_rank_diff": int(np.max(np.abs(rr - gr))),
                 "top100_shared": len({k for k, x in zip(shared, rr) if x <= 100} & {k for k, x in zip(shared, gr) if 0 < x <= 100})}
        # cutoffs
        g_scores = every.cols["score"]
        n_gse = len(se_)
        g_thr = float(se_.cols["score"].min()) if n_gse else None
        x_r, cut_r_exact, n_r_exact = rose_cutoff_exact(R["signal"])
        x_g, cut_g_exact, n_g_exact = rose_cutoff_exact(g_scores)
        cut_r_on_g, n_r_on_g = rose_cutoff(g_scores, cfg)
        knee_on_r = int(gse.knee(R["signal"])[0])
        cut = {"rose_cutoff": R["cutoff"], "rose_n_se": int(R["super"].sum()),
               "rose_exact_min": {"x": x_r, "cutoff": cut_r_exact, "n_se": n_r_exact},
               "gb_knee_n_se": n_gse, "gb_lowest_se_score": g_thr,
               "gb_knee_on_rose_signal_n_se": knee_on_r,
               "rose_rule_on_gb_scores": {"cutoff": cut_r_on_g, "n_se": n_r_on_g},
               "rose_exact_min_on_gb_scores": {"x": x_g, "cutoff": cut_g_exact, "n_se": n_g_exact}}
        # SE sets
        r_se = {k for k, s in zip(R["keys"], R["super"]) if s}
        g_se = set(keys_of(se_))
        sets = {"rose": len(r_se), "genomeblocks": len(g_se), "shared": len(r_se & g_se),
                "jaccard": len(r_se & g_se) / max(1, len(r_se | g_se)), "bp_jaccard": bp_jaccard(r_se, g_se),
                "rose_only": sorted(r_se - g_se)[:10], "gb_only": sorted(g_se - r_se)[:10]}
        # each SE of one side only: is it a region of the other side, and at which rank there
        sets["rose_only_gb_rank"] = sorted(int(every.cols["rank"][gidx[k]]) if k in gidx else -1 for k in r_se - g_se)
        sets["gb_only_rose_rank"] = sorted(int(R["rank"][ridx[k]]) if k in ridx else -1 for k in g_se - r_se)
        rec.add(part="real", run=cfg, sample=SAMPLE,
                rose_args=f"-s {STITCH} -t {c['tss']}" + (" -c <control>" if c["control"] else ""),
                gb_args=f"stitch={STITCH}" + (f", exclude_tss={c['tss']}, tss=G" if c["tss"] else ""),
                regions=reg, signal=sig, signal_trace=trace, ranks=ranks, cutoff=cut, se=sets,
                rose_seconds=R["timing"].get("seconds"), rose_mapping_seconds=R["timing"].get("mapping_seconds"),
                rose_se_table_seconds=R["timing"].get("se_table_seconds"),
                rose_command=(f"ROSE_main.py -i {INPUT_NAME}.bed -r <ChIP BAM> -o rose_{cfg}/ -s {STITCH} -t {c['tss']} "
                              f"--custom <refGene table>" + (" -c <control BAM>" if c["control"] else "")),
                seconds=gsec)
    rec.save(**meta)


if __name__ == "__main__":
    main()

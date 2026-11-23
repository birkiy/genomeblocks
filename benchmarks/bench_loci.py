#!/usr/bin/env python3
"""Loci interval algebra: genomeblocks vs the usual Python/CLI tools.

What is measured (A and B are n-peak sets, n = 1k .. 1M):

  intersect   A & B  -> loci of A overlapping any locus of B   (bedtools -u)
  merge       A.merge()                                         (bedtools merge)
  make        Loci.make(bed)  BED parsing into a Loci
  latency     one overlap query against a table with its layers kept (interactive use)
  caching     1st call (layers built + query) vs. later calls (query only)

Engines: genomeblocks, pyranges, bioframe, bedtools (CLI, includes file I/O +
process start), intervaltree (when installed), and a naive per-chromosome
double loop. A ``Loci`` holds each interval once, so the peak files are read
with ``on_duplicate="first"`` and the other tools get the same distinct rows.
"""
from __future__ import annotations

import importlib.util
import subprocess
import tempfile
from pathlib import Path

import numpy as np
import pandas as pd

from common import DATA, Recorder, timeit

from genomeblocks import Loci

SIZES = [1_000, 10_000, 100_000, 1_000_000]
HAS_INTERVALTREE = importlib.util.find_spec("intervaltree") is not None


# ── engines ──────────────────────────────────────────────────────────────────

def read(path) -> Loci:
    return Loci.make(str(path), on_duplicate="first")


def forget(L: Loci):
    """Drop what the table keeps for interval work (start order, layers, re-coded twins)."""
    L._indexes.clear()


def naive_intersect(A, B):
    by = {}
    for b in B:
        by.setdefault(b.chrom, []).append((b.start, b.end))
    out = []
    for a in A:
        for s, e in by.get(a.chrom, ()):
            if s < a.end and e > a.start:
                out.append(a); break
    return out


def intervaltree_intersect(A, B):
    from intervaltree import IntervalTree
    trees = {}
    for b in B:
        trees.setdefault(b.chrom, IntervalTree()).addi(b.start, b.end)
    return [a for a in A if a.chrom in trees and trees[a.chrom].overlaps(a.start, a.end)]


def to_df(L):
    return L.to_pandas()[["chrom", "start", "end"]].astype({"chrom": str})


# ── benches ──────────────────────────────────────────────────────────────────

def bench_intersect(rec: Recorder, tmp: Path):
    import pyranges as pr
    import bioframe as bf
    print("\n== intersect ==")
    for n in SIZES:
        A, B = read(DATA / f"peaks_A_{n}.bed"), read(DATA / f"peaks_B_{n}.bed")
        pa, pb = A.to_bed(str(tmp / f"A_{n}.bed")), B.to_bed(str(tmp / f"B_{n}.bed"))
        rep = 5 if n <= 100_000 else 3
        truth = None

        def add(engine, t, n_out):
            nonlocal truth
            if truth is None:
                truth = n_out
            rec.add(op="intersect", engine=engine, n=n, seconds=t["median"],
                    runs=t["runs"], n_out=n_out, agrees=(n_out == truth))

        # genomeblocks: the first call builds what both tables keep, later calls reuse it
        res = {}
        t = timeit(lambda: res.__setitem__("o", A & B), repeat=rep,
                   setup=lambda: (forget(A), forget(B)))
        add("genomeblocks", t, len(res["o"]))
        t = timeit(lambda: res.__setitem__("o", A & B), repeat=rep)
        add("genomeblocks (layers kept)", t, len(res["o"]))

        # pyranges / bioframe on their native frames
        ga = pr.read_bed(pa); gb_ = pr.read_bed(pb)
        t = timeit(lambda: res.__setitem__("o", ga.overlap(gb_)), repeat=rep)
        add("pyranges", t, len(res["o"]))
        da, db = to_df(A), to_df(B)

        def _bf():
            ov = bf.overlap(da, db, how="inner", return_index=True)
            return da.loc[np.unique(ov["index"].to_numpy())]
        t = timeit(lambda: res.__setitem__("o", _bf()), repeat=rep)
        add("bioframe", t, len(res["o"]))

        # bedtools (process + file I/O + text output)
        def _bt():
            out = subprocess.run(["bedtools", "intersect", "-u", "-a", pa,
                                  "-b", pb], capture_output=True, text=True).stdout
            return out.count("\n")
        t = timeit(lambda: res.__setitem__("o", _bt()), repeat=rep)
        add("bedtools (CLI)", t, res["o"])

        if n <= 100_000 and HAS_INTERVALTREE:
            t = timeit(lambda: res.__setitem__("o", intervaltree_intersect(A, B)),
                       repeat=1 if n == 100_000 else 3, warmup=0 if n == 100_000 else 1)
            add("intervaltree", t, len(res["o"]))
        if n <= 10_000:
            t = timeit(lambda: res.__setitem__("o", naive_intersect(A, B)),
                       repeat=1, warmup=0)
            add("naive double loop", t, len(res["o"]))


def bench_merge(rec: Recorder, tmp: Path):
    import pyranges as pr
    import bioframe as bf
    print("\n== merge (unsorted union A+B; sort + merge) ==")
    for n in SIZES:
        pa = DATA / f"peaks_AB_{n}.bed"
        A = read(pa)
        pa = A.to_bed(str(tmp / f"AB_{n}.bed"))
        rep = 5 if n <= 100_000 else 3
        res = {}
        t = timeit(lambda: res.__setitem__("o", A.merge()), repeat=rep, setup=lambda: forget(A))
        rec.add(op="merge", engine="genomeblocks", n=n, seconds=t["median"],
                runs=t["runs"], n_out=len(res["o"]))
        ga = pr.read_bed(pa)
        t = timeit(lambda: res.__setitem__("o", ga.merge()), repeat=rep)
        rec.add(op="merge", engine="pyranges", n=n, seconds=t["median"],
                runs=t["runs"], n_out=len(res["o"]))
        da = to_df(A)
        t = timeit(lambda: res.__setitem__("o", bf.merge(da, min_dist=0)), repeat=rep)
        rec.add(op="merge", engine="bioframe", n=n, seconds=t["median"],
                runs=t["runs"], n_out=len(res["o"]))

        def _bt():  # bedtools merge needs sorted input
            return subprocess.run(f"bedtools sort -i {pa} | bedtools merge -i -",
                                  shell=True, capture_output=True,
                                  text=True).stdout.count("\n")
        t = timeit(lambda: res.__setitem__("o", _bt()), repeat=rep)
        rec.add(op="merge", engine="bedtools (CLI)", n=n, seconds=t["median"],
                runs=t["runs"], n_out=res["o"])


def bench_make(rec: Recorder):
    import pyranges as pr
    print("\n== make (BED parse) ==")
    for n in SIZES:
        pa = str(DATA / f"peaks_A_{n}.bed")
        rep = 5 if n <= 100_000 else 3
        t = timeit(lambda: read(pa), repeat=rep)
        rec.add(op="make", engine="genomeblocks", n=n, seconds=t["median"], runs=t["runs"])
        t = timeit(lambda: pd.read_csv(pa, sep="\t", header=None, usecols=[0, 1, 2]),
                   repeat=rep)
        rec.add(op="make", engine="pandas.read_csv", n=n, seconds=t["median"], runs=t["runs"])
        t = timeit(lambda: pr.read_bed(pa), repeat=rep)
        rec.add(op="make", engine="pyranges", n=n, seconds=t["median"], runs=t["runs"])


def bench_latency(rec: Recorder):
    """Per-query latency of one overlap lookup against a 100k table with its layers kept."""
    import pyranges as pr
    import bioframe as bf
    print("\n== single-query latency ==")
    n = 100_000
    B = read(DATA / f"peaks_B_{n}.bed")
    Q = read(DATA / "peaks_A_1000.bed")[:200]
    B.overlap_rows("chr1:0-1")                                      # layers are built once
    t = timeit(lambda: [B.overlap_rows(q) for q in Q], repeat=5)
    rec.add(op="latency", engine="genomeblocks (layers kept)", n=n, seconds=t["median"] / len(Q),
            runs=[r / len(Q) for r in t["runs"]])
    if HAS_INTERVALTREE:
        from intervaltree import IntervalTree
        trees = {}
        for b in B:
            trees.setdefault(b.chrom, IntervalTree()).addi(b.start, b.end)
        t = timeit(lambda: [trees[q.chrom].overlap(q.start, q.end) for q in Q], repeat=5)
        rec.add(op="latency", engine="intervaltree", n=n, seconds=t["median"] / len(Q),
                runs=[r / len(Q) for r in t["runs"]])
    gb_ = pr.read_bed(str(DATA / f"peaks_B_{n}.bed"))
    Qs = Q[:20]
    t = timeit(lambda: [gb_[q.chrom, q.start:q.end] for q in Qs], repeat=3)
    rec.add(op="latency", engine="pyranges", n=n, seconds=t["median"] / len(Qs),
            runs=[r / len(Qs) for r in t["runs"]])
    db = to_df(B)
    t = timeit(lambda: [bf.select(db, (q.chrom, q.start, q.end)) for q in Qs], repeat=3)
    rec.add(op="latency", engine="bioframe", n=n, seconds=t["median"] / len(Qs),
            runs=[r / len(Qs) for r in t["runs"]])


def bench_caching(rec: Recorder):
    """The layers are built on the first lookup and kept on the Loci: later lookups reuse them."""
    print("\n== layer caching ==")
    for n in SIZES:
        B = read(DATA / f"peaks_B_{n}.bed")
        t_build = timeit(lambda: B.overlap_rows("chr1:0-1"), repeat=3, setup=lambda: forget(B))
        B.overlap_rows("chr1:0-1")
        t_query = timeit(lambda: B.overlap_rows("chr1:0-1"), repeat=3)
        rec.add(op="caching", engine="index build", n=n, seconds=t_build["median"],
                runs=t_build["runs"])
        rec.add(op="caching", engine="query (warm)", n=n, seconds=t_query["median"],
                runs=t_query["runs"])


if __name__ == "__main__":
    rec = Recorder("loci")
    with tempfile.TemporaryDirectory() as tmp:
        bench_intersect(rec, Path(tmp))
        bench_merge(rec, Path(tmp))
    bench_make(rec)
    bench_latency(rec)
    bench_caching(rec)
    rec.save(sizes=SIZES)

#!/usr/bin/env python3
"""Generate the synthetic peak sets the benchmarks read.

Everything is seeded and laid out on the real hg38 assembly (chrom sizes ship
with ``bioframe``). Nothing is downloaded at run time.

Outputs (in ``$GB_BENCH_DATA`` or ``benchmarks/data``):

  hg38.chrom.sizes          chr1-22, chrX
  peaks_A_<n>.bed           "ATAC-like" peak sets (n = 1k..1M), clustered
  peaks_B_<n>.bed           "ChIP-like" peak sets, partially co-located with A
  peaks_AB_<n>.bed          A and B together, shuffled (the input of the merge bench)

Usage:
    python make_data.py            # everything
    python make_data.py peaks      # just some parts
"""
from __future__ import annotations

import sys
import time

import numpy as np
import pandas as pd

from common import DATA, read_chromsizes

CHROMS = [f"chr{i}" for i in range(1, 23)] + ["chrX"]
PEAK_SIZES = [1_000, 10_000, 100_000, 1_000_000]


def _tic(msg):
    print(f"[make_data] {msg} ...", flush=True)
    return time.perf_counter()


def _toc(t0):
    print(f"            done in {time.perf_counter() - t0:.1f}s", flush=True)


# ── chrom sizes ──────────────────────────────────────────────────────────────

def chromsizes():
    import bioframe
    info = bioframe.assembly_info("hg38").seqinfo.set_index("name")["length"]
    with open(DATA / "hg38.chrom.sizes", "w") as f:
        for c in CHROMS:
            f.write(f"{c}\t{int(info[c])}\n")


# ── peaks ────────────────────────────────────────────────────────────────────

def _hotspots(cs: dict, n: int, rng):
    """Shared 'regulatory hotspot' centres: peaks cluster in gene-dense areas."""
    names = list(cs)
    sizes = np.array([cs[c] for c in names], dtype=float)
    ci = rng.choice(len(names), size=n, p=sizes / sizes.sum())
    pos = (rng.random(n) * sizes[ci]).astype(np.int64)
    return ci, pos


def make_peaks(n: int, cs: dict, rng, *, hot=None, hot_frac=0.6,
               scatter=40_000, median_w=400):
    """``n`` peaks: ``hot_frac`` scattered around hotspots, rest uniform.

    Widths are lognormal (median ``median_w``), clipped to 100-5000 bp —
    the shape of MACS2 narrowPeak / ATAC calls.
    """
    names = list(cs)
    sizes = np.array([cs[c] for c in names], dtype=np.int64)
    n_hot = int(n * hot_frac)
    if hot is None:
        hot = _hotspots(cs, 4000, rng)
    h_ci, h_pos = hot
    pick = rng.integers(0, len(h_ci), n_hot)
    ci_hot = h_ci[pick]
    pos_hot = h_pos[pick] + rng.normal(0, scatter, n_hot).astype(np.int64)
    ci_uni = rng.choice(len(names), size=n - n_hot,
                        p=sizes / sizes.sum())
    pos_uni = (rng.random(n - n_hot) * sizes[ci_uni]).astype(np.int64)
    ci = np.concatenate([ci_hot, ci_uni])
    centre = np.concatenate([pos_hot, pos_uni])
    w = np.clip(rng.lognormal(np.log(median_w), 0.6, n), 100, 5000).astype(np.int64)
    start = np.clip(centre - w // 2, 0, sizes[ci] - w - 1)
    df = pd.DataFrame({"chrom": np.array(names)[ci], "start": start,
                       "end": start + w})
    order = np.lexsort((df["start"].to_numpy(), ci))
    return df.iloc[order].reset_index(drop=True)


def write_bed(df: pd.DataFrame, path, name_prefix="p"):
    out = df[["chrom", "start", "end"]].copy()
    out["name"] = [f"{name_prefix}{i}" for i in range(len(out))]
    out["score"] = 0
    out["strand"] = "."
    out.to_csv(path, sep="\t", header=False, index=False)


def peaks():
    cs = read_chromsizes()
    rng = np.random.default_rng(1)
    hot = _hotspots(cs, 4000, rng)
    for n in PEAK_SIZES:
        a = make_peaks(n, cs, np.random.default_rng(10 + n), hot=hot)
        # a TF binds mostly in open chromatin: 40% of B re-uses A sites
        # (jittered, own width), the rest is B-specific
        rng = np.random.default_rng(20 + n)
        n_sh = int(0.4 * n)
        sh = a.sample(n_sh, random_state=30 + n).copy()
        mid = (sh["start"] + sh["end"]) // 2 + rng.integers(-150, 150, n_sh)
        w = np.clip(rng.lognormal(np.log(600), 0.6, n_sh), 100, 5000).astype(np.int64)
        sh["start"] = np.maximum(mid - w // 2, 0)
        sh["end"] = sh["start"] + w
        b = pd.concat([sh, make_peaks(n - n_sh, cs, rng, hot=hot, median_w=600)])
        b = b.sort_values(["chrom", "start"], kind="stable").reset_index(drop=True)
        write_bed(a, DATA / f"peaks_A_{n}.bed", "a")
        write_bed(b, DATA / f"peaks_B_{n}.bed", "b")
        # unsorted union A+B, the input of the merge benchmark
        ab = pd.concat([a, b]).sample(frac=1, random_state=40 + n)
        write_bed(ab, DATA / f"peaks_AB_{n}.bed", "ab")


STEPS = {"chromsizes": chromsizes, "peaks": peaks}

if __name__ == "__main__":
    todo = sys.argv[1:] or list(STEPS)
    for name in todo:
        t0 = _tic(name)
        STEPS[name]()
        _toc(t0)

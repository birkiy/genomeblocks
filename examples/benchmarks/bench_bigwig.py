#!/usr/bin/env python3
"""Time the bigWig handle of genomeblocks (``PyBigToolsHandle``) on binned windows.

``PyBigToolsHandle.stats_array`` reads a window in one of two ways. When the bin
count divides the window length and the window lies inside its chromosome, it
makes pybigtools' native binned call. Otherwise it reads the per-base values of
the window and bins them itself. Both follow the same bin rule; this script
times the two, on the same random window positions:

  divides        windows of ``length`` bases (``length % n_bins == 0``)
  does not       windows of ``length + 1`` bases (the bin count does not divide them)
  values         the per-base values of the ``length``-base windows (``values``)

and the time to open the file and read its chromosome sizes.

Usage:
    python bench_bigwig.py signal.bw
    GB_BENCH_BIGWIG=signal.bw python bench_bigwig.py --n-windows 5000 --length 6000 --n-bins 200
"""
from __future__ import annotations

import argparse
import os
import sys
import time

import numpy as np


def windows(sizes: dict, n: int, length: int, seed: int = 0):
    """``n`` start positions of ``length + 1``-base windows inside the chromosomes, drawn in
    proportion to the room each chromosome leaves; returns (chromosome names, starts)."""
    names = [c for c, s in sizes.items() if s > length + 1]
    if not names:
        raise SystemExit(f"no chromosome is longer than {length + 1} bases")
    room = np.array([sizes[c] - length - 1 for c in names], np.float64)
    rng = np.random.default_rng(seed)
    which = rng.choice(len(names), size=n, p=room / room.sum())
    starts = (rng.random(n) * room[which]).astype(np.int64)
    return [names[i] for i in which], starts


def best_of(fn, repeat: int) -> float:
    """Shortest wall time of ``repeat`` calls of ``fn`` after one warm-up call."""
    fn()
    best = float("inf")
    for _ in range(repeat):
        t = time.perf_counter()
        fn()
        best = min(best, time.perf_counter() - t)
    return best


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("bigwig", nargs="?", default=os.environ.get("GB_BENCH_BIGWIG"),
                    help="bigWig file (default: $GB_BENCH_BIGWIG)")
    ap.add_argument("--n-windows", type=int, default=2000)
    ap.add_argument("--length", type=int, default=6000, help="window length the bin count divides")
    ap.add_argument("--n-bins", type=int, default=200)
    ap.add_argument("--stat", default="mean", choices=["mean", "min", "max", "sum", "coverage"])
    ap.add_argument("--repeat", type=int, default=3)
    ap.add_argument("--seed", type=int, default=0)
    a = ap.parse_args(argv)
    if not a.bigwig:
        ap.error("give a bigWig path or set GB_BENCH_BIGWIG")
    if a.length % a.n_bins:
        ap.error(f"--n-bins {a.n_bins} must divide --length {a.length}")

    from genomeblocks.backends.bigwig import open_bigwig

    def opening():
        h = open_bigwig(a.bigwig)
        h.chroms()
        h.close()

    h = open_bigwig(a.bigwig)
    chroms, starts = windows(h.chroms(), a.n_windows, a.length, a.seed)
    n, k, stat = a.n_windows, a.n_bins, a.stat

    def binned(extra):
        for c, s in zip(chroms, starts.tolist()):
            h.stats_array(c, s, s + a.length + extra, n_bins=k, stat=stat)

    def values():
        for c, s in zip(chroms, starts.tolist()):
            h.values(c, s, s + a.length)

    rows = [("open + chroms + close", 1, best_of(opening, a.repeat)),
            (f"stats_array, {a.length:,} bp / {k} bins (divides)", n, best_of(lambda: binned(0), a.repeat)),
            (f"stats_array, {a.length + 1:,} bp / {k} bins (does not)", n, best_of(lambda: binned(1), a.repeat)),
            (f"values, {a.length:,} bp", n, best_of(values, a.repeat))]
    h.close()

    print(f"{a.bigwig}: {n:,} windows, stat={stat}, best of {a.repeat}")
    print(f"{'call':<44} {'total':>10} {'per window':>12} {'windows/s':>12}")
    for name, m, sec in rows:
        print(f"{name:<44} {sec * 1e3:>8.1f} ms {sec / m * 1e6:>9.1f} µs {m / sec:>12,.0f}")
    return 0


if __name__ == "__main__":
    sys.exit(main())

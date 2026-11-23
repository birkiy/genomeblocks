#!/usr/bin/env python3
"""Time ``genomeblocks.signal.signal`` with ``workers=1`` against more worker processes.

``signal`` reads in the calling process with ``workers=1`` (the default). With
``workers > 1`` it starts that many processes, each opening the bigWig paths
itself and writing into one shared-memory cube; the cube is the same for every
``workers``. This script builds ``--n-loci`` random regions on the chromosomes
of the first bigWig, reads a ``(loci, tracks, bins)`` cube once per worker
count, and prints the time, the speed-up over ``workers=1`` and whether the
cube equals the ``workers=1`` cube.

Tracks are the bigWig paths given, repeated in turn up to ``--n-tracks`` (a
repeated path still opens one handle per process, so it costs like a separate
file of the same size).

Usage:
    python bench_signal_parallel.py a.bw b.bw --n-tracks 8 --n-loci 20000 --workers 1 2 4 8
    GB_BENCH_BIGWIGS=a.bw:b.bw python bench_signal_parallel.py
"""
from __future__ import annotations

import argparse
import os
import sys
import time

import numpy as np


def regions(sizes: dict, n: int, flank: int, seed: int = 0):
    """A genome-sorted ``Loci`` of up to ``n`` distinct 1-bp regions whose ``± flank`` windows
    lie inside chromosomes, drawn in proportion to chromosome size."""
    import genomeblocks as gb
    names = [c for c, s in sizes.items() if s > 2 * flank + 1]
    if not names:
        raise SystemExit(f"no chromosome is longer than {2 * flank + 1} bases")
    room = np.array([sizes[c] - 2 * flank - 1 for c in names], np.float64)
    rng = np.random.default_rng(seed)
    which = rng.choice(len(names), size=n, p=room / room.sum())
    pos = flank + (rng.random(n) * room[which]).astype(np.int64)
    genome = gb.Genome.from_sizes(sizes)
    codes = np.array([genome[c] for c in names], np.int32)[which]
    L = gb.Loci(codes, pos, pos + 1, genome=genome, on_duplicate="first")
    return L.sort()


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    env = os.environ.get("GB_BENCH_BIGWIGS", "")
    ap.add_argument("bigwigs", nargs="*", default=[p for p in env.split(os.pathsep) if p],
                    help="bigWig paths (default: $GB_BENCH_BIGWIGS, separated by ':')")
    ap.add_argument("--n-tracks", type=int, default=None, help="tracks in the cube (default: one per path)")
    ap.add_argument("--n-loci", type=int, default=20_000)
    ap.add_argument("--flank", type=int, default=3000)
    ap.add_argument("--n-bins", type=int, default=200)
    ap.add_argument("--agg", default="mean", choices=["mean", "min", "max", "sum", "std", "coverage"])
    ap.add_argument("--workers", type=int, nargs="+", default=[1, 2, 4, 8])
    ap.add_argument("--seed", type=int, default=0)
    a = ap.parse_args(argv)
    if not a.bigwigs:
        ap.error("give bigWig paths or set GB_BENCH_BIGWIGS")

    import pybigtools

    from genomeblocks.signal import signal

    with pybigtools.open(a.bigwigs[0], "r") as f:
        sizes = dict(f.chroms())
    L = regions(sizes, a.n_loci, a.flank, a.seed)
    n_tracks = a.n_tracks or len(a.bigwigs)
    tracks = [a.bigwigs[i % len(a.bigwigs)] for i in range(n_tracks)]
    workers = sorted(set(a.workers) | {1})

    print(f"{len(L):,} regions x {n_tracks} tracks x {a.n_bins} bins, ±{a.flank:,} bp, agg={a.agg}, "
          f"{os.cpu_count()} cores on this machine")
    print(f"{'workers':>7} {'time':>10} {'speed-up':>9} {'region-tracks/s':>16}  same cube as workers=1")
    ref, t1 = None, None
    for w in workers:
        t = time.perf_counter()
        cube = signal(L, tracks, n_bins=a.n_bins, flank=a.flank, agg=a.agg, workers=w, verbose=False)
        sec = time.perf_counter() - t
        if ref is None:
            ref, t1 = cube, sec
        same = np.array_equal(cube, ref, equal_nan=True)
        print(f"{w:>7} {sec:>8.2f} s {t1 / sec:>8.2f}x {len(L) * n_tracks / sec:>16,.0f}  {same}")
    return 0


if __name__ == "__main__":
    sys.exit(main())

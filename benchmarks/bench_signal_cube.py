#!/usr/bin/env python3
"""``signal.signal``: one cube of 10,000 regions, ±3 kb around each centre, mean, ``workers=1``.

Two rows: 200 bins over the 6,000-bp windows (the bin count divides every window inside
its chromosome, so ``PyBigToolsHandle.stats_array`` takes pybigtools' native binned call)
and 201 bins (it divides none, so every window is binned from per-base values). The
difference between the two rows is the cost of the per-base path at the size of a
heatmap.

The regions are 10,000 distinct benchmark peaks (``peaks_A_1000000.bed`` of the data
folder, drawn with a fixed seed, kept in file order) on chromosomes the bigWig holds.

    GB_BENCH_BIGWIG=<file.bw> python bench_signal_cube.py [n_regions]
"""
from __future__ import annotations

import os
import sys
from pathlib import Path

import numpy as np
import pandas as pd

from common import DATA, Recorder, timeit

FLANK = 3_000
BINS = (200, 201)
AGG = "mean"


def regions(chroms: dict, n: int, seed: int = 0):
    """``n`` distinct peaks of ``peaks_A_1000000.bed`` on chromosomes in ``chroms``, in file order."""
    from genomeblocks import Genome, Loci
    f = pd.read_csv(DATA / "peaks_A_1000000.bed", sep="\t", header=None, usecols=[0, 1, 2],
                    names=["c", "s", "e"])
    f = f[f.c.isin(list(chroms))].drop_duplicates(["c", "s", "e"])
    rows = np.sort(np.random.default_rng(seed).choice(len(f), size=min(n, len(f)), replace=False))
    f = f.iloc[rows]
    g = Genome(sizes={c: int(s) for c, s in chroms.items()})
    return Loci(g.encode(f.c.to_numpy()), f.s.to_numpy(np.int64), f.e.to_numpy(np.int64),
                genome=g)


def main(n_regions: int):
    from genomeblocks.backends.bigwig import open_bigwig
    from genomeblocks.signal import signal

    path = os.environ.get("GB_BENCH_BIGWIG")
    if not path:
        sys.exit("set GB_BENCH_BIGWIG to a bigWig file")
    h = open_bigwig(path)
    try:
        L = regions(h.chroms(), n_regions)
    finally:
        h.close()
    rec = Recorder("signal_cube")
    for n_bins in BINS:
        path_taken = "native" if (2 * FLANK) % n_bins == 0 else "per-base"
        t = timeit(lambda: signal(L, path, n_bins=n_bins, flank=FLANK, agg=AGG, workers=1, verbose=False),
                   repeat=3, warmup=1)
        rec.add(n_regions=len(L), n_bins=n_bins, window_bp=2 * FLANK, agg=AGG, workers=1, path=path_taken,
                us_per_region=t["median"] / len(L) * 1e6, seconds=t["median"], runs=t["runs"])
    rec.save(bigwig=Path(path).name, n_regions=len(L), flank=FLANK, agg=AGG)


if __name__ == "__main__":
    main(int(sys.argv[1]) if len(sys.argv) > 1 else 10_000)

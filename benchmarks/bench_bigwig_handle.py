#!/usr/bin/env python3
"""PyBigToolsHandle.stats_array: the native pybigtools path against the per-base path.

stats_array calls pybigtools' binned reader only when ``n_bins`` divides the
window length (pybigtools computes bin edges in floating point, so only then
do they equal the documented bin rule); every other
window is binned from per-base values. For windows of 501, 2,001 and 10,001
bases (per-base path) and the divisible 500, 2,000 and 10,000 next to them
(native path), this times, per window:

  stats_array   what a caller gets (the path the handle picks)
  native        the raw pybigtools binned call on the same windows
  per_base      per-base values binned by genomeblocks (_reduce(values(...)))

and reports how far the raw native call is from the per-base bins (largest
difference, NaN bins), which is why the native path is restricted.

    GB_BENCH_BIGWIG=<file.bw> python bench_bigwig_handle.py [n_windows]
"""
from __future__ import annotations

import os
import sys
from pathlib import Path

import numpy as np

from common import Recorder, timeit

LENGTHS = (500, 501, 2_000, 2_001, 10_000, 10_001)
N_BINS = 100
STAT = "mean"


def windows(sizes: dict, n: int, length: int, seed: int = 0):
    """``n`` windows of ``length`` bases inside the chromosomes, drawn in proportion to their size."""
    names = [c for c, s in sizes.items() if s > length]
    room = np.array([sizes[c] - length for c in names], np.float64)
    rng = np.random.default_rng(seed)
    which = rng.choice(len(names), size=n, p=room / room.sum())
    starts = (rng.random(n) * room[which]).astype(np.int64)
    return [names[i] for i in which], starts.tolist(), (starts + length).tolist()


def main(n_windows: int):
    from genomeblocks.backends import bigwig
    from genomeblocks.backends.bigwig import open_bigwig

    path = os.environ.get("GB_BENCH_BIGWIG")
    if not path:
        sys.exit("set GB_BENCH_BIGWIG to a bigWig file")
    h = open_bigwig(path)
    raw = h._h
    rec = Recorder("bigwig_handle")
    try:
        for length in LENGTHS:
            cs, ss, es = windows(h.chroms(), n_windows, length)
            W = list(zip(cs, ss, es))

            def via_handle():
                return [h.stats_array(c, s, e, n_bins=N_BINS, stat=STAT) for c, s, e in W]

            def native():
                return [np.asarray(raw.values(c, s, e, bins=N_BINS, summary=STAT, exact=True, fillna=0.0),
                                   np.float64)
                        for c, s, e in W]

            def per_base():
                return [bigwig._reduce(h.values(c, s, e), N_BINS, STAT, 0.0) for c, s, e in W]

            a, b = np.stack(native()), np.stack(per_base())
            nan = int(np.isnan(a).sum())
            diff = float(np.nanmax(np.abs(a - b))) if nan < a.size else float("nan")
            path_taken = "native" if length % N_BINS == 0 else "per-base"
            for impl, fn in (("stats_array", via_handle), ("native", native), ("per_base", per_base)):
                t = timeit(fn, repeat=5, warmup=1)
                rec.add(length=length, n_bins=N_BINS, stat=STAT, impl=impl, path=path_taken,
                        n_windows=n_windows, us_per_window=t["median"] / n_windows * 1e6,
                        native_max_abs_diff=diff, native_nan_bins=nan,
                        seconds=t["median"], runs=t["runs"])
    finally:
        h.close()
    rec.save(bigwig=Path(path).name, n_windows=n_windows, n_bins=N_BINS, stat=STAT)

    print(f"\n{'length':>7} {'path':>9} {'stats_array':>12} {'native':>9} {'per_base':>9}   "
          f"native vs per-base: max |diff|, NaN bins   (µs per window, {N_BINS} bins, {STAT})")
    by = {(r["length"], r["impl"]): r for r in rec.rows}
    for length in LENGTHS:
        r = by[(length, "stats_array")]
        print(f"{length:>7,} {r['path']:>9} {r['us_per_window']:>12.1f} {by[(length, 'native')]['us_per_window']:>9.1f} "
              f"{by[(length, 'per_base')]['us_per_window']:>9.1f}   {r['native_max_abs_diff']:.3g}, {r['native_nan_bins']}")


if __name__ == "__main__":
    main(int(sys.argv[1]) if len(sys.argv) > 1 else 2_000)

#!/usr/bin/env python3
"""``genome.measure`` on a bigWig handle: one value per row, on two real workloads.

  nodes   the intervals of a table (a network's nodes, peaks): scattered rows of a few hundred bases
  bins    5 kb tiles of the genome (``Loci.tile_genome``): adjacent rows of one width

For each bigWig and workload this times, with the mean of each row (``stat="mean"``):

  per_row       one ``stats_array`` call per row, in row order: what ``measure`` did in 3.0.0
  2x_reader     the reader of genomeblocks 2.x (``Loci.signal(n_bins=1, span=True, workers=)``):
                the rows cut into ``workers`` even ranges, each read row by row in a forked
                process into a shared-memory array. Written out here on the 3.0 handle, so the
                two readers differ only in how they read
  measure       ``genome.measure(block, handle, workers=)``: rows grouped by chromosome and read in
                order, a run of adjacent tiles read with one binned call, ``workers`` processes

and checks that every result equals ``per_row`` bit for bit.

    python bench_signal.py <intervals.parquet | .bed> <track.bw> [<track.bw> ...]

or ``GB_BENCH_SIGNAL_LOCI`` and ``GB_BENCH_SIGNAL_BIGWIGS`` (comma-separated) in place of the
arguments. ``GB_BENCH_SIGNAL_WORKERS`` sets the worker counts (default ``1,4,8,16``). Results
go to ``results/signal.json`` (not on the page).
"""
from __future__ import annotations

import os
import sys
import warnings
from pathlib import Path

import numpy as np

from common import Recorder, timeit

TILE = 5_000
WORKERS = [int(x) for x in os.environ.get("GB_BENCH_SIGNAL_WORKERS", "1,4,8,16").split(",")]


def read_loci(path: str):
    import genomeblocks as gb
    if path.endswith(".parquet"):
        import pandas as pd
        d = pd.read_parquet(path, columns=["chrom", "start", "end"])
        return gb.Loci.from_frame(d.astype({"chrom": str}), on_duplicate="first")
    return gb.Loci.make(path, on_duplicate="first")


def per_row(path, L):
    from genomeblocks.backends.bigwig import open_bigwig
    h = open_bigwig(path)
    try:
        return np.array([h.stats_array(c, s, e, n_bins=1, stat="mean", missing=np.nan)[0]
                         for c, s, e in zip(L.chroms.tolist(), L.starts.tolist(), L.ends.tolist())])
    finally:
        h.close()


def _even_ranges(total, n):
    n = max(1, min(n, total))
    base, rem = divmod(total, n)
    out, off = [], 0
    for i in range(n):
        step = base + (i < rem)
        out.append((off, off + step))
        off += step
    return out


def _x_worker(path, shm_name, n, chroms, starts, ends, lo, hi):
    from multiprocessing import shared_memory
    from genomeblocks.backends.bigwig import open_bigwig
    shm = shared_memory.SharedMemory(name=shm_name)
    try:
        out = np.ndarray((n,), np.float64, buffer=shm.buf)
        h = open_bigwig(path)
        try:
            for r, c, s, e in zip(range(lo, hi), chroms[lo:hi], starts[lo:hi], ends[lo:hi]):
                out[r] = h.stats_array(c, s, e, n_bins=1, stat="mean", missing=np.nan)[0]
        finally:
            h.close()
    finally:
        shm.close()


def reader_2x(path, L, workers):
    """genomeblocks 2.x signal.py, ``workers`` > 1: even row ranges in a forked process pool."""
    if workers == 1:
        return per_row(path, L)
    import multiprocessing
    from concurrent.futures import ProcessPoolExecutor
    from multiprocessing import shared_memory
    n = len(L)
    chroms, starts, ends = L.chroms.tolist(), L.starts.tolist(), L.ends.tolist()
    shm = shared_memory.SharedMemory(create=True, size=8 * n)
    try:
        with ProcessPoolExecutor(workers, mp_context=multiprocessing.get_context("fork")) as ex:
            for f in [ex.submit(_x_worker, path, shm.name, n, chroms, starts, ends, lo, hi)
                      for lo, hi in _even_ranges(n, workers)]:
                f.result()
        return np.ndarray((n,), np.float64, buffer=shm.buf).copy()
    finally:
        shm.close()
        shm.unlink()


def main(loci_path: str, bigwigs: list):
    import genomeblocks as gb
    from genomeblocks.backends.bigwig import open_bigwig
    warnings.simplefilter("ignore", DeprecationWarning)                # fork with idle BLAS threads (2.x reader)
    rec = Recorder("signal")
    for bw in bigwigs:
        h = open_bigwig(bw)
        sizes = {c: s for c, s in h.chroms().items() if "_" not in c and c != "chrM"}
        h.close()
        nodes = read_loci(loci_path)
        nodes = nodes.take(np.isin(nodes.chroms, list(sizes)))
        for work, L in (("nodes", nodes), ("bins", gb.Loci.tile_genome(sizes, TILE))):
            genome = gb.Genome("bench")
            genome.add("rows", L)
            genome.add("track", bw)
            want = per_row(bw, L)
            base = timeit(lambda: per_row(bw, L), repeat=3, warmup=0)
            rec.add(bigwig=Path(bw).name, workload=work, rows=len(L), impl="per_row", workers=1,
                    equal=True, seconds=base["median"], runs=base["runs"])
            for w in WORKERS:
                if w == 1:                                             # 2.x read in this process: per_row
                    got, t = want, base
                else:
                    got = reader_2x(bw, L, w)
                    t = timeit(lambda: reader_2x(bw, L, w), repeat=3, warmup=0)
                rec.add(bigwig=Path(bw).name, workload=work, rows=len(L), impl="2x_reader", workers=w,
                        equal=bool(np.array_equal(got, want, equal_nan=True)), seconds=t["median"], runs=t["runs"])
                genome.measure("rows", "track", workers=w, overwrite=True, verbose=False)
                got = genome.rows.to_pandas()["track"].to_numpy()
                t = timeit(lambda: genome.measure("rows", "track", workers=w, overwrite=True, verbose=False),
                           repeat=3, warmup=0)
                rec.add(bigwig=Path(bw).name, workload=work, rows=len(L), impl="measure", workers=w,
                        equal=bool(np.array_equal(got, want, equal_nan=True)), seconds=t["median"], runs=t["runs"])
    rec.save(loci=Path(loci_path).name, bigwigs=[Path(b).name for b in bigwigs], tile=TILE, stat="mean")

    print(f"\n{'bigwig':<45} {'workload':<6} {'rows':>8} {'workers':>7} {'per_row':>8} {'2x':>8} {'measure':>8}  equal")
    by = {(r["bigwig"], r["workload"], r["impl"], r["workers"]): r for r in rec.rows}
    for (b, work, impl, w), r in by.items():
        if impl != "measure":
            continue
        base, x = by[(b, work, "per_row", 1)], by[(b, work, "2x_reader", w)]
        print(f"{b:<45} {work:<6} {r['rows']:>8,} {w:>7} {base['seconds']:>8.2f} {x['seconds']:>8.2f} "
              f"{r['seconds']:>8.2f}  {r['equal'] and x['equal']}")


if __name__ == "__main__":
    args = sys.argv[1:]
    loci = args[0] if args else os.environ.get("GB_BENCH_SIGNAL_LOCI")
    tracks = args[1:] or [t for t in os.environ.get("GB_BENCH_SIGNAL_BIGWIGS", "").split(",") if t]
    if not loci or not tracks:
        sys.exit("usage: bench_signal.py <intervals.parquet | .bed> <track.bw> [<track.bw> ...]")
    main(loci, tracks)

#!/usr/bin/env python3
"""Atlas interval index: build once, then one GIGGLE query.

Data: GB_BENCH_REAL names a folder holding ``atlas.npz`` (codes, starts, ends, track: the
7.7M intervals of 500 peak tracks) and ``atlas_query.npz`` (codes, starts, ends: a
20,000-interval query), the tables ``bench_intervals.py`` reads.

Parts:
  build   the index from the raw columns: one sort by (chromosome, start, end, track id),
          the 4 layers and the remainder per chromosome, the read-only arrays (what
          ``Atlas.make`` does after reading the files)
  query   ``Atlas.giggle`` on the 20,000-interval query (counts, Fisher, frame, sort), and
          the pair count alone (the layer kernel)

The pages report 0.43 s for the build and 26 to 29 ms per query (500 tracks,
7,704,965 intervals, 354k pairs), measured with the prototype on an idle node.
"""
from __future__ import annotations

import os
import sys
from pathlib import Path

import numpy as np

from common import Recorder, timeit

import genomeblocks as gb
from genomeblocks.atlas import Atlas, _frozen, _layout, _sort_rows

REAL = os.environ.get("GB_BENCH_REAL")
PAGES = {"build_s": 0.43, "query_s": (0.0264, 0.0287), "pairs": 354_000}


def load(name):
    d = np.load(Path(REAL) / f"{name}.npz")
    return {k: d[k] for k in d.files}


def build(codes, starts, ends, tids, chrom_names, chrom_sizes, n_tracks):
    """The index as Atlas.make builds it from the columns of every file (rows in track order)."""
    order = _sort_rows(codes, starts, ends)
    c, s, e, t = codes[order], starts[order], ends[order], tids[order]
    n_int = np.bincount(t, minlength=n_tracks).astype(np.int64)
    total = np.bincount(t, weights=(e - s).astype(np.float64), minlength=n_tracks)
    mean_len = np.divide(total, n_int, out=np.zeros(n_tracks), where=n_int > 0)
    return Atlas(chrom_names=chrom_names, chrom_sizes=chrom_sizes, **_layout(c, s, e, t, chrom_names),
                 track_names=[f"track_{j}" for j in range(n_tracks)],
                 track_n_intervals=_frozen(n_int), track_mean_len=_frozen(mean_len))


def main():
    if not REAL:
        print("GB_BENCH_REAL is not set: no atlas tables")
        return 1
    a, q = load("atlas"), load("atlas_query")
    n_chroms = int(max(a["codes"].max(), q["codes"].max())) + 1
    chrom_names = [f"c{k}" for k in range(n_chroms)]
    top = np.zeros(n_chroms, np.int64)                   # chromosome sizes: the largest end on each
    np.maximum.at(top, a["codes"], a["ends"])
    np.maximum.at(top, q["codes"], q["ends"])
    chrom_sizes = {c: int(s) + 1 for c, s in zip(chrom_names, top)}

    # rows in track order, as make concatenates the files
    o = np.argsort(a["track"], kind="stable")
    codes, starts, ends = (a[k][o].astype(np.int64) for k in ("codes", "starts", "ends"))
    track = a["track"][o].astype(np.int64)
    _, track = np.unique(track, return_inverse=True)
    n_tracks = int(track.max()) + 1

    rec = Recorder("atlas_index")
    args = (codes, starts, ends, track, chrom_names, chrom_sizes, n_tracks)
    t_build = timeit(lambda: build(*args), repeat=5)
    atlas = build(*args)
    blocks = np.sum([np.diff(atlas.layer_offsets[c]) for c in chrom_names], axis=0)
    rec.add(part="build", case="atlas 7.7M", tracks=n_tracks, intervals=len(starts),
            layers=[int(x) for x in blocks[:4]], rest=int(blocks[4]),
            index_bytes=int(sum(atlas.starts[c].nbytes + atlas.ends[c].nbytes + atlas.track_ids[c].nbytes
                                for c in chrom_names)),
            seconds=t_build["median"], runs=t_build["runs"], pages_s=PAGES["build_s"])

    # the query as a Loci (repeated rows kept once: a Loci holds each interval once)
    key = np.unique(np.stack([q["codes"].astype(np.int64), q["starts"], q["ends"]]), axis=1)
    genome = gb.Genome.from_sizes(chrom_sizes)
    query = gb.Loci(key[0], key[1], key[2], genome=genome)
    (qc, qs, qe), _ = atlas._rows(query, "query")
    pairs = int(atlas._pair_counts(qc, qs, qe).sum())
    t_kernel = timeit(lambda: atlas._pair_counts(qc, qs, qe), repeat=9)
    rec.add(part="query", case="pair counts (layer kernel)", rows=len(query), pairs=pairs,
            seconds=t_kernel["median"], runs=t_kernel["runs"], pages_s=PAGES["query_s"])
    t_giggle = timeit(lambda: atlas.giggle(query), repeat=9)
    rec.add(part="query", case="Atlas.giggle", rows=len(query), pairs=pairs,
            seconds=t_giggle["median"], runs=t_giggle["runs"], pages_s=PAGES["query_s"])
    rec.save(note="7.7M-interval atlas of 500 tracks, 20,000-interval query; chromosome names are "
                  "the table codes, sizes the largest end on each", pages=PAGES)
    return 0


if __name__ == "__main__":
    sys.exit(main())

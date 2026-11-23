#!/usr/bin/env python3
"""Atlas interval index: build once, then one GIGGLE query.

Data: GB_BENCH_REAL names a folder holding ``atlas.npz`` (codes, starts, ends, track: the
7.7M intervals of 500 peak tracks) and ``atlas_query.npz`` (codes, starts, ends: a
20,000-interval query), the tables ``bench_intervals.py`` reads.

Parts:
  build   the index from the rows of every track: per chromosome one sort by (start, end,
          track id), the 4 layers and the remainder, the read-only arrays (what
          ``Atlas.make`` does once the files are read)
  query   ``Atlas.giggle`` on the 20,000-interval query (counts, Fisher, frame, sort), and
          the pair count alone (the layer kernel)

The pages report 0.43 s for the layers of the sorted table and 26 to 29 ms per query (500
tracks, 7,704,965 intervals, 354k pairs), measured with the prototype on an idle node.
"""
from __future__ import annotations

import os
import sys
from pathlib import Path

import numpy as np

from common import Recorder, timeit

import genomeblocks as gb
from genomeblocks.atlas import Atlas, _frozen, _index

REAL = os.environ.get("GB_BENCH_REAL")
PAGES = {"build_s": 0.43, "query_s": (0.0264, 0.0287), "pairs": 354_000}


def load(name):
    d = np.load(Path(REAL) / f"{name}.npz")
    return {k: d[k] for k in d.files}


def pieces(codes, starts, ends, track, n_chroms):
    """Per chromosome the (track, starts, ends) pieces in track order, as Atlas.make holds the
    files it has read."""
    o = np.lexsort((codes, track))
    c, t = codes[o], track[o]
    s, e = starts[o].astype(np.int32), ends[o].astype(np.int32)
    cut = np.flatnonzero(np.r_[True, (c[1:] != c[:-1]) | (t[1:] != t[:-1]), True])
    buckets = [[] for _ in range(n_chroms)]
    for a, b in zip(cut[:-1].tolist(), cut[1:].tolist()):
        buckets[int(c[a])].append((int(t[a]), s[a:b], e[a:b]))
    return buckets


def build(buckets, chrom_names, chrom_sizes, n_tracks):
    """The index as Atlas.make builds it once the files are read: one chromosome at a time."""
    arrays, n_int, mean_len = _index([list(b) for b in buckets], np.ones(n_tracks, bool), chrom_names)
    return Atlas(chrom_names=chrom_names, chrom_sizes=chrom_sizes, **arrays,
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

    codes, starts, ends = (a[k].astype(np.int64) for k in ("codes", "starts", "ends"))
    track = a["track"].astype(np.int64)
    _, track = np.unique(track, return_inverse=True)
    n_tracks = int(track.max()) + 1

    rec = Recorder("atlas_index")
    args = (pieces(codes, starts, ends, track, n_chroms), chrom_names, chrom_sizes, n_tracks)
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

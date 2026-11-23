#!/usr/bin/env python3
"""``Architecture`` timed through the public API.

Parts (each on synthetic tables drawn with a fixed seed, and on the real tables of GB_BENCH_REAL
when it is set):
  make     ``Architecture.make`` for 1M CREs with 200k loops (5 kb anchors; the first anchors come
           from 200k bins, so anchors repeat across loops): the distinct anchors meet the CREs once
  near     2,000 ``near`` lookups (5 kb windows, ``mode="overlap"`` and ``"center"``), region strings
  links    ``gene_links`` for 20k genes (``gene_anchors`` + ``neighbors`` of every anchor set)
  union    ``A | B`` of two graphs on one ``Loci`` (half of the loops each, overlapping by a quarter)

Real tables (GB_BENCH_REAL): ``peaksA.npz`` (CREs; codes, starts, ends), ``loops.npz`` (codes1,
starts1, ends1, codes2, starts2, ends2) and ``genes.gtf`` (a GTF annotation), each used when present.
"""
from __future__ import annotations

import os
import sys
from pathlib import Path

import numpy as np

from common import Recorder, timeit

from genomeblocks import Architecture, Genes, Genome, Loci, Pairs

REAL = os.environ.get("GB_BENCH_REAL")
SEED = 7
N_CHROMS = 22
CHROM_LEN = 100_000_000


def genome() -> Genome:
    return Genome([f"chr{i + 1}" for i in range(N_CHROMS)])


def synthetic_cres(n: int, g: Genome) -> Loci:
    """``n`` 500-bp CREs, uniform over the chromosomes (repeated intervals kept once), genome order."""
    rng = np.random.default_rng(SEED)
    codes = rng.integers(0, N_CHROMS, n).astype(np.int32)
    starts = rng.integers(0, CHROM_LEN - 500, n)
    return Loci(codes, starts, starts + 500, genome=g, on_duplicate="first").sort()


def synthetic_loops(n: int, g: Genome) -> Pairs:
    """``n`` distinct cis loops on 5 kb bins, 10 kb - 2 Mb long; the first anchors come from ``n`` bins."""
    rng = np.random.default_rng(SEED + 1)
    n_bins = n                                            # first anchors: n draws (with repeats) from n bins
    code = rng.integers(0, N_CHROMS, n_bins).astype(np.int32)
    b1 = rng.integers(0, CHROM_LEN // 5000 - 400, n_bins)
    pick = rng.integers(0, n_bins, 2 * n)
    gap = rng.integers(2, 400, 2 * n)
    c, s1 = code[pick], b1[pick] * 5000
    s2 = s1 + gap * 5000
    key = np.unique((c.astype(np.int64) << 54) | (s1 << 27) | (s2 // 5000), return_index=True)[1][:n]
    c, s1, s2 = c[key], s1[key], s2[key]
    import pandas as pd
    names = np.asarray(g.names, object)
    df = pd.DataFrame({"chrom1": names[c], "start1": s1, "end1": s1 + 5000,
                       "chrom2": names[c], "start2": s2, "end2": s2 + 5000})
    return Pairs.from_frame(df, genome=g)


def synthetic_genes(n: int, g: Genome) -> Genes:
    """``n`` one-transcript, one-exon genes on random strands."""
    import pandas as pd
    rng = np.random.default_rng(SEED + 2)
    names = np.asarray(g.names, object)
    code = rng.integers(0, N_CHROMS, n)
    start = rng.integers(0, CHROM_LEN - 50_000, n)
    end = start + rng.integers(1_000, 50_000, n)
    strand = np.where(rng.random(n) < 0.5, "+", "-")
    gid = np.array([f"G{i}" for i in range(n)], object)
    tid = np.array([f"T{i}" for i in range(n)], object)
    rows = []
    for feature, t in (("gene", None), ("transcript", tid), ("exon", tid)):
        rows.append(pd.DataFrame({"chrom": names[code], "feature": feature, "start": start, "end": end,
                                  "strand": strand, "gene_id": gid, "transcript_id": t, "gene_name": gid}))
    return Genes.from_frame(pd.concat(rows, ignore_index=True), one_based=False, genome=g)


def real_tables():
    """(CREs, loops, genes) of GB_BENCH_REAL, each None when its file is missing."""
    root = Path(REAL)
    g = Genome()
    cre = loops = genes = None
    if (root / "peaksA.npz").exists():
        d = np.load(root / "peaksA.npz")
        codes = d["codes"].astype(np.int32)
        g = Genome([f"chr{i + 1}" for i in range(int(codes.max()) + 1)])
        cre = Loci(codes, d["starts"], d["ends"], genome=g, on_duplicate="first").sort()
    if (root / "loops.npz").exists():
        import pandas as pd
        d = np.load(root / "loops.npz")
        names = np.asarray(g.names, object)
        df = pd.DataFrame({"chrom1": names[d["codes1"]], "start1": d["starts1"], "end1": d["ends1"],
                           "chrom2": names[d["codes2"]], "start2": d["starts2"], "end2": d["ends2"]})
        loops = Pairs.from_frame(df, genome=g, on_duplicate="first")
    if (root / "genes.gtf").exists():
        genes = Genes.make(str(root / "genes.gtf"), genome=g)
    return cre, loops, genes


def run(rec, source: str, cre: Loci, loops: Pairs, genes, parts):
    A = Architecture.make(cre, loops, verbose=False)
    A.ep["w"] = np.random.default_rng(SEED + 3).random(A.n_links)
    size = dict(source=source, cres=len(cre), loops=len(loops), edges=A.n_links)
    if "make" in parts:
        t = timeit(lambda: Architecture.make(cre, loops, verbose=False), repeat=3, warmup=1)
        rec.add(part="make", **size, anchors=len(loops.anchors), seconds=t["median"], runs=t["runs"])
    if "near" in parts:
        rng = np.random.default_rng(SEED + 4)
        names, k = cre.genome.names, 2_000
        used = np.flatnonzero(np.bincount(cre.codes, minlength=len(names)))
        code = rng.choice(used, k)
        start = rng.integers(0, CHROM_LEN - 5_000, k)
        regions = [f"{names[c]}:{s}-{s + 5_000}" for c, s in zip(code, start)]
        A.near(regions[0])                                          # the kept layers are built once
        for mode in ("overlap", "center"):
            t = timeit(lambda: [A.near(x, mode=mode) for x in regions], repeat=5, warmup=1)
            rec.add(part="near", **size, mode=mode, queries=k, seconds=t["median"],
                    microseconds_per_query=t["median"] / k * 1e6, runs=t["runs"])
    if "links" in parts and genes is not None:
        t = timeit(lambda: A.gene_links(genes), repeat=3, warmup=1)
        rec.add(part="links", **size, genes=len(genes), rows=len(A.gene_links(genes)), seconds=t["median"],
                runs=t["runs"])
    if "union" in parts:
        n = len(loops)
        P1, P2 = loops.take(slice(0, n // 2 + n // 8)), loops.take(slice(n // 2 - n // 8, n))
        A1 = Architecture.make(cre, P1, verbose=False)
        A2 = Architecture.make(cre, P2, verbose=False)
        t = timeit(lambda: A1 | A2, repeat=5, warmup=1)
        rec.add(part="union", **size, edges1=A1.n_links, edges2=A2.n_links, union=(A1 | A2).n_links,
                seconds=t["median"], runs=t["runs"])


if __name__ == "__main__":
    parts = sys.argv[1:] or ["make", "near", "links", "union"]
    rec = Recorder("architecture_api")
    g = genome()
    print("== synthetic", flush=True)
    run(rec, "synthetic", synthetic_cres(1_000_000, g), synthetic_loops(200_000, g), synthetic_genes(20_000, g),
        parts)
    if REAL:
        cre, loops, genes = real_tables()
        if cre is not None and loops is not None:
            print("== real", flush=True)
            run(rec, "real", cre, loops, genes, parts)
    rec.save(seed=SEED)

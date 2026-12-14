#!/usr/bin/env python3
"""The interval methods of ``Loci``, timed through the public API.

``benchmarks/bench_intervals.py`` times the kernels on raw columns; this script times what a
user calls, so it includes the naming check, the re-coding of a table on another Assembly and
what each table keeps between calls.

Parts:
  build    the constructor on 1M rows in genome order and shuffled (the one-interval-one-row
           check), ``sort``, ``merge``, a mask ``take``, ``slop`` and ``uid``
  pairs    ``overlap_pairs`` / ``overlap_any`` / ``count_overlaps`` / ``nearest`` for the real
           tables of GB_BENCH_REAL (.npz files with codes, starts, ends): the first call (what
           the tables keep is built) and a later call, with both tables on one Assembly and with
           each on its own Assembly
  windows  ``overlap_rows`` for single regions on 1M peaks: a 5 kb and a 600 kb window, given
           as a ``Locus`` and as a region string

``targets`` holds the seconds measured with the kernels on kept forms (bench_intervals.py).
"""
from __future__ import annotations

import os
import sys
from pathlib import Path

import numpy as np

from common import Recorder, timeit

from genomeblocks import Assembly, Loci, Locus

REAL = os.environ.get("GB_BENCH_REAL")
RNG = np.random.default_rng(11)
TARGETS = {"peaksA x peaksB": 0.184, "peaksA x transcripts": 0.123, "peaksA x fragments": 0.126,
           "atlas_query x atlas": 0.029}


def assembly(n_chroms: int) -> Assembly:
    return Assembly([f"chr{i + 1}" for i in range(n_chroms)])


def table(name: str, a: Assembly | None = None) -> Loci:
    """A real table as a Loci in genome order (repeated intervals kept once)."""
    d = np.load(Path(REAL) / f"{name}.npz")
    codes = d["codes"].astype(np.int32)
    a = a if a is not None else assembly(int(codes.max()) + 1)
    return Loci(codes, d["starts"], d["ends"], assembly=a, on_duplicate="first").sort()


def fresh(L: Loci) -> Loci:
    """The same rows with nothing kept."""
    return Loci._new(L.assembly, L.codes, L.starts, L.ends, L.strands, is_sorted=True)


def build(rec):
    A = table("peaksA")
    n = len(A)
    codes, starts, ends = (np.array(x) for x in (A.codes, A.starts, A.ends))
    o = RNG.permutation(n)
    sc, ss, se = codes[o], starts[o], ends[o]
    a = A.assembly
    cases = {
        "Loci(...) in genome order": lambda: Loci(codes, starts, ends, assembly=a),
        "Loci(...) shuffled": lambda: Loci(sc, ss, se, assembly=a),
        "sort() of shuffled rows, nothing kept": lambda: Loci._new(a, *map(_ro, (sc, ss, se)), _ro(np.zeros(n, np.int8))).sort(),
        "merge(), nothing kept": lambda: fresh(A).merge(),
        "take(mask of half the rows)": lambda: A.take(MASK),
        "slop(500)": lambda: A.slop(500),
        "uid": lambda: fresh(A).uid,
    }
    global MASK
    MASK = RNG.random(n) < 0.5
    for case, fn in cases.items():
        t = timeit(fn, repeat=5, warmup=1)
        rec.add(part="build", case=case, rows=n, seconds=t["median"], runs=t["runs"])


def _ro(a):
    a = np.array(a)
    a.flags.writeable = False
    return a


def pairs(rec):
    for qn, rn in (("peaksA", "peaksB"), ("peaksA", "transcripts"), ("peaksA", "fragments"),
                   ("atlas_query", "atlas")):
        case = f"{qn} x {rn}"
        for assemblies in ("one Assembly", "two Assemblies"):
            Q = table(qn)
            R = table(rn, Q.assembly if assemblies == "one Assembly" else None)
            for method in ("overlap_pairs", "overlap_any", "count_overlaps", "nearest"):
                first = timeit(lambda: getattr(fresh(Q), method)(fresh(R)), repeat=3, warmup=1)
                getattr(Q, method)(R)
                later = timeit(lambda: getattr(Q, method)(R), repeat=5, warmup=0)
                out = getattr(Q, method)(R)
                size = len(out[0]) if method == "overlap_pairs" else int(np.count_nonzero(out[0] if method == "nearest" else out))
                rec.add(part="pairs", case=case, assemblies=assemblies, method=method, n=len(Q), m=len(R), result=size,
                        first_call=first["median"], seconds=later["median"], runs=later["runs"],
                        target=TARGETS.get(case) if method == "overlap_pairs" else None)


def windows(rec):
    A = table("peaksA")
    names = A.assembly.names
    sizes = np.zeros(len(names), np.int64)
    np.maximum.at(sizes, A.codes, A.ends)
    busy = np.flatnonzero(np.bincount(A.codes, minlength=len(names)) > 1000)
    A.overlap_rows(f"{names[busy[0]]}:0-10")                      # layers are built once
    for width in (5_000, 600_000):
        k = 2_000
        code = RNG.choice(busy, k)
        start = (RNG.random(k) * np.maximum(sizes[code] - width, 1)).astype(np.int64)
        loci = [Locus(names[c], int(s), int(s) + width) for c, s in zip(code, start)]
        text = [f"{l.chrom}:{l.start}-{l.end}" for l in loci]
        for form, regions in (("Locus", loci), ("region string", text)):
            t = timeit(lambda: [A.overlap_rows(x) for x in regions], repeat=5, warmup=1)
            rec.add(part="windows", case=f"{width:,} bp window as a {form}", rows=len(A), queries=k,
                    seconds=t["median"], microseconds_per_query=t["median"] / k * 1e6, runs=t["runs"])


if __name__ == "__main__":
    if not REAL:
        sys.exit("GB_BENCH_REAL is not set: this benchmark reads the real tables (peaksA.npz, ...)")
    parts = sys.argv[1:] or ["build", "pairs", "windows"]
    rec = Recorder("loci_api")
    for part in parts:
        print(f"== {part}", flush=True)
        {"build": build, "pairs": pairs, "windows": windows}[part](rec)
    rec.save(targets=TARGETS)

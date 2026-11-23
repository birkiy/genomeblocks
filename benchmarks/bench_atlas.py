#!/usr/bin/env python3
"""Atlas (GIGGLE) enrichment: one layered interval index vs per-track loops and GIGGLE.

Index: 500 peak files (median 12k peaks; 7.4M peaks total) held as their exact
intervals, per chromosome in four layers plus a remainder. Query: 20k peaks.

Parts:
  build     Atlas.make: time, index bytes vs BED bytes, at 1 and 3 workers
  query     Atlas.giggle() time vs number of tracks, against
              - GIGGLE (C, on-disk index; part "giggle")
              - per-track overlap_any loop (one Loci per track, layers kept)
              - pyranges overlap() per track (vectorised join)
              - bedtools intersect -C (all files in one call)
  giggle    GIGGLE index + search at each collection size, and its agreement with
            exact interval counts and with Atlas.giggle at full size
  load      Atlas.load of the saved index, and a fresh interpreter that loads and queries
  enrich    Atlas.enrich(n=10, 100) cost per iteration

``GB_BENCH_TRACKS=10,50`` sets the collection sizes (default 10, 50, 100, 250, 500);
the atlas is built from as many tracks as the largest size.
"""
from __future__ import annotations

import glob
import os
import subprocess
import sys
import time
from pathlib import Path

import numpy as np

from common import DATA, Recorder, timeit

from genomeblocks import Atlas, Loci

T_SWEEP = [int(x) for x in os.environ.get("GB_BENCH_TRACKS", "10,50,100,250,500").split(",")]
TRACKS = sorted(glob.glob(str(DATA / "atlas" / "track_*.bed")))[:max(T_SWEEP)]
QUERY = str(DATA / "atlas_query.bed")
CS = str(DATA / "hg38.chrom.sizes")
INDEX = DATA / "atlas_index"


def read(path) -> Loci:
    return Loci.make(str(path), on_duplicate="first")


def exact_counts(Q: Loci, tracks: list) -> np.ndarray:
    """#query intervals overlapping each track (one vectorised overlap per track)."""
    out = np.zeros(len(tracks), np.int64)
    for j, t in enumerate(tracks):
        out[j] = int(Q.overlap_any(t).sum())
    return out


def index_bytes(a: Atlas) -> int:
    return int(sum(d[c].nbytes for d in (a.starts, a.ends, a.track_ids, a.layer_offsets) for c in d))


def part_build(rec):
    print("\n== build ==")
    bed_bytes = sum(os.path.getsize(p) for p in TRACKS)
    n_peaks = sum(sum(1 for _ in open(p)) for p in TRACKS)
    for w in (1, 3):
        t0 = time.perf_counter()
        a = Atlas.make(TRACKS, chrom_sizes=CS, workers=w)
        dt = time.perf_counter() - t0
        rec.add(part="build", workers=w, seconds=dt, n_intervals=int(np.sum(a.track_n_intervals)),
                index_bytes=index_bytes(a), bed_bytes=int(bed_bytes), n_peaks=int(n_peaks),
                n_tracks=len(TRACKS))
        if w == 3:
            a.save(str(INDEX))


def part_query(rec):
    import pyranges as pr
    print("\n== query vs #tracks ==")
    A = Atlas.load(str(INDEX))
    Q = read(QUERY)
    loci_tracks = [read(p) for p in TRACKS]
    gq = pr.read_bed(QUERY)
    for T in T_SWEEP:
        a = A.subset(A.track_names[:T])
        tq = timeit(lambda: a.giggle(Q), repeat=5)
        rec.add(part="query", engine="Atlas.giggle (incl. Fisher + DataFrame)",
                n_tracks=T, seconds=tq["median"], runs=tq["runs"])
        (qc, qs, qe), _ = a._rows(Q, "query")
        tq = timeit(lambda: a._pair_counts(qc, qs, qe), repeat=5)
        rec.add(part="query", engine="Atlas pair count only", n_tracks=T,
                seconds=tq["median"], runs=tq["runs"])
        rep = 3 if T <= 100 else 1
        tq = timeit(lambda: exact_counts(Q, loci_tracks[:T]), repeat=rep,
                    warmup=1 if T <= 100 else 0)
        rec.add(part="query", engine="per-track overlap_any loop",
                n_tracks=T, seconds=tq["median"], runs=tq["runs"])
        # pyranges.count_overlaps fails under pandas 3 (pyranges 0.1.4), so
        # count per track with the vectorised overlap() join instead
        grs = [pr.read_bed(p) for p in TRACKS[:T]]
        tq = timeit(lambda: [len(gq.overlap(g)) for g in grs], repeat=rep,
                    warmup=1 if T <= 100 else 0)
        rec.add(part="query", engine="pyranges overlap(), per track", n_tracks=T,
                seconds=tq["median"], runs=tq["runs"])
        if T <= 250:
            def _bt():
                p = subprocess.run(["bedtools", "intersect", "-C", "-a", QUERY,
                                    "-b", *TRACKS[:T]], capture_output=True)
                return len(p.stdout)
            tq = timeit(_bt, repeat=1, warmup=0)
            rec.add(part="query", engine="bedtools intersect -C (CLI)",
                    n_tracks=T, seconds=tq["median"], runs=tq["runs"])


GIGGLE = os.environ.get("GIGGLE", "giggle")


def _giggle_inputs():
    """bgzipped copies of the tracks + query (GIGGLE reads .bed.gz)."""
    gz = DATA / "atlas_gz"
    gz.mkdir(exist_ok=True)
    for p in TRACKS:
        out = gz / (Path(p).name + ".gz")
        if not out.exists():
            with open(out, "wb") as fh:
                subprocess.run(["bgzip", "-c", p], stdout=fh, check=True)
    q = DATA / "atlas_query.bed.gz"
    if not q.exists():
        with open(q, "wb") as fh:
            subprocess.run(["bgzip", "-c", QUERY], stdout=fh, check=True)
    return sorted(gz.glob("track_*.bed.gz"))[:len(TRACKS)], q


def _giggle_query(idx, q, cwd):
    out = subprocess.run([GIGGLE, "search", "-i", idx, "-q", str(q), "-s"], cwd=cwd,
                         capture_output=True, text=True, check=True).stdout
    rows = {}
    for line in out.splitlines():
        if line.startswith("#") or not line.strip():
            continue
        f = line.split("\t")
        rows[Path(f[0]).name.replace(".bed.gz", "")] = (int(f[2]), float(f[7]))
    return rows


def part_giggle(rec):
    """GIGGLE (Layer et al. 2018): build + search at each collection size."""
    import shutil
    from scipy.stats import spearmanr
    print("\n== GIGGLE ==")
    if shutil.which(GIGGLE) is None:
        print(f"  skipped: {GIGGLE!r} not found (build it from github.com/ryanlayer/giggle, set GIGGLE=)")
        return
    gz, q = _giggle_inputs()
    base = DATA / "giggle"
    base.mkdir(exist_ok=True)
    for T in T_SWEEP:
        tdir, idir = base / f"t{T}", f"i{T}"
        tdir.mkdir(exist_ok=True)
        for p in gz[:T]:
            link = tdir / p.name
            if not link.exists():
                link.symlink_to(p)
        build = ["bash", "-c", f'{GIGGLE} index -i "t{T}/*.gz" -o {idir} -f -s > /dev/null']
        tb = timeit(lambda: subprocess.run(build, cwd=base, check=True), repeat=1, warmup=0)
        size = sum(f.stat().st_size for f in (base / idir).rglob("*") if f.is_file())
        rec.add(part="giggle", kind="build", n_tracks=T, seconds=tb["median"], runs=tb["runs"],
                index_bytes=int(size))
        ts = timeit(lambda: _giggle_query(idir, q, base), repeat=5)
        rec.add(part="giggle", kind="query", engine="GIGGLE search -s (CLI)", n_tracks=T,
                seconds=ts["median"], runs=ts["runs"])
    # agreement at full size: GIGGLE vs exact interval counts and vs Atlas
    res = _giggle_query(f"i{T_SWEEP[-1]}", q, base)
    names = [Path(p).name.replace(".bed", "") for p in TRACKS]
    g_ov = np.array([res[n][0] for n in names])
    g_sc = np.array([res[n][1] for n in names])
    Q = read(QUERY)
    exact = exact_counts(Q, [read(p) for p in TRACKS])
    A = Atlas.load(str(INDEX))
    df = A.giggle(Q).set_index("name").loc[A.track_names]
    a_ov = df["n_overlaps"].to_numpy()
    a_sc = df["giggle_score"].to_numpy()
    top_g = set(np.argsort(-g_sc)[:25]); top_a = set(np.argsort(-a_sc)[:25])
    rec.add(part="giggle", kind="agreement", n_tracks=len(TRACKS),
            seconds=0.0, spearman_overlaps_vs_exact=float(spearmanr(g_ov, exact).statistic),
            overlaps_equal_atlas=bool(np.array_equal(g_ov, a_ov)),
            spearman_score_vs_atlas=float(spearmanr(g_sc, a_sc).statistic),
            top25_shared_with_atlas=len(top_g & top_a))


def part_load(rec):
    """Cold, one-shot use (like a CLI call): load the saved index, then query.

    GIGGLE's search is a CLI that opens its on-disk index each call, so this
    is the like-for-like comparison to it; ``query`` times a loaded Atlas.
    """
    print("\n== cold load + query ==")
    path = str(INDEX)
    t = timeit(lambda: Atlas.load(path), repeat=3)
    rec.add(part="load", kind="Atlas.load (directory)", n_tracks=len(TRACKS), seconds=t["median"],
            runs=t["runs"])
    code = ("from genomeblocks import Atlas, Loci; "
            f"Atlas.load({path!r}).giggle(Loci.make({QUERY!r}, on_duplicate='first'))")
    t = timeit(lambda: subprocess.run([sys.executable, "-W", "ignore", "-c", code], check=True),
               repeat=3)
    rec.add(part="load", kind="fresh python: import + load + giggle", n_tracks=len(TRACKS),
            seconds=t["median"], runs=t["runs"])


def part_enrich(rec):
    print("\n== enrich ==")
    A = Atlas.load(str(INDEX))
    Q = read(QUERY)
    for n in (10, 100):
        t = timeit(lambda: A.enrich(Q, n=n, seed=0), repeat=3)
        rec.add(part="enrich", n_iter=n, n_tracks=len(A), seconds=t["median"],
                runs=t["runs"], per_iter=t["median"] / n)


if __name__ == "__main__":
    parts = sys.argv[1:] or ["build", "query", "giggle", "load", "enrich"]
    rec = Recorder("atlas")
    for p in parts:
        globals()[f"part_{p}"](rec)
    rec.save(n_tracks=len(TRACKS), query=QUERY)

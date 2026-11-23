#!/usr/bin/env python3
"""Interval kernels (``genomeblocks._intervals``): pair listing, single windows, layers.

Parts:
  pairs    the eight synthetic pair-listing cases, each from the raw columns and with both
           forms built beforehand, in genome order and with both tables shuffled; the plan
           ``pair_plan`` takes; ruranges on the same tables (with and without its output sort)
           when it can be imported, else a brute-force check on a sample
  windows  single-window lookups on 1M benchmark peaks (5 kb and 600 kb windows)
  layers   20,000 rows against a big nested table, read through its layers
  real     with GB_BENCH_REAL naming a folder of .npz tables (codes, starts, ends): peaks x
           genes, peaks x transcripts, peaks x fragments, fragments x peaks, atlas_query x atlas
  choices  the measurements behind two implementation choices: scipy's private compiled passes
           against the public sparse classes, and bisecting in blocks against np.searchsorted
  lookups  count / any / nearest with forms kept, first call and later calls: 20,000 rows
           against the atlas table (GB_BENCH_REAL), against 7.7M synthetic peaks, and 1M peaks
           against 980k peaks + 20k TADs

Synthetic tables are drawn with a fixed seed. ``prototype`` holds the numbers measured with the
prototype of the kernels (seconds from the raw columns / with forms kept).
"""
from __future__ import annotations

import importlib
import os
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd

from common import DATA, Recorder, read_chromsizes

from genomeblocks import _intervals as K

SIZES = read_chromsizes()
NAMES = list(SIZES)
CLEN = np.array([SIZES[c] for c in NAMES], np.int64)
RNG = np.random.default_rng(7)
REAL = os.environ.get("GB_BENCH_REAL")
try:
    RR = importlib.import_module("ruranges.ruranges")
except ImportError:
    RR = None

PROTOTYPE = {                       # seconds: from the raw columns, with forms kept
    "1M x 1M benchmark peaks": (0.206, 0.184),
    "dense 1M x 5 kb vs 1M x 10 kb": (0.160, 0.128),
    "1M peaks x (980k peaks + 20k TADs)": (0.299, 0.280),
    "100k peaks x (1M peaks + one 100 Mb row)": (0.056, 0.047),
    "200k peaks x 124k gene bodies": (0.033, 0.031),
    "1M x 1M rows of 1 kb - 2.4 Mb": (0.668, 0.649),
    "150k CREs x 111k windows +-5 Mb": (0.499, 0.496),
    "10M x 10M short peaks": (2.96, 2.65),
    "1M peaks x GENCODE genes": (0.072, 0.059),
    "1M peaks x GENCODE transcripts": (0.142, 0.123),
    "1M peaks x 7.1M MboI fragments": (0.253, 0.126),
    "7.1M MboI fragments x 1M peaks": (0.351, 0.245),
    "atlas query 20k x atlas 7.7M": (None, 0.0287),
}


# ── tables ───────────────────────────────────────────────────────────────────

class Table:
    """Three columns in genome order (codes are ranks: uint32 for ruranges, int64 for the kernels)."""

    def __init__(self, codes, starts, ends, sort=True):
        codes, starts, ends = (np.asarray(codes).astype(np.uint32), np.asarray(starts, np.int64),
                               np.asarray(ends, np.int64))
        if sort:
            o = np.lexsort((ends, starts, codes))
            codes, starts, ends = codes[o], starts[o], ends[o]
        self.codes, self.starts, self.ends = codes, starts, ends

    def __len__(self):
        return len(self.starts)

    def cols(self):
        return self.codes, self.starts, self.ends

    def shuffled(self, rng):
        p = rng.permutation(len(self))
        return Table(self.codes[p], self.starts[p], self.ends[p], sort=False)

    def take(self, rows):
        return Table(self.codes[rows], self.starts[rows], self.ends[rows], sort=False)


def make(n, median, sigma, lo, hi):
    """n rows of log-normal widths, placed uniformly over the genome."""
    code = RNG.choice(len(NAMES), size=n, p=CLEN / CLEN.sum())
    w = np.clip(RNG.lognormal(np.log(median), sigma, n), lo, hi).astype(np.int64)
    s = (RNG.random(n) * (CLEN[code] - w)).astype(np.int64)
    return Table(code, s, s + w)


def fixed_width(n, width):
    code = RNG.choice(len(NAMES), size=n, p=CLEN / CLEN.sum())
    s = (RNG.random(n) * (CLEN[code] - width)).astype(np.int64)
    return Table(code, s, s + width)


def windows(n, r):
    """Windows of +-r around n points, clipped to the chromosome."""
    p = fixed_width(n, 1)
    return Table(p.codes, np.maximum(p.starts - r, 0), np.minimum(p.starts + r, CLEN[p.codes]))


def joined(*tables):
    return Table(np.concatenate([t.codes for t in tables]), np.concatenate([t.starts for t in tables]),
                 np.concatenate([t.ends for t in tables]))


def tads(n):
    code = RNG.choice(len(NAMES), size=n, p=CLEN / CLEN.sum())
    w = RNG.integers(200_000, 2_000_000, n)
    s = (RNG.random(n) * (CLEN[code] - w)).astype(np.int64)
    return Table(code, s, s + w)


def read_peaks(*paths):
    frames = [pd.read_csv(p, sep="\t", header=None, usecols=[0, 1, 2], names=["c", "s", "e"]) for p in paths]
    rank = {c: i for i, c in enumerate(sorted(set().union(*(set(f.c) for f in frames))))}
    return [Table(f.c.map(rank).to_numpy(), f.s.to_numpy(), f.e.to_numpy()) for f in frames]


def real(name):
    d = np.load(Path(REAL) / f"{name}.npz")
    return Table(d["codes"], d["starts"], d["ends"])


def synthetic():
    a, b = read_peaks(DATA / "peaks_A_1000000.bed", DATA / "peaks_B_1000000.bed")
    yield "1M x 1M benchmark peaks", a, b
    yield "dense 1M x 5 kb vs 1M x 10 kb", fixed_width(1_000_000, 5_000), fixed_width(1_000_000, 10_000)
    yield "1M peaks x (980k peaks + 20k TADs)", make(1_000_000, 400, 0.6, 100, 5_000), \
        joined(make(980_000, 400, 0.6, 100, 5_000), tads(20_000))
    yield "100k peaks x (1M peaks + one 100 Mb row)", make(100_000, 400, 0.6, 100, 5_000), \
        joined(make(1_000_000, 400, 0.6, 100, 5_000), Table([0], [1_000_000], [101_000_000]))
    yield "200k peaks x 124k gene bodies", make(200_000, 400, 0.6, 100, 5_000), \
        make(124_175, 20_000, 1.2, 1_000, 2_400_000)
    yield "1M x 1M rows of 1 kb - 2.4 Mb", make(1_000_000, 20_000, 1.2, 1_000, 2_400_000), \
        make(1_000_000, 20_000, 1.2, 1_000, 2_400_000)
    yield "150k CREs x 111k windows +-5 Mb", make(150_000, 500, 0.6, 150, 5_000), windows(111_391, 5_000_000)
    yield "10M x 10M short peaks", make(10_000_000, 400, 0.6, 100, 5_000), make(10_000_000, 400, 0.6, 100, 5_000)


# ── timing and checks ────────────────────────────────────────────────────────

def med(fn, reps=3, budget=30.0):
    """Median wall time of ``reps`` calls (fewer when a call takes longer than ``budget``)."""
    ts, out = [], None
    for _ in range(reps):
        t0 = time.perf_counter()
        out = fn()
        ts.append(time.perf_counter() - t0)
        if ts[-1] > budget:
            break
    return sorted(ts)[len(ts) // 2], out


def form(t):
    return K.IntervalForm.build(*t.cols())


def raw_pairs(q, r):
    return form(q).pairs(form(r))


def ruranges(q, r, sort):
    """The raw ruranges call (its own index arrays; the codes are already uint32): what is timed.
    ``same`` compares values, so its results need no conversion."""
    return RR.chromsweep_numpy_u32_i64(q.codes, q.starts, q.ends, r.codes, r.starts, r.ends, 0, "all", sort, False)


def same(x, y):
    return np.array_equal(x[0], y[0]) and np.array_equal(x[1], y[1])


def brute(q, r):
    i, j = np.nonzero((q.codes[:, None] == r.codes[None, :]) & (q.starts[:, None] < r.ends[None, :])
                      & (r.starts[None, :] < q.ends[:, None]))
    return i.astype(np.int64), j.astype(np.int64)


def sample_check(q, r, rng, k=2_000):
    """Pairs of a random sample of each table against brute force."""
    qs, rs = q.take(np.sort(rng.choice(len(q), min(k, len(q)), replace=False))), \
        r.take(np.sort(rng.choice(len(r), min(k, len(r)), replace=False)))
    return same(raw_pairs(qs, rs), brute(qs, rs))


def pair_case(rec, part, name, q, r):
    rng = np.random.default_rng(3)
    fq, fr = form(q), form(r)
    t_raw, got = med(lambda: raw_pairs(q, r))
    t_kept, got_kept = med(lambda: fq.pairs(fr))
    ok = same(got, got_kept)
    qq, rr_ = q.shuffled(rng), r.shuffled(rng)
    fqq, frr = form(qq), form(rr_)
    t_raw_sh, got_sh = med(lambda: raw_pairs(qq, rr_))
    t_kept_sh, got_sh_kept = med(lambda: fqq.pairs(frr))
    ok &= same(got_sh, got_sh_kept)
    row = dict(part=part, case=name, plan=K.pair_plan(fq, fr), plan_shuffled=K.pair_plan(fqq, frr),
               rows=(len(q), len(r)), pairs=len(got[0]), seconds=t_raw, kept=t_kept,
               shuffled=t_raw_sh, shuffled_kept=t_kept_sh)
    if RR is not None:
        t_rr, ref = med(lambda: ruranges(q, r, True))
        t_rr0, ref0 = med(lambda: ruranges(q, r, False))
        t_rr_sh, ref_sh = med(lambda: ruranges(qq, rr_, True))
        ok &= same(got, ref) and same(got_sh, ref_sh)
        row.update(ruranges_sorted=t_rr, ruranges_no_sort=t_rr0, ruranges_no_sort_in_order=same(ref0, ref),
                   ruranges_shuffled=t_rr_sh, check="ruranges")
    else:
        ok &= sample_check(q, r, rng) and sample_check(qq, rr_, rng)
        row.update(check="brute force on a sample")
    if name in PROTOTYPE:
        row.update(prototype=PROTOTYPE[name])
    row.update(identical=bool(ok))
    rec.add(**row)


# ── parts ────────────────────────────────────────────────────────────────────

def part_pairs(rec):
    for name, q, r in synthetic():
        pair_case(rec, "pairs", name, q, r)


def part_windows(rec):
    (peaks,) = read_peaks(DATA / "peaks_A_1000000.bed")
    f = form(peaks)
    t0 = time.perf_counter()
    lay = f.layers
    t_build = time.perf_counter() - t0
    rng = np.random.default_rng(5)
    for width in (5_000, 600_000):
        rows = rng.integers(0, len(peaks), 1_000)
        wins = [(int(c), int(s), int(s) + width) for c, s in
                zip(peaks.codes[rows], np.maximum(peaks.starts[rows] - width // 2, 0))]
        ts = []
        for w in wins:
            t0 = time.perf_counter()
            f.window(*w)
            ts.append(time.perf_counter() - t0)
        ts = np.sort(ts) * 1e6
        ok = all(np.array_equal(f.window(c, s, e), np.flatnonzero((peaks.codes == c) & (peaks.starts < e)
                                                                    & (s < peaks.ends))) for c, s, e in wins[:50])
        rec.add(part="windows", case=f"window {width:,} bp on 1M peaks", layers=len(lay.ranks), rest=len(lay.rest),
                layer_build_s=t_build, median_us=float(ts[len(ts) // 2]), p99_us=float(ts[int(len(ts) * 0.99)]),
                prototype_us={5_000: 9.0, 600_000: 16.5}[width], identical=ok)


def layer_case(rec, part, name, q, big):
    fq, fb = form(q), form(big)
    t0 = time.perf_counter()
    lay = fb.layers
    t_build = time.perf_counter() - t0
    t_kept, got = med(lambda: fq.pairs(fb), reps=7)
    row = dict(part=part, case=name, plan=K.pair_plan(fq, fb), rows=(len(q), len(big)), pairs=len(got[0]),
               seconds=t_kept, layers=len(lay.ranks), rest=len(lay.rest), layer_build_s=t_build)
    if RR is not None:
        t_rr, ref = med(lambda: ruranges(q, big, False))
        row.update(ruranges_no_sort=t_rr, identical=same(got, ruranges(q, big, True)), check="ruranges")
    else:
        row.update(identical=bool(sample_check(q, big, np.random.default_rng(3))), check="brute force on a sample")
    if name in PROTOTYPE:
        row.update(prototype=PROTOTYPE[name][1])
    rec.add(**row)


def part_layers(rec):
    big = joined(*(make(15_400, 400, 0.6, 100, 5_000) for _ in range(500)))
    layer_case(rec, "layers", "20k peaks x 7.7M peaks of 500 tracks (synthetic)", make(20_000, 400, 0.6, 100, 5_000), big)


def lookup_case(rec, name, q, r):
    """Each method on fresh forms: the first call (which builds what the form keeps for it) and
    the median of 5 later calls."""
    for op in ("count", "any", "nearest"):
        fq, fr = form(q), form(r)
        t0 = time.perf_counter()
        getattr(fq, op)(fr)
        first = time.perf_counter() - t0
        later, _ = med(lambda: getattr(fq, op)(fr), reps=5)
        rec.add(part="lookups", case=name, op=op, rows=(len(q), len(r)), nested=fr.nested, seconds=later,
                first_call=first)


def part_lookups(rec):
    if REAL:
        lookup_case(rec, "atlas query 20k x atlas 7.7M", real("atlas_query"), real("atlas"))
    big = joined(*(make(15_400, 400, 0.6, 100, 5_000) for _ in range(500)))
    lookup_case(rec, "20k peaks x 7.7M peaks of 500 tracks (synthetic)", make(20_000, 400, 0.6, 100, 5_000), big)
    lookup_case(rec, "1M peaks x (980k peaks + 20k TADs)", make(1_000_000, 400, 0.6, 100, 5_000),
                joined(make(980_000, 400, 0.6, 100, 5_000), tads(20_000)))


def part_real(rec):
    if not REAL:
        print("GB_BENCH_REAL is not set: no real tables")
        return
    peaks, genes, tx, frags = real("peaksA"), real("genes"), real("transcripts"), real("fragments")
    pair_case(rec, "real", "1M peaks x GENCODE genes", peaks, genes)
    pair_case(rec, "real", "1M peaks x GENCODE transcripts", peaks, tx)
    pair_case(rec, "real", "1M peaks x 7.1M MboI fragments", peaks, frags)
    pair_case(rec, "real", "7.1M MboI fragments x 1M peaks", frags, peaks)
    layer_case(rec, "real", "atlas query 20k x atlas 7.7M", real("atlas_query"), real("atlas"))


def _tocsc_private(n_row, n_col, ptr, idx, data):
    from scipy.sparse import _sparsetools
    bp, bi, bx = np.empty(n_col + 1, ptr.dtype), np.empty(len(idx), ptr.dtype), np.empty(len(idx), data.dtype)
    _sparsetools.csr_tocsc(n_row, n_col, ptr, idx, data, bp, bi, bx)
    return bp, bi, bx


def _plus_private(n_row, n_col, p1, i1, x1, p2, i2, x2):
    from scipy.sparse import _sparsetools
    k = len(i1) + len(i2)
    cp, ci, cx = np.empty(n_row + 1, p1.dtype), np.empty(k, p1.dtype), np.empty(k, x1.dtype)
    _sparsetools.csr_plus_csr(n_row, n_col, p1, i1, x1, p2, i2, x2, cp, ci, cx)
    return cp, ci


def part_choices(rec):
    """scipy's public sparse classes (what the module uses) against its private compiled functions,
    on every case whose plan runs a counting pass, timed in alternation (9 rounds, medians); the
    module's block bisect against np.searchsorted."""
    cases = list(synthetic())
    if REAL:
        peaks = real("peaksA")
        cases += [("1M peaks x GENCODE transcripts", peaks, real("transcripts")),
                  ("7.1M MboI fragments x 1M peaks", real("fragments"), peaks)]
    public = K._tocsc, K._plus
    for name, q, r in cases:
        fq, fr = form(q), form(r)
        plan = K.pair_plan(fq, fr)
        if plan.startswith("runs on other") or plan.startswith("layers"):
            continue
        ref = fq.pairs(fr)
        t_pub, t_priv, ok = [], [], True
        for _ in range(9):
            t, got = med(lambda: fq.pairs(fr), reps=1)
            t_pub.append(t)
            K._tocsc, K._plus = _tocsc_private, _plus_private
            try:
                t, got_priv = med(lambda: fq.pairs(fr), reps=1)
            finally:
                K._tocsc, K._plus = public
            t_priv.append(t)
            ok &= same(got, ref) and same(got_priv, ref)
        t_pub, t_priv = float(np.median(t_pub)), float(np.median(t_priv))
        rec.add(part="choices", case=f"scipy passes: {name}", plan=plan, seconds=t_pub, private_functions=t_priv,
                public_over_private=t_pub / t_priv, identical=bool(ok))
        if name.startswith("10M"):
            for hay, needles, label in ((fr.gs, fq.gs, "starts in starts"), (fr.gs, fq.ge, "ends in starts")):
                t_bl, a = med(lambda: K._rank(hay, needles, "left"), reps=5)
                t_np, b = med(lambda: np.searchsorted(hay, needles, "left"), reps=5)
                rec.add(part="choices", case=f"bisect 10M needles in start order, {label}", seconds=t_bl,
                        searchsorted=t_np, identical=bool(np.array_equal(a, b)))


PARTS = {"pairs": part_pairs, "windows": part_windows, "layers": part_layers, "real": part_real,
         "choices": part_choices, "lookups": part_lookups}

if __name__ == "__main__":
    parts = sys.argv[1:] or list(PARTS)
    rec = Recorder("intervals")
    for p in parts:
        PARTS[p](rec)
    rec.save(ruranges=RR is not None, real_tables=bool(REAL))

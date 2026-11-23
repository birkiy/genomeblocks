#!/usr/bin/env python3
"""GIGGLE enrichment: Atlas.giggle against the GIGGLE program (github.com/ryanlayer/giggle, search -s).

  rules  small hand-written files, one query interval per case, that isolate each counting rule:
         a shared base, intervals that touch without sharing a base, zero-length intervals, a repeated
         interval, a chromosome outside the genome and a query written without the "chr" prefix; plus an
         empty track file after the first one in GIGGLE's file order. GIGGLE's overlap count and genomeblocks'
         n_overlaps per case, and each side's n_track.
  real   GB_VALIDATE_GIGGLE=samples.tsv, one row per comparison with the columns name, tracks (a folder of
         sorted, bgzipped BED files, prepared as GIGGLE's scripts/sort_bed does: LC_ALL=C sort -k1,1
         -k2,2n -k3,3n | bgzip), query (a sorted, bgzipped BED file), chrom_sizes, and an optional meta
         (a header-less TSV: id, antigen, class, cell_line). Rows sharing a tracks folder share one GIGGLE
         index and one Atlas. Track names are the file names up to the first dot.

GIGGLE (the binary) is taken from $GIGGLE (default: giggle on PATH); $GIGGLE_COMMIT is recorded with it.
GIGGLE runs as ``giggle index -i "<tracks>/*.bed.gz" -o <index> -f -s`` and
``giggle search -i <index> -q <query> -s -g <genome size>``, with the genome size genomeblocks uses (the sum
of chrom_sizes). genomeblocks runs ``Atlas.make(files, chrom_sizes=...)`` and ``Atlas.giggle(Loci.make(query))``
(two-sided; ``alternative="less"`` / ``"greater"`` for GIGGLE's left / right tails).

Compared per track: n_track, the overlap count, the odds ratio, the three Fisher p-values and the score;
the statistics on the tracks whose 2 x 2 table is the same on both sides. Every count difference is traced
with an independent count made here from the same files: pairs under the closed-interval rule on every
chromosome (what GIGGLE's index answers: [start, end] with end inclusive) and under the half-open rule on the
chromosomes of chrom_sizes (what genomeblocks counts). A second comparison feeds GIGGLE's own table (its
overlap count, the query and track sizes and mean lengths over every row of the files) to genomeblocks'
statistics, which isolates the arithmetic. Tracks whose observed table has a probability below 1e-200 are
flagged: GIGGLE raises that probability to 1e-200 before summing the tails (src/kfunc.c), so its p-value
stops near 1e-200 and its score saturates. An empty track file is listed: GIGGLE's sorted bulk index
(giggle_bulk_insert_prime_pqs, src/giggle_index.c) ignores the failed first read and indexes one phantom
interval for it. No path is stored in the results.
"""
from __future__ import annotations

import hashlib
import os
import re
import shutil
import subprocess
import sys
import time
import warnings
from pathlib import Path

import numpy as np

from common import DATA, Recorder, timeit, tool

from genomeblocks import Atlas, Loci, stats

GIGGLE = os.environ.get("GIGGLE", "giggle")
REAL = os.environ.get("GB_VALIDATE_GIGGLE")
WORK = DATA / "giggle_validate"
TOP = 20


# ---- GIGGLE ---------------------------------------------------------------------------------------

def giggle_version() -> str:
    out = subprocess.run([GIGGLE], capture_output=True, text=True)
    m = re.search(r"v[0-9][0-9.]*", out.stdout + out.stderr)
    return m.group(0) if m else "unknown"


def giggle_index(folder: Path, idx: Path) -> float:
    """Index ``folder``/*.bed.gz into ``idx``. GIGGLE (src/index.c) wants the input folder and the
    index under one parent, compared as absolute paths, so the tracks are hard-linked (or copied)
    into a folder next to the index."""
    if idx.exists():
        shutil.rmtree(idx)
    link = idx.parent / f"{idx.name}.tracks"
    if link.exists():
        shutil.rmtree(link)
    link.mkdir(parents=True)
    for p in Path(folder).glob("*.bed.gz"):
        try:
            os.link(p, link / p.name)
        except OSError:
            shutil.copyfile(p, link / p.name)
    t0 = time.perf_counter()
    subprocess.run([GIGGLE, "index", "-i", f"{link.resolve()}/*.bed.gz", "-o", str(idx.resolve()), "-f", "-s"],
                   check=True, stdout=subprocess.DEVNULL)
    return time.perf_counter() - t0


def giggle_search(idx: Path, query: Path, genome_size: int) -> dict:
    """{track name: (file_size, overlaps, odds_ratio, two, left, right, combo)} as GIGGLE prints them."""
    out = subprocess.run([GIGGLE, "search", "-i", idx.name, "-q", str(Path(query).resolve()), "-s",
                          "-g", str(genome_size)], cwd=idx.parent, capture_output=True, text=True, check=True).stdout
    rows = {}
    for line in out.splitlines():
        if line.startswith("#") or not line.strip():
            continue
        f = line.rstrip("\t").split("\t")
        rows[Path(f[0]).name.split(".")[0]] = (int(f[1]), int(f[2]), *map(float, f[3:8]))
    return rows


def bgzip(src: Path, dst: Path):
    with open(dst, "wb") as fh:
        subprocess.run([tool("bgzip"), "-c", str(src)], stdout=fh, check=True)


# ---- independent counts ---------------------------------------------------------------------------

def read_bed(path) -> dict:
    """{chrom: (starts, ends)} of every row, as int64; {} for a file without rows."""
    import gzip
    import polars as pl
    with (gzip.open if str(path).endswith(".gz") else open)(path, "rb") as fh:
        if not fh.read(1):
            return {}
    df = pl.read_csv(path, has_header=False, separator="\t", columns=[0, 1, 2],
                     new_columns=["c", "s", "e"], schema_overrides={"c": pl.Utf8, "s": pl.Int64, "e": pl.Int64})
    return {k[0]: (g["s"].to_numpy(), g["e"].to_numpy()) for k, g in df.group_by("c")}


def pair_counts(track: dict, query: dict, chroms=None) -> tuple[int, int]:
    """(closed-rule pairs, half-open pairs) of positive-length intervals, on ``chroms`` (default: all).

    closed [s, e]:   #(ts <= qe) - #(te < qs)     half-open [s, e):   #(ts < qe) - #(te <= qs)
    """
    closed = half = 0
    for c, (qs, qe) in query.items():
        if c not in track or (chroms is not None and c not in chroms):
            continue
        ts, te = (np.sort(a) for a in track[c])
        closed += int((np.searchsorted(ts, qe, "right") - np.searchsorted(te, qs, "left")).sum())
        half += int((np.searchsorted(ts, qe, "left") - np.searchsorted(te, qs, "right")).sum())
    return closed, half


def touching_example(track: dict, query: dict, chroms, name) -> dict | None:
    """One (query interval, track interval) pair that touches without a shared base."""
    for c, (qs, qe) in query.items():
        if c not in track or c not in chroms:
            continue
        ts, te = track[c]
        for a, b in zip(qs.tolist(), qe.tolist()):
            hit = (ts == b) | (te == a)
            if hit.any():
                k = int(np.flatnonzero(hit)[0])
                return dict(track=name, query=f"{c}:{a}-{b}", track_interval=f"{c}:{int(ts[k])}-{int(te[k])}")
    return None


def file_stats(track: dict, chroms) -> dict:
    n = sum(len(s) for s, _ in track.values())
    ln = sum(int((e - s).sum()) for s, e in track.values())
    n_g = sum(len(s) for c, (s, _) in track.items() if c in chroms)
    ln_g = sum(int((e - s).sum()) for c, (s, e) in track.items() if c in chroms)
    dup = sum(len(s) - len(np.unique(np.stack([s, e]), axis=1).T) for s, e in track.values())
    zero = sum(int((s == e).sum()) for s, e in track.values())
    return dict(n=n, mean=ln / n if n else float("nan"), n_genome=n_g, mean_genome=ln_g / n_g if n_g else float("nan"),
                duplicates=dup, zero_length=zero)


# ---- comparison helpers ---------------------------------------------------------------------------

def rel(a, b):
    a, b = np.asarray(a, float), np.asarray(b, float)
    den = np.maximum(np.abs(a), np.abs(b))
    with np.errstate(invalid="ignore", divide="ignore"):
        r = np.where(den > 0, np.abs(a - b) / den, 0.0)
    return np.where(np.isnan(a) & np.isnan(b), 0.0, r)


def worst(names, a, b, mask=None) -> dict:
    """largest relative and absolute difference (over ``mask``), with the track it occurs at."""
    a, b = np.asarray(a, float), np.asarray(b, float)
    m = np.ones(len(a), bool) if mask is None else np.asarray(mask)
    if not m.any():
        return dict(n=0)
    r, d = rel(a, b), np.abs(a - b)
    i = int(np.flatnonzero(m)[np.argmax(r[m])])
    return dict(n=int(m.sum()), max_rel=float(r[i]), max_abs=float(np.nanmax(d[m])), at=names[i],
                giggle=float(a[i]), genomeblocks=float(b[i]),
                n_rel_above_1e_9=int((r[m] > 1e-9).sum()), n_rel_above_1e_6=int((r[m] > 1e-6).sum()))


def _safe_subtract(a, b):
    """GIGGLE's safe_subtract (src/util.c): both arguments cast to uint32_t, the result to int."""
    a, b = np.asarray(a, np.int64) & 0xFFFFFFFF, np.asarray(b, np.int64) & 0xFFFFFFFF
    return np.where(a < b, 0, a - b).astype(np.uint32).astype(np.int32).astype(np.int64)


def giggle_table(n11, nq, nt, mt, mq, genome_size):
    """GIGGLE's 2 x 2 table (src/search.c), as int64 arrays; a mean of NaN (an empty file: 0 / 0)
    makes MAX(base, NaN) NaN, which the C cast turns into INT64_MIN on x86-64, as numpy's does."""
    n12 = _safe_subtract(nq, n11)
    n21 = _safe_subtract(nt, n11)
    base = n11 + n12 + n21
    y = genome_size / (mt + mq)
    with np.errstate(invalid="ignore"), warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        full = np.where(base > y, base, y).astype(np.int64)             # C: MAX(X, Y) then (long long)
    return n11, n12, n21, _safe_subtract(full, base)


def log10_point(n11, n12, n21, n22):
    from scipy.stats import hypergeom
    return hypergeom.logpmf(n11, n11 + n12 + n21 + n22, n11 + n21, n11 + n12) / np.log(10)


def spearman(a, b) -> float:
    from scipy.stats import spearmanr
    return float(spearmanr(a, b).statistic)


# ---- parts ----------------------------------------------------------------------------------------

RULE_TRACK = """chr1\t100\t200
chr1\t100\t200
chr1\t300\t300
chr1\t500\t600
chr2\t1000\t2000
chrUn_x\t10\t20
"""
RULE_CASES = [
    ("shared base (inside a repeated interval)", "chr1\t150\t160"),
    ("query starts where a repeated track interval ends", "chr1\t200\t250"),
    ("query ends where a track interval starts", "chr1\t450\t500"),
    ("zero-length query inside a repeated interval", "chr1\t150\t150"),
    ("zero-length query at a track start", "chr1\t500\t500"),
    ("query around a zero-length track interval", "chr1\t290\t310"),
    ("query starting at a zero-length track interval", "chr1\t300\t310"),
    ("query on a chromosome outside the genome", "chrUn_x\t0\t15"),
    ("query without the chr prefix", "2\t1500\t1600"),
]
RULE_SIZES = {"chr1": 10_000, "chr2": 10_000}


def part_rules(rec):
    """One track file (``rules``) and, after it in GIGGLE's file order, an empty one (``rules_empty``)."""
    print("\n== rules ==")
    d = WORK / "rules"
    if d.exists():
        shutil.rmtree(d)
    (d / "tracks").mkdir(parents=True)
    (d / "rules.bed").write_text(RULE_TRACK)
    (d / "rules_empty.bed").write_text("")
    for n in ("rules", "rules_empty"):
        bgzip(d / f"{n}.bed", d / "tracks" / f"{n}.bed.gz")
    giggle_index(d / "tracks", d / "index")
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        atlas = Atlas.make([str(d / "rules.bed"), str(d / "rules_empty.bed")], chrom_sizes=RULE_SIZES, workers=1)
    gsize = sum(RULE_SIZES.values())
    for i, (case, line) in enumerate(RULE_CASES):
        q = d / f"q{i}.bed"
        q.write_text(line + "\n")
        bgzip(q, d / f"q{i}.bed.gz")
        g = giggle_search(d / "index", d / f"q{i}.bed.gz", gsize)
        try:
            with warnings.catch_warnings(record=True) as w:
                warnings.simplefilter("always")
                r = atlas.giggle(Loci.make(str(q))).set_index("name")
            gb, gb_empty = int(r.loc["rules", "n_overlaps"]), int(r.loc["rules_empty", "n_overlaps"])
            note = "; ".join(str(x.message)[:120] for x in w)
        except ValueError as e:
            gb = gb_empty = None
            note = f"ValueError: {str(e)[:160]}"
        rec.add(part="rules", case=case, query=line.replace("\t", " "),
                giggle_overlaps=g["rules"][1], genomeblocks_overlaps=gb,
                giggle_n_track=g["rules"][0], genomeblocks_n_track=int(atlas.track_n_intervals[0]),
                empty_file_giggle_overlaps=g["rules_empty"][1], empty_file_genomeblocks_overlaps=gb_empty,
                empty_file_giggle_n_track=g["rules_empty"][0],
                empty_file_genomeblocks_n_track=int(atlas.track_n_intervals[1]), genomeblocks_note=note)


def _tracks_key(folder: str) -> str:
    return Path(folder).name + "-" + hashlib.sha1(folder.encode()).hexdigest()[:8]


def part_real(rec, meta_out):
    import pandas as pd
    print("\n== real ==")
    sheet = pd.read_table(REAL).fillna("")
    built = {}
    for s in sheet.itertuples():
        folder = Path(s.tracks)
        files = sorted(str(p) for p in folder.glob("*.bed.gz"))
        names = [Path(p).name.split(".")[0] for p in files]
        sizes = {l.split()[0]: int(l.split()[1]) for l in open(s.chrom_sizes) if l.strip()}
        chroms, gsize = set(sizes), sum(sizes.values())
        key = _tracks_key(str(folder))
        if key not in built:
            idx = WORK / key
            t_idx = giggle_index(folder, idx)
            t0 = time.perf_counter()
            atlas = Atlas.make(files, chrom_sizes=s.chrom_sizes, names=names)
            t_make = time.perf_counter() - t0
            raw = [read_bed(p) for p in files]
            fst = [file_stats(t, chroms) for t in raw]
            built[key] = (idx, atlas, raw, fst)
            rec.add(part="real", kind="build", tracks=s.name.split(",")[-1].strip(), n_tracks=len(files),
                    n_intervals=int(sum(f["n"] for f in fst)),
                    n_intervals_genome=int(sum(f["n_genome"] for f in fst)),
                    tracks_with_rows_outside_genome=int(sum(f["n"] > f["n_genome"] for f in fst)),
                    rows_outside_genome=int(sum(f["n"] - f["n_genome"] for f in fst)),
                    tracks_with_repeated_rows=int(sum(f["duplicates"] > 0 for f in fst)),
                    repeated_rows=int(sum(f["duplicates"] for f in fst)),
                    zero_length_rows=int(sum(f["zero_length"] for f in fst)),
                    giggle_index_seconds=t_idx, atlas_make_seconds=t_make, seconds=t_idx)
        idx, atlas, raw, fst = built[key]
        qraw = read_bed(s.query)
        qst = file_stats(qraw, chroms)

        g = giggle_search(idx, Path(s.query), gsize)
        tg = timeit(lambda: giggle_search(idx, Path(s.query), gsize), repeat=3, warmup=0)
        Q = Loci.make(s.query)
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            two = atlas.giggle(Q)
            tb = timeit(lambda: atlas.giggle(Q), repeat=3, warmup=1)
            less = atlas.giggle(Q, alternative="less").set_index("name")
            more = atlas.giggle(Q, alternative="greater").set_index("name")
        two = two.set_index("name").loc[names]
        G = np.array([g.get(n, (np.nan,) * 7) for n in names], float)
        g_nt, g_ov, g_or, g_two, g_left, g_right, g_combo = (G[:, i] for i in range(7))
        b_ov = two["n_overlaps"].to_numpy()
        b_or = two["odds_ratio"].to_numpy()
        b_two = two["p"].to_numpy()
        b_left = less.loc[names, "p"].to_numpy()
        b_right = more.loc[names, "p"].to_numpy()
        b_combo = two["giggle_score"].to_numpy()

        # independent counts on the same files
        closed_all, half_genome = np.zeros(len(names), np.int64), np.zeros(len(names), np.int64)
        for j, t in enumerate(raw):
            closed_all[j] = pair_counts(t, qraw)[0]
            half_genome[j] = pair_counts(t, qraw, chroms)[1]
        closed_genome = np.array([pair_counts(t, qraw, chroms)[0] for t in raw])
        same_ov = g_ov == b_ov
        diff = ~same_ov
        touching = closed_genome - half_genome          # pairs that touch without a shared base
        outside = closed_all - closed_genome            # pairs on chromosomes outside chrom_sizes

        # GIGGLE's own table through genomeblocks' statistics. GIGGLE's table is rebuilt from its printed
        # overlap count and file size and from the files (every row); a track whose printed file size is not
        # its row count (an empty file: GIGGLE indexes a phantom interval for it) is left out of that check.
        n_rows = np.array([f["n"] for f in fst])
        phantom = g_nt != n_rows
        mt = np.array([f["mean"] for f in fst])
        tab = giggle_table(g_ov.astype(np.int64), qst["n"], g_nt.astype(np.int64), mt, qst["mean"], gsize)
        own = {alt: stats.fisher(*tab, alternative=alt) for alt in ("two-sided", "less", "greater")}
        own_or = ((tab[0] + 1) / np.maximum(1, tab[1])) / ((tab[2] + 1) / (tab[3] + 1))
        own_l10 = own["two-sided"]["log10_p"].to_numpy()
        own_combo = np.log2(own_or) * (0.0 - own_l10)
        point = log10_point(*tab)
        floor = point < -200                            # GIGGLE's q < 1e-200 is raised to 1e-200
        nf, ok = ~floor, ~phantom
        # the same table on both sides: same pair count, same track size, same query rows and mean length
        same_q = qst["n"] == qst["n_genome"]
        same_tab = same_ov & (g_nt == two["n_track"].to_numpy()) & same_q
        with np.errstate(divide="ignore", invalid="ignore"):
            b_l10 = np.where(b_or != 1, -b_combo / np.log2(b_or), np.nan)   # genomeblocks' log10 p

        rg = np.argsort(-g_combo, kind="stable")[:TOP]
        rb = np.argsort(-b_combo, kind="stable")[:TOP]
        rg_nf = [j for j in np.argsort(-g_combo, kind="stable") if nf[j]][:TOP]
        rb_nf = [j for j in np.argsort(-b_combo, kind="stable") if nf[j]][:TOP]
        meta = {}
        if s.meta:
            m = pd.read_table(s.meta, header=None, usecols=[0, 1, 2, 3], names=["id", "antigen", "class", "cell"])
            meta = m.set_index("id").to_dict("index")
        lab = lambda j: " ".join(x for x in (names[j], str(meta.get(names[j], {}).get("antigen", "")),
                                             str(meta.get(names[j], {}).get("cell", ""))) if x)
        top = lambda order, sc: [dict(track=lab(j), score=float(sc[j])) for j in order]
        jt = int(np.argmax(touching > 0)) if (touching > 0).any() else None
        jf = int(np.argmax(np.where(same_tab, b_combo, -np.inf))) if same_tab.any() else int(np.argmax(b_combo))
        rec.add(
            part="real", kind="compare", sample=s.name, n_tracks=len(names),
            query_rows=qst["n"], query_rows_genome=qst["n_genome"],
            query_mean_len_giggle=qst["mean"], query_mean_len_genomeblocks=qst["mean_genome"],
            genome_size=gsize, giggle_version=giggle_version(), giggle_commit=os.environ.get("GIGGLE_COMMIT", ""),
            giggle_search_seconds=tg["median"], genomeblocks_giggle_seconds=tb["median"],
            seconds=tb["median"],
            tracks_missing_in_giggle_output=int(sum(n not in g for n in names)),
            empty_tracks=int((n_rows == 0).sum()),
            giggle_file_size_not_row_count=[dict(track=names[j], rows=int(n_rows[j]), giggle_file_size=int(g_nt[j]),
                                                 giggle_overlaps=int(g_ov[j])) for j in np.flatnonzero(phantom)],
            n_track_identical=int((g_nt == two["n_track"].to_numpy()).sum()),
            overlaps_identical=int(same_ov.sum()), overlaps_different=int(diff.sum()),
            overlaps_giggle_equals_closed_rule_all_chroms=int((g_ov == closed_all).sum()),
            overlaps_genomeblocks_equals_half_open_rule_genome=int((b_ov == half_genome).sum()),
            tracks_with_touching_pairs=int((touching > 0).sum()), touching_pairs=int(touching.sum()),
            touching_example=touching_example(raw[jt], qraw, chroms, names[jt]) if jt is not None else None,
            tracks_with_pairs_outside_genome=int((outside > 0).sum()), pairs_outside_genome=int(outside.sum()),
            different_explained_by_touching_or_outside=int((diff & (g_ov - b_ov == touching + outside)).sum()),
            different_explained_by_phantom_interval=int((diff & phantom & (b_ov == 0)).sum()),
            overlaps_max_abs_diff=int(np.abs(g_ov - b_ov).max()),
            # genomeblocks against GIGGLE, both on their own inputs
            tables_identical=int(same_tab.sum()),
            tables_identical_above_floor=int((same_tab & nf).sum()),
            odds_ratio_identical_tables=worst(names, g_or, b_or, same_tab),
            p_two_identical_tables_above_floor=worst(names, g_two, b_two, same_tab & nf),
            p_left_identical_tables_above_floor=worst(names, g_left, b_left, same_tab & nf),
            p_right_identical_tables_above_floor=worst(names, g_right, b_right, same_tab & nf),
            score_identical_tables_above_floor=worst(names, g_combo, b_combo, same_tab & nf),
            odds_ratio_all=worst(names, g_or, b_or), score_all=worst(names, g_combo, b_combo),
            # GIGGLE's floor of 1e-200 on the probability of the observed table
            tracks_at_giggle_floor=int(floor.sum()),
            giggle_p_two_min=float(g_two.min()), genomeblocks_p_two_min=float(b_two.min()),
            genomeblocks_log10_p_min=float(np.nanmin(b_l10)),
            giggle_score_max=float(g_combo.max()), genomeblocks_score_max=float(b_combo.max()),
            floor_example=dict(track=lab(jf), n11=int(tab[0][jf]), n12=int(tab[1][jf]), n21=int(tab[2][jf]),
                               n22=int(tab[3][jf]), log10_point_probability=float(point[jf]),
                               giggle_p_two=float(g_two[jf]), giggle_score=float(g_combo[jf]),
                               genomeblocks_log10_p=float(b_l10[jf]), genomeblocks_score=float(b_combo[jf]),
                               odds_ratio=float(b_or[jf])),
            spearman_score=spearman(g_combo, b_combo),
            spearman_score_above_floor=spearman(g_combo[nf], b_combo[nf]),
            spearman_score_identical_tables_above_floor=(spearman(g_combo[same_tab & nf], b_combo[same_tab & nf])
                                                         if (same_tab & nf).sum() > 2 else None),
            spearman_odds_ratio=spearman(g_or, b_or),
            top20_same_order=bool(np.array_equal(rg, rb)), top20_shared=len(set(rg) & set(rb)),
            top20_above_floor_same_order=bool(np.array_equal(rg_nf, rb_nf)),
            top20_above_floor_shared=len(set(rg_nf) & set(rb_nf)),
            top20_giggle=top(rg, g_combo), top20_genomeblocks=top(rb, b_combo),
            # GIGGLE's own table (its counts, its sizes and means over every row) through genomeblocks' statistics
            own_table_odds_ratio=worst(names, g_or, own_or, ok),
            own_table_p_two_above_floor=worst(names, g_two, own["two-sided"]["p"].to_numpy(), ok & nf),
            own_table_p_left_above_floor=worst(names, g_left, own["less"]["p"].to_numpy(), ok & nf),
            own_table_p_right_above_floor=worst(names, g_right, own["greater"]["p"].to_numpy(), ok & nf),
            own_table_score_above_floor=worst(names, g_combo, own_combo, ok & nf),
            own_table_score_at_floor=worst(names, g_combo, own_combo, ok & floor),
            examples_different=[dict(track=names[j], giggle=int(g_ov[j]), genomeblocks=int(b_ov[j]),
                                     touching=int(touching[j]), outside_genome=int(outside[j]))
                                for j in np.flatnonzero(diff)[:5]],
        )
        meta_out.setdefault("samples", []).append(s.name)


if __name__ == "__main__":
    parts = os.environ.get("GB_BENCH_PARTS", "rules,real").split(",")
    if shutil.which(GIGGLE) is None and not Path(GIGGLE).exists():
        sys.exit(f"GIGGLE not found ({GIGGLE!r}): build github.com/ryanlayer/giggle and set GIGGLE=")
    rec = Recorder("giggle")
    meta = {"giggle": giggle_version(), "giggle_commit": os.environ.get("GIGGLE_COMMIT", "")}
    if "rules" in parts:
        part_rules(rec)
    if "real" in parts and REAL:
        part_real(rec, meta)
    rec.save(**meta)

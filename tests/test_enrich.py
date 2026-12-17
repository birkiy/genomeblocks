"""genomeblocks.enrich: packed collections of interval sets and GIGGLE's enrichment table."""
from __future__ import annotations

import gzip

import numpy as np
import pandas as pd
import pytest
from scipy.stats import hypergeom

from genomeblocks import Loci
from genomeblocks.enrich import Collection, _giggle, enrich

CHROMS = ["chr1", "chr2", "chr10"]


def _random_rows(rng, n, span=20_000, max_len=600):
    c = rng.integers(0, len(CHROMS), n)
    s = rng.integers(0, span, n)
    e = s + rng.integers(1, max_len, n)
    return c, s, e


def _write_bed(path, c, s, e, gz=False):
    text = "".join(f"{CHROMS[a]}\t{b}\t{d}\tx\t0\t.\n" for a, b, d in zip(c, s, e))
    if gz:
        with gzip.open(path, "wt") as f:
            f.write(text)
    else:
        path.write_text(text)


def _random_sets(rng, tmp_path, k=9):
    """k peak files (some gzipped; repeats, nested rows, one long row, one empty file) and their rows."""
    rows = {}
    for i in range(k):
        n = 0 if i == 3 else int(rng.integers(5, 400))
        c, s, e = _random_rows(rng, n, max_len=int(rng.choice([50, 600, 3000])))
        if n:
            c, s, e = np.r_[c, c[:3], 0], np.r_[s, s[:3], 100], np.r_[e, e[:3], 15_000]   # repeats, a long row
        rows[f"set{i}"] = (c, s, e)
        _write_bed(tmp_path / f"set{i}.rep1.bed{'.gz' if i % 2 else ''}", c, s, e, gz=bool(i % 2))
    return rows


def _query(rng, n=300):
    c, s, e = _random_rows(rng, n, max_len=400)
    names = np.array(CHROMS, dtype=object)[c]
    return Loci.from_frame(pd.DataFrame({"chrom": names, "start": s, "end": e}), on_duplicate="first")


def _q_rows(q):
    return np.array([CHROMS.index(x) for x in q.chroms]), q.starts, q.ends


def _kt_fisher_two(n11, n12, n21, n22):
    """klib's kt_fisher_exact two-tailed p, loop for loop."""
    n1_, n_1, n = n11 + n12, n11 + n21, n11 + n12 + n21 + n22
    hi, lo = min(n_1, n1_), max(n1_ + n_1 - n, 0)
    if lo == hi:
        return 1.0
    pmf = lambda k: hypergeom.pmf(k, n, n_1, n1_)        # noqa: E731
    q = max(pmf(n11), 1e-200)
    left, i, p = 0.0, lo + 1, pmf(lo)
    while p < 0.99999999 * q and i <= hi:
        left, p, i = left + p, pmf(i), i + 1
    if p < 1.00000001 * q:
        left += p
    right, j, p = 0.0, hi - 1, pmf(hi)
    while p < 0.99999999 * q and j >= 0:
        right, p, j = right + p, pmf(j), j - 1
    if p < 1.00000001 * q:
        right += p
    return min(left + right, 1.0)


def _giggle_row(o, n_q, q_mean, n_s, s_mean, G):
    n11, n12, n21 = o, max(n_q - o, 0), max(n_s - o, 0)
    comp = q_mean + s_mean
    n22_full = int(max(n11 + n12 + n21, G / comp))
    n22 = max(n22_full - (n11 + n12 + n21), 0)
    ratio = ((n11 + 1) / max(1, n12)) / ((n21 + 1) / (n22 + 1))
    p = _kt_fisher_two(n11, n12, n21, n22)
    score = (0.0 if abs(ratio) < 1e-4 else np.log2(ratio)) * -np.log10(p)
    return ratio, p, score


@pytest.mark.parametrize("seed", [0, 1, 2, 3])
def test_enrich_matches_brute_force(tmp_path, seed):
    rng = np.random.default_rng(seed)
    rows = _random_sets(rng, tmp_path)
    C = Collection.read(tmp_path, pattern=r"^[^.]+", workers=1)
    q = _query(rng)
    qc, qs, qe = _q_rows(q)
    G = 5_000_000                                    # small genome: tables far from the 1e-200 floor too
    for count in ("rows", "giggle"):
        got = enrich(q, C, genome_size=G, count=count).set_index("name")
        assert sorted(got.index) == sorted(rows)
        assert list(got["score"]) == sorted(got["score"], reverse=True)
        for name, (c, s, e) in rows.items():
            same = qc[:, None] == c[None, :]
            if count == "rows":
                hit = same & (s[None, :] < qe[:, None]) & (qs[:, None] < e[None, :])
                o = int(hit.any(1).sum())
            else:                                    # every pair, both ends inside
                o = int((same & (s[None, :] <= qe[:, None]) & (qs[:, None] <= e[None, :])).sum())
            r = got.loc[name]
            assert r.overlaps == o
            assert r.n_set == len(s) and r.bases == int((e - s).sum())
            s_mean = (e - s).mean() if len(s) else 0.0
            ratio, p, score = _giggle_row(o, len(q), float((qe - qs).mean()), len(s), s_mean, G)
            assert r.odds_ratio == pytest.approx(ratio, rel=1e-12)
            assert r.p == pytest.approx(p, rel=1e-9, abs=1e-300)
            assert r.score == pytest.approx(score, rel=1e-9, abs=1e-12)
            assert r.fraction == pytest.approx(o / len(q))


def test_against_giggle_output():
    """Tables of a real ``giggle search -s`` run (GIGGLE 0.6.3 statistics; 30 ChIP-Atlas sets, hg38):
    (overlaps, query rows, query bases, set rows, set bases) -> (odds ratio, p, combo score)."""
    cases = [((1, 11288, 5690905, 27, 14031), (19.769285543184719, 0.096054766087059334, 4.3804481840025635)),
             ((47, 9543, 4499494, 7429, 1599469), (3.0744038337577586, 1.3216723514144947e-10, 16.006809095162176)),
             ((108, 11425, 3197049, 7429, 1599469), (8.199698975686081, 8.875931378651936e-59, 176.22031519839453)),
             ((878, 11288, 5690905, 23328, 5556671), (15.55678843082797, 6.353695280505381e-201, 792.6743823121109))]
    for (o, nq, qb, ns, sb), want in cases:
        got = _giggle(np.array([o]), nq, qb / nq, np.array([ns]), np.array([sb / ns]), 3_095_677_412.0)
        for g, w in zip(got, want):
            assert g[0] == pytest.approx(w, rel=1e-8)


def test_giggle_counts_touching_and_repeated_rows(tmp_path):
    (tmp_path / "a.bed").write_text("chr1\t100\t200\nchr1\t300\t400\nchr1\t300\t400\n")
    C = Collection.read([tmp_path / "a.bed"])
    q = Loci.from_frame(pd.DataFrame({"chrom": ["chr1"] * 4, "start": [150, 200, 250, 500],
                                      "end": [160, 250, 300, 600]}))
    assert enrich(q, C, count="giggle").overlaps[0] == 4      # what giggle search -s reports for these rows
    assert enrich(q, C).overlaps[0] == 1


def test_save_load_round_trip(tmp_path):
    rng = np.random.default_rng(7)
    src = tmp_path / "beds"
    src.mkdir()
    _random_sets(rng, src)
    meta = pd.DataFrame({"name": ["set0", "set1", "set5", "other"], "factor": ["AR", "FOXA1", "AR", "X"],
                         "cells": [1, 2, 3, 4]})
    C = Collection.read(src, meta=meta, pattern=r"^[^.]+", workers=1)
    C.save(tmp_path / "packed")
    q = _query(rng)
    want = enrich(q, C)
    for mmap in (True, False):
        D = Collection.load(tmp_path / "packed", mmap=mmap)
        assert repr(D) == repr(C) and D.chroms == C.chroms
        for a in ("codes", "starts", "ends", "sets"):
            assert np.array_equal(getattr(C, a), getattr(D, a))
        pd.testing.assert_frame_equal(C.meta, D.meta)
        pd.testing.assert_frame_equal(enrich(q, D), want)
    assert C.save(tmp_path / "packed")                     # a saved collection is overwritten
    (tmp_path / "busy").mkdir()
    (tmp_path / "busy" / "x.txt").write_text("x")
    with pytest.raises(ValueError, match="not a saved collection"):
        C.save(tmp_path / "busy")


def test_metadata_carried(tmp_path):
    rng = np.random.default_rng(3)
    _random_sets(rng, tmp_path, k=4)
    meta = {"set0": {"factor": "AR"}, "set2": {"factor": "JUN"}}
    C = Collection.read(tmp_path, meta=meta, pattern=r"^[^.]+")
    m = C.meta.set_index("name")
    assert m.loc["set0", "factor"] == "AR" and m.loc["set2", "factor"] == "JUN" and pd.isna(m.loc["set1", "factor"])
    assert m.loc["set1", "file"].endswith("set1.rep1.bed.gz")
    got = enrich(_query(rng), C).set_index("name")
    assert got.loc["set2", "factor"] == "JUN"
    assert list(got.columns[:6]) == ["overlaps", "n_set", "fraction", "odds_ratio", "p", "score"]
    sub = C[C.meta["factor"].eq("AR").to_numpy()]
    assert sub.names == ["set0"] and sub.n_intervals == m.loc["set0", "n_set"]
    with pytest.raises(ValueError, match="fills itself"):
        Collection.read(tmp_path, meta={"set0": {"file": "x"}}, pattern=r"^[^.]+")
    with pytest.raises(ValueError, match="no set name"):
        Collection.read(tmp_path, meta={"SRX1": {"factor": "AR"}})


def test_empty_query_and_empty_set(tmp_path):
    rng = np.random.default_rng(5)
    rows = _random_sets(rng, tmp_path, k=5)
    C = Collection.read(tmp_path, pattern=r"^[^.]+")
    with np.errstate(all="raise"):
        empty = enrich(Loci(), C)
    assert (empty.overlaps == 0).all() and (empty.p == 1).all() and (empty.score == 0).all()
    assert (empty.fraction == 0).all()
    got = enrich(_query(rng), C).set_index("name")
    assert len(rows["set3"][0]) == 0
    assert got.loc["set3", "n_set"] == 0 and got.loc["set3", "overlaps"] == 0 and got.loc["set3", "p"] == 1
    assert len(C["set3"]) == 0


def test_sets_from_loci_and_indexing(tmp_path):
    rng = np.random.default_rng(11)
    q = _query(rng, 200)
    a, b = _query(rng, 150), _query(rng, 80)
    C = Collection.read({"a": a, "b": b})
    assert C.names == ["a", "b"] and len(C) == 2
    assert C["b"].equals(b.sort()) and C[0].equals(a.sort())
    got = enrich(q, C).set_index("name")
    assert got.loc["a", "overlaps"] == int(q.overlap_any(a).sum())
    assert got.loc["b", "overlaps"] == int(q.overlap_any(b).sum())
    sub = C[["b"]]
    assert sub.names == ["b"] and enrich(q, sub).overlaps[0] == got.loc["b", "overlaps"]


def test_chromosome_names(tmp_path):
    (tmp_path / "a.bed").write_text("chr1\t100\t200\nchr2\t100\t200\n")
    C = Collection.read([tmp_path / "a.bed"])
    other_style = Loci.from_frame(pd.DataFrame({"chrom": ["1"], "start": [150], "end": [160]}))
    with pytest.raises(ValueError, match="naming style"):
        enrich(other_style, C)
    elsewhere = Loci.from_frame(pd.DataFrame({"chrom": ["chr1", "chr7"], "start": [150, 150], "end": [160, 160]}))
    got = enrich(elsewhere, C)
    assert got.overlaps[0] == 1 and got.fraction[0] == 0.5


def test_set_names(tmp_path):
    for k in range(2):
        (tmp_path / f"SRX{k}.20.bed").write_text("chr1\t1\t2\n")
    assert Collection.read(tmp_path).names == ["SRX0.20", "SRX1.20"]
    assert Collection.read(str(tmp_path / "*.bed"), pattern=r"SRX(\d)").names == ["0", "1"]
    with pytest.raises(ValueError, match="repeat"):
        Collection.read(tmp_path, pattern=r"^SRX")


def test_parallel_read_matches_serial(tmp_path):
    rng = np.random.default_rng(13)
    for k in range(20):
        _write_bed(tmp_path / f"s{k:02d}.bed", *_random_rows(rng, int(rng.integers(1, 50))))
    one, many = Collection.read(tmp_path, workers=1), Collection.read(tmp_path, workers=3)
    pd.testing.assert_frame_equal(one.meta, many.meta)
    for a in ("codes", "starts", "ends", "sets"):
        assert np.array_equal(getattr(one, a), getattr(many, a))

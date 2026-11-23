"""Atlas (reference page 05): the interval index, GIGGLE scores, the Monte-Carlo test, summaries, persistence
and the table protocols.

Expected values come from brute force over the intervals the test writes to its BED files (overlap by the
half-open rule: `[a, b)` meets `[s, e)` when `a < e` and `s < b`, so a zero-length `[p, p)` meets `[s, e)` only
when `s < p < e`), from the formulas of the `Atlas.giggle` entry evaluated here, and from scipy
(`hypergeom`, `fisher_exact`, `norm`)."""
from __future__ import annotations

import gzip
import math
import re
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
from scipy.special import logsumexp
from scipy.stats import fisher_exact, hypergeom, norm

import genomeblocks as gb
from genomeblocks import Loci

Atlas = gb.Atlas

# ── data ──────────────────────────────────────────────────────────────────────

SIZES = {"chr1": 1_000_000, "chr2": 500_000, "chr3": 250_000, "chr4": 100_000}  # chr4 holds no interval
GENOME_SIZE = sum(SIZES.values())
NAMES = ["tA", "tB", "tC", "tD"]
LOCI_TYPE_MSG = "Loci.make|Loci.from_frame"


def _random(rng, chrom, n, max_len=3000, zero=0.15):
    s = rng.integers(0, SIZES[chrom] - max_len, n)
    ln = rng.integers(1, max_len, n)
    ln[rng.random(n) < zero] = 0
    return [(chrom, int(a), int(a + b)) for a, b in zip(s, ln)]


def _tracks():
    rng = np.random.default_rng(5)
    nest = [("chr1", 5_000 + 10 * k, 9_000 - 10 * k) for k in range(7)]       # nested 7 deep: past the 4 layers
    t_a = (_random(rng, "chr1", 60) + _random(rng, "chr2", 30) + nest
           + [("chr1", 20_000, 20_500)] * 2                                   # a repeated interval counts twice
           + [("chr1", 1_000, 150_000), ("chr1", 30_000, 30_000)])            # one long interval, one zero-length
    t_b = (_random(rng, "chr1", 50) + _random(rng, "chr3", 20)                  # nothing on chr2
           + [("chr3", 249_500, 252_000)])                                    # runs past the end of chr3
    t_c = _random(rng, "chr2", 40) + _random(rng, "chr3", 10) + [("chr1", 20_000, 20_500), ("chr1", 5_000, 9_000)]
    return {"tA": t_a, "tB": t_b, "tC": t_c, "tD": []}                         # tD: an empty file


TRACKS = _tracks()


def _query_records():
    """Random intervals plus intervals touching track intervals at their edges, in no genome order."""
    rng = np.random.default_rng(11)
    recs = set()
    for chrom, n in (("chr1", 40), ("chr2", 25), ("chr3", 15)):
        recs.update(_random(rng, chrom, n, max_len=2500))
    for c, s, e in TRACKS["tA"][:5] + TRACKS["tC"][:5] + [("chr1", 30_000, 30_000), ("chr1", 5_060, 8_940)]:
        recs.update({(c, e, e + 40), (c, max(0, s - 40), s), (c, s, s), (c, e, e), (c, max(0, s - 1), s + 1)})
    recs = sorted(recs)
    return [recs[i] for i in rng.permutation(len(recs))]


QUERY = _query_records()


def _bed(recs, name=None):
    return "".join(f"{c}\t{s}\t{e}" + (f"\t{name}{i}\t0\t+" if name else "") + "\n" for i, (c, s, e) in enumerate(recs))


def write_tracks(d):
    d.mkdir(parents=True, exist_ok=True)
    (d / "tA.bed").write_text("# made by the test\ntrack name=tA\nbrowser position chr1:1-100\n\n"
                              + _bed(TRACKS["tA"], name="p#"))                # a '#' inside a data row is data
    (d / "tB.narrowPeak").write_text("".join(f"{c}\t{s}\t{e}\tpk\t0\t.\t1.5\t2.5\t3.5\t50\n" for c, s, e in TRACKS["tB"]))
    with gzip.open(d / "tC.bed.gz", "wt") as fh:
        fh.write(_bed(TRACKS["tC"]))
    (d / "tD.bed").write_text("")
    return [str(d / f) for f in ("tA.bed", "tB.narrowPeak", "tC.bed.gz", "tD.bed")]


def write_bed(path, recs):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(_bed(recs))
    return str(path)


@pytest.fixture
def paths(tmp_path):
    return write_tracks(tmp_path / "tracks")


@pytest.fixture
def atlas(paths):
    return Atlas.make(paths, chrom_sizes=SIZES, workers=1)


@pytest.fixture
def query():
    return Loci.from_records(QUERY)


# ── oracles ───────────────────────────────────────────────────────────────────

def hits(q, t):
    """Per query interval, the number of track intervals it overlaps (half-open rule)."""
    by = {}
    for c, s, e in t:
        by.setdefault(c, []).append((s, e))
    by = {c: np.array(v, dtype=np.int64) for c, v in by.items()}
    out = np.zeros(len(q), dtype=np.int64)
    for i, (c, s, e) in enumerate(q):
        a = by.get(c)
        if a is not None:
            out[i] = np.count_nonzero((s < a[:, 1]) & (a[:, 0] < e))
    return out


def n_pairs(q, t):
    """GIGGLE's n11: overlapping (query interval, track interval) pairs."""
    return int(hits(q, t).sum())


def n_regions(q, t):
    """`enrich` counts: query intervals overlapping at least one track interval, each once."""
    return int(np.count_nonzero(hits(q, t)))


def mean_len(recs):
    return float(np.mean([e - s for _, s, e in recs])) if recs else 0.0


def giggle_cells(n11, n_query, mean_query, n_track, mean_track, genome_size, n_ref=None, n21_ref=None):
    """The four cells of the `Atlas.giggle` entry (genome null, or a reference set when `n_ref` is given)."""
    n12 = max(0, n_query - n11)
    if n_ref is None:
        n21 = max(0, n_track - n11)
        k = n11 + n12 + n21
        den = mean_track + mean_query
        n22 = 0 if den == 0 else int(max(0.0, max(k, genome_size / den) - k))
    else:
        n21, n22 = n21_ref, max(0, n_ref - n21_ref)
    return n11, n12, n21, n22


def giggle_odds(n11, n12, n21, n22):
    """GIGGLE's odds ratio and its interval at ci = 0.95 on the same pseudocounted cells."""
    odds = ((n11 + 1) / max(1, n12)) / ((n21 + 1) / (n22 + 1))
    se = math.sqrt(1 / (n11 + 1) + 1 / max(1, n12) + 1 / (n21 + 1) + 1 / (n22 + 1))
    z = norm.ppf(0.975)
    return odds, math.exp(math.log(odds) - z * se), math.exp(math.log(odds) + z * se)


def fisher_p(a, b, c, d, alternative="two-sided"):
    """One-sided: scipy. Two-sided: every table with the observed margins whose probability is at most the
    observed one's x (1 + 1e-7), summed and capped at 1."""
    if alternative != "two-sided":
        return float(fisher_exact([[a, b], [c, d]], alternative=alternative).pvalue)
    big_n, k, n = a + b + c + d, a + c, a + b
    x = np.arange(max(0, n + k - big_n), min(n, k) + 1)
    pmf = hypergeom.pmf(x, big_n, k, n)
    return float(min(1.0, pmf[pmf <= hypergeom.pmf(a, big_n, k, n) * (1 + 1e-7)].sum()))


def log10_p_two_sided(a, b, c, d):
    """The same two-sided sum in log space, for tables whose p underflows float64."""
    big_n, k, n = a + b + c + d, a + c, a + b
    x = np.arange(max(0, n + k - big_n), min(n, k) + 1)
    lp = hypergeom.logpmf(x, big_n, k, n)
    keep = lp <= hypergeom.logpmf(a, big_n, k, n) + math.log1p(1e-7)
    return min(0.0, float(logsumexp(lp[keep])) / math.log(10))


def expected_giggle(query_recs, tracks, alternative="two-sided", ref_recs=None, genome_size=GENOME_SIZE):
    """One row per track, indexed by name, from brute-force counts and the formulas of the entry."""
    rows = []
    mq = mean_len(query_recs)
    for name, t in tracks.items():
        n11 = n_pairs(query_recs, t)
        if ref_recs is None:
            cells = giggle_cells(n11, len(query_recs), mq, len(t), mean_len(t), genome_size)
        else:
            cells = giggle_cells(n11, len(query_recs), mq, len(t), mean_len(t), genome_size,
                                 n_ref=len(ref_recs), n21_ref=n_pairs(ref_recs, t))
        odds, low, high = giggle_odds(*cells)
        p = fisher_p(*cells, alternative=alternative)
        rows.append({"name": name, "n_query": len(query_recs), "n_track": len(t), "n_overlaps": n11,
                     "n_ref_overlaps": cells[2], "cells": cells, "odds_ratio": odds, "odds_ratio_low": low,
                     "odds_ratio_high": high, "p": p, "giggle_score": math.log2(odds) * -math.log10(p)})
    return pd.DataFrame(rows).set_index("name")


GIGGLE_STATS = ["odds_ratio", "odds_ratio_low", "odds_ratio_high", "p", "giggle_score"]


def assert_giggle(got, want, counts=("n_query", "n_track", "n_overlaps")):
    g = got.set_index("name").loc[want.index]
    for c in counts:
        assert g[c].astype(np.int64).tolist() == want[c].astype(np.int64).tolist(), c
    for c in GIGGLE_STATS:
        np.testing.assert_allclose(g[c].to_numpy(float), want[c].to_numpy(float), rtol=1e-6, atol=1e-10, err_msg=c)


def bh(p):
    p = np.asarray(p, dtype=float)
    m = len(p)
    o = np.argsort(p, kind="stable")
    adj = np.minimum.accumulate((p[o] * m / np.arange(1, m + 1))[::-1])[::-1]
    out = np.empty(m)
    out[o] = np.minimum(adj, 1.0)
    return out


def expected_layers(s, e, t):
    """Row numbers of the 4 layers and the remainder: in (start, end, track id) order, layer k holds the rows
    that end at or after every earlier row left after layers 0 … k-1."""
    rest = np.lexsort((t, e, s))
    blocks = []
    for _ in range(4):
        ends = e[rest]
        if len(rest):
            prev = np.maximum.accumulate(np.concatenate(([np.iinfo(np.int64).min], ends[:-1])))
            keep = ends >= prev
        else:
            keep = np.zeros(0, dtype=bool)
        blocks.append(rest[keep])
        rest = rest[~keep]
    blocks.append(rest)
    return blocks


def check_index(a, tracks, chrom_sizes=SIZES):
    """The class invariants of the interval index, against the intervals the files hold."""
    assert a.chrom_names == list(chrom_sizes) and dict(a.chrom_sizes) == dict(chrom_sizes)
    assert a.genome_size == sum(chrom_sizes.values())
    names = a.track_names
    assert a.track_n_intervals.dtype == np.int64 and a.track_mean_len.dtype == np.float64
    assert a.track_n_intervals.tolist() == [len(tracks[n]) for n in names]
    np.testing.assert_allclose(a.track_mean_len, [mean_len(tracks[n]) for n in names], rtol=1e-12)
    total = 0
    for c in a.chrom_names:
        st, en, ti, off = a.starts[c], a.ends[c], a.track_ids[c], a.layer_offsets[c]
        assert (st.dtype, en.dtype, ti.dtype, off.dtype) == (np.int32, np.int32, np.uint32, np.int64), c
        assert len(st) == len(en) == len(ti) and len(off) == 6 and off[0] == 0 and off[-1] == len(st), c
        assert (np.diff(off) >= 0).all(), c
        recs = [(s, e, j) for j, n in enumerate(names) for cc, s, e in tracks[n] if cc == c]
        s = np.array([r[0] for r in recs], dtype=np.int64)
        e = np.array([r[1] for r in recs], dtype=np.int64)
        t = np.array([r[2] for r in recs], dtype=np.int64)
        for k, rows in enumerate(expected_layers(s, e, t)):
            block = slice(off[k], off[k + 1])
            assert st[block].tolist() == s[rows].tolist(), (c, k)
            assert en[block].tolist() == e[rows].tolist(), (c, k)
            assert ti[block].tolist() == t[rows].tolist(), (c, k)
        total += len(st)
    assert total == int(a.track_n_intervals.sum())


def user_warnings(fn, *args, **kw):
    """Call `fn`, return its result and the UserWarnings it raised."""
    with warnings.catch_warnings(record=True) as rec:
        warnings.simplefilter("always")
        out = fn(*args, **kw)
    return out, [w for w in rec if issubclass(w.category, UserWarning)]


def parts(a):
    return dict(chrom_names=a.chrom_names, chrom_sizes=a.chrom_sizes, starts=a.starts, ends=a.ends,
                track_ids=a.track_ids, layer_offsets=a.layer_offsets, track_names=a.track_names,
                track_n_intervals=a.track_n_intervals, track_mean_len=a.track_mean_len)


# ── class invariants and Atlas.make ───────────────────────────────────────────

def test_make_indexes_every_interval_as_read_in_layers(atlas):
    """Every interval of every file, repeats and zero-length ones kept, nothing clipped, laid out as 4 layers and
    a remainder; a chromosome without intervals has empty arrays and zero offsets."""
    assert atlas.track_names == NAMES and atlas.meta is None
    check_index(atlas, TRACKS)
    assert atlas.layer_offsets["chr1"][4] < atlas.layer_offsets["chr1"][5]       # the remainder is in play
    assert len(atlas.starts["chr4"]) == 0 and atlas.layer_offsets["chr4"].tolist() == [0] * 6
    past = (atlas.starts["chr3"] == 249_500) & (atlas.ends["chr3"] == 252_000)      # past the end of chr3: kept as read
    assert past.sum() == 1
    assert atlas.track_mean_len[NAMES.index("tD")] == 0.0 and atlas.track_n_intervals[NAMES.index("tD")] == 0


def test_index_and_track_arrays_are_read_only(atlas):
    for arr in (atlas.starts["chr1"], atlas.ends["chr1"], atlas.track_ids["chr1"], atlas.layer_offsets["chr1"],
                atlas.track_n_intervals, atlas.track_mean_len):
        assert not arr.flags.writeable
        with pytest.raises(ValueError, match="read-only"):
            arr[0] = 1


def test_make_path_forms_set_track_order_and_names(tmp_path):
    d = tmp_path / "forms"
    recs = {"a": [("chr1", 10, 20)], "b": [("chr1", 30, 40)], "c": [("chr2", 5, 9)], "d": [("chr3", 1, 2)]}
    write_bed(d / "b.bed", recs["b"])
    (d / "a.narrowPeak").write_text(_bed(recs["a"]))
    (d / "c.broadPeak").write_text(_bed(recs["c"]))
    with gzip.open(d / "d.bed.gz", "wt") as fh:
        fh.write(_bed(recs["d"]))
    (d / "notes.txt").write_text("chr1\t0\t5\n")
    by_dir = Atlas.make(str(d), chrom_sizes=SIZES, workers=1)                        # BED family only, sorted
    assert by_dir.track_names == ["a", "b", "c", "d"]
    check_index(by_dir, recs)
    assert Atlas.make(str(d / "*.bed*"), chrom_sizes=SIZES, workers=1).track_names == ["b", "d"]   # glob, sorted
    assert Atlas.make(str(d / "c.broadPeak"), chrom_sizes=SIZES, workers=1).track_names == ["c"]
    listed = Atlas.make([str(d / "d.bed.gz"), str(d / "a.narrowPeak")], chrom_sizes=SIZES, workers=1)
    assert listed.track_names == ["d", "a"]                                          # iterable order kept
    check_index(listed, recs)
    named = Atlas.make([str(d / "b.bed"), str(d / "a.narrowPeak")], chrom_sizes=SIZES, names=["x", "y"], workers=1)
    assert named.track_names == ["x", "y"] and named.track_n_intervals.tolist() == [1, 1]
    assert named.starts["chr1"].tolist() == [10, 30] and named.track_ids["chr1"].tolist() == [1, 0]
    p = tmp_path / "pat"
    files = [write_bed(p / "GSM1_AR.bed", recs["a"]), write_bed(p / "GSM2_FOXA1.bed", recs["b"]),
             write_bed(p / "other.bed", recs["c"])]
    pat = Atlas.make(files, chrom_sizes=SIZES, name_pattern=r"GSM\d+_(\w+)\.", workers=1)
    assert pat.track_names == ["AR", "FOXA1", "other"]                               # no match: extension stripped
    assert Atlas.make(files, chrom_sizes=SIZES, names=["u", "v", "w"], name_pattern=r"GSM\d+_(\w+)\.",
                      workers=1).track_names == ["u", "v", "w"]


def test_make_reads_every_chrom_sizes_form_in_its_order(paths, tmp_path):
    sizes_file = tmp_path / "genome.chrom.sizes"
    sizes_file.write_text("".join(f"{c}\t{n}\n" for c, n in SIZES.items()))
    for form in (str(sizes_file), pd.Series(SIZES), gb.Genome.from_sizes(SIZES)):
        a = Atlas.make(paths, chrom_sizes=form, workers=1)
        check_index(a, TRACKS)
    rev = dict(reversed(list(SIZES.items())))
    a = Atlas.make(paths, chrom_sizes=rev, workers=1)
    assert a.chrom_names == list(rev)                                                # not re-sorted
    check_index(a, TRACKS, chrom_sizes=rev)
    with pytest.raises(TypeError):
        Atlas.make(paths, chrom_sizes=42, workers=1)


def test_make_parsing_contract(tmp_path):
    good = tmp_path / "good.bed"
    good.write_text("#a header\ntrack name=x\nbrowser hide all\n\nchr1\t100\t200\tn#1\t5\t-\textra\n"
                    "chr1\t300\t300\tz\nchr2\t7\t9\n")
    a = Atlas.make([str(good)], chrom_sizes=SIZES, workers=1)
    check_index(a, {"good": [("chr1", 100, 200), ("chr1", 300, 300), ("chr2", 7, 9)]})
    bad = tmp_path / "bad.bed"
    bad.write_text("chr1\t100\t200\nchr1\tabc\t300\n")
    with pytest.raises(ValueError, match="bad.bed"):
        Atlas.make([str(good), str(bad)], chrom_sizes=SIZES, workers=1)
    frac = tmp_path / "frac.bed"
    frac.write_text("chr1\t100\t200.5\n")
    with pytest.raises(ValueError, match="frac.bed"):
        Atlas.make([str(frac)], chrom_sizes=SIZES, workers=1)


def test_make_naming_check_against_chrom_sizes(tmp_path):
    f = write_bed(tmp_path / "t.bed", [("chr1", 10, 20), ("chrZ", 5, 9), ("chrZ", 50, 90), ("chr2", 1, 3)])
    g = write_bed(tmp_path / "u.bed", [("chr1", 30, 40)])
    a, warned = user_warnings(Atlas.make, [f, g], chrom_sizes=SIZES, workers=1)
    assert len(warned) == 1                                                          # one warning for 2 rows, 1 track
    assert a.track_n_intervals.tolist() == [2, 1]
    check_index(a, {"t": [("chr1", 10, 20), ("chr2", 1, 3)], "u": [("chr1", 30, 40)]})
    other_style = write_bed(tmp_path / "ens.bed", [("1", 10, 20), ("2", 5, 9)])
    with pytest.raises(ValueError):
        Atlas.make([other_style], chrom_sizes=SIZES, workers=1)


def test_make_errors(tmp_path, paths):
    with pytest.raises(ValueError):
        Atlas.make(str(tmp_path / "none" / "*.bed"), chrom_sizes=SIZES, workers=1)          # no file matches
    with pytest.raises(ValueError):
        Atlas.make(paths, chrom_sizes=SIZES, names=["a", "b"], workers=1)                  # len(names) != files
    with pytest.raises(ValueError, match=r"tA\.bed"):                                  # names the files
        Atlas.make(paths[:2], chrom_sizes=SIZES, names=["x", "x"], workers=1)              # duplicate names
    same = [write_bed(tmp_path / "d1" / "t.bed", [("chr1", 1, 2)]), write_bed(tmp_path / "d2" / "t.bed", [("chr1", 3, 4)])]
    with pytest.raises(ValueError, match=r"t\.bed"):
        Atlas.make(same, chrom_sizes=SIZES, workers=1)                                     # same basename twice
    with pytest.raises(ValueError):
        Atlas.make(paths, chrom_sizes={}, workers=1)
    with pytest.raises(ValueError):
        Atlas.make([write_bed(tmp_path / "big.bed", [("chr1", 10, 2**31 + 5)])], chrom_sizes={"chr1": 2**31 - 1},
                   workers=1)
    with pytest.raises(ValueError):
        Atlas.make(paths, chrom_sizes={**SIZES, "chr5": 2**31}, workers=1)
    with pytest.raises(ValueError):
        Atlas.make([paths[3]], chrom_sizes=SIZES, workers=1)                               # only an empty file
    off = write_bed(tmp_path / "off.bed", [("chrZ", 1, 2)])
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", UserWarning)
        with pytest.raises(ValueError):
            Atlas.make([off], chrom_sizes=SIZES, workers=1)                                # nothing on the chromosomes
    with pytest.raises(FileNotFoundError):
        Atlas.make([paths[0], str(tmp_path / "missing.bed")], chrom_sizes=SIZES, workers=1)


def test_make_does_not_depend_on_workers_and_reports_progress(paths, capsys):
    calls = []
    one = Atlas.make(paths, chrom_sizes=SIZES, workers=1, progress=lambda done, total: calls.append((done, total)))
    assert calls == [(k, 4) for k in range(1, 5)]
    two = Atlas.make(paths, chrom_sizes=SIZES, workers=2)
    assert two.track_names == one.track_names and two.chrom_names == one.chrom_names
    for c in one.chrom_names:
        for field in ("starts", "ends", "track_ids", "layer_offsets"):
            np.testing.assert_array_equal(getattr(two, field)[c], getattr(one, field)[c])
    np.testing.assert_array_equal(two.track_n_intervals, one.track_n_intervals)
    np.testing.assert_array_equal(two.track_mean_len, one.track_mean_len)
    capsys.readouterr()
    Atlas.make(paths, chrom_sizes=SIZES, workers=1)
    quiet = capsys.readouterr()
    assert quiet.out == "" and quiet.err == ""
    Atlas.make(paths, chrom_sizes=SIZES, workers=1, progress=True)
    assert capsys.readouterr().err != ""


def test_make_dedup_keeps_the_first_of_identical_tracks(tmp_path):
    base = [("chr1", 10, 20), ("chr1", 30, 40), ("chr2", 5, 9)]
    files = [write_bed(tmp_path / "d0.bed", base),
             write_bed(tmp_path / "d1.bed", base[::-1]),                                   # same intervals, other order
             write_bed(tmp_path / "d2.bed", base + [("chr1", 10, 20)]),                    # a repeat: not identical
             write_bed(tmp_path / "d3.bed", base + [("chrZ", 1, 2)])]                      # same on atlas chromosomes
    a, warned = user_warnings(Atlas.make, files, chrom_sizes=SIZES, dedup=True, workers=1)
    assert len(warned) == 1
    assert a.track_names == ["d0", "d2"]
    check_index(a, {"d0": base, "d2": base + [("chr1", 10, 20)]})
    assert a.meta.index.tolist() == ["d0", "d2"]
    assert a.meta["duplicate_of"].tolist() == [["d1", "d3"], []]
    assert all(isinstance(x, str) for x in a.meta.loc["d0", "duplicate_of"])
    meta = pd.DataFrame({"track": ["d0", "d1", "d2", "d3"], "cell": ["A", "B", "C", "D"]})
    m, _ = user_warnings(Atlas.make, files, chrom_sizes=SIZES, dedup=True, meta=meta, meta_id_col="track", workers=1)
    assert m.meta.columns.tolist() == ["cell", "duplicate_of"]                             # added after meta=
    assert m.meta["cell"].tolist() == ["A", "C"] and m.meta["duplicate_of"].tolist() == [["d1", "d3"], []]
    m.attach_meta(meta, id_col="track")
    assert m.meta.columns.tolist() == ["cell"]
    plain, _ = user_warnings(Atlas.make, files, chrom_sizes=SIZES, workers=1)
    assert plain.track_names == ["d0", "d1", "d2", "d3"] and plain.meta is None


def test_make_forwards_meta_to_attach_meta(paths, tmp_path):
    f = tmp_path / "meta.tsv"
    f.write_text("tA\tAR\t1\ntB\tFOXA1\t2\ntC\tGATA2\t3\ntD\tHOXB13\t4\n")
    a = Atlas.make(paths, chrom_sizes=SIZES, meta=str(f), meta_columns=["id", "factor", "rep"], workers=1)
    b = Atlas.make(paths, chrom_sizes=SIZES, workers=1).attach_meta(str(f), columns=["id", "factor", "rep"])
    pd.testing.assert_frame_equal(a.meta, b.meta)
    assert a.meta["factor"].tolist() == ["AR", "FOXA1", "GATA2", "HOXB13"] and a.meta.loc["tB", "rep"] == "2"
    c = tmp_path / "meta.csv"
    c.write_text("sample,name\nx,tC\ny,tA\n")
    d, warned = user_warnings(Atlas.make, paths, chrom_sizes=SIZES, meta=str(c), meta_id_col="name", meta_sep=",",
                              workers=1)
    assert len(warned) == 1 and d.meta.index.name == "name"
    assert d.meta.loc["tA", "sample"] == "y" and pd.isna(d.meta.loc["tB", "sample"])


# ── Atlas.__init__ ────────────────────────────────────────────────────────────

def test_init_shares_read_only_arrays_and_copies_writable_ones(atlas, query):
    shared = Atlas(**parts(atlas))
    assert shared.meta is None and shared.genome_size == GENOME_SIZE
    assert np.shares_memory(shared.starts["chr1"], atlas.starts["chr1"])
    assert shared.starts is not atlas.starts and shared.track_names is not atlas.track_names
    held = {f: {c: a.copy() for c, a in getattr(atlas, f).items()} for f in ("starts", "ends", "track_ids", "layer_offsets")}
    n_int, mean = atlas.track_n_intervals.copy(), atlas.track_mean_len.copy()
    names, chroms = list(atlas.track_names), list(atlas.chrom_names)
    b = Atlas(**{**parts(atlas), **held, "track_n_intervals": n_int, "track_mean_len": mean,
                 "track_names": names, "chrom_names": chroms})
    assert not np.shares_memory(b.starts["chr1"], held["starts"]["chr1"])
    held["starts"]["chr1"][:] = 0                                                    # the caller edits its arrays
    held["ends"]["chr2"] = np.zeros(0, dtype=np.int32)
    n_int[:] = 0
    mean[:] = 0
    names[0] = "zz"
    chroms.reverse()
    check_index(b, TRACKS)
    for arr in (b.starts["chr1"], b.ends["chr2"], b.track_ids["chr3"], b.layer_offsets["chr1"],
                b.track_n_intervals, b.track_mean_len):
        with pytest.raises(ValueError):
            arr[0] = 1
    pd.testing.assert_frame_equal(b.giggle(query), atlas.giggle(query))


def test_init_errors(atlas):
    with pytest.raises(ValueError):
        Atlas(**{**parts(atlas), "track_names": ["tA", "tB", "tA", "tD"]})
    short = dict(atlas.ends)
    short["chr1"] = short["chr1"][:-1]
    with pytest.raises(ValueError):
        Atlas(**{**parts(atlas), "ends": short})


# ── Atlas.attach_meta ─────────────────────────────────────────────────────────

def test_attach_meta_from_a_frame(atlas):
    meta = pd.DataFrame({"track": ["tC", "tA", "t9", "tB"], "n": np.array([3, 1, 9, 2], dtype=np.int64),
                         "factor": ["GATA2", "AR", "X", "FOXA1"]})
    before = meta.copy()
    out, warned = user_warnings(atlas.attach_meta, meta, id_col="track")
    assert out is atlas and len(warned) == 1                                         # tD gets no row
    pd.testing.assert_frame_equal(meta, before)                                      # the caller's frame is untouched
    assert atlas.meta.index.tolist() == NAMES and atlas.meta.index.name == "track"
    assert atlas.meta.columns.tolist() == ["n", "factor"]
    assert atlas.meta.loc["tA", "factor"] == "AR" and atlas.meta.loc["tC", "n"] == 3
    assert atlas.meta.loc["tD"].isna().all() and "t9" not in atlas.meta.index
    full = pd.DataFrame({"id": NAMES, "x": [1.5, 2.5, 3.5, 4.5]})
    _, warned = user_warnings(atlas.attach_meta, full)                               # id_col: the first column
    assert warned == [] and atlas.meta.columns.tolist() == ["x"]                      # replaced, not merged
    assert atlas.meta["x"].dtype == np.float64 and atlas.meta.index.name == "id"


def test_attach_meta_from_a_file(atlas, tmp_path):
    f = tmp_path / "meta.tsv"
    f.write_text("track\tcell\treads\ntB\tVCaP\t10\ntA\tLNCaP\t20\ntC\t22Rv1\t30\ntD\tPC3\t40\n")
    atlas.attach_meta(f)                                                             # os.PathLike, header row
    assert atlas.meta.index.name == "track" and atlas.meta.columns.tolist() == ["cell", "reads"]
    assert atlas.meta.loc["tA", "cell"] == "LNCaP" and atlas.meta.loc["tC", "reads"] == "30"   # every column as text
    g = tmp_path / "meta.csv"
    g.write_text("tA,1\ntB,2\ntC,3\ntD,4\n")
    atlas.attach_meta(str(g), columns=["id", "rank"], sep=",")
    assert atlas.meta.columns.tolist() == ["rank"] and atlas.meta["rank"].tolist() == ["1", "2", "3", "4"]
    with pytest.raises(ValueError):
        atlas.attach_meta(str(g), columns=["id", "rank"], sep="::")
    with pytest.raises(ValueError, match="1 columns, the file has 2"):               # names must cover every column
        atlas.attach_meta(str(g), columns=["id"], sep=",")
    assert atlas.meta.columns.tolist() == ["rank"]                                   # and meta is left as it was


def test_attach_meta_errors_leave_meta_unchanged(atlas):
    atlas.attach_meta(pd.DataFrame({"id": NAMES, "factor": ["a", "b", "c", "d"]}))
    kept = atlas.meta.copy()
    with pytest.raises(ValueError, match="tA"):                                      # names the first track names
        atlas.attach_meta(pd.DataFrame({"id": ["x1", "x2"], "factor": ["e", "f"]}))
    pd.testing.assert_frame_equal(atlas.meta, kept)
    with pytest.raises(ValueError, match="duplicate"):
        atlas.attach_meta(pd.DataFrame({"id": ["tA", "tA", "tB"], "factor": ["e", "f", "g"]}))
    with pytest.raises(KeyError):
        atlas.attach_meta(pd.DataFrame({"id": NAMES, "factor": list("abcd")}), id_col="nope")


# ── Atlas.giggle ──────────────────────────────────────────────────────────────

def test_giggle_counts_pairs_and_scores_like_giggle(atlas, query):
    starts = query.starts.copy()
    res = atlas.giggle(query)
    assert res.columns.tolist() == ["name", "n_query", "n_track", "n_overlaps", "odds_ratio", "odds_ratio_low",
                                    "odds_ratio_high", "p", "giggle_score"]
    assert len(res) == len(atlas) and isinstance(res.index, pd.RangeIndex) and res.index[0] == 0
    assert res["giggle_score"].is_monotonic_decreasing
    want = expected_giggle(QUERY, TRACKS)
    assert want.loc["tA", "n_overlaps"] > (hits(QUERY, TRACKS["tA"]) > 0).sum()     # pairs, not regions
    assert_giggle(res, want)
    np.testing.assert_array_equal(query.starts, starts)                              # the query is not modified
    res.loc[0, "p"] = 2.0                                                            # a new, writable frame
    assert atlas.giggle(query)["p"].max() <= 1


@pytest.mark.parametrize("alternative", ["greater", "less"])
def test_giggle_one_sided_tails(atlas, query, alternative):
    want = expected_giggle(QUERY, TRACKS, alternative=alternative)
    assert_giggle(atlas.giggle(query, alternative=alternative), want)


def test_giggle_with_a_reference_set(atlas, query):
    ref_recs = [r for r in QUERY if r[0] == "chr2"] + [("chr1", 4_000, 10_000), ("chr3", 100, 30_000)]
    res = atlas.giggle(query, ref=Loci.from_records(ref_recs))
    assert res.columns.tolist() == ["name", "n_query", "n_ref", "n_track", "n_overlaps", "n_ref_overlaps",
                                    "odds_ratio", "odds_ratio_low", "odds_ratio_high", "p", "giggle_score"]
    assert (res["n_ref"] == len(ref_recs)).all()
    want = expected_giggle(QUERY, TRACKS, ref_recs=ref_recs)
    assert_giggle(res, want, counts=("n_query", "n_track", "n_overlaps", "n_ref_overlaps"))


def test_giggle_hand_computed_case(tmp_path):
    """Track [100, 200), [150, 250), [300, 300) on a 10 kb genome; query [180, 190), [250, 260), [299, 301).
    Pairs: [180, 190) meets the first two, [250, 260) touches [150, 250) only at its end, [299, 301) holds the
    point 300: n11 = 3, n12 = 0, n21 = 0; mean lengths 200/3 and 22/3, so n22 = int(10000 / 74 - 3) = 132.
    odds = (4 / 1) / (1 / 133) = 532; the table [[3, 0], [0, 132]] is the least probable one of its margins,
    so p = 1 / C(135, 3) = 1 / 400995 (two-sided and greater), and 1 for less."""
    a = Atlas.make([write_bed(tmp_path / "t.bed", [("chr1", 100, 200), ("chr1", 150, 250), ("chr1", 300, 300)])],
                   chrom_sizes={"chr1": 10_000}, workers=1)
    q = Loci.from_records([("chr1", 180, 190), ("chr1", 250, 260), ("chr1", 299, 301)])
    r = a.giggle(q).iloc[0]
    assert (r.n_query, r.n_track, r.n_overlaps) == (3, 3, 3)
    assert r.odds_ratio == pytest.approx(532.0, rel=1e-12)
    assert r.p == pytest.approx(1 / 400_995, rel=1e-9)
    assert r.giggle_score == pytest.approx(math.log2(532) * math.log10(400_995), rel=1e-9)
    se = math.sqrt(1 / 4 + 1 / 1 + 1 / 1 + 1 / 133)
    assert r.odds_ratio_low == pytest.approx(532 * math.exp(-norm.ppf(0.975) * se), rel=1e-9)
    assert r.odds_ratio_high == pytest.approx(532 * math.exp(norm.ppf(0.975) * se), rel=1e-9)
    assert a.giggle(q, alternative="greater").iloc[0].p == pytest.approx(1 / 400_995, rel=1e-9)
    assert a.giggle(q, alternative="less").iloc[0].p == pytest.approx(1.0, rel=1e-12)


def test_giggle_table_with_one_outcome_has_p_one(atlas, query):
    """The empty track tD has a zero column margin; a query of points against it also has a zero denominator."""
    r = atlas.giggle(query).set_index("name").loc["tD"]
    assert r.p == 1.0 and r.giggle_score == 0.0 and r.n_overlaps == 0
    n_query = len(QUERY)
    n22 = giggle_cells(0, n_query, mean_len(QUERY), 0, 0.0, GENOME_SIZE)[3]
    assert r.odds_ratio == pytest.approx((n22 + 1) / n_query, rel=1e-12)
    points = [("chr1", 50_000 + 7 * k, 50_000 + 7 * k) for k in range(5)]
    pr = atlas.giggle(Loci.from_records(points)).set_index("name").loc["tD"]         # mean lengths 0 + 0: n22 = 0
    assert pr.p == 1.0 and pr.giggle_score == 0.0
    assert pr.odds_ratio == pytest.approx((1 / 5) / (1 / 1), rel=1e-12)
    assert not atlas.giggle(Loci.from_records(points))[GIGGLE_STATS].isna().any().any()


def test_giggle_score_does_not_saturate_for_large_queries(tmp_path):
    """1,500 track intervals of 100 bp, each met by one query interval: n22 = 2e6 / 200 - 1500 = 8500 and p is
    far below the smallest float64, so `p` reads 0.0 while the score comes from the log-space tail."""
    track = [("chr1", 1000 * i, 1000 * i + 100) for i in range(1500)]
    a = Atlas.make([write_bed(tmp_path / "big.bed", track)], chrom_sizes={"chr1": 2_000_000}, workers=1)
    scores = []
    for n in (1500, 750):
        q = [("chr1", 1000 * i + 50, 1000 * i + 150) for i in range(n)]
        r = a.giggle(Loci.from_records(q)).iloc[0]
        cells = giggle_cells(n, n, 100.0, 1500, 100.0, 2_000_000)
        assert (r.n_overlaps, cells[3]) == (n, 8500)
        odds = giggle_odds(*cells)[0]
        log10_p = log10_p_two_sided(*cells)
        assert log10_p < -330 and r.p == 0.0                                           # not clipped at 1e-300
        assert np.isfinite(r.giggle_score)
        assert r.giggle_score == pytest.approx(math.log2(odds) * -log10_p, rel=1e-6)
        scores.append(r.giggle_score)
    assert scores[0] > scores[1]


def test_giggle_meta_columns_follow(atlas, query):
    atlas.attach_meta(pd.DataFrame({"id": NAMES, "factor": ["AR", "FOXA1", "AR", "GATA2"], "rep": [1, 2, 3, 4]}))
    res = atlas.giggle(query)
    assert res.columns.tolist()[-3:] == ["giggle_score", "factor", "rep"]
    assert dict(zip(res["name"], res["factor"])) == {"tA": "AR", "tB": "FOXA1", "tC": "AR", "tD": "GATA2"}
    assert dict(zip(res["name"], res["rep"])) == {"tA": 1, "tB": 2, "tC": 3, "tD": 4}


def test_giggle_naming_check_and_errors(atlas, query):
    off = [("chr9", 10, 20), ("chr9", 30, 40)]
    res, warned = user_warnings(atlas.giggle, Loci.from_records(QUERY + off))
    assert len(warned) == 1                                                          # rows on chr9 dropped
    assert_giggle(res, expected_giggle(QUERY, TRACKS))
    with pytest.raises(ValueError, match="rename_chroms"):
        atlas.giggle(Loci.from_records([("1", 10, 20), ("2", 5, 9)]))
    with pytest.raises(ValueError, match="rename_chroms"):
        atlas.giggle(query, ref=Loci.from_records([("1", 10, 20)]))
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", UserWarning)
        with pytest.raises(ValueError):
            atlas.giggle(Loci.from_records(off))                                       # nothing on atlas chromosomes
        with pytest.raises(ValueError):
            atlas.giggle(query, ref=Loci.from_records(off))
    for bad in (query.to_pandas(), [("chr1", 10, 20)], "chr1:10-20"):
        with pytest.raises(TypeError, match=LOCI_TYPE_MSG):
            atlas.giggle(bad)
    with pytest.raises(TypeError, match=LOCI_TYPE_MSG):
        atlas.giggle(query, ref=query.to_pandas())
    with pytest.raises(ValueError):
        atlas.giggle(query, alternative="bogus")


# ── Atlas.enrich ──────────────────────────────────────────────────────────────

ENRICH_COLUMNS = ["name", "observed", "expected", "obs_std", "null_std", "log2fc", "z", "p", "n_track"]
COVER_SIZES = {"chr1": 600_000, "chr2": 300_000, "chr3": 100_000}
ON1 = [("chr1", 10_000 * k + 100, 10_000 * k + 900) for k in range(1, 6)]           # 5 regions on chr1
ON2 = [("chr2", 10_000 * k + 100, 10_000 * k + 600) for k in range(1, 4)]           # 3 regions on chr2


@pytest.fixture
def cover(tmp_path):
    """cov1 covers chr1, cov2 covers chr2, pt3 is one base of chr3: whether a shuffled region of positive length
    overlaps a track is decided by its chromosome alone, so null counts are known."""
    d = tmp_path / "cover"
    files = [write_bed(d / "cov1.bed", [("chr1", 0, 600_000)]), write_bed(d / "cov2.bed", [("chr2", 0, 300_000)]),
             write_bed(d / "pt3.bed", [("chr3", 99_000, 99_001)])]
    return Atlas.make(files, chrom_sizes=COVER_SIZES, workers=1)


def test_enrich_observed_counts_query_regions(atlas, query):
    n = 7
    res = atlas.enrich(query, n=n, seed=2)
    assert res.columns.tolist() == ENRICH_COLUMNS and len(res) == len(atlas)
    assert isinstance(res.index, pd.RangeIndex) and res["z"].is_monotonic_decreasing
    r = res.set_index("name")
    for name in NAMES:
        assert r.loc[name, "observed"] == n_regions(QUERY, TRACKS[name]), name           # each region once
        assert r.loc[name, "n_track"] == len(TRACKS[name])
    assert (r["obs_std"] == 0).all()                                                    # fixed observed side
    np.testing.assert_allclose(r["log2fc"], np.log2((r["observed"] + 1) / (r["expected"] + 1)), rtol=1e-12)
    k = r["p"].to_numpy() * (n + 1)                                                     # (1 + #(obs - null <= 0)) / (n + 1)
    np.testing.assert_allclose(k, np.round(k), atol=1e-9)
    assert ((k >= 1 - 1e-9) & (k <= n + 1 + 1e-9)).all()
    moving = r["null_std"] > 0
    assert moving.any()
    assert (np.sign(r.loc[moving, "z"]) == np.sign(r.loc[moving, "observed"] - r.loc[moving, "expected"])).all()
    empty = r.loc["tD"]
    assert (empty.observed, empty.expected, empty.null_std, empty.z, empty.p) == (0, 0, 0, 0, 1)
    one = atlas.enrich(query, n=1, seed=2).set_index("name")
    assert (one["null_std"] == 0).all()
    np.testing.assert_array_equal(one["p"], np.where(one["observed"] - one["expected"] <= 0, 1.0, 0.5))


def test_enrich_counts_a_region_once_where_giggle_counts_pairs(tmp_path):
    a = Atlas.make([write_bed(tmp_path / "two.bed", [("chr1", 100, 200), ("chr1", 300, 400)])],
                   chrom_sizes={"chr1": 10_000}, workers=1)
    q = Loci.from_records([("chr1", 150, 350), ("chr1", 200, 300), ("chr1", 400, 400), ("chr1", 350, 350)])
    assert a.giggle(q).iloc[0].n_overlaps == 3                                         # 2 + 0 + 0 + 1
    assert a.enrich(q, n=2).iloc[0].observed == 2


def test_enrich_genome_shuffle_keeps_chromosome_and_length(cover):
    q = Loci.from_records(ON1 + ON2)
    r = cover.enrich(q, n=20, seed=3).set_index("name")
    assert r.loc["cov1", ["observed", "expected"]].tolist() == [5, 5]
    assert r.loc["cov2", ["observed", "expected"]].tolist() == [3, 3]
    assert r.loc["pt3", ["observed", "expected"]].tolist() == [0, 0]
    assert (r["null_std"] == 0).all() and (r["z"] == 0).all() and (r["p"] == 1).all()
    free = cover.enrich(q, n=300, keep_chrom=False, seed=3).set_index("name")           # chromosome ∝ size
    assert free.loc["cov1", "observed"] == 5
    assert abs(free.loc["cov1", "expected"] - 8 * 0.6) < 0.35
    assert abs(free.loc["cov2", "expected"] - 8 * 0.3) < 0.35
    wide = cover.enrich(Loci.from_records([("chr3", 0, 150_000)]), n=5).set_index("name")   # longer than chr3
    assert wide.loc["pt3", ["observed", "expected"]].tolist() == [1, 1]                # clipped: covers all of chr3


def test_enrich_sample_null_shuffles_the_drawn_intervals(cover):
    r = cover.enrich(Loci.from_records(ON1[:2]), n=4, sample=1, seed=0).set_index("name")
    assert r.loc["cov1", ["observed", "expected"]].tolist() == [1, 1]                  # 2.0.1 gave expected = 2
    mixed = cover.enrich(Loci.from_records(ON1[:3] + ON2), n=30, sample=2, seed=1).set_index("name")
    np.testing.assert_array_equal(mixed["observed"], mixed["expected"])
    np.testing.assert_array_equal(mixed["obs_std"], mixed["null_std"])
    assert (mixed["p"] == 1).all() and 0 < mixed.loc["cov1", "observed"] < 2


def test_enrich_repeated_draws_count_twice(cover):
    three = Loci.from_records(ON1[:3])
    r = cover.enrich(three, n=5, sample=10, replace=True).set_index("name")
    assert r.loc["cov1", ["observed", "expected"]].tolist() == [10, 10]
    with pytest.raises(ValueError):
        cover.enrich(three, n=5, sample=10)                                             # smaller than sample


def test_enrich_pool_nulls(cover):
    q = Loci.from_records(ON1 + ON2)
    r = cover.enrich(q, pool=q, n=10).set_index("name")                                 # a permutation of the query
    np.testing.assert_array_equal(r["observed"], r["expected"])
    assert (r["null_std"] == 0).all() and (r["p"] == 1).all() and (r["z"] == 0).all()
    pool = Loci.from_records(ON1 + ON2 + [("chr3", 1_000 * k, 1_000 * k + 10) for k in range(1, 9)])
    groups = {"a": Loci.from_records(ON1[:2]), "b": Loci.from_records(ON2)}
    res = cover.enrich(groups, pool=pool, sample=2, n=25, seed=4)
    e = res.pivot(index="name", columns="group", values="expected")
    np.testing.assert_array_equal(e["a"], e["b"])                                       # one shared draw per iteration
    assert 0 < e.loc["cov1", "a"] < 2
    with pytest.raises(ValueError):
        cover.enrich(Loci.from_records(ON1 + ON2), pool=Loci.from_records(ON1), n=2)    # group larger than the pool


def test_enrich_clustered_query_is_not_read_as_depleted(tmp_path):
    """240 of 400 query regions lie on the track (120 of them in pairs 200 bp apart); in the pool 500 of 1,200
    do: 1.44x enriched, with each region counted once."""
    a = Atlas.make([write_bed(tmp_path / "track.bed", [("chr1", 0, 300_000)])], chrom_sizes={"chr1": 2_000_000},
                   workers=1)
    single = [("chr1", i * 1000 + 100, i * 1000 + 300) for i in range(1000)]
    twins = [("chr1", i * 1000 + 500, i * 1000 + 700) for i in range(200)]
    pool = Loci.from_records(single + twins)
    query = Loci.from_records(single[:120] + twins[:120] + single[300:460])
    r = a.enrich(query, pool=pool, n=200, seed=0).iloc[0]
    assert r.observed == 240 and abs(r.expected - 400 * 500 / 1200) < 3 and r.z > 5 and r.log2fc > 0.4
    shuf = a.enrich(query, n=50, seed=0).iloc[0]                                          # 15 % of chr1 is the track
    assert shuf.observed == 240 and abs(shuf.expected - 0.15 * 400) < 6


def test_enrich_weights_draw_the_observed_side(cover):
    q = Loci.from_records(ON1 + ON2)
    w1 = np.r_[np.ones(5), np.zeros(3)]
    w2 = np.r_[np.zeros(5), np.full(3, 2.0)]
    r = cover.enrich(q, weights=w1, n=6).set_index("name")                              # only chr1 rows are drawn
    assert r.loc["cov1", ["observed", "expected"]].tolist() == [8, 8]
    assert r.loc["cov2", ["observed", "expected"]].tolist() == [0, 0]
    r = cover.enrich(q, weights=w2, n=6).set_index("name")
    assert r.loc["cov2", ["observed", "expected"]].tolist() == [8, 8]
    assert r.loc["cov1", ["observed", "expected"]].tolist() == [0, 0]
    r = cover.enrich(q, weights=w1, sample=4, n=6).set_index("name")
    assert r.loc["cov1", ["observed", "expected"]].tolist() == [4, 4]
    res = cover.enrich({"g": q, "h": Loci.from_records(ON2)}, weights={"g": w1, "h": np.ones(3)}, n=3)
    g = res.set_index(["group", "name"])
    assert g.loc[("g", "cov1"), "observed"] == 8 and g.loc[("h", "cov2"), "observed"] == 3
    off, warned = user_warnings(cover.enrich, Loci.from_records(ON1 + [("chr9", 5, 50)]),
                                weights=np.r_[np.ones(5), 100.0], n=3)                  # its weight goes with the row
    assert len(warned) == 1 and off.set_index("name").loc["cov1", "observed"] == 5
    for bad in (np.ones(7), np.r_[np.ones(7), -1.0], np.r_[np.ones(7), np.nan], np.r_[np.ones(7), np.inf], np.zeros(8)):
        with pytest.raises(ValueError):
            cover.enrich(q, weights=bad, n=2)
    with pytest.raises(ValueError):
        cover.enrich({"g": q, "h": Loci.from_records(ON2)}, weights={"g": w1}, n=2)


def test_enrich_dict_groups(atlas):
    qa, qb = QUERY[: len(QUERY) // 2], QUERY[len(QUERY) // 2:]
    res = atlas.enrich({"b": Loci.from_records(qb), "a": Loci.from_records(qa)}, n=4, seed=1)
    assert res.columns.tolist() == ["group"] + ENRICH_COLUMNS
    assert len(res) == 2 * len(atlas) and isinstance(res.index, pd.RangeIndex)
    assert res["group"].tolist() == ["b"] * 4 + ["a"] * 4                               # dict order
    for g, recs in (("a", qa), ("b", qb)):
        part = res[res["group"] == g]
        assert part["z"].is_monotonic_decreasing
        assert dict(zip(part["name"], part["observed"])) == {n: n_regions(recs, TRACKS[n]) for n in NAMES}


def test_enrich_seed_reproduces_and_leaves_the_global_rng_alone(atlas, query):
    np.random.seed(123)
    state = np.random.get_state()
    a = atlas.enrich(query, n=5, seed=0)
    after = np.random.get_state()
    assert np.array_equal(state[1], after[1]) and state[2] == after[2]
    pd.testing.assert_frame_equal(a, atlas.enrich(query, n=5))                          # seed=0 is the default
    b = atlas.enrich(query, n=5, seed=1)
    assert not a.set_index("name")["expected"].equals(b.set_index("name").loc[a["name"], "expected"])


def test_enrich_reports_progress(cover):
    calls = []
    cover.enrich(Loci.from_records(ON1), n=6, progress=lambda done, total: calls.append((done, total)))
    assert calls and calls[-1] == (6, 6) and all(t == 6 for _, t in calls)
    assert [d for d, _ in calls] == sorted(d for d, _ in calls)


def test_enrich_contrast_gives_each_group_its_own_null(cover):
    """A: 4 regions on chr1, B: 2 on chr2. The pool holds 6 regions on chr1, so a draw of nA + nB = 6 without
    replacement gives A a null of 4 on cov1 and B a null of 2 on cov1: fold changes A = 5/5, B = 1/3 on cov1
    and A = 1/1, B = 3/1 on cov2, so log2_ratio = log2 3, -log2 3 and 0 (pt3), in every iteration."""
    groups = {"A": Loci.from_records(ON1[:4]), "B": Loci.from_records(ON2[:2])}
    pool = Loci.from_records([("chr1", 400_000 + 1000 * k, 400_000 + 1000 * k + 500) for k in range(6)])
    res = cover.enrich(groups, pool=pool, contrast=[("A", "B"), ("B", "A")], n=8)
    assert res.columns.tolist() == ["group_a", "group_b", "name", "log2_ratio", "log2_ratio_low",
                                    "log2_ratio_high", "n_track"]
    assert len(res) == 2 * len(cover)
    assert list(zip(res["group_a"], res["group_b"])) == [("A", "B")] * 3 + [("B", "A")] * 3
    l3 = math.log2(3)
    for rows, want in ((res.iloc[:3], {"cov1": l3, "pt3": 0.0, "cov2": -l3}),
                       (res.iloc[3:], {"cov2": l3, "pt3": 0.0, "cov1": -l3})):
        assert rows["name"].tolist() == list(want)                                       # log2_ratio descending
        for col in ("log2_ratio", "log2_ratio_low", "log2_ratio_high"):
            np.testing.assert_allclose(rows[col], list(want.values()), atol=1e-12, err_msg=col)
        assert (rows["n_track"] == 1).all()
    shuf = cover.enrich(groups, contrast=[("A", "B")], n=8).set_index("name")          # genome shuffle, own nulls
    for col in ("log2_ratio", "log2_ratio_low", "log2_ratio_high"):
        np.testing.assert_allclose(shuf[col], 0.0, atol=1e-12, err_msg=col)
    with pytest.raises(ValueError):
        cover.enrich(groups, pool=Loci.from_records(ON1), contrast=[("A", "B")], n=2)  # nA + nB > pool


def test_enrich_errors(atlas, query):
    with pytest.raises(ValueError):
        atlas.enrich(query, n=0)
    with pytest.raises(ValueError):
        atlas.enrich({}, n=2)
    with pytest.raises(ValueError):
        atlas.enrich(query, n=2, sample=0)
    with pytest.raises(ValueError):
        atlas.enrich(query, n=2, sample=len(query) + 1)
    with pytest.raises(ValueError):
        atlas.enrich(query, n=2, pool=Loci.from_records(QUERY[:5]))
    off = Loci.from_records([("chr9", 10, 20), ("chr9", 30, 40)])
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", UserWarning)
        with pytest.raises(ValueError):
            atlas.enrich({"a": query, "b": off}, n=2)
        with pytest.raises(ValueError):
            atlas.enrich(query, pool=off, n=2)
    with pytest.raises(ValueError, match="rename_chroms"):
        atlas.enrich(Loci.from_records([("1", 10, 20)]), n=2)
    with pytest.raises(ValueError, match="rename_chroms"):
        atlas.enrich(query, pool=Loci.from_records([("1", 10, 20), ("2", 10, 20)]), n=2)
    for bad in (query.to_pandas(), {"a": query, "b": query.to_pandas()}, "chr1:1-100"):
        with pytest.raises(TypeError, match=LOCI_TYPE_MSG):
            atlas.enrich(bad, n=2)
    with pytest.raises(TypeError, match=LOCI_TYPE_MSG):
        atlas.enrich(query, pool=query.to_pandas(), n=2)
    groups = {"a": Loci.from_records(QUERY[:30]), "b": Loci.from_records(QUERY[30:])}
    with pytest.raises(ValueError):
        atlas.enrich(query, contrast=[("a", "b")], n=2)                                  # a single query
    with pytest.raises(ValueError):
        atlas.enrich(groups, contrast=[("a", "c")], n=2)
    with pytest.raises(ValueError):
        atlas.enrich(groups, contrast=[("a", "a")], n=2)
    for bad in ([("a", "b", "a")], [("a", 1)]):
        with pytest.raises(TypeError):
            atlas.enrich(groups, contrast=bad, n=2)
    for ci in (0.0, 1.0, 1.5):
        with pytest.raises(ValueError):
            atlas.enrich(groups, contrast=[("a", "b")], ci=ci, n=2)


def test_enrich_naming_check_drops_rows_off_the_atlas(atlas):
    res, warned = user_warnings(atlas.enrich, Loci.from_records(QUERY + [("chr9", 5, 50), ("chr9", 60, 70)]), n=2)
    assert len(warned) == 1
    assert dict(zip(res["name"], res["observed"])) == {n: n_regions(QUERY, TRACKS[n]) for n in NAMES}


# ── Atlas.summarise ───────────────────────────────────────────────────────────

FACTORS = {"tA": "AR", "tB": "FOXA1", "tC": "AR", "tD": None}                          # tD: no value


def expected_summary(names, by_value, top_k, by="factor"):
    """Per group of the metadata column, scipy's hypergeometric tail of its share of the first `top_k` rows."""
    g = pd.Series([by_value[n] for n in names], dtype=object)
    big_n, top = len(names), g.iloc[:top_k]
    rows = []
    for v in g.dropna().unique():
        n_group, n_top = int((g == v).sum()), int((top == v).sum())
        rows.append({by: v, "n_group": n_group, "n_top": n_top, "expected": top_k * n_group / big_n,
                     "p": float(hypergeom.sf(n_top - 1, big_n, n_group, top_k))})
    out = pd.DataFrame(rows)
    out["p_adj"] = bh(out["p"])
    return out.set_index(by)


def assert_summary(got, want, cols=("n_group", "n_top", "expected", "p", "p_adj"), by="factor"):
    g = got.set_index(by)
    assert sorted(g.index) == sorted(want.index)
    g = g.loc[want.index]
    for c in cols:
        np.testing.assert_allclose(g[c].to_numpy(float), want[c].to_numpy(float), rtol=1e-9, err_msg=c)


def test_summarise_tests_each_group_share_of_the_top(atlas, query):
    atlas.attach_meta(pd.DataFrame({"id": NAMES, "factor": [FACTORS[n] for n in NAMES]}))
    res = atlas.giggle(query)
    kept = res.copy()
    for top_k in (1, 2, 3):
        s = atlas.summarise(res, "factor", top_k=top_k)
        assert s.columns.tolist() == ["factor", "n_group", "n_top", "expected", "p", "p_adj"]
        assert s["p"].is_monotonic_increasing and len(s) == 2                         # tD forms no group
        assert_summary(s, expected_summary(res["name"].tolist(), FACTORS, top_k))       # N counts tD
    pd.testing.assert_frame_equal(res, kept)
    flipped = res.iloc[::-1].reset_index(drop=True)                                     # the row order is the ranking
    assert_summary(atlas.summarise(flipped, "factor", top_k=2), expected_summary(flipped["name"].tolist(), FACTORS, 2))


def test_summarise_per_query_group_and_pair(atlas):
    atlas.attach_meta(pd.DataFrame({"id": NAMES, "factor": [FACTORS[n] for n in NAMES]}))
    groups = {"a": Loci.from_records(QUERY[:40]), "b": Loci.from_records(QUERY[40:])}
    res = atlas.enrich(groups, n=3)
    s = atlas.summarise(res, "factor", top_k=2)
    assert s.columns.tolist() == ["group", "factor", "n_group", "n_top", "expected", "p", "p_adj"]
    for g in ("a", "b"):
        part = res[res["group"] == g]
        assert_summary(s[s["group"] == g].drop(columns="group"),
                       expected_summary(part["name"].tolist(), FACTORS, 2), cols=("n_group", "n_top", "expected", "p"))
    con = atlas.enrich(groups, contrast=[("a", "b")], n=3)
    s = atlas.summarise(con, "factor", top_k=2)
    assert s.columns.tolist() == ["group_a", "group_b", "factor", "n_group", "n_top", "expected", "p", "p_adj"]
    assert_summary(s.drop(columns=["group_a", "group_b"]), expected_summary(con["name"].tolist(), FACTORS, 2),
                   cols=("n_group", "n_top", "expected", "p"))


def test_summarise_errors(atlas, query):
    res = atlas.giggle(query)
    with pytest.raises(ValueError):
        atlas.summarise(res, "factor")                                                  # no meta
    atlas.attach_meta(pd.DataFrame({"id": NAMES, "factor": [FACTORS[n] for n in NAMES]}))
    with pytest.raises(ValueError):
        atlas.summarise(res, "factor", top_k=0)
    stranger = res.copy()
    stranger.loc[0, "name"] = "zz"
    with pytest.raises(ValueError):
        atlas.summarise(stranger, "factor", top_k=2)
    with pytest.raises(KeyError):
        atlas.summarise(res, "nope", top_k=2)


# ── Atlas.subset ──────────────────────────────────────────────────────────────

def test_subset_cuts_the_index_without_reading_files(atlas, paths, query):
    atlas.attach_meta(pd.DataFrame({"id": NAMES, "factor": [FACTORS[n] for n in NAMES], "rep": [1, 2, 3, 4]}))
    for p in paths:                                                                     # no file is read
        Path(p).unlink()
    sub = atlas.subset(["tC", "tA"])
    assert sub is not atlas and sub.track_names == ["tA", "tC"]                         # atlas order, not names order
    check_index(sub, TRACKS)                                                            # ids renumbered, layers rebuilt
    assert sub.genome_size == atlas.genome_size and sub.chrom_names == atlas.chrom_names
    pd.testing.assert_frame_equal(sub.meta, atlas.meta.loc[["tA", "tC"]])
    sub.meta.loc["tA", "factor"] = "changed"
    assert atlas.meta.loc["tA", "factor"] == "AR"
    for arr in (sub.starts["chr1"], sub.track_ids["chr1"], sub.layer_offsets["chr1"], sub.track_n_intervals):
        assert not arr.flags.writeable
    assert atlas.track_names == NAMES
    check_index(atlas, TRACKS)
    nested = atlas.subset(["tB", "tC"])                                                 # tA's long interval leaves
    check_index(nested, TRACKS)


def test_subset_giggle_rows_equal_the_full_atlas(atlas, query):
    full = atlas.giggle(query).set_index("name")
    for names in (["tB"], ["tA", "tC"], ["tD", "tB", "tC"]):
        part = atlas.subset(names).giggle(query).set_index("name")
        assert sorted(part.index) == sorted(names)
        cols = ["n_query", "n_track", "n_overlaps"] + GIGGLE_STATS
        pd.testing.assert_frame_equal(part.loc[names, cols], full.loc[names, cols], check_exact=False, rtol=1e-12)


def test_subset_errors(atlas):
    with pytest.raises(KeyError, match="zz"):
        atlas.subset(["tA", "zz"])
    with pytest.raises(ValueError):
        atlas.subset([])
    with pytest.raises(ValueError):
        atlas.subset(["tA", "tB", "tA"])


# ── Atlas.save / Atlas.load ───────────────────────────────────────────────────

def assert_same_atlas(a, b):
    assert a.track_names == b.track_names and a.chrom_names == b.chrom_names
    assert dict(a.chrom_sizes) == dict(b.chrom_sizes) and a.genome_size == b.genome_size
    for c in a.chrom_names:
        for field in ("starts", "ends", "track_ids", "layer_offsets"):
            x, y = getattr(a, field)[c], getattr(b, field)[c]
            assert x.dtype == y.dtype and np.array_equal(x, y), (field, c)
    for field in ("track_n_intervals", "track_mean_len"):
        x, y = getattr(a, field), getattr(b, field)
        assert x.dtype == y.dtype and np.array_equal(x, y), field


def test_save_then_load_round_trips_index_and_metadata(atlas, query, tmp_path):
    meta = pd.DataFrame({"track": NAMES, "n": np.array([1, 2, 3, 4], dtype=np.int64), "score": [0.5, np.nan, 2.0, 3.0],
                         "label": ["a", None, "c", "d"], "flag": [True, False, True, False]})
    atlas.attach_meta(meta, id_col="track")
    out = tmp_path / "saved"
    assert atlas.save(out) is None                                                      # os.PathLike, folder created
    assert sorted(p.name for p in out.iterdir()) == ["intervals.npz", "meta.parquet"]
    with np.load(out / "intervals.npz", allow_pickle=False) as z:
        per_chrom = {f"{f}_{i}" for i in range(len(SIZES)) for f in ("starts", "ends", "track_ids")}
        assert set(z.files) == {"chrom_names", "chrom_sizes", "track_names", "track_n_intervals", "track_mean_len",
                                "layer_offsets"} | per_chrom
        assert z["layer_offsets"].dtype == np.int64 and z["layer_offsets"].shape == (len(SIZES), 6)
        for i, c in enumerate(SIZES):
            assert z[f"starts_{i}"].dtype == np.int32 and z[f"track_ids_{i}"].dtype == np.uint32
            np.testing.assert_array_equal(z[f"starts_{i}"], atlas.starts[c])
            np.testing.assert_array_equal(z["layer_offsets"][i], atlas.layer_offsets[c])
        assert [str(x) for x in z["track_names"]] == NAMES and [str(x) for x in z["chrom_names"]] == list(SIZES)
    back = Atlas.load(out)
    assert_same_atlas(back, atlas)
    check_index(back, TRACKS)
    pd.testing.assert_frame_equal(back.meta, atlas.meta)                                # dtypes, NaN, None, index name
    assert back.meta.index.name == "track" and back.meta["n"].dtype == np.int64
    for arr in (back.starts["chr1"], back.track_n_intervals, back.layer_offsets["chr1"]):
        assert not arr.flags.writeable
    pd.testing.assert_frame_equal(back.giggle(query), atlas.giggle(query))
    pd.testing.assert_frame_equal(back.enrich(query, n=3), atlas.enrich(query, n=3))
    atlas.attach_meta(pd.DataFrame({"id": NAMES, "cell": list("wxyz")}))
    atlas.save(str(out))                                                                # overwrites, str path
    assert Atlas.load(str(out)).meta["cell"].tolist() == list("wxyz")


def test_save_without_meta_removes_a_stale_meta_file(atlas, paths, tmp_path):
    out = tmp_path / "saved"
    atlas.attach_meta(pd.DataFrame({"id": NAMES, "factor": list("abcd")}))
    atlas.save(out)
    fresh = Atlas.make(paths, chrom_sizes=SIZES, workers=1)
    fresh.save(out)
    assert sorted(p.name for p in out.iterdir()) == ["intervals.npz"]
    back = Atlas.load(out)
    assert back.meta is None
    assert_same_atlas(back, fresh)


def test_save_refuses_metadata_arrow_cannot_type(atlas, tmp_path):
    import pyarrow as pa
    atlas.attach_meta(pd.DataFrame({"id": NAMES, "mixed": pd.Series(["a", 1, 2.5, "b"], dtype=object)}))
    with pytest.raises(pa.ArrowTypeError):
        atlas.save(tmp_path / "bad")


def test_load_refuses_the_bin_matrix_layout(tmp_path):
    old = tmp_path / "atlas.npz"                                                        # 2.0.1: one compressed .npz
    np.savez_compressed(old, bin_size=np.int64(1000), chrom_names=np.array(["chr1"]), chrom_sizes=np.array([5000]),
                        chrom_offsets=np.array([0]), n_bins=np.int64(5), track_names=np.array(["t0"]),
                        track_n_peaks=np.array([1]), track_n_bins=np.array([1]), M_data=np.ones(1, dtype=bool),
                        M_indices=np.array([0], dtype=np.int32), M_indptr=np.array([0, 1], dtype=np.int64),
                        M_shape=np.array([1, 5]))
    with pytest.raises(ValueError):
        Atlas.load(old)
    with pytest.raises(ValueError):
        Atlas.load(str(old))


# ── table protocols ───────────────────────────────────────────────────────────

def expected_table(meta=None):
    df = pd.DataFrame({"name": NAMES, "n_intervals": [len(TRACKS[n]) for n in NAMES],
                       "mean_len": [mean_len(TRACKS[n]) for n in NAMES]})
    if meta is not None:
        for c, v in meta.items():
            df[c] = v
    return df


def test_to_pandas_columns_and_values(atlas):
    df = atlas.to_pandas()
    want = expected_table()
    assert df.columns.tolist() == ["name", "n_intervals", "mean_len"] == atlas.columns
    assert df["name"].tolist() == NAMES and df["n_intervals"].tolist() == want["n_intervals"].tolist()
    np.testing.assert_allclose(df["mean_len"], want["mean_len"], rtol=1e-12)
    df.loc[0, "n_intervals"] = 999                                                      # a new frame
    assert atlas.track_n_intervals[0] == len(TRACKS["tA"])
    atlas.attach_meta(pd.DataFrame({"id": NAMES, "factor": list("abcd"), "rep": [4, 3, 2, 1]}))
    df = atlas.to_pandas()
    assert df.columns.tolist() == ["name", "n_intervals", "mean_len", "factor", "rep"] == atlas.columns
    assert df["factor"].tolist() == list("abcd") and df["rep"].tolist() == [4, 3, 2, 1]
    assert atlas.shape == (4, 5)


def test_to_arrow_and_table_protocols(atlas):
    import polars as pl
    t = atlas.to_arrow()
    assert t.column_names == ["name", "n_intervals", "mean_len"] and t.num_rows == 4
    pd.testing.assert_frame_equal(t.to_pandas(), atlas.to_pandas())
    assert atlas.shape == (4, 3)
    p = pl.DataFrame(atlas)
    assert p.shape == (4, 3) and p["name"].to_list() == NAMES
    assert p["n_intervals"].to_list() == [len(TRACKS[n]) for n in NAMES]


def test_head_and_tail(atlas):
    full = atlas.to_pandas()
    pd.testing.assert_frame_equal(atlas.head(2), full.iloc[:2])
    pd.testing.assert_frame_equal(atlas.tail(2), full.iloc[2:])                         # labels 2, 3 kept
    assert atlas.tail(2).index.tolist() == [2, 3] and len(atlas.head()) == 4 and len(atlas.tail()) == 4


def test_describe(atlas):
    d = atlas.describe()
    assert d.columns.tolist() == ["value"]
    total = sum(len(t) for t in TRACKS.values())
    v = d["value"]
    assert int(v["tracks"]) == 4 and int(v["chromosomes"]) == 4
    assert int(v["genome size"]) == GENOME_SIZE
    assert int(v["intervals"]) == total and int(v["index bytes"]) == 12 * total
    all_recs = [r for t in TRACKS.values() for r in t]
    assert float(v["mean interval length"]) == pytest.approx(mean_len(all_recs), abs=0.5)   # over intervals, not tracks
    assert abs(np.mean([mean_len(t) for t in TRACKS.values()]) - mean_len(all_recs)) > 5
    assert v["metadata columns"] == "—"
    atlas.attach_meta(pd.DataFrame({"id": NAMES, "factor": list("abcd"), "cell": list("wxyz")}))
    shown = atlas.summary()["value"]["metadata columns"]
    assert "factor" in shown and "cell" in shown


def test_container_protocol(atlas):
    total = sum(len(t) for t in TRACKS.values())
    assert len(atlas) == 4 and list(atlas) == NAMES and all(type(n) is str for n in atlas)
    row = atlas["tB"]
    assert row == {"name": "tB", "n_intervals": len(TRACKS["tB"]), "mean_len": pytest.approx(mean_len(TRACKS["tB"]))}
    assert type(row["n_intervals"]) is int and type(row["mean_len"]) is float
    row["n_intervals"] = -1                                                             # a new dict per call
    assert atlas["tB"]["n_intervals"] == len(TRACKS["tB"])
    assert atlas[-1]["name"] == "tD" and atlas[0]["name"] == "tA" and atlas[np.int64(2)]["name"] == "tC"
    with pytest.raises(KeyError):
        atlas["zz"]
    with pytest.raises(IndexError):
        atlas[4]
    m = re.fullmatch(r"Atlas\(tracks=(\S+), intervals=(\S+), genome_size=(\S+)\)", repr(atlas))
    assert m and [int(re.sub(r"\D", "", g)) for g in m.groups()] == [4, total, GENOME_SIZE]
    assert str(atlas) == repr(atlas)
    _, warned = user_warnings(atlas.attach_meta, pd.DataFrame({"id": ["tA", "tB"], "n": [1.5, 2.5]}))
    row = atlas["tD"]
    assert math.isnan(row["n"]) and type(atlas["tA"]["n"]) is float
    html = atlas._repr_html_()
    assert "<table" in html and not re.search(r"\bbins?\b|bin_size|nnz", html.lower())

"""Contracts of the four loop callers (page 07): the result objects and their members, the inputs each caller
takes, its defaults and keyword names, the naming check, `chrom_sizes` / `chroms`, `workers`, `progress`, empty
results, and the files each `write` produces. The statistics themselves are the parity files' (test_loops.py,
test_maps.py, test_mustache.py, test_hiccups.py)."""
from __future__ import annotations

import contextlib
import inspect
import io
import re
import warnings

import numpy as np
import pandas as pd
import pytest

import genomeblocks as gb
from genomeblocks import Loci, Pairs

cooler = pytest.importorskip("cooler")

B = 5000
LOCI_CTOR = r"Loci\.(make|from_frame)"


# ── helpers ───────────────────────────────────────────────────────────────────

def _run(fn, *args, **kw):
    """Call a loop caller with a recording `progress`; return (result, printed lines, UserWarning messages,
    progress calls)."""
    calls = []
    out = io.StringIO()
    with warnings.catch_warnings(record=True) as rec, contextlib.redirect_stdout(out):
        warnings.simplefilter("always")
        r = fn(*args, progress=lambda done, total: calls.append((done, total)), **kw)
    lines = [ln for ln in out.getvalue().splitlines() if ln.strip()]
    msgs = [str(w.message) for w in rec if issubclass(w.category, UserWarning)]
    return r, lines, msgs, calls


def _ends(P):
    """(chrom1, start1, end1, chrom2, start2, end2) of every loop, from the anchors by row."""
    A = P.anchors
    return (A.chroms[P.a].astype(str), A.starts[P.a], A.ends[P.a],
            A.chroms[P.b].astype(str), A.starts[P.b], A.ends[P.b])


def _check_table(P, columns):
    """A caller's table: a Pairs of cis bin pairs with exactly the documented columns, all of them read-only, and
    distinct anchors (each bin once; `a` / `b` are rows of them)."""
    assert isinstance(P, Pairs)
    assert set(P.cols) == set(columns)
    assert not P.a.flags.writeable and not P.b.flags.writeable
    for k in P.cols:
        assert not np.asarray(P.cols[k]).flags.writeable, k
    A = P.anchors
    assert isinstance(A, Loci)
    iv = pd.DataFrame({"c": A.chroms.astype(str), "s": A.starts, "e": A.ends})
    assert not iv.duplicated().any()                                 # one bin, one anchor
    c1, _, _, c2, _, _ = _ends(P)
    assert (c1 == c2).all()                                          # cis only


def _pixel_counts(uri, P):
    """Raw `pixels/count` of each loop's bin pair in the cooler at `uri` (0 where the cooler has no pixel)."""
    c = cooler.Cooler(uri)
    bins = c.bins()[["chrom", "start"]][:]
    key = pd.Series(np.arange(len(bins)), index=pd.MultiIndex.from_arrays([bins["chrom"].astype(str), bins["start"]]))
    c1, s1, _, c2, s2, _ = _ends(P)
    i = key.reindex(pd.MultiIndex.from_arrays([c1, s1])).to_numpy()
    j = key.reindex(pd.MultiIndex.from_arrays([c2, s2])).to_numpy()
    px = c.pixels()[:]
    lut = pd.Series(px["count"].to_numpy(), index=pd.MultiIndex.from_arrays([px["bin1_id"], px["bin2_id"]]))
    return lut.reindex(pd.MultiIndex.from_arrays([np.minimum(i, j), np.maximum(i, j)])).fillna(0).to_numpy()


def _same_table(x, y):
    pd.testing.assert_frame_equal(x.to_pandas(), y.to_pandas())


def _params(fn):
    return inspect.signature(fn).parameters


def _check_signature(fn, positional, defaults, required_kw=()):
    """`positional` names in order, then keyword-only arguments with the documented defaults."""
    p = _params(fn)
    names = list(p)
    assert names[:len(positional)] == list(positional)
    for k in positional:
        assert p[k].kind in (p[k].POSITIONAL_ONLY, p[k].POSITIONAL_OR_KEYWORD)
    for k in required_kw:
        assert p[k].kind is p[k].KEYWORD_ONLY and p[k].default is p[k].empty, k
    for k, v in defaults.items():
        assert k in p, k
        assert p[k].kind is p[k].KEYWORD_ONLY, k
        assert p[k].default == v and type(p[k].default) is type(v), (k, p[k].default)
    assert set(names) == set(positional) | set(required_kw) | set(defaults)


# ── synthetic inputs ──────────────────────────────────────────────────────────

HICHIP_SIZES = {"chr1": 1_500_000, "chr2": 1_000_002}             # chr2 ends in a 2 bp bin
#: planted loops as (chromosome, first bin, second bin), bins counted from the chromosome start
HICHIP_LOOPS = [("chr1", 40, 100), ("chr1", 120, 200), ("chr1", 210, 260), ("chr2", 50, 120), ("chr2", 130, 180)]
HICHIP_OFF_MATRIX = [("chr7", 1000, 2000), ("chr7", 5000, 6000), ("chr7", 9000, 9500)]   # one style, not in the file


def hichip_cool(path):
    """5 kb bins: distance decay scaled by a per-bin coverage (3x at peak bins) and 3x3 blobs of extra contacts
    between peak bins (the loops). Returns the peaks as records (1.5 kb inside their bin, then three rows on a
    chromosome the file lacks) and the peak bins as {(chrom, start)}."""
    rng = np.random.default_rng(7)
    bins = pd.concat([pd.DataFrame({"chrom": c, "start": np.arange(0, n, B)}) for c, n in HICHIP_SIZES.items()],
                     ignore_index=True)
    bins["end"] = np.minimum(bins["start"] + B, bins["chrom"].map(HICHIP_SIZES))
    nb = len(bins)
    chrom = bins["chrom"].to_numpy()
    first = {c: int(np.flatnonzero(chrom == c)[0]) for c in HICHIP_SIZES}
    planted = {first[c] + x for c, x, _ in HICHIP_LOOPS} | {first[c] + y for c, _, y in HICHIP_LOOPS}
    others = rng.choice(np.setdiff1d(np.arange(nb), list(planted)), 40, replace=False)
    peak = np.sort(np.r_[sorted(planted), others])
    w = rng.lognormal(0, 0.3, nb)
    w[peak] *= 3
    rows = []
    for c in HICHIP_SIZES:
        idx = np.flatnonzero(chrom == c)
        for k in range(1, 300):
            i, j = idx[:-k], idx[k:]
            n = rng.poisson(8.0 / k * w[i] * w[j])
            rows.append(np.column_stack([i[n > 0], j[n > 0], n[n > 0]]))
        rows.append(np.column_stack([idx, idx, rng.poisson(20, len(idx))]))
    for c, x, y in HICHIP_LOOPS:
        a, b = first[c] + x, first[c] + y
        for da in (-1, 0, 1):
            for db in (-1, 0, 1):
                rows.append(np.array([[a + da, b + db, 60 if da == db == 0 else 25]]))
    px = pd.DataFrame(np.vstack(rows), columns=["bin1_id", "bin2_id", "count"])
    px = px.groupby(["bin1_id", "bin2_id"], as_index=False)["count"].sum()
    cooler.create_cooler(str(path), bins, px[px["count"] > 0], ordered=True)
    recs = [(str(chrom[k]), int(bins["start"][k]) + 1000, int(bins["start"][k]) + 2500) for k in peak]
    return recs + HICHIP_OFF_MATRIX, {(str(chrom[k]), int(bins["start"][k])) for k in peak}


#: MAPS: chr1 and chr2 as in test_maps.py (peaks every 10th bin, clusters and singletons planted); chr3 has two
#: peak bins, so its AND set holds one bin pair: fewer rows than parameters, a fit that fails
MAPS_NB = {"chr1": 400, "chr2": 400, "chr3": 60}
MAPS_PLANTED = {"chr1": [(15, 45), (15, 46), (16, 45), (105, 165), (205, 255), (35, 72)],
                "chr2": [(25, 85), (25, 86), (305, 345), (305, 347)]}
MAPS_CHROMS = ["chr1", "chr2", "chr3"]


def maps_inputs(d):
    """A 5 kb cooler of long-pair counts, the short-pair counts per bin, the features file and the peak records."""
    feats, peaks, short, px, bins = [], [], {}, [], []
    off = 0
    for ci, (c, nb) in enumerate(MAPS_NB.items()):
        b = np.arange(nb)
        feats.append(pd.DataFrame({"chr": c, "start": b * B, "end": b * B + B,
                                   "el": np.where(b < 2, 0, 1000 + (b * 37) % 3000),
                                   "gc": np.round(0.35 + 0.003 * ((b * 13) % 100), 4),
                                   "map": np.round(0.6 + 0.008 * ((b * 7) % 50), 4)}))
        bins.append(pd.DataFrame({"chrom": c, "start": b * B, "end": b * B + B}))
        pk = (b % 10 == 5) if c != "chr3" else np.isin(b, [20, 40])
        peaks += [(c, int(k) * B + 1000, int(k) * B + 2500) for k in np.flatnonzero(pk)]
        s = 3 + (b * 11 + ci * 5) % 40 + 50 * pk
        short[c] = s.astype(np.int64)
        i, j = np.triu_indices(nb, 1)
        keep = (j - i <= 210) & (pk[i] | pk[j])
        i, j = i[keep], j[keep]
        lam = 4.0 * ((s[i] + 1.0) * (s[j] + 1.0)) ** 0.35 / (1.0 + j - i) ** 0.9
        u = ((i * 7919 + j * 104729 + ci * 13) % 1000) / 1000
        cnt = np.floor(lam + u).astype(np.int64)
        for a, b2 in MAPS_PLANTED.get(c, []):
            cnt[(i == a) & (j == b2)] += 60
        m = cnt > 0
        px.append(pd.DataFrame({"bin1_id": i[m] + off, "bin2_id": j[m] + off, "count": cnt[m]}))
        off += nb
    cool = d / "maps.cool"
    cooler.create_cooler(str(cool), pd.concat(bins, ignore_index=True), pd.concat(px, ignore_index=True),
                         ordered=True)
    pd.concat(feats).to_csv(d / "features.txt", sep="\t", header=False, index=False)
    return str(cool), short, str(d / "features.txt"), peaks


#: Mustache: test_mustache.py's synthetic cooler (chr1 10 Mb with five planted blobs, chr2 0.8 Mb, unit weights)
MUSTACHE_PLANTED = [(300, 360), (700, 790), (1100, 1250), (1400, 1460), (1700, 1900)]


def mustache_cool(path):
    rng = np.random.default_rng(7)
    res, n = 5000, 2000
    i, j = np.meshgrid(np.arange(n), np.arange(0, 401), indexing="ij")
    i, j = i.ravel(), (i + j).ravel()
    keep = j < n
    i, j = i[keep], j[keep]
    lam = 40.0 * (j - i + 1.0) ** -0.75
    for a, b in MUSTACHE_PLANTED:
        lam += 6 * lam * np.exp(-((i - a) ** 2 + (j - b) ** 2) / (2 * 1.2 ** 2))
    cnt = rng.poisson(lam)
    m = cnt > 0
    bins = pd.DataFrame({"chrom": ["chr1"] * n + ["chr2"] * 160,
                         "start": np.r_[np.arange(n), np.arange(160)] * res,
                         "end": np.r_[np.arange(1, n + 1), np.arange(1, 161)] * res})
    bins["weight"] = 1.0
    pix = pd.DataFrame({"bin1_id": i[m], "bin2_id": j[m], "count": cnt[m]})
    i2 = np.arange(n, n + 150)
    pix = pd.concat([pix, pd.DataFrame({"bin1_id": i2, "bin2_id": i2 + 5, "count": 3})], ignore_index=True)
    cooler.create_cooler(str(path), bins, pix, ordered=True)


#: HiCCUPS: contacts drawn as positions (distance ~ 1/d) plus 300 contacts around each loop, binned at 10, 20 and
#: 25 kb into one .mcool with unit weights (20 kb has no Juicer defaults); chr3 has 40 bins at 25 kb, so it is
#: never searched there
HICCUPS_SIZES = {"chr1": 6_000_000, "chr2": 4_000_000, "chr3": 1_000_000}
HICCUPS_LOOPS = [("chr1", 1_000_000, 1_500_000), ("chr1", 2_500_000, 3_200_000), ("chr1", 4_000_000, 4_400_000),
                 ("chr2", 1_000_000, 1_600_000), ("chr2", 2_500_000, 3_000_000)]
HICCUPS_RES = (25000, 10000)


def hiccups_mcool(path):
    rng = np.random.default_rng(11)
    xs, ys, cs = [], [], []
    for c, L in HICCUPS_SIZES.items():
        n = int(0.2 * L)
        x = rng.uniform(0, L, n)
        y = x + np.exp(rng.uniform(np.log(1000), np.log(3e6), n))
        k = y < L
        xs.append(x[k])
        ys.append(y[k])
        cs.append(np.full(k.sum(), list(HICCUPS_SIZES).index(c)))
    for c, a, b in HICCUPS_LOOPS:
        xs.append(a + 5000 + rng.normal(0, 4000, 300))
        ys.append(b + 5000 + rng.normal(0, 4000, 300))
        cs.append(np.full(300, list(HICCUPS_SIZES).index(c)))
    x, y, ch = np.concatenate(xs), np.concatenate(ys), np.concatenate(cs)
    for mode, res in zip(("w", "a", "a"), (10000, 20000, 25000)):
        nbin = {c: -(-L // res) for c, L in HICCUPS_SIZES.items()}
        off = dict(zip(HICCUPS_SIZES, np.cumsum([0] + list(nbin.values()))[:-1]))
        bins = pd.concat([pd.DataFrame({"chrom": c, "start": np.arange(nbin[c]) * res,
                                        "end": np.minimum(np.arange(1, nbin[c] + 1) * res, L)})
                          for c, L in HICCUPS_SIZES.items()], ignore_index=True)
        bins["weight"] = 1.0
        o = np.array(list(off.values()))[ch]
        b1 = (x // res).astype(np.int64) + o
        b2 = (y // res).astype(np.int64) + o
        px = (pd.DataFrame({"bin1_id": b1, "bin2_id": b2}).value_counts().rename("count").reset_index()
              .sort_values(["bin1_id", "bin2_id"]))
        cooler.create_cooler(f"{path}::resolutions/{res}", bins, px, ordered=True, mode=mode)


# ── module layout and signatures ──────────────────────────────────────────────

def test_callers_and_result_classes_live_in_genomeblocks_loops():
    from genomeblocks import loops
    for name in ("FitHiChIP", "MAPS", "Mustache", "HiCCUPS"):
        assert inspect.isclass(getattr(loops, name)), name
    for name in ("fithichip", "maps", "mustache", "hiccups"):
        assert getattr(gb, name) is getattr(loops, name), name
    assert not hasattr(gb, "HiCCUPS")                                # only gb.loops.HiCCUPS


def test_fithichip_signature():
    _check_signature(gb.fithichip, ("contacts", "peaks"),
                     {"resolution": None, "chrom_sizes": None, "min_distance": 5_000, "max_distance": 10_000_000,
                      "qvalue": 0.01, "nbins": 200, "bias_range": (0.2, 5.0), "neigh": 2, "progress": None,
                      "verbose": True})


def test_maps_signature():
    _check_signature(gb.maps, ("pairs_or_cool", "peaks"),
                     {"resolution": 5000, "binning_range": 1_000_000, "chroms": None, "short": None,
                      "short_cutoff": 1000, "format": "auto", "columns": None, "strand_columns": None,
                      "chunksize": 5_000_000, "min_count": 12, "min_ratio": 2.0, "fdr_cutoff": 2.0, "gap": 15_000,
                      "singleton_fdr": 1e-4, "progress": None, "verbose": True}, required_kw=("features",))


def test_mustache_signature():
    _check_signature(gb.mustache, ("contacts",),
                     {"resolution": None, "chroms": None, "max_distance": None, "pt": 0.2, "st": 0.88, "sigma0": 1.6,
                      "octaves": 2, "balance": True, "workers": 4, "progress": None, "verbose": True})


def test_hiccups_signature():
    _check_signature(gb.hiccups, ("contacts",),
                     {"resolutions": (5000, 10000, 25000), "balance": True, "divisive": False, "expected": None,
                      "chroms": None, "fdr": 0.1, "peak_width": None, "window": None, "cluster_radius": None,
                      "thresholds": (0.02, 1.5, 1.75, 2.0), "restrict": True, "matrix_size": 512, "workers": 1,
                      "progress": None, "verbose": True})


def test_write_signatures():
    from genomeblocks import loops
    for cls in (loops.FitHiChIP, loops.MAPS):
        _check_signature(cls.write, ("self", "outdir", "prefix"), {"tested": False})
    _check_signature(loops.Mustache.write, ("self", "outdir", "prefix"), {})
    p = _params(loops.HiCCUPS.write)
    assert list(p) == ["self", "outdir", "prefix"] and p["prefix"].default == ""


def _not_loci(kind, recs, tmp_path):
    """The peaks in a form that is not a Loci: a frame, a list of records, a BED path."""
    if kind == "frame":
        return pd.DataFrame(recs, columns=["chrom", "start", "end"])
    if kind == "records":
        return list(recs)
    path = tmp_path / "peaks.bed"
    path.write_text("".join(f"{c}\t{s}\t{e}\n" for c, s, e in recs))
    return str(path)


def _restyled(recs):
    """The same peaks named in the other style (no `chr` prefix)."""
    return Loci.from_records([(c.removeprefix("chr"), s, e) for c, s, e in recs])


def _only(P, chroms):
    c1, _, _, c2, _, _ = _ends(P)
    return set(c1) | set(c2) <= set(chroms)


def _count_in(msg, n):
    return re.search(rf"(?<![\d.]){n}(?![\d.])", msg) is not None


# ── FitHiChIP ─────────────────────────────────────────────────────────────────

FIT_TESTED = ["count", "bias1", "bias2", "is_peak1", "is_peak2", "distance", "prior", "expected", "p_bias", "dbinom",
              "p", "p_adj"]
FIT_MERGED = ["count", "p", "p_adj", "span1_start", "span1_end", "span2_start", "span2_end", "sum_count",
              "strong_conn"]


@pytest.fixture(scope="module")
def hichip(tmp_path_factory):
    d = tmp_path_factory.mktemp("hichip")
    recs, peak_bins = hichip_cool(d / "h.cool")
    return {"cool": str(d / "h.cool"), "recs": recs, "on": recs[:-len(HICHIP_OFF_MATRIX)], "peak_bins": peak_bins}


@pytest.fixture(scope="module")
def fit(hichip):
    """One call with the defaults (verbose, the matrix's chromosomes); the peaks include three rows on chr7."""
    return _run(gb.fithichip, hichip["cool"], Loci.from_records(hichip["recs"]))


def test_fithichip_returns_its_result_with_the_documented_tables(fit):
    r = fit[0]
    assert isinstance(r, gb.loops.FitHiChIP)
    _check_table(r.tested, FIT_TESTED)
    _check_table(r.loops, FIT_TESTED)
    _check_table(r.merged, FIT_MERGED)
    assert r.tested.cols["count"].dtype == np.int64 and r.merged.cols["sum_count"].dtype == np.int64
    assert r.tested.cols["is_peak1"].dtype == np.bool_ and r.tested.cols["is_peak2"].dtype == np.bool_
    g = r.tested.genome
    assert r.loops.genome is g and r.merged.genome is g
    assert g.sizes == HICHIP_SIZES                                   # built from the matrix's chromosome sizes
    assert r.binsize == B and r.qvalue == 0.01
    assert isinstance(r.groups, pd.DataFrame) and isinstance(r.coefficients, pd.DataFrame)
    assert list(r.groups.columns) == ["AvgIntDist", "NumLociNonZeroContact", "NumLoci_AllPossible", "NumContact",
                                      "AvgContact", "PriorProb"]
    assert list(r.coefficients.columns) == ["Dist", "Intercept", "LogBias1", "LogBias2"]
    assert set(r.timings) == {"read", "coverage", "pairs", "distance model", "bias regression", "test", "merge"}
    assert all(isinstance(v, float) and v >= 0 for v in r.timings.values())
    text = re.sub(r"[,_]", "", repr(r))
    for n in (len(r.tested), len(r.loops), len(r.merged), B):
        assert str(n) in text


def test_fithichip_tested_pairs_follow_the_page(fit, hichip):
    t = fit[0].tested
    c1, s1, e1, c2, s2, e2 = _ends(t)
    for c, s, e in ((c1, s1, e1), (c2, s2, e2)):                    # the cooler's bins [start, end)
        assert (s % B == 0).all()
        np.testing.assert_array_equal(e, np.minimum(s + B, pd.Series(c).map(HICHIP_SIZES).to_numpy()))
    assert (s1 <= s2).all()                                          # anchor a is the pixel's first bin
    d = t.cols["distance"]
    np.testing.assert_array_equal(d, s2 - s1)                        # bp between bin starts
    assert ((d >= 5_000) & (d <= 10_000_000)).all()
    assert (np.diff(d) >= 0).all()                                   # sorted by distance
    assert (t.cols["count"] > 0).all()
    np.testing.assert_array_equal(t.cols["count"], _pixel_counts(hichip["cool"], t))   # raw counts
    pk = hichip["peak_bins"]
    np.testing.assert_array_equal(t.cols["is_peak1"], [(c, int(s)) in pk for c, s in zip(c1, s1)])
    np.testing.assert_array_equal(t.cols["is_peak2"], [(c, int(s)) in pk for c, s in zip(c2, s2)])
    assert (t.cols["is_peak1"] | t.cols["is_peak2"]).all()          # peak-to-all


def test_fithichip_loops_are_the_tested_rows_below_qvalue_in_order(fit):
    r = fit[0]
    keep = r.tested.cols["p_adj"] < r.qvalue                         # strict
    pd.testing.assert_frame_equal(r.loops.to_pandas(), r.tested.to_pandas()[keep].reset_index(drop=True))
    c1, s1, _, _, s2, _ = _ends(r.loops)
    assert {(c, x * B, y * B) for c, x, y in HICHIP_LOOPS} <= set(zip(c1, s1.tolist(), s2.tolist()))


def test_fithichip_merged_anchors_are_fithichip_bin_keys(fit):
    r = fit[0]
    m = r.merged
    assert len(m) > 0
    c1, s1, e1, _, s2, e2 = _ends(m)
    for s, e in ((s1, e1), (s2, e2)):                                # [(k - 1) * binsize, k * binsize)
        assert (s % B == 0).all() and (e - s == B).all()
    lc1, _, le1, _, _, le2 = _ends(r.loops)
    keys = set(zip(lc1, ((le1 // B - 1) * B).tolist(), ((le2 // B - 1) * B).tolist()))   # k = end // binsize
    assert set(zip(c1, s1.tolist(), s2.tolist())) <= keys
    assert len(set(zip(c1, s1.tolist(), s2.tolist()))) == len(m)    # one row per bin key: no loop repeats
    col = m.cols
    assert ((col["span1_start"] <= s1) & (e1 <= col["span1_end"])).all()
    assert ((col["span2_start"] <= s2) & (e2 <= col["span2_end"])).all()
    assert ((col["strong_conn"] > 0) & (col["strong_conn"] <= 1)).all()


def test_fithichip_prints_one_line_and_reports_each_step(fit):
    _, lines, _, calls = fit
    assert len(lines) == 1 and lines[0].startswith("[fithichip]")
    assert calls == [(k, 7) for k in range(1, 8)]


def test_fithichip_drops_peaks_off_the_matrix_with_one_warning(fit):
    msgs = fit[2]
    assert len(msgs) == 1 and _count_in(msgs[0], len(HICHIP_OFF_MATRIX))


@pytest.mark.parametrize("form", ["dict", "file", "Genome"])
def test_fithichip_chrom_sizes_restricts_the_chromosomes(hichip, form, tmp_path):
    sizes = {"chr1": HICHIP_SIZES["chr1"]}
    if form == "file":
        arg = tmp_path / "one.chrom.sizes"
        arg.write_text("chr1\t1500000\n")
        arg = str(arg)
    else:
        arg = sizes if form == "dict" else gb.Genome(["chr1"], sizes)
    r, lines, msgs, _ = _run(gb.fithichip, hichip["cool"], Loci.from_records(hichip["recs"]), chrom_sizes=arg,
                             verbose=False)
    assert len(r.tested) and len(r.loops)
    for P in (r.tested, r.loops, r.merged):
        assert _only(P, ["chr1"])
    dropped = sum(c != "chr1" for c, _, _ in hichip["recs"])        # chr2 peaks and the chr7 rows
    assert len(msgs) == 1 and _count_in(msgs[0], dropped)
    assert lines == []                                               # verbose=False prints nothing


@pytest.mark.parametrize("kind", ["frame", "records", "path"])
def test_fithichip_peaks_must_be_a_loci(hichip, kind, tmp_path):
    with pytest.raises(TypeError, match=LOCI_CTOR):
        gb.fithichip(hichip["cool"], _not_loci(kind, hichip["on"], tmp_path), verbose=False)


def test_fithichip_peaks_in_another_naming_style_raise(hichip):
    with pytest.raises(ValueError, match="rename_chroms"):
        gb.fithichip(hichip["cool"], _restyled(hichip["on"]), verbose=False)


@pytest.mark.parametrize("how", ["path at its own resolution", "Contacts", "Contacts at its own resolution"])
def test_fithichip_takes_a_contacts_or_a_path(fit, hichip, how):
    src = hichip["cool"] if how.startswith("path") else gb.Contacts.open(hichip["cool"])
    kw = {"resolution": B} if how.endswith("resolution") else {}
    r, *_ = _run(gb.fithichip, src, Loci.from_records(hichip["recs"]), verbose=False, **kw)
    _same_table(r.tested, fit[0].tested)
    _same_table(r.merged, fit[0].merged)


def test_fithichip_reads_an_mcool_at_the_given_resolution(fit, hichip, tmp_path):
    mc = str(tmp_path / "h.mcool")
    cooler.zoomify_cooler(hichip["cool"], mc, [B, 2 * B], chunksize=10 ** 6)     # 5 kb (the same bins) and 10 kb
    peaks = Loci.from_records(hichip["recs"])
    r, *_ = _run(gb.fithichip, mc, peaks, resolution=B, verbose=False)
    _same_table(r.tested, fit[0].tested)
    c, *_ = _run(gb.fithichip, gb.Contacts.open(mc, resolution=2 * B), peaks, resolution=B, verbose=False)
    _same_table(c.tested, fit[0].tested)                             # an int reads contacts.with_resolution(B)
    with pytest.raises(ValueError, match=r"10[,_]?000"):              # an .mcool without resolution lists them
        gb.fithichip(mc, peaks, verbose=False)


def test_fithichip_raises_the_errors_of_contacts_open(hichip, tmp_path):
    peaks = Loci.from_records(hichip["on"])
    with pytest.raises(ValueError):
        gb.fithichip(hichip["cool"], peaks, resolution=10_000, verbose=False)    # a .cool of 5 kb
    bad = tmp_path / "x.cool"
    bad.write_text("not a cooler\n")
    with pytest.raises(ValueError, match=r"not a \.cool"):
        gb.fithichip(str(bad), peaks, verbose=False)


def test_fithichip_without_pairs_in_the_distance_range_raises(hichip):
    with pytest.raises(ValueError, match="no peak-to-all pairs with contacts in the distance range"):
        gb.fithichip(hichip["cool"], Loci.from_records(hichip["on"]), min_distance=5_000_000, verbose=False)


def _check_igv(path, P):
    """FitHiChIP's IGV BEDPE: 10 columns, no header, integer centres c - 1 / c + 1 with c = (start + end) // 2,
    score min(500, -log10 p_adj), rows sorted by chromosome name (bytes), c1, c2."""
    rows = [ln.split("\t") for ln in open(path).read().splitlines()]
    assert len(rows) == len(P)
    c1, s1, e1, c2, s2, e2 = _ends(P)
    m1, m2 = (s1 + e1) // 2, (s2 + e2) // 2
    q = P.cols["p_adj"]
    order = sorted(range(len(P)), key=lambda k: (c1[k].encode(), m1[k], m2[k]))
    for row, k in zip(rows, order):
        assert len(row) == 10
        assert all(re.fullmatch(r"-?\d+", row[i]) for i in (1, 2, 4, 5))
        assert row[:7] == [c1[k], str(m1[k] - 1), str(m1[k] + 1), c2[k], str(m2[k] - 1), str(m2[k] + 1), "-"]
        assert row[8:] == [".", "."]
        want = 500.0 if q[k] == 0 else min(500.0, -np.log10(float(f"{q[k]:.15g}")))
        assert float(row[7]) == pytest.approx(want, rel=1e-5)


def test_fithichip_write_produces_fithichips_files(fit, tmp_path):
    import pathlib
    r = fit[0]
    out = tmp_path / "new" / "dir"                                   # created with its parents
    paths = r.write(str(out), "s", tested=True)
    q = r.qvalue
    merge = out / "Merge_Nearby_Interactions"
    assert {k: pathlib.Path(v) for k, v in paths.items()} == {
        "igv": out / f"s.interactions_FitHiC_Q{q}_IGV.bedpe",
        "merged_igv": merge / f"s.interactions_FitHiC_Q{q}_MergeNearContacts_IGV.bedpe",
        "loops": out / f"s.interactions_FitHiC_Q{q}.loops.tsv",
        "merged": merge / f"s.interactions_FitHiC_Q{q}_MergeNearContacts.tsv",
        "tested": out / "s.interactions_FitHiC.parquet"}
    _check_igv(paths["igv"], r.loops)
    _check_igv(paths["merged_igv"], r.merged)
    for key, P in (("loops", r.loops), ("merged", r.merged)):      # to_pandas() of the table
        got = pd.read_csv(paths[key], sep="\t", float_precision="round_trip")
        assert {"p", "p_adj"} <= set(got.columns)
        pd.testing.assert_frame_equal(got, P.to_pandas(), check_dtype=False)
    _same_table(Pairs.load(paths["tested"]), r.tested)
    assert set(r.write(str(tmp_path / "plain"), "s")) == {"igv", "merged_igv", "loops", "merged"}


def test_fithichip_with_no_loop_gives_empty_tables_and_files(hichip, tmp_path):
    r, *_ = _run(gb.fithichip, hichip["cool"], Loci.from_records(hichip["on"]), qvalue=0.0, verbose=False)
    assert len(r.tested) > 0 and len(r.loops) == 0 and len(r.merged) == 0
    assert set(r.loops.cols) == set(FIT_TESTED)                      # same columns as tested
    paths = r.write(str(tmp_path), "e")
    assert open(paths["igv"]).read() == "" and open(paths["merged_igv"]).read() == ""
    for key, P in (("loops", r.loops), ("merged", r.merged)):
        got = pd.read_csv(paths[key], sep="\t")
        assert len(got) == 0 and list(got.columns) == P.columns


# ── MAPS ──────────────────────────────────────────────────────────────────────

MAPS_TESTED_COLS = ["set", "peak1", "peak2", "count", "dist", "effective_length1", "effective_length2", "gc1", "gc2",
                    "mappability1", "mappability2", "short_count1", "short_count2", "logl", "loggc", "logm",
                    "logdist", "logShortCount", "expected1", "p1", "expected", "ratio", "p", "p_bonferroni", "p_adj"]
MAPS_SIG_COLS = ["set", "peak1", "peak2", "count", "dist", "expected", "ratio", "p", "p_adj", "CountNei", "label",
                 "NegLog10P", "ClusterSize", "ClusterType"]
MAPS_LOOP_COLS = ["count", "expected", "p_adj", "p", "ratio", "set", "ClusterLabel", "ClusterSize", "ClusterType",
                  "ClusterNegLog10P", "ClusterSummit"]
MAPS_HEADER = ["chr1", "start1", "end1", "chr2", "start2", "end2", "count", "expected", "fdr", "ClusterLabel",
               "ClusterSize", "ClusterType", "ClusterNegLog10P", "ClusterSummit"]


@pytest.fixture(scope="module")
def mapsdata(tmp_path_factory):
    d = tmp_path_factory.mktemp("mapsin")
    cool, short, feats, recs = maps_inputs(d)
    return {"cool": cool, "short": short, "features": feats, "recs": recs, "dir": d}


def _maps(m, recs=None, **kw):
    kw = {"features": m["features"], "chroms": MAPS_CHROMS, "short": m["short"], **kw}
    return _run(gb.maps, kw.pop("src", m["cool"]), Loci.from_records(m["recs"] if recs is None else recs), **kw)


def _keys(P):
    c1, s1, _, _, s2, _ = _ends(P)
    return list(zip(c1, s1.tolist(), s2.tolist()))


@pytest.fixture(scope="module")
def mp(mapsdata):
    """Defaults apart from chroms / short; the peaks include three rows on chr7, which the matrix lacks."""
    return _maps(mapsdata, mapsdata["recs"] + HICHIP_OFF_MATRIX)


def test_maps_returns_its_result_with_the_documented_tables(mp):
    r = mp[0]
    assert isinstance(r, gb.loops.MAPS)
    _check_table(r.tested, MAPS_TESTED_COLS)
    _check_table(r.significant, MAPS_SIG_COLS)
    _check_table(r.loops, MAPS_LOOP_COLS)
    t = r.tested.cols
    assert t["peak1"].dtype == np.int8 and t["peak2"].dtype == np.int8
    assert t["count"].dtype == np.int64 and t["dist"].dtype == np.int64
    g = r.tested.genome
    assert r.significant.genome is g and r.loops.genome is g
    assert list(g.names) == MAPS_CHROMS and g.sizes == {}
    assert r.binsize == B and r.fdr_label == "2"
    assert set(r.timings) == {"features", "pairs", "covariates", "regression", "calls"}
    assert isinstance(r.fits, pd.DataFrame) and isinstance(r.qc, pd.DataFrame)
    assert {"chrom", "set", "n", "n_na", "n_refit", "iter1", "iter2", "error"} <= set(r.fits.columns)
    assert any(c.startswith("pass1_") for c in r.fits.columns) and any(c.startswith("pass2_") for c in r.fits.columns)
    assert sorted(zip(r.fits["chrom"], r.fits["set"])) == sorted((c, s) for c in MAPS_CHROMS for s in ("AND", "XOR"))
    assert list(r.qc.columns) == ["chrom", "AND_set", "XOR_set", "NOT_set"]
    text = re.sub(r"[,_]", "", repr(r))
    for n in (len(r.tested), len(r.significant), len(r.loops), B):
        assert str(n) in text


def test_maps_tested_pairs_follow_the_page(mp, mapsdata):
    r = mp[0]
    t = r.tested
    c1, s1, e1, c2, s2, e2 = _ends(t)
    assert (s1 % B == 0).all() and (e1 - s1 == B).all() and (e2 - s2 == B).all() and (s1 < s2).all()
    dist = t.cols["dist"]
    np.testing.assert_array_equal(dist, (s2 - s1) // B)
    assert ((dist > 1) & (dist * B <= 1_000_000)).all()
    np.testing.assert_array_equal(t.cols["count"], _pixel_counts(mapsdata["cool"], t))       # raw counts
    for k, s in ((1, s1), (2, s2)):                                    # the short counts given
        want = [mapsdata["short"][c][x // B] for c, x in zip(c1, s.tolist())]
        np.testing.assert_array_equal(t.cols[f"short_count{k}"], want)
    pk = {(c, s // B * B) for c, s, _ in mapsdata["recs"]}
    p1 = np.array([(c, x) in pk for c, x in zip(c1, s1.tolist())])
    p2 = np.array([(c, x) in pk for c, x in zip(c1, s2.tolist())])
    np.testing.assert_array_equal(t.cols["peak1"], p1)
    np.testing.assert_array_equal(t.cols["peak2"], p2)
    np.testing.assert_array_equal(t.cols["set"], np.where(p1 & p2, "AND", "XOR"))
    # row order: chromosomes in `chroms` order; AND by (bin1, bin2), then XOR with the peak at bin1 first
    rank = {c: i for i, c in enumerate(MAPS_CHROMS)}
    group = np.array([rank[c] for c in c1]) * 3 + np.where(p1 & p2, 0, np.where(p1, 1, 2))
    assert (np.diff(group) >= 0).all()
    for c in MAPS_CHROMS:
        a = (c1 == c) & p1 & p2
        assert np.array_equal(np.lexsort((s2[a], s1[a])), np.arange(a.sum()))


def test_maps_calls_follow_the_cutoffs(mp):
    r = mp[0]
    t, S, L = r.tested.cols, r.significant, r.loops
    with np.errstate(divide="ignore", invalid="ignore"):
        ok = (t["count"] >= 12) & (t["ratio"] >= 2.0) & (-np.log10(t["p_adj"]) > 2.0)
    tk = _keys(r.tested)
    assert set(_keys(S)) == {k for k, o in zip(tk, ok) if o}
    keep = (S.cols["label"] != 0) | (S.cols["p_adj"] < 1e-4)
    assert set(_keys(L)) == {k for k, o in zip(_keys(S), keep) if o}
    single = S.cols["label"] == 0
    assert set(S.cols["ClusterType"][single]) <= {"Singleton"}
    assert set(S.cols["ClusterType"][~single]) <= {"SharpPeak", "BroadPeak"}
    summit = dict(zip(_keys(L), L.cols["ClusterSummit"]))
    for k, ty in zip(_keys(L), L.cols["ClusterType"]):
        if ty == "Singleton":
            assert summit[k] == 1.0
    got = set(_keys(L))
    for c, pl in MAPS_PLANTED.items():
        for a, b in pl:
            assert (c, a * B, b * B) in got


def test_maps_cutoff_keywords(mapsdata, mp):
    r, *_ = _maps(mapsdata, min_count=63, min_ratio=30.0, fdr_cutoff=40.0, verbose=False)
    t = mp[0].tested.cols
    with np.errstate(divide="ignore", invalid="ignore"):
        ok = (t["count"] >= 63) & (t["ratio"] >= 30.0) & (-np.log10(t["p_adj"]) > 40.0)
    assert 0 < ok.sum() < len(mp[0].significant)
    assert set(_keys(r.significant)) == {k for k, o in zip(_keys(mp[0].tested), ok) if o}
    assert r.fdr_label == "40"


def test_maps_prints_one_line_and_reports_each_step(mp):
    lines, calls = mp[1], mp[3]
    assert len(lines) == 1
    assert calls == [(k, 5) for k in range(1, 6)]


def test_maps_failed_fit_gives_nan_rows_an_error_and_one_warning(mapsdata, mp):
    r = mp[0]
    bad = (r.fits["chrom"] == "chr3") & (r.fits["set"] == "AND")
    err = r.fits["error"]
    assert isinstance(err[bad].iloc[0], str) and err[bad].iloc[0]
    assert err[~bad].isna().all() or (err[~bad].fillna("") == "").all()
    c1 = r.tested.anchors.chroms[r.tested.a].astype(str)
    rows = (c1 == "chr3") & (r.tested.cols["set"] == "AND")
    assert rows.sum() == 1
    for k in ("expected", "ratio", "p", "p_adj"):
        assert np.isnan(r.tested.cols[k][rows]).all() and np.isfinite(r.tested.cols[k][~rows]).all()
    # alone (no peak off the matrix), the failed fit gives exactly one warning, with the count
    _, _, msgs, _ = _maps(mapsdata, verbose=False)
    assert len(msgs) == 1 and _count_in(msgs[0], 1)


def test_maps_peaks_off_the_matrix_give_one_warning_with_the_count(mapsdata, mp):
    on = [x for x in mapsdata["recs"] if x[0] != "chr3"]
    _, _, msgs, _ = _maps(mapsdata, on, chroms=["chr1", "chr2"], verbose=False)
    assert msgs == []
    _, _, msgs, _ = _maps(mapsdata, on + HICHIP_OFF_MATRIX, chroms=["chr1", "chr2"], verbose=False)
    assert len(msgs) == 1 and _count_in(msgs[0], len(HICHIP_OFF_MATRIX))
    assert len(mp[2]) == 2                                           # the off-matrix peaks and the failed fit


def test_maps_chroms_restricts_the_chromosomes(mapsdata, mp):
    on = [x for x in mapsdata["recs"] if x[0] == "chr2"]
    r, *_ = _maps(mapsdata, on, chroms=["chr2"], verbose=False)
    for P in (r.tested, r.significant, r.loops):
        assert len(P) and _only(P, ["chr2"])
    full = mp[0].tested
    sub = full.take(np.flatnonzero(full.anchors.chroms[full.a].astype(str) == "chr2"))
    # fits are per chromosome x set; p_bonferroni's denominator (the pairs of every chromosome) is not
    pd.testing.assert_frame_equal(r.tested.to_pandas().drop(columns="p_bonferroni"),
                                  sub.to_pandas().drop(columns="p_bonferroni"))


def test_maps_takes_a_contacts(mapsdata, mp):
    r, *_ = _maps(mapsdata, mapsdata["recs"] + HICHIP_OFF_MATRIX, src=gb.Contacts.open(mapsdata["cool"]),
                  verbose=False)
    _same_table(r.tested, mp[0].tested)
    _same_table(r.loops, mp[0].loops)


@pytest.mark.parametrize("kind", ["frame", "records", "path"])
def test_maps_peaks_must_be_a_loci(mapsdata, kind, tmp_path):
    with pytest.raises(TypeError, match=LOCI_CTOR):
        gb.maps(mapsdata["cool"], _not_loci(kind, mapsdata["recs"], tmp_path), features=mapsdata["features"],
                chroms=MAPS_CHROMS, short=mapsdata["short"], verbose=False)


def test_maps_peaks_in_another_naming_style_raise(mapsdata):
    with pytest.raises(ValueError, match="rename_chroms"):
        gb.maps(mapsdata["cool"], _restyled(mapsdata["recs"]), features=mapsdata["features"], chroms=MAPS_CHROMS,
                short=mapsdata["short"], verbose=False)


@pytest.fixture(scope="module")
def maps_pairs(mapsdata):
    """The cooler's long pairs as pairs files, one line per contact: both 5' positions (1-based) inside the pixel's
    bins, at least 9.7 kb apart (all long), strands mixed. One file per layout the page names."""
    c = cooler.Cooler(mapsdata["cool"])
    bins = c.bins()[["chrom", "start"]][:]
    px = c.pixels()[:]
    n = px["count"].to_numpy()
    i, j = np.repeat(px["bin1_id"].to_numpy(), n), np.repeat(px["bin2_id"].to_numpy(), n)
    ch = bins["chrom"].astype(str).to_numpy()[i]
    start = bins["start"].to_numpy()
    k = np.arange(len(i))
    f = pd.DataFrame({"id": [f"r{x}" for x in k], "c1": ch, "p1": start[i] + 101, "c2": ch, "p2": start[j] + 4900,
                      "s1": np.where(k % 2 == 0, "+", "-"), "s2": np.where(k % 3 == 0, "+", "-")})
    d = mapsdata["dir"]
    out = {}
    path = d / "long.pairs"                                          # 4DN / pairtools
    with open(path, "w") as fh:
        fh.write("## pairs format v1.0\n#columns: readID chr1 pos1 chr2 pos2 strand1 strand2\n")
        f[["id", "c1", "p1", "c2", "p2", "s1", "s2"]].to_csv(fh, sep="\t", header=False, index=False)
    out["pairs"] = str(path)
    hp = f[["id", "c1", "p1", "s1", "c2", "p2", "s2"]].assign(size=300, fr1=k % 7, fr2=k % 5, q1=60, q2=42)
    hp.to_csv(d / "long.allValidPairs", sep="\t", header=False, index=False)       # HiC-Pro
    out["allvalidpairs"] = str(d / "long.allValidPairs")
    ju = pd.DataFrame({"id": f["id"], "s1": np.where(f["s1"] == "+", 0, 16), "c1": ch, "p1": f["p1"], "f1": k % 7,
                       "s2": np.where(f["s2"] == "+", 0, 16), "c2": ch, "p2": f["p2"], "f2": k % 5})
    ju.to_csv(d / "long.juicer.txt", sep="\t", header=False, index=False)         # Juicer-like, strands 0 / 16
    out["juicer"] = str(d / "long.juicer.txt")
    return out


@pytest.fixture(scope="module")
def maps_base(mapsdata):
    """The matrix call with the page's peaks only (no rows off the matrix)."""
    return _maps(mapsdata, verbose=False)[0]


@pytest.mark.parametrize("fmt", ["pairs", "allvalidpairs", "juicer"])
def test_maps_reads_a_pairs_file_like_the_matrix_of_its_long_pairs(mapsdata, maps_pairs, maps_base, fmt):
    # the matrix's raw counts are the long-pair counts, and long pairs are binned at their 5' ends
    r, *_ = _maps(mapsdata, src=maps_pairs[fmt], format=fmt, verbose=False)
    _same_table(r.tested, maps_base.tested)
    _same_table(r.loops, maps_base.loops)


def test_maps_pairs_file_batches_and_columns_do_not_change_the_result(mapsdata, maps_pairs, maps_base):
    r, *_ = _maps(mapsdata, src=maps_pairs["pairs"], format="pairs", chunksize=7_777, verbose=False)
    _same_table(r.tested, maps_base.tested)                          # batch boundaries fall inside the file
    r, *_ = _maps(mapsdata, src=maps_pairs["allvalidpairs"], columns=(1, 2, 4, 5), strand_columns=(3, 6),
                  verbose=False)                                     # the HiC-Pro layout given by column
    _same_table(r.tested, maps_base.tested)


def test_maps_features_may_be_a_frame_whose_first_six_columns_are_used(mapsdata, maps_base):
    feats = pd.read_csv(mapsdata["features"], sep="\t", header=None)
    feats[6] = "extra"
    r, *_ = _maps(mapsdata, features=feats, verbose=False)
    _same_table(r.tested, maps_base.tested)


def test_maps_input_errors(mapsdata, tmp_path):
    peaks = Loci.from_records(mapsdata["recs"])
    kw = {"features": mapsdata["features"], "chroms": MAPS_CHROMS, "verbose": False}
    with pytest.raises(ValueError, match="short"):                    # a matrix needs short counts
        gb.maps(mapsdata["cool"], peaks, **kw)
    with pytest.raises(ValueError):                                   # a .cool of another bin size
        gb.maps(mapsdata["cool"], peaks, resolution=10_000, short=mapsdata["short"], **kw)
    pairs = tmp_path / "x.pairs"
    pairs.write_text("r1\tchr1\t100\tchr1\t900\t+\t-\n" "r2\tchr1\t120\tchr1\t50000\tx\t-\n")
    with pytest.raises(ValueError, match="format|bam"):
        gb.maps(str(pairs), peaks, format="bam", **kw)
    with pytest.raises(ValueError, match="strand"):
        gb.maps(str(pairs), peaks, columns=(1, 2, 3, 4), **kw)
    with pytest.raises(ValueError, match="strand|'x'"):              # strand `x` on the second row
        gb.maps(str(pairs), peaks, columns=(1, 2, 3, 4), strand_columns=(5, 6), **kw)


def test_maps_write_produces_maps_bedpe(mp, tmp_path):
    import pathlib
    r = mp[0]
    out = tmp_path / "a" / "b"
    paths = r.write(str(out), "syn.5k", tested=True)
    assert {k: pathlib.Path(v) for k, v in paths.items()} == {"bedpe": out / "syn.5k.2.sig3Dinteractions.bedpe",
                                                              "tested": out / "syn.5k.tested.parquet"}
    lines = open(paths["bedpe"]).read().splitlines()
    assert lines[0].split("\t") == MAPS_HEADER
    rows = [ln.split("\t") for ln in lines[1:]]
    L = r.loops
    assert len(rows) == len(L)
    c1, s1, e1, c2, s2, e2 = _ends(L)
    for k, row in enumerate(rows):
        assert row[:6] == [c1[k], str(s1[k]), str(s1[k] + B), c2[k], str(s2[k]), str(s2[k] + B)]
        assert row[6] == str(int(L.cols["count"][k])) and row[10] == str(int(L.cols["ClusterSize"][k]))
        assert row[9] == str(L.cols["ClusterLabel"][k]) and row[11] == str(L.cols["ClusterType"][k])
        for i, key in ((7, "expected"), (8, "p_adj"), (12, "ClusterNegLog10P"), (13, "ClusterSummit")):
            assert "e" not in row[i].lower() or row[i] in ("Inf", "-Inf")      # never in exponent form
            assert float(row[i]) == pytest.approx(float(L.cols[key][k]), rel=1e-14, abs=0)
    _same_table(Pairs.load(paths["tested"]), r.tested)
    assert set(r.write(str(tmp_path / "plain"), "p")) == {"bedpe"}


def test_maps_with_no_call_gives_empty_tables_and_a_header_only_file(mapsdata, tmp_path):
    r, *_ = _maps(mapsdata, min_count=10 ** 6, verbose=False)
    assert len(r.tested) > 0 and len(r.significant) == 0 and len(r.loops) == 0
    assert set(r.significant.cols) == set(MAPS_SIG_COLS) and set(r.loops.cols) == set(MAPS_LOOP_COLS)
    lines = open(r.write(str(tmp_path), "e")["bedpe"]).read().splitlines()
    assert lines == ["\t".join(MAPS_HEADER)]


# ── Mustache ──────────────────────────────────────────────────────────────────

MUSTACHE_COLS = ["count", "balanced", "p", "FDR", "scale"]
MUSTACHE_HEADER = ["BIN1_CHR", "BIN1_START", "BIN1_END", "BIN2_CHROMOSOME", "BIN2_START", "BIN2_END", "FDR",
                   "DETECTION_SCALE"]


@pytest.fixture(scope="module")
def mcool(tmp_path_factory):
    """test_mustache.py's cooler, plus a bin-table column `w2` of non-unit weights."""
    import h5py
    d = tmp_path_factory.mktemp("mustache")
    path = d / "syn.cool"
    mustache_cool(path)
    with h5py.File(path, "r+") as h5:
        nb = h5["bins/start"].shape[0]
        h5["bins"].create_dataset("w2", data=1 + 0.5 * np.sin(np.arange(nb) / 7.0))
    return str(path)


@pytest.fixture(scope="module")
def mu(mcool):
    return _run(gb.mustache, mcool, workers=1)


def test_mustache_returns_its_result_with_the_documented_table(mu):
    r = mu[0]
    assert isinstance(r, gb.loops.Mustache)
    _check_table(r.loops, MUSTACHE_COLS)
    assert r.loops.cols["count"].dtype == np.int64
    assert r.loops.genome.sizes == {"chr1": 10_000_000, "chr2": 800_000}
    assert r.binsize == B and r.pt == 0.2
    assert r.max_distance == 2_000_000                               # None: 200*res < 2 Mb < 2000*res
    assert set(r.timings) == {"read", "normalize", "scale space", "tables"}
    text = re.sub(r"[,_]", "", repr(r))
    for s in (str(len(r.loops)), "0.2", str(B), "2000000"):
        assert s in text


def test_mustache_loops_follow_the_page(mu, mcool):
    L = mu[0].loops
    assert len(L)
    c1, s1, e1, c2, s2, e2 = _ends(L)
    assert set(c1) == {"chr1"}                                       # chr2 is under 1 Mb: not scanned by default
    assert (s1 % B == 0).all() and (e1 - s1 == B).all() and (e2 - s2 == B).all()
    assert (s2 - s1 <= 2_000_000).all()
    np.testing.assert_array_equal(L.cols["count"], _pixel_counts(mcool, L))   # raw contacts of the pixel
    np.testing.assert_array_equal(L.cols["balanced"], L.cols["count"])      # unit weights
    assert (L.cols["FDR"] < 0.2).all()
    planted = {(a * B, b * B) for a, b in MUSTACHE_PLANTED if b - a <= 100}
    assert planted <= set(zip(s1.tolist(), s2.tolist()))


def test_mustache_prints_one_line_and_reports_each_step(mu):
    lines, calls = mu[1], mu[3]
    assert len(lines) == 1 and lines[0].startswith("[mustache]")
    assert calls == [(k, 4) for k in range(1, 5)]


def test_mustache_workers_do_not_change_the_result(mu, mcool):
    r, *_ = _run(gb.mustache, mcool, workers=2, verbose=False)
    _same_table(r.loops, mu[0].loops)


@pytest.mark.parametrize("src", ["Contacts", "path at its own resolution"])
def test_mustache_takes_a_contacts_or_a_path(mu, mcool, src):
    if src == "Contacts":
        r, *_ = _run(gb.mustache, gb.Contacts.open(mcool), workers=1, verbose=False)
    else:
        r, *_ = _run(gb.mustache, mcool, resolution=B, workers=1, verbose=False)
    _same_table(r.loops, mu[0].loops)


def test_mustache_balance_names_the_weights(mcool):
    import h5py
    with h5py.File(mcool, "r") as h5:
        w = h5["bins/w2"][:]
    r, *_ = _run(gb.mustache, mcool, balance="w2", workers=1, verbose=False)
    L = r.loops
    assert len(L)
    i = L.anchors.starts[L.a] // B                                   # chr1 is the first chromosome: bin = start / B
    j = L.anchors.starts[L.b] // B
    np.testing.assert_allclose(L.cols["balanced"], L.cols["count"] * w[i] * w[j], rtol=1e-12)
    raw, *_ = _run(gb.mustache, mcool, balance=False, workers=1, verbose=False)
    assert len(raw.loops)
    np.testing.assert_array_equal(raw.loops.cols["balanced"], raw.loops.cols["count"])


def test_mustache_max_distance_is_clamped(mcool):
    # expected values from Mustache 1.3.3 (mustache.py:1006-1015, an elif chain): below 200*res -> 200*res;
    # above 10000*res -> 10000*res; else above 10 Mb -> 10 Mb; otherwise kept
    for given, want in ((10_000, 200 * B), (3_000_000, 3_000_000), (20_000_000, 10_000_000),
                        (10 ** 9, 10_000 * B)):
        r, *_ = _run(gb.mustache, mcool, chroms="chr2", max_distance=given, workers=1, verbose=False)
        assert r.max_distance == want, given


def test_mustache_with_no_loop_gives_an_empty_table_and_a_header_only_file(mcool, tmp_path):
    r, *_ = _run(gb.mustache, mcool, chroms="chr2", workers=1, verbose=False)   # < 10,000 tested pixels
    assert len(r.loops) == 0 and set(r.loops.cols) == set(MUSTACHE_COLS)
    assert open(r.write(str(tmp_path), "e")["loops"]).read().splitlines() == ["\t".join(MUSTACHE_HEADER)]


def test_mustache_input_errors(mcool):
    for pt in (0.0, 1.5):
        with pytest.raises(ValueError):
            gb.mustache(mcool, pt=pt, workers=1, verbose=False)
    with pytest.raises(ValueError, match="chr9"):
        gb.mustache(mcool, chroms=["chr9"], workers=1, verbose=False)
    with pytest.raises(ValueError, match="rename_chroms"):
        gb.mustache(mcool, chroms=["1"], workers=1, verbose=False)
    with pytest.raises(ValueError, match="KR"):
        gb.mustache(mcool, balance="KR", workers=1, verbose=False)
    with pytest.raises(ValueError):
        gb.mustache(mcool, resolution=10_000, workers=1, verbose=False)   # a .cool of 5 kb


def test_mustache_write_produces_mustaches_tsv(mu, tmp_path):
    import pathlib
    r = mu[0]
    out = tmp_path / "a" / "b"
    paths = r.write(str(out), "syn")
    assert {k: pathlib.Path(v) for k, v in paths.items()} == {"loops": out / "syn.tsv"}
    lines = open(paths["loops"]).read().splitlines()
    assert lines[0].split("\t") == MUSTACHE_HEADER
    L = r.loops
    c1, s1, e1, c2, s2, e2 = _ends(L)
    want = [[c1[k], str(s1[k]), str(e1[k]), c2[k], str(s2[k]), str(e2[k]), repr(float(L.cols["FDR"][k])),
             repr(float(L.cols["scale"][k]))] for k in range(len(L))]
    assert [ln.split("\t") for ln in lines[1:]] == want


# ── HiCCUPS ───────────────────────────────────────────────────────────────────

HIC_COLS = ["count", "expected", "peak", "expectedBL", "expectedDonut", "expectedH", "expectedV", "binBL",
            "binDonut", "binH", "binV", "fdrBL", "fdrDonut", "fdrH", "fdrV", "fdr", "resolution"]
HIC_POST = HIC_COLS + ["numCollapsed", "centroid1", "centroid2", "radius"]
HIC_HEADER = ["#chr1", "x1", "x2", "chr2", "y1", "y2", "name", "score", "strand1", "strand2", "color"]
HIC_INT_COLS = {"numCollapsed", "centroid1", "centroid2", "radius"}   # Juicer writes these as integers


@pytest.fixture(scope="module")
def hic(tmp_path_factory):
    d = tmp_path_factory.mktemp("hiccups")
    path = d / "syn.mcool"
    hiccups_mcool(path)
    return str(path)


@pytest.fixture(scope="module")
def hc(hic):
    return _run(gb.hiccups, hic, resolutions=HICCUPS_RES)


def _tables(r):
    return [("loops", r.loops)] + [(f"{k} {res}", getattr(r, k)[res]) for k in ("pixels", "enriched")
                                   for res in getattr(r, k)]


def test_hiccups_returns_its_result_with_the_documented_tables(hc):
    r = hc[0]
    assert isinstance(r, gb.loops.HiCCUPS)
    for name in ("pixels", "enriched", "thresholds", "params"):
        assert list(getattr(r, name)) == list(HICCUPS_RES), name    # one key per resolution, in order
    _check_table(r.loops, HIC_POST)
    for res in HICCUPS_RES:
        _check_table(r.pixels[res], HIC_POST)
        _check_table(r.enriched[res], HIC_COLS)
        th = r.thresholds[res]
        assert isinstance(th, pd.DataFrame) and list(th.columns) == ["BL", "Donut", "H", "V"]
    g = r.loops.genome
    assert g.sizes == HICCUPS_SIZES
    for name, P in _tables(r):
        assert P.genome is g, name
        assert P.cols["count"].dtype == np.int64, name
        np.testing.assert_array_equal(P.cols["expected"], P.cols["expectedDonut"])
    assert r.params[25000] == {"peak_width": 1, "window": 3, "cluster_radius": 50_000, "fdr": 0.1,
                               "region_width": 472, "restrict": True}
    assert r.params[10000] == {"peak_width": 2, "window": 5, "cluster_radius": 20_000, "fdr": 0.1,
                               "region_width": 472, "restrict": True}
    assert len(r.timings) == 5 * len(HICCUPS_RES) + 1 and "merge" in r.timings
    for res in HICCUPS_RES:
        assert f"read {res}" in r.timings and f"expected {res}" in r.timings
    text = re.sub(r"[,_]", "", repr(r))
    for n in [len(r.loops)] + [len(r.pixels[res]) for res in HICCUPS_RES]:
        assert str(n) in text


def test_hiccups_tables_hold_bins_of_their_resolution_and_raw_counts(hc, hic):
    r = hc[0]
    for res in HICCUPS_RES:
        for P in (r.pixels[res], r.enriched[res]):
            assert len(P) and (P.cols["resolution"] == res).all()
            _, s1, e1, _, s2, e2 = _ends(P)
            assert (s1 % res == 0).all() and (e1 - s1 == res).all() and (e2 - s2 == res).all()
            np.testing.assert_array_equal(P.cols["count"], _pixel_counts(f"{hic}::resolutions/{res}", P))
    _, s1, e1, _, s2, e2 = _ends(r.loops)
    res = r.loops.cols["resolution"]
    assert set(np.unique(res)) <= set(HICCUPS_RES)
    assert (e1 - s1 == res).all() and (e2 - s2 == res).all() and (s1 % res == 0).all()
    found = list(zip(*_ends(r.loops)[:2], _ends(r.loops)[4]))
    for c, a, b in HICCUPS_LOOPS:
        assert any(x == c and abs(p - a) <= 25_000 and abs(q - b) <= 25_000 for x, p, q in found), (c, a, b)


def test_hiccups_prints_one_line_and_reports_each_step(hc):
    lines, calls = hc[1], hc[3]
    assert len(lines) == 1
    n = 5 * len(HICCUPS_RES) + 1
    assert calls == [(k, n) for k in range(1, n + 1)]


def test_hiccups_workers_do_not_change_the_result(hc, hic):
    r, *_ = _run(gb.hiccups, hic, resolutions=HICCUPS_RES, workers=2, verbose=False)
    for (name, P), (_, Q) in zip(_tables(r), _tables(hc[0])):
        pd.testing.assert_frame_equal(P.to_pandas(), Q.to_pandas(), obj=name)


@pytest.mark.parametrize("form", ["Contacts", "dict of paths", "dict of Contacts"])
def test_hiccups_takes_a_contacts_or_one_matrix_per_resolution(hc, hic, form):
    if form == "Contacts":
        src = gb.Contacts.open(hic, resolution=10_000)
    elif form == "dict of paths":
        src = {res: f"{hic}::resolutions/{res}" for res in HICCUPS_RES}
    else:
        src = {res: gb.Contacts.open(hic, resolution=res) for res in HICCUPS_RES}
    r, *_ = _run(gb.hiccups, src, resolutions=HICCUPS_RES, verbose=False)
    for (name, P), (_, Q) in zip(_tables(r), _tables(hc[0])):
        pd.testing.assert_frame_equal(P.to_pandas(), Q.to_pandas(), obj=name)


def test_hiccups_chroms_restricts_the_search(hic):
    r, *_ = _run(gb.hiccups, hic, resolutions=(10_000,), chroms=["chr2"], verbose=False)
    assert len(r.loops)
    for name, P in _tables(r):
        assert _only(P, ["chr2"]), name


def test_hiccups_with_no_searched_chromosome_gives_empty_tables_and_header_only_files(hic, tmp_path):
    # chr3 has 40 bins at 25 kb: a chromosome needs more than 40 bins to be searched
    r, *_ = _run(gb.hiccups, hic, resolutions=(25_000,), chroms=["chr3"], verbose=False)
    for name, P in _tables(r):
        assert len(P) == 0, name
    assert set(r.loops.cols) == set(HIC_POST) and set(r.enriched[25_000].cols) == set(HIC_COLS)
    paths = r.write(str(tmp_path))
    for key in ("enriched_25000", "postprocessed_25000", "merged"):
        lines = open(paths[key]).read().splitlines()
        assert len(lines) == 2 and lines[0].split("\t")[:11] == HIC_HEADER, key


def test_hiccups_balance(hic):
    raw, *_ = _run(gb.hiccups, hic, resolutions=(10_000,), chroms=["chr1"], balance=False, verbose=False)
    e = raw.enriched[10_000]
    assert len(e)
    np.testing.assert_array_equal(e.cols["count"], _pixel_counts(f"{hic}::resolutions/10000", e))
    with pytest.raises(ValueError, match="KR"):
        gb.hiccups(hic, resolutions=(10_000,), balance="KR", verbose=False)


def test_hiccups_resolution_parameters(hic):
    with pytest.raises(ValueError, match="peak_width"):             # 20 kb has no Juicer defaults
        gb.hiccups(hic, resolutions=(20_000,), verbose=False)
    for pw, win in ((3, 3), (0, 3), (2, 20)):                        # needs 0 < peak_width < window < 20
        with pytest.raises(ValueError):
            gb.hiccups(hic, resolutions=(20_000,), peak_width=pw, window=win, cluster_radius=40_000, verbose=False)
    r, *_ = _run(gb.hiccups, hic, resolutions=(20_000,), chroms=["chr2"], peak_width=1, window=3,
                 cluster_radius=40_000, verbose=False)
    assert r.params[20_000]["peak_width"] == 1 and r.params[20_000]["window"] == 3
    assert r.params[20_000]["cluster_radius"] == 40_000
    with pytest.raises(ValueError):                                  # a matrix whose bin size is not the resolution
        gb.hiccups({25_000: f"{hic}::resolutions/10000"}, resolutions=(25_000,), verbose=False)


def test_hiccups_per_resolution_parameters_and_tiles(hic):
    kw = {"resolutions": HICCUPS_RES, "chroms": ["chr2"], "restrict": False, "matrix_size": 300, "verbose": False}
    r, *_ = _run(gb.hiccups, hic, fdr={25000: 0.05, 10000: 0.2}, peak_width={25000: 1, 10000: 3}, **kw)
    assert r.params[25000] == {"peak_width": 1, "window": 3, "cluster_radius": 50_000, "fdr": 0.05,
                               "region_width": 260, "restrict": False}           # matrix_size - 40
    assert r.params[10000] == {"peak_width": 3, "window": 5, "cluster_radius": 20_000, "fdr": 0.2,
                               "region_width": 260, "restrict": False}
    s, *_ = _run(gb.hiccups, hic, fdr=[0.05, 0.2], peak_width=(1, 3), **kw)     # a sequence in `resolutions` order
    assert s.params == r.params
    for (name, P), (_, Q) in zip(_tables(s), _tables(r)):
        pd.testing.assert_frame_equal(P.to_pandas(), Q.to_pandas(), obj=name)


def _java_float(x):
    """Java's Float.toString of a float32 value (the shortest repr that round-trips through float32)."""
    x = np.float32(x)
    if np.isnan(x):
        return "NaN"
    if np.isinf(x):
        return "Infinity" if x > 0 else "-Infinity"
    a = abs(float(x))
    if a == 0:
        return "-0.0" if np.signbit(x) else "0.0"
    if 1e-3 <= a < 1e7:
        s = np.format_float_positional(x, unique=True, trim="0")
        return s if "." in s else s + ".0"
    m, e = np.format_float_scientific(x, unique=True, trim="0").split("e")
    return (m if "." in m else m + ".0") + "E" + str(int(e))


def test_hiccups_write_produces_juicers_files(hc, tmp_path):
    import pathlib
    r = hc[0]
    out = tmp_path / "a" / "b"
    paths = r.write(str(out), "x_")
    keys = [f"{k}_{res}" for res in HICCUPS_RES for k in ("enriched", "thresholds", "postprocessed")] + ["merged"]
    assert list(paths) == keys
    names = {"merged": "x_merged_loops.bedpe"}
    for res in HICCUPS_RES:
        names.update({f"enriched_{res}": f"x_enriched_pixels_{res}.bedpe",
                      f"thresholds_{res}": f"x_fdr_thresholds_{res}",
                      f"postprocessed_{res}": f"x_postprocessed_pixels_{res}.bedpe"})
    assert {k: pathlib.Path(v) for k, v in paths.items()} == {k: out / v for k, v in names.items()}
    tables = {"merged": (r.loops, "0,255,255")}
    for res in HICCUPS_RES:
        tables[f"enriched_{res}"] = (r.enriched[res], "0,0,0")
        tables[f"postprocessed_{res}"] = (r.pixels[res], "0,255,255")
    for key, (P, colour) in tables.items():
        lines = open(paths[key]).read().splitlines()
        assert lines[0].split("\t")[:11] == HIC_HEADER and lines[1] == "# juicer_tools version 2.13.06"
        rows = [ln.split("\t") for ln in lines[2:]]
        assert len(rows) == len(P)
        header = lines[0].split("\t")
        c1, s1, e1, c2, s2, e2 = _ends(P)
        ints = [(i, h) for i, h in enumerate(header) if h in HIC_INT_COLS]
        assert {h for _, h in ints} == (HIC_INT_COLS if "numCollapsed" in P.cols else set()), key
        for k, row in enumerate(rows):
            assert len(row) == len(header)
            assert row[:11] == [c1[k], str(s1[k]), str(e1[k]), c2[k], str(s2[k]), str(e2[k]), ".", ".", ".", ".",
                                colour], key
            for i, h in ints:                                        # Juicer's integer attributes
                assert re.fullmatch(r"-?\d+", row[i]) and int(row[i]) == P.cols[h][k], (key, h)
            floats = [v for i, v in enumerate(row) if i >= 11 and header[i] not in HIC_INT_COLS]
            assert all(re.fullmatch(r"-?(\d+\.\d+(E-?\d+)?|NaN|Infinity)", v) for v in floats), key   # Float.toString
            assert _java_float(P.cols["count"][k]) in floats, key    # the observed count among them
    for res in HICCUPS_RES:
        th = r.thresholds[res]
        rows = [ln.split("\t") for ln in open(paths[f"thresholds_{res}"]).read().splitlines()]
        assert len(rows) == len(th) and [int(x[0]) for x in rows] == list(range(len(th)))
        assert all(len(x) == 5 for x in rows)
        got = np.sort(np.array([[float(v) for v in x[1:]] for x in rows]), axis=1)
        np.testing.assert_allclose(got, np.sort(th[["BL", "Donut", "H", "V"]].to_numpy(float), axis=1), rtol=1e-6)
    assert set(r.write(str(tmp_path / "noprefix"))) == set(keys)
    assert (tmp_path / "noprefix" / "merged_loops.bedpe").exists()


# ── result objects ────────────────────────────────────────────────────────────

def test_result_fields_are_settable_and_write_reads_them(fit, mp, mu, hc, tmp_path):
    import copy
    import dataclasses
    for r in (fit[0], mp[0], mu[0], hc[0]):
        assert dataclasses.is_dataclass(r)
    f = copy.copy(fit[0])
    f.qvalue = 0.5
    f.loops = f.loops.take(slice(0, 2))                              # not re-validated against tested
    p = f.write(str(tmp_path / "f"), "s")
    assert p["igv"].endswith("s.interactions_FitHiC_Q0.5_IGV.bedpe")
    assert len(open(p["igv"]).read().splitlines()) == 2
    m = copy.copy(mp[0])
    m.fdr_label = "x"
    assert m.write(str(tmp_path / "m"), "s")["bedpe"].endswith("s.x.sig3Dinteractions.bedpe")
    u = copy.copy(mu[0])
    u.loops = u.loops.take(slice(0, 1))
    assert len(open(u.write(str(tmp_path / "u"), "s")["loops"]).read().splitlines()) == 2
    h = copy.copy(hc[0])
    h.loops = h.loops.take(slice(0, 1))
    assert len(open(h.write(str(tmp_path / "h"))["merged"]).read().splitlines()) == 3

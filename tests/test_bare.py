"""Objects combine: set algebra, joins, columns, where, measure and profile, sample, shuffle,
attach and promoters(by=), each checked against a computation by hand or by brute force."""
import warnings

import numpy as np
import pandas as pd
import pytest

import genomeblocks as gb
from genomeblocks.backends.cooler import write_cool

SIZES = {"chr1": 103_000, "chr2": 52_500}
RES = 5000


def _loci(rng, n, width=(60, 3000)):
    rows = set()
    while len(rows) < n:
        chrom = "chr1" if rng.random() < 0.7 else "chr2"
        s = int(rng.integers(0, SIZES[chrom] - 4000))
        rows.add((chrom, s, s + int(rng.integers(*width))))
    return gb.Loci.from_records(sorted(rows)).sort()


def _pairs(rng, n):
    rows = set()
    while len(rows) < n:
        c1, c2 = ("chr1", "chr1") if rng.random() < 0.8 else ("chr1", "chr2")
        s1, s2 = (int(rng.integers(0, 98)) * 1000 for _ in range(2))
        s2 = s2 // 2 if c2 == "chr2" else s2
        if (c1, s1) != (c2, s2):
            rows.add((c1, s1, s1 + 1000, c2, s2, s2 + 1000))
    frame = pd.DataFrame(sorted(rows), columns=["chrom1", "start1", "end1", "chrom2", "start2", "end2"])
    P = gb.Pairs.from_frame(frame, on_duplicate="first")
    P["score"] = rng.uniform(1, 10, len(P))
    P["cf"] = rng.integers(0, 20, len(P)).astype(float)
    return P


@pytest.fixture
def toy():
    rng = np.random.default_rng(11)
    a, b, ar = _loci(rng, 40), _loci(rng, 60), _loci(rng, 30, (200, 800))
    a["sig"] = rng.uniform(0, 5, len(a))
    b["sig"] = rng.uniform(0, 5, len(b))
    b["kind"] = np.where(rng.random(len(b)) < 0.5, "x", "y").astype(object)
    return a, b, ar, _pairs(rng, 120)


# the promoter windows the genes of conftest stand at in a join: 1,000 bases on each side of the start
# of GENE_A (+, 1000), GENE_B (-, 10999) and GENE_C (+, 20000)
WINDOWS = [("chr1", 0, 2001, "+"), ("chr1", 9999, 12000, "-"), ("chr2", 19000, 21001, "+")]


def _over(X, Y):
    """(rows of X, rows of Y): True where the two rows overlap, pair by pair."""
    return ((X.chroms[:, None] == Y.chroms[None, :]) & (X.starts[:, None] < Y.ends[None, :])
            & (Y.starts[None, :] < X.ends[:, None]))


def _looped(X, Y, P, values=None, same=False):
    """(n, s): per row of X and row of Y the number of loops with one end on each, and the sum of
    ``values`` over those loops, loop by loop; a table with itself has an empty diagonal."""
    mx, my = _over(X, P.anchors), _over(Y, P.anchors)
    n, s = np.zeros((len(X), len(Y)), int), np.zeros((len(X), len(Y)))
    for k, (i, j) in enumerate(zip(P.a, P.b)):
        joins = np.outer(mx[:, i], my[:, j]) | np.outer(mx[:, j], my[:, i])
        if same:
            np.fill_diagonal(joins, False)
        n += joins
        if values is not None:
            s[joins] += values[k]
    return n, s


def _same_rows(x: gb.Loci, y: gb.Loci):
    assert list(x.uid) == list(y.uid)


# ── 1. set algebra ─────────────────────────────────────────────────────────

def test_and_minus_keep_the_left_rows_and_columns_for_every_right_hand_kind(toy, genes):
    a, b, ar, P = toy
    over = np.array([any(c == c2 and s < e2 and s2 < e for c2, s2, e2 in zip(b.chroms, b.starts, b.ends))
                     for c, s, e in zip(a.chroms, a.starts, a.ends)])
    hit = a & b
    assert isinstance(hit, gb.Loci) and list(hit.uid) == list(a.uid[over])
    assert np.array_equal(hit["sig"], a["sig"][over])                    # the left rows carry their columns
    _same_rows(a - b, a.take(~over))
    used = np.unique(np.concatenate([P.a, P.b]))                         # either anchor of a loop
    anchor = a.overlap_any(P.anchors.take(used))
    _same_rows(a & P, a.take(anchor))
    _same_rows(a - P, a.take(~anchor))
    _same_rows(a & "chr1:0-20,000", a.take((a.chroms == "chr1") & (a.starts < 20_000)))
    _same_rows(a & gb.Locus("chr1", 0, 20_000), a & "chr1:0-20,000")
    cre = gb.Loci.from_records([("chr1", 0, 100), ("chr1", 900, 1100), ("chr1", 10_500, 10_600), ("chr2", 19_500, 19_600)])
    near = _over(cre, gb.Loci.from_records(WINDOWS)).any(1)            # genes stand at their promoter
    _same_rows(cre & genes, cre.take(near))
    _same_rows(cre - genes, cre.take(~near))


def test_union_and_xor_take_the_same_right_hand_kinds(toy):
    a, b, ar, P = toy
    used = P.anchors.take(np.unique(np.concatenate([P.a, P.b])))
    _same_rows(a | P, a | used)
    _same_rows(a ^ P, a ^ used)
    _same_rows(a | "chr2:1-50", a | gb.Loci.from_records([("chr2", 1, 50)]))


def test_genes_and_pairs_take_and_and_minus(toy, genes):
    a, b, ar, P = toy
    G = genes
    cre = gb.Loci.from_records([("chr1", 0, 100), ("chr1", 9_000, 9_100), ("chr2", 19_500, 19_600)])
    want = sorted(G.genes["gene_name"][_over(gb.Loci.from_records(WINDOWS), cre).any(1)])
    assert want == ["GENE_A", "GENE_C"]
    assert isinstance(G & cre, gb.Genes) and sorted((G & cre).genes["gene_name"]) == want
    assert sorted((G - cre).genes["gene_name"]) == sorted(set(G.genes["gene_name"]) - set(want))
    ma, mb = P.anchors_overlap(b)
    keep = ma | mb
    hit = P & b
    assert isinstance(hit, gb.Pairs) and len(hit) == keep.sum()
    assert np.array_equal(hit["cf"], P["cf"][keep]) and len(P - b) == (~keep).sum()


def test_a_join_on_the_right_is_the_rows_it_reaches_and_the_precedence_holds(toy):
    a, b, ar, P = toy
    left = b & ar
    bare = (b & ar) & a @ P                                              # @ binds tighter than &
    reached = _looped(left, a, P)[0].any(1)
    _same_rows(bare, left.take(reached))
    assert np.array_equal(bare["sig"], left["sig"][reached])
    # by hand: a row of `left` overlaps one anchor of a loop whose other anchor overlaps a row of a
    A = P.anchors
    on_a = A.overlap_any(a)
    other = np.zeros(len(A), bool)
    other[P.b[on_a[P.a]]] = True
    other[P.a[on_a[P.b]]] = True
    _same_rows(bare, left.take(left.overlap_any(A.take(other))))
    _same_rows(b - a @ P, b.take(~b.overlap_any(A.take(other))))
    closed = a @ P @ b                                                   # a closed join: the rows it ends on
    _same_rows(ar & closed, ar & b.take(np.unique(closed.collect()["loci_2"])))


def test_and_on_a_join_answers_with_the_left_object(toy):
    a, b, ar, P = toy
    out = (a @ P) & b
    reached = _looped(a, b, P)[0].any(1)
    assert isinstance(out, gb.Loci) and 0 < reached.sum() < len(a)
    _same_rows(out, a.take(reached))
    assert np.array_equal(out["sig"], a["sig"][reached])


# ── 2. joins ───────────────────────────────────────────────────────────────

def test_a_join_through_pairs_equals_the_join_by_hand(toy):
    a, b, ar, P = toy
    j = a @ P @ b
    n, s = _looped(a, b, P, P["cf"])
    joined = n > 0
    assert isinstance(j, gb.Chain) and len(j) == joined.sum() and joined.any()
    assert np.array_equal(j.array().toarray(), joined)
    assert np.array_equal(j.count(), joined.sum(1))
    v = np.where(joined, s, np.nan)                                       # per pair of rows, the sum of its loops
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)                   # rows joined to nothing: NaN
        want = {"sum": s.sum(1), "max": np.nanmax(v, 1), "min": np.nanmin(v, 1), "mean": np.nanmean(v, 1)}
    for op in ("sum", "max", "min", "mean"):
        mine = getattr(j, op)("cf")
        np.testing.assert_allclose(mine, want[op], rtol=1e-12)
        assert mine.shape == (len(a),)
    np.testing.assert_allclose(j.sum("loci_2.sig"), joined @ b["sig"], rtol=1e-12)
    np.testing.assert_allclose(j @ b["sig"], joined @ b["sig"], rtol=1e-12)
    np.testing.assert_array_equal(j.array("cf").toarray(), s)
    np.testing.assert_array_equal(j.array("n").toarray(), n)


def test_reductions_equal_a_groupby_of_collect(toy):
    a, b, ar, P = toy
    j = a @ P @ b
    t = j.collect()
    assert {"cf", "score", "n", "d", "kind", "loci.sig", "loci_2.sig", "loci.start", "loci_2.start"} <= set(t.columns)
    by = t.groupby("loci")["cf"]
    for op in ("sum", "max", "mean"):
        want = np.full(len(a), 0.0 if op == "sum" else np.nan)
        got = getattr(by, op)()
        want[got.index.to_numpy()] = got.to_numpy()
        np.testing.assert_allclose(getattr(j, op)("cf"), want)
    assert np.array_equal(j.count(), np.bincount(t["loci"], minlength=len(a)))
    with pytest.raises(ValueError, match=r"'sig' is a column of 2 steps .*loci\.sig"):
        j.sum("sig")


def test_a_join_left_open_reads_to_the_other_ends(toy):
    a, b, ar, P = toy
    j = a @ P
    A = P.anchors
    pairs = set()
    for i, (k1, k2) in enumerate(zip(P.a, P.b)):
        for x, y in ((k1, k2), (k2, k1)):
            for r in np.flatnonzero(a.overlap_any(A.take([int(x)]))):
                pairs.add((int(r), int(y)))
    assert len(j) == len(pairs)
    assert np.array_equal(j.count(), np.bincount([r for r, _ in pairs], minlength=len(a)))
    t = j.collect()
    assert set(zip(t["loci"], t["anchors"])) == pairs
    np.testing.assert_array_equal(j.sum("n"), t.groupby("loci")["n"].sum().reindex(range(len(a)), fill_value=0))


def test_overlap_joins_and_longer_routes(toy):
    a, b, ar, P = toy
    assert np.array_equal((a @ b).array().toarray(), _over(a, b))
    route = (_looped(a, b, P)[0] > 0).astype(int) @ _over(b, ar).astype(int) > 0
    j = a @ P @ b @ ar
    assert np.array_equal(j.array().toarray(), route) and route.any()
    np.testing.assert_array_equal(j.count(), route.sum(1))


def test_where_and_top_on_a_join_read_bare_names(toy):
    a, b, ar, P = toy
    j = a @ P @ b
    t = j.collect()
    w = j.where("cf > 5")
    assert len(w) == int((t["cf"] > 5).sum())
    assert len(j.where(kind="x")) == int((t["kind"] == "x").sum())
    with pytest.raises(ValueError, match="names the step|of 2 steps|write"):
        (a @ P @ a).where("sig > 1 and sig < 2").sum("sig")


def test_a_pair_of_one_table_is_listed_once_on_request(toy):
    a, b, ar, P = toy
    j = a @ P @ a
    t, once = j.collect(), j.collect(once=True)
    assert len(t) == 2 * len(once) and (once["loci"] < once["loci_2"]).all()
    assert set(zip(once["loci"], once["loci_2"])) | set(zip(once["loci_2"], once["loci"])) == set(zip(t["loci"], t["loci_2"]))
    np.testing.assert_array_equal(j.count(), (_looped(a, a, P, same=True)[0] > 0).sum(1))   # both directions


# ── 3. columns on a join ───────────────────────────────────────────────────

def test_a_join_takes_a_column_per_joined_pair(toy):
    a, b, ar, P = toy
    j = a @ P @ b
    t = j.collect()
    j["w"] = np.arange(len(t), dtype=float)
    t = j.collect()
    assert np.array_equal(t["w"], np.arange(len(t)))
    np.testing.assert_array_equal(j.sum("w"), t.groupby("loci")["w"].sum().reindex(range(len(a)), fill_value=0))
    assert len(j.where("w < 3")) == 3
    s = a @ P @ a
    v = np.ones(len(s))
    v[0] = 2.0
    with pytest.raises(ValueError, match="one pair"):
        s["w"] = v
    with pytest.raises(ValueError, match="one value per joined pair"):
        j["w"] = np.ones(2)


def test_a_subset_carries_measured_columns(toy, bw_path):
    a, b, ar, P = toy
    near = gb.Loci.from_records([("chr1", 100, 900), ("chr1", 5000, 7000), ("chr1", 12_000, 12_500)])
    near["h"] = near.measure(bw_path)
    for sub in (near & "chr1:0-8,000", near - "chr1:0-1,000", near.where("h > 0"), near.take([1, 2]),
                near.sample(2, seed=1)):
        assert np.array_equal(sub["h"], near["h"][[list(near.uid).index(u) for u in sub.uid]])
    P2 = P.take(np.arange(5))
    assert np.array_equal((P2 & P2.anchors)["cf"], P2["cf"])


# ── 4. where ───────────────────────────────────────────────────────────────

def test_where_takes_an_expression_a_mask_and_keywords(toy, genes):
    a, b, ar, P = toy
    _same_rows(b.where("sig > 2 and chrom == 'chr1'"), b.take((b["sig"] > 2) & (b.chroms == "chr1")))
    _same_rows(b.where(b["sig"] > 2), b.take(b["sig"] > 2))
    _same_rows(b.where(kind="x"), b.take(b["kind"] == "x"))
    _same_rows(b.where(kind=["x", "y"]), b)
    _same_rows(b.where("length > 1000", kind="y"), b.take((b.lengths > 1000) & (b["kind"] == "y")))
    assert len(P.where("cf >= 10")) == int((P["cf"] >= 10).sum())
    assert len(P.where("distance < 20000 and chrom2 == 'chr1'")) == int(((P.distance < 20000) & P.is_cis).sum())
    assert len(P.where(P["score"] > 5)) == int((P["score"] > 5).sum())
    assert list(genes.where(gene_type="lncRNA").genes["gene_name"]) == ["GENE_B"]
    assert list(genes.where("strand == '+'", gene_name=["GENE_A", "GENE_B"]).genes["gene_name"]) == ["GENE_A"]
    with pytest.raises(ValueError, match="one True / False per row"):
        b.where(np.ones(3, bool))
    with pytest.raises(ValueError, match="no column 'nope'"):
        b.where(nope=1)


# ── 5. measure and profile ─────────────────────────────────────────────────

def _stats(path, chrom, start, end, bins=1, stat="mean"):
    from genomeblocks.backends.bigwig import open_bigwig
    h = open_bigwig(path)
    try:
        return h.stats_array(chrom, start, end, n_bins=bins, stat=stat, missing=np.nan) \
            if chrom in h.chroms() else np.full(bins, np.nan)
    finally:
        h.close()


def test_measure_and_profile_read_the_bigwig_as_by_hand(bw_path, bw2_path, genes):
    cre = gb.Loci.from_records([("chr1", 100, 900, "+"), ("chr1", 5000, 7000, "-"), ("chr1", 12_000, 12_501, "-"),
                                ("chr2", 300, 700)])
    rows = list(zip(cre.chroms, cre.starts, cre.ends))
    mids = cre.centers
    sig = gb.Signal.read(bw_path, r=250)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", UserWarning)
        np.testing.assert_array_equal(cre.measure(bw_path), [_stats(bw_path, *x)[0] for x in rows])
        np.testing.assert_array_equal(cre.measure(sig), [_stats(bw_path, c, m - 250, m + 250)[0]
                                                         for c, m in zip(cre.chroms, mids)])
        np.testing.assert_array_equal(cre.measure(sig, r=100, stat="max"),
                                      [_stats(bw_path, c, m - 100, m + 100, stat="max")[0] for c, m in zip(cre.chroms, mids)])
        both = np.array([[np.nan_to_num(_stats(p, *x)[0]) for p in (bw_path, bw2_path)] for x in rows])
        np.testing.assert_array_equal(cre.measure([bw_path, bw2_path], missing=0), both.mean(1))
        p = cre.profile(bw_path, r=1000, bins=10)
        np.testing.assert_array_equal(p[0], _stats(bw_path, "chr1", int(mids[0]) - 1000, int(mids[0]) + 1000, 10))
        assert p.shape == (4, 10) and np.isnan(p[3]).all()
        windows = gb.Loci.from_records(WINDOWS)
        np.testing.assert_array_equal(genes.measure(bw2_path), windows.measure(bw2_path))
    locus = gb.Locus("chr1:5,000-7,000")
    np.testing.assert_array_equal(locus.profile(bw_path, bins=20), _stats(bw_path, "chr1", 5000, 7000, 20))
    assert locus.profile(bw_path, bins=20).shape == (20,)
    with pytest.raises(TypeError, match="unexpected keyword argument 'name'"):
        cre.measure(bw_path, name="x")


@pytest.fixture(scope="module")
def cool(tmp_path_factory):
    rng = np.random.default_rng(3)
    n = 32
    b1, b2, c = rng.integers(0, n, 400), rng.integers(0, n, 400), rng.integers(1, 50, 400)
    d = tmp_path_factory.mktemp("cool")
    write_cool(d / "t.cool", SIZES, RES, b1, b2, c)
    dense = np.zeros((n, n))
    np.add.at(dense, (np.minimum(b1, b2), np.maximum(b1, b2)), c)
    return str(d / "t.cool"), dense + np.triu(dense, 1).T


def _bin(L):
    """The bin of each row's midpoint: chr1 holds bins 0-20, chr2 bins 21-31."""
    return np.where(L.chroms == "chr1", 0, 21) + np.minimum(L.centers // RES, np.where(L.chroms == "chr1", 20, 10))


def test_contacts_of_pairs_and_of_a_join_are_the_pixels_of_the_midpoints(toy, cool):
    a, b, ar, P = toy
    path, dense = cool
    h = gb.Contacts.read(path)
    pb = _bin(P.anchors)
    np.testing.assert_array_equal(P.measure(h), dense[pb[P.a], pb[P.b]])
    np.testing.assert_array_equal(P.measure(path), P.measure(h))
    j = a @ P @ b
    t = j.collect()
    ba, bb = _bin(a), _bin(b)
    np.testing.assert_array_equal(j.measure(h), dense[ba[t["loci"]], bb[t["loci_2"]]])
    j["hic"] = j.measure(h)
    np.testing.assert_array_equal(j.sum("hic"), t.assign(hic=j.measure(h)).groupby("loci")["hic"].sum()
                                  .reindex(range(len(a)), fill_value=0))
    s = a @ P @ a
    ts = s.collect()
    k1, k2 = ba[ts["loci"]], ba[ts["loci_2"]]
    key = np.minimum(k1, k2) * 32 + np.maximum(k1, k2)
    once = (ts["loci"] < ts["loci_2"]).to_numpy()
    n = np.bincount(key[once], minlength=32 * 32)[key]                  # the pairs of rows in each pixel
    np.testing.assert_array_equal(s.measure(h, share=True), np.where(k1 == k2, 0.0, dense[k1, k2] / n))
    s["hic"] = s.measure(h)                                              # both orientations: one value
    np.testing.assert_array_equal(s.collect()["hic"], s.measure(h))


# ── 6. sample, shuffle, attach ─────────────────────────────────────────────

def test_sample_draws_rows_in_table_order(toy):
    a = toy[0]
    s = a.sample(10, seed=7)
    assert len(s) == 10 and set(s.uid) <= set(a.uid) and list(s.uid) == [u for u in a.uid if u in set(s.uid)]
    _same_rows(s, a.sample(10, seed=7))
    with pytest.raises(ValueError, match="between 0 and"):
        a.sample(len(a) + 1)


def test_shuffle_keeps_lengths_strands_columns_and_bounds_and_follows_the_seed():
    A = gb.Assembly.from_sizes({"chr1": 50_000, "chr2": 3_000})
    rng = np.random.default_rng(0)
    L = gb.Loci.from_records([("chr1", int(s), int(s) + int(w), "+-"[int(s) % 2]) for s, w in
                              zip(rng.choice(40_000, 200, replace=False), rng.integers(10, 2_500, 200))], assembly=A)
    L["v"] = np.arange(len(L))
    S = L.shuffle(seed=3)
    assert np.array_equal(S.lengths, L.lengths) and np.array_equal(S.strands, L.strands)
    assert np.array_equal(S["v"], L["v"]) and len(set(S.uid)) == len(S)
    size = np.array([A.sizes[c] for c in S.chroms])
    assert (S.starts >= 0).all() and (S.ends <= size).all()
    _same_rows(S, L.shuffle(seed=3))
    assert list(S.uid) != list(L.shuffle(seed=4).uid)
    assert set(L.shuffle(seed=1, chroms="chr2").chroms) == {"chr2"}
    with pytest.raises(ValueError, match="needs its chromosome sizes"):
        gb.Loci.from_records([("chr1", 1, 5)]).shuffle(seed=0)
    big = gb.Loci.from_records([("chr1", 0, 10), ("chr2", 0, 2_900)], assembly=A)
    on2 = big.shuffle(seed=5, chroms=["chr2"])
    assert list(on2.chroms) == ["chr2", "chr2"] and (on2.ends <= 3_000).all()
    starts = np.concatenate([L.shuffle(seed=i).starts[:1] for i in range(300)])     # spread over the genome
    assert starts.min() < 10_000 and starts.max() > 30_000


def test_attach_matches_on_a_key(toy, genes):
    a = toy[0].take(np.arange(4))
    a["id"] = np.array(["p", "q", "r", "s"], dtype=object)
    t = pd.DataFrame({"id": ["q", "p", "z"], "tpm": [2.0, 1.0, 9.0], "n": [1, 2, 3], "cls": ["B", "A", "C"]})
    out = a.attach(t, on="id")
    np.testing.assert_array_equal(out["tpm"], [1.0, 2.0, np.nan, np.nan])
    np.testing.assert_array_equal(out["n"], [2.0, 1.0, np.nan, np.nan])
    assert list(out["cls"][:2]) == ["A", "B"] and pd.isna(out["cls"][2:]).all()
    assert "tpm" not in a.columns                                        # a new table
    assert a.attach(gb.Table(t), on="id").columns == out.columns
    np.testing.assert_array_equal(a.attach({"id": np.array(["s"]), "x": np.array([5])}, on="id")["x"],
                                  [np.nan] * 3 + [5])
    with pytest.raises(ValueError, match="'q' is in the table 2 times"):
        a.attach(pd.DataFrame({"id": ["q", "q"], "x": [1, 2]}), on="id")
    with pytest.raises(ValueError, match="no column 'nope'"):
        a.attach(t, on="nope")
    P = toy[3].take(np.arange(3))
    P["name"] = np.array(["l1", "l2", "l3"], dtype=object)
    assert np.array_equal(P.attach({"name": ["l3"], "q": [1.5]}, on="name")["q"], [np.nan, np.nan, 1.5], equal_nan=True)
    G = genes.attach(pd.DataFrame({"transcript_id": ["T1", "T1b", "T2"], "tpm": [1.0, 5.0, 3.0]}), on="transcript_id")
    assert "tpm" in G.transcripts and "tpm" not in G.genes
    G2 = genes.attach(pd.DataFrame({"gene_name": ["GENE_C"], "x": [4.0]}), on="gene_name")
    np.testing.assert_array_equal(G2.genes["x"], [np.nan, np.nan, 4.0])


# ── 7. promoters(by=) ──────────────────────────────────────────────────────

def test_promoters_by_pick_the_transcript_with_the_highest_value_on_both_strands(genes):
    # GENE_A (+): T1 starts at 1000, T1b at 2000; GENE_B (-): T2 and T2b; GENE_C: T3 only
    extra = genes.attach(pd.DataFrame({"transcript_id": ["T1", "T1b", "T3"], "tpm": [1.0, 5.0, 2.0]}),
                         on="transcript_id")
    P = extra.promoters(r=100, by="tpm")
    by = dict(zip(P["gene_name"], zip(P.chroms, P.starts, P.ends, P.strand, P["transcript_id"], P["tpm"])))
    assert by["GENE_A"][:5] == ("chr1", 1900, 2101, "+", "T1b") and by["GENE_A"][5] == 5.0
    assert by["GENE_C"][:5] == ("chr2", 19_900, 20_101, "+", "T3")
    rep = genes.tss[int(genes.genes["tss"][1])]                          # GENE_B: no value, its default start
    assert by["GENE_B"][:4] == ("chr1", rep.start - 100, rep.end + 100, "-") and np.isnan(by["GENE_B"][5])
    low = genes.attach(pd.DataFrame({"transcript_id": ["T1", "T1b"], "tpm": [7.0, 5.0]}), on="transcript_id")
    assert low.promoters(r=100, by="tpm").starts.min() == 900          # T1 wins now
    two = _minus_strand_genes()
    Q = two.promoters(r=10, by="tpm")
    assert list(Q["transcript_id"]) == ["M2"] and Q.ends[0] == 5_000 + 10 and Q.strand[0] == "-"
    assert np.array_equal(genes.promoters(r=100).starts, genes.tss.slop(100).starts)   # by=None: as before
    with pytest.raises(ValueError, match="no column 'nope'"):
        genes.promoters(by="nope")


def _minus_strand_genes():
    import tempfile, os
    gtf = ('chr3\tx\tgene\t1001\t9000\t.\t-\t.\tgene_id "M"; gene_name "MINUS"; gene_type "protein_coding";\n'
           'chr3\tx\ttranscript\t1001\t9000\t.\t-\t.\tgene_id "M"; transcript_id "M1"; gene_name "MINUS";\n'
           'chr3\tx\texon\t1001\t9000\t.\t-\t.\tgene_id "M"; transcript_id "M1"; exon_number "1";\n'
           'chr3\tx\ttranscript\t1001\t5000\t.\t-\t.\tgene_id "M"; transcript_id "M2"; gene_name "MINUS";\n'
           'chr3\tx\texon\t1001\t5000\t.\t-\t.\tgene_id "M"; transcript_id "M2"; exon_number "1";\n')
    with tempfile.NamedTemporaryFile("w", suffix=".gtf", delete=False, dir=os.path.dirname(__file__)) as f:
        f.write(gtf)
    try:
        G = gb.Genes.read(f.name)
    finally:
        os.unlink(f.name)
    return G.attach({"transcript_id": np.array(["M1", "M2"], dtype=object), "tpm": np.array([1.0, 3.0])},
                    on="transcript_id")


# ── 8. assemblies ──────────────────────────────────────────────────────────

def test_two_objects_on_differently_labelled_assemblies_do_not_combine(toy):
    hg19 = gb.Loci.from_records([("chr1", 1, 50)], assembly=gb.Assembly(name="hg19"))
    hg38 = gb.Loci.from_records([("chr1", 1, 50)], assembly=gb.Assembly(name="hg38"))
    P = gb.Pairs.from_frame(pd.DataFrame({"chrom1": ["chr1"], "start1": [0], "end1": [10], "chrom2": ["chr1"],
                                          "start2": [100], "end2": [110]}), assembly=gb.Assembly(name="hg38"))
    for op in (lambda: hg19 & hg38, lambda: hg19 - hg38, lambda: hg19 | hg38, lambda: hg19 ^ hg38,
               lambda: hg19 @ hg38, lambda: hg19 & P, lambda: P & hg19, lambda: hg19 @ P @ hg19,
               lambda: hg19 & (hg38 @ P)):
        with pytest.raises(ValueError, match="different assemblies, 'hg19' and 'hg38'|'hg38' and 'hg19'"):
            op()
    plain = gb.Loci.from_records([("chr1", 1, 50)])
    assert len(plain & hg38) == 1 and len(hg19 & plain) == 1           # an unlabelled object combines


# ── records of a gb.Block ──────────────────────────────────────────────────

def test_records_of_a_block_stand_at_their_positions(toy):
    a, b, ar, P = toy
    sites = ar
    rec = gb.Block({"site": np.array([0, 0, 2, 5]), "motif": np.array(["M1", "M2", "M1", "M3"], dtype=object)},
                   at=sites, rows="site")
    _same_rows(b & rec, b & sites.take([0, 2, 5]))
    np.testing.assert_array_equal((b @ rec).count(), _over(b, sites)[:, rec["site"]].sum(1))
    calls = gb.Block({"sample": np.array(["s1", "s2", "s1"], dtype=object), "chrom": np.array(["chr1"] * 3, dtype=object),
                      "start": b.starts[:3] + 1, "end": b.starts[:3] + 2, "dosage": np.array([1.0, 2.0, 1.0])},
                     at=("chrom", "start", "end"))
    spots = gb.Loci.from_records([("chr1", int(s) + 1, int(s) + 2) for s in b.starts[:3]])
    np.testing.assert_array_equal((b @ calls).sum("dosage"), _over(b, spots) @ calls["dosage"])
    _same_rows(b & calls, b.take(b.overlap_any(spots)))


def test_genes_join_through_their_promoters(genes):
    cre = gb.Loci.from_records([("chr1", 900, 1100), ("chr1", 1900, 2100), ("chr1", 4900, 5100), ("chr1", 10_900, 11_100),
                                ("chr2", 500, 600)])
    P = gb.Pairs.from_frame(pd.DataFrame({"chrom1": ["chr1", "chr1", "chr1"], "start1": [900, 10_900, 1900],
                                          "end1": [1100, 11_100, 2100], "chrom2": ["chr1", "chr1", "chr2"],
                                          "start2": [4900, 1900, 500], "end2": [5100, 2100, 600]}))
    windows = gb.Loci.from_records(WINDOWS)
    joined = _looped(windows, cre, P)[0] > 0
    j = genes @ P @ cre
    assert np.array_equal(j.array().toarray(), joined) and joined.any()
    np.testing.assert_array_equal(j.count(), joined.sum(1))
    _same_rows(cre & genes @ P, cre.take(joined.any(0)))


# ── 9. concatenation and union of Pairs ────────────────────────────────────

def _ov(c1, s1, e1, c2, s2, e2):
    return c1 == c2 and s1 < e2 and s2 < e1


def _loops(P):
    A = P.anchors
    ch, s, e = A.chroms, A.starts, A.ends
    return [((ch[i], s[i], e[i]), (ch[j], s[j], e[j])) for i, j in zip(P.a.tolist(), P.b.tolist())]


def _meet(x, y):
    (p1, p2), (q1, q2) = x, y
    return (_ov(*p1, *q1) and _ov(*p2, *q2)) or (_ov(*p1, *q2) and _ov(*p2, *q1))


def test_two_pairs_combine_loop_by_loop(toy):
    a, b, ar, P = toy
    rng = np.random.default_rng(5)
    shared = P.take(np.arange(0, len(P), 7))                          # loops both hold
    Q = _pairs(rng, 80) + shared.take(np.arange(len(shared)))
    Q["w"] = rng.uniform(0, 1, len(Q))
    lp, lq = _loops(P), _loops(Q)
    hit_p = np.array([any(_meet(x, y) for y in lq) for x in lp])
    hit_q = np.array([any(_meet(y, x) for x in lp) for y in lq])
    assert 0 < hit_p.sum() < len(P) and 0 < hit_q.sum() < len(Q)
    assert _loops(P & Q) == [x for x, h in zip(lp, hit_p) if h] and np.array_equal((P & Q)["cf"], P["cf"][hit_p])
    assert _loops(P - Q) == [x for x, h in zip(lp, hit_p) if not h]
    U = P | Q
    assert len(U) == len(P) + len(Q - P) and _loops(U) == lp + [y for y, h in zip(lq, hit_q) if not h]
    assert list(U.cols) == ["score", "cf", "w"]
    np.testing.assert_array_equal(U["w"], np.r_[np.full(len(P), np.nan), Q["w"][~hit_q]])
    X = P ^ Q
    assert _loops(X) == [x for x, h in zip(lp, hit_p) if not h] + [y for y, h in zip(lq, hit_q) if not h]
    S = P + Q                                                          # a loop both hold is kept once, as P's
    same = {frozenset(x) for x in lp}
    assert _loops(S) == lp + [y for y in lq if frozenset(y) not in same]
    np.testing.assert_array_equal(S["score"][:len(P)], P["score"])
    assert np.isnan(S["w"][:len(P)]).all() and len(S) == len(P) + len(Q) - len(shared)
    with pytest.raises(TypeError, match="concatenates loops"):
        P + a


# ── 10. records of a gb.Block as a table ──────────────────────────────────

def _calls(b):
    rng = np.random.default_rng(2)
    n = 40
    site = rng.integers(0, len(b), n)
    return gb.Block({"sample": rng.choice(["P1", "P2", "P3"], n).astype(object),
                     "chrom": b.chroms[site], "start": b.starts[site] + 1, "end": b.starts[site] + 2,
                     "dosage": rng.integers(1, 3, n).astype(float), "vaf": rng.uniform(0, 1, n)},
                    at=("chrom", "start", "end"))


def test_a_block_is_a_table_of_its_records(toy):
    a, b, ar, P = toy
    calls = _calls(b)
    assert len(calls) == 40 and calls.columns == ["sample", "chrom", "start", "end", "dosage", "vaf"]
    assert isinstance(calls.at, gb.Loci) and calls.rows.shape == (40,)
    frame = calls.to_pandas()
    assert list(frame.columns) == calls.columns and len(frame) == 40
    assert calls.to_polars().shape == (40, 6) and calls.to_arrow().num_rows == 40
    sub = calls.where("vaf > 0.5", sample=["P1", "P2"])
    want = (frame["vaf"] > 0.5) & frame["sample"].isin(["P1", "P2"])
    assert type(sub) is gb.Block and len(sub) == want.sum()
    for c in calls.columns:                                            # a subset keeps its columns
        assert sub[c].tolist() == frame[c][want].tolist()
    assert len(calls.where(calls["dosage"] > 1)) == int((frame["dosage"] > 1).sum())
    assert calls.take([3, 1])["vaf"].tolist() == [calls["vaf"][3], calls["vaf"][1]]
    assert calls.head(3)["vaf"].tolist() == calls["vaf"][:3].tolist() and len(calls.sample(5, seed=1)) == 5
    assert (sub.at is calls.at) and sub.rows.tolist() == calls.rows[want.to_numpy()].tolist()
    calls["x"] = np.arange(40.0)
    assert calls["x"][-1] == 39.0 and calls.where("x < 5")["x"].tolist() == [0, 1, 2, 3, 4]
    with pytest.raises(KeyError, match="places the records"):
        calls["start"] = 0
    with pytest.raises(ValueError, match="3 values for 40 records"):
        calls["y"] = [1, 2, 3]
    more = calls.attach(pd.DataFrame({"sample": ["P1", "P2"], "age": [50, 60]}), on="sample")
    assert np.array_equal(more["age"], np.where(frame["sample"] == "P1", 50.0, np.where(frame["sample"] == "P2", 60.0, np.nan)),
                          equal_nan=True)
    assert repr(calls.head(2)).startswith("Block(2 records, at=Loci[")


def test_a_block_meets_by_where_its_records_stand(toy):
    a, b, ar, P = toy
    calls = _calls(b)
    on_a = np.array([any(c == c2 and s < e2 and s2 < s + 1 for c2, s2, e2 in zip(a.chroms, a.starts, a.ends))
                     for c, s in zip(calls["chrom"], calls["start"])])        # each record's base, by hand
    assert (calls & a)["vaf"].tolist() == calls["vaf"][on_a].tolist()
    assert (calls - a)["vaf"].tolist() == calls["vaf"][~on_a].tolist()
    assert type(calls & P) is gb.Block
    j, back = a @ calls, calls @ a
    assert (j.array() != back.array().T).nnz == 0
    assert np.array_equal(back.count(), np.asarray(j.array().sum(axis=0)).ravel())
    assert type((calls @ a) & a) is gb.Block


def test_a_block_is_measured_once_per_position(toy, bw_path):
    a, b, ar, P = toy
    near = gb.Loci.from_records([("chr1", 100, 900), ("chr1", 5000, 7000), ("chr1", 12_000, 12_500)])
    hits = gb.Block({"motif": np.array(["A", "B", "A", "C", "D"], object), "site": np.array([0, 0, 2, -1, 1])},
                    at=near, rows="site")
    whole = near.measure(bw_path)
    got = hits.measure(bw_path)
    np.testing.assert_array_equal(got[[0, 1, 2, 4]], whole[[0, 0, 2, 1]])
    assert np.isnan(got[3])
    prof, ref = hits.profile(bw_path, bins=4), near.profile(bw_path, bins=4)
    np.testing.assert_array_equal(prof[[0, 1, 2, 4]], ref[[0, 0, 2, 1]])
    assert np.isnan(prof[3]).all()
    from genomeblocks.motifs import Hits
    h = Hits({"motif": np.array(["A", "B"], object), "site": np.array([1, 2]), "score": np.array([1.0, 2.0])},
             at=near, rows="site")
    assert type(h.where("score > 1")) is Hits and h.where("score > 1")["motif"].tolist() == ["B"]


# ── 11. top, weights, indicator, Pairs.link, reductions per right-hand row ─

def test_top_takes_the_highest_rows(toy, genes):
    a, b, ar, P = toy
    want = np.argsort(-a["sig"], kind="stable")[:5]
    assert list(a.top(5, "sig").uid) == list(a.uid[want])
    assert list(a.top(5, -a.lengths).uid) == list(a.uid[np.argsort(a.lengths, kind="stable")[:5]])
    np.testing.assert_array_equal(P.top(3, "score")["score"], np.sort(P["score"])[::-1][:3])
    G = genes.where(gene_name=list(genes.genes["gene_name"]))
    G["tpm"] = np.array([2.0, np.nan, 5.0])
    assert G.top(2, "tpm").genes["gene_name"].tolist() == [G.genes["gene_name"][2], G.genes["gene_name"][0]]
    calls = _calls(b)
    np.testing.assert_array_equal(calls.top(4, "vaf")["vaf"], np.sort(calls["vaf"])[::-1][:4])
    with pytest.raises(ValueError, match="no column"):
        P.top(2, "nope")


def test_a_number_column_weighs_a_join(toy):
    a, b, ar, P = toy
    j, w = a @ P @ b, a @ P.score @ b
    assert (w.array() != j.array("score")).nnz == 0
    np.testing.assert_array_equal(w.sum(), j.sum("score"))
    np.testing.assert_array_equal(w @ b["sig"], j.array("score") @ b["sig"])
    calls = _calls(b)
    d = a @ calls.dosage
    assert (d.array() != (a @ calls).array("records.dosage")).nnz == 0
    assert (calls.dosage @ a).array().shape == (len(calls), len(a))
    np.testing.assert_array_equal((calls.dosage @ a).array().toarray(),
                                  (calls @ a).array().toarray() * calls["dosage"][:, None])
    with pytest.raises(ValueError, match="a join has one weight"):
        a @ P.score @ calls.dosage
    with pytest.raises(AttributeError, match="not a number column"):
        calls.chrom
    with pytest.raises(AttributeError):
        P.nope


def test_indicator_groups_rows_as_a_matrix(toy, genes):
    a, b, ar, P = toy
    calls = _calls(b)
    M, levels = calls.indicator("sample")
    assert levels.tolist() == ["P1", "P2", "P3"] and M.shape == (40, 3) and type(M).__name__ == "csr_array"
    per = (a @ calls).array() @ M                                       # elements x patients
    t = (a @ calls).collect()
    want = pd.crosstab(t["loci"], t["sample"]).reindex(index=range(len(a)), columns=levels, fill_value=0)
    np.testing.assert_array_equal(per.toarray(), want.to_numpy())
    Mb, lb = b.indicator("kind")
    assert lb.tolist() == ["x", "y"] and np.array_equal(Mb.toarray().argmax(1), (b["kind"] == "y").astype(int))
    Mp, lp = P.indicator("chrom2")
    assert Mp.sum() == len(P) and lp.tolist() == sorted(set(P._column_of("chrom2")))
    Mg, lg = genes.indicator("gene_type")
    assert lg.tolist() == ["lncRNA", "protein_coding"]
    np.testing.assert_array_equal(Mg.toarray(), pd.get_dummies(genes.genes["gene_type"]).to_numpy(int))


def test_indicator_with_levels_has_exactly_those_columns_in_that_order(toy, genes):
    a, b, ar, P = toy
    calls = _calls(b)
    levels = ["P3", "P9", "P1", "P2"]                                     # P9 has no record
    M, got = calls.indicator("sample", levels=levels)
    assert got.tolist() == levels and M.shape == (len(calls), 4)
    want = np.array([[s == x for x in levels] for s in calls["sample"]], int)
    np.testing.assert_array_equal(M.toarray(), want)
    assert M[:, [1]].nnz == 0
    sub = calls.where(sample="P1")                                         # two subsets, one column order
    Ms, ls = sub.indicator("sample", levels=levels)
    assert ls.tolist() == levels and Ms.shape == (len(sub), 4) and Ms.toarray()[:, 2].all()
    with pytest.raises(ValueError, match=r"the column holds 'P2', which levels does not list"):
        calls.indicator("sample", levels=["P1", "P3"])
    with pytest.raises(ValueError, match="'P1' is listed twice"):
        calls.indicator("sample", levels=["P1", "P1", "P2", "P3"])
    with pytest.raises(TypeError, match="levels is a list of values"):
        calls.indicator("sample", levels="P1")
    Mb, lb = b.indicator("kind", levels=["y", "x", "z"])
    np.testing.assert_array_equal(Mb.toarray(), np.c_[b["kind"] == "y", b["kind"] == "x", np.zeros(len(b))])
    assert lb.tolist() == ["y", "x", "z"]
    chroms = sorted(set(P._column_of("chrom2")))
    Mp, lp = P.indicator("chrom2", levels=chroms[::-1] + ["chrX"])
    np.testing.assert_array_equal(Mp.toarray(), np.column_stack([P._column_of("chrom2") == c for c in lp]))
    assert lp.tolist() == chroms[::-1] + ["chrX"] and Mp.toarray()[:, -1].sum() == 0
    Mg, lg = genes.indicator("gene_type", levels=["protein_coding", "miRNA", "lncRNA"])
    t = genes.genes["gene_type"]
    np.testing.assert_array_equal(Mg.toarray(), np.column_stack([t == "protein_coding", t == "miRNA", t == "lncRNA"]))
    a2 = a.take(np.arange(6))
    a2["n"] = np.array([2, 1, 2, 7, 1, 2])
    Ma, la = a2.indicator("n", levels=[1, 2, 3, 7])
    np.testing.assert_array_equal(Ma.toarray(), np.column_stack([a2["n"] == v for v in (1, 2, 3, 7)]))
    with pytest.raises(ValueError, match="the column holds 7, which levels"):
        a2.indicator("n", levels=[1, 2])
    M0, l0 = calls.indicator("sample")                                     # without levels: sorted, as before
    assert l0.tolist() == ["P1", "P2", "P3"]


def test_link_turns_a_table_of_keys_into_pairs(genes):
    snps = gb.Loci.from_records([("chr1", 3000, 3001), ("chr1", 8000, 8001), ("chr2", 100, 101)])
    snps["id"] = np.array(["rs1", "rs2", "rs3"], object)
    eqtl = pd.DataFrame({"id": ["rs1", "rs2", "rs1", "rs9", "rs3"], "gene_name": ["GENE_A", "GENE_B", "GENE_C", "GENE_A", "NOPE"],
                         "beta": [0.5, -0.2, 0.1, 0.9, 0.3]})
    with pytest.warns(UserWarning, match="2 of 5 rows"):
        L = gb.Pairs.link(eqtl, snps, genes, on=("id", "gene_name"))
    from genomeblocks._ops import gene_windows                         # genes stand at their promoters
    windows, row = gene_windows(genes)
    gi = pd.DataFrame({"gene_name": genes.genes["gene_name"], "g": np.arange(len(genes))})
    si = pd.DataFrame({"id": snps["id"], "s": np.arange(len(snps))})
    m = eqtl.merge(si, on="id").merge(gi, on="gene_name")
    want = [(snps.uid[s], windows.uid[row[g]]) for s, g in zip(m["s"], m["g"])]
    assert [(L.anchors.uid[i], L.anchors.uid[j]) for i, j in zip(L.a, L.b)] == want
    assert L["beta"].tolist() == m["beta"].tolist() and L["gene_name"].tolist() == m["gene_name"].tolist()
    with pytest.raises(ValueError, match="no column 'nope'"):
        gb.Pairs.link(eqtl, snps, genes, on=("nope", "gene_name"))


def test_a_join_reduces_per_row_of_the_object_it_ends_on(toy):
    a, b, ar, P = toy
    j = a @ P @ b
    t = j.collect()
    np.testing.assert_array_equal(j.count(by="loci_2"), (b @ P @ a).count())
    np.testing.assert_array_equal(j.count(by="loci_2"), np.bincount(t["loci_2"], minlength=len(b)))
    np.testing.assert_array_equal(j.sum("loci.sig", by="loci_2"), (b @ P @ a).sum("loci_2.sig"))
    np.testing.assert_array_equal(j.sum("cf", by="loci_2"),
                                  t.groupby("loci_2")["cf"].sum().reindex(range(len(b)), fill_value=0))
    np.testing.assert_allclose(j.max("cf", by="loci_2"),
                               t.groupby("loci_2")["cf"].max().reindex(range(len(b))).to_numpy())
    np.testing.assert_array_equal(j.count(by="loci_2"), j.sum(0))

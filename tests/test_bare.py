"""Objects combine without a Genome: set algebra, joins, columns, where, measure and profile,
sample, shuffle, attach and promoters(by=), each checked against a computation by hand or against
the same question asked through gb.Genome."""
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


def _genome(**blocks):
    g = gb.Genome("ref")
    for k, v in blocks.items():
        g.add(k, v)
    return g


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
    g = _genome(cre=cre, genes=genes)                                    # genes stand at their promoter
    _same_rows(cre & genes, g.data("cre").take(np.sort((g.cre & g.genes).rows())))
    _same_rows(cre - genes, g.data("cre").take(np.sort((g.cre - g.genes).rows())))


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
    g = _genome(cre=cre, genes=G)
    want = sorted(g.data("genes")["gene_name"][(g.genes & g.cre).rows()])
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
    g = _genome(left=left, a=a, loops=P)
    ref = g.data("left").take(np.sort((g.left & g.a @ g.loops).rows()))
    _same_rows(bare, ref)
    assert np.array_equal(bare["sig"], ref["sig"])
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
    g = _genome(a=a, b=b, loops=P)
    assert isinstance(out, gb.Loci)
    _same_rows(out, a.take(np.sort(((g.a @ g.loops) & g.b).rows())))
    assert np.array_equal(out["sig"], a["sig"][np.sort(((g.a @ g.loops) & g.b).rows())])


# ── 2. joins ───────────────────────────────────────────────────────────────

def test_a_join_through_pairs_equals_the_join_of_a_genome(toy):
    a, b, ar, P = toy
    j = a @ P @ b
    g = _genome(a=a, b=b, loops=P)
    ref = g.a @ g.loops @ g.b
    assert isinstance(j, gb.Chain) and len(j) == len(ref)
    assert (j.array() != ref.array()).nnz == 0
    assert np.array_equal(j.count(), ref.count().column("count"))
    for op in ("sum", "max", "min", "mean"):
        mine = getattr(j, op)("cf")
        theirs = getattr(ref, op)("loops.cf").column("loops_cf")
        np.testing.assert_array_equal(mine, theirs)
        assert mine.shape == (len(a),)
    np.testing.assert_array_equal(j.sum("loci_2.sig"), ref.sum("b.sig").column("b_sig"))
    np.testing.assert_array_equal(j @ b["sig"], ref @ b["sig"])
    np.testing.assert_array_equal(j.array("cf").toarray(), ref.array("loops.cf").toarray())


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
    g = _genome(a=a, b=b, ar=ar, loops=P)
    assert (( a @ b).array() != (g.a @ g.b).array()).nnz == 0
    j, ref = a @ P @ b @ ar, g.a @ g.loops @ g.b @ g.ar
    assert (j.array() != ref.array()).nnz == 0
    np.testing.assert_array_equal(j.count(), ref.count().column("count"))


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
    g = _genome(a=a, loops=P)
    np.testing.assert_array_equal(j.count(), (g.a @ g.loops @ g.a).count().column("count"))   # both directions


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

def test_measure_and_profile_equal_those_of_a_genome(bw_path, bw2_path, genes):
    cre = gb.Loci.from_records([("chr1", 100, 900, "+"), ("chr1", 5000, 7000, "-"), ("chr1", 12_000, 12_501, "-"),
                                ("chr2", 300, 700)])
    g = _genome(cre=cre, genes=genes)
    sig = gb.Signal.read(bw_path, r=250)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", UserWarning)
        np.testing.assert_array_equal(cre.measure(bw_path), g.measure("cre", gb.Signal.read(bw_path)))
        np.testing.assert_array_equal(cre.measure(sig), g.measure("cre", sig))
        np.testing.assert_array_equal(cre.measure(sig, r=100, stat="max"), g.measure("cre", sig, r=100, stat="max"))
        np.testing.assert_array_equal(cre.measure([bw_path, bw2_path], missing=0),
                                      g.measure("cre", gb.Signal.read([bw_path, bw2_path]), missing=0))
        np.testing.assert_array_equal(cre.profile(bw_path, r=1000, bins=10),
                                      g.profile("cre", gb.Signal.read(bw_path), r=1000, bins=10))
        np.testing.assert_array_equal(genes.measure(bw2_path), g.measure("genes", gb.Signal.read(bw2_path)))
    locus = gb.Locus("chr1:5,000-7,000")
    one = _genome(one=gb.Loci.from_records([("chr1", 5000, 7000)]))
    np.testing.assert_array_equal(locus.profile(bw_path, bins=20), one.profile("one", gb.Signal.read(bw_path), bins=20)[0])
    assert locus.profile(bw_path, bins=20).shape == (20,)
    with pytest.raises(TypeError, match="keeps a measurement"):
        cre.measure(bw_path, name="x")


@pytest.fixture(scope="module")
def cool(tmp_path_factory):
    rng = np.random.default_rng(3)
    n = 32
    b1, b2, c = rng.integers(0, n, 400), rng.integers(0, n, 400), rng.integers(1, 50, 400)
    d = tmp_path_factory.mktemp("cool")
    write_cool(d / "t.cool", SIZES, RES, b1, b2, c)
    return str(d / "t.cool")


def test_contacts_of_pairs_and_of_a_join_equal_those_of_a_genome(toy, cool):
    a, b, ar, P = toy
    h = gb.Contacts.read(cool)
    g = _genome(a=a, b=b, loops=P)
    np.testing.assert_array_equal(P.measure(h), g.measure("loops", h))
    np.testing.assert_array_equal(P.measure(cool), g.measure("loops", h))
    j = a @ P @ b
    per_edge = g.measure(("a", "b", "loops"), h)
    e = g.edges("a", "b", "loops")
    lookup = dict(zip(zip(e["a"], e["b"]), per_edge))
    t = j.collect()
    np.testing.assert_array_equal(j.measure(h), [lookup[k] for k in zip(t["loci"], t["loci_2"])])
    j["hic"] = j.measure(h)
    np.testing.assert_array_equal(j.sum("hic"), t.assign(hic=j.measure(h)).groupby("loci")["hic"].sum()
                                  .reindex(range(len(a)), fill_value=0))
    s = a @ P @ a
    e2, v2 = g.edges("a", "a", "loops"), g.measure(("a", "a", "loops"), h, share=True)
    both = {**dict(zip(zip(e2["a"], e2["a_2"]), v2)), **dict(zip(zip(e2["a_2"], e2["a"]), v2))}
    ts = s.collect()
    np.testing.assert_array_equal(s.measure(h, share=True), [both[k] for k in zip(ts["loci"], ts["loci_2"])])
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
                   at=sites, rows="site", key="motif")
    _same_rows(b & rec, b & sites.take([0, 2, 5]))
    g = gb.Genome("ref")
    g.add("b", b)
    g.add("hits", rec)
    np.testing.assert_array_equal((b @ rec).count(), (g.b @ g.hits).count().column("count"))
    calls = gb.Block({"sample": np.array(["s1", "s2", "s1"], dtype=object), "chrom": np.array(["chr1"] * 3, dtype=object),
                      "start": b.starts[:3] + 1, "end": b.starts[:3] + 2, "dosage": np.array([1.0, 2.0, 1.0])},
                     at=("chrom", "start", "end"), key="sample")
    g.add("calls", calls)
    np.testing.assert_array_equal((b @ calls).sum("dosage"), (g.b @ g.calls).sum("calls.dosage").column("calls_dosage"))
    spots = gb.Loci.from_records([("chr1", int(s) + 1, int(s) + 2) for s in b.starts[:3]])
    _same_rows(b & calls, b.take(b.overlap_any(spots)))


def test_genes_join_through_their_promoters_as_in_a_genome(genes):
    cre = gb.Loci.from_records([("chr1", 900, 1100), ("chr1", 1900, 2100), ("chr1", 4900, 5100), ("chr1", 10_900, 11_100),
                                ("chr2", 500, 600)])
    P = gb.Pairs.from_frame(pd.DataFrame({"chrom1": ["chr1", "chr1", "chr1"], "start1": [900, 10_900, 1900],
                                          "end1": [1100, 11_100, 2100], "chrom2": ["chr1", "chr1", "chr2"],
                                          "start2": [4900, 1900, 500], "end2": [5100, 2100, 600]}))
    g = _genome(genes=genes, cre=cre, loops=P)
    j, ref = genes @ P @ cre, g.genes @ g.loops @ g.cre
    assert (j.array() != ref.array()).nnz == 0
    np.testing.assert_array_equal(j.count(), ref.count().column("count"))
    _same_rows(cre & genes @ P, g.data("cre").take(np.sort((g.cre & g.genes @ g.loops).rows())))

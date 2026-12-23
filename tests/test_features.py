"""genomeblocks.features: annotations as a regions x features matrix, and the test between two groups of rows."""
import numpy as np
import pandas as pd
import pytest
import scipy.sparse as sp
from scipy.stats import fisher_exact

import genomeblocks as gb
from genomeblocks import motifs
from genomeblocks.enrich import Collection
from genomeblocks.features import compare, features


def regions(rng, n, span=20_000, width=400, **cols):
    start = rng.integers(0, span, n)
    return pd.DataFrame({"chrom": rng.choice(["chr1", "chr2"], n), "start": start,
                         "end": start + rng.integers(1, width, n), **cols})


def met(x, y):
    """rows of x by rows of y, brute force"""
    return ((x.chroms[:, None] == y["chrom"].to_numpy()[None]) & (x.starts[:, None] < y["end"].to_numpy()[None])
            & (y["start"].to_numpy()[None] < x.ends[:, None]))


@pytest.fixture
def cre():
    return gb.Loci.from_frame(regions(np.random.default_rng(1), 150), on_duplicate="first")


def test_the_features_of_records_are_the_values_of_a_column(cre):
    rng = np.random.default_rng(2)
    t = regions(rng, 300, state=rng.choice(np.array(["enh", "pro", None], object), 300))
    t.loc[len(t)] = ["chr9", 0, 10, "far"]                                   # a value no region meets
    M, names = features(cre, gb.Block(t, at=("chrom", "start", "end")), "state")
    assert names.tolist() == ["enh", "far", "pro"] and M.dtype == np.int64 and M.has_sorted_indices
    hit = met(cre, t)
    want = np.stack([(hit & (t["state"] == v).to_numpy()).any(1) for v in names], 1)
    assert np.array_equal(M.toarray(), want.astype(int)) and 0 < M.sum() < want.size


def test_a_feature_many_records_hold_is_still_one():
    n = 256                                                                  # as int8, 256 records add up to 0
    calls = gb.Block(pd.DataFrame({"chrom": "chr1", "start": np.arange(n), "end": np.arange(n) + 1, "sample": "P1"}),
                     at=("chrom", "start", "end"))
    M, _ = features(gb.Loci.from_records([("chr1", 0, 1000), ("chr1", 5000, 6000)]), calls, "sample")
    assert M.toarray().tolist() == [[1], [0]]


def test_features_at_the_other_ends_of_loops():
    cre = gb.Loci.from_records([("chr1", 100, 200), ("chr1", 5000, 5100), ("chr1", 9000, 9100)])
    far = gb.Loci.from_frame(pd.DataFrame({"chrom": "chr1", "start": [5000, 5050, 7000], "end": [5040, 5090, 7100],
                                           "state": ["a", "b", "c"]}))
    loops = gb.Pairs.from_frame(pd.DataFrame({"chrom1": "chr1", "start1": [100, 100], "end1": [200, 200],
                                              "chrom2": "chr1", "start2": [5000, 7000], "end2": [5100, 7100],
                                              "score": [0.0, 2.0]}))
    want = [[1, 1, 1], [0, 0, 0], [0, 0, 0]]
    for via in (loops, loops.score):                                         # a weight does not change what is joined
        M, names = features(cre @ via, far, "state")
        assert names.tolist() == ["a", "b", "c"] and M.toarray().tolist() == want


def test_rows_gives_a_feature_to_the_row_a_record_names():
    x = gb.Loci.from_records([("chr1", 100, 200), ("chr1", 150, 260), ("chr1", 900, 950)])
    hits = gb.Block(pd.DataFrame({"chrom": "chr1", "start": [145, 960], "end": [155, 970], "motif": ["A", "B"],
                                  "row": [0, 2]}), at=("chrom", "start", "end"))
    M, names = features(x, hits, "motif", rows="row")
    assert names.tolist() == ["A", "B"] and M.toarray().tolist() == [[1, 0], [0, 0], [0, 1]]
    assert features(x, hits, "motif")[0].toarray().tolist() == [[1, 0], [1, 0], [0, 0]]       # by overlap
    with pytest.raises(ValueError, match="names row 2 and x has 2 rows"):
        features(x.take([0, 1]), hits, "motif", rows="row")
    with pytest.raises(TypeError, match="not row numbers"):
        features(x, hits, "motif", rows="motif")
    with pytest.raises(TypeError, match="x is a join"):
        features(x @ hits.at, hits, "motif", rows="row")


def test_the_sets_of_a_collection_are_features(cre):
    rng = np.random.default_rng(3)
    tables = {f"s{k}": regions(rng, n) for k, n in enumerate([60, 5, 200, 40])}
    sets = Collection.read({k: gb.Loci.from_frame(t, on_duplicate="first") for k, t in tables.items()},
                           meta=pd.DataFrame({"name": list(tables), "factor": ["AR", "JUN", "AR", None]}))
    M, names = features(cre, sets)
    want = np.stack([met(cre, tables[k]).any(1) for k in names], 1)
    assert names.tolist() == list(tables) and np.array_equal(M.toarray(), want.astype(int))
    assert M.sum(0).tolist() == cre.enrich(sets).set_index("name").loc[names, "overlaps"].tolist()
    F, factor = features(cre, sets, "factor")
    assert factor.tolist() == ["AR", "JUN"]
    assert np.array_equal(F.toarray(), np.stack([want[:, 0] | want[:, 2], want[:, 1]], 1).astype(int))
    with pytest.raises(ValueError, match="no metadata column 'cell'"):
        features(cre, sets, "cell")
    with pytest.raises(TypeError, match="overlapped by a Loci"):
        features(cre @ sets["s0"], sets)


def test_a_source_needs_the_column_of_its_features(cre):
    other = gb.Loci.from_records([("chr1", 0, 10)])
    with pytest.raises(ValueError, match="by names the column"):
        features(cre, other)
    with pytest.raises(ValueError, match="no column 'state'"):
        features(cre, other, "state")


def test_no_region_and_no_hit(cre):
    none = gb.Loci.from_frame(pd.DataFrame({"chrom": ["chr1"], "start": [10**6], "end": [10**6 + 1], "s": ["x"]}))
    assert features(cre, none, "s")[0].toarray().tolist() == [[0]] * len(cre)
    sets = Collection.read({"x": none})
    assert features(cre, sets)[0].shape == (len(cre), 1) and features(cre, sets)[0].nnz == 0
    assert features(cre.take([]), sets)[0].shape == (0, 1)


# ── compare ──────────────────────────────────────────────────────────────

def test_compare_is_fishers_exact_test_per_feature():
    rng = np.random.default_rng(4)
    n = 6000
    share = np.r_[0.0, 1.0, rng.random(60)]
    lift = np.r_[0, 0, rng.normal(0, 0.05, 40), rng.choice([-0.5, 0.5], 20)]
    a = rng.random(n) < 0.3
    M = (rng.random((n, len(share))) < np.clip(share + np.outer(a, lift), 0, 1)).astype(int)
    M[:, 0], M[:, 1] = 0, 1
    names = np.array([f"f{k:02}" for k in range(len(share))])
    t = compare(sp.csr_array(M), names, a)
    ka, kb = M[a].sum(0), M[~a].sum(0)
    p = np.array([fisher_exact([[x, a.sum() - x], [y, (~a).sum() - y]])[1] for x, y in zip(ka, kb)])
    got = t.set_index("feature").loc[names]
    assert got["rows_a"].tolist() == ka.tolist() and got["rows_b"].tolist() == kb.tolist()
    np.testing.assert_allclose(got["p"], p, rtol=1e-7)
    assert p.min() < 1e-200                                                  # past the floor GIGGLE's p has
    np.testing.assert_allclose(got["share_a"], ka / a.sum())
    assert np.isnan(got.loc["f00", "log2_ratio"]) and got.loc[["f00", "f01"], "p"].tolist() == [1, 1]
    with np.errstate(divide="ignore"):
        signed = (np.sign(t["log2_ratio"].fillna(0)) * -np.log10(t["p"])).to_numpy()
    assert (signed[1:] <= signed[:-1]).all() and t["rank"].tolist() == list(range(1, len(names) + 1))
    top = t["p"] == 0                                                        # equal p: the larger ratio first
    assert top.sum() > 2 and (np.diff(t["log2_ratio"][top]) <= 0).all()
    for same in (compare(M, names, np.flatnonzero(a)), compare(M > 0, list(names), a, ~a)):   # dense, row numbers, bool
        pd.testing.assert_frame_equal(same, t)


def test_p_is_the_same_where_the_tails_change_method():
    from genomeblocks.enrich import _FACTORED, _fisher_two
    rng = np.random.default_rng(6)
    for n in (12, 400, _FACTORED, _FACTORED + 1):
        n_a = n // 3
        share = rng.random(60) ** 3
        a, b = rng.binomial(n_a, share), rng.binomial(n - n_a, np.clip(share * rng.choice([0.9, 1, 1.05], 60), 0, 1))
        a[:3], b[:3] = [0, n_a, 0], [n - n_a, 0, 1]
        want = [fisher_exact([[x, n_a - x], [y, n - n_a - y]])[1] for x, y in zip(a, b)]
        np.testing.assert_allclose(_fisher_two(a, n_a - a, b, n - n_a - b, floor=0), want, rtol=1e-7, atol=1e-300)


def test_compare_with_a_background_of_its_own():
    M = np.array([[1, 0], [1, 1], [0, 1], [0, 1], [1, 1]])
    t = compare(M, ["x", "y"], [0, 1], [2, 3]).set_index("feature")
    assert t.loc["x", ["rows_a", "rows_b"]].tolist() == [2, 0] and t.loc["x", "log2_ratio"] == np.inf
    assert t.loc["y", ["rows_a", "rows_b"]].tolist() == [1, 2] and t.loc["y", "log2_ratio"] == -1
    assert t["rank"].to_dict() == {"x": 1, "y": 2}


@pytest.mark.parametrize("a, b, error, words", [
    ([0, 1], [1, 2], ValueError, "1 rows are in both groups"),
    ([], None, ValueError, "a holds no row"),
    ([0, 1, 2], None, ValueError, "b holds no row"),
    ([0, 0], None, ValueError, "a names a row twice"),
    ([0, 3], None, ValueError, "a names a row outside the 3 rows"),
    ([-1], None, ValueError, "a names a row outside the 3 rows"),
    (np.array([True, False]), None, ValueError, "a is a mask of shape"),
    (["x"], None, TypeError, "a is a boolean mask or an array of row numbers"),
])
def test_compare_checks_its_groups(a, b, error, words):
    with pytest.raises(error, match=words):
        compare(np.eye(3), ["x", "y", "z"], a, b)


def test_compare_takes_presence_only():
    with pytest.raises(ValueError, match="give M > 0"):
        compare(np.array([[2, 0], [0, 1]]), ["x", "y"], [0])
    with pytest.raises(ValueError, match="give M > 0"):
        compare(np.array([[np.nan, 0], [0, 1]]), ["x", "y"], [0])
    with pytest.raises(ValueError, match="3 names for a matrix of 2 features"):
        compare(np.eye(2), ["x", "y", "z"], [0])


def test_two_groups_of_one_scan_give_what_two_scans_give():
    pytest.importorskip("MOODS")
    rng = np.random.default_rng(5)
    text = "".join(rng.choice(list("ACGT"), 60_000))
    lib = motifs.Motifs(["A", "B", "C"], [np.eye(4)[["ACGT".index(b) for b in w]] * 100 for w in ("GATTA", "CAGGT", "TTGCG")])
    cre = gb.Loci.from_records([("chr1", s, s + 300) for s in range(100, 50_000, 200)])          # neighbours overlap
    a = rng.random(len(cre)) < 0.4
    scan = lambda x: x.scan(lib, fasta={"chr1": text}, p=1e-3, r=250, workers=1)                 # noqa: E731
    one = compare(*features(cre, scan(cre), "motif", rows="row"), a)
    x, y = cre.take(np.flatnonzero(a)), cre.take(np.flatnonzero(~a))
    two = motifs.compare(scan(x), len(x), scan(y), len(y))
    pd.testing.assert_frame_equal(one.rename(columns={"feature": "motif"}), two)

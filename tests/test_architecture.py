"""Architecture (page 04, `## Architecture`): construction, views, lookups, weights, graph algorithms,
drawing, exports and persistence. Expected values are worked out by hand or by brute force in this file."""
from collections import Counter
import json
import warnings

import numpy as np
import pandas as pd
import pytest

import genomeblocks as gb
from genomeblocks import Architecture, Genome, Locus, Loci, Pairs

# ── test data ─────────────────────────────────────────────────────────────────
# Eight CREs, genome-sorted; integer centres 1100, 1400, 5100, 9100, 20100, 50100 (chr1), 1100, 8100 (chr2).
CRE = [("chr1", 1000, 1200), ("chr1", 1300, 1500), ("chr1", 5000, 5200), ("chr1", 9000, 9200),
       ("chr1", 20000, 20200), ("chr1", 50000, 50200), ("chr2", 1000, 1200), ("chr2", 8000, 8200)]
CENTRE = np.array([(s + e) // 2 for _, s, e in CRE])

# Loops, 100-bp anchors. With r=500 the anchor windows [mid - 500, mid + 500) catch:
# 1000-1100, 1200-1300, 1300-1400, 1350-1450 -> CREs 0, 1; 5050-5150 -> 2; 9050-9150 -> 3; 20050-20150 -> 4;
# 50050-50150 -> 5; chr2 1050-1150 -> 6; chr2 8050-8150 -> 7; 30000-30100 -> none.
LOOPS = [
    ("chr1", 1200, 1300, "chr1", 5050, 5150),      # 0, 1 x 2
    ("chr1", 1200, 1300, "chr1", 9050, 9150),      # shares its first anchor with the loop above: 0, 1 x 3
    ("chr1", 5050, 5150, "chr1", 20050, 20150),    # shares an anchor with the first loop: 2 x 4 (mids 15,000 apart)
    ("chr1", 9050, 9150, "chr2", 1050, 1150),      # trans: 3 x 6
    ("chr1", 1200, 1300, "chr1", 50050, 50150),    # longer than dmax=20,000 (mids 48,850 apart): 0, 1 x 5
    ("chr2", 1050, 1150, "chr2", 8050, 8150),      # 6 x 7
    ("chr1", 1350, 1450, "chr1", 5050, 5150),      # the CRE pairs of the first loop again: deduplicated
    ("chr1", 1000, 1100, "chr1", 1300, 1400),      # both anchors catch 0 and 1: self-pairs dropped, edge (0, 1)
    ("chr2", 8050, 8150, "chr1", 20050, 20150),    # trans written chr2 first: edge (4, 7)
    ("chr1", 30000, 30100, "chr1", 5050, 5150),    # one anchor catches no CRE: no edge
]
# canonical order: chr1 block, chr2 block, then trans
MAKE_EDGES = [(0, 1), (0, 2), (0, 3), (0, 5), (1, 2), (1, 3), (1, 5), (2, 4), (6, 7), (3, 6), (4, 7)]

# A weighted graph on CRE, small enough to work through by hand. Canonical order:
# (0,1) (0,2) (0,3) (1,3) (1,5) (2,4) | (6,7) | trans (3,6) (4,7)
G1 = {(0, 1): 1.0, (0, 2): 2.0, (0, 3): 3.0, (1, 3): 4.0, (2, 4): 5.0, (3, 6): 6.0, (6, 7): 7.0, (4, 7): 8.0,
      (1, 5): 9.0}
G1_ORDER = [(0, 1), (0, 2), (0, 3), (1, 3), (1, 5), (2, 4), (6, 7), (3, 6), (4, 7)]


def cre_loci(genome=None):
    return Loci.from_records(CRE, genome=genome)


def loops_frame(loops=LOOPS):
    return pd.DataFrame(loops, columns=["chrom1", "start1", "end1", "chrom2", "start2", "end2"])


def loops_pairs(loops=LOOPS, genome=None):
    return Pairs.from_frame(loops_frame(loops), genome=genome)


def g1(loci=None, **ep):
    """G1 through `from_edges`, given in a shuffled, partly reversed order."""
    keys = [(4, 7), (1, 0), (3, 6), (2, 0), (7, 6), (0, 3), (1, 5), (3, 1), (2, 4)]
    w = [G1[(min(k), max(k))] for k in keys]
    extra = {name: [f((min(k), max(k))) for k in keys] for name, f in ep.items()}
    return Architecture.from_edges(cre_loci() if loci is None else loci, [k[0] for k in keys],
                                   [k[1] for k in keys], w=w, **extra)


def edges(A):
    return [(int(s), int(t)) for s, t in zip(A.src, A.tgt)]


def edge_map(A, key="w"):
    return {(int(s), int(t)): float(x) for s, t, x in zip(A.src, A.tgt, A.ep[key])}


def canonical(A_loci, pairs):
    """Canonical order by brute force: cis blocks in natural chromosome order, then trans by src's chromosome."""
    chroms = A_loci.chroms
    rank = {c: i for i, c in enumerate(sorted(set(chroms), key=lambda c: (len(c), c)))}
    return sorted(pairs, key=lambda e: (chroms[e[0]] != chroms[e[1]], rank[chroms[e[0]]], e[0], e[1]))


def brute_make(cre, loops, r, dmax=1e9, trans=True):
    """Edges `make` must give: windows [max(mid - r, 0), mid + r) per anchor, half-open overlap with the CREs,
    every (CRE of anchor 1, CRE of anchor 2) pair, self-pairs dropped, deduplicated."""
    def hits(c, m):
        lo, hi = max(m - r, 0), m + r
        return [i for i, (cc, s, e) in enumerate(cre) if cc == c and s < hi and e > lo]
    out = set()
    for c1, s1, e1, c2, s2, e2 in loops:
        m1, m2 = (s1 + e1) // 2, (s2 + e2) // 2
        if c1 == c2 and abs(m1 - m2) > dmax:
            continue
        if c1 != c2 and not trans:
            continue
        for i in hits(c1, m1):
            for j in hits(c2, m2):
                if i != j:
                    out.add((min(i, j), max(i, j)))
    return out


def unsorted_loci():
    return Loci.from_records([("chr1", 5000, 5100), ("chr1", 1000, 1100)])


# ── class invariants and __init__ ─────────────────────────────────────────────

def test_init_swaps_and_sorts_into_canonical_order_with_ep_following():
    L = cre_loci()
    src = [4, 1, 3, 7, 0, 2]
    tgt = [7, 0, 6, 6, 3, 4]
    w = [47.0, 1.0, 36.0, 67.0, 3.0, 24.0]
    A = Architecture(L, src, tgt, ep={"w": w, "k": [1, 2, 3, 4, 5, 6]})
    assert edges(A) == [(0, 1), (0, 3), (2, 4), (6, 7), (3, 6), (4, 7)]
    assert A.ep["w"].tolist() == [1.0, 3.0, 24.0, 67.0, 36.0, 47.0]      # each value stays with its edge
    assert A.ep["k"].tolist() == [2.0, 5.0, 6.0, 4.0, 3.0, 1.0]
    assert A.ep["k"].dtype == np.float64                                # ep cast to float64
    assert A.src.dtype == np.int32 and A.tgt.dtype == np.int32
    assert A.name == "Architecture" and A.loci is L and A.bin_size is None
    assert len(A.vp) == 0


def test_canonical_order_uses_natural_chromosome_rank_not_codes():
    g = Genome(["chr10", "chr2", "chr1"])                               # codes in another order than the rank
    L = Loci.from_records([("chr1", 0, 10), ("chr1", 100, 110), ("chr2", 0, 10), ("chr2", 100, 110),
                           ("chr10", 0, 10), ("chr10", 100, 110)], genome=g)
    pairs = [(4, 5), (0, 4), (2, 3), (2, 5), (0, 1), (1, 2), (0, 2)]
    A = Architecture(L, [p[1] for p in pairs], [p[0] for p in pairs])
    assert edges(A) == [(0, 1), (2, 3), (4, 5), (0, 2), (0, 4), (1, 2), (2, 5)]
    assert edges(A) == canonical(L, pairs)
    assert [c for c, _ in A.chroms()] == ["chr1", "chr2", "chr10"]
    assert A.n_trans == 4


def test_init_rejects_unsorted_loci_and_bad_rows():
    with pytest.raises(ValueError):
        Architecture(unsorted_loci(), [0], [1])
    L = cre_loci()
    for s, t in (([-1], [2]), ([0], [8]), ([0, 1], [2, 99])):
        with pytest.raises(IndexError):
            Architecture(L, s, t)


def test_init_rejects_a_repeated_edge_naming_it():
    L = cre_loci()
    with pytest.raises(ValueError) as e:
        Architecture(L, [0, 2, 1], [1, 3, 0])                           # (1, 0) repeats (0, 1) after the swap
    assert L.uid[0] in str(e.value) and L.uid[1] in str(e.value)
    with pytest.raises(ValueError):
        Architecture.from_edges(L, [2, 2], [5, 5], w=[1.0, 2.0])


def test_self_loops_are_kept_and_count_twice():
    L = cre_loci()
    A = Architecture.from_edges(L, [2, 0], [2, 1], w=[3.0, 1.0])
    assert edges(A) == [(0, 1), (2, 2)]
    assert A.degree.tolist() == [1, 1, 2, 0, 0, 0, 0, 0]
    assert A.n_loci == 3 and len(A) == 3


def test_init_ep_length_rules():
    L = cre_loci()
    with pytest.raises(IndexError):
        Architecture(L, [0, 1], [2, 3], ep={"w": [1.0]})                # shorter than the edges
    A = Architecture(L, [1, 0], [3, 2], ep={"w": [5.0, 7.0, 99.0]})     # longer: truncated
    assert A.ep["w"].tolist() == [7.0, 5.0]


def test_init_arrays_are_read_only_and_the_callers_stay_writable():
    L = cre_loci()
    src, tgt, w = np.array([0, 1]), np.array([2, 3]), np.array([1.0, 2.0])
    lab = np.arange(8)
    A = Architecture(L, src, tgt, ep={"w": w}, vp={"lab": lab})
    for arr in (A.src, A.tgt, A.ep["w"], A.vp["lab"]):
        assert not arr.flags.writeable
        with pytest.raises(ValueError, match="read-only"):
            arr[0] = 1
    src[0] = 5
    w[0] = 9.0
    lab[0] = 7                                                           # the caller's arrays stay writable ...
    assert A.src[0] == 0 and A.ep["w"][0] == 1.0 and A.vp["lab"][0] == 0  # ... and are not aliased
    ro = np.arange(8.0)
    ro.flags.writeable = False
    B = Architecture(L, [0], [1], vp={"x": ro})
    assert np.shares_memory(B.vp["x"], ro)                               # a read-only vp array is shared


def test_init_canonical_flag_shares_read_only_int32_input():
    L = cre_loci()
    s, t = np.array([0, 1], np.int32), np.array([2, 3], np.int32)
    s.flags.writeable = False
    t.flags.writeable = False
    A = Architecture(L, s, t, _canonical=True)
    assert np.shares_memory(A.src, s) and np.shares_memory(A.tgt, t)
    B = Architecture(L, np.array([0, 1]), np.array([2, 3]), _canonical=True)
    assert B.src.dtype == np.int32 and not B.src.flags.writeable


def test_loci_src_tgt_bin_size_have_no_setter():
    A = g1()
    for attr, value in (("loci", cre_loci()), ("src", np.zeros(9, np.int32)), ("tgt", np.zeros(9, np.int32)),
                        ("bin_size", 5000)):
        with pytest.raises(AttributeError):
            setattr(A, attr, value)
    A.name = "renamed"
    assert A.name == "renamed"


def test_ep_columns_are_replaced_never_edited_and_cast_to_float64():
    A = g1()
    with pytest.raises(ValueError, match="read-only"):
        A.ep["w"][:] = 0
    with pytest.raises(ValueError, match="read-only"):
        A.ep.w[0] = 0
    new = np.arange(9)                                                   # int, writable
    A.ep["w"] = new
    assert A.ep["w"].dtype == np.float64 and A.ep["w"].tolist() == list(map(float, range(9)))
    assert not A.ep["w"].flags.writeable and new.flags.writeable
    new[0] = 100
    assert A.ep["w"][0] == 0.0
    ro = np.linspace(0, 1, 9)
    ro.flags.writeable = False
    A.ep.x = ro                                                          # attribute access stores the item
    assert np.shares_memory(A.ep["x"], ro)


def test_vp_columns_are_replaced_and_not_coerced():
    A = g1()
    A.vp["k"] = np.arange(8, dtype=np.int16)
    A.vp.label = np.array(list("abcdefgh"), dtype=object)
    assert A.vp["k"].dtype == np.int16 and A.vp["label"].dtype == object
    with pytest.raises(ValueError, match="read-only"):
        A.vp["k"][0] = 3
    A.vp["k"] = np.ones(8)
    assert A.vp["k"].tolist() == [1.0] * 8


def test_state_properties():
    A = g1()
    assert A.n_links == 9 and len(A.src) == 9
    assert A.degree.dtype == np.int64
    assert A.degree.tolist() == [3, 3, 2, 3, 2, 1, 2, 2]
    assert A.is_cis.tolist() == [True] * 7 + [False, False]
    assert A.n_trans == 2
    assert A.columns == ["src", "tgt", "uid1", "uid2", "chrom1", "chrom2", "cis", "w"]
    assert A.shape == (9, 8)
    assert len(A) == A.n_loci == 8
    with pytest.raises(AttributeError):
        A.fit                                                            # only after normalize


def test_computed_properties_are_new_writable_arrays():
    A = g1()
    d = A.degree
    d[0] = 99
    assert A.degree[0] == 3
    c = A.is_cis
    c[:] = False
    assert A.is_cis[0]


def test_init_defaults_give_an_empty_graph():
    L = cre_loci()
    A = Architecture(L)                                                  # src = tgt = (), ep = vp = None
    assert A.n_links == 0 and A.src.dtype == np.int32 and A.tgt.dtype == np.int32
    assert len(A.ep) == 0 and len(A.vp) == 0 and A.name == "Architecture"
    assert A.degree.tolist() == [0] * 8 and A.n_loci == 0 and len(A) == 0 and A.n_trans == 0
    assert list(A.chroms()) == [] and A.cis.n_links == 0 and A.trans.n_links == 0 and list(A) == []
    assert A.columns == ["src", "tgt", "uid1", "uid2", "chrom1", "chrom2", "cis"] and A.shape == (0, 7)
    B = Architecture(L, [0, 2], [1, 3])                                  # edges without ep: no edge column
    assert len(B.ep) == 0 and B.columns == A.columns and B.shape == (2, 7)


def test_vp_and_later_ep_lengths_are_not_checked():
    A = g1()
    A.vp["short"] = np.ones(3)                                           # not aligned to the 8 rows: stored as given
    A.ep["long"] = np.arange(20)                                         # not aligned to the 9 edges: cast, stored
    assert A.vp["short"].tolist() == [1.0] * 3
    assert A.ep["long"].dtype == np.float64 and len(A.ep["long"]) == 20


# ── make ──────────────────────────────────────────────────────────────────────

def test_make_links_the_cres_of_each_loop():
    L = cre_loci()
    A = Architecture.make(L, loops_pairs(), r=500, verbose=False)
    assert edges(A) == MAKE_EDGES
    assert A.loci is L and A.name == "Skeleton"
    assert list(A.ep) == ["w", "d"] and A.ep["w"].tolist() == [0.0] * 11
    d = [abs(CENTRE[s] - CENTRE[t]) if CRE[s][0] == CRE[t][0] else np.inf for s, t in MAKE_EDGES]
    assert A.ep["d"].tolist() == d
    assert A.ep["d"].tolist()[:3] == [300, 4000, 8000]                   # by hand: 1400-1100, 5100-1100, 9100-1100
    assert len(A.vp) == 0
    assert A.n_trans == 2 and A.degree.tolist() == [4, 4, 3, 3, 2, 2, 2, 2]
    assert all(s < t for s, t in edges(A))


@pytest.mark.parametrize("r", [100, 500, 2500, 4000])
@pytest.mark.parametrize("dmax,trans", [(1e9, True), (20_000, True), (15_000, False), (14_999, True)])
def test_make_matches_brute_force(r, dmax, trans):
    L = cre_loci()
    A = Architecture.make(L, loops_pairs(), r=r, dmax=dmax, trans=trans, verbose=False)
    assert edges(A) == canonical(L, brute_make(CRE, LOOPS, r, dmax, trans))


def test_make_dmax_and_trans_by_hand():
    L = cre_loci()
    P = loops_pairs()
    assert edges(Architecture.make(L, P, r=500, dmax=20_000, verbose=False)) == \
        [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 4), (6, 7), (3, 6), (4, 7)]   # the long loop is skipped
    assert (2, 4) in edges(Architecture.make(L, P, r=500, dmax=15_000, verbose=False))   # mids exactly dmax apart
    assert (2, 4) not in edges(Architecture.make(L, P, r=500, dmax=14_999, verbose=False))
    A = Architecture.make(L, P, r=500, trans=False, verbose=False)
    assert A.n_trans == 0 and edges(A) == MAKE_EDGES[:9]


def test_make_anchor_window_is_half_open():
    cre = [("chr1", 0, 1000), ("chr1", 1999, 2000), ("chr1", 2000, 2100), ("chr1", 9000, 9100)]
    loop = [("chr1", 1400, 1600, "chr1", 9000, 9100)]                   # window [1000, 2000)
    A = Architecture.make(Loci.from_records(cre), loops_pairs(loop), r=500, verbose=False)
    assert edges(A) == [(1, 3)] == sorted(brute_make(cre, loop, 500))


def test_make_reads_bedpe_and_parquet_paths(tmp_path):
    L = cre_loci()
    P = loops_pairs()
    bedpe = tmp_path / "loops.bedpe"
    loops_frame().to_csv(bedpe, sep="\t", header=False, index=False)
    P.save(str(tmp_path / "loops.parquet"))
    for src in (str(bedpe), str(tmp_path / "loops.parquet")):
        A = Architecture.make(L, src, r=500, verbose=False)
        assert edges(A) == MAKE_EDGES and A.bin_size == 100


def test_make_keeps_the_bin_size_of_the_loops():
    loops = [("chr1", 1000, 6000, "chr1", 20000, 25000), ("chr1", 5000, 10000, "chr1", 20000, 25000)]
    A = Architecture.make(cre_loci(), loops_pairs(loops), r=2500, verbose=False)
    assert A.bin_size == 5000
    assert Architecture.make(cre_loci(), loops_pairs(), r=500, verbose=False).bin_size == 100


def test_make_rejects_other_inputs():
    L = cre_loci()
    with pytest.raises(TypeError, match="Pairs.from_frame"):
        Architecture.make(L, loops_frame(), verbose=False)
    with pytest.raises(TypeError, match="Loci.make|Loci.from_frame"):
        Architecture.make(pd.DataFrame(CRE, columns=["chrom", "start", "end"]), loops_pairs(), verbose=False)
    with pytest.raises(ValueError):
        Architecture.make(unsorted_loci(), loops_pairs(), verbose=False)


def test_make_recodes_the_loops_onto_the_cre_genome():
    g_loops = Genome(["chr2", "chr1"])                                   # other codes, other object
    L = cre_loci()
    A = Architecture.make(L, loops_pairs(genome=g_loops), r=500, verbose=False)
    assert edges(A) == MAKE_EDGES
    loops = LOOPS + [("chr3", 0, 100, "chr1", 1200, 1300)]
    with pytest.warns(UserWarning):                                      # loops on a chromosome the CREs lack
        Architecture.make(L, loops_pairs(loops), r=500, verbose=False)
    assert "chr3" in L.genome.names                                      # names of the loops are added


def test_make_naming_check():
    L = cre_loci()
    other_style = [("1", 1200, 1300, "1", 5050, 5150)]
    with pytest.raises(ValueError, match="rename_chroms"):
        Architecture.make(L, loops_pairs(other_style), r=500, verbose=False)
    sized = cre_loci(genome=Genome(sizes={"chr1": 100_000, "chr2": 50_000}))
    loops = LOOPS + [("chr3", 0, 100, "chr3", 5000, 5100)]
    with pytest.warns(UserWarning):
        A = Architecture.make(sized, loops_pairs(loops), r=500, verbose=False)
    assert edges(A) == MAKE_EDGES


def test_make_prints_one_summary_line(capsys):
    Architecture.make(cre_loci(), loops_pairs(), r=500, verbose=True)
    out = capsys.readouterr().out.strip().splitlines()
    assert len(out) == 1 and "[INFO]" in out[0]
    Architecture.make(cre_loci(), loops_pairs(), r=500, verbose=False)
    assert capsys.readouterr().out == ""


def test_make_on_the_fixture_tables(cre, pairs):
    """conftest `cre` and `pairs` with r=100: windows [mid - 100, mid + 100) catch exactly one CRE per anchor."""
    A = Architecture.make(cre, pairs, r=100, verbose=False)
    assert edges(A) == [(0, 2), (1, 4), (5, 6), (0, 5)]
    assert A.degree.tolist() == [2, 1, 1, 0, 1, 2, 1]


def test_make_distance_uses_integer_centres():
    """Centres (start + end) // 2: (0, 101) -> 50 and (1000, 1002) -> 1001, so d = 951 (float centres give 950.5)."""
    L = Loci.from_records([("chr1", 0, 101), ("chr1", 1000, 1002)])
    A = Architecture.make(L, loops_pairs([("chr1", 0, 100, "chr1", 1000, 1002)]), r=100, verbose=False)
    assert edges(A) == [(0, 1)] and A.ep["d"].tolist() == [951.0]


# ── from_edges / from_frame / from_scipy ──────────────────────────────────────

def test_from_edges_keywords_become_edge_columns():
    L = cre_loci()
    vp = {"lab": np.arange(8)}
    A = Architecture.from_edges(L, [3, 0], [1, 2], name="E", vp=vp, w=[4.0, 2.0], n=[40, 20])
    assert edges(A) == [(0, 2), (1, 3)]                                  # (3, 1) swapped, then re-sorted
    assert A.ep["w"].tolist() == [2.0, 4.0] and A.ep["n"].tolist() == [20.0, 40.0]
    assert list(A.ep) == ["w", "n"] and A.ep["n"].dtype == np.float64
    assert A.name == "E" and A.vp["lab"].tolist() == list(range(8)) and A.bin_size is None
    assert A.loci is L


def test_from_edges_checks_the_loci():
    with pytest.raises(TypeError):
        Architecture.from_edges(pd.DataFrame(CRE, columns=["chrom", "start", "end"]), [0], [1])
    with pytest.raises(ValueError):
        Architecture.from_edges(unsorted_loci(), [0], [1])


def test_from_frame_round_trips_edges_frame():
    A = g1(x=lambda e: 10 * G1[e])
    L = A.loci
    df = A.edges_frame()
    for frame in (df, df[["uid1", "uid2", "w", "x"]]):
        B = Architecture.from_frame(L, frame)
        assert edges(B) == edges(A) and list(B.ep) == ["w", "x"]
        assert B.ep["w"].tolist() == A.ep["w"].tolist() and B.ep["x"].tolist() == A.ep["x"].tolist()
        assert len(B.vp) == 0 and B.name == "Architecture" and B.loci is L
    import polars as pl
    import pyarrow as pa
    assert edges(Architecture.from_frame(L, pl.from_pandas(df))) == edges(A)
    assert edges(Architecture.from_frame(L, pa.Table.from_pandas(df, preserve_index=False))) == edges(A)


def test_from_frame_columns():
    L = cre_loci()
    df = pd.DataFrame({"a": [3, 0], "b": [1, 2], "w": [4, 2], "flag": [True, False], "label": ["x", "y"],
                       "q": [0.5, 0.25]})
    A = Architecture.from_frame(L, df, src="a", tgt="b", name="F")
    assert edges(A) == [(0, 2), (1, 3)] and A.name == "F"
    assert list(A.ep) == ["w", "q"]                                      # numeric, non-bool columns only
    assert A.ep["w"].dtype == np.float64 and A.ep["w"].tolist() == [2.0, 4.0] and A.ep["q"].tolist() == [0.25, 0.5]


def test_from_frame_errors():
    L = cre_loci()
    with pytest.raises(ValueError):
        Architecture.from_frame(L, pd.DataFrame({"x": [1], "y": [2]}))   # neither column pair
    with pytest.raises(ValueError):
        Architecture.from_frame(L, pd.DataFrame({"uid1": [L.uid[0]], "uid2": ["chr9:1-2(.)"]}))
    with pytest.raises(ValueError):
        Architecture.from_frame(L, pd.DataFrame({"src": [0, 1], "tgt": [1, 0]}))   # repeated edge
    with pytest.raises(TypeError, match="Loci.make|Loci.from_frame"):
        Architecture.from_frame(pd.DataFrame(CRE, columns=["chrom", "start", "end"]),
                                pd.DataFrame({"src": [0], "tgt": [1]}))


def test_from_frame_reads_rows_before_uids():
    """With both column pairs present, the rows of `src` / `tgt` name the vertices; `uid1` / `uid2` are not read."""
    L = cre_loci()
    df = pd.DataFrame({"src": [2], "tgt": [0], "uid1": [L.uid[1]], "uid2": [L.uid[3]], "w": [5.0]})
    A = Architecture.from_frame(L, df)
    assert edges(A) == [(0, 2)] and list(A.ep) == ["w"] and A.ep["w"].tolist() == [5.0]


def test_from_scipy_reads_the_strict_upper_triangle():
    import scipy.sparse as sp
    L = cre_loci()
    M = np.zeros((8, 8))
    M[0, 2] = 2.0
    M[1, 3] = 4.0
    M[4, 4] = 9.0                                                        # diagonal: ignored
    M[6, 1] = 5.0                                                        # lower only: no edge
    M[2, 5], M[5, 2] = 3.0, 7.0                                          # the lower value is ignored
    A = Architecture.from_scipy(L, sp.csr_matrix(M))
    assert edges(A) == [(0, 2), (1, 3), (2, 5)] and A.ep["w"].tolist() == [2.0, 4.0, 3.0]
    assert A.ep["w"].dtype == np.float64 and A.name == "Architecture" and A.bin_size is None
    B = Architecture.from_scipy(L, sp.csr_matrix(M), weight="c", name="S")
    assert list(B.ep) == ["c"] and B.name == "S"
    with pytest.raises(TypeError):
        Architecture.from_scipy(pd.DataFrame(CRE, columns=["chrom", "start", "end"]), sp.csr_matrix(M))


def test_from_scipy_round_trips_to_scipy():
    A = g1()
    B = Architecture.from_scipy(A.loci, A.to_scipy())
    assert edges(B) == edges(A) and B.ep["w"].tolist() == A.ep["w"].tolist()


# ── views: chrom, cis, trans, chroms ──────────────────────────────────────────

def test_chrom_is_a_zero_copy_view_sharing_vp():
    A = g1()
    v = A.chrom("chr1")
    assert edges(v) == G1_ORDER[:6] and v.ep["w"].tolist() == [G1[e] for e in G1_ORDER[:6]]
    assert v.name == "Architecture:chr1" and v.loci is A.loci and v.vp is A.vp
    assert np.shares_memory(v.src, A.src) and np.shares_memory(v.ep["w"], A.ep["w"])
    for arr in (v.src, v.tgt, v.ep["w"]):
        with pytest.raises(ValueError, match="read-only"):
            arr[0] = 0
    assert edges(A.chrom("chr2")) == [(6, 7)]
    v.vp["mark"] = np.ones(8)                                            # a vertex column lands in the parent
    assert "mark" in A.vp
    v.ep["w"] = np.zeros(6)                                              # rebinding changes only the view
    assert A.ep["w"].tolist() == [G1[e] for e in G1_ORDER]


def test_chrom_unknown_or_without_edges_is_empty():
    L = Loci.from_records(CRE + [("chr3", 0, 100)])
    A = Architecture.from_edges(L, [0, 3], [8, 4])                       # chr3 only in a trans edge
    assert A.chrom("chr9").n_links == 0 and A.chrom("chr3").n_links == 0 and A.chrom("chr2").n_links == 0
    assert [c for c, _ in A.chroms()] == ["chr1"]


def test_views_carry_bin_size_but_not_fit():
    A = Architecture.make(cre_loci(), loops_pairs(), r=500, verbose=False)
    A.ep["w"] = np.arange(1.0, 12.0)
    A.normalize(verbose=False)
    for v in (A.chrom("chr1"), A.cis, A.trans, A.subgraph(rows=[0, 1, 2]), A.region("chr1:0-6,000"), A & A,
              A.copy()):
        assert v.bin_size == 100
        assert not hasattr(v, "fit")


def test_cis_and_trans():
    A = g1()
    assert edges(A.cis) == G1_ORDER[:7] and edges(A.trans) == [(3, 6), (4, 7)]
    assert A.cis.name == "Architecture:cis" and A.trans.name == "Architecture:trans"
    assert A.trans.ep["w"].tolist() == [6.0, 8.0]
    assert A.cis is not A.cis                                            # a new view on each access
    assert A.trans.vp is A.vp and A.cis.loci is A.loci
    assert np.shares_memory(A.trans.tgt, A.tgt)
    assert A.cis.n_trans == 0 and A.trans.n_trans == 2


def test_chroms_yields_each_cis_block_in_order():
    A = g1()
    it = A.chroms()
    assert iter(it) is it                                                # a generator, not a list
    got = [(c, edges(v), v.name) for c, v in it]
    assert got == [("chr1", G1_ORDER[:6], "Architecture:chr1"), ("chr2", [(6, 7)], "Architecture:chr2")]


# ── subgraph / region ─────────────────────────────────────────────────────────

def test_subgraph_rows_mask_vp():
    A = g1()
    assert edges(A.subgraph(rows=[0, 1, 3])) == [(0, 1), (0, 3), (1, 3)]
    mask = np.zeros(8, bool)
    mask[[6, 7]] = True
    assert edges(A.subgraph(rows=[0, 1], mask=mask)) == [(6, 7)]          # mask wins over rows
    A.vp["grp"] = np.array([1, 1, 2, 1, 2, 3, 3, 3])
    assert edges(A.subgraph(vp="grp", values=1)) == [(0, 1), (0, 3), (1, 3)]
    assert edges(A.subgraph(vp="grp", values=[2, 3])) == [(2, 4), (6, 7), (4, 7)]
    assert edges(A.subgraph(vp="grp", values=np.array([3]))) == [(6, 7)]
    assert edges(A.subgraph(vp="grp", values={1, 2})) == [(0, 1), (0, 2), (0, 3), (1, 3), (2, 4)]
    assert edges(A.subgraph(rows=[0], mask=mask, vp="grp", values=1)) == [(6, 7)]
    assert A.subgraph().n_links == 0
    s = A.subgraph(rows=[0, 1, 3])
    assert s.name == "Architecture_sub" and A.subgraph(rows=[0], name="mine").name == "mine"
    assert s.loci is A.loci and s.vp is A.vp
    assert s.ep["w"].tolist() == [1.0, 3.0, 4.0]


def test_subgraph_edge_arrays_are_read_only_copies():
    A = g1()
    s = A.subgraph(rows=[0, 1, 3])
    for mine, parent in ((s.src, A.src), (s.tgt, A.tgt), (s.ep["w"], A.ep["w"])):
        assert not np.shares_memory(mine, parent)                       # fancy-index copies, not slices
        with pytest.raises(ValueError, match="read-only"):
            mine[0] = 0
    s.ep["w"] = np.zeros(3)
    assert A.ep["w"].tolist() == [G1[e] for e in G1_ORDER]


@pytest.mark.parametrize("seed", range(6))
def test_subgraph_matches_brute_force(seed):
    A = g1()
    rows = np.random.default_rng(seed).choice(8, size=4, replace=False)
    want = [e for e in G1_ORDER if e[0] in rows and e[1] in rows]
    s = A.subgraph(rows=rows)
    assert edges(s) == want and s.ep["w"].tolist() == [G1[e] for e in want]


def _region_rows(region):
    c, s, e = region
    return {i for i, (cc, a, b) in enumerate(CRE) if cc == c and a < e and b > s}


@pytest.mark.parametrize("region,tup", [("chr1:1,000-1,500", ("chr1", 1000, 1500)),
                                        ("chr1:9,100-20,100", ("chr1", 9100, 20100)),
                                        ("chr1:0-6 kb", ("chr1", 0, 6000)),
                                        ("chr2:0-100,000", ("chr2", 0, 100_000)),
                                        ("chr1:1,200-1,300", ("chr1", 1200, 1300)),
                                        ("chr1:1,199-1,301", ("chr1", 1199, 1301))])
def test_region_matches_brute_force(region, tup):
    A = g1()
    rows = _region_rows(tup)
    both = A.region(region)
    one = A.region(region, both=False)
    assert edges(both) == [e for e in G1_ORDER if e[0] in rows and e[1] in rows]
    assert edges(one) == [e for e in G1_ORDER if e[0] in rows or e[1] in rows]
    assert edges(A.region(Locus(*tup), both=False)) == edges(one)
    assert both.vp is A.vp and both.loci is A.loci and both.name.startswith("Architecture:")


def test_region_by_hand():
    A = g1()
    assert edges(A.region("chr1:1,000-1,500")) == [(0, 1)]
    assert edges(A.region("chr1:1,000-1,500", both=False)) == [(0, 1), (0, 2), (0, 3), (1, 3), (1, 5)]
    assert edges(A.region("chr1:9,100-20,100", both=False)) == [(0, 3), (1, 3), (2, 4), (3, 6), (4, 7)]
    assert A.region("chr1:1,200-1,300").n_links == 0                     # numbers used as given: no CRE
    assert A.region("chr9:0-1,000").n_links == 0
    with pytest.raises(TypeError):
        A.region(("chr1", 1000, 1500))


# ── neighbors and the container protocol ─────────────────────────────────────

def test_neighbors_of_one_vertex():
    A = g1(x=lambda e: 10 * G1[e])
    L = A.loci
    nb = A.neighbors(1)
    assert isinstance(nb, pd.DataFrame)
    assert list(nb.columns) == ["row", "uid", "chrom", "cis", "w", "x"]
    assert nb["row"].tolist() == [3, 5, 0]                               # src edges first, then tgt edges
    assert nb["uid"].tolist() == [L.uid[3], L.uid[5], L.uid[0]]
    assert nb["w"].tolist() == [4.0, 9.0, 1.0] and nb["x"].tolist() == [40.0, 90.0, 10.0]
    nb3 = A.neighbors(3)
    assert nb3["row"].tolist() == [6, 0, 1] and nb3["cis"].tolist() == [False, True, True]
    assert nb3["chrom"].tolist() == ["chr2", "chr1", "chr1"]
    for x in (L.uid[3], L[3]):
        pd.testing.assert_frame_equal(A.neighbors(x), nb3)


def test_neighbors_errors():
    A = g1()
    with pytest.raises(TypeError):
        A.neighbors(Locus("chr1", 9000, 9200))
    with pytest.raises(KeyError):
        A.neighbors("chr9:1-2(.)")


def test_neighbors_of_several_vertices_leave_out_inner_edges():
    A = g1()
    L = A.loci
    nb = A.neighbors([3, 1])
    assert list(nb.columns) == ["source", "row", "uid", "chrom", "cis", "w"]
    assert nb["source"].tolist() == [3, 3, 1, 1]
    assert nb["row"].tolist() == [6, 0, 5, 0]                            # (1, 3) is inside the set; 0 twice
    assert nb["w"].tolist() == [6.0, 3.0, 9.0, 1.0]
    assert nb["cis"].tolist() == [False, True, True, True]
    for x in (np.array([3, 1]), [L.uid[3], L.uid[1]]):
        pd.testing.assert_frame_equal(A.neighbors(x).reset_index(drop=True), nb.reset_index(drop=True))
    rep = A.neighbors([3, 1, 3])                                         # 3 twice is one vertex of the set
    assert set(zip(rep["source"], rep["row"])) == {(3, 6), (3, 0), (1, 5), (1, 0)}


def test_neighbors_never_show_a_self_loop():
    A = Architecture.from_edges(cre_loci(), [2, 0], [2, 2], w=[5.0, 1.0])
    assert A.neighbors(2)["row"].tolist() == [0]


def test_a_locusview_is_resolved_by_its_row_even_from_another_loci():
    A = g1()
    L = A.loci
    other = Loci.from_records([("chr5", 0, 10), ("chr5", 20, 30), ("chr5", 40, 50), ("chr5", 60, 70)])
    pd.testing.assert_frame_equal(A.neighbors(other[3]), A.neighbors(3))   # row 3 of `other` names vertex 3
    assert A[other[3]] == A[3]
    assert A[L.uid[0], L.uid[3]] == A[0, 3] == A[L[3], L[0]] == {"w": 3.0}


def test_container_protocol():
    A = g1(x=lambda e: 10 * G1[e])
    L = A.loci
    assert A[1] == {L.uid[3]: 4.0, L.uid[5]: 9.0, L.uid[0]: 1.0}
    assert all(type(v) is float for v in A[1].values())
    assert A[L.uid[1]] == A[1] == A[L[1]]
    with pytest.raises(TypeError, match="neighbors"):
        A[[0, 1]]
    with pytest.raises(TypeError, match="neighbors"):
        A[np.array([0, 1])]
    assert A[0, 3] == {"w": 3.0, "x": 30.0} == A[3, 0]
    assert all(type(v) is float for v in A[0, 3].values())
    assert A[0, 7] is None
    assert L.uid[0] in A and "chr9:1-2(.)" not in A
    assert list(A) == G1_ORDER and all(type(i) is int for e in A for i in e)


def test_container_without_w_and_unlinked_rows():
    L = cre_loci()
    A = Architecture(L, [0, 2], [1, 3])
    assert A[0] == {L.uid[1]: 0.0}
    assert len(A) == 4 and L.uid[5] not in A and L.uid[2] in A


def test_repr_html_changes_nothing():
    A = g1()
    before = (edges(A), A.ep["w"].tolist(), list(A.vp))
    html = A._repr_html_()
    assert isinstance(html, str) and "<" in html
    assert (edges(A), A.ep["w"].tolist(), list(A.vp)) == before


# ── near ──────────────────────────────────────────────────────────────────────

def _near_brute(A, chrom, s, e, r, mode):
    lo, hi = max(s - r, 0), e + r
    deg = A.degree
    out = []
    for i, (c, a, b) in enumerate(CRE):
        if c != chrom or deg[i] == 0:
            continue
        hit = (a < hi and b > lo) if mode == "overlap" else (lo <= (a + b) // 2 < hi)
        if hit:
            out.append(i)
    return out


WINDOWS = [("chr1", 0, 1000), ("chr1", 0, 1001), ("chr1", 1150, 1350), ("chr1", 1200, 1300),
           ("chr1", 1100, 1100), ("chr1", 1000, 1000), ("chr1", 1099, 1101), ("chr1", 4000, 21000),
           ("chr1", 49000, 60000), ("chr2", 0, 10000), ("chr2", 8150, 9000)]


@pytest.mark.parametrize("mode", ["overlap", "center"])
@pytest.mark.parametrize("r", [0, 100, 3000])
def test_near_matches_brute_force(mode, r):
    A = Architecture.make(cre_loci(), loops_pairs(), r=500, dmax=20_000, verbose=False)   # CRE 5 unlinked
    assert A.degree[5] == 0
    for c, s, e in WINDOWS:
        want = _near_brute(A, c, s, e, r, mode)
        for region in (f"{c}:{s}-{e}", Locus(c, s, e)):
            got = A.near(region, r=r, mode=mode)
            assert isinstance(got, Loci) and got.genome is A.loci.genome
            assert got.to_records() == [CRE[i] + (".",) for i in want], (region, r, mode)


def test_near_by_hand():
    A = Architecture.make(cre_loci(), loops_pairs(), r=500, dmax=20_000, verbose=False)
    assert A.near("chr1:0-1,000").to_records() == []                     # CRE 0 starts at 1,000
    assert A.near("chr1:0-1,000", r=1).to_records() == [("chr1", 1000, 1200, ".")]
    assert len(A.near(Locus("chr1", 1100, 1100))) == 1                   # strictly inside CRE 0
    assert len(A.near(Locus("chr1", 1000, 1000))) == 0                   # at its start: not strictly inside
    assert len(A.near(Locus("chr1", 1100, 1100), mode="center")) == 0    # an empty window holds no centre
    assert A.near("chr1:49,000-60,000").to_records() == []               # CRE 5 has no link
    assert len(A.near("chr1:1,150-1,350", mode="center")) == 0           # centres 1,100 and 1,400 outside
    assert len(A.near("chr1:1,150-1,350")) == 2


def test_near_errors():
    A = g1()
    with pytest.raises(TypeError):
        A.near(("chr1", 0, 1000))
    with pytest.raises(ValueError):
        A.near("chr1:0-1,000", mode="nearest")


# ── gene_anchors / gene_links / group_contact ────────────────────────────────
# Fixture GTF: gene records GENE_A (row 0, TSS chr1:1000 +), GENE_B (row 1, TSS chr1:10999 -),
# GENE_C (row 2, TSS chr2:20000 +).

def gtf_lines(genes):
    """A GTF with one gene, transcript and exon per (gene_id, name, chrom, start1, end1, strand)."""
    out = []
    for gid, name, chrom, s, e, strand in genes:
        attrs = f'gene_id "{gid}"; gene_name "{name}"; gene_type "protein_coding";'
        out.append(f"{chrom}\tx\tgene\t{s}\t{e}\t.\t{strand}\t.\t{attrs}")
        out.append(f'{chrom}\tx\ttranscript\t{s}\t{e}\t.\t{strand}\t.\t{attrs} transcript_id "T{gid}";')
        out.append(f'{chrom}\tx\texon\t{s}\t{e}\t.\t{strand}\t.\t{attrs} transcript_id "T{gid}"; exon_number "1";')
    return "\n".join(out) + "\n"


def write_genes(tmp_path, genes, name="g.gtf"):
    p = tmp_path / name
    p.write_text(gtf_lines(genes))
    return gb.Genes.make(str(p))


def _anchors_brute(A, G, r, mode, linked):
    """(gene, gene_name, row) by brute force: window [t - r, t + r + 1) around each gene record's TSS start."""
    L = A.loci
    chroms, starts, ends = L.chroms, L.starts, L.ends
    deg = A.degree
    out = []
    for g in range(len(G.genes["gene_name"])):
        k = G.genes.tss[g]
        c, t = G.tss.chroms[k], int(G.tss.starts[k])
        lo, hi = max(t - r, 0), t + r + 1
        rows = [i for i in range(len(L)) if chroms[i] == c and (not linked or deg[i] > 0)
                and ((starts[i] < hi and ends[i] > lo) if mode == "overlap"
                     else lo <= (starts[i] + ends[i]) // 2 < hi)]
        out += [(g, G.genes.gene_name[g], i) for i in sorted(rows, key=lambda i: starts[i])]
    return out


@pytest.mark.parametrize("r", [500, 1000, 5000, 50_000])
@pytest.mark.parametrize("mode", ["overlap", "center"])
@pytest.mark.parametrize("linked", [True, False])
def test_gene_anchors_matches_brute_force(gtf_path, r, mode, linked):
    G = gb.Genes.make(gtf_path)
    A = Architecture.make(cre_loci(), loops_pairs(), r=500, dmax=20_000, verbose=False)   # CRE 5 unlinked
    got = A.gene_anchors(G, r=r, mode=mode, linked=linked)
    assert list(got.columns) == ["gene", "gene_name", "row"]
    assert list(got.itertuples(index=False, name=None)) == _anchors_brute(A, G, r, mode, linked)


def test_gene_anchors_by_hand(gtf_path):
    G = gb.Genes.make(gtf_path)
    A = g1()
    got = A.gene_anchors(G)                                              # r=5000, centre mode
    assert list(got.itertuples(index=False, name=None)) == \
        [(0, "GENE_A", 0), (0, "GENE_A", 1), (0, "GENE_A", 2), (1, "GENE_B", 3)]
    got = A.gene_anchors(G, r=1000)                                      # GENE_A [0, 2001); GENE_B [9999, 12000)
    assert list(got.itertuples(index=False, name=None)) == [(0, "GENE_A", 0), (0, "GENE_A", 1)]
    B = Architecture.make(cre_loci(), loops_pairs(), r=500, dmax=20_000, verbose=False)
    assert 5 not in B.gene_anchors(G, r=50_000)["row"].tolist()          # CRE 5 has no link ...
    assert 5 in B.gene_anchors(G, r=50_000, linked=False)["row"].tolist()   # ... unless linked=False


def test_gene_anchors_keys_by_gene_record_not_name(tmp_path):
    G = write_genes(tmp_path, [("G1", "DUP", "chr1", 1001, 2000, "+"), ("G2", "DUP", "chr1", 9001, 9500, "+")])
    got = g1().gene_anchors(G, r=500)                                    # [500, 1501) and [8500, 9501)
    assert list(got.itertuples(index=False, name=None)) == [(0, "DUP", 0), (0, "DUP", 1), (1, "DUP", 3)]


def test_gene_anchors_errors_and_naming_check(gtf_path, tmp_path):
    A = g1()
    with pytest.raises(ValueError):
        A.gene_anchors(gb.Genes.make(gtf_path), mode="nearest")
    G1style = write_genes(tmp_path, [("G1", "X", "1", 1001, 2000, "+")], "one.gtf")
    with pytest.raises(ValueError, match="rename_chroms"):
        A.gene_anchors(G1style)
    sized = Architecture.from_edges(cre_loci(genome=Genome(sizes={"chr1": 100_000, "chr2": 50_000})),
                                    [0, 1], [3, 2])
    G3 = write_genes(tmp_path, [("G1", "X", "chr1", 1001, 2000, "+"), ("G2", "Y", "chr3", 1001, 2000, "+")],
                     "three.gtf")
    with pytest.warns(UserWarning):
        got = sized.gene_anchors(G3, r=500)
    assert got["gene"].tolist() == [0, 0]


def _expected_links(activity=None, scale=1.0):
    rows = [(0, "GENE_A", 0, "anchor", np.nan, np.nan), (0, "GENE_A", 1, "anchor", np.nan, np.nan),
            (0, "GENE_A", 2, "anchor", np.nan, np.nan),
            (0, "GENE_A", 3, "partner", 7.0 * scale, 7 / 21), (0, "GENE_A", 4, "partner", 5.0 * scale, 5 / 21),
            (0, "GENE_A", 5, "partner", 9.0 * scale, 9 / 21),
            (1, "GENE_B", 3, "anchor", np.nan, np.nan),
            (1, "GENE_B", 0, "partner", 3.0 * scale, 3 / 13), (1, "GENE_B", 1, "partner", 4.0 * scale, 4 / 13),
            (1, "GENE_B", 6, "partner", 6.0 * scale, 6 / 13)]
    df = pd.DataFrame(rows, columns=["gene", "gene_name", "row", "role", "contact", "share"])
    if activity is not None:
        df["abc"] = [np.nan] * 3 + [28 / 107, 25 / 107, 54 / 107] + [np.nan] + [3 / 53, 8 / 53, 42 / 53]
    return df


def _check_links(got, want):
    assert list(got.columns) == list(want.columns)
    for c in ("gene", "row"):
        assert got[c].tolist() == want[c].tolist()
    for c in ("gene_name", "role"):
        assert got[c].tolist() == want[c].tolist()
    for c in [c for c in want.columns if c in ("contact", "share", "abc")]:
        np.testing.assert_allclose(got[c].to_numpy(float), want[c].to_numpy(float), rtol=1e-12)


def test_gene_links_by_hand(gtf_path):
    """GENE_A anchors 0, 1, 2: partners 3 (3 + 4), 4 (5), 5 (9). GENE_B anchor 3: partners 0 (3), 1 (4), 6 (6)."""
    G = gb.Genes.make(gtf_path)
    A = g1(n=lambda e: 100.0 - G1[e])
    _check_links(A.gene_links(G), _expected_links())                     # default key: the raw column w
    act = np.arange(1.0, 9.0)                                            # abc = activity x share, sums to 1
    _check_links(A.gene_links(G, activity=act), _expected_links(act))
    A.vp["act"] = act
    _check_links(A.gene_links(G, activity="act"), _expected_links(act))


def test_gene_links_key_and_zero_contact(gtf_path):
    G = gb.Genes.make(gtf_path)
    A = g1(x=lambda e: 10 * G1[e], z=lambda e: 0.0)
    _check_links(A.gene_links(G, key="x"), _expected_links(scale=10.0))
    z = A.gene_links(G, key="z", activity=np.ones(8))
    part = z[z["role"] == "partner"]
    assert part["contact"].tolist() == [0.0] * 6
    assert part["share"].isna().all() and part["abc"].isna().all()        # no contact: no share


def test_gene_links_errors(gtf_path):
    G = gb.Genes.make(gtf_path)
    A = g1()
    with pytest.raises(ValueError):
        A.gene_links(G, key="n")
    with pytest.raises(ValueError):
        A.gene_links(G, activity="missing")
    for bad in (np.ones(7), -np.ones(8), np.r_[np.ones(7), np.nan], np.r_[np.ones(7), np.inf]):
        with pytest.raises(ValueError):
            A.gene_links(G, activity=bad)


def test_gene_links_window_r(gtf_path):
    """r=1000: GENE_A [0, 2001) holds centres 1,100 and 1,400 (rows 0, 1): partners 2 (2), 3 (3 + 4), 5 (9);
    GENE_B [9,999, 12,000) holds no centre, so it has no row."""
    G = gb.Genes.make(gtf_path)
    rows = [(0, "GENE_A", 0, "anchor", np.nan, np.nan), (0, "GENE_A", 1, "anchor", np.nan, np.nan),
            (0, "GENE_A", 2, "partner", 2.0, 2 / 18), (0, "GENE_A", 3, "partner", 7.0, 7 / 18),
            (0, "GENE_A", 5, "partner", 9.0, 9 / 18)]
    _check_links(g1().gene_links(G, r=1000),
                 pd.DataFrame(rows, columns=["gene", "gene_name", "row", "role", "contact", "share"]))


def test_gene_inputs_must_be_genes(gtf_path):
    A = g1()
    for call in (lambda x: A.gene_anchors(x), lambda x: A.gene_links(x), lambda x: A.annotate(x, verbose=False)):
        with pytest.raises(TypeError, match="Genes"):
            call(gtf_path)                                               # a path, not a Genes
        with pytest.raises(TypeError, match="Genes"):
            call(cre_loci())


def test_group_contact_by_hand():
    A = g1(x=lambda e: 10 * G1[e])
    got = A.group_contact({"a": [0, 1, 2], "b": np.array([3]), "c": [2, 4], "all": np.arange(8)})
    assert list(got.columns) == ["group", "contact", "n_partners"]
    assert got["group"].tolist() == ["a", "b", "c", "all"]
    assert got["contact"].tolist() == [21.0, 13.0, 10.0, 0.0]            # c: (0, 2) + (4, 7); (2, 4) inside
    assert got["n_partners"].tolist() == [3, 3, 2, 0]                     # a: 3 counted once (joined to 0 and 1)
    seq = A.group_contact([[0, 1, 2], [3]], key="x")
    assert seq["group"].tolist() == [0, 1] and seq["contact"].tolist() == [210.0, 130.0]


def test_group_contact_split():
    A = g1()
    A.vp["prom"] = np.array([True, False, False, True, False, False, False, False])
    got = A.group_contact({"a": [0, 1, 2], "b": [3]}, split="prom")
    assert list(got.columns) == ["group", "split", "contact", "n_partners"]
    assert list(got.itertuples(index=False, name=None)) == [("a", False, 14.0, 2), ("a", True, 7.0, 1),
                                                            ("b", False, 10.0, 2), ("b", True, 3.0, 1)]


def test_group_contact_default_key_and_errors():
    A = g1(n=lambda e: 1.0)
    assert A.group_contact({"a": [0, 1, 2]})["contact"].tolist() == [21.0]   # reads w, not n
    with pytest.raises(ValueError):
        A.group_contact({"a": [0]}, key="missing")
    with pytest.raises(ValueError):
        A.group_contact({"a": [0]}, split="missing")


# ── add_mcool ─────────────────────────────────────────────────────────────────
# 1 kb bins on chr1 (20 kb). CRE centres 200, 700 (bin 0), 5200 (bin 5), 10050 (bin 10: the CRE starts in bin 9),
# 10600 (bin 10). Pixels: (0, 5) = 12, (5, 10) = 7, (9, 10) = 4, self-contacts (0, 0) = 500, (9, 9) = 300.
SPLIT_CRE = [("chr1", 100, 300), ("chr1", 600, 800), ("chr1", 5100, 5300), ("chr1", 9800, 10300),
             ("chr1", 10500, 10700)]
SPLIT_PIXELS = {(0, 0): 500, (0, 5): 12, (5, 10): 7, (9, 9): 300, (9, 10): 4}


def write_cool(uri, pixels, *, res=1000, sizes=None, mode="w", **bin_cols):
    """A cooler at `uri` holding `pixels` {(bin1, bin2): count} (upper triangle), extra bin columns given."""
    cooler = pytest.importorskip("cooler")
    sizes = sizes or {"chr1": 20_000}
    rows = [(c, s, min(s + res, n)) for c, n in sizes.items() for s in range(0, n, res)]
    bins = pd.DataFrame(rows, columns=["chrom", "start", "end"])
    for k, v in bin_cols.items():
        bins[k] = v
    keys = sorted(pixels)
    pix = pd.DataFrame({"bin1_id": [k[0] for k in keys], "bin2_id": [k[1] for k in keys],
                        "count": [pixels[k] for k in keys]})
    cooler.create_cooler(str(uri), bins, pix, ordered=True, mode=mode)
    return str(uri).split("::")[0]


@pytest.fixture
def split_cool(tmp_path):
    return write_cool(tmp_path / "split.cool", SPLIT_PIXELS)


def split_arch(pairs, loci=None):
    src, tgt = zip(*pairs)
    return Architecture.from_edges(Loci.from_records(SPLIT_CRE) if loci is None else loci, list(src), list(tgt))


def test_add_mcool_equal_split(split_cool):
    A = split_arch([(0, 2), (1, 2), (2, 4)])
    assert A.add_mcool(split_cool, verbose=False) is A
    assert A.ep["w"].tolist() == [6.0, 6.0, 7.0]                         # (0, 5) = 12 shared by two edges
    assert A.ep["w"].dtype == np.float64 and not A.ep["w"].flags.writeable


def test_add_mcool_takes_a_contacts_or_a_path(split_cool):
    a = split_arch([(0, 2), (1, 2), (2, 4), (0, 3)]).add_mcool(split_cool, verbose=False)
    b = split_arch([(0, 2), (1, 2), (2, 4), (0, 3)]).add_mcool(gb.Contacts.open(split_cool), verbose=False)
    assert a.ep["w"].tolist() == b.ep["w"].tolist() == [6.0, 0.0, 6.0, 7.0]   # (0, 3) on (0, 10): no pixel


def test_add_mcool_target_column(split_cool):
    A = split_arch([(0, 2), (2, 4)])
    A.ep["w"] = np.array([1.0, 2.0])
    A.add_mcool(split_cool, name="c", verbose=False)
    assert A.ep["c"].tolist() == [12.0, 7.0] and A.ep["w"].tolist() == [1.0, 2.0]


def test_add_mcool_equal_weights_are_the_equal_split(split_cool):
    A = split_arch([(0, 2), (1, 2), (2, 4), (3, 4)])
    w0 = A.copy().add_mcool(split_cool, verbose=False).ep["w"]
    assert w0.tolist() == [6.0, 6.0, 7.0, 0.0]                           # (3, 4): both in bin 10
    assert np.array_equal(A.copy().add_mcool(split_cool, weights=np.ones(5), verbose=False).ep["w"], w0)
    assert np.allclose(A.copy().add_mcool(split_cool, weights=np.full(5, 2.5), verbose=False).ep["w"], w0)
    A.vp["peak"] = np.ones(5, bool)
    assert np.array_equal(A.copy().add_mcool(split_cool, weights="peak", verbose=False).ep["w"], w0)


def test_add_mcool_peak_mask(split_cool):
    """CRE 1 has no peak in this sample: the pixel it shares with CRE 0 goes to CRE 0's edge alone."""
    A = split_arch([(0, 2), (1, 2), (2, 4)]).add_mcool(split_cool, weights=[1, 0, 1, 1, 1], verbose=False)
    assert A.ep["w"].tolist() == [12.0, 0.0, 7.0]
    B = split_arch([(0, 2), (1, 2)]).add_mcool(split_cool, weights=[3, 1, 1, 1, 1], verbose=False)
    assert B.ep["w"].tolist() == [9.0, 3.0]                              # in proportion to w_i * w_j


def test_add_mcool_pixel_without_weight_is_shared_equally(split_cool):
    A = split_arch([(0, 2), (1, 2), (2, 4)]).add_mcool(split_cool, weights=[0, 0, 1, 1, 1], verbose=False)
    assert A.ep["w"].tolist() == [6.0, 6.0, 7.0]                         # nobody in (0, 5) carries weight


def test_add_mcool_diagonal(split_cool):
    A = split_arch([(0, 1), (0, 2)])                                     # 0-1: both CREs in bin 0
    assert A.copy().add_mcool(split_cool, verbose=False).ep["w"].tolist() == [0.0, 12.0]
    assert A.copy().add_mcool(split_cool, diagonal=True, verbose=False).ep["w"].tolist() == [500.0, 12.0]


def test_add_mcool_bin_of_a_cre_is_the_bin_of_its_centre(split_cool):
    """The middle CRE starts in bin 9 but its centre (10,050) is in bin 10: its edge to the bin-9 CRE reads the
    loop pixel (9, 10), not bin 9's self-contact; its edge to the other bin-10 CRE is a diagonal edge."""
    L = Loci.from_records([("chr1", 9100, 9300), ("chr1", 9800, 10300), ("chr1", 10500, 10700)])
    A = split_arch([(0, 1), (0, 2), (1, 2)], L)
    assert A.copy().add_mcool(split_cool, verbose=False).ep["w"].tolist() == [2.0, 2.0, 0.0]
    assert A.copy().add_mcool(split_cool, diagonal=True, verbose=False).ep["w"].tolist() == [2.0, 2.0, 0.0]


@pytest.mark.parametrize("kw", [{}, {"diagonal": True}, {"weights": [1, 0, 1, 1, 1]},
                                {"weights": [0.5, 2, 1, 3, 1]}, {"weights": [0, 0, 0, 0, 0], "diagonal": True}])
def test_add_mcool_conserves_contact(split_cool, kw):
    """Every pixel touched is handed out once: the edge weights sum to the pixels' counts."""
    A = split_arch([(0, 1), (0, 2), (1, 2), (2, 3), (2, 4), (3, 4)]).add_mcool(split_cool, verbose=False, **kw)
    want = 12 + 7 + (500 if kw.get("diagonal") else 0)                  # (3, 4) on (10, 10): no pixel
    assert A.ep["w"].sum() == pytest.approx(want)


def test_add_mcool_bad_weights(split_cool):
    A = split_arch([(0, 2)])
    for bad in ([1, 1], [1, -1, 1, 1, 1], [1, np.nan, 1, 1, 1], [1, np.inf, 1, 1, 1]):
        with pytest.raises(ValueError):
            A.add_mcool(split_cool, weights=bad, verbose=False)
    with pytest.raises(ValueError):
        A.add_mcool(split_cool, weights="peak", verbose=False)


def test_add_mcool_balance(tmp_path):
    weight = np.ones(20)
    weight[5] = 2.0
    weight[10] = np.nan
    alt = np.full(20, 3.0)
    path = write_cool(tmp_path / "bal.cool", SPLIT_PIXELS, weight=weight, alt=alt)
    A = split_arch([(0, 2), (2, 4)])
    assert A.copy().add_mcool(path, verbose=False).ep["w"].tolist() == [12.0, 7.0]   # default: raw counts
    with pytest.warns(UserWarning, match=r"\b1\b"):
        B = A.copy().add_mcool(path, balance=True, verbose=False)
    assert B.ep["w"].tolist() == [24.0, 0.0]                             # 12 * 1 * 2; bin 10 is invalid
    assert A.copy().add_mcool(path, balance="alt", verbose=False).ep["w"].tolist() == [108.0, 63.0]


def test_add_mcool_resolution(tmp_path):
    mc = tmp_path / "two.mcool"
    write_cool(f"{mc}::resolutions/1000", SPLIT_PIXELS)
    write_cool(f"{mc}::resolutions/2000", {(0, 2): 40, (2, 5): 10}, res=2000, mode="a")
    A = split_arch([(0, 2), (1, 2), (2, 4)])                             # at 2 kb: bins 0, 0, 2, 5, 5
    assert A.copy().add_mcool(str(mc), resolution=1000, verbose=False).ep["w"].tolist() == [6.0, 6.0, 7.0]
    assert A.copy().add_mcool(str(mc), resolution=2000, verbose=False).ep["w"].tolist() == [20.0, 20.0, 10.0]
    C = gb.Contacts.open(str(mc), resolution=1000)
    assert A.copy().add_mcool(C, verbose=False).ep["w"].tolist() == [6.0, 6.0, 7.0]
    assert A.copy().add_mcool(C, resolution=2000, verbose=False).ep["w"].tolist() == [20.0, 20.0, 10.0]
    with pytest.raises(ValueError):
        A.copy().add_mcool(str(mc), verbose=False)                       # several resolutions: name one


def test_add_mcool_warns_on_another_bin_size(split_cool):
    L = Loci.from_records(SPLIT_CRE)
    same = loops_pairs([("chr1", 0, 1000, "chr1", 5000, 6000)])          # 1-kb anchors: bin size 1000
    A = Architecture.make(L, same, r=500, verbose=False)
    assert A.bin_size == 1000 and edges(A) == [(0, 2), (1, 2)]
    with warnings.catch_warnings():
        warnings.simplefilter("error", UserWarning)
        assert A.add_mcool(split_cool, verbose=False).ep["w"].tolist() == [6.0, 6.0]
    other = loops_pairs([("chr1", 0, 500, "chr1", 5000, 5500)])          # 500-bp anchors
    B = Architecture.make(L, other, r=500, verbose=False)
    assert B.bin_size == 500 and edges(B) == [(0, 2), (1, 2)]
    with pytest.warns(UserWarning, match=r"(?s)500.*1000|1000.*500"):
        B.add_mcool(split_cool, verbose=False)
    assert B.ep["w"].tolist() == [6.0, 6.0]


def test_add_mcool_naming_check(split_cool):
    L = Loci.from_records(SPLIT_CRE + [("chr2", 0, 100)])
    A = split_arch([(0, 2), (0, 5)], L)
    with pytest.warns(UserWarning, match=r"\b1\b"):                      # one CRE on a chromosome the file lacks
        A.add_mcool(split_cool, verbose=False)
    assert A.ep["w"].tolist() == [12.0, 0.0]
    other = Loci.from_records([("1", s, e) for _, s, e in SPLIT_CRE])
    with pytest.raises(ValueError, match="rename_chroms"):
        split_arch([(0, 2)], other).add_mcool(split_cool, verbose=False)


def test_add_mcool_path_errors_are_those_of_contacts_open(tmp_path):
    bad = tmp_path / "bad.cool"
    bad.write_text("not a cooler\n")
    with pytest.raises(ValueError):
        split_arch([(0, 2)]).add_mcool(str(bad), verbose=False)


def test_add_mcool_drops_the_cached_graph(split_cool):
    pytest.importorskip("graph_tool")
    A = split_arch([(0, 2), (2, 4)])
    g = A.graph()
    A.add_mcool(split_cool, verbose=False)
    g2 = A.graph()
    assert g2 is not g
    assert sorted(g2.ep["w"].a.tolist()) == [7.0, 12.0]


def test_add_mcool_prints_one_line(split_cool, capsys):
    split_arch([(0, 1), (0, 2)]).add_mcool(split_cool, verbose=True)
    out = capsys.readouterr().out.strip().splitlines()
    assert len(out) == 1


def test_add_mcool_after_make_reads_each_edge_pixel(tmp_path):
    """Loops -> edges -> pixels, end to end: each edge reads the pixel of its two CRE centres' bins, shared
    equally among the edges on that pixel; edges inside one bin get 0."""
    L = cre_loci()
    A = Architecture.make(L, loops_pairs(), r=500, verbose=False)
    sizes = {"chr1": 60_000, "chr2": 10_000}
    gbin = np.r_[CENTRE[:6] // 1000, 60 + CENTRE[6:] // 1000]              # global bin of each CRE centre
    key = {e: (min(gbin[e[0]], gbin[e[1]]), max(gbin[e[0]], gbin[e[1]])) for e in MAKE_EDGES}
    pixels, count = {}, {}
    for k, e in enumerate(MAKE_EDGES):
        if key[e][0] != key[e][1]:
            pixels[key[e]] = pixels.get(key[e], 0) + 10 * (k + 1)
            count[key[e]] = count.get(key[e], 0) + 1
    assert max(count.values()) == 2                                       # (0, 2) and (1, 2) share bins (1, 5)
    path = write_cool(tmp_path / "make.cool", pixels, sizes=sizes)
    with pytest.warns(UserWarning):                                       # loops' bin size 100, matrix 1000
        A.add_mcool(path, verbose=False)
    for e, w in edge_map(A).items():
        k = key[e]
        assert w == (0.0 if k[0] == k[1] else pixels[k] / count[k]), e


# ── normalize / prune ─────────────────────────────────────────────────────────

def test_normalize_recovers_an_exact_power_law():
    """Cis w = 1e6 * d^-1.5 exactly: any fit gives alpha 1.5, C 1e6 and n = 1; trans n = w / mean trans w."""
    pairs = [(0, 1), (0, 2), (0, 3), (1, 2), (2, 4), (6, 7), (3, 6), (4, 7)]
    d = {e: abs(CENTRE[e[0]] - CENTRE[e[1]]) for e in pairs[:6]}
    w = [1e6 * d[e] ** -1.5 for e in pairs[:6]] + [2.0, 6.0]
    A = Architecture.from_edges(cre_loci(), [e[0] for e in pairs], [e[1] for e in pairs], w=w)
    assert A.normalize(verbose=False) is A
    assert set(A.fit) == {"alpha", "C"}
    assert A.fit["alpha"] == pytest.approx(1.5, rel=1e-3) and A.fit["C"] == pytest.approx(1e6, rel=1e-2)
    n = edge_map(A, "n")
    for e in pairs[:6]:
        assert n[e] == pytest.approx(1.0, rel=1e-3)
    assert n[(3, 6)] == pytest.approx(0.5) and n[(4, 7)] == pytest.approx(1.5)
    assert "d" not in A.ep                                               # the distance is not stored
    assert edge_map(A)[(0, 1)] == w[0]                                   # source untouched


def test_normalize_reads_ep_d():
    A = Architecture.make(cre_loci(), loops_pairs(), r=500, verbose=False)
    cis = A.is_cis
    d = np.where(cis, np.cumsum(cis) * 1000.0, np.inf)                   # not the CRE distances
    A.ep["d"] = d
    A.ep["w"] = np.where(cis, 500.0 / np.where(cis, d, 1.0), [0, 0, 0, 0, 0, 0, 0, 0, 0, 1.0, 3.0])
    A.normalize(verbose=False)
    assert A.fit["alpha"] == pytest.approx(1.0, rel=1e-3)
    np.testing.assert_allclose(A.ep["n"], np.r_[np.ones(9), 0.5, 1.5], rtol=1e-3)
    assert A.ep["d"].tolist() == d.tolist()


def test_normalize_source_and_name():
    A = g1(c=lambda e: G1[e])
    A.normalize(source="c", name="oe", verbose=False)
    assert "oe" in A.ep and "n" not in A.ep
    with pytest.raises(ValueError):
        A.normalize(source="missing", verbose=False)


def test_normalize_with_one_cis_edge_warns_and_zeroes_cis():
    L = Loci.from_records([("chr1", 0, 100), ("chr1", 1000, 1100), ("chr2", 0, 100), ("chr2", 1000, 1100)])
    A = Architecture.from_edges(L, [0, 0, 1], [1, 2, 3], w=[5.0, 2.0, 6.0])
    with pytest.warns(UserWarning):
        A.normalize(verbose=False)
    assert np.isnan(A.fit["alpha"]) and np.isnan(A.fit["C"])
    assert A.ep["n"].tolist() == [0.0, 0.5, 1.5]                          # cis 0; trans w / mean(2, 6)


@pytest.mark.parametrize("w", [[1.0, 2.0, 3.0], [0.0, 5.0, 2.0]])
def test_normalize_needs_two_distances_and_three_usable_edges(w):
    L = Loci.from_records([("chr1", 0, 100), ("chr1", 1000, 1100), ("chr1", 2000, 2100), ("chr1", 3000, 3100)])
    pairs = [(0, 1), (1, 2), (2, 3)] if w[0] == 1.0 else [(0, 1), (0, 2), (0, 3)]   # one distance / a w of 0
    A = Architecture.from_edges(L, [e[0] for e in pairs], [e[1] for e in pairs], w=w)
    with pytest.warns(UserWarning):
        A.normalize(verbose=False)
    assert np.isnan(A.fit["alpha"]) and A.ep["n"].tolist() == [0.0, 0.0, 0.0]


def test_normalize_zero_distance_nan_and_trans_rules():
    L = Loci.from_records([("chr1", 1000, 1200), ("chr1", 1050, 1150), ("chr1", 5000, 5200),
                           ("chr1", 9000, 9200), ("chr1", 20000, 20200), ("chr2", 0, 100)])
    c = np.array([1100, 1100, 5100, 9100, 20100])
    pairs = [(0, 1), (0, 2), (0, 3), (2, 4), (1, 4), (2, 3), (0, 5)]
    w = [7.0] + [1e4 / abs(c[s] - c[t]) for s, t in pairs[1:5]] + [np.nan, 0.0]
    A = Architecture.from_edges(L, [e[0] for e in pairs], [e[1] for e in pairs], w=w)
    A.normalize(verbose=False)
    n = edge_map(A, "n")
    assert n[(0, 1)] == 0.0                                              # same centre
    assert n[(2, 3)] == 0.0                                              # non-finite -> 0
    assert n[(0, 5)] == 0.0                                              # trans mean <= 0
    for e in pairs[1:5]:
        assert n[e] == pytest.approx(1.0, rel=1e-3)
    assert np.isfinite(A.ep["n"]).all()


def test_normalize_is_explicit_and_drops_the_graph():
    A = Architecture.make(cre_loci(), loops_pairs(), r=500, verbose=False)
    assert "n" not in A.ep and not hasattr(A, "fit")
    pytest.importorskip("graph_tool")
    A.ep["w"] = np.arange(1.0, 12.0)
    g = A.graph()
    A.normalize(verbose=False)
    assert A.graph() is not g and "n" in A.graph().ep


def test_normalize_prints_one_line(capsys):
    A = g1()
    A.normalize(verbose=True)
    assert len(capsys.readouterr().out.strip().splitlines()) == 1


def _prune_graph():
    L = Loci.from_records([("chr1", 1000, 1200), ("chr1", 1050, 1150), ("chr1", 5000, 5200), ("chr2", 1000, 1200)])
    loops = [("chr1", 1000, 1100, "chr1", 1150, 1250),                   # both windows catch CREs 0, 1
             ("chr1", 1050, 1150, "chr1", 5050, 5150),
             ("chr1", 5050, 5150, "chr2", 1050, 1150)]
    return Architecture.make(L, loops_pairs(loops), r=500, verbose=False)


def test_prune_drops_cis_edges_between_cres_sharing_a_centre():
    A = _prune_graph()
    assert edges(A) == [(0, 1), (0, 2), (1, 2), (2, 3)] and A.ep["d"].tolist() == [0, 4000, 4000, np.inf]
    A.vp["x"] = np.arange(4)
    vp, view = A.vp, A.cis
    assert A.neighbors(0)["row"].tolist() == [1, 2] and A[0, 1] is not None
    assert A.prune(verbose=False) is A
    assert edges(A) == [(0, 2), (1, 2), (2, 3)] and A.ep["d"].tolist() == [4000, 4000, np.inf]
    assert A.ep["w"].tolist() == [0.0, 0.0, 0.0]
    assert not A.src.flags.writeable and not A.ep["d"].flags.writeable
    assert A.neighbors(0)["row"].tolist() == [2] and A[0, 1] is None     # caches reset
    assert A.n_trans == 1 and edges(A.chrom("chr1")) == [(0, 2), (1, 2)]
    assert edges(view) == [(0, 1), (0, 2), (1, 2)]                       # views keep the old edges
    assert A.vp is vp and A.vp["x"].tolist() == [0, 1, 2, 3]


def test_prune_rules_and_errors():
    L = cre_loci()
    A = Architecture.from_edges(L, [0, 0, 1, 2, 3], [1, 2, 3, 4, 6], w=[1, 2, 3, 4, 5],
                                dd=[1.0, np.nan, 0.0, -1.0, np.inf])
    with pytest.raises(ValueError):
        A.prune(verbose=False)                                           # no ep.d on a from_edges graph
    A.prune(dist_prop="dd", verbose=False)
    assert edges(A) == [(0, 1), (3, 6)] and A.ep["w"].tolist() == [1.0, 5.0]
    B = g1()
    B.ep["d"] = np.ones(9)
    B.prune(verbose=False)
    assert edges(B) == G1_ORDER                                          # nothing to drop


def test_prune_resets_the_graph():
    pytest.importorskip("graph_tool")
    A = _prune_graph()
    A.graph()
    A.prune(verbose=False)
    assert A.graph().num_edges() == 3


def test_prune_prints_one_line(capsys):
    _prune_graph().prune(verbose=True)
    assert len(capsys.readouterr().out.strip().splitlines()) == 1


def test_mutating_methods_on_a_view_keep_edges_in_the_view_and_write_vp_to_the_parent():
    A = _prune_graph()
    A.ep["w"] = np.array([1.0, 2.0, 3.0, 4.0])
    src0 = A.src
    v = A.cis
    v.prune(verbose=False)                                               # drops (0, 1) from the view only
    assert edges(v) == [(0, 2), (1, 2)] and edges(A) == [(0, 1), (0, 2), (1, 2), (2, 3)]
    assert src0.tolist() == A.src.tolist() == [0, 0, 1, 2]
    v.strength(verbose=False)                                            # vp is shared: lands in the parent
    assert A.vp["strength"].tolist() == [2.0, 3.0, 5.0, 0.0]
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        v.normalize(verbose=False)
    assert "n" in v.ep and "n" not in A.ep and hasattr(v, "fit") and not hasattr(A, "fit")


# ── annotate / strength / elbow / prime_hubs ─────────────────────────────────
# On the conftest `cre` rows with the fixture genes: labels (r=1000) Promoter-TSS for rows 0, 1 (GENE_A) and 3, 4
# (GENE_B), 3UTR for row 2, Intergenic for rows 5, 6.
ANNOT = ["Promoter-TSS", "Promoter-TSS", "3UTR", "Promoter-TSS", "Promoter-TSS", "Intergenic", "Intergenic"]


def annot_graph(cre):
    #            (0,2) (2,3) (0,5) (4,5) (5,6)
    return Architecture.from_edges(cre, [0, 2, 0, 4, 5], [2, 3, 5, 5, 6], w=[5.0, 5.0, 1.0, 3.0, 9.0],
                                   n=[9.0, 1.0, 5.0, 1.0, 1.0])


def test_annotate_by_hand(cre, gtf_path):
    G = gb.Genes.make(gtf_path)
    A = annot_graph(cre)
    assert A.annotate(G, verbose=False) is A
    assert A.vp["annot"].tolist() == ANNOT
    assert A.vp["annot"].tolist() == gb.genes.LABELS[G.labels(cre)].tolist()
    assert A.vp["annot"].dtype == object and A.vp["gene"].dtype == object
    # promoters: their nearest gene (row 1 has no edge); row 2: tie of w 5 between (0, 2) and (2, 3), the edge
    # where row 2 is src wins -> GENE_B; row 5: (4, 5) w 3 beats (0, 5) w 1; row 6: no promoter neighbour
    assert A.vp["gene"].tolist() == ["GENE_A", "GENE_A", "GENE_B", "GENE_B", "GENE_B", "GENE_B", ""]
    A.annotate(G, key="n", name="gene_n", verbose=False)
    assert A.vp["gene_n"].tolist() == ["GENE_A", "GENE_A", "GENE_A", "GENE_B", "GENE_B", "GENE_A", ""]
    assert A.vp["gene"].tolist()[2] == "GENE_B"


def test_annotate_errors_and_views(cre, gtf_path):
    G = gb.Genes.make(gtf_path)
    A = Architecture.from_edges(cre, [0], [2], n=[1.0])
    with pytest.raises(ValueError):
        A.annotate(G, verbose=False)                                     # default key w is missing
    B = annot_graph(cre)
    B.chrom("chr1").annotate(G, verbose=False)
    assert B.vp["annot"].tolist() == ANNOT                               # written on a view, lands in the parent


def test_annotate_prints_one_line(cre, gtf_path, capsys):
    annot_graph(cre).annotate(gb.Genes.make(gtf_path), verbose=True)
    assert len(capsys.readouterr().out.strip().splitlines()) == 1


def _strength_brute(A, key="w"):
    s = np.zeros(len(A.loci))
    for (a, b), x in zip(A, A.ep[key]):
        s[a] += x
        s[b] += x
    return s


def test_strength():
    L = cre_loci()
    keys = list(G1) + [(2, 2)]
    A = Architecture.from_edges(L, [k[0] for k in keys], [k[1] for k in keys], w=list(G1.values()) + [10.0],
                                n=[1.0] * 10)
    assert A.strength(verbose=False) is A
    s = A.vp["strength"]
    assert s.dtype == np.float64 and s.tolist() == _strength_brute(A).tolist()
    assert s[2] == 2 + 5 + 2 * 10                                        # the self-loop counts twice
    assert s.tolist() == [6.0, 14.0, 27.0, 13.0, 13.0, 9.0, 13.0, 15.0]
    A.strength("n", "deg", verbose=False)
    assert A.vp["deg"].tolist() == A.degree.astype(float).tolist()
    with pytest.raises(ValueError):
        A.strength("missing", verbose=False)
    A.chrom("chr2").strength(name="s2", verbose=False)
    assert A.vp["s2"].tolist() == [0, 0, 0, 0, 0, 0, 7.0, 7.0]


def _knee(values):
    from genomeblocks.se import knee
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return knee(values)


def test_elbow():
    A = g1()
    L = A.loci
    v = np.array([0, 50, 3, 3, 40, 1, 0, 2.0])
    A.vp["s"] = v
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        cutoff, uids = A.elbow("s", verbose=False)
    assert uids == [L.uid[i] for i in (1, 4, 2, 3, 7, 5)]                 # descending, stable on ties
    assert cutoff == _knee(v)[0]
    assert list(A.vp) == ["s"]                                           # pure
    with pytest.raises(KeyError):
        A.elbow("missing", verbose=False)


def test_elbow_without_a_knee_warns():
    A = g1()
    A.vp["two"] = np.array([0, 5, 0, 0, 0, 1, 0, 0.0])
    with pytest.warns(UserWarning):
        cutoff, uids = A.elbow("two", verbose=False)
    assert (cutoff, uids) == (2, [A.loci.uid[1], A.loci.uid[5]])
    A.vp["flat"] = np.full(8, 4.0)
    with pytest.warns(UserWarning):
        cutoff, uids = A.elbow("flat", verbose=False)
    assert cutoff == 0 and uids == list(A.loci.uid)


def test_elbow_prints_one_line(capsys):
    A = g1()
    A.vp["s"] = np.arange(8.0)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        A.elbow("s", verbose=True)
    assert len(capsys.readouterr().out.strip().splitlines()) == 1


def _hubs_expected(s):
    cutoff, order = _knee(s)
    rank = np.full(len(s), -1, np.int64)
    rank[order] = np.arange(1, len(order) + 1)
    hub = np.zeros(len(s), bool)
    hub[order[:cutoff]] = True
    return hub, rank


def test_prime_hubs(cre, gtf_path):
    G = gb.Genes.make(gtf_path)
    A = annot_graph(cre).annotate(G, verbose=False)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        assert A.prime_hubs(verbose=False) is A
    s = _strength_brute(A)
    assert A.vp["strength"].tolist() == s.tolist() == [6.0, 0.0, 10.0, 5.0, 3.0, 13.0, 9.0]   # computed, stored
    hub, rank = _hubs_expected(s)
    assert A.vp["primehub"].dtype == bool and A.vp["primehub"].tolist() == hub.tolist()
    assert A.vp["primehub_rank"].dtype == np.int64 and A.vp["primehub_rank"].tolist() == rank.tolist()
    assert A.vp["primehub_rank"].tolist()[5] == 1 and A.vp["primehub_rank"].tolist()[1] == -1


def test_prime_hubs_reuses_a_stored_strength_column(cre, gtf_path):
    A = annot_graph(cre).annotate(gb.Genes.make(gtf_path), verbose=False)
    stale = np.array([1.0, 7.0, 0.0, 2.0, 30.0, 4.0, 5.0])
    A.vp["strength"] = stale
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        A.prime_hubs(verbose=False)
    hub, rank = _hubs_expected(stale)
    assert A.vp["primehub_rank"].tolist() == rank.tolist() and A.vp["primehub"].tolist() == hub.tolist()
    assert A.vp["strength"].tolist() == stale.tolist()


def test_prime_hubs_strength_column_names(cre, gtf_path):
    G = gb.Genes.make(gtf_path)
    A = annot_graph(cre).annotate(G, verbose=False)
    A.ep["n_x"] = np.array([1.0, 2.0, 3.0, 4.0, 5.0])
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        A.prime_hubs(key="n", verbose=False)
        A.prime_hubs(key="n_x", verbose=False)
    assert A.vp["strength_n"].tolist() == _strength_brute(A, "n").tolist()
    assert A.vp["strength_x"].tolist() == _strength_brute(A, "n_x").tolist()
    assert "strength" not in A.vp
    A.vp["strength_q"] = np.arange(7.0)                                  # present: no ep column needed
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        A.prime_hubs(key="q", verbose=False)
    assert A.vp["primehub_rank"].tolist() == _hubs_expected(np.arange(7.0))[1].tolist()


def test_prime_hubs_errors(cre, gtf_path):
    G = gb.Genes.make(gtf_path)
    A = annot_graph(cre)
    with pytest.raises(ValueError):
        A.prime_hubs(verbose=False)                                      # no vp.annot
    A.annotate(G, verbose=False)
    with pytest.raises(ValueError):
        A.prime_hubs(gene="nope", verbose=False)
    with pytest.raises(ValueError):
        A.prime_hubs(key="missing", verbose=False)


def test_prime_hubs_passes_on_the_no_knee_warning(cre, gtf_path):
    A = Architecture.from_edges(cre, [0], [2], w=[4.0]).annotate(gb.Genes.make(gtf_path), verbose=False)
    with pytest.warns(UserWarning):
        A.prime_hubs(verbose=False)                                      # two positive strengths
    assert A.vp["primehub"].tolist() == [True, False, True, False, False, False, False]
    assert A.vp["primehub_rank"].tolist() == [1, -1, 2, -1, -1, -1, -1]


def test_prime_hubs_prints_one_line(cre, gtf_path, capsys):
    A = annot_graph(cre).annotate(gb.Genes.make(gtf_path), verbose=False)
    capsys.readouterr()
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        A.prime_hubs(verbose=True)
    assert len(capsys.readouterr().out.strip().splitlines()) == 1


# ── graph / components / pagerank / to_scipy ─────────────────────────────────

def _brute_components(A):
    """Connected components by depth-first search over the edge list; -1 for rows without links, numbered by
    each component's first row."""
    n = len(A.loci)
    adj = {i: set() for i in range(n)}
    for s, t in zip(A.src.tolist(), A.tgt.tolist()):
        adj[s].add(t)
        adj[t].add(s)
    lab = np.full(n, -1)
    k = 0
    for i in range(n):
        if A.degree[i] == 0 or lab[i] >= 0:
            continue
        stack = [i]
        while stack:
            v = stack.pop()
            if lab[v] >= 0:
                continue
            lab[v] = k
            stack.extend(adj[v])
        k += 1
    return lab


def _brute_pagerank(n, pairs, w, damping=0.85, tol=1e-15):
    """Power iteration on the undirected weighted graph; a vertex without edges spreads its rank uniformly."""
    M = np.zeros((n, n))
    for (s, t), x in zip(pairs, w):
        M[s, t] += x
        if s != t:
            M[t, s] += x
    out = M.sum(1)
    x = np.full(n, 1 / n)
    for _ in range(100_000):
        contrib = np.where(out > 0, x / np.where(out > 0, out, 1), 0)
        new = damping * (M.T @ contrib + x[out == 0].sum() / n) + (1 - damping) / n
        if np.abs(new - x).sum() < tol:
            x = new
            break
        x = new
    return x / x.sum()


def test_graph_is_cached_and_carries_every_edge():
    gt = pytest.importorskip("graph_tool")
    A = g1(x=lambda e: 10 * G1[e])
    g = A.graph()
    assert isinstance(g, gt.Graph) and A.graph() is g and not g.is_directed()
    assert g.num_vertices() == 8 and g.num_edges() == 9
    got = {(min(int(e.source()), int(e.target())), max(int(e.source()), int(e.target()))): (g.ep["w"][e], g.ep["x"][e])
           for e in g.edges()}
    assert got == {k: (v, 10 * v) for k, v in G1.items()}


def test_graph_resyncs_ep_and_adds_vprops():
    pytest.importorskip("graph_tool")
    A = g1()
    g = A.graph()
    A.ep["w"] = np.arange(9.0)
    A.ep["y"] = np.ones(9)
    A.vp["s"] = np.arange(8.0)
    assert A.graph(vprops=["s"]) is g
    w = {(min(int(e.source()), int(e.target())), max(int(e.source()), int(e.target()))): g.ep["w"][e]
         for e in g.edges()}
    assert w == {k: float(i) for i, k in enumerate(G1_ORDER)}
    assert "y" in g.ep and list(g.vp["s"].a) == list(range(8))
    A.vp["lab"] = np.array(list("abcdefgh"), dtype=object)
    with pytest.raises(ValueError):
        A.graph(vprops=["lab"])


def test_graph_keeps_self_loops_and_unlinked_rows():
    pytest.importorskip("graph_tool")
    A = Architecture.from_edges(cre_loci(), [2, 0], [2, 1], w=[3.0, 1.0])
    g = A.graph()
    assert g.num_vertices() == 8 and g.num_edges() == 2
    assert sorted((int(e.source()), int(e.target())) for e in g.edges()) == [(0, 1), (2, 2)]


def test_graph_keeps_removed_columns_vprops_and_user_edits():
    pytest.importorskip("graph_tool")
    A = g1(x=lambda e: 10 * G1[e])
    A.vp["s"] = np.arange(8.0)
    g = A.graph(vprops=["s"])
    g.vp["mine"] = g.new_vertex_property("int")
    del A.ep["x"]
    assert A.graph() is g
    assert "x" in g.ep and "s" in g.vp and "mine" in g.vp                # removed column, vprops, user edit stay
    assert list(g.vp["s"].a) == list(range(8))


def test_components():
    pytest.importorskip("graph_tool")
    A = Architecture.from_edges(cre_loci(), [1, 2, 4], [3, 6, 5])
    lab = A.components()
    assert lab.dtype == np.int64 and lab.tolist() == [-1, 0, 1, 0, 2, 2, 1, -1]   # by hand
    assert lab.tolist() == _brute_components(A).tolist()
    assert A.vp["component"] is lab
    B = g1()
    assert B.components(name="cc").tolist() == [0] * 8 and "cc" in B.vp


@pytest.mark.parametrize("seed", range(4))
def test_components_match_brute_force(seed):
    pytest.importorskip("graph_tool")
    rng = np.random.default_rng(seed)
    allp = [(i, j) for i in range(8) for j in range(i + 1, 8)]
    pick = rng.choice(len(allp), size=5, replace=False)
    A = Architecture.from_edges(cre_loci(), [allp[k][0] for k in pick], [allp[k][1] for k in pick])
    assert A.components().tolist() == _brute_components(A).tolist()


def test_components_on_a_view_write_the_parent():
    pytest.importorskip("graph_tool")
    A = g1()
    A.chrom("chr2").components()
    assert A.vp["component"].tolist() == [-1] * 6 + [0, 0]


def test_pagerank_by_power_iteration():
    pytest.importorskip("graph_tool")
    A = Architecture.make(cre_loci(), loops_pairs(), r=500, dmax=20_000, verbose=False)   # row 5 unlinked
    A.ep["w"] = np.arange(1.0, 10.0)
    pairs = edges(A)
    pr = A.pagerank()
    assert pr.dtype == np.float64 and len(pr) == 8 and A.vp["pagerank"] is pr
    np.testing.assert_allclose(pr, _brute_pagerank(8, pairs, np.ones(9)), atol=1e-8)
    np.testing.assert_allclose(A.pagerank("w", name="prw"), _brute_pagerank(8, pairs, A.ep["w"]), atol=1e-8)
    per_edge = np.array([9, 1, 1, 1, 1, 1, 1, 1, 1.0])
    np.testing.assert_allclose(A.pagerank(per_edge), _brute_pagerank(8, pairs, per_edge), atol=1e-8)
    np.testing.assert_allclose(A.pagerank("w", damping=0.5), _brute_pagerank(8, pairs, A.ep["w"], 0.5), atol=1e-8)
    assert "prw" in A.vp
    with pytest.raises(KeyError):
        A.pagerank("missing")


def test_pagerank_on_a_triangle_by_hand():
    """Unweighted triangle 0-1-2 plus five isolated rows: by symmetry each triangle vertex gets x and each
    isolated row y, with x = 0.15/8 + 0.85 (x + 5y/8) and y = 0.15/8 + 0.85 * 5y/8, 3x + 5y = 1."""
    pytest.importorskip("graph_tool")
    A = Architecture.from_edges(cre_loci(), [0, 0, 1], [1, 2, 2])
    y = (0.15 / 8) / (1 - 0.85 * 5 / 8)
    x = (1 - 5 * y) / 3
    np.testing.assert_allclose(A.pagerank(), [x, x, x, y, y, y, y, y], atol=1e-8)


def test_to_scipy():
    import scipy.sparse as sp
    A = Architecture.from_edges(cre_loci(), [0, 3, 2], [1, 6, 2], w=[2.0, 5.0, 4.0], n=[1.0, 1.0, 1.0])
    M = A.to_scipy()
    assert sp.issparse(M) and M.format == "csr" and M.dtype == np.float64 and M.shape == (8, 8)
    D = np.zeros((8, 8))
    D[0, 1] = D[1, 0] = 2.0
    D[3, 6] = D[6, 3] = 5.0
    D[2, 2] = 8.0                                                        # a self-loop puts 2w on the diagonal
    np.testing.assert_array_equal(M.toarray(), D)
    np.testing.assert_array_equal(A.to_scipy("n").toarray(), (D > 0) * np.where(np.eye(8) > 0, 2.0, 1.0))
    np.testing.assert_array_equal(A.to_scipy(None).toarray(), (D > 0) * np.where(np.eye(8) > 0, 2.0, 1.0))
    with pytest.raises(ValueError, match="w"):
        A.to_scipy("missing")


# ── frames and conversions ───────────────────────────────────────────────────

def test_edges_frame():
    A = g1(x=lambda e: 10 * G1[e])
    L = A.loci
    df = A.edges_frame()
    assert list(df.columns) == ["src", "tgt", "uid1", "uid2", "chrom1", "chrom2", "cis", "w", "x"]
    assert df["src"].dtype == np.int32 and df["tgt"].dtype == np.int32 and df["cis"].dtype == bool
    assert pd.api.types.is_string_dtype(df["uid1"]) and pd.api.types.is_string_dtype(df["chrom2"])   # object or str
    assert list(zip(df["src"], df["tgt"])) == G1_ORDER
    assert df["uid1"].tolist() == [L.uid[s] for s, _ in G1_ORDER] and df["uid2"].tolist() == [L.uid[t] for _, t in G1_ORDER]
    assert df["chrom2"].tolist() == [CRE[t][0] for _, t in G1_ORDER]
    assert df["cis"].tolist() == [True] * 7 + [False] * 2
    assert df["w"].tolist() == [G1[e] for e in G1_ORDER] and df["x"].tolist() == [10 * G1[e] for e in G1_ORDER]
    df.loc[0, "w"] = 99.0
    df["src"] = 0
    assert A.ep["w"][0] == 1.0 and A.src[1] == 0 and A.src[-1] == 4      # a new frame
    pd.testing.assert_frame_equal(A.to_pandas(), A.edges_frame())


def test_to_arrow_and_to_polars():
    import polars as pl
    import pyarrow as pa
    A = g1()
    t = A.to_arrow()
    assert isinstance(t, pa.Table) and t.column_names == A.columns and t.num_rows == 9
    assert t.column("w").to_pylist() == [G1[e] for e in G1_ORDER]
    p = A.to_polars()
    assert isinstance(p, pl.DataFrame) and p.columns == A.columns and p.shape == A.shape
    assert p["uid2"].to_list() == A.edges_frame()["uid2"].tolist()


def test_interchange_protocols_read_the_edge_table():
    import pyarrow as pa
    A = g1()
    t = pa.table(A)                                                      # __arrow_c_stream__
    assert t.column_names == A.columns and t.column("w").to_pylist() == [G1[e] for e in G1_ORDER]
    df = pd.api.interchange.from_dataframe(A)                            # __dataframe__
    assert list(df.columns) == A.columns and df["src"].tolist() == [s for s, _ in G1_ORDER]
    assert edges(A) == G1_ORDER and list(A.ep) == ["w"]


def test_head_and_tail():
    A = g1()
    full = A.edges_frame()
    h, t = A.head(2), A.tail(3)
    assert isinstance(h, pd.DataFrame) and isinstance(t, pd.DataFrame)
    pd.testing.assert_frame_equal(h.reset_index(drop=True), full.head(2).reset_index(drop=True))
    pd.testing.assert_frame_equal(t.reset_index(drop=True), full.tail(3).reset_index(drop=True))
    assert len(A.head()) == 5 and len(A.tail()) == 5


DESCRIBE_ROWS = ["name", "loci (vertices)", "loci with links", "edges", "cis edges", "trans edges",
                 "cis blocks (chromosomes)", "edge columns", "vertex columns"]


def test_describe():
    A = Architecture.make(cre_loci(), loops_pairs(), r=500, dmax=20_000, verbose=False)   # row 5 unlinked
    d = A.describe()
    assert isinstance(d, pd.DataFrame) and list(d.columns) == ["value"] and list(d.index) == DESCRIBE_ROWS
    v = d["value"]
    assert v["name"] == "Skeleton"
    assert (v["loci (vertices)"], v["loci with links"], v["edges"], v["cis edges"], v["trans edges"],
            v["cis blocks (chromosomes)"]) == (8, 7, 9, 7, 2, 2)
    pd.testing.assert_frame_equal(A.summary(), d)


def test_describe_key():
    A = g1()
    d = A.describe(key="w")
    v = d["value"]
    assert list(d.index)[:len(DESCRIBE_ROWS)] == DESCRIBE_ROWS
    extra = list(d.index)[len(DESCRIBE_ROWS):]
    assert len(extra) == 5 and extra[0] == "w min" and extra[2] == "w median" and extra[4] == "w max"
    assert extra[1].replace(" ", "") == "w25%" and extra[3].replace(" ", "") == "w75%"
    assert [float(v[k]) for k in extra] == [1.0, 3.0, 5.0, 7.0, 9.0]    # w = 1 ... 9, linear quartiles
    with pytest.raises(ValueError):
        A.describe(key="missing")


def test_describe_by():
    A = g1()
    A.vp["grp"] = np.array([3, 3, 2, 3, 2, 1, 1, 1])
    d = A.describe(by="grp", key="w")
    assert list(d.columns) == [1, 2, 3]                                  # ascending values
    numeric = ["loci (vertices)", "loci with links", "edges", "cis edges", "trans edges"]
    assert [int(d.loc[k, 3]) for k in numeric] == [8, 3, 3, 3, 0]        # rows 0, 1, 3: (0,1) (0,3) (1,3)
    assert [int(d.loc[k, 2]) for k in numeric] == [8, 2, 1, 1, 0]        # (2, 4)
    assert [int(d.loc[k, 1]) for k in numeric] == [8, 2, 1, 1, 0]        # (6, 7); (1, 5) crosses groups
    for val in (1, 2, 3):
        sub = A.subgraph(vp="grp", values=val).describe(key="w")["value"]
        for k in d.index:
            if k != "name":
                assert d.loc[k, val] == sub[k] or (pd.isna(d.loc[k, val]) and pd.isna(sub[k])), (val, k)
    with pytest.raises(ValueError):
        A.describe(by="missing")


def test_vertices_frame():
    L = Loci.from_records(CRE)
    L["score"] = np.arange(8.0)
    A = Architecture.make(L, loops_pairs(), r=500, dmax=20_000, verbose=False)
    A.vp["s"] = np.arange(8) * 10
    v = A.vertices_frame()
    assert v.index.tolist() == [0, 1, 2, 3, 4, 6, 7]
    assert list(v.columns) == list(L.to_pandas(uid=True).columns) + ["s"]
    assert v["uid"].tolist() == [L.uid[i] for i in v.index] and v["s"].tolist() == [10 * i for i in v.index]
    assert v["score"].tolist() == [float(i) for i in v.index] and v["start"].tolist() == [CRE[i][1] for i in v.index]
    allv = A.vertices_frame(linked=False)
    assert allv.index.tolist() == list(range(8)) and allv["s"].tolist() == list(range(0, 80, 10))


def test_to_frame():
    A = Architecture.make(cre_loci(), loops_pairs(), r=500, dmax=20_000, verbose=False)
    A.vp["s"] = np.arange(8.0)
    A.vp["t"] = np.arange(8) + 100
    f = A.to_frame()
    assert isinstance(f.index, pd.RangeIndex) and list(f.columns) == ["uid", "s", "t"]
    assert f["uid"].tolist() == [A.loci.uid[i] for i in (0, 1, 2, 3, 4, 6, 7)]
    assert f["s"].tolist() == [0.0, 1.0, 2.0, 3.0, 4.0, 6.0, 7.0]


# ── | / & / copy ──────────────────────────────────────────────────────────────

def _two(L=None):
    L = cre_loci() if L is None else L
    A = Architecture.from_edges(L, [0, 3, 1, 6], [2, 6, 3, 7], name="A", w=[1.0, 2.0, 3.0, 4.0], x=[5.0, 6, 7, 8])
    B = Architecture.from_edges(L, [7, 1, 0], [4, 3, 1], name="B", w=[10.0, 30.0, 40.0], y=[1.0, 2.0, 3.0])
    return A, B


def test_union_by_hand():
    A, B = _two()
    A.vp["v"] = np.ones(8)
    U = A | B
    assert U.name == "A|B" and U.loci is A.loci and len(U.vp) == 0
    assert edges(U) == [(0, 1), (0, 2), (1, 3), (6, 7), (3, 6), (4, 7)]
    assert list(U.ep) == ["w", "x", "y"]
    want = {(0, 1): (40.0, 0.0, 3.0), (0, 2): (1.0, 5.0, 0.0), (1, 3): (3.0, 7.0, 0.0), (6, 7): (4.0, 8.0, 0.0),
            (3, 6): (2.0, 6.0, 0.0), (4, 7): (10.0, 0.0, 1.0)}                # A's values on common edges
    assert {e: tuple(float(U.ep[k][i]) for k in ("w", "x", "y")) for i, e in enumerate(edges(U))} == want
    assert edges(A) == [(0, 2), (1, 3), (6, 7), (3, 6)] and list(A.ep) == ["w", "x"]   # unchanged
    V = B | A
    assert list(V.ep) == ["w", "y", "x"] and V.name == "B|A" and edges(V) == edges(U)
    assert V.ep["w"][edges(V).index((1, 3))] == 30.0


@pytest.mark.parametrize("seed", range(4))
def test_union_and_intersection_match_set_operations(seed):
    rng = np.random.default_rng(seed)
    L = cre_loci()
    allp = [(i, j) for i in range(8) for j in range(i + 1, 8)]
    ka = sorted(rng.choice(len(allp), size=8, replace=False).tolist())
    kb = sorted(rng.choice(len(allp), size=8, replace=False).tolist())
    A = Architecture.from_edges(L, [allp[k][0] for k in ka], [allp[k][1] for k in ka], w=[float(k) for k in ka])
    B = Architecture.from_edges(L, [allp[k][1] for k in kb], [allp[k][0] for k in kb], w=[-float(k) for k in kb])
    sa, sb = {allp[k] for k in ka}, {allp[k] for k in kb}
    U, I = A | B, A & B
    assert edges(U) == canonical(L, sa | sb)
    assert edges(I) == canonical(L, sa & sb)
    assert edge_map(U) == {e: (float(allp.index(e)) if e in sa else -float(allp.index(e))) for e in sa | sb}
    assert edge_map(I) == {e: float(allp.index(e)) for e in sa & sb}


def test_union_bin_size_and_fit():
    L = cre_loci()
    P = loops_pairs()
    A = Architecture.make(L, P, r=500, verbose=False)
    B = Architecture.make(L, loops_pairs(LOOPS[:3]), r=500, verbose=False)
    A.ep["w"] = np.arange(1.0, 12.0)
    A.normalize(verbose=False)
    U = A | B
    assert U.bin_size == 100 and not hasattr(U, "fit")
    C = Architecture.from_edges(L, [0], [7])
    assert (A | C).bin_size is None and (C | A).bin_size is None


def test_union_and_intersection_need_the_same_loci_object():
    A, _ = _two()
    _, B = _two(cre_loci())                                              # equal coordinates, another object
    with pytest.raises(ValueError):
        A | B
    with pytest.raises(ValueError):
        A & B


def test_intersection_by_hand():
    A, B = _two()
    A.vp["v"] = np.ones(8)
    I = A & B
    assert edges(I) == [(1, 3)] and I.name == "A&B"
    assert list(I.ep) == ["w", "x"] and I.ep["w"].tolist() == [3.0] and I.ep["x"].tolist() == [7.0]
    assert len(I.vp) == 0 and I.vp is not A.vp and I.loci is A.loci
    I.vp["z"] = np.zeros(8)
    assert "z" not in A.vp
    assert edges(B & A) == [(1, 3)] and (B & A).ep["w"].tolist() == [30.0]


def test_copy():
    A = Architecture.make(cre_loci(), loops_pairs(), r=500, verbose=False)
    A.ep["w"] = np.arange(1.0, 12.0)
    A.normalize(verbose=False)
    A.vp["s"] = np.arange(8.0)
    A.name = "mine"
    C = A.copy()
    assert C.name == "mine" and C.loci is A.loci and C.loci.genome is A.loci.genome
    assert C.bin_size == 100 and not hasattr(C, "fit")
    assert C.ep is not A.ep and C.vp is not A.vp
    assert C.ep["w"] is A.ep["w"] or np.shares_memory(C.ep["w"], A.ep["w"])
    assert np.shares_memory(C.src, A.src) and np.shares_memory(C.tgt, A.tgt)
    C.ep["w"] = np.zeros(11)
    C.ep["new"] = np.ones(11)
    C.vp["s"] = np.ones(8)
    assert A.ep["w"].tolist() == list(np.arange(1.0, 12.0)) and "new" not in A.ep and A.vp["s"][1] == 1.0
    C.ep["d"] = np.r_[0.0, np.ones(10)]                                 # one edge for prune to drop
    C.prune(verbose=False)
    assert C.n_links == 10 and A.n_links == 11 and A.ep["d"][0] == 300.0


def test_copy_starts_with_empty_caches():
    pytest.importorskip("graph_tool")
    A = g1()
    g = A.graph()
    C = A.copy()
    assert C.graph() is not g and A.graph() is g
    C.ep["w"] = np.zeros(9)
    C.graph()
    assert sorted(g.ep["w"].a.tolist()) == sorted(G1.values())          # the copy's graph is its own


# ── save / load ───────────────────────────────────────────────────────────────

def _saved(tmp_path):
    L = Loci.from_records(CRE)
    L["score"] = np.arange(8.0)
    A = Architecture.make(L, loops_pairs(), r=500, verbose=False, name="sk")
    A.ep["w"] = np.arange(1.0, 12.0)
    A.normalize(verbose=False)
    A.vp["s"] = np.arange(8.0)
    A.vp["lab"] = np.array(list("abcdefgh"), dtype=object)
    path = tmp_path / "arch"
    assert A.save(str(path)) is None
    return A, path


def test_save_writes_three_files(tmp_path):
    import pyarrow.parquet as pq
    A, path = _saved(tmp_path)
    assert {p.name for p in path.iterdir()} == {"vertices.parquet", "edges.parquet", "meta.json"}
    meta = json.loads((path / "meta.json").read_text())
    assert meta["name"] == "sk" and meta["format"] == "genomeblocks.Architecture/2" and meta["bin_size"] == 100
    assert set(meta["fit"]) == {"alpha", "C"} and meta["fit"]["alpha"] == pytest.approx(A.fit["alpha"])
    e = pq.read_table(path / "edges.parquet")
    assert e.column_names == ["src", "tgt", "ep:w", "ep:d", "ep:n"]
    assert str(e.schema.field("src").type) == "int32"
    assert list(zip(e.column("src").to_pylist(), e.column("tgt").to_pylist())) == MAKE_EDGES
    v = pq.read_table(path / "vertices.parquet")
    assert "vp:s" in v.column_names and "vp:lab" in v.column_names and "score" in v.column_names
    assert v.num_rows == 8


def test_save_then_load_gives_an_equal_object(tmp_path):
    A, path = _saved(tmp_path)
    B = Architecture.load(str(path))
    assert B.name == "sk" and B.bin_size == 100
    assert edges(B) == edges(A) and list(B.ep) == list(A.ep)
    for k in A.ep:
        np.testing.assert_array_equal(B.ep[k], A.ep[k])
    assert list(B.vp) == ["s", "lab"] and B.vp["s"].tolist() == A.vp["s"].tolist()
    assert B.vp["lab"].tolist() == list("abcdefgh")
    assert B.fit["alpha"] == pytest.approx(A.fit["alpha"]) and B.fit["C"] == pytest.approx(A.fit["C"])
    assert B.loci.equals(A.loci) and list(B.loci.cols) == ["score"]      # vp: columns leave loci.cols
    assert B.loci.genome is not A.loci.genome                            # a fresh Genome
    assert B.loci.is_sorted and B.loci.filename == str(path / "vertices.parquet")
    for arr in (B.src, B.tgt, B.ep["w"], B.vp["s"]):
        with pytest.raises(ValueError, match="read-only"):
            arr[0] = 1
    B.ep["d"] = np.r_[0.0, B.ep["d"][1:]]                               # replacing still works
    B.prune(verbose=False)
    assert B.n_links == 10 and edges(B) == MAKE_EDGES[1:]
    pd.testing.assert_frame_equal(Architecture.load(str(path)).edges_frame(), A.edges_frame())


def test_load_into_a_given_genome(tmp_path):
    _, path = _saved(tmp_path)
    g = Genome()
    B = Architecture.load(str(path), genome=g)
    assert B.loci.genome is g and "chr1" in g.names


def test_save_without_fit_or_bin_size(tmp_path):
    A = g1()
    A.save(str(tmp_path / "g"))
    meta = json.loads((tmp_path / "g" / "meta.json").read_text())
    assert meta["bin_size"] is None and "fit" not in meta
    B = Architecture.load(str(tmp_path / "g"))
    assert B.bin_size is None and not hasattr(B, "fit") and edges(B) == G1_ORDER


def test_save_writes_a_failed_fit_as_null(tmp_path):
    L = Loci.from_records([("chr1", 0, 100), ("chr1", 1000, 1100), ("chr2", 0, 100)])
    A = Architecture.from_edges(L, [0, 0], [1, 2], w=[5.0, 2.0])
    with pytest.warns(UserWarning):
        A.normalize(verbose=False)
    A.save(str(tmp_path / "f"))
    text = (tmp_path / "f" / "meta.json").read_text()

    def no_constants(c):
        raise ValueError(f"not JSON: {c}")
    meta = json.loads(text, parse_constant=no_constants)                 # strict JSON: no NaN token
    assert meta["fit"] == {"alpha": None, "C": None}
    B = Architecture.load(str(tmp_path / "f"))
    assert np.isnan(B.fit["alpha"]) and np.isnan(B.fit["C"])


def test_save_overwrites_and_leaves_other_files(tmp_path):
    A = g1()
    path = tmp_path / "o"
    path.mkdir()
    (path / "notes.txt").write_text("keep")
    A.save(str(path))
    A.subgraph(rows=[0, 1, 3], name="small").save(str(path))
    assert (path / "notes.txt").read_text() == "keep"
    B = Architecture.load(str(path))
    assert B.name == "small" and edges(B) == [(0, 1), (0, 3), (1, 3)]


def test_load_a_directory_written_by_2_0_1(tmp_path):
    """2.0.1 wrote meta.json with name and format only: bin_size None and no fit."""
    A = g1()
    path = tmp_path / "v2"
    A.save(str(path))
    (path / "meta.json").write_text(json.dumps({"name": "old", "format": "genomeblocks.Architecture/2"}))
    B = Architecture.load(str(path))
    assert B.name == "old" and B.bin_size is None and not hasattr(B, "fit") and edges(B) == G1_ORDER


# ── draw / draw_tables ────────────────────────────────────────────────────────
NODE_COLS = ["node", "chrom", "start", "end", "n_cres", "x", "y", "size", "color_value", "label"]
EDGE_COLS = ["node1", "node2", "weight", "width"]


def _width(w, lo, hi):
    return 0.6 + (w - lo) / (hi - lo) * 3.4


def test_draw_tables_genomic_by_hand():
    import matplotlib.pyplot as plt
    A = g1()
    figs = plt.get_fignums()
    nodes, eds = A.draw_tables("chr1:0-60,000", layout="genomic")
    assert plt.get_fignums() == figs                                     # nothing drawn
    assert list(nodes.columns) == NODE_COLS and list(eds.columns) == EDGE_COLS
    assert nodes["node"].tolist() == list(range(6))
    assert nodes["chrom"].tolist() == ["chr1"] * 6
    assert nodes["start"].tolist() == [CRE[i][1] for i in range(6)] and nodes["end"].tolist() == [CRE[i][2] for i in range(6)]
    assert nodes["n_cres"].tolist() == [1] * 6
    assert nodes["x"].tolist() == [float(c) for c in CENTRE[:6]] and nodes["y"].tolist() == [0.0] * 6
    assert nodes["size"].tolist() == [220.0] * 6                         # all sizes equal: middle of (40, 400)
    assert nodes["color_value"].isna().all()
    assert nodes["label"].tolist() == ["chr1:1,000-1,200", "chr1:1,300-1,500", "chr1:5,000-5,200",
                                       "chr1:9,000-9,200", "chr1:20,000-20,200", "chr1:50,000-50,200"]
    want = [(0, 1, 1.0), (0, 2, 2.0), (0, 3, 3.0), (1, 3, 4.0), (1, 5, 9.0), (2, 4, 5.0)]
    assert list(zip(eds["node1"], eds["node2"], eds["weight"])) == want
    np.testing.assert_allclose(eds["width"], [_width(w, 1, 9) for *_, w in want])
    assert list(A.vp) == [] and edges(A) == G1_ORDER                     # A not mutated


def test_draw_tables_merge_distance():
    A = g1()
    nodes, eds = A.draw_tables("chr1:0-60,000", layout="genomic", merge_distance=500)   # centres 1,100 and 1,400
    assert nodes["n_cres"].tolist() == [2, 1, 1, 1, 1]
    assert nodes["start"].tolist() == [1000, 5000, 9000, 20000, 50000] and nodes["end"].tolist()[0] == 1500
    assert nodes["x"].tolist()[0] == 1250.0
    assert nodes["size"].tolist() == [400.0, 40.0, 40.0, 40.0, 40.0]
    # (0, 1) falls inside node 0; (0, 3) + (1, 3) = 3 + 4 between nodes 0 and 2
    assert list(zip(eds["node1"], eds["node2"], eds["weight"])) == [(0, 1, 2.0), (0, 2, 7.0), (0, 4, 9.0),
                                                                    (1, 3, 5.0)]
    np.testing.assert_allclose(eds["width"], [_width(w, 2, 9) for w in (2, 7, 9, 5)])


def test_draw_tables_vertex_columns():
    A = g1()
    A.vp["s"] = np.array([1.0, np.nan, 3.0, 5.0, 9.0, 2.0, 0, 0])
    A.vp["gene"] = np.array(["GENE_A", "GENE_A", "", "", "B", "", "", ""], dtype=object)
    A.vp["kind"] = np.array(["", "p", "e", "e", "p", "e", "", ""], dtype=object)
    nodes, _ = A.draw_tables("chr1:0-60,000", layout="genomic", merge_distance=500, vertex_size_by="s",
                             vertex_color="s")
    # summed sizes 1 + 0 (NaN), 3, 5, 9, 2 onto (40, 400); colour values are means with NaN as 0
    np.testing.assert_allclose(nodes["size"], [40 + (v - 1) / 8 * 360 for v in (1, 3, 5, 9, 2)])
    np.testing.assert_allclose(nodes["color_value"].astype(float), [0.5, 3, 5, 9, 2])
    assert nodes["label"].tolist() == ["GENE_A", "chr1:5,000-5,200", "chr1:9,000-9,200", "B", "chr1:50,000-50,200"]
    nodes, _ = A.draw_tables("chr1:0-60,000", layout="genomic", merge_distance=500, vertex_color="kind",
                             label_prop="kind")
    assert nodes["color_value"].tolist() == ["p", "e", "e", "p", "e"]   # first non-empty value
    assert nodes["label"].tolist()[1:] == ["e", "e", "p", "e"]
    per_row = np.arange(8.0)
    nodes, _ = A.draw_tables("chr1:0-60,000", layout="genomic", vertex_size_by=per_row, vertex_color="red")
    np.testing.assert_allclose(nodes["size"], [40 + v / 5 * 360 for v in range(6)])
    assert nodes["color_value"].isna().all() or (nodes["color_value"] == None).all()   # noqa: E711


def test_draw_tables_edge_width_by_and_linked_only():
    A = Architecture.make(cre_loci(), loops_pairs(), r=500, dmax=20_000, verbose=False)   # row 5 unlinked
    A.ep["w"] = np.arange(1.0, 10.0)
    A.ep["k"] = np.full(9, 2.0)
    nodes, eds = A.draw_tables("chr1:0-60,000", layout="genomic")
    assert nodes["start"].tolist() == [1000, 1300, 5000, 9000, 20000]
    nodes, _ = A.draw_tables("chr1:0-60,000", layout="genomic", linked_only=False)
    assert nodes["start"].tolist()[-1] == 50000
    _, eds = A.draw_tables("chr1:0-60,000", layout="genomic", edge_width_by="k")
    assert eds["weight"].tolist() == [2.0] * 6 and eds["width"].tolist() == pytest.approx([2.3] * 6)
    _, eds = A.draw_tables("chr1:0-60,000", layout="genomic", edge_width_by="missing")
    assert eds["weight"].tolist() == [1.0] * 6


def test_draw_tables_circular_and_spring():
    pytest.importorskip("graph_tool")
    A = g1()
    nodes, _ = A.draw_tables("chr1:0-60,000", layout="circular")
    np.testing.assert_allclose(nodes["x"] ** 2 + nodes["y"] ** 2, 1.0)
    assert len({(round(x, 9), round(y, 9)) for x, y in zip(nodes["x"], nodes["y"])}) == 6
    state = np.random.get_state()
    np.random.seed(1)
    a, _ = A.draw_tables("chr1:0-60,000", seed=3)                         # default layout: spring
    np.random.seed(2)
    b, _ = A.draw_tables("chr1:0-60,000", seed=3)
    np.testing.assert_array_equal(a[["x", "y"]].to_numpy(), b[["x", "y"]].to_numpy())
    s = np.random.get_state()
    np.random.set_state(state)
    np.random.seed(2)
    assert np.array_equal(np.random.get_state()[1], s[1])                 # the global generator was not touched


def test_draw_tables_errors():
    A = Architecture.make(cre_loci(), loops_pairs(), r=500, dmax=20_000, verbose=False)
    with pytest.raises(ValueError):
        A.draw_tables("chr1:40,000-60,000")                              # only the unlinked CRE 5
    with pytest.raises(ValueError):
        A.draw_tables("chr1:0-60,000", layout="radial")
    with pytest.raises(TypeError):
        A.draw_tables(("chr1", 0, 60_000))
    for kw in ({"palette": "tab10"}, {"cmap": "viridis"}, {"ax": None}, {"title": False}, {"figsize": (4, 4)}):
        with pytest.raises(TypeError):
            A.draw_tables("chr1:0-60,000", **kw)


def _artists(ax):
    """Node positions, sizes and face colours, edge line widths and texts that `draw` put on the axes."""
    from matplotlib.collections import LineCollection, PathCollection
    pos, sizes, faces, widths = [], [], [], []
    for c in ax.collections:
        if isinstance(c, PathCollection):
            off = c.get_offsets()
            s = np.broadcast_to(c.get_sizes(), (len(off),)) if len(c.get_sizes()) else np.zeros(len(off))
            fc = c.get_facecolors()
            pos += [tuple(map(float, p)) for p in off]
            sizes += [float(v) for v in s]
            faces += [tuple(fc[i % len(fc)]) if len(fc) else None for i in range(len(off))]
        elif isinstance(c, LineCollection):
            lw = c.get_linewidths()
            widths += [float(lw[i % len(lw)]) for i in range(len(c.get_segments()))]
    widths += [float(line.get_linewidth()) for line in ax.lines]
    widths += [float(p.get_linewidth()) for p in ax.patches]
    return pos, sizes, faces, widths, [t.get_text() for t in ax.texts]


@pytest.mark.parametrize("layout", ["genomic", "circular", "spring"])
def test_draw_draws_exactly_the_tables(layout):
    if layout == "spring":
        pytest.importorskip("graph_tool")
    import matplotlib.pyplot as plt
    A = g1()
    A.vp["gene"] = np.array(["GENE_A", "", "", "GENE_B", "", "", "", ""], dtype=object)
    kw = dict(layout=layout, merge_distance=500, seed=4)
    nodes, eds = A.draw_tables("chr1:0-60,000", **kw)
    fig, ax = plt.subplots()
    try:
        assert A.draw("chr1:0-60,000", ax=ax, **kw) is ax
        pos, sizes, _, widths, texts = _artists(ax)
        got = sorted(zip([round(x, 6) for x, _ in pos], [round(y, 6) for _, y in pos], sizes))
        want = sorted(zip(nodes["x"].round(6), nodes["y"].round(6), nodes["size"].astype(float)))
        assert len(got) == len(want)
        for g, w in zip(got, want):
            assert g == pytest.approx(w, rel=1e-6, abs=1e-6)
        drawn = Counter(np.round(widths, 6).tolist())                    # every table edge is drawn at its width
        drawn.subtract(Counter(np.round(eds["width"].to_numpy(float), 6).tolist()))
        assert min(drawn.values(), default=0) >= 0
        assert set(nodes["label"]) <= set(texts)
    finally:
        plt.close(fig)


def test_draw_palette_and_returns_a_new_axes():
    import matplotlib.colors as mcolors
    import matplotlib.pyplot as plt
    A = g1()
    A.vp["kind"] = np.array(["c", "a", "b", "a", "c", "b", "", ""], dtype=object)
    pal = ["#ff0000", "#00ff00"]
    nodes, _ = A.draw_tables("chr1:0-60,000", layout="genomic", vertex_color="kind")
    ax = A.draw("chr1:0-60,000", layout="genomic", vertex_color="kind", palette=pal)
    try:
        assert ax.figure in [plt.figure(n) for n in plt.get_fignums()]
        pos, _, faces, _, _ = _artists(ax)
        colour = {"a": mcolors.to_rgba(pal[0]), "b": mcolors.to_rgba(pal[1]), "c": mcolors.to_rgba(pal[0])}
        by_x = {round(p[0], 6): f for p, f in zip(pos, faces)}
        for x, v in zip(nodes["x"], nodes["color_value"]):                # sorted values cycle through the palette
            assert tuple(np.round(by_x[round(float(x), 6)], 6)) == tuple(np.round(colour[v], 6))
        assert ax.get_legend() is not None
        assert ax.get_title() != ""
    finally:
        plt.close(ax.figure)
    ax = A.draw("chr1:0-60,000", layout="genomic", title=False)
    assert ax.get_title() == ""
    plt.close(ax.figure)


def test_draw_errors_and_purity():
    import matplotlib.pyplot as plt
    A = Architecture.make(cre_loci(), loops_pairs(), r=500, dmax=20_000, verbose=False)
    with pytest.raises(ValueError):
        A.draw("chr1:40,000-60,000")
    with pytest.raises(ValueError):
        A.draw("chr1:0-60,000", layout="radial")
    with pytest.raises(TypeError):
        A.draw(("chr1", 0, 60_000))
    before = (edges(A), list(A.ep), list(A.vp))
    ax = A.draw(Locus("chr1", 0, 60_000), layout="circular")
    plt.close(ax.figure)
    assert (edges(A), list(A.ep), list(A.vp)) == before
    plt.close("all")


def _edge_colours(ax):
    """RGB of every edge artist: line collections, lines and patches."""
    import matplotlib.colors as mcolors
    from matplotlib.collections import LineCollection
    out = []
    for c in ax.collections:
        if isinstance(c, LineCollection):
            out += [tuple(x[:3]) for x in c.get_edgecolor()]
    out += [mcolors.to_rgb(line.get_color()) for line in ax.lines]
    out += [tuple(p.get_edgecolor()[:3]) for p in ax.patches]
    return {tuple(np.round(c, 6)) for c in out}


def test_draw_styling_defaults():
    """figsize (8, 6), edge_color "#b8b8b8", font_size 8 and show_labels=True when nothing is passed."""
    import matplotlib.colors as mcolors
    import matplotlib.pyplot as plt
    A = g1()
    nodes, _ = A.draw_tables("chr1:0-60,000", layout="circular")
    labels = set(nodes["label"])
    ax = A.draw("chr1:0-60,000", layout="circular")
    try:
        assert tuple(ax.figure.get_size_inches()) == (8.0, 6.0)
        assert _edge_colours(ax) == {tuple(np.round(mcolors.to_rgb("#b8b8b8"), 6))}
        drawn = [t for t in ax.texts if t.get_text() in labels]
        assert {t.get_text() for t in drawn} == labels and {t.get_fontsize() for t in drawn} == {8}
    finally:
        plt.close(ax.figure)
    ax = A.draw("chr1:0-60,000", layout="circular", figsize=(4, 3), edge_color="#ff0000", font_size=11)
    try:
        assert tuple(ax.figure.get_size_inches()) == (4.0, 3.0)
        assert _edge_colours(ax) == {(1.0, 0.0, 0.0)}
        assert {t.get_fontsize() for t in ax.texts if t.get_text() in labels} == {11}
    finally:
        plt.close(ax.figure)
    ax = A.draw("chr1:0-60,000", layout="circular", show_labels=False)
    try:
        assert not {t.get_text() for t in ax.texts} & labels
    finally:
        plt.close(ax.figure)


def test_draw_keeps_its_limits(caplog):
    import logging
    import matplotlib.pyplot as plt
    pytest.importorskip("graph_tool")
    caplog.set_level(logging.WARNING, logger="matplotlib")
    A = g1()
    for layout in ("spring", "circular"):
        ax = A.draw("chr1:0-60 kb", layout=layout)
        xlim, ylim = ax.get_xlim(), ax.get_ylim()
        ax.figure.canvas.draw()
        assert ax.get_xlim() == xlim and ax.get_ylim() == ylim
        plt.close(ax.figure)
    assert "Ignoring fixed x limits" not in caplog.text


# ── conftest fixtures: the 2.0.1 reference graph ──────────────────────────────

def test_fixture_graph(arch, cre):
    """conftest `arch`: edges (0,2) (1,4) (5,6) (0,5) with w 5, 3, 2, 1, normalised."""
    assert edges(arch) == [(0, 2), (1, 4), (5, 6), (0, 5)] and arch.ep["w"].tolist() == [5.0, 3.0, 2.0, 1.0]
    assert arch.ep["d"].tolist() == [4000, 9000, 4500, np.inf]
    assert arch.ep["n"][3] == 1.0                                        # one trans edge: w / mean trans w
    assert np.isfinite(arch.fit["alpha"]) and (arch.ep["n"][arch.is_cis] > 0).all()
    assert arch.components().tolist() == _brute_components(arch).tolist()
    np.testing.assert_allclose(arch.pagerank("w"), _brute_pagerank(7, edges(arch), arch.ep["w"]), atol=1e-8)

"""The interval side of `Loci` (reference page 01, version 3).

Written from the page only. Every expected value comes from a brute-force
oracle in this file (plain Python over small tables) or from a case
computed by hand in the test. The oracles follow the page's rules:
overlap is the half-open rule `a.start < b.end and b.start < a.end` on one
chromosome (so a zero-length `[p, p)` overlaps `[s, e)` exactly when
`s < p < e`); merged, subtracted and complemented intervals come from a
per-base mask of a small chromosome.
"""
from __future__ import annotations

import re
import warnings

import numpy as np
import pytest

from genomeblocks import Genome, Locus, Loci

# ── tables and oracles ───────────────────────────────────────────────────────

NATURAL = ["chr1", "chr2", "chr10", "chrX", "chrY"]          # natural order (page 01, `Genome`)
RANK = {c: i for i, c in enumerate(NATURAL)}
INSERT = ["chr10", "chrX", "chr2", "chr1"]                    # a non-natural insertion order
OTHER_INSERT = ["chrX", "chr1", "chr10", "chr2"]              # the same names in another order
CHROMS = ("chr1", "chr2", "chr10", "chrX")
SYM = ".+-"
SCODE = {".": 0, "+": 1, "-": 2}
CONSTRUCTOR = r"make|from_frame|from_records"


def build(rows, genome=None, cols=None, **kw):
    """A `Loci` from `(chrom, start, end[, strand])` records on `genome`."""
    g = Genome(INSERT) if genome is None else genome
    codes = g.encode([r[0] for r in rows])
    starts = np.array([r[1] for r in rows], dtype=np.int64)
    ends = np.array([r[2] for r in rows], dtype=np.int64)
    strands = np.array([SCODE[r[3]] if len(r) > 3 else 0 for r in rows], dtype=np.int8)
    return Loci(codes, starts, ends, strands, genome=g, cols=cols, **kw)


def recs(L):
    """The rows of `L` as `(chrom, start, end, strand)` tuples, in row order."""
    return list(zip(L.chroms.tolist(), L.starts.tolist(), L.ends.tolist(),
                    [SYM[s] for s in L.strands.tolist()]))


def full(rows):
    return [r if len(r) > 3 else (*r, ".") for r in rows]


def natural_key(r):
    return (RANK[r[0]], r[1], r[2], SCODE[r[3]])


def bf_is_sorted(rows):
    keys = [natural_key(r) for r in full(rows)]
    return all(a < b for a, b in zip(keys, keys[1:]))


def ov(a, b):
    """The one overlap rule of the library (half-open, strand ignored)."""
    return a[0] == b[0] and a[1] < b[2] and b[1] < a[2]


def bf_pairs(A, B):
    return [(i, j) for i, a in enumerate(A) for j, b in enumerate(B) if ov(a, b)]


def bf_counts(A, B):
    c = np.zeros(len(A), np.int64)
    for i, _ in bf_pairs(A, B):
        c[i] += 1
    return c


def bf_any(A, B, mode="any", min_fraction=None):
    out = []
    for a in A:
        if mode == "any":
            hit = any(ov(a, b) for b in B)
        elif mode == "center":
            c = (a[1] + a[2]) // 2
            hit = any(b[0] == a[0] and b[1] <= c < b[2] for b in B)
        else:
            n = a[2] - a[1]
            hit = n > 0 and any(b[0] == a[0] and min(a[2], b[2]) - max(a[1], b[1]) >= min_fraction * n
                                for b in B)
        out.append(hit)
    return np.array(out, dtype=bool)


def base_mask(rows, chrom, size):
    m = np.zeros(size, dtype=bool)
    for r in rows:
        if r[0] == chrom:
            m[r[1]:r[2]] = True
    return m


def runs(m):
    """`[start, end)` of each run of True in a boolean array."""
    d = np.diff(np.concatenate([[0], m.astype(np.int8), [0]]))
    return list(zip(np.flatnonzero(d == 1).tolist(), np.flatnonzero(d == -1).tolist()))


def _size(*tables):
    return max([r[2] for t in tables for r in t] + [0]) + 2


def bf_coverage(A, B):
    size = _size(A, B)
    masks = {c: base_mask(B, c, size) for c in {r[0] for r in A}}
    return np.array([int(masks[a[0]][a[1]:a[2]].sum()) for a in A], dtype=np.int64)


def bf_merge(rows):
    """Merged blocks in genome order, with the strand of the block's lowest-start row
    (None when two rows share that lowest start: the page does not say which is first)."""
    rows = full(rows)
    size = _size(rows)
    out = []
    for c in sorted({r[0] for r in rows}, key=RANK.get):
        for s, e in runs(base_mask(rows, c, size)):
            inside = [r for r in rows if r[0] == c and s <= r[1] and r[2] <= e]
            low = min(r[1] for r in inside)
            first = [r for r in inside if r[1] == low]
            out.append((c, s, e, first[0][3] if len(first) == 1 else None))
    return out


def bf_subtract(A, B):
    """(pieces, source rows), or None when two pieces are one interval (ValueError)."""
    A = full(A)
    size = _size(A, B)
    masks = {c: base_mask(B, c, size) for c in {r[0] for r in A}}
    pieces, src = [], []
    for i, a in enumerate(A):
        free = ~masks[a[0]][a[1]:a[2]]
        for s, e in runs(free):
            pieces.append((a[0], a[1] + s, a[1] + e, a[3]))
            src.append(i)
    if len(set(pieces)) < len(pieces):
        return None
    return pieces, src


def bf_complement(A, sizes):
    out = []
    for c in sorted(sizes, key=RANK.get):
        for s, e in runs(~base_mask(A, c, sizes[c])):
            out.append((c, s, e, "."))
    return out


def bf_union(A, B):
    """Rows and their origin: ('a', i) or ('b', j)."""
    A, B = full(A), full(B)
    seen = set(A)
    rows = list(A) + [b for b in B if b not in seen]
    origin = [("a", i) for i in range(len(A))] + [("b", j) for j, b in enumerate(B) if b not in seen]
    return rows, origin


def bf_xor(A, B):
    A, B = full(A), full(B)
    left = [i for i, a in enumerate(A) if not any(ov(a, b) for b in B)]
    right = [j for j, b in enumerate(B) if not any(ov(b, a) for a in A)]
    seen = {A[i] for i in left}
    rows = [A[i] for i in left] + [B[j] for j in right if B[j] not in seen]
    origin = [("a", i) for i in left] + [("b", j) for j in right if B[j] not in seen]
    return rows, origin


def bf_slop(rows, n, sizes):
    out = []
    for c, s, e, st in full(rows):
        out.append((c, max(s - n, 0), min(e + n, sizes[c]) if c in sizes else e + n, st))
    return out


def bf_resize(rows, width, sizes):
    out = []
    for c, s, e, st in full(rows):
        lo = (s + e) // 2 - width // 2
        hi = lo + width
        out.append((c, max(lo, 0), min(hi, sizes[c]) if c in sizes else hi, st))
    return out


def bf_nearest(A, B):
    rows, dist = [], []
    for q in A:
        cand = [(j, b) for j, b in enumerate(B) if b[0] == q[0]]
        if not cand:
            rows.append(-1), dist.append(-1)
            continue
        hits = [(b[1], j) for j, b in cand if ov(q, b)]
        if hits:
            rows.append(min(hits)[1]), dist.append(0)
            continue
        left = [(-b[2], b[1], j) for j, b in cand if b[2] <= q[1]]    # largest end, lowest start, lowest row
        right = [(b[1], j) for j, b in cand if b[1] >= q[2]]          # lowest start, lowest row
        dl = q[1] + min(left)[0] if left else None
        dr = min(right)[0] - q[2] if right else None
        if left and (dr is None or dl <= dr):
            rows.append(min(left)[2]), dist.append(dl)
        else:
            rows.append(min(right)[1]), dist.append(dr)
    return np.array(rows, dtype=np.int64), np.array(dist, dtype=np.int64)


# ── random tables ────────────────────────────────────────────────────────────

# shared starts (10/10, 5/5), nested rows (10-20 in 10-40), zero-length rows inside
# and at an edge, rows on several chromosomes
FIXED = [("chr1", 10, 40, "."), ("chr1", 10, 20, "+"), ("chr1", 15, 15, "."), ("chr1", 40, 40, "-"),
         ("chr1", 12, 30, "."), ("chr2", 5, 50, "."), ("chr2", 5, 5, "+"), ("chr10", 0, 1, ".")]
DEEP = [("chr1", i, 100 - i, ".") for i in range(0, 45, 1)]   # 45 levels of nesting
FLAT = [(c, k * 7, k * 7 + 5, ".") for c in ("chr1", "chr2") for k in range(14)]


def rand_rows(seed, n=24, chroms=CHROMS, span=60, maxlen=25, base=FIXED, zero=0.2):
    rng = np.random.default_rng(seed)
    out = list(base)
    seen = set(out)
    while len(out) < n + len(base):
        c = chroms[int(rng.integers(len(chroms)))]
        s = int(rng.integers(0, span))
        n_bp = 0 if rng.random() < zero else int(rng.integers(1, maxlen))
        r = (c, s, s + n_bp, SYM[int(rng.integers(3))])
        if r not in seen:
            seen.add(r)
            out.append(r)
    return out


def arrange(rows, order, seed):
    """The rows (repeats dropped, first kept) in genome order, reversed or shuffled."""
    rows = list(dict.fromkeys(full(rows)))
    if order == "sorted":
        return sorted(rows, key=natural_key)
    if order == "reversed":
        return sorted(rows, key=natural_key)[::-1]
    perm = np.random.default_rng(seed + 1000).permutation(len(rows))
    return [rows[i] for i in perm]


# (seed, kind, order of self, order of other, same Genome object)
PAIR_CASES = [
    (0, "similar", "sorted", "sorted", True),
    (1, "similar", "sorted", "sorted", False),
    (2, "similar", "shuffled", "sorted", False),
    (3, "similar", "sorted", "shuffled", False),
    (4, "similar", "shuffled", "shuffled", True),
    (5, "similar", "reversed", "shuffled", False),
    (6, "small_vs_deep", "shuffled", "shuffled", False),
    (7, "deep_vs_small", "sorted", "shuffled", False),
    (8, "small_vs_deep", "sorted", "sorted", True),
    (9, "flat", "shuffled", "sorted", False),
    (10, "flat_vs_deep", "sorted", "reversed", False),
    (11, "empty_self", "sorted", "sorted", False),
    (12, "empty_other", "shuffled", "sorted", False),
]
PAIR_IDS = [f"{k}-{a}-{b}-{'same' if s else 'two'}" for _, k, a, b, s in PAIR_CASES]


def pair_rows(seed, kind):
    shared = [FIXED[0], FIXED[2], FIXED[6]]
    other = rand_rows(seed + 500, n=20, base=shared)
    if kind == "similar":
        return rand_rows(seed), other
    if kind == "small_vs_deep":
        return rand_rows(seed, n=4, base=[]), DEEP + rand_rows(seed + 7, n=20, base=[], span=90)
    if kind == "deep_vs_small":
        return DEEP + rand_rows(seed + 7, n=20, base=[], span=90), rand_rows(seed, n=4, base=[])
    if kind == "flat":
        return rand_rows(seed), FLAT
    if kind == "flat_vs_deep":
        return FLAT, DEEP + rand_rows(seed, n=6, base=[])
    if kind == "empty_self":
        return [], other
    return rand_rows(seed), []


def pair_tables(case):
    seed, kind, order_a, order_b, same = case
    A, B = pair_rows(seed, kind)
    A, B = arrange(A, order_a, seed), arrange(B, order_b, seed + 1)
    g = Genome(INSERT)
    L = build(A, g)
    O = build(B, g if same else Genome(OTHER_INSERT))
    return L, O, A, B


def table_cases():
    """Single tables of random rows in several orders, one deeply nested, one empty."""
    out = []
    for seed in range(4):
        for order in ("sorted", "shuffled", "reversed"):
            out.append(arrange(rand_rows(seed), order, seed))
    out.append(arrange(DEEP + rand_rows(9, n=10, base=[]), "shuffled", 9))
    out.append([])
    return out


TABLES = table_cases()


# ── is_sorted ────────────────────────────────────────────────────────────────

@pytest.mark.parametrize("rows", TABLES)
def test_is_sorted_matches_the_full_sort_key(rows):
    # bug: a flag that ignores end or strand, or compares names lexicographically
    assert build(rows).is_sorted == bf_is_sorted(rows)


@pytest.mark.parametrize("rows, expected", [
    ([("chr1", 0, 20), ("chr1", 0, 10)], False),                       # end counts
    ([("chr1", 0, 10), ("chr1", 0, 20)], True),
    ([("chr1", 0, 10, "-"), ("chr1", 0, 10, "+")], False),             # '+' < '-'
    ([("chr1", 0, 10, "."), ("chr1", 0, 10, "+"), ("chr1", 0, 10, "-")], True),
    ([("chr2", 5, 6), ("chr10", 0, 1)], True),                         # natural, not lexicographic
    ([("chr10", 0, 1), ("chr2", 5, 6)], False),
    ([("chrX", 0, 1), ("chr1", 0, 1)], False),
    ([("chr1", 5, 6), ("chr1", 4, 9)], False),
])
def test_is_sorted_hand_cases(rows, expected):
    # bug: the 2.0.1 key (no end), a strand order other than . + -, lexicographic chromosomes
    assert build(rows).is_sorted is expected
    assert build(rows, Genome(OTHER_INSERT)).is_sorted is expected   # insertion order is irrelevant


# ── sort ─────────────────────────────────────────────────────────────────────

@pytest.mark.parametrize("rows", TABLES)
def test_sort_orders_by_rank_start_end_strand_and_carries_columns(rows):
    # bug: rows sorted by name or by code, columns not permuted with the rows
    score = np.arange(len(rows), dtype=np.int64) * 3
    L = build(rows, cols={"score": score})
    S = L.sort()
    order = sorted(range(len(rows)), key=lambda i: natural_key(full(rows)[i]))
    assert recs(S) == [full(rows)[i] for i in order]
    assert np.array_equal(S.cols["score"], score[order])
    assert recs(L) == full(rows)                                    # self unchanged


def test_sort_sets_the_flag_keeps_filename_and_genome_and_copies():
    # bug: flag left unknown, filename dropped, genome copied, the sorted input returned as is
    g = Genome(INSERT)
    L = build(sorted(rand_rows(3), key=natural_key), g)
    L.filename = "peaks.bed"
    S = L.sort()
    assert "sorted" in repr(S)                  # the flag is set, not computed (repr does not compute it)
    assert S.is_sorted is True
    assert S.filename == "peaks.bed"
    assert S.genome is g
    assert S is not L
    assert not np.shares_memory(S.starts, L.starts)
    assert not np.shares_memory(S.ends, L.ends)


# ── overlap_pairs ────────────────────────────────────────────────────────────

@pytest.mark.parametrize("case", PAIR_CASES, ids=PAIR_IDS)
def test_overlap_pairs_matches_brute_force(case):
    # bug: pairs lost between nested rows or in a deep layer, zero-length rows paired at an
    # edge, pairs not sorted by (self row, other row), rows of `other` mis-coded across genomes
    L, O, A, B = pair_tables(case)
    a, b = L.overlap_pairs(O)
    assert a.dtype == np.int64 and b.dtype == np.int64
    assert list(zip(a.tolist(), b.tolist())) == bf_pairs(A, B)


def test_overlap_pairs_zero_length_rows_follow_the_half_open_rule():
    # bug: a zero-length row paired at an edge or with a zero-length row at the same point
    L = build([("chr1", 5, 5), ("chr1", 0, 10), ("chr1", 10, 10)])
    O = build([("chr1", 0, 10), ("chr1", 5, 5), ("chr1", 5, 8), ("chr1", 0, 5), ("chr1", 10, 20)], L.genome)
    a, b = L.overlap_pairs(O)
    # [5,5) pairs with [0,10) only; [0,10) with the four rows inside it; [10,10) with nothing
    assert list(zip(a.tolist(), b.tolist())) == [(0, 0), (1, 0), (1, 1), (1, 2), (1, 3)]
    a[:] = -1                                   # returned arrays are the caller's
    b[:] = -1
    a2, b2 = L.overlap_pairs(O)
    assert a2.tolist() == [0, 1, 1, 1, 1] and b2.tolist() == [0, 0, 1, 2, 3]


# ── overlap_any / overlaps / difference with a Loci ─────────────────────────

MODES = [("any", None), ("center", None), ("fraction", 0.5), ("fraction", 0.25), ("fraction", 1.0)]
MODE_IDS = ["any", "center", "f0.5", "f0.25", "f1"]


def _kw(f):
    return {} if f is None else {"min_fraction": f}


@pytest.mark.parametrize("mode, f", MODES, ids=MODE_IDS)
@pytest.mark.parametrize("case", PAIR_CASES, ids=PAIR_IDS)
def test_overlap_any_matches_brute_force(case, mode, f):
    # bug: centre taken as a float or tested with `<=` at the end, fraction measured on the union
    # of `x` or against the wrong length, zero-length rows true under "any" at an edge
    L, O, A, B = pair_tables(case)
    m = L.overlap_any(O, mode=mode, **_kw(f))
    assert m.dtype == bool and m.shape == (len(A),)
    assert np.array_equal(m, bf_any(A, B, mode, f))


@pytest.mark.parametrize("mode, f", MODES, ids=MODE_IDS)
@pytest.mark.parametrize("case", PAIR_CASES, ids=PAIR_IDS)
def test_overlaps_and_difference_split_the_rows_whole(case, mode, f):
    # bug: rows clipped instead of kept whole, order or columns lost, the two halves not complementary
    L, O, A, B = pair_tables(case)
    score = np.arange(len(A), dtype=np.float64) / 2
    L = build(A, L.genome, cols={"score": score})
    hit = bf_any(A, B, mode, f)
    R = L.overlaps(O, mode=mode, **_kw(f))
    D = L.difference(O, mode=mode, **_kw(f))
    assert recs(R) == [full(A)[i] for i in np.flatnonzero(hit)]
    assert recs(D) == [full(A)[i] for i in np.flatnonzero(~hit)]
    assert np.array_equal(R.cols["score"], score[hit])
    assert np.array_equal(D.cols["score"], score[~hit])
    if mode == "any":
        assert recs(L & O) == recs(R)
        assert recs(L - O) == recs(D)


def test_fraction_is_measured_per_interval_of_x_not_on_their_union():
    # bug: the union of x counted (A17), the comparison strict, a zero-length row true
    g = Genome(INSERT)
    L = build([("chr1", 0, 10), ("chr1", 20, 30), ("chr1", 40, 50), ("chr1", 7, 7)], g)
    X = build([("chr1", 0, 5), ("chr1", 5, 10), ("chr1", 25, 30), ("chr1", 44, 60), ("chr1", 0, 20)], g)
    # row 0: [0,5) and [5,10) each cover 5 of 10, [0,20) covers 10 of 10; row 1: [25,30) covers 5 of 10
    # row 2: [44,60) covers 6 of 10; row 3 has no base
    assert L.overlap_any(X, mode="fraction", min_fraction=0.5).tolist() == [True, True, True, False]
    assert L.overlap_any(X, mode="fraction", min_fraction=0.6).tolist() == [True, False, True, False]
    assert L.overlap_any(X, mode="fraction", min_fraction=0.61).tolist() == [True, False, False, False]
    Y = build([("chr1", 0, 5), ("chr1", 5, 10)], g)
    assert L.overlap_any(Y, mode="fraction", min_fraction=0.6).tolist() == [False, False, False, False]
    assert L.overlap_any(Y, mode="any").tolist() == [True, False, False, True]


def test_center_mode_uses_the_floor_centre_and_a_half_open_interval():
    # bug: centre as (start + end) / 2, or `s <= c <= e`
    g = Genome(INSERT)
    L = build([("chr1", 0, 9), ("chr1", 10, 20), ("chr1", 30, 30)], g)   # centres 4, 15, 30
    assert L.overlap_any(build([("chr1", 4, 5)], g), mode="center").tolist() == [True, False, False]
    assert L.overlap_any(build([("chr1", 5, 15)], g), mode="center").tolist() == [False, False, False]
    assert L.overlap_any(build([("chr1", 15, 16), ("chr1", 30, 31)], g), mode="center").tolist() == [False, True, True]


# ── region queries: overlap_rows and the region forms ───────────────────────

REGION_ROWS = arrange(DEEP + rand_rows(4), "shuffled", 4)
REGIONS = [
    (Locus("chr1", 20, 25), ("chr1", 20, 25)),
    ("chr1:20-25", ("chr1", 20, 25)),
    (Locus("chr1", 30, 30), ("chr1", 30, 30)),        # zero-length region
    (Locus("chr1", 10, 10, "-"), ("chr1", 10, 10)),
    ("chr1:0-1,000", ("chr1", 0, 1000)),
    (Locus("chr1", 50, 51, "+"), ("chr1", 50, 51)),   # strand ignored
    ("chr2:5-6", ("chr2", 5, 6)),
    (Locus("chr10", 0, 1), ("chr10", 0, 1)),
    ("chrX:59-200", ("chrX", 59, 200)),
    ("chr1:99-100", ("chr1", 99, 100)),
]


@pytest.mark.parametrize("mode, f", MODES, ids=MODE_IDS)
@pytest.mark.parametrize("order", ["sorted", "shuffled"])
def test_region_forms_match_brute_force(order, mode, f):
    # bug: a layer or the remainder block skipped, a zero-length row returned at an edge,
    # a region string read 1-based, the four forms disagreeing
    rows = arrange(REGION_ROWS, order, 0) if order == "sorted" else REGION_ROWS
    L = build(rows)
    for region, rec in REGIONS:
        exp = bf_any(rows, [rec], mode, f)
        m = L.overlap_any(region, mode=mode, **_kw(f))
        assert m.dtype == bool and np.array_equal(m, exp), region
        r = L.overlap_rows(region, mode=mode, **_kw(f))
        assert r.dtype == np.int64 and r.tolist() == np.flatnonzero(exp).tolist(), region
        assert recs(L.overlaps(region, mode=mode, **_kw(f))) == [full(rows)[i] for i in np.flatnonzero(exp)]
        assert recs(L.difference(region, mode=mode, **_kw(f))) == [full(rows)[i] for i in np.flatnonzero(~exp)]
        if mode == "any":
            assert recs(L & region) == recs(L.overlaps(region))
            assert recs(L - region) == recs(L.difference(region))


def test_overlap_rows_takes_the_rows_of_another_table():
    # bug: a LocusView refused or read through another table's genome codes
    rows = arrange(DEEP + rand_rows(2), "shuffled", 2)
    L = build(rows)
    U_rows = rand_rows(11, n=10, base=[("chr1", 44, 56, "-"), ("chr1", 30, 30, ".")])
    U = build(U_rows, Genome(OTHER_INSERT))
    for view, rec in zip(U, full(U_rows)):
        assert L.overlap_rows(view).tolist() == np.flatnonzero(bf_any(rows, [rec])).tolist()


def test_region_results_are_new_writable_arrays():
    # bug: a cached array handed out, so a caller's edit changes the next answer
    L = build(REGION_ROWS)
    m = L.overlap_any("chr1:20-25")
    r = L.overlap_rows("chr1:20-25")
    exp_m, exp_r = m.copy(), r.copy()
    m[:] = ~m
    r[:] = -1
    assert np.array_equal(L.overlap_any("chr1:20-25"), exp_m)
    assert np.array_equal(L.overlap_rows("chr1:20-25"), exp_r)


def test_region_on_an_unknown_chromosome_matches_nothing_and_adds_no_name():
    # bug: the region's chromosome added to self.genome (2.0.1), or a KeyError
    L = build(rand_rows(1))
    names = list(L.genome.names)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        assert not L.overlap_any("chr9:0-10").any()
        assert L.overlap_any(Locus("chr9", 0, 10)).shape == (len(L),)
        assert L.overlap_rows("chr9:0-10").tolist() == []
        assert len(L.overlaps("chr9:0-10")) == 0
        assert recs(L.difference("chr9:0-10")) == recs(L)
        assert len(L & "chr9:0-10") == 0
    assert L.genome.names == names


def test_overlaps_and_difference_keep_order_columns_flag_and_genome_and_drop_filename():
    # bug: the region form resets the sortedness flag (2.0.1), filename carried, genome copied
    g = Genome(INSERT)
    rows = sorted(rand_rows(5), key=natural_key)
    S = build(rows, g, cols={"score": np.arange(len(rows), dtype=np.int64)}).sort()
    S.filename = "peaks.bed"
    X = build([("chr1", 0, 30), ("chr2", 10, 20)], Genome(OTHER_INSERT))
    for R in (S.overlaps("chr1:0-30"), S.difference("chr1:0-30"), S.overlaps(X), S.difference(X),
              S & "chr1:0-30", S - X):
        assert "sorted" in repr(R)          # flag kept, not computed (repr does not compute it)
        assert R.filename is None
        assert R.genome is g
        assert list(R.cols) == ["score"]
        idx = R.cols["score"]
        assert recs(R) == [rows[i] for i in idx]
        assert np.all(np.diff(idx) > 0)


@pytest.mark.parametrize("call", [
    lambda L, x: L.overlap_any(x, mode="nearest"),
    lambda L, x: L.overlap_any(x, mode="fraction"),
    lambda L, x: L.overlap_any(x, mode="fraction", min_fraction=0),
    lambda L, x: L.overlap_any(x, mode="fraction", min_fraction=1.5),
    lambda L, x: L.overlap_any(x, mode="fraction", min_fraction=-0.2),
    lambda L, x: L.overlap_any(x, min_fraction=0.5),
    lambda L, x: L.overlap_any(x, mode="center", min_fraction=0.5),
    lambda L, x: L.overlaps(x, mode="bogus"),
    lambda L, x: L.overlaps(x, mode="fraction"),
    lambda L, x: L.difference(x, mode="fraction", min_fraction=2.0),
    lambda L, x: L.difference(x, min_fraction=0.5),
], ids=["mode", "no-frac", "frac0", "frac1.5", "frac-neg", "frac-any", "frac-center",
        "overlaps-mode", "overlaps-no-frac", "difference-frac2", "difference-frac-any"])
@pytest.mark.parametrize("form", ["loci", "region", "locus"])
def test_mode_and_min_fraction_errors(call, form):
    # bug: a bad mode silently read as "any", a min_fraction ignored or out of (0, 1] accepted
    L = build(rand_rows(2))
    x = {"loci": build([("chr1", 0, 10)], L.genome), "region": "chr1:0-10", "locus": Locus("chr1", 0, 10)}[form]
    with pytest.raises(ValueError):
        call(L, x)


@pytest.mark.parametrize("call", [
    lambda L: L.overlap_rows("chr1:0-10", mode="bogus"),
    lambda L: L.overlap_rows("chr1:0-10", mode="fraction"),
    lambda L: L.overlap_rows("chr1:0-10", mode="fraction", min_fraction=0),
    lambda L: L.overlap_rows("chr1:0-10", min_fraction=0.3),
    lambda L: L.overlap_rows("chr1:abc-def"),
    lambda L: L.overlap_any("chr1:abc-def"),
    lambda L: L.overlaps("not a region"),
    lambda L: L.difference("chr1:abc"),
])
def test_region_parse_and_overlap_rows_mode_errors(call):
    # bug: an unparseable region read as an empty or whole-chromosome query
    with pytest.raises(ValueError):
        call(build(rand_rows(2)))


# ── count_overlaps / coverage ────────────────────────────────────────────────

@pytest.mark.parametrize("case", PAIR_CASES, ids=PAIR_IDS)
def test_count_overlaps_is_the_number_of_pairs(case):
    # bug: the uncorrected b - e (a zero-length row against one at the same point counts -1),
    # overlapping rows of o counted once
    L, O, A, B = pair_tables(case)
    c = L.count_overlaps(O)
    assert c.dtype == np.int64
    assert np.array_equal(c, bf_counts(A, B))


def test_count_overlaps_zero_length_hand_case():
    # bug: -1 for a zero-length row against a zero-length row at the same point
    g = Genome(INSERT)
    L = build([("chr1", 5, 5), ("chr1", 5, 6), ("chr1", 0, 10)], g)
    O = build([("chr1", 5, 5), ("chr1", 5, 5, "+"), ("chr1", 0, 10), ("chr1", 2, 8), ("chr1", 4, 5)], g)
    # [5,5): only [0,10) and [2,8); [5,6): [0,10), [2,8), and neither zero-length row at its edge
    # [0,10): every row, the zero-length ones at 5 included
    assert L.count_overlaps(O).tolist() == [2, 2, 5]


@pytest.mark.parametrize("case", PAIR_CASES, ids=PAIR_IDS)
def test_coverage_counts_covered_bases_once(case):
    # bug: overlapping rows of o counted twice, zero-length rows of o covering a base
    L, O, A, B = pair_tables(case)
    cov = L.coverage(O)
    assert cov.dtype == np.int64
    assert np.array_equal(cov, bf_coverage(A, B))
    lengths = np.array([r[2] - r[1] for r in A], dtype=np.int64)
    assert np.all((cov >= 0) & (cov <= lengths))


def test_coverage_hand_case():
    g = Genome(INSERT)
    L = build([("chr1", 0, 10), ("chr1", 5, 5), ("chr1", 20, 30), ("chr2", 0, 10)], g)
    O = build([("chr1", 2, 6), ("chr1", 4, 8), ("chr1", 9, 9), ("chr1", 25, 40), ("chr1", 5, 5, "-")], g)
    # [0,10): bases 2..7 = 6; [5,5): 0; [20,30): 25..29 = 5; chr2: 0
    assert L.coverage(O).tolist() == [6, 0, 5, 0]


# ── subtract ─────────────────────────────────────────────────────────────────

@pytest.mark.parametrize("case", PAIR_CASES, ids=PAIR_IDS)
def test_subtract_matches_a_per_base_mask(case):
    # bug: pieces lost at book-ended edges, zero-length rows kept, cols or strand not carried,
    # source_row wrong or not int64, a collision of pieces not refused
    L, O, A, B = pair_tables(case)
    score = np.arange(len(A), dtype=np.int64) * 10
    L = build(A, L.genome, cols={"score": score, "source_row": np.full(len(A), 99)})
    exp = bf_subtract(A, B)
    if exp is None:
        with pytest.raises(ValueError, match="merge"):
            L.subtract(O)
        return
    pieces, src = exp
    R = L.subtract(O)
    assert recs(R) == pieces
    assert R.cols["source_row"].dtype == np.int64
    assert R.cols["source_row"].tolist() == src
    assert R.cols["score"].tolist() == score[src].tolist()
    assert R.is_sorted == bf_is_sorted(pieces)
    assert R.genome is L.genome


def test_subtract_hand_case():
    # bug: a row cut into one piece only, a covered row kept, a zero-length row kept, the strand
    # of o honoured, filename carried
    g = Genome(INSERT)
    L = build([("chr1", 0, 100, "+"), ("chr1", 200, 300, "-"), ("chr1", 400, 500), ("chr1", 450, 450),
               ("chr2", 0, 10)], g, cols={"name": np.array(["a", "b", "c", "d", "e"], dtype=object)})
    L.filename = "x.bed"
    O = build([("chr1", 20, 30, "-"), ("chr1", 50, 60, "+"), ("chr1", 190, 310), ("chr1", 0, 0)], g)
    R = L.subtract(O)
    assert recs(R) == [("chr1", 0, 20, "+"), ("chr1", 30, 50, "+"), ("chr1", 60, 100, "+"),
                       ("chr1", 400, 500, "."), ("chr2", 0, 10, ".")]
    assert R.cols["source_row"].tolist() == [0, 0, 0, 2, 4]
    assert R.cols["name"].tolist() == ["a", "a", "a", "c", "e"]
    assert R.filename is None


def test_subtract_refuses_one_piece_from_two_rows():
    # bug: the page's example returns [0, 50) twice (origin/main builds the result unchecked)
    g = Genome(INSERT)
    O = build([("chr1", 50, 200)], g)
    with pytest.raises(ValueError, match="merge"):
        build([("chr1", 0, 100), ("chr1", 0, 150)], g).subtract(O)
    # the same piece on two strands is two intervals
    R = build([("chr1", 0, 100, "+"), ("chr1", 0, 150, "-")], g).subtract(O)
    assert recs(R) == [("chr1", 0, 50, "+"), ("chr1", 0, 50, "-")]


# ── complement ───────────────────────────────────────────────────────────────

SIZES = {"chr1": 120, "chr2": 90, "chr10": 95, "chrX": 88, "chrY": 30}


@pytest.mark.parametrize("rows", TABLES)
def test_complement_matches_a_per_base_mask(rows):
    # bug: zero-length rows taken as covering, strand splitting a block, a sized chromosome with
    # no row left out, gaps not in genome order, cols carried
    g = Genome(INSERT, sizes=SIZES)
    L = build(rows, g, cols={"score": np.arange(len(rows), dtype=np.int64)})
    C = L.complement()
    assert recs(C) == bf_complement(rows, SIZES)
    assert list(C.cols) == []
    assert "sorted" in repr(C)              # flag set True, not computed
    assert C.genome is g
    D = build(rows, Genome(INSERT)).complement(chrom_sizes=SIZES)
    assert recs(D) == bf_complement(rows, SIZES)


def test_complement_hand_case_and_sizes_from_a_path(tmp_path):
    g = Genome(INSERT)
    L = build([("chr1", 0, 5, "+"), ("chr1", 3, 8, "-"), ("chr1", 12, 12), ("chr1", 15, 20), ("chr2", 10, 30)], g)
    exp = [("chr1", 8, 15, "."), ("chr2", 0, 10, "."), ("chr2", 30, 40, ".")]
    assert recs(L.complement({"chr1": 20, "chr2": 40})) == exp
    p = tmp_path / "g.chrom.sizes"
    p.write_text("chr2\t40\nchr1\t20\n")
    assert recs(L.complement(str(p))) == exp


def test_complement_adds_size_names_to_the_genome_without_sizes():
    # bug: names of chrom_sizes not added, or their sizes written into the shared Genome
    g = Genome(INSERT)
    L = build([("chr1", 0, 5)], g)
    C = L.complement(chrom_sizes={"chr1": 10, "chr7": 4})
    assert recs(C) == [("chr1", 5, 10, "."), ("chr7", 0, 4, ".")]
    assert "chr7" in g.names
    assert g.size("chr7") is None and g.size("chr1") is None
    assert C.genome is g


def test_complement_warns_once_for_rows_without_a_size():
    # bug: rows on an unsized chromosome dropped silently, or one warning per row
    L = build([("chr1", 0, 5), ("chr2", 1, 2), ("chr2", 3, 4), ("chr2", 6, 9)])
    with pytest.warns(UserWarning) as rec:
        C = L.complement(chrom_sizes={"chr1": 10})
    user = [w for w in rec if issubclass(w.category, UserWarning)]
    assert len(user) == 1 and "3" in str(user[0].message)
    assert recs(C) == [("chr1", 5, 10, ".")]


def test_complement_errors():
    # bug: an empty result instead of an error when no size is known; another naming style accepted
    g = Genome(INSERT)
    L = build([("chr1", 0, 5)], g)
    with pytest.raises(ValueError, match="sizes"):
        L.complement()
    with pytest.raises(TypeError):
        L.complement(chrom_sizes=object())
    names = list(g.names)
    with pytest.raises(ValueError, match="rename_chroms"):
        L.complement(chrom_sizes={"1": 10, "2": 20})
    assert g.names == names                 # refused before any name is added


# ── merge ────────────────────────────────────────────────────────────────────

@pytest.mark.parametrize("rows", TABLES)
def test_merge_matches_a_per_base_mask(rows):
    # bug: book-ended rows not fused, strand splitting blocks, blocks out of genome order,
    # the strand taken from another row than the lowest start
    rows = [r for r in rows if r[2] > r[1]]      # a lone zero-length row: the page leaves its block open
    L = build(rows, cols={"score": np.arange(len(rows), dtype=np.int64)})
    M = L.merge()
    exp = bf_merge(rows)
    got = recs(M)
    assert [r[:3] for r in got] == [r[:3] for r in exp]
    for g_row, e_row in zip(got, exp):
        if e_row[3] is not None:
            assert g_row[3] == e_row[3]
    assert list(M.cols) == []
    assert "sorted" in repr(M)
    assert M.genome is L.genome


def test_merge_hand_case_with_zero_length_rows_inside_and_at_edges():
    rows = [("chr2", 4, 9, "+"), ("chr1", 10, 20, "-"), ("chr1", 0, 10, "+"), ("chr1", 5, 5, "."),
            ("chr1", 10, 10, "."), ("chr1", 30, 40, "+"), ("chr1", 40, 40, "-"), ("chr1", 25, 30, "-"),
            ("chr2", 3, 4, "."), ("chr1", 50, 51, "-")]
    M = build(rows).merge()
    assert recs(M) == [("chr1", 0, 20, "+"), ("chr1", 25, 40, "-"), ("chr1", 50, 51, "-"), ("chr2", 3, 9, ".")]


# ── union (+, |) and ^ ───────────────────────────────────────────────────────

def _cols_pair(L, O, A, B):
    na, nb = len(A), len(B)
    L = build(A, L.genome, cols={"a": np.arange(na, dtype=np.int64), "b": np.arange(na) * 10.0})
    O = build(B, O.genome, cols={"b": -np.arange(nb) - 1.0, "c": np.arange(nb, dtype=np.int64)})
    return L, O


@pytest.mark.parametrize("case", PAIR_CASES, ids=PAIR_IDS)
def test_union_is_a_set_union_by_interval(case):
    # bug: rows merged, a shared interval repeated, other's values kept for a shared row,
    # a one-sided column kept, other's rows not re-coded onto self.genome
    L, O, A, B = pair_tables(case)
    L, O = _cols_pair(L, O, A, B)
    rows, origin = bf_union(A, B)
    lb, ob = L.cols["b"], O.cols["b"]
    exp_b = [lb[i] if side == "a" else ob[i] for side, i in origin]
    for U in (L + O, L | O, L.union(O)):
        assert recs(U) == rows
        assert list(U.cols) == ["b"]
        assert U.cols["b"].tolist() == exp_b
        assert U.genome is L.genome
        assert U.is_sorted == bf_is_sorted(rows)


def test_union_hand_case():
    g = Genome(INSERT)
    L = build([("chr1", 0, 10), ("chr1", 20, 30, "+")], g, cols={"v": np.array([1, 2])})
    O = build([("chr1", 5, 15), ("chr1", 20, 30, "+"), ("chr1", 20, 30, "-")], Genome(OTHER_INSERT),
              cols={"v": np.array([7, 8, 9])})
    U = L | O
    assert recs(U) == [("chr1", 0, 10, "."), ("chr1", 20, 30, "+"), ("chr1", 5, 15, "."), ("chr1", 20, 30, "-")]
    assert U.cols["v"].tolist() == [1, 2, 7, 9]


@pytest.mark.parametrize("case", PAIR_CASES, ids=PAIR_IDS)
def test_xor_matches_brute_force(case):
    # bug: overlapping rows kept, a shared zero-length row listed twice, other's rows first
    L, O, A, B = pair_tables(case)
    L, O = _cols_pair(L, O, A, B)
    rows, origin = bf_xor(A, B)
    X = L ^ O
    assert recs(X) == rows
    assert list(X.cols) == ["b"]
    lb, ob = L.cols["b"], O.cols["b"]
    assert X.cols["b"].tolist() == [lb[i] if side == "a" else ob[i] for side, i in origin]
    assert X.genome is L.genome


def test_xor_lists_an_identical_zero_length_row_once():
    g = Genome(INSERT)
    L = build([("chr1", 5, 5), ("chr1", 0, 3)], g)
    O = build([("chr1", 5, 5), ("chr1", 1, 2), ("chr1", 7, 9)], g)
    assert recs(L ^ O) == [("chr1", 5, 5, "."), ("chr1", 7, 9, ".")]


# ── slop / resize ────────────────────────────────────────────────────────────

SLOP_SIZES = {"chr1": 120, "chr2": 90}           # chr10 and chrX have no size


def _row_transform_case(L, rows, exp, call):
    """Run `call(L)`; expect ValueError when the oracle inverts or repeats a row."""
    if any(s > e for _, s, e, _ in exp) or len(set(exp)) < len(exp):
        with pytest.raises(ValueError):
            call(L)
        return None
    return call(L)


@pytest.mark.parametrize("n", [0, 3, 15, -2])
@pytest.mark.parametrize("rows", TABLES)
def test_slop_matches_brute_force(rows, n):
    # bug: ends not clipped at a known size (2.0.1), clipped on an unsized chromosome,
    # a negative n not checked, a collision not refused, the flag copied, filename carried
    g = Genome(INSERT, sizes=SLOP_SIZES)
    L = build(rows, g, cols={"score": np.arange(len(rows), dtype=np.int64)})
    L.filename = "x.bed"
    exp = bf_slop(rows, n, SLOP_SIZES)
    R = _row_transform_case(L, rows, exp, lambda T: T.slop(n))
    if R is None:
        return
    assert recs(R) == exp
    assert R.is_sorted == bf_is_sorted(exp)
    assert R.filename is None
    assert R.genome is g
    if len(rows):
        assert np.shares_memory(R.codes, L.codes)
        assert np.shares_memory(R.strands, L.strands)
        assert np.shares_memory(R.cols["score"], L.cols["score"])


def test_slop_collisions_and_inversions():
    g = Genome(INSERT, sizes=SLOP_SIZES)
    with pytest.raises(ValueError, match="merge"):          # share an end, both clip at 0
        build([("chr1", 2, 10), ("chr1", 5, 10)], g).slop(6)
    with pytest.raises(ValueError, match="merge"):          # share a start, both clip at the size
        build([("chr1", 100, 115), ("chr1", 100, 118)], g).slop(5)
    R = build([("chr1", 2, 10, "+"), ("chr1", 5, 10, "-")], g).slop(6)   # two strands: no collision
    assert recs(R) == [("chr1", 0, 16, "+"), ("chr1", 0, 16, "-")]
    with pytest.raises(ValueError):                         # a negative n that inverts a row
        build([("chr1", 0, 3)], g).slop(-2)
    R = build([("chr1", 0, 10), ("chr1", 1, 11)], g).slop(-4)          # moves both ends, no collision
    assert recs(R) == [("chr1", 4, 6, "."), ("chr1", 5, 7, ".")]


def test_slop_resets_the_sortedness_flag():
    # bug: the flag of a sorted table copied onto a result that clipping unsorted
    S = build([("chr1", 0, 10), ("chr1", 5, 6)]).sort()
    assert S.is_sorted
    assert S.slop(10).is_sorted is False                    # [0, 20), [0, 16)


@pytest.mark.parametrize("width", [0, 1, 10, 25])
@pytest.mark.parametrize("rows", TABLES)
def test_resize_matches_brute_force(rows, width):
    # bug: start from a float centre, end clipped on an unsized chromosome, cols or strand dropped
    g = Genome(INSERT, sizes=SLOP_SIZES)
    L = build(rows, g, cols={"score": np.arange(len(rows), dtype=np.int64)})
    L.filename = "x.bed"
    exp = bf_resize(rows, width, SLOP_SIZES)
    R = _row_transform_case(L, rows, exp, lambda T: T.resize(width))
    if R is None:
        return
    assert recs(R) == exp
    assert R.is_sorted == bf_is_sorted(exp)
    assert R.filename is None
    assert R.genome is g
    if len(rows):
        assert np.shares_memory(R.codes, L.codes)
        assert np.shares_memory(R.strands, L.strands)
        assert np.shares_memory(R.cols["score"], L.cols["score"])


def test_resize_hand_case_and_errors():
    g = Genome(INSERT, sizes=SLOP_SIZES)
    L = build([("chr1", 0, 10, "+"), ("chr1", 7, 8, "-"), ("chr1", 1, 2), ("chr1", 118, 120),
               ("chr10", 200, 202)], g)
    assert recs(L.resize(6)) == [("chr1", 2, 8, "+"), ("chr1", 4, 10, "-"), ("chr1", 0, 4, "."),
                                 ("chr1", 116, 120, "."), ("chr10", 198, 204, ".")]
    assert recs(L.resize(5)) == [("chr1", 3, 8, "+"), ("chr1", 5, 10, "-"), ("chr1", 0, 4, "."),
                                 ("chr1", 117, 120, "."), ("chr10", 199, 204, ".")]
    with pytest.raises(ValueError, match="merge"):          # same chromosome, centre and strand
        build([("chr1", 0, 10), ("chr1", 2, 8)], g).resize(4)
    R = build([("chr1", 0, 10, "+"), ("chr1", 2, 8, "-")], g).resize(4)
    assert recs(R) == [("chr1", 3, 7, "+"), ("chr1", 3, 7, "-")]
    with pytest.raises(ValueError, match="merge"):          # clipping brings two windows together
        build([("chr2", 40, 41), ("chr2", 50, 51)], g).resize(200)
    with pytest.raises(ValueError):
        build([("chr1", 0, 10)], g).resize(-1)


def test_resize_resets_the_sortedness_flag():
    S = build([("chr1", 0, 100), ("chr1", 40, 50)]).sort()
    assert S.is_sorted
    assert S.resize(20).is_sorted is False                  # [40, 60), [35, 55)


# ── nearest ──────────────────────────────────────────────────────────────────

@pytest.mark.parametrize("case", PAIR_CASES, ids=PAIR_IDS)
def test_nearest_matches_brute_force(case):
    # bug: a tie broken to the right, a zero-length row at the query start taken as an overlap,
    # a long row that starts early missed, neighbours chosen by the wrong secondary key
    L, O, A, B = pair_tables(case)
    rows, dist = L.nearest(O)
    exp_rows, exp_dist = bf_nearest(A, B)
    assert rows.dtype == np.int64 and dist.dtype == np.int64
    assert rows.tolist() == exp_rows.tolist()
    assert dist.tolist() == exp_dist.tolist()


NEAREST_CASES = [
    # (query, rows of other, (row, dist))
    (("chr1", 10, 20), [("chr1", 15, 30), ("chr1", 5, 12), ("chr1", 5, 11)], (1, 0)),   # overlaps: lowest start, lowest row
    (("chr1", 50, 60), [("chr1", 5, 6), ("chr1", 0, 100)], (1, 0)),                    # a long row that starts first
    (("chr1", 10, 20), [("chr1", 10, 10), ("chr1", 12, 13)], (1, 0)),                  # zero-length row at q.s passed over
    (("chr1", 10, 20), [("chr1", 10, 10)], (0, 0)),                                    # ... and is a left neighbour 0 bp away
    (("chr1", 10, 20), [("chr1", 0, 5), ("chr1", 25, 30)], (0, 5)),                    # tie: left wins
    (("chr1", 10, 20), [("chr1", 25, 30), ("chr1", 0, 5)], (1, 5)),
    (("chr1", 10, 20), [("chr1", 0, 4), ("chr1", 25, 30)], (1, 5)),                    # right closer
    (("chr1", 10, 20), [("chr1", 4, 8), ("chr1", 2, 8, "-"), ("chr1", 2, 8)], (1, 2)), # left: end, then start, then row
    (("chr1", 10, 20), [("chr1", 30, 40), ("chr1", 25, 50), ("chr1", 25, 26, "-")], (1, 5)),  # right: start, then row
    (("chr1", 10, 20), [("chr1", 20, 30), ("chr1", 0, 10)], (1, 0)),                   # book-ended both sides
    (("chr1", 10, 20), [("chr2", 10, 20)], (-1, -1)),                                  # nothing on the chromosome
    (("chr1", 15, 15), [("chr1", 10, 20)], (0, 0)),                                    # zero-length query inside
    (("chr1", 15, 15), [("chr1", 15, 15)], (0, 0)),
    (("chr1", 15, 15), [("chr1", 5, 9), ("chr1", 15, 25)], (1, 0)),                    # [15,25) is a right neighbour
]


@pytest.mark.parametrize("query, others, expected", NEAREST_CASES)
def test_nearest_hand_cases(query, others, expected):
    L = build([query])
    O = build(others, Genome(OTHER_INSERT))
    rows, dist = L.nearest(O)
    assert (rows.tolist(), dist.tolist()) == ([expected[0]], [expected[1]])
    assert bf_nearest(full([query]), full(others))[0].tolist() == [expected[0]]   # the oracle agrees


# ── naming check: every two-table method and every region query ─────────────

TWO_TABLE = [
    ("equals", lambda L, O: L.equals(O)),
    ("overlaps", lambda L, O: L.overlaps(O)),
    ("and", lambda L, O: L & O),
    ("overlap_any", lambda L, O: L.overlap_any(O)),
    ("overlap_pairs", lambda L, O: L.overlap_pairs(O)),
    ("difference", lambda L, O: L.difference(O)),
    ("minus", lambda L, O: L - O),
    ("count_overlaps", lambda L, O: L.count_overlaps(O)),
    ("coverage", lambda L, O: L.coverage(O)),
    ("subtract", lambda L, O: L.subtract(O)),
    ("union", lambda L, O: L.union(O)),
    ("plus", lambda L, O: L + O),
    ("or", lambda L, O: L | O),
    ("xor", lambda L, O: L ^ O),
    ("nearest", lambda L, O: L.nearest(O)),
]
TWO_IDS = [n for n, _ in TWO_TABLE]
TWO_CALLS = [c for _, c in TWO_TABLE]
METHODS = {"equals", "overlaps", "overlap_any", "overlap_pairs", "difference", "count_overlaps",
           "coverage", "subtract", "union", "nearest"}
REGION_TAKERS = {"overlaps", "and", "overlap_any", "difference", "minus"}


@pytest.mark.parametrize("theirs", [[("1", 0, 10), ("2", 5, 8)], [("MT", 0, 5), ("MT", 6, 9)]], ids=["ensembl", "MT"])
@pytest.mark.parametrize("call", TWO_CALLS, ids=TWO_IDS)
def test_two_table_calls_refuse_another_naming_style(call, theirs):
    # bug: "1" coded as a new chromosome beside "chr1" (rows silently never overlap), or the
    # name added to the shared Genome before the error
    g = Genome(INSERT)
    L = build([("chr1", 0, 10), ("chrM", 5, 8)], g)
    O = build(theirs, Genome())
    names = list(g.names)
    with pytest.raises(ValueError, match="rename_chroms"):
        call(L, O)
    assert g.names == names


@pytest.mark.parametrize("call", TWO_CALLS, ids=TWO_IDS)
def test_two_table_calls_warn_once_for_rows_on_chromosomes_self_does_not_know(call):
    # bug: no warning (rows on a chromosome missing from the sizes pass silently), one per row,
    # or the call stopped
    g = Genome(INSERT, sizes={"chr1": 100, "chr2": 100})
    L = build([("chr1", 0, 10), ("chr1", 20, 30), ("chr2", 0, 5)], g)
    O = build([("chr1", 5, 25), ("chrZ", 0, 10), ("chrZ", 20, 30)], Genome(["chrZ", "chr1"]))
    with pytest.warns(UserWarning) as rec:
        call(L, O)
    user = [w for w in rec if issubclass(w.category, UserWarning)]
    assert len(user) == 1
    assert "2" in str(user[0].message) and "chrZ" in str(user[0].message)
    with pytest.warns(UserWarning):
        assert L.count_overlaps(O).tolist() == [1, 1, 0]          # the call goes on


@pytest.mark.parametrize("call", TWO_CALLS, ids=TWO_IDS)
def test_two_table_calls_without_sizes_check_the_style_only(call):
    # bug: a warning for a chromosome a BED file merely lacks, or for tables on one Genome
    L = build([("chr1", 0, 10), ("chr2", 0, 5)], Genome(INSERT))
    O = build([("chr1", 5, 25), ("chrZ", 0, 10)], Genome(["chrZ", "chr1"]))
    g = Genome(INSERT, sizes={"chr1": 100})
    L2 = build([("chr1", 0, 10), ("chr1", 20, 30)], g)
    O2 = build([("chr1", 5, 25), ("chr5", 0, 10)], g)
    with warnings.catch_warnings():
        warnings.simplefilter("error", UserWarning)
        call(L, O)
        call(L2, O2)


@pytest.mark.parametrize("call", TWO_CALLS, ids=TWO_IDS)
def test_two_table_calls_add_the_other_names_to_self_genome(call):
    # bug: self.genome rebound or copied, so other tables sharing it miss the new name
    g = Genome(INSERT)
    L = build([("chr1", 0, 10), ("chr2", 0, 10)], g)
    before = recs(L)
    O = build([("chr1", 5, 6), ("chr7", 0, 3)], Genome(["chr7", "chr1"]))
    call(L, O)
    assert L.genome is g
    assert "chr7" in g.names
    assert recs(L) == before


def _frame():
    import pandas as pd
    return pd.DataFrame({"chrom": ["chr1"], "start": [0], "end": [10]})


@pytest.mark.parametrize("kind", ["list", "frame", "path", "tuple"])
@pytest.mark.parametrize("name, call", TWO_TABLE, ids=TWO_IDS)
def test_two_table_calls_refuse_a_non_loci_argument(name, call, kind):
    # bug: anything as_loci took still accepted (a list read as records, a path read as BED)
    if kind == "path" and name in REGION_TAKERS:
        pytest.skip("a string is a region for this call")
    x = {"list": [("chr1", 0, 10)], "frame": _frame(), "path": "peaks.bed", "tuple": ("chr1", 0, 10)}[kind]
    L = build([("chr1", 0, 10)])
    with pytest.raises(TypeError) as err:
        call(L, x)
    if name in METHODS and kind != "tuple":
        assert re.search(CONSTRUCTOR, str(err.value))


REGION_CALLS = [
    ("overlaps", lambda L, r: L.overlaps(r)),
    ("and", lambda L, r: L & r),
    ("overlap_any", lambda L, r: L.overlap_any(r)),
    ("overlap_rows", lambda L, r: L.overlap_rows(r)),
    ("difference", lambda L, r: L.difference(r)),
    ("minus", lambda L, r: L - r),
]
REGION_IDS = [n for n, _ in REGION_CALLS]


@pytest.mark.parametrize("region", [("chr1", 0, 10), ["chr1", 0, 10]], ids=["tuple", "list"])
@pytest.mark.parametrize("name, call", REGION_CALLS, ids=REGION_IDS)
def test_region_queries_refuse_a_tuple(name, call, region):
    # bug: a (chrom, start, end) tuple read as a region (decided 2026-11-21: build a Locus)
    with pytest.raises(TypeError):
        call(build([("chr1", 0, 10)]), region)


def test_overlap_rows_refuses_a_loci():
    L = build([("chr1", 0, 10)])
    with pytest.raises(TypeError):
        L.overlap_rows(build([("chr1", 0, 10)], L.genome))


@pytest.mark.parametrize("region", ["1:0-10", Locus("1", 0, 10), "M:1-2"], ids=["string", "locus", "M"])
@pytest.mark.parametrize("name, call", REGION_CALLS, ids=REGION_IDS)
def test_region_queries_refuse_another_naming_style(name, call, region):
    # bug: an Ensembl region on a UCSC table answered as an unknown chromosome (empty), silently
    g = Genome(INSERT)
    L = build([("chr1", 0, 10), ("chrM", 0, 10)], g)
    names = list(g.names)
    with pytest.raises(ValueError, match="rename_chroms"):
        call(L, region)
    assert g.names == names


# ── liftover ─────────────────────────────────────────────────────────────────

# UCSC chains (source = t side, target = q side):
#  chr1 [0, 1000) -> chrT [500, 1500); source gap [1000, 1010); chr1 [1010, 3000) -> chrT [1500, 3490)
#  chr1 [5000, 6000) -> chrU [0, 1000)
#  chr2 [0, 1000) -> chrV, minus strand: source p -> target 4999 - p
CHAIN = """\
chain 1000 chr1 10000 + 0 3000 chrT 10000 + {q0} {q1} 1
1000 10 0
1990

chain 1000 chr1 10000 + 5000 6000 chrU 5000 + 0 1000 2
1000

chain 1000 chr2 5000 + 0 1000 chrV 5000 - 0 1000 3
1000

"""
LIFT_ROWS = [("chr1", 100, 200, "+"),     # -> chrT [600, 700) +
             ("chr1", 1005, 1205, "."),   # start in the gap: walks 5 bp to 1010 -> chrT [1500, 1695)
             ("chr1", 2900, 5100, "."),   # ends on chrT and chrU: dropped
             ("chr1", 50, 50, "."),       # length 0: dropped
             ("chr9", 10, 20, "."),       # no chain: dropped
             ("chr2", 100, 200, "+"),     # -> chrV [4800, 4900) on the minus strand
             ("chr2", 300, 400, "."),     # -> chrV [4600, 4700), unstranded
             ("chr1", 3100, 3200, ".")]   # unmapped: dropped


def _chain(tmp_path, name="map.chain", q0=500):
    p = tmp_path / name
    p.write_text(CHAIN.format(q0=q0, q1=q0 + 2990))
    return str(p)


def test_liftover_maps_drops_and_keeps_source_rows(tmp_path):
    # bug: rows that fail kept, a row in a gap not walked inward, ends on two chromosomes joined,
    # other cols kept, the strand of a minus chain lost, target names added to a copied genome
    pytest.importorskip("pyliftover")
    g = Genome(["chr1", "chr2", "chr9"])
    L = build(LIFT_ROWS, g, cols={"score": np.arange(len(LIFT_ROWS), dtype=np.float64)})
    R = L.liftover(_chain(tmp_path), verbose=False)
    assert recs(R) == [("chrT", 600, 700, "+"), ("chrT", 1500, 1695, "."),
                       ("chrV", 4800, 4900, "-"), ("chrV", 4600, 4700, ".")]
    assert list(R.cols) == ["source_row"]
    assert R.cols["source_row"].dtype == np.int64
    assert R.cols["source_row"].tolist() == [0, 1, 5, 6]
    assert R.genome is g
    assert {"chrT", "chrV"} <= set(g.names)


def test_liftover_min_match_is_the_walking_budget(tmp_path):
    # bug: min_match ignored (row 1 needs 5 bp of a 200 bp row: kept at 0.95, dropped at 0.99)
    pytest.importorskip("pyliftover")
    L = build(LIFT_ROWS, Genome(["chr1", "chr2", "chr9"]))
    R = L.liftover(_chain(tmp_path), min_match=0.99, verbose=False)
    assert R.cols["source_row"].tolist() == [0, 5, 6]


def test_liftover_verbose_prints_one_info_line(tmp_path, capsys):
    pytest.importorskip("pyliftover")
    L = build(LIFT_ROWS, Genome(["chr1", "chr2", "chr9"]))
    L.liftover(_chain(tmp_path), verbose=False)
    assert capsys.readouterr().out == ""
    L.liftover(_chain(tmp_path))
    out = capsys.readouterr().out
    assert "[INFO] liftover" in out and "8" in out and "4" in out


def test_liftover_rereads_a_rewritten_chain(tmp_path):
    # bug: the cached chain kept after the file changed (the cache key holds mtime and size)
    pytest.importorskip("pyliftover")
    L = build([("chr1", 100, 200, "+")], Genome(["chr1"]))
    path = _chain(tmp_path)
    assert recs(L.liftover(path, verbose=False)) == [("chrT", 600, 700, "+")]
    _chain(tmp_path, q0=1500)
    assert recs(L.liftover(path, verbose=False)) == [("chrT", 1600, 1700, "+")]


def test_liftover_refuses_two_rows_onto_one_interval(tmp_path):
    pytest.importorskip("pyliftover")
    p = tmp_path / "two.chain"
    p.write_text("chain 1000 chr3 5000 + 0 1000 chrT 10000 + 6000 7000 4\n1000\n\n"
                 "chain 1000 chr4 5000 + 0 1000 chrT 10000 + 6000 7000 5\n1000\n\n")
    L = build([("chr3", 100, 200), ("chr4", 100, 200)], Genome(["chr3", "chr4"]))
    with pytest.raises(ValueError, match="merge"):
        L.liftover(str(p), verbose=False)


def test_liftover_needs_pyliftover(tmp_path, monkeypatch):
    import sys
    monkeypatch.setitem(sys.modules, "pyliftover", None)
    L = build([("chr1", 100, 200)], Genome(["chr1"]))
    with pytest.raises(ImportError):
        L.liftover(_chain(tmp_path, name="fresh.chain"), verbose=False)


# ── sequences / gc / to_fasta ────────────────────────────────────────────────

FA = {"chr1": "ACGTNacgtnGGCCAATTRYKMSWBDHV",     # 28 bp: 0-3 ACGT, 4 N, 5-9 acgtn, 10-17 GGCCAATT, 18-27 IUPAC
      "chr2": "GGGGCCCCAAAATTTT"}                  # 16 bp


def test_sequences_rows_strand_and_upper():
    # bug: no reverse complement on '-' rows, a complement that is not IUPAC-aware, '.' rows
    # reverse-complemented, windows not clipped at the chromosome end
    L = build([("chr1", 0, 4, "+"), ("chr1", 10, 18, "-"), ("chr1", 18, 28, "-"), ("chr1", 4, 10, "."),
               ("chr1", 3, 3, "."), ("chr1", 25, 40, ".")])
    assert L.sequences(FA) == ["ACGT", "GGCCAATT", "RYKMSWBDHV", "Nacgtn", "", "DHV"]
    assert L.sequences(FA, strand=True) == ["ACGT", "AATTGGCC", "BDHVWSKMRY", "Nacgtn", "", "DHV"]
    assert L.sequences(FA, upper=True)[3] == "NACGTN"


def test_sequences_windows_around_the_centre():
    # bug: window [center - r, center + r] (one base too many), not clipped at 0 or at the end
    L = build([("chr2", 6, 8, "-"), ("chr2", 0, 2), ("chr2", 14, 16)])
    assert L.sequences(FA, r=3) == ["CCCCAA", "GGGG", "TTTT"]
    assert L.sequences(FA, r=3, strand=True) == ["TTGGGG", "GGGG", "TTTT"]


def test_sequences_warn_once_for_rows_on_chromosomes_the_fasta_lacks():
    L = build([("chr1", 0, 4), ("chrQ", 0, 5), ("chrQ", 5, 9)])
    with pytest.warns(UserWarning) as rec:
        seqs = L.sequences(FA)
    user = [w for w in rec if issubclass(w.category, UserWarning)]
    assert len(user) == 1 and "2" in str(user[0].message)
    assert seqs == ["ACGT", "", ""]


@pytest.mark.parametrize("call", [lambda L: L.sequences(FA), lambda L: L.gc(FA),
                                  lambda L, p="unused.fa": L.to_fasta(p, FA)], ids=["sequences", "gc", "to_fasta"])
def test_fasta_reads_refuse_another_naming_style(call, tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    L = build([("1", 0, 4), ("2", 0, 4)], Genome())
    with pytest.raises(ValueError, match="rename_chroms"):
        call(L)


def test_sequences_from_a_fasta_path_match_the_mapping(tmp_path):
    # bug: the indexed reader and the in-memory source disagree (offsets, line wrapping)
    p = tmp_path / "g.fa"
    p.write_text("".join(f">{c}\n" + "".join(s[k:k + 7] + "\n" for k in range(0, len(s), 7)) for c, s in FA.items()))
    L = build([("chr1", 0, 4, "+"), ("chr1", 10, 18, "-"), ("chr1", 5, 23, "."), ("chr2", 3, 16, "-"),
               ("chr1", 25, 40, ".")])
    assert L.sequences(str(p), strand=True) == L.sequences(FA, strand=True)
    assert L.sequences(str(p), r=6) == L.sequences(FA, r=6)


def test_gc_counts_called_bases_only():
    # bug: N counted as a base, soft-masked bases ignored, 0 instead of NaN when nothing is called
    L = build([("chr1", 0, 10), ("chr1", 10, 14), ("chr1", 14, 18), ("chr1", 18, 28), ("chr1", 4, 5),
               ("chr1", 3, 3), ("chr1", 12, 20)])
    v = L.gc(FA)
    assert v.dtype == np.float64 and v.shape == (7,)
    np.testing.assert_allclose(v, [0.5, 1.0, 0.0, np.nan, np.nan, np.nan, 2 / 6])
    w = build([("chr2", 6, 8, "-"), ("chr2", 0, 2)]).gc(FA, r=3)
    np.testing.assert_allclose(w, [4 / 6, 1.0])                    # [4, 10) "CCCCAA"; [0, 4) "GGGG"


def test_gc_warns_once_and_gives_nan_for_rows_the_fasta_lacks():
    L = build([("chr1", 10, 14), ("chrQ", 0, 5), ("chrQ", 6, 8), ("chrQ", 9, 12)])
    with pytest.warns(UserWarning) as rec:
        v = L.gc(FA)
    user = [w for w in rec if issubclass(w.category, UserWarning)]
    assert len(user) == 1 and "3" in str(user[0].message)
    np.testing.assert_allclose(v, [1.0, np.nan, np.nan, np.nan])


def test_to_fasta_writes_one_wrapped_record_per_row(tmp_path):
    # bug: header not the row uid, wrapping off by one, an empty line for an empty sequence,
    # strand or upper not forwarded
    L = build([("chr1", 0, 10, "+"), ("chr1", 3, 3, "."), ("chr2", 0, 16, "-")])
    p = str(tmp_path / "out.fa")
    assert L.to_fasta(p, FA, width=4) == p
    with open(p) as fh:
        assert fh.read().splitlines() == [">chr1:0-10(+)", "ACGT", "Nacg", "tn", ">chr1:3-3(.)",
                                          ">chr2:0-16(-)", "GGGG", "CCCC", "AAAA", "TTTT"]
    L.to_fasta(p, FA, strand=True, width=8, upper=True)
    with open(p) as fh:
        assert fh.read().splitlines() == [">chr1:0-10(+)", "ACGTNACG", "TN", ">chr1:3-3(.)",
                                          ">chr2:0-16(-)", "AAAATTTT", "GGGGCCCC"]


# ── to_bigwig ────────────────────────────────────────────────────────────────

def _bw_records(path):
    import pybigtools
    bw = pybigtools.open(path)
    try:
        return dict(bw.chroms()), {c: [(int(s), int(e), float(v)) for s, e, v in bw.records(c)] for c in bw.chroms()}
    finally:
        bw.close()


def _bw_table(genome=None):
    g = Genome(INSERT, sizes={"chr1": 100, "chr2": 50}) if genome is None else genome
    return build([("chr1", 10, 20, "+"), ("chr1", 0, 10, "-"), ("chr1", 30, 40), ("chr2", 5, 6)], g,
                 cols={"v": np.array([2.0, 1.0, np.nan, 3.5])})


def test_to_bigwig_writes_kept_rows_in_start_order(tmp_path):
    # bug: NaN rows written, rows written in row order (pybigtools refuses unsorted input), the
    # header missing a size, a column name not read
    L = _bw_table()
    p = str(tmp_path / "a.bw")
    assert L.to_bigwig(p, "v") == p
    sizes, records = _bw_records(p)
    assert sizes["chr1"] == 100 and sizes["chr2"] == 50
    assert records["chr1"] == [(0, 10, 1.0), (10, 20, 2.0)]
    assert records["chr2"] == [(5, 6, 3.5)]
    q = str(tmp_path / "b.bw")
    L.to_bigwig(q, np.array([2.0, 1.0, np.nan, 3.5]), chrom_sizes={"chr1": 200, "chr2": 60})
    sizes, records = _bw_records(q)
    assert sizes["chr1"] == 200 and sizes["chr2"] == 60
    assert records["chr1"] == [(0, 10, 1.0), (10, 20, 2.0)]


def test_to_bigwig_ignores_strand_and_lets_a_nan_row_overlap(tmp_path):
    g = Genome(INSERT, sizes={"chr1": 100})
    L = build([("chr1", 0, 10, "+"), ("chr1", 5, 15, "-")], g)
    with pytest.raises(ValueError):
        L.to_bigwig(str(tmp_path / "x.bw"), np.array([1.0, 2.0]))
    with pytest.raises(ValueError):
        build([("chr1", 0, 10, "+"), ("chr1", 0, 10, "-")], g).to_bigwig(str(tmp_path / "y.bw"), np.array([1.0, 2.0]))
    p = str(tmp_path / "z.bw")
    L.to_bigwig(p, np.array([1.0, np.nan]))
    assert _bw_records(p)[1]["chr1"] == [(0, 10, 1.0)]


def test_to_bigwig_errors(tmp_path):
    p = str(tmp_path / "e.bw")
    L = _bw_table()
    with pytest.raises(KeyError):
        L.to_bigwig(p, "nope")
    with pytest.raises(ValueError):
        L.to_bigwig(p, np.array([1.0, 2.0, 3.0]))
    with pytest.raises(ValueError):                                  # no sizes given or held
        _bw_table(Genome(INSERT)).to_bigwig(p, "v")
    with pytest.raises(ValueError):                                  # a row past its chromosome
        build([("chr1", 95, 105)], Genome(INSERT, sizes={"chr1": 100})).to_bigwig(p, np.array([1.0]))
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        with pytest.raises(ValueError):                              # a chromosome without a size
            _bw_table(Genome(INSERT, sizes={"chr1": 100})).to_bigwig(p, "v")
    with pytest.raises(ValueError, match="rename_chroms"):
        L.to_bigwig(p, "v", chrom_sizes={"1": 100, "2": 50})


# ── forwarders: what page 01 itself states ──────────────────────────────────

BEDPE = "chr1\t10\t20\tchr1\t60\t70\tl1\t1\t+\t+\nchr1\t15\t18\tchr2\t5\t9\tl2\t1\t+\t+\n"
JASPAR = ">M1 TFA\n10 0 0 0\n0 10 0 0\n0 0 10 0\n0 0 0 10\n"


def _bigwig(tmp_path, chroms):
    import pybigtools
    p = str(tmp_path / "s.bw")
    w = pybigtools.open(p, "w")
    w.write({c: 1000 for c in chroms}, [(c, 0, 100, 1.0) for c in chroms])
    return p


def test_signal_runs_the_naming_check_against_the_bigwig(tmp_path):
    bw = _bigwig(tmp_path, ["chr1"])
    L = build([("1", 0, 50)], Genome())
    with pytest.raises(ValueError, match="rename_chroms"):
        L.signal(bw, n_bins=2, flank=10, workers=1, verbose=False)


def test_scan_motifs_matrix_runs_the_naming_check_against_the_fasta(tmp_path):
    m = tmp_path / "m.jaspar"
    m.write_text(JASPAR)
    L = build([("1", 20, 40)], Genome())
    with pytest.raises(ValueError, match="rename_chroms"):
        L.scan_motifs_matrix({"chr1": "ACGT" * 50}, str(m), r=10, workers=1)


def test_count_pairs_refuse_overlapping_windows(tmp_path):
    p = tmp_path / "loops.bedpe"
    p.write_text(BEDPE)
    L = build([("chr1", 0, 30), ("chr1", 20, 80)])
    with pytest.raises(ValueError):
        L.count_pairs(str(p), verbose=False)
    with pytest.raises(ValueError):
        L.count_pairs_2d(str(p), verbose=False)


def test_count_pairs_2d_takes_a_loci_as_loci_b(tmp_path):
    p = tmp_path / "loops.bedpe"
    p.write_text(BEDPE)
    L = build([("chr1", 0, 30), ("chr1", 50, 80)])
    with pytest.raises(TypeError):
        L.count_pairs_2d(str(p), loci_b=[("chr1", 0, 30)], verbose=False)
    with pytest.raises(ValueError, match="rename_chroms"):
        L.count_pairs_2d(str(p), loci_b=build([("1", 0, 30)], Genome()), verbose=False)


def test_call_se_refuses_agg(tmp_path):
    bw = _bigwig(tmp_path, ["chr1"])
    L = build([("chr1", 0, 50), ("chr1", 60, 90)])
    with pytest.raises(TypeError):
        L.call_se(bw, agg="mean", workers=1)


@pytest.mark.parametrize("shape", [(3, 4), (2, 1, 4), (3, 1)], ids=["2d-rows", "3d-wrong-rows", "2d"])
@pytest.mark.parametrize("method", ["plot_heatmap", "plot_profiles"])
def test_plots_refuse_a_cube_of_the_wrong_shape(method, shape):
    import matplotlib
    matplotlib.use("Agg")
    L = build([("chr1", 0, 50), ("chr1", 60, 90), ("chr1", 100, 120)])
    with pytest.raises(ValueError):
        getattr(L, method)(np.ones(shape))

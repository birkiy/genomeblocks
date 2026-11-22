"""Independent tests of the interval kernels (``genomeblocks._intervals``).

Every expected value comes from a brute-force oracle in this file (all pairs of
two small tables, or a literal reading of a rule) or from a hand-computed case;
the kernels under test are never their own oracle. Rows are half-open
``[start, end)``; two rows overlap when ``a.start < b.end and b.start < a.end``
on the same chromosome key; the genome axis is ``key * 2**40 + position``.
"""
from __future__ import annotations

import numpy as np
import pytest

from genomeblocks._intervals import IntervalForm, Layers, pair_plan

TOP = (1 << 40) - 1  # highest position used in the tests
MAX_KEY = (1 << 22) - 1
PLANS = ("runs on other", "runs on self", "layers of other", "layers of self",
         "two cases", "two cases, other asks")


# ── tables and forms ─────────────────────────────────────────────────────────

def table(rows):
    """``(chrom, starts, ends)`` int64 columns from ``(chrom, start, end)`` tuples."""
    a = np.array(rows, dtype=np.int64).reshape(-1, 3)
    return a[:, 0].copy(), a[:, 1].copy(), a[:, 2].copy()


def build(t, is_sorted=None):
    return IntervalForm.build(*t, is_sorted=is_sorted)


def take(t, idx):
    return tuple(col[idx] for col in t)


def axis(chrom, pos):
    return (np.asarray(chrom, dtype=np.int64) << 40) + np.asarray(pos, dtype=np.int64)


def start_order(t):
    c, s, e = t
    return np.lexsort((e, s, c))


def arrange(t, mode, rng):
    """The rows of ``t`` in start order, shuffled, or in descending start order."""
    o = start_order(t)
    if mode == "sorted":
        return take(t, o)
    if mode == "descending":
        return take(t, o[::-1])
    return take(t, rng.permutation(len(t[0])))


def random_table(rng, n, kind="any", *, nkeys=3, span=80, maxlen=25, key0=0, pos0=0):
    """``n`` random rows in random order: several keys, shared starts,
    zero-length rows and duplicates. ``kind="flat"`` gives a table with no
    nesting, ``kind="nested"`` (``n >= 2``) a nested one."""
    c = rng.integers(0, nkeys, n).astype(np.int64)
    s = rng.integers(0, span, n).astype(np.int64)
    ln = rng.integers(0, maxlen, n).astype(np.int64)
    ln[rng.random(n) < 0.2] = 0
    if kind == "flat":
        o = np.lexsort((s, c))
        c, s, ln = c[o], s[o], ln[o]
        e = np.maximum.accumulate(axis(c, s + ln)) - (c << 40) if n else s + ln
    else:
        e = s + ln
    if n >= 4:
        k = n // 5 + 1
        src = rng.integers(0, n, k)
        dst = rng.integers(0, n, k)
        c[dst], s[dst], e[dst] = c[src], s[src], e[src]
    if kind == "nested":
        c[0], s[0], e[0] = 0, 0, span + maxlen
        c[1], s[1], e[1] = 0, 1, 2
    c, s, e = c + key0, s + pos0, e + pos0
    t = take((c, s, e), rng.permutation(n))
    if kind == "nested":
        assert oracle_nested(t)
    if kind == "flat":
        assert not oracle_nested(t)
    return t


def rows_of(form, positions):
    """Row numbers of positions in start order."""
    return positions if form.order is None else form.order[positions]


# ── oracles ──────────────────────────────────────────────────────────────────

def overlap_matrix(a, b):
    (ac, as_, ae), (bc, bs, be) = a, b
    return ((ac[:, None] == bc[None, :]) & (as_[:, None] < be[None, :])
            & (bs[None, :] < ae[:, None]))


def oracle_pairs(a, b):
    i, j = np.nonzero(overlap_matrix(a, b))
    return i.astype(np.int64), j.astype(np.int64)


def oracle_count(a, b):
    return overlap_matrix(a, b).sum(axis=1).astype(np.int64)


def oracle_nested(t):
    c, s, e = t
    if len(c) < 2:
        return False
    ge = axis(c, e)[start_order(t)]
    return bool(np.any(ge[1:] < np.maximum.accumulate(ge)[:-1]))


def oracle_nearest(a, b):
    """The three rules of ``nearest``, read literally, one query row at a time."""
    (ac, as_, ae), (bc, bs, be) = a, b
    n = len(ac)
    rows = np.full(n, -1, dtype=np.int64)
    dist = np.full(n, -1, dtype=np.int64)
    idx = np.arange(len(bc), dtype=np.int64)
    for q in range(n):
        same = idx[bc == ac[q]]
        if same.size == 0:
            continue
        over = same[(bs[same] < ae[q]) & (as_[q] < be[same])]
        if over.size:
            rows[q] = over[np.lexsort((over, bs[over]))[0]]
            dist[q] = 0
            continue
        best = None
        left = same[be[same] <= as_[q]]
        if left.size:
            j = left[np.lexsort((left, bs[left], -be[left]))[0]]
            best = (as_[q] - be[j], j)
        right = same[bs[same] >= ae[q]]
        if right.size:
            j = right[np.lexsort((right, bs[right]))[0]]
            if best is None or bs[j] - ae[q] < best[0]:
                best = (bs[j] - ae[q], j)
        dist[q], rows[q] = best
    return rows, dist


def oracle_window(t, chrom, start, end):
    c, s, e = t
    return np.flatnonzero((c == chrom) & (s < end) & (start < e)).astype(np.int64)


def oracle_layers(ge, n_layers):
    """Layer rule on axis ends in start order: a layer keeps the rows that end at
    or after every earlier row left; what is left after ``n_layers`` is the rest."""
    left = np.arange(len(ge), dtype=np.int64)
    layers = []
    while left.size and len(layers) < n_layers:
        g = ge[left]
        keep = g >= np.maximum.accumulate(g)
        layers.append(left[keep])
        left = left[~keep]
    return layers, left


def sorted_axis(t):
    o = start_order(t)
    c, s, e = take(t, o)
    return axis(c, s), axis(c, e)


def assert_same(got, want, dtype=np.int64):
    got = np.asarray(got)
    assert got.dtype == dtype
    np.testing.assert_array_equal(got, want)


# ── named edge cases (each run both ways round) ──────────────────────────────

def _dolls(n=2000, lo=0, hi=4000):
    return table([(0, lo + i, hi - i) for i in range(n)])


def _points():
    zero = [(0, p, p) for p in range(0, 4001, 9)]
    one = [(0, p, p + 1) for p in range(3, 4001, 13)]
    return table(zero + one + [(0, 1999, 2001), (0, 2000, 2000)])


def _edge_cases():
    rng = np.random.default_rng(7)
    cover_other = random_table(rng, 40, nkeys=1, span=1000)
    cover_other = tuple(np.concatenate([col, extra]) for col, extra in
                        zip(cover_other, table([(0, 0, 0), (0, TOP, TOP), (0, 0, TOP)])))
    desc_a = arrange(random_table(np.random.default_rng(11), 30), "descending", rng)
    desc_b = arrange(random_table(np.random.default_rng(12), 25), "descending", rng)
    return {
        "empty x empty": (table([]), table([])),
        "empty x rows": (table([]), table([(0, 0, 10), (0, 5, 5), (1, 2, 3)])),
        "book-ended": (table([(0, 0, 10), (0, 20, 30), (0, 40, 50)]),
                       table([(0, 10, 20), (0, 30, 40), (0, 50, 60)])),
        "identical rows": (table([(0, 5, 15)] * 3), table([(0, 5, 15), (0, 5, 15), (0, 5, 5)])),
        "zero-length at same point": (table([(0, 7, 7)]), table([(0, 7, 7), (0, 7, 7)])),
        "zero-length at a start": (table([(0, 10, 20)]), table([(0, 10, 10)])),
        "zero-length at an end": (table([(0, 10, 20)]), table([(0, 20, 20)])),
        "zero-length strictly inside": (table([(0, 10, 20)]), table([(0, 15, 15)])),
        "zero-length among shared starts": (
            table([(0, 10, 10), (0, 10, 15), (0, 10, 30), (0, 10, 10), (0, 10, 12)]),
            table([(0, 10, 10), (0, 12, 12), (0, 5, 11), (0, 10, 11), (0, 15, 15), (0, 11, 11)])),
        "different chromosomes only": (table([(0, 0, 10), (0, 5, 50), (0, 20, 20)]),
                                       table([(1, 0, 10), (2, 5, 50), (1, 20, 20)])),
        "position 0 and top of range": (
            table([(0, 0, 0), (0, 0, 1), (0, TOP - 1, TOP), (0, TOP, TOP), (MAX_KEY, 0, 1),
                   (MAX_KEY, TOP - 5, TOP), (1, 0, TOP)]),
            table([(0, 0, 5), (0, TOP - 3, TOP), (1, 0, 0), (1, TOP, TOP), (MAX_KEY, 0, 0),
                   (MAX_KEY, TOP - 1, TOP), (MAX_KEY - 1, TOP - 1, TOP), (1, 7, 9)])),
        "one row covering everything": (table([(0, 0, TOP)]), cover_other),
        "all rows sharing a start": (
            table([(0, 5, 5 + i) for i in range(30)] + [(0, 5, 5)] * 2),
            table([(0, 5, 5), (0, 0, 5), (0, 5, 6), (0, 6, 6), (0, 34, 40), (0, 3, 7)])),
        "dolls x points": (_dolls(), _points()),
        "dolls x dolls": (_dolls(), _dolls(lo=1500, hi=5000)),
        "descending order": (desc_a, desc_b),
    }


EDGE = _edge_cases()
EDGE_PARAMS = [pytest.param(name, flip, id=f"{name}{' (flipped)' if flip else ''}")
               for name in EDGE for flip in (False, True)]


def edge(name, flip):
    a, b = EDGE[name]
    return (b, a) if flip else (a, b)


# ── 1. forms ─────────────────────────────────────────────────────────────────

@pytest.mark.parametrize("rows, in_order", [
    ([], True),
    ([(0, 5, 10), (0, 5, 10), (0, 7, 8), (1, 0, 3)], True),
    ([(0, 0, 10), (0, 2, 3)], True),
    ([(0, 5, 5), (0, 5, 10)], True),
    ([(0, 5, 10), (0, 5, 5)], False),
    ([(0, 5, 10), (0, 5, 8)], False),
    ([(1, 0, 3), (0, 5, 10)], False),
    ([(0, 7, 8), (0, 5, 10)], False),
])
def test_form_order_is_none_exactly_in_start_order(rows, in_order):
    t = table(rows)
    f = build(t)
    assert (f.order is None) == in_order
    if not in_order:
        assert f.order.dtype == np.int64
        np.testing.assert_array_equal(np.sort(f.order), np.arange(len(rows)))
        c, s, e = take(t, f.order)
        np.testing.assert_array_equal(np.lexsort((e, s, c)), np.arange(len(rows)))


@pytest.mark.parametrize("seed", range(6))
@pytest.mark.parametrize("where", ["low", "high"])
@pytest.mark.parametrize("is_sorted", [None, False])
def test_form_axis_columns_in_start_order(seed, where, is_sorted):
    rng = np.random.default_rng(seed)
    high = dict(key0=MAX_KEY - 3, pos0=TOP - 200) if where == "high" else {}
    t = random_table(rng, int(rng.integers(1, 60)), **high)
    f = build(t, is_sorted=is_sorted)
    gs, ge = sorted_axis(t)
    assert f.n == len(t[0])
    assert_same(f.gs, gs)
    assert_same(f.ge, ge)
    if f.order is not None:
        c, s, e = t
        assert_same(axis(c, s)[f.order], gs)
        assert_same(axis(c, e)[f.order], ge)


def test_form_is_sorted_true_is_trusted():
    t = table([(0, 50, 60), (0, 10, 20), (1, 0, 5), (0, 30, 30)])
    f = build(t, is_sorted=True)
    assert f.order is None
    assert_same(f.gs, axis(t[0], t[1]))
    assert_same(f.ge, axis(t[0], t[2]))


@pytest.mark.parametrize("rows, nested", [
    ([], False),
    ([(0, 0, 10)], False),
    ([(0, 0, 10), (0, 2, 3)], True),
    ([(0, 2, 3), (0, 0, 10)], True),
    ([(0, 0, 10), (0, 0, 10)], False),
    ([(0, 5, 5), (0, 5, 10)], False),
    ([(0, 5, 10), (0, 5, 5)], False),
    ([(0, 0, 10), (0, 5, 5)], True),
    ([(0, 0, 10), (1, 0, 3)], False),
    ([(0, 0, 10), (0, 10, 20)], False),
    ([(0, 0, 10), (0, 3, 10)], False),
])
def test_form_nested_hand(rows, nested):
    assert build(table(rows)).nested is nested


@pytest.mark.parametrize("seed", range(12))
def test_form_nested_random(seed):
    rng = np.random.default_rng(100 + seed)
    kind = ("any", "flat", "nested")[seed % 3]
    t = random_table(rng, int(rng.integers(2, 40)), kind, span=60, maxlen=8)
    assert build(t).nested is oracle_nested(t)


def test_form_empty():
    f = build(table([]))
    assert f.n == 0
    assert f.order is None
    assert f.nested is False
    assert f.gs.shape == (0,) and f.gs.dtype == np.int64
    assert f.ge.shape == (0,) and f.ge.dtype == np.int64


# ── 2. pairs ─────────────────────────────────────────────────────────────────

ORDERS = [("sorted", "sorted"), ("sorted", "shuffled"), ("shuffled", "sorted"),
          ("shuffled", "shuffled")]


def random_pair_case(seed, orders):
    rng = np.random.default_rng(seed)
    sizes = [0, 1, 2, 7, 20, 60, 170]
    tables, forms = [], []
    for mode in orders:
        n = int(rng.choice(sizes))
        kind = str(rng.choice(["any", "flat", "nested"])) if n >= 2 else "any"
        high = dict(key0=MAX_KEY - 3, pos0=TOP - 200) if seed % 5 == 0 else {}
        t = arrange(random_table(rng, n, kind, **high), mode, rng)
        flags = (True, None, False) if mode == "sorted" else (None, False)
        tables.append(t)
        forms.append(build(t, is_sorted=flags[int(rng.integers(len(flags)))]))
    return tables, forms


@pytest.mark.parametrize("orders", ORDERS, ids="-".join)
@pytest.mark.parametrize("seed", range(25))
def test_pairs_random(seed, orders):
    (a, b), (fa, fb) = random_pair_case(seed, orders)
    i, j = fa.pairs(fb)
    wi, wj = oracle_pairs(a, b)
    assert_same(i, wi)
    assert_same(j, wj)


@pytest.mark.parametrize("name, flip", EDGE_PARAMS)
def test_pairs_edge_cases(name, flip):
    a, b = edge(name, flip)
    i, j = build(a).pairs(build(b))
    wi, wj = oracle_pairs(a, b)
    assert_same(i, wi)
    assert_same(j, wj)


def test_pairs_hand():
    a = table([(0, 0, 10), (0, 10, 10), (0, 5, 5), (1, 0, 5)])
    b = table([(0, 10, 20), (0, 5, 5), (0, 0, 10), (1, 5, 6)])
    i, j = build(a).pairs(build(b))
    assert_same(i, [0, 0, 2])
    assert_same(j, [1, 2, 2])


# ── 3. pair_plan ─────────────────────────────────────────────────────────────

def flat_rows(n):
    s = np.arange(n, dtype=np.int64) * 10
    return np.zeros(n, dtype=np.int64), s, s + 5


def nested_rows(n):
    s = np.arange(n, dtype=np.int64) * 10
    e = s + 5
    e[0] = 10 * n + 10
    return np.zeros(n, dtype=np.int64), s, e


@pytest.mark.parametrize("n, a_nested, m, b_nested, plan", [
    # neither nested: runs on other 2n against runs on self 2m + (n + m)/4
    (9, False, 7, False, "runs on other"),       # 18 = 18: tie to the earlier name
    (10, False, 7, False, "runs on self"),       # 20 > 18.25
    (5, False, 100, False, "runs on other"),
    (100, False, 3, False, "runs on self"),      # 8 times, but not nested
    (0, False, 0, False, "runs on other"),
    # self nested, other not
    (6, True, 2, False, "runs on other"),        # 12 = 12 (two cases, other asks): tie
    (7, True, 2, False, "two cases, other asks"),  # 14 > 13.25
    (15, True, 2, False, "two cases, other asks"),
    (16, True, 2, False, "layers of self"),      # exactly 8 times
    (2, True, 16, False, "runs on other"),       # the bigger table is not nested
    (3, True, 0, False, "layers of self"),       # 3 >= 8 * 0
    # other nested, self not
    (5, False, 7, True, "runs on self"),         # 17 = 17 (two cases): tie
    (5, False, 8, True, "two cases"),            # 19.25 > 18
    (5, False, 39, True, "two cases"),
    (5, False, 40, True, "layers of other"),     # exactly 8 times
    (16, False, 2, True, "runs on self"),        # the bigger table is not nested
    # both nested: two cases 2n + m against 2m + n + (n + m)/4
    (5, True, 3, True, "two cases"),             # 13 = 13: tie
    (6, True, 3, True, "two cases, other asks"),  # 15 > 14.25
    (3, True, 23, True, "two cases"),
    (3, True, 24, True, "layers of other"),
    (24, True, 3, True, "layers of self"),
    (23, True, 3, True, "two cases, other asks"),
])
def test_pair_plan_rule(n, a_nested, m, b_nested, plan):
    fa = build((nested_rows if a_nested else flat_rows)(n))
    fb = build((nested_rows if b_nested else flat_rows)(m))
    assert (fa.nested, fb.nested) == (a_nested, b_nested)
    assert pair_plan(fa, fb) == plan


PLAN_TABLES = {
    "runs on other": (("nested", 30), ("flat", 30)),
    "runs on self": (("flat", 40), ("nested", 20)),
    "layers of other": (("any", 10), ("nested", 80)),
    "layers of self": (("nested", 80), ("any", 10)),
    "two cases": (("nested", 20), ("nested", 30)),
    "two cases, other asks": (("nested", 40), ("nested", 20)),
}


@pytest.mark.parametrize("orders", ORDERS, ids="-".join)
@pytest.mark.parametrize("plan", PLANS)
@pytest.mark.parametrize("seed", range(3))
def test_pairs_under_every_plan(plan, orders, seed):
    rng = np.random.default_rng(1000 * seed + PLANS.index(plan))
    tables = [arrange(random_table(rng, n, kind, nkeys=2, span=80, maxlen=30), mode, rng)
              for (kind, n), mode in zip(PLAN_TABLES[plan], orders)]
    fa, fb = (build(t) for t in tables)
    assert pair_plan(fa, fb) == plan
    i, j = fa.pairs(fb)
    wi, wj = oracle_pairs(*tables)
    assert_same(i, wi)
    assert_same(j, wj)


# ── 4. count and any ─────────────────────────────────────────────────────────

@pytest.mark.parametrize("orders", ORDERS, ids="-".join)
@pytest.mark.parametrize("seed", range(10))
def test_count_and_any_random(seed, orders):
    (a, b), (fa, fb) = random_pair_case(200 + seed, orders)
    want = oracle_count(a, b)
    assert_same(fa.count(fb), want)
    assert_same(fa.any(fb), want > 0, dtype=bool)


@pytest.mark.parametrize("name, flip", EDGE_PARAMS)
def test_count_and_any_edge_cases(name, flip):
    a, b = edge(name, flip)
    fa, fb = build(a), build(b)
    want = oracle_count(a, b)
    assert_same(fa.count(fb), want)
    assert_same(fa.any(fb), want > 0, dtype=bool)


@pytest.mark.parametrize("a, b, want", [
    ([(0, 7, 7)], [(0, 7, 7), (0, 7, 7)], [0]),
    ([(0, 10, 10)], [(0, 5, 15), (0, 10, 10), (0, 10, 12), (0, 8, 10)], [1]),
    ([(0, 10, 20), (0, 20, 20)], [(0, 20, 20), (0, 10, 10), (0, 15, 15)], [1, 0]),
])
def test_count_zero_length_hand(a, b, want):
    fa, fb = build(table(a)), build(table(b))
    assert_same(fa.count(fb), want)
    assert_same(fa.any(fb), np.array(want) > 0, dtype=bool)


# ── 5. nearest ───────────────────────────────────────────────────────────────

def test_nearest_hand():
    other = table([(0, 4, 10), (0, 0, 10), (0, 4, 10), (0, 20, 20), (0, 20, 30), (0, 20, 25),
                   (2, 1000, 1010), (0, 2, 8)])
    queries = table([
        (0, 10, 20),     # book-ended both sides: left wins the tie at 0
        (0, 12, 15),     # left closer; among ends of 10 the lowest start (row 1)
        (0, 15, 19),     # right closer; among starts of 20 the lowest row (row 3)
        (0, 14, 16),     # equal gaps: left
        (0, 20, 20),     # zero-length query: the zero-length row at 20 ends at its start
        (0, 22, 24),     # overlaps rows 4 and 5: lowest start, then lowest row
        (0, 20, 21),     # zero-length row 3 at the query start is passed over
        (2, 0, 5),       # only a right neighbour
        (1, 0, 5),       # nothing on the chromosome
        (0, 5, 6),       # overlaps rows 0, 1, 2, 7: lowest start
        (0, 9, 9),       # zero-length query inside rows 0, 1, 2
        (0, 40, 45),     # only a left neighbour
        (2, 1010, 1010),  # zero-length query book-ended to row 6
        (0, 0, 0),       # zero-length query at 0: right neighbour row 1 at 0
    ])
    rows, dist = build(queries).nearest(build(other))
    assert_same(rows, [1, 1, 3, 1, 3, 4, 4, 6, -1, 1, 1, 4, 6, 1])
    assert_same(dist, [0, 2, 1, 4, 0, 0, 0, 995, -1, 0, 0, 10, 0, 0])


@pytest.mark.parametrize("orders", ORDERS, ids="-".join)
@pytest.mark.parametrize("seed", range(10))
def test_nearest_random(seed, orders):
    (a, b), (fa, fb) = random_pair_case(300 + seed, orders)
    rows, dist = fa.nearest(fb)
    wr, wd = oracle_nearest(a, b)
    assert_same(rows, wr)
    assert_same(dist, wd)


@pytest.mark.parametrize("seed", range(6))
def test_nearest_sparse_random(seed):
    rng = np.random.default_rng(400 + seed)
    a = arrange(random_table(rng, 40, nkeys=4, span=2000, maxlen=30), "shuffled", rng)
    b = arrange(random_table(rng, 25, nkeys=3, span=2000, maxlen=30), "shuffled", rng)
    rows, dist = build(a).nearest(build(b))
    wr, wd = oracle_nearest(a, b)
    assert_same(rows, wr)
    assert_same(dist, wd)


@pytest.mark.parametrize("name, flip", EDGE_PARAMS)
def test_nearest_edge_cases(name, flip):
    a, b = edge(name, flip)
    rows, dist = build(a).nearest(build(b))
    wr, wd = oracle_nearest(a, b)
    assert_same(rows, wr)
    assert_same(dist, wd)


# ── 6. window ────────────────────────────────────────────────────────────────

@pytest.mark.parametrize("mode", ["sorted", "shuffled"])
@pytest.mark.parametrize("seed", range(6))
def test_window_random(seed, mode):
    rng = np.random.default_rng(500 + seed)
    kind = ("any", "flat", "nested")[seed % 3]
    t = arrange(random_table(rng, 80, kind, nkeys=2, span=200, maxlen=40), mode, rng)
    f = build(t)
    for width in (0, 1, 7, 50, 300):
        for start in rng.integers(0, 260, 15):
            chrom = int(rng.integers(0, 3))
            got = f.window(chrom, int(start), int(start) + width)
            assert_same(got, oracle_window(t, chrom, start, start + width))


def test_window_hand():
    t = table([(0, 0, 10), (0, 5, 5), (0, 10, 20), (1, 0, 100)])
    f = build(t)
    assert_same(f.window(0, 5, 10), [0])
    assert_same(f.window(0, 5, 5), [0])
    assert_same(f.window(0, 10, 11), [2])
    assert_same(f.window(1, 50, 60), [3])
    assert_same(f.window(0, 0, 0), np.empty(0, dtype=np.int64))
    assert_same(f.window(2, 0, 100), np.empty(0, dtype=np.int64))


def test_window_inside_one_long_row():
    rng = np.random.default_rng(600)
    short = random_table(rng, 300, nkeys=1, span=10**6, maxlen=500)
    t = arrange(tuple(np.concatenate([col, extra]) for col, extra in
                      zip(short, table([(0, 10, 10**9), (0, 5 * 10**8, 5 * 10**8)]))),
                "shuffled", rng)
    f = build(t)
    for start in (*rng.integers(11, 10**9 - 1000, 20), 5 * 10**8, 5 * 10**8 - 1):
        for width in (0, 1, 100):
            got = f.window(0, int(start), int(start) + width)
            assert_same(got, oracle_window(t, 0, start, start + width))


def test_window_deep_dolls():
    t = arrange(_dolls(), "shuffled", np.random.default_rng(601))
    f = build(t)
    for start, width in [(0, 0), (0, 1), (1999, 0), (1999, 2), (2000, 0), (3999, 1),
                         (3000, 5), (4000, 10), (1000, 0), (1500, 1000)]:
        assert_same(f.window(0, start, start + width), oracle_window(t, 0, start, start + width))


# ── 7. layers ────────────────────────────────────────────────────────────────

def layer_tables():
    rng = np.random.default_rng(700)
    out = {
        "flat": random_table(rng, 120, "flat"),
        "nested": random_table(rng, 120, "nested", span=100, maxlen=60),
        "dolls": _dolls(300),
        "dolls with points": tuple(np.concatenate(cols) for cols in zip(_dolls(300, hi=800),
                                                                     table([(0, 400, 400)] * 3))),
        "two keys": random_table(rng, 80, "nested", nkeys=2, span=50, maxlen=50),
    }
    return {name: arrange(t, "shuffled", rng) for name, t in out.items()}


LAYER_TABLES = layer_tables()


@pytest.mark.parametrize("name", LAYER_TABLES)
def test_layers_follow_the_rule(name):
    t = LAYER_TABLES[name]
    lay = build(t).layers
    gs, ge = sorted_axis(t)
    assert Layers.N_LAYERS == 4
    want, rest = oracle_layers(ge, 4)
    assert len(lay.ranks) == len(want)
    for got, w in zip(lay.ranks, want):
        assert_same(got, w)
    assert_same(lay.rest, rest)


@pytest.mark.parametrize("name", LAYER_TABLES)
def test_layers_properties(name):
    t = LAYER_TABLES[name]
    lay = build(t).layers
    gs, ge = sorted_axis(t)
    assert 1 <= len(lay.ranks) <= Layers.N_LAYERS
    assert all(r.size for r in lay.ranks)
    for r in lay.ranks:
        assert np.all(np.diff(r) > 0)
        assert np.all(np.diff(gs[r]) >= 0)
        assert np.all(np.diff(ge[r]) >= 0)

    def inside_some(inner, outer):
        hit = ((gs[outer][None, :] <= gs[inner][:, None])
               & (ge[inner][:, None] <= ge[outer][None, :]))
        return bool(np.all(np.any(hit, axis=1)))

    for outer, inner in zip(lay.ranks, lay.ranks[1:]):
        assert inside_some(inner, outer)
    if lay.rest.size:
        assert len(lay.ranks) == Layers.N_LAYERS
        assert inside_some(lay.rest, lay.ranks[-1])
    assert np.all(np.diff(lay.rest) > 0)
    together = np.sort(np.concatenate([*lay.ranks, lay.rest]))
    np.testing.assert_array_equal(together, np.arange(len(t[0])))


def test_layers_no_nesting_one_layer():
    lay = build(LAYER_TABLES["flat"]).layers
    assert len(lay.ranks) == 1
    assert lay.ranks[0].size == 120
    assert lay.rest.size == 0


def test_layers_deep_dolls_rest():
    lay = build(_dolls(300)).layers
    assert [r.tolist() for r in lay.ranks] == [[0], [1], [2], [3]]
    assert_same(lay.rest, np.arange(4, 300))


def layer_windows(rng, k=60):
    s = np.concatenate([rng.integers(0, 900, k), [0, 400, 400, 399]])
    w = np.concatenate([rng.choice([0, 1, 5, 40, 300], k), [0, 0, 1, 2]])
    c = rng.integers(0, 3, s.size)
    return axis(c, s), axis(c, s + w)


@pytest.mark.parametrize("name", LAYER_TABLES)
def test_layers_query(name):
    t = LAYER_TABLES[name]
    lay = build(t).layers
    gs, ge = sorted_axis(t)
    qs, qe = layer_windows(np.random.default_rng(800))
    for s, e in zip(qs.tolist(), qe.tolist()):
        assert_same(lay.query(s, e), np.flatnonzero((gs < e) & (s < ge)))


@pytest.mark.parametrize("name", LAYER_TABLES)
def test_layers_pairs(name):
    t = LAYER_TABLES[name]
    lay = build(t).layers
    gs, ge = sorted_axis(t)
    qs, qe = layer_windows(np.random.default_rng(801))
    qi, pos = lay.pairs(qs, qe)
    assert qi.dtype == np.int64 and pos.dtype == np.int64
    wi, wp = np.nonzero((gs[None, :] < qe[:, None]) & (qs[:, None] < ge[None, :]))
    got = np.sort(qi * len(gs) + pos)
    np.testing.assert_array_equal(got, np.sort(wi * len(gs) + wp))


def test_layers_empty_table():
    lay = build(table([])).layers
    assert lay.rest.size == 0
    assert lay.query(0, 100).size == 0
    qi, pos = lay.pairs(np.array([0, 5], dtype=np.int64), np.array([10, 5], dtype=np.int64))
    assert qi.size == 0 and pos.size == 0


# ── 8. ownership of arrays ───────────────────────────────────────────────────

def test_form_arrays_are_read_only():
    t = table([(0, 50, 60), (0, 10, 20), (1, 0, 5), (0, 10, 10)])
    f = build(t)
    for arr in (f.order, f.gs, f.ge):
        assert not arr.flags.writeable
        with pytest.raises(ValueError):
            arr[0] = 1


def test_returned_arrays_are_new_and_writable():
    a = table([(0, 0, 10), (0, 5, 15), (0, 20, 30), (0, 40, 40)])        # in start order
    b = table([(0, 25, 26), (0, 8, 12), (0, 0, 50), (1, 0, 5), (0, 3, 3)])  # not
    fa, fb = build(a), build(b)
    held = [x for f in (fa, fb) for x in (f.gs, f.ge, f.order) if x is not None]
    held += [x for f in (fa, fb) for x in (*f.layers.ranks, f.layers.rest)]
    lay = fa.layers
    q = (np.array([0, 25], dtype=np.int64), np.array([12, 45], dtype=np.int64))
    calls = {
        "pairs": lambda: fa.pairs(fb),
        "pairs flipped": lambda: fb.pairs(fa),
        "count": lambda: (fa.count(fb),),
        "any": lambda: (fa.any(fb),),
        "nearest": lambda: fa.nearest(fb),
        "window": lambda: (fa.window(0, 0, 100),),
        "window flipped": lambda: (fb.window(0, 0, 100),),
        "query": lambda: (lay.query(0, 100),),
        "layers pairs": lambda: lay.pairs(*q),
    }
    for name, call in calls.items():
        first = [x.copy() for x in call()]
        for x in call():
            assert x.flags.writeable, name
            assert not any(np.shares_memory(x, h) for h in held), name
            x[...] = 0 if x.dtype == bool else -7
        for x, y in zip(call(), first):
            np.testing.assert_array_equal(x, y, err_msg=name)

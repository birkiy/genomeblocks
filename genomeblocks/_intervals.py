"""Vectorised interval kernels on the genome axis.

Every chromosome is laid end to end on one axis (``key * STRIDE + pos``), so an
operation over the whole genome is a handful of numpy calls, with no Python
loop over chromosomes or rows. Intervals are half-open: ``[s, e)`` and
``[s2, e2)`` overlap when ``s < e2 and s2 < e``, so a zero-length row ``[p, p)``
overlaps ``[s, e)`` only when ``s < p < e``.

Pair listing, counting, ``nearest`` and single windows run on
:class:`IntervalForm`, what a table keeps for interval work: its start order,
its axis columns in that order, whether it is nested, and its :class:`Layers`.
Pairs come from the rank kernel, as runs on layers or by two cases
(:func:`pair_plan` picks the form); every form lists each pair once and never
a candidate that does not overlap.
"""
from __future__ import annotations

import numpy as np

STRIDE_BITS = 40
STRIDE = np.int64(1) << STRIDE_BITS          # > any chromosome length (1.1e12)
_I64 = np.int64


def gpos(codes, pos):
    return np.asarray(codes, np.int64) * STRIDE + np.asarray(pos, np.int64)


# ── helpers ──────────────────────────────────────────────────────────────────

def _no_pairs():
    return np.zeros(0, _I64), np.zeros(0, _I64)


def _index_dtype(*sizes):
    """int32 indices for scipy's compiled passes when every size fits, else int64."""
    return np.int32 if max(sizes) < 2**31 - 1 else _I64


def _readonly(*arrays):
    for a in arrays:
        if a is not None:
            a.flags.writeable = False


def _frozen(a):
    a.flags.writeable = False
    return a


def _by_row(x, order):
    """x given per position in start order -> per row."""
    out = np.empty_like(x)
    out[order] = x
    return out


def _runs_of(lo, cnt, dtype):
    """CSR of the runs [lo[i], lo[i] + cnt[i]): (ptr, idx), idx in ``dtype``."""
    ptr = np.zeros(len(cnt) + 1, dtype)
    np.cumsum(cnt, out=ptr[1:])
    idx = np.arange(ptr[-1], dtype=dtype)
    idx += np.repeat((lo - ptr[:-1]).astype(dtype, copy=False), cnt)
    return ptr, idx


def _rank(hay, needles, side, block=2048):
    """``np.searchsorted(hay, needles, side)`` for nearly ascending needles (a column in start order),
    block by block: each block of needles searches only the stretch of ``hay`` between its smallest
    and largest needle, which stays in cache."""
    n = len(needles)
    if n < 4 * block or len(hay) < 4 * block:
        return np.searchsorted(hay, needles, side)
    cut = np.arange(0, n, block)
    lo = np.searchsorted(hay, np.minimum.reduceat(needles, cut), "left").tolist()
    hi = np.searchsorted(hay, np.maximum.reduceat(needles, cut), "right").tolist()
    out = np.empty(n, np.intp)
    for s, l, h in zip(cut.tolist(), lo, hi):
        np.add(hay[l:h].searchsorted(needles[s:s + block], side), l, out=out[s:s + block])
    return out


def _tocsc(n_row, n_col, ptr, idx, data):
    """CSR -> CSC of an n_row x n_col pattern: one counting pass, no comparison sort; the
    indices of each output row come out ascending. (indptr, indices, data)."""
    from scipy.sparse import csr_array
    t = csr_array((data, idx, ptr), shape=(n_row, n_col)).tocsc()
    return t.indptr, t.indices, t.data


def _plus(n_row, n_col, p1, i1, x1, p2, i2, x2):
    """Merge of two CSR patterns with sorted rows and no common entry: (ptr, idx), each row ascending."""
    from scipy.sparse import csr_array
    t = csr_array((x1, i1, p1), shape=(n_row, n_col)) + csr_array((x2, i2, p2), shape=(n_row, n_col))
    return t.indptr, t.indices


def _flip(ptr, idx, n_col):
    """CSR over one table -> CSR over the other table (one counting pass)."""
    bp, bi, _ = _tocsc(len(ptr) - 1, n_col, ptr, idx, np.zeros(len(idx), np.int8))
    return bp, bi


def _expand(ptr, idx):
    """CSR -> (row, column) pairs, int64."""
    return np.repeat(np.arange(len(ptr) - 1), np.diff(ptr)), idx.astype(_I64, copy=False)


def _sorted_pairs(i, j, m):
    """(i, j) sorted by (i, j), j < m: one sort of a packed key."""
    if not len(i):
        return _no_pairs()
    bits = max((m - 1).bit_length(), 1)
    if int(i.max()).bit_length() + bits > 63:
        o = np.lexsort((j, i))
        return i[o], j[o]
    key = i << bits
    key |= j
    key.sort()
    return key >> bits, key & ((1 << bits) - 1)


def _zero_at(zs, points):
    """Number of the zero-length rows starting at ``zs`` (ascending) at each point; None when none."""
    if not len(zs):
        return None
    return np.searchsorted(zs, points, "right") - np.searchsorted(zs, points, "left")


# ── the rank kernel ──────────────────────────────────────────────────────────

def _runs(xgs, xge, ygs, yge, xo=None, wide=True):
    """y has one layer: the rows of y overlapping x are the ranks [#(y.end <= x.start), #(y.start < x.end)).

    CSR over x (over the rows of x, ``xo[k]`` the row of rank k, when ``xo`` is given), ranks of y
    ascending per row; int64 indices when ``wide``, else the narrowest that fits."""
    lo = _rank(yge, xgs, "right")
    cnt = _rank(ygs, xge, "left")
    cnt -= lo
    np.maximum(cnt, 0, out=cnt)
    if xo is not None:
        lo, cnt = _by_row(lo, xo), _by_row(cnt, xo)
    dtype = _I64 if wide else _index_dtype(len(xgs), len(ygs), int(cnt.sum()))
    return _runs_of(lo, cnt, dtype)


def _two_cases(xgs, xge, ygs, yge, xo=None, wide=True):
    """Any nesting. A pair overlaps exactly when the row that starts later starts inside the other.

    Case 1, y starts inside x: ranks [a, b) of y, after the zero-length rows of y at x.start (they
    lead their ties and do not overlap x). Case 2, x starts inside y: listed from y's side as ranks
    [c, d) of x, then regrouped by x in one counting pass. Per row of x the case-2 ranks lie below
    ``a`` and the case-1 ranks start at ``a``, so the joined row is in rank order. CSR over x (its
    rows when ``xo`` is given)."""
    n, m = len(xgs), len(ygs)
    a = _rank(ygs, xgs, "left")
    n1 = _rank(ygs, xge, "left")
    z = _zero_at(ygs[yge == ygs], xgs)
    if z is not None:
        a += z
    n1 -= a
    np.maximum(n1, 0, out=n1)
    c = np.cumsum(np.bincount(a, minlength=m + 1)[:m])         # c[j] = #(x ranks with a <= j) = #(x.start <= y.start)
    len2 = _rank(xgs, yge, "left")                               # d[j] = #(x.start < y.end)
    len2 -= c
    np.maximum(len2, 0, out=len2)
    n_1, n_2 = int(n1.sum()), int(len2.sum())
    J = _index_dtype(n, m, n_1 + n_2)
    ptr2, idx2 = _runs_of(c, len2, J)                            # case 2: x ranks, grouped by y
    if xo is not None:
        idx2 = xo[idx2].astype(J, copy=False)
        a, n1 = _by_row(a, xo), _by_row(n1, xo)
    bp, bi, bx = _tocsc(m, n, ptr2, idx2, np.ones(n_2, np.int8))
    if n_1 + n_2 >= 4 * n:                                       # long rows: one compiled merge per row
        p1, i1 = _runs_of(a, n1, J)
        cp, ci = _plus(n, m, bp, bi, bx, p1, i1, np.ones(n_1, np.int8))
        return cp, (ci.astype(_I64) if wide else ci)
    n2 = np.diff(bp).astype(_I64)                                # short rows: case 1 as runs, case 2 placed in front
    dtype = _I64 if wide else J
    ptr, idx = _runs_of(a - n2, n1 + n2, dtype)
    pos2 = np.arange(n_2)
    pos2 += np.repeat(ptr[:-1] - bp[:-1], n2)
    idx[pos2] = bi
    return ptr, idx


# ── what a table keeps ───────────────────────────────────────────────────────

def _in_start_order(gs, ge):
    """Rows by (axis start, axis end), checked in one pass over the start steps."""
    if len(gs) < 2:
        return True
    step = np.diff(gs)
    if step.min() < 0:
        return False
    tie = np.flatnonzero(step == 0)
    return not len(tie) or bool((ge[tie + 1] >= ge[tie]).all())


def _start_order(code, starts, gs, ge):
    """Positions of the rows by (chromosome, start, end, row), with the axis columns in that order:
    one sort of a packed (chromosome, start, row) key, then rows that share a start put in end
    order; np.lexsort when the key does not fit in 63 bits."""
    n = len(gs)
    sb, cb, rb = int(starts.max()).bit_length(), int(code.max()).bit_length(), (n - 1).bit_length()
    if sb + cb + rb > 63:
        order = np.lexsort((ge, gs))
        return order, gs[order], ge[order]
    order = code << sb
    order |= starts
    order <<= rb
    order |= np.arange(n)
    order.sort()
    order &= (1 << rb) - 1
    s, e = gs[order], ge[order]
    tie = np.flatnonzero(s[1:] == s[:-1])
    if len(tie) and bool((e[tie + 1] < e[tie]).any()):
        slots = np.zeros(n, bool)
        slots[tie] = slots[tie + 1] = True
        slots = np.flatnonzero(slots)
        rows = order[slots]
        rows = rows[np.lexsort((ge[rows], s[slots]))]
        order[slots] = rows
        e[slots] = ge[rows]
    return order, s, e


class IntervalForm:
    """What a table keeps for interval work.

    ``order``: the row of each position in start order (rows by chromosome, start, end, row), or
    None when the rows already are in start order. ``gs`` / ``ge``: axis starts and ends in start
    order. ``nested``: some row ends before an earlier row ends. ``layers``: built on first use, as
    are the columns the lookups read (ends in ascending order, running maximum and argmax of ends,
    starts of the zero-length rows, lowest row to the end of each start group).
    Held arrays are read-only; arrays returned by the methods are new.
    """

    __slots__ = ("n", "order", "gs", "ge", "nested", "_layers", "_ends", "_reach", "_reach_at", "_zeros",
                 "_lowest")

    def __init__(self, n, order, gs, ge, nested):
        self.n, self.order, self.gs, self.ge, self.nested = n, order, gs, ge, nested
        self._layers = self._ends = self._reach = self._reach_at = self._zeros = self._lowest = None

    @classmethod
    def build(cls, chrom, starts, ends, *, is_sorted: bool | None = None) -> "IntervalForm":
        """Form of the rows ``(chrom, starts, ends)``; ``chrom`` is an integer key per row (the
        chromosome's rank). ``is_sorted=True`` is trusted, ``None`` is checked, ``False`` sorts."""
        code = np.asarray(chrom, _I64)
        starts = np.asarray(starts, _I64)
        gs = code << STRIDE_BITS
        ge = gs + np.asarray(ends, _I64)
        gs += starts
        n, order = len(gs), None
        if is_sorted is None:
            is_sorted = _in_start_order(gs, ge)
        if not is_sorted and n > 1:
            order, gs, ge = _start_order(code, starts, gs, ge)
            if bool((order[1:] > order[:-1]).all()):
                order = None
        nested = n > 1 and bool((ge[1:] < ge[:-1]).any())
        _readonly(order, gs, ge)
        return cls(n, order, gs, ge, nested)

    def _kept(self, slot, build):
        """What the form keeps under ``slot``, built on first use."""
        value = getattr(self, slot)
        if value is None:
            value = build()
            setattr(self, slot, value)
        return value

    @property
    def layers(self) -> "Layers":
        return self._kept("_layers", lambda: Layers(self.gs, self.ge))

    @property
    def _sorted_ends(self):
        """Axis ends in ascending order: the end column itself when the table is not nested."""
        return self._kept("_ends", lambda: _frozen(np.sort(self.ge)) if self.nested else self.ge)

    @property
    def _run_max(self):
        """Running maximum of the ends in start order: the end column itself when not nested."""
        return self._kept("_reach", lambda: _frozen(np.maximum.accumulate(self.ge)) if self.nested else self.ge)

    @property
    def _run_argmax(self):
        """First position of the running maximum of the ends."""
        return self._kept("_reach_at", lambda: _frozen(running_argmax(self.ge)))

    @property
    def _zero_starts(self):
        """Axis starts of the zero-length rows, ascending."""
        return self._kept("_zeros", lambda: _frozen(self.gs[self.ge == self.gs]))

    @property
    def _group_lowest(self):
        """Lowest row from each position to the end of its group of equal starts (table not in start
        order; in start order the position itself is that row)."""
        def build():
            m = self.n
            first = np.empty(m, bool)
            first[0] = True
            np.not_equal(self.gs[1:], self.gs[:-1], out=first[1:])
            shift = np.cumsum(first)
            np.subtract(shift[-1] + 1, shift, out=shift)
            shift *= m                                           # each group below every later group
            low = np.minimum.accumulate((self.order - shift)[::-1])[::-1]
            low += shift
            return _frozen(low)
        return self._kept("_lowest", build)

    def _to_rows(self, x):
        return x if self.order is None else _by_row(x, self.order)

    def pairs(self, other: "IntervalForm"):
        """(rows of self, rows of other) of every overlapping pair, sorted by (self row, other row)."""
        n, m = self.n, other.n
        if n == 0 or m == 0:
            return _no_pairs()
        plan = pair_plan(self, other)
        if plan == "layers of other":
            blocks = other.layers._pairs(self.gs, self.ge)
            if not blocks:
                return _no_pairs()
            i, j = (np.concatenate(x) for x in zip(*blocks))
            if len(blocks) == 1 and self.order is None and other.order is None:
                return i, j
        elif plan == "layers of self":
            blocks = self.layers._pairs(other.gs, other.ge)
            if not blocks:
                return _no_pairs()
            j, i = (np.concatenate(x) for x in zip(*blocks))
        else:
            resort = other.order is not None                     # other rows: one sort of the pairs at the end
            so = None if resort else self.order                  # else self's groups are written in row order
            if plan in ("runs on other", "two cases"):
                kernel = _runs if plan == "runs on other" else _two_cases
                ptr, idx = kernel(self.gs, self.ge, other.gs, other.ge, so, wide=True)
                if not resort:
                    return _expand(ptr, idx)
                i, j = _expand(ptr, idx)
            else:                                                # other asks: CSR over other, then flipped
                kernel = _runs if plan == "runs on self" else _two_cases
                ptr, idx = kernel(other.gs, other.ge, self.gs, self.ge, None, wide=resort)
                if not resort:
                    if so is not None:
                        idx = so[idx].astype(idx.dtype, copy=False)
                    return _expand(*_flip(ptr, idx, n))
                j, i = _expand(ptr, idx)
        if self.order is not None:
            i = self.order[i]
        if other.order is not None:
            j = other.order[j]
        return _sorted_pairs(i, j, m)

    def count(self, other: "IntervalForm") -> np.ndarray:
        """Number of rows of other overlapping each row of self: #(o.start < end) - #(o.end <= start),
        plus, for a zero-length row [p, p), the zero-length rows of other at p (counted in the second
        term, not in the first)."""
        if self.n == 0 or other.n == 0:
            return np.zeros(self.n, _I64)
        cnt = _rank(other.gs, self.ge, "left")
        cnt -= _rank(other._sorted_ends, self.gs, "right")
        zero = np.flatnonzero(self.gs == self.ge)
        if len(zero):
            z = _zero_at(other._zero_starts, self.gs[zero])
            if z is not None:
                cnt[zero] += z
        return self._to_rows(cnt)

    def any(self, other: "IntervalForm") -> np.ndarray:
        """Whether each row of self overlaps a row of other: the largest end among the rows of other
        that start before the row's end passes its start (running maximum)."""
        if self.n == 0 or other.n == 0:
            return np.zeros(self.n, bool)
        k = _rank(other.gs, self.ge, "left")
        hit = other._run_max[np.maximum(k - 1, 0)] > self.gs
        hit &= k > 0
        return self._to_rows(hit)

    def nearest(self, other: "IntervalForm"):
        """(row of other, distance) per row of self.

        An overlap has distance 0: the overlapping row with the lowest start, then the lowest row.
        Else the left neighbour (largest end <= start; then lowest start, then lowest row) or the
        right one (lowest start >= end; then lowest row), the smaller gap winning and the left one a
        tie. Nothing on the chromosome: (-1, -1)."""
        n, m = self.n, other.n
        rows, dist = np.full(n, -1, _I64), np.full(n, -1, _I64)
        if n == 0 or m == 0:
            return rows, dist
        qs, qe, gs, ge = self.gs, self.ge, other.gs, other.ge
        i = _rank(other._run_max, qs, "right")                   # first position whose reach passes q.s
        k0 = _rank(gs, qs, "left")
        k1 = k0.copy()                                           # past the zero-length rows at q.s
        z = _zero_at(other._zero_starts, qs)
        if z is not None:
            k1 += z
        k2 = _rank(gs, qe, "left")                               # first start at or after q.e
        # rows sharing a start: in start order the lowest position is the lowest row
        lowest = None if other.order is None else other._group_lowest
        # overlaps: a row starting before q.s that reaches past it, else the first one starting inside q
        inside = i < k0
        ov = inside | (k1 < k2)
        pos = np.where(inside, i, k1)[ov]
        rows[ov] = pos if lowest is None else lowest[pos]
        dist[ov] = 0
        # neighbours: positions [0, k1) all end at or before q.s; the first position of their largest end
        # has the lowest start, then the lowest row
        q = np.flatnonzero(~ov)
        if len(q):
            base = (qs[q] >> STRIDE_BITS) << STRIDE_BITS
            kl, kr = k1[q] - 1, k2[q]
            left = other._run_argmax[np.maximum(kl, 0)]
            has_l = (kl >= 0) & (ge[left] >= base)
            right = np.minimum(kr, m - 1)
            has_r = (kr < m) & (gs[right] < base + STRIDE)
            dl = qs[q] - ge[left]
            dr = gs[right] - qe[q]
            use_l = has_l & (~has_r | (dl <= dr))
            use_r = has_r & ~use_l
            if other.order is not None:
                left, right = other.order[left], lowest[right]
            rows[q[use_l]], dist[q[use_l]] = left[use_l], dl[use_l]
            rows[q[use_r]], dist[q[use_r]] = right[use_r], dr[use_r]
        return self._to_rows(rows), self._to_rows(dist)

    def window(self, chrom: int, start: int, end: int) -> np.ndarray:
        """Rows overlapping one region, ascending (read from the layers)."""
        base = int(chrom) << STRIDE_BITS
        hits = self.layers._hits(base + int(start), base + int(end))
        if not hits:
            return np.zeros(0, _I64)
        if self.order is None:
            return hits[0].copy() if len(hits) == 1 else np.sort(np.concatenate(hits))
        out = self.order[hits[0] if len(hits) == 1 else np.concatenate(hits)]
        out.sort()
        return out

    def contains(self, points) -> np.ndarray:
        """Whether each axis point lies in a row of the table (``start <= point < end``): one bool per
        point, in the order given (running maximum, as :meth:`any`)."""
        points = np.asarray(points, _I64)
        if self.n == 0 or not len(points):
            return np.zeros(len(points), bool)
        k = _rank(self.gs, points, "right")
        hit = self._run_max[np.maximum(k - 1, 0)] > points
        hit &= k > 0
        return hit

    def merged(self):
        """Merged blocks in start order: (axis starts, axis ends, row). Overlapping and book-ended rows
        fuse; ``row`` is the lowest row among the rows that share the block's lowest start."""
        if self.n == 0:
            return np.zeros(0, _I64), np.zeros(0, _I64), np.zeros(0, _I64)
        reach = self._run_max
        new = np.empty(self.n, bool)
        new[0] = True
        np.greater(self.gs[1:], reach[:-1], out=new[1:])
        first = np.flatnonzero(new)
        last = np.append(first[1:], self.n) - 1
        row = first if self.order is None else self._group_lowest[first]
        return self.gs[first], reach[last], row

    def in_start_order(self) -> "IntervalForm":
        """The form of the same rows once they are put in start order: it shares the axis columns and
        whatever is already built from them."""
        if self.order is None:
            return self
        out = IntervalForm(self.n, None, self.gs, self.ge, self.nested)
        out._layers, out._ends, out._reach, out._reach_at, out._zeros = (
            self._layers, self._ends, self._reach, self._reach_at, self._zeros)
        return out

    def on_keys(self, new_key) -> "IntervalForm":
        """The same rows with their chromosome keys replaced: ``new_key[k]`` takes the place of key
        ``k``. The keys must keep their order, so start order, nesting and the rows of each layer
        stay as they are and only the axis positions move."""
        old = self.gs >> STRIDE_BITS
        delta = np.asarray(new_key, _I64)[old]
        delta -= old
        if not delta.any():
            return self
        delta <<= STRIDE_BITS
        gs, ge = self.gs + delta, self.ge + delta
        _readonly(gs, ge)
        return IntervalForm(self.n, self.order, gs, ge, self.nested)


def pair_plan(a: IntervalForm, b: IntervalForm) -> str:
    """The form ``a.pairs(b)`` takes.

    A nested table with at least 8 times the rows of the other is read by its layers, the smaller
    table asking. Otherwise the cheapest form that applies, counted in bisected values (n = a.n,
    m = b.n; (n + m) / 4 for the counting pass that puts pairs listed from b's side back in a's
    order); ties go to the earlier form."""
    n, m = a.n, b.n
    if b.nested and m >= 8 * n:
        return "layers of other"
    if a.nested and n >= 8 * m:
        return "layers of self"
    plans = (("runs on other", 8 * n, not b.nested),             # costs times 4
             ("runs on self", 8 * m + n + m, not a.nested),
             ("two cases", 8 * n + 4 * m, True),
             ("two cases, other asks", 8 * m + 4 * n + n + m, True))
    best = min((cost, k) for k, (_, cost, ok) in enumerate(plans) if ok)
    return plans[best[1]][0]


class Layers:
    """The kept layers of one table, as positions in its start order.

    Layer 0 holds the rows that end at or after every earlier row; layer 1 is the same rule on the
    rows left; and so on for ``N_LAYERS`` layers; ``rest`` holds the rows nested deeper. Inside a
    layer starts and ends both ascend, so the rows overlapping [s, e) are one run,
    [#(ends <= s), #(starts < e)); every row of layer k + 1 lies inside a row of layer k, so a
    lookup stops at the first layer with no hit. ``rest`` is scanned from the first row whose
    running maximum of ends passes s, with a filter."""

    N_LAYERS = 4
    __slots__ = ("ranks", "rest", "_cols", "_rest")

    def __init__(self, gs, ge):
        self.ranks, self._cols = [], []
        pos, s, e = np.arange(len(gs)), gs, ge
        while len(pos) and len(self.ranks) < self.N_LAYERS:
            top = np.empty(len(e), bool)
            top[0] = True
            np.greater_equal(e[1:], np.maximum.accumulate(e[:-1]), out=top[1:])
            if top.all():
                self.ranks.append(pos)
                self._cols.append((s, e))
                pos = pos[:0]
                break
            self.ranks.append(pos[top])
            self._cols.append((s[top], e[top]))
            keep = ~top
            pos, s, e = pos[keep], s[keep], e[keep]
        self.rest = pos
        self._rest = (s, e, np.maximum.accumulate(e)) if len(pos) else None
        _readonly(self.rest, *self.ranks, *(x for cols in self._cols for x in cols),
                  *(self._rest or ()))

    def _hits(self, s, e):
        """Positions overlapping [s, e), one array per block that answers."""
        out = []
        for rank, (S, E) in zip(self.ranks, self._cols):
            lo, hi = E.searchsorted(s, "right"), S.searchsorted(e, "left")
            if hi <= lo:
                return out
            out.append(rank[lo:hi])
        if self._rest is not None:
            S, E, reach = self._rest
            lo, hi = reach.searchsorted(s, "right"), S.searchsorted(e, "left")
            if hi > lo:
                k = np.flatnonzero(E[lo:hi] > s)
                if len(k):
                    out.append(self.rest[k + lo])
        return out

    def query(self, s: int, e: int) -> np.ndarray:
        """Positions in start order overlapping the axis window [s, e), ascending."""
        hits = self._hits(s, e)
        if not hits:
            return np.zeros(0, _I64)
        return hits[0].copy() if len(hits) == 1 else np.sort(np.concatenate(hits))

    def _pairs(self, qs, qe):
        """(index into qs, position) per block that answers; in a block, by (index, position).
        A window drops out at its first layer with no hit."""
        act = np.arange(len(qs))
        out = []
        blocks = [(rank, S, E, E) for rank, (S, E) in zip(self.ranks, self._cols)]
        if self._rest is not None:
            blocks.append((self.rest, *self._rest))
        for b, (rank, S, E, reach) in enumerate(blocks):
            lo = np.searchsorted(reach, qs, "right")
            cnt = np.searchsorted(S, qe, "left")
            cnt -= lo
            hit = cnt > 0
            if not hit.all():
                if not hit.any():
                    break
                act, qs, qe, lo, cnt = act[hit], qs[hit], qe[hit], lo[hit], cnt[hit]
            ptr, idx = _runs_of(lo, cnt, _I64)
            q = np.repeat(act, cnt)
            if b == len(self.ranks):                             # the remainder: filter
                ok = E[idx] > np.repeat(qs, cnt)
                q, idx = q[ok], idx[ok]
            out.append((q, rank[idx]))
        return out

    def pairs(self, qs, qe):
        """(index into qs, position in start order) of every overlap of many axis windows; order unspecified."""
        blocks = self._pairs(np.asarray(qs, _I64), np.asarray(qe, _I64))
        if not blocks:
            return _no_pairs()
        return tuple(np.concatenate(x) for x in zip(*blocks))


# ── kernels on raw columns ───────────────────────────────────────────────────

def merge(codes, starts, ends):
    """bedtools-merge semantics: overlapping or book-ended intervals fuse.

    Returns (codes, starts, ends, first) where ``first`` is the input index of
    the first interval (in sorted order) of each merged block.
    """
    if len(starts) == 0:
        z = np.zeros(0, np.int64)
        return z, z, z, z
    gs, ge = gpos(codes, starts), gpos(codes, ends)
    o = np.argsort(gs, kind="stable")
    gs, ge = gs[o], ge[o]
    run_end = np.maximum.accumulate(ge)
    new = np.empty(len(gs), bool)
    new[0] = True
    new[1:] = gs[1:] > run_end[:-1]
    first = np.flatnonzero(new)
    last = np.append(first[1:], len(gs)) - 1
    c = np.asarray(codes)[o][first]
    return c, gs[first] - c * STRIDE, run_end[last] - c * STRIDE, o[first]


def _merged_axis(codes, starts, ends):
    """Merged reference blocks on the genome axis: (block starts, block ends,
    cumulative covered bases before each block). Zero-length intervals cover no
    base, so they are left out (they would otherwise split a piece or a gap)."""
    c, s, e, _ = merge(*_nonempty(codes, starts, ends))
    bs, be = gpos(c, s), gpos(c, e)
    cum = np.concatenate([[0], np.cumsum(be - bs)])
    return bs, be, cum


def covered_bases(qc, qs, qe, rc, rs, re_):
    """bases[i] = bases of query i covered by the reference set (overlapping
    references counted once: bedtools coverage's covered-bases column)."""
    if len(rs) == 0 or len(qs) == 0:
        return np.zeros(len(qs), np.int64)
    bs, be, cum = _merged_axis(rc, rs, re_)
    a, b = gpos(qc, qs), gpos(qc, qe)
    j0 = np.searchsorted(be, a, side="right")             # first block ending after a
    j1 = np.searchsorted(bs, b, side="left")              # first block starting at or after b
    n = j1 - j0
    out = cum[np.maximum(j1, j0)] - cum[j0]
    has = n > 0
    out[has] -= np.maximum(a[has] - bs[j0[has]], 0)        # clip the first block at a
    out[has] -= np.maximum(be[j1[has] - 1] - b[has], 0)    # and the last at b
    return np.maximum(out, 0).astype(np.int64)


def subtract(qc, qs, qe, rc, rs, re_):
    """bedtools subtract: the parts of each query interval no reference covers.

    Returns (row, starts, ends): one row per surviving piece, ``row`` the query
    row it came from, pieces in query order and left to right.
    """
    if len(qs) == 0:
        z = np.zeros(0, np.int64)
        return z, z, z
    qs, qe = np.asarray(qs, np.int64), np.asarray(qe, np.int64)
    if len(rs) == 0:
        return np.arange(len(qs)), qs.copy(), qe.copy()
    bs, be, _ = _merged_axis(rc, rs, re_)
    off = np.asarray(qc, np.int64) * STRIDE
    a, b = off + qs, off + qe
    j0 = np.searchsorted(be, a, side="right")
    j1 = np.searchsorted(bs, b, side="left")
    n = np.maximum(j1 - j0, 0)                              # blocks inside each query; n + 1 candidate pieces
    row = np.repeat(np.arange(len(qs)), n + 1)
    k = np.arange(len(row)) - np.repeat(np.cumsum(n + 1) - (n + 1), n + 1)
    j = j0[row] + k
    ps = np.where(k == 0, a[row], be[np.minimum(j - 1, len(be) - 1)])
    pe = np.where(k == n[row], b[row], bs[np.minimum(j, len(bs) - 1)])
    ps, pe = np.maximum(ps, a[row]), np.minimum(pe, b[row])
    keep = pe > ps
    row, ps, pe = row[keep], ps[keep], pe[keep]
    return row, ps - off[row], pe - off[row]


def _nonempty(codes, starts, ends):
    codes, starts, ends = (np.asarray(x, np.int64) for x in (codes, starts, ends))
    keep = ends > starts
    return codes[keep], starts[keep], ends[keep]


def complement(codes, starts, ends, sizes):
    """bedtools complement: the gaps between merged intervals within each
    chromosome ``[0, size)``; ``sizes`` holds one length per genome code (a
    chromosome with no interval is one whole gap, a code with size < 0 is left
    out). Returns (codes, starts, ends) in (code, start) order.

    The merged blocks are already in that order, and the gap ending at each
    block comes right before it, so only each chromosome's closing gap (and the
    chromosomes with no block) are inserted — no sort of the gaps."""
    sizes = np.asarray(sizes, np.int64)
    c, s, e = _nonempty(codes, starts, ends)
    if len(c):
        c, s, e, _ = merge(c, s, e)
    first = np.r_[True, c[1:] != c[:-1]] if len(c) else np.zeros(0, bool)
    gs = np.where(first, 0, np.r_[0, e[:-1]]) if len(c) else np.zeros(0, np.int64)
    gc, ge = c.astype(np.int64), np.minimum(s, sizes[c]) if len(c) else np.zeros(0, np.int64)
    # each chromosome's closing gap goes after its last block's gap
    last = np.flatnonzero(np.r_[c[1:] != c[:-1], True]) if len(c) else np.zeros(0, np.int64)
    at = last + 1
    tc = gc[last]
    gc = np.insert(gc, at, tc)
    gs = np.insert(gs, at, e[last])
    ge = np.insert(ge, at, sizes[tc])
    # chromosomes with a size and no block: one whole gap, at their place in code order
    known = np.flatnonzero(sizes >= 0)
    empty = np.setdiff1d(known, np.unique(c))
    if len(empty):
        at = np.searchsorted(gc, empty, side="left")
        gc, gs, ge = np.insert(gc, at, empty), np.insert(gs, at, 0), np.insert(ge, at, sizes[empty])
    keep = (ge > gs) & (sizes[gc] >= 0)
    return gc[keep], gs[keep], ge[keep]


def running_argmax(a: np.ndarray) -> np.ndarray:
    """idx[i] = argmax(a[:i+1]) (first index of the running maximum)."""
    if len(a) == 0:
        return np.zeros(0, np.int64)
    run = np.maximum.accumulate(a)
    is_new = np.r_[True, a[1:] > run[:-1]]
    idx = np.where(is_new, np.arange(len(a)), 0)
    return np.maximum.accumulate(idx)

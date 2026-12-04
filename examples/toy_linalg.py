"""Toy genomic linear algebra, built from scratch (numpy + the stdlib only).

Run:  python examples/toy_linalg.py

Four layers, each one using only the layer below it:

    1. flat axis   (chrom, pos)  ->  one integer                OFFSET
    2. Loci        columns: chrom / start / end / name          class Loci
    3. overlap     Loci x Loci   ->  sparse 0/1 matrix           overlap()   <- the ONLY genomic op
    4. Rel         sparse matrix with a Loci on each axis        class Rel
       Pairs       loops = a diagonal Rel (rows: near end, cols: far end)

The one rule that makes `@` work:

    X @ Y  =  X  .  overlap(X.cols, Y.rows)  .  Y

and the set operations fall out of it:

    A & B  =  A[ (A @ B).any(axis=1) ]
    A - B  =  A[ ~(A @ B).any(axis=1) ]
"""
from __future__ import annotations

from bisect import bisect_left, bisect_right
from collections import defaultdict

import numpy as np

# ─────────────────────────────────────────────────────────────────────────────
# 1. THE FLAT AXIS
#    Lay chromosomes end to end, so (chrom, pos) becomes one integer.
#
#      chr1 |0 ......... 1000|               chr2 |0 ......... 1000|
#      flat |0 ......... 1000|1000 ........................... 2000|
#
#    flat = OFFSET[chrom] + pos.  Two intervals on different chromosomes can
#    never overlap on this axis (as long as they stay inside their chromosome).
# ─────────────────────────────────────────────────────────────────────────────
GENOME = {"chr1": 1000, "chr2": 1000}

OFFSET: dict = {}
_at = 0
for _chrom, _size in GENOME.items():
    OFFSET[_chrom] = _at
    _at += _size


# ─────────────────────────────────────────────────────────────────────────────
# 2. LOCI: columnar intervals. Row k = (chrom[k], start[k], end[k]), half-open.
# ─────────────────────────────────────────────────────────────────────────────
class Loci:
    def __init__(self, chrom, start, end, name=None):
        self.chrom = np.asarray(chrom, dtype=object)
        self.start = np.asarray(start, dtype=np.int64)
        self.end = np.asarray(end, dtype=np.int64)
        if name is None:
            name = [f"{c}:{s}-{e}" for c, s, e in zip(self.chrom, self.start, self.end)]
        self.name = np.asarray(name, dtype=object)

    @classmethod
    def from_rows(cls, rows):
        """rows = [(chrom, start, end, name), ...]"""
        chrom, start, end, name = zip(*rows)
        return cls(chrom, start, end, name)

    def __len__(self):
        return len(self.start)

    # -- flat coordinates (layer 1) --
    @property
    def fstart(self):
        return np.array([OFFSET[c] for c in self.chrom], np.int64) + self.start

    @property
    def fend(self):
        return np.array([OFFSET[c] for c in self.chrom], np.int64) + self.end

    # -- row selection: an int index array or a bool mask -> a smaller Loci --
    def __getitem__(self, idx):
        return Loci(self.chrom[idx], self.start[idx], self.end[idx], self.name[idx])

    # -- stack rows: self on top, other below --
    def __add__(self, other):
        return Loci(np.concatenate([self.chrom, other.chrom]),
                    np.concatenate([self.start, other.start]),
                    np.concatenate([self.end, other.end]),
                    np.concatenate([self.name, other.name]))

    # -- algebra --
    def __matmul__(self, other):
        return matmul(self, other)

    def __and__(self, other):          # rows of self that touch other
        return self[(self @ other).any(axis=1)]

    def __sub__(self, other):          # rows of self that touch nothing in other
        return self[~(self @ other).any(axis=1)]

    def __repr__(self):
        lines = [f"Loci ({len(self)} rows)", f"  {'name':<8}{'chrom':<7}{'start':>6}{'end':>6}"]
        for n, c, s, e in zip(self.name, self.chrom, self.start, self.end):
            lines.append(f"  {n:<8}{c:<7}{s:>6}{e:>6}")
        return "\n".join(lines)


# ─────────────────────────────────────────────────────────────────────────────
# 3. OVERLAP BY BISECT: the only genomic operation.
#
#    Sort B by start once. A query [qs, qe) can only overlap a B interval that
#      - starts before qe                  -> hi = bisect_left (starts, qe)
#      - starts after qs - maxlen          -> lo = bisect_right(starts, qs - maxlen)
#        (anything earlier ends before qs, even the longest B)
#
#      B starts (sorted):   s0   s1   s2   s3   s4   s5   s6
#                                 ^lo             ^hi
#      candidates = B[lo:hi]  ->  keep the ones with end > qs
# ─────────────────────────────────────────────────────────────────────────────
def overlap(A: Loci, B: Loci) -> "Rel":
    """O[i, j] = 1 if A[i] overlaps B[j]."""
    order = np.argsort(B.fstart, kind="stable")
    starts = B.fstart[order].tolist()
    ends = B.fend[order]
    maxlen = int((B.end - B.start).max()) if len(B) else 0

    I, J = [], []
    for i, (qs, qe) in enumerate(zip(A.fstart, A.fend)):
        lo = bisect_right(starts, qs - maxlen)
        hi = bisect_left(starts, qe)
        for k in range(lo, hi):
            if ends[k] > qs:
                I.append(i)
                J.append(int(order[k]))
    return Rel(I, J, [1.0] * len(I), rows=A, cols=B)


# ─────────────────────────────────────────────────────────────────────────────
# 4. REL: a sparse matrix whose rows are one Loci and columns another.
#    Stored as triplets: value v[k] sits at (row i[k], col j[k]).
#    Repeated (i, j) are summed when the Rel is built.
# ─────────────────────────────────────────────────────────────────────────────
class Rel:
    def __init__(self, i, j, v, rows: Loci, cols: Loci):
        acc = defaultdict(float)
        for a, b, x in zip(i, j, v):
            acc[(int(a), int(b))] += float(x)
        keys = sorted(acc)
        self.i = np.array([a for a, _ in keys], np.int64)
        self.j = np.array([b for _, b in keys], np.int64)
        self.v = np.array([acc[k] for k in keys], float)
        self.rows, self.cols = rows, cols

    # -- the basic matrices --
    @classmethod
    def identity(cls, L: Loci) -> "Rel":           # I: row k -> row k
        n = len(L)
        return cls(range(n), range(n), [1.0] * n, rows=L, cols=L)

    @classmethod
    def diag(cls, w, rows: Loci, cols: Loci) -> "Rel":   # weights on the diagonal
        n = len(w)
        return cls(range(n), range(n), w, rows=rows, cols=cols)

    @property
    def shape(self):
        return len(self.rows), len(self.cols)

    # -- the basic operations --
    @property
    def T(self) -> "Rel":                          # transpose: swap the axes
        return Rel(self.j, self.i, self.v, rows=self.cols, cols=self.rows)

    def sum(self, axis):                           # reduce -> a vector
        if axis == 1:
            return np.bincount(self.i, weights=self.v, minlength=len(self.rows))
        return np.bincount(self.j, weights=self.v, minlength=len(self.cols))

    def any(self, axis):                           # reduce -> a mask
        mask = np.zeros(len(self.rows) if axis == 1 else len(self.cols), bool)
        mask[self.i if axis == 1 else self.j] = True
        return mask

    def sources(self) -> Loci:                     # rows that hit something
        return self.rows[self.any(axis=1)]

    def targets(self) -> Loci:                     # columns that get hit
        return self.cols[self.any(axis=0)]

    def dense(self):
        M = np.zeros(self.shape)
        M[self.i, self.j] = self.v
        return M

    def __matmul__(self, other):
        return matmul(self, other)

    def show(self, drop_empty=False):
        M, r, c = self.dense(), np.arange(self.shape[0]), np.arange(self.shape[1])
        if drop_empty:
            r, c = r[self.any(axis=1)], c[self.any(axis=0)]
        w = max([8] + [len(str(n)) + 2 for n in self.cols.name[c]])
        out = [f"Rel {self.shape[0]}x{self.shape[1]}" + ("  (empty rows/cols hidden)" if drop_empty else ""),
               " " * 8 + "".join(f"{n:>{w}}" for n in self.cols.name[c])]
        for a in r:
            out.append(f"{self.rows.name[a]:<8}" + "".join(f"{M[a, b]:>{w}g}" for b in c))
        return "\n".join(out)

    __repr__ = show


# ─────────────────────────────────────────────────────────────────────────────
#    Plain sparse matrix product. X's columns and Y's rows are the SAME axis.
#
#        (X Y)[i, j] = sum over k of  X[i, k] * Y[k, j]
#
#    Group Y's entries by their row k; every X entry (i, k) then meets every
#    Y entry (k, j). Rel() sums the repeated (i, j): that is the "sum over k".
# ─────────────────────────────────────────────────────────────────────────────
def _mm(X: Rel, Y: Rel) -> Rel:
    assert len(X.cols) == len(Y.rows), "inner axes must match"
    by_k = defaultdict(list)
    for k, j, u in zip(Y.i, Y.j, Y.v):
        by_k[k].append((j, u))
    I, J, V = [], [], []
    for i, k, x in zip(X.i, X.j, X.v):
        for j, u in by_k[k]:
            I.append(i)
            J.append(j)
            V.append(x * u)
    return Rel(I, J, V, rows=X.rows, cols=Y.cols)


# ─────────────────────────────────────────────────────────────────────────────
# PAIRS (loops): edge k joins a1[k] and a2[k] with weight w[k].
#
#    A loop has no direction, so list every anchor twice ("doubling trick"):
#
#        near = a1 + a2      row k    : one end of a loop
#        far  = a2 + a1      column k : the OTHER end of that same loop
#
#    loops = diag(w, w) with rows = near, cols = far.
#    Multiplying through it means "jump to the other end of the loop".
# ─────────────────────────────────────────────────────────────────────────────
class Pairs:
    def __init__(self, a1: Loci, a2: Loci, weight=None, use_weight=False):
        assert len(a1) == len(a2)
        self.a1, self.a2 = a1, a2
        self.weight = np.ones(len(a1)) if weight is None else np.asarray(weight, float)
        self.use_weight = use_weight

    @classmethod
    def from_rows(cls, rows):
        """rows = [((chrom, start, end), (chrom, start, end), name, weight), ...]"""
        a1 = Loci.from_rows([(*x, f"{n}.a1") for x, _, n, _ in rows])
        a2 = Loci.from_rows([(*y, f"{n}.a2") for _, y, n, _ in rows])
        return cls(a1, a2, [w for *_, w in rows])

    def __len__(self):
        return len(self.a1)

    @property
    def w(self) -> "Pairs":            # `loops.w`: same loops, but @ uses the weights
        return Pairs(self.a1, self.a2, self.weight, use_weight=True)

    def rel(self) -> Rel:
        w = self.weight if self.use_weight else np.ones(len(self))
        return Rel.diag(np.concatenate([w, w]), rows=self.a1 + self.a2, cols=self.a2 + self.a1)

    def __matmul__(self, other):
        return matmul(self, other)


# ─────────────────────────────────────────────────────────────────────────────
# THE ONE RULE:   X @ Y  =  X  .  overlap(X.cols, Y.rows)  .  Y
#
#    A Loci is promoted to its identity matrix, a Pairs to its diagonal.
#    Overlap is the "glue" wherever two genomic axes meet.
# ─────────────────────────────────────────────────────────────────────────────
def as_rel(x) -> Rel:
    if isinstance(x, Rel):
        return x
    if isinstance(x, Loci):
        return Rel.identity(x)
    if isinstance(x, Pairs):
        return x.rel()
    raise TypeError(f"cannot use {type(x).__name__} in @")


def matmul(x, y) -> Rel:
    X, Y = as_rel(x), as_rel(y)
    return _mm(_mm(X, overlap(X.cols, Y.rows)), Y)


# ─────────────────────────────────────────────────────────────────────────────
# DEMO
#
#   chr1   geneA       ar1(cre2)       geneB          ar2(cre3)
#          100-120     302-308         500-520        805-812
#             \_______L1 (w5)_/  \__L5 (w4)__/  \____L2 (w3)___/
#                              \_________L3 (w1)______________/
#
#   chr2   geneC(cre4)                  ar3(cre5)
#          100-120                      600-605
#             \___________L4 (w2)_________/
# ─────────────────────────────────────────────────────────────────────────────
if __name__ == "__main__":
    promoter = Loci.from_rows([
        ("chr1", 100, 120, "geneA"),
        ("chr1", 500, 520, "geneB"),
        ("chr2", 100, 120, "geneC"),
    ])
    cre = Loci.from_rows([
        ("chr1", 105, 115, "cre1"),
        ("chr1", 300, 310, "cre2"),
        ("chr1", 800, 810, "cre3"),
        ("chr2", 110, 130, "cre4"),
        ("chr2", 600, 610, "cre5"),
    ])
    ar = Loci.from_rows([
        ("chr1", 302, 308, "ar1"),
        ("chr1", 805, 812, "ar2"),
        ("chr2", 600, 605, "ar3"),
    ])
    loops = Pairs.from_rows([
        # anchor 1            anchor 2             name  weight
        (("chr1", 95, 125),  ("chr1", 295, 315), "L1", 5),   # geneA - ar1
        (("chr1", 495, 525), ("chr1", 795, 815), "L2", 3),   # geneB - ar2
        (("chr1", 295, 315), ("chr1", 795, 815), "L3", 1),   # ar1   - ar2 (enhancer-enhancer)
        (("chr2", 590, 620), ("chr2", 95, 125),  "L4", 2),   # ar3   - geneC (written backwards on purpose)
        (("chr1", 495, 525), ("chr1", 295, 315), "L5", 4),   # geneB - ar1
    ])

    def title(s):
        print(f"\n{'─' * 60}\n{s}\n{'─' * 60}")

    title("1) cre @ promoter   -> the overlap matrix (5 cre x 3 promoters)")
    print(cre @ promoter)

    title("2) cre & promoter   -> = cre[(cre @ promoter).any(axis=1)]")
    print(cre & promoter)

    title("3) ar @ loops       -> ar x (far ends); only hit columns shown")
    print((ar @ loops).show(drop_empty=True))
    print("\n(ar @ loops).targets()   -> the other ends, as a Loci")
    print((ar @ loops).targets())

    title("4) promoter @ loops @ ar     -> NUMBER of loops joining each pair")
    print(promoter @ loops @ ar)

    title("5) promoter @ loops.w @ ar   -> summed loop WEIGHT joining each pair")
    M = promoter @ loops.w @ ar
    print(M)

    title("6) reductions back to Loci")
    print("total AR contact per gene  :", dict(zip(M.rows.name, M.sum(axis=1).tolist())))
    print("genes looped to any AR     :", list((promoter @ loops @ ar).sources().name))

    title("7) sanity checks")
    left = (promoter @ loops.w) @ ar
    right = promoter @ (loops.w @ ar)
    assert np.allclose(left.dense(), right.dense())
    print("associative      : (P @ L) @ A == P @ (L @ A)        ok")
    assert np.allclose(M.T.dense(), (ar @ loops.w @ promoter).dense())
    print("undirected loops : (P @ L @ A).T == A @ L @ P         ok")
    assert np.allclose(M.dense(), [[5, 0, 0], [4, 3, 0], [0, 0, 2]])
    print("expected weights : [[5,0,0],[4,3,0],[0,0,2]]          ok")

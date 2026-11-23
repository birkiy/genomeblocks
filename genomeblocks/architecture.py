"""Architecture as two tables: vertices = Loci rows, edges = a sorted table.

    vertices   the CRE Loci itself (row i = vertex i), plus vertex columns in ``vp``
    edges      src | tgt | ep columns (w, d, n, ...)    src <= tgt, int32, read-only

Edges are kept sorted so that the intra-chromosomal (cis) edges of each
chromosome form one contiguous block, in natural chromosome order, and every
inter-chromosomal (trans) edge sits in one final block::

    | cis chr1 | cis chr2 | ... | cis chrX | trans |

Seen as an adjacency matrix this is block-diagonal plus a few off-diagonal
dots — one graph, nothing split apart:

    * ``A.chrom('chr2')``, ``A.cis``, ``A.trans`` are slices (zero-copy views);
      each chromosome can be processed on its own core.
    * neighbours come from one adjacency index over *all* edges, so a CRE's
      trans partners are always there.
    * graph algorithms (components, PageRank, layouts) run on a graph-tool
      Graph built from the arrays on demand (``A.graph()``).

Vertex ids are Loci row numbers, so vertex columns, annotations and signal
cubes line up with the Loci by position: no uid -> vertex dictionary. Every
array the graph holds is read-only: columns are replaced, never edited.
"""
from __future__ import annotations

import operator
import os
import warnings
from typing import Optional

import numpy as np

from ._props import Props, freeze
from ._table import TableMixin
from .loci import Loci, LocusView
from .locus import Locus

_BUILD_LOCI = "build one with Loci.make / Loci.from_frame"
_FORMAT = "genomeblocks.Architecture/2"


class _EdgeProps(Props):
    """The ``Props`` of ``Architecture.ep``: every value stored is cast to float64 (a read-only
    float64 array is shared)."""

    __slots__ = ()

    def __init__(self, mapping=(), *, frozen=()):
        super().__init__({k: freeze(v, np.float64) for k, v in dict(mapping).items()}, frozen=frozen)

    def __setitem__(self, k, v):
        super().__setitem__(k, freeze(v, np.float64))

    def update(self, *args, **kwargs):
        super().update({k: freeze(v, np.float64) for k, v in dict(*args, **kwargs).items()})


def _own(a: np.ndarray) -> np.ndarray:
    """A fresh array this module just built, marked read-only in place (no second copy)."""
    a.flags.writeable = False
    return a


def _need_loci(x, what: str = "loci") -> Loci:
    if not isinstance(x, Loci):
        raise TypeError(f"{what} must be a Loci, not {type(x).__name__}; {_BUILD_LOCI}")
    return x


def _need_genes(x):
    from .genes import Genes
    if not isinstance(x, Genes):
        raise TypeError(f"genes must be a Genes, not {type(x).__name__}; build one with Genes.make "
                        f"(GTF / GFF3), Genes.make_ucsc or Genes.from_frame")
    return x


def _region_of(region) -> Locus:
    """One region: a string ``'chr1:1,000-2,000'`` or a ``Locus``; anything else raises."""
    if isinstance(region, (str, Locus)):
        return Locus.parse(region)
    raise TypeError(f"a region is a string 'chr1:1,000-2,000' or a Locus, not {type(region).__name__}")


def _used_names(L: Loci) -> list:
    g = L.genome
    if not len(L):
        return []
    return [g.names[c] for c in np.flatnonzero(np.bincount(L.codes, minlength=len(g.names))).tolist()]


def _meet(loci: Loci, other: Loci):
    """``other`` re-coded onto ``loci.genome`` after the naming check of request 1.1 against the
    chromosomes ``loci``'s rows use: another naming style raises; returns ``(twin, mask of the twin's
    rows on chromosomes loci lacks)`` for the caller's own counted warning."""
    from .genome import _check_names
    names = _used_names(other)
    lacking = _check_names(names, _used_names(loci)) if names else []
    with warnings.catch_warnings():                  # its row count is replaced by the caller's warning
        warnings.simplefilter("ignore", UserWarning)
        twin = loci._check(other)
    if not lacking:
        return twin, np.zeros(len(twin), bool)
    g = loci.genome
    return twin, np.isin(twin.codes, [g.code[n] for n in lacking])


def _some(names, k: int = 3) -> str:
    names = list(names)
    return ", ".join(names[:k]) + (", ..." if len(names) > k else "")


def _expand(ptr, rows):
    """(position in ``rows``, index into the CSR) of every entry of the CSR slices of ``rows``."""
    cnt = ptr[rows + 1] - ptr[rows]
    k = np.repeat(np.arange(len(rows)), cnt)
    within = np.arange(int(cnt.sum())) - np.repeat(np.cumsum(cnt) - cnt, cnt)
    return k, ptr[rows][k] + within


def _per_cre(values, n: int, what: str):
    """``values`` as one finite, non-negative float per CRE (``ValueError`` otherwise)."""
    v = np.asarray(values, float)
    if v.shape != (n,) or not np.isfinite(v).all() or (v < 0).any():
        raise ValueError(f"{what}: one finite, non-negative value per CRE ({n}); got shape {v.shape}")
    return v


def _pl_model(x, C, alpha):
    x = np.asarray(x, float)
    out = np.full(x.shape, np.inf)
    pos = x > 0
    out[pos] = C * (x[pos] ** (-alpha))
    return out


def _pl_expect(x, y):
    """Power-law fit of y ~ C * x^-alpha (same procedure as the classic normalize)."""
    from scipy.optimize import curve_fit
    x, y = np.asarray(x, float), np.asarray(y, float)
    m = (x > 0) & (y > 0) & np.isfinite(x) & np.isfinite(y)
    if m.sum() < 3 or len(np.unique(x[m])) < 2:        # a fit needs a few distances
        return np.full_like(y, np.nan), {"alpha": np.nan, "C": np.nan}
    try:
        b, a = np.polyfit(np.log10(x[m]), np.log10(y[m]), 1)
        popt, _ = curve_fit(_pl_model, x[m], y[m], p0=[10.0 ** a, -b])
        return _pl_model(x, *popt), {"alpha": float(popt[1]), "C": float(popt[0])}
    except (RuntimeError, TypeError, np.linalg.LinAlgError, ValueError):
        return np.full_like(y, np.nan), {"alpha": np.nan, "C": np.nan}


def _first_rank(labels, active):
    """Component labels renumbered by their first row; inactive rows get -1."""
    out = np.full(len(labels), -1, np.int64)
    if not active.any():
        return out
    lab = labels[active]
    uniq, first, inv = np.unique(lab, return_index=True, return_inverse=True)
    rank = np.empty(len(uniq), np.int64)
    rank[np.argsort(first)] = np.arange(len(uniq))
    out[active] = rank[inv]
    return out


class Architecture(TableMixin):
    """CRE interaction graph stored as a vertex table (the Loci) + an edge table.

    As a table it is its edge table: ``shape``, ``columns``, ``head()``,
    ``describe()``, ``to_pandas()`` / ``to_polars()`` / ``to_arrow()`` and the
    Arrow / dataframe protocols; ``len(A)`` counts the loci with links."""

    def __init__(self, loci: Loci, src=(), tgt=(), *, ep=None, vp=None, name: str = "Architecture",
                 _canonical: bool = False):
        _need_loci(loci)
        if not loci.is_sorted:
            raise ValueError("Architecture needs genome-sorted Loci: call loci.sort() first (Loci.make sorts "
                             "by default)")
        self._loci = loci
        self.name = name
        if _canonical:
            src, tgt = freeze(src, np.int32), freeze(tgt, np.int32)
            ep = _EdgeProps(ep or {})
        else:
            src, tgt, order = self._canonical_order(src, tgt)
            ep = _EdgeProps({k: _own(np.asarray(v, np.float64)[order]) for k, v in (ep or {}).items()})
        self._src, self._tgt = src, tgt
        self.ep = ep
        self.vp = Props(vp or {})
        self._bin_size = None
        self._reset()

    def _reset(self):
        self._blocks = None
        self._csr = None
        self._gt = None
        self._keys = None

    def __getstate__(self):
        d = self.__dict__.copy()
        d.update(_blocks=None, _csr=None, _gt=None, _keys=None)
        return d

    def _canonical_order(self, src, tgt):
        """(lo, hi, order): edges swapped to (min, max), checked and stably sorted by block, lo, hi."""
        s, t = np.asarray(src), np.asarray(tgt)
        if s.ndim != 1 or s.shape != t.shape:
            raise ValueError(f"src and tgt need one row per edge; got shapes {s.shape} and {t.shape}")
        n = len(self._loci)
        s, t = s.astype(np.int64, copy=False), t.astype(np.int64, copy=False)
        for what, x in (("src", s), ("tgt", t)):
            if len(x) and (x.min() < 0 or x.max() >= n):
                i = int(np.flatnonzero((x < 0) | (x >= n))[0])
                raise IndexError(f"{what}[{i}] = {int(x[i])} is not a row of loci ({n} rows)")
        lo, hi = np.minimum(s, t).astype(np.int32), np.maximum(s, t).astype(np.int32)
        c = self._loci.codes
        rank = self._loci.genome.rank
        cl = rank[c[lo]]
        block = np.where(c[lo] == c[hi], cl, len(rank) + cl)
        order = np.lexsort((hi, lo, block))
        lo, hi = lo[order], hi[order]
        rep = np.flatnonzero((lo[1:] == lo[:-1]) & (hi[1:] == hi[:-1]))
        if len(rep):
            uid = self._loci.uid
            k = int(rep[0])
            raise ValueError(f"{len(rep)} repeated edge{'s' if len(rep) != 1 else ''}; the first is "
                             f"{uid[lo[k]]} – {uid[hi[k]]}. An Architecture holds each edge once: sum the "
                             f"weights of each edge first")
        lo.flags.writeable = False
        hi.flags.writeable = False
        return lo, hi, order

    # ── read-only state ───────────────────────────────────────────────────
    @property
    def loci(self) -> Loci:
        """The vertex table (row i = vertex i), shared with views and copies."""
        return self._loci

    @property
    def src(self) -> np.ndarray:
        """Lower vertex row of each edge (read-only int32, canonical order)."""
        return self._src

    @property
    def tgt(self) -> np.ndarray:
        """Higher vertex row of each edge (read-only int32, canonical order)."""
        return self._tgt

    @property
    def bin_size(self) -> Optional[int]:
        """Bin size of the loops ``make`` was built from (``None`` otherwise)."""
        return self._bin_size

    # ── construction ──────────────────────────────────────────────────────
    @classmethod
    def make(cls, loci, bedpe, *, name: str = "Skeleton", r: int = 2500, dmax: float = 1e9,
             trans: bool = True, verbose: bool = True) -> "Architecture":
        """Edges between every pair of CREs within ``r`` bp of the two anchor midpoints of a loop.

        ``loci`` is a genome-sorted ``Loci`` (it becomes ``A.loci``); ``bedpe`` a BEDPE / Parquet path
        or a ``Pairs``. Each distinct anchor window is matched to the CREs once; each kept loop then
        crosses the CREs of its two anchors. Cis loops longer than ``dmax`` are skipped; trans loops
        are kept unless ``trans=False``."""
        _need_loci(loci)
        if not loci.is_sorted:
            raise ValueError("Architecture.make needs genome-sorted loci (vertex i = loci row i): call "
                             "loci.sort() first and align your per-CRE arrays to the sorted table")
        P = _pairs_of(bedpe, loci.genome)
        anc, off = _meet(loci, P.anchors)
        if off.any():
            bad = off[P.a] | off[P.b]
            names = _used_names(anc.take(off))
            warnings.warn(f"{int(bad.sum())} loop{'s' if bad.sum() != 1 else ''} with an anchor on chromosomes "
                          f"the CREs lack ({_some(names)}): they link nothing", UserWarning, stacklevel=2)
        g = loci.genome
        codes, cen = anc.codes, anc.centers
        pa, pb = P.a, P.b
        cis = codes[pa] == codes[pb]
        keep = np.where(cis, np.abs(cen[pa] - cen[pb]) <= dmax, trans)
        pa, pb = pa[keep], pb[keep]
        # one window per distinct (chromosome, midpoint) of the anchors: arrays, matched once
        rk = g.rank[codes].astype(np.int64)
        o = np.lexsort((cen, rk))
        new = np.ones(len(o), bool)
        new[1:] = (rk[o][1:] != rk[o][:-1]) | (cen[o][1:] != cen[o][:-1])
        win_of = np.empty(len(o), np.int64)
        win_of[o] = np.cumsum(new) - 1
        first = o[new]
        mid = cen[first]
        W = Loci._new(g, _own(codes[first]), _own(np.maximum(mid - r, 0)), _own(mid + r),
                      _own(np.zeros(len(first), np.int8)), is_sorted=True)
        wi, ci = W.overlap_pairs(loci)
        ptr = np.searchsorted(wi, np.arange(len(W) + 1))
        wa, wb = win_of[pa], win_of[pb]
        cnt = np.diff(ptr)
        mapped = (cnt[wa] > 0) & (cnt[wb] > 0)
        lo_w, hi_w = np.minimum(wa[mapped], wb[mapped]), np.maximum(wa[mapped], wb[mapped])
        wk = np.unique(lo_w * max(len(W), 1) + hi_w)               # loops on one window pair cross once
        wa, wb = wk // max(len(W), 1), wk % max(len(W), 1)
        na, nb = cnt[wa], cnt[wb]
        m = na * nb
        k = np.repeat(np.arange(len(wa)), m)
        within = np.arange(int(m.sum())) - np.repeat(np.cumsum(m) - m, m)
        s = ci[ptr[wa][k] + within // nb[k]]
        t = ci[ptr[wb][k] + within % nb[k]]
        ok = s != t
        lo, hi = np.minimum(s[ok], t[ok]).astype(np.int64), np.maximum(s[ok], t[ok])
        n = max(len(loci), 1)
        key = np.unique(lo * n + hi)
        A = cls(loci, key // n, key % n, name=name)
        A.ep["w"] = _own(np.zeros(A.n_links))
        A.ep["d"] = _own(A._distance())
        A._bin_size = P.bin_size()
        if verbose:
            n_map = int(mapped.sum())
            print(f"[INFO] {len(P)} loops | {n_map} with CREs at both anchors "
                  f"({100 * n_map / max(len(P), 1):.1f}%) | loci={A.n_loci}, links={A.n_links} "
                  f"({A.n_trans} trans)")
        return A

    @classmethod
    def from_edges(cls, loci, src, tgt, *, name: str = "Architecture", vp=None, **ep) -> "Architecture":
        """From vertex rows: ``src[k]``–``tgt[k]`` is edge k; keyword arrays become edge columns.
        Reversed pairs are swapped and re-sorted; a repeated edge raises."""
        _need_loci(loci)
        return cls(loci, src, tgt, ep=ep, vp=vp, name=name)

    @classmethod
    def from_frame(cls, loci, df, *, src="src", tgt="tgt", name: str = "Architecture") -> "Architecture":
        """From an edge table (pandas / polars / arrow) with vertex rows in ``src`` / ``tgt`` or uids in
        ``uid1`` / ``uid2``; other numeric columns become edge columns (what :meth:`edges_frame` writes)."""
        from .interop import _as_pandas
        _need_loci(loci)
        pdf = _as_pandas(df)
        if src in pdf and tgt in pdf:
            s, t = pdf[src].to_numpy(np.int64), pdf[tgt].to_numpy(np.int64)
        elif "uid1" in pdf and "uid2" in pdf:
            u = loci.uids
            s = np.array([u.get(x, -1) for x in pdf["uid1"].tolist()], np.int64)
            t = np.array([u.get(x, -1) for x in pdf["uid2"].tolist()], np.int64)
            bad = pdf["uid1"].to_numpy(object)[s < 0].tolist() + pdf["uid2"].to_numpy(object)[t < 0].tolist()
            if bad:
                raise ValueError(f"{len(bad)} uid(s) in the edge table are not in the loci, e.g. {bad[:3]}")
        else:
            raise ValueError(f"an edge table needs vertex rows in {src!r} / {tgt!r} or uids in "
                             f"'uid1' / 'uid2' (what edges_frame() writes); got columns {list(pdf.columns)}")
        skip = {src, tgt, "uid1", "uid2", "chrom1", "chrom2", "cis"}
        ep = {k: pdf[k].to_numpy(np.float64) for k in pdf.columns       # numeric, not bool; a pandas text
              if k not in skip and pdf[k].dtype.kind in "iuf"}          # or other extension type is not
        return cls(loci, s, t, ep=ep, name=name)

    @classmethod
    def from_scipy(cls, loci, M, *, weight: str = "w", name: str = "Architecture") -> "Architecture":
        """From a square sparse matrix over the loci rows (strict upper triangle read)."""
        from scipy.sparse import triu
        _need_loci(loci)
        U = triu(M, k=1).tocoo()
        return cls(loci, U.row, U.col, ep={weight: U.data.astype(float)}, name=name)

    # ── sizes ─────────────────────────────────────────────────────────────
    @property
    def n_links(self) -> int:
        return len(self._src)

    @property
    def degree(self) -> np.ndarray:
        n = len(self._loci)
        return np.bincount(self._src, minlength=n) + np.bincount(self._tgt, minlength=n)

    @property
    def n_loci(self) -> int:
        """Vertices with at least one link (rows of the Loci with degree > 0)."""
        return int((self.degree > 0).sum())

    @property
    def is_cis(self) -> np.ndarray:
        c = self._loci.codes
        return c[self._src] == c[self._tgt]

    @property
    def n_trans(self) -> int:
        a, b = self._block_ranges()["trans"]
        return b - a

    def __len__(self):
        return self.n_loci

    def _distance(self) -> np.ndarray:
        """CRE centre distance per edge, inf for trans."""
        cen = self._loci.centers
        d = np.abs(cen[self._src] - cen[self._tgt]).astype(np.float64)
        d[~self.is_cis] = np.inf
        return d

    # ── blocks & views ────────────────────────────────────────────────────
    def _block_ranges(self) -> dict:
        """{chrom: (lo, hi)} edge ranges for each cis block, plus 'trans' (cached)."""
        if self._blocks is None:
            c, names = self._loci.codes, self._loci.genome.names
            cs, ct = c[self._src], c[self._tgt]
            trans = np.flatnonzero(cs != ct)
            t0 = int(trans[0]) if len(trans) else len(cs)
            cut = np.flatnonzero(np.diff(cs[:t0])) + 1
            lo = np.concatenate([[0], cut]) if t0 else np.zeros(0, int)
            hi = np.concatenate([cut, [t0]]) if t0 else np.zeros(0, int)
            b = {names[cs[a]]: (int(a), int(z)) for a, z in zip(lo, hi)}
            b["trans"] = (t0, len(cs))
            self._blocks = b
        return self._blocks

    def _view(self, sel, name) -> "Architecture":
        """Edges ``sel`` (slice → zero-copy) sharing the Loci and the vertex columns."""
        v = Architecture.__new__(Architecture)
        v._loci, v.name = self._loci, name
        v._src, v._tgt = _own(self._src[sel]), _own(self._tgt[sel])
        v.ep = _EdgeProps({k: _own(a[sel]) for k, a in self.ep.items()})
        v.vp = self.vp                               # shared: same rows, same columns
        v._bin_size = self._bin_size
        v._reset()
        return v

    def chrom(self, chrom: str) -> "Architecture":
        """Cis edges of one chromosome (a view: no copy)."""
        a, b = self._block_ranges().get(chrom, (0, 0)) if chrom != "trans" else (0, 0)
        return self._view(slice(a, b), f"{self.name}:{chrom}")

    @property
    def cis(self) -> "Architecture":
        return self._view(slice(0, self._block_ranges()["trans"][0]), f"{self.name}:cis")

    @property
    def trans(self) -> "Architecture":
        a, b = self._block_ranges()["trans"]
        return self._view(slice(a, b), f"{self.name}:trans")

    def chroms(self):
        """Iterate ``(chrom, view)`` over the cis blocks (e.g. to fan out per chromosome)."""
        for c in self._block_ranges():
            if c != "trans":
                yield c, self.chrom(c)

    def subgraph(self, rows=None, *, mask=None, vp: Optional[str] = None, values=None,
                 name: Optional[str] = None) -> "Architecture":
        """Edges whose two ends are both selected (bool mask, rows, or vp in values)."""
        n = len(self._loci)
        if mask is None:
            mask = np.zeros(n, bool)
            if rows is not None:
                mask[np.asarray(rows, np.int64)] = True
            elif vp is not None:
                vals = values if isinstance(values, (list, tuple, set, np.ndarray)) else [values]
                mask = np.isin(self.vp[vp], list(vals))
        mask = np.asarray(mask, bool)
        sel = np.flatnonzero(mask[self._src] & mask[self._tgt])
        return self._view(sel, name or f"{self.name}_sub")

    def _rows_of(self, loc: Locus, mode: str = "any") -> np.ndarray:
        return self._loci.overlap_rows(loc, mode=mode)

    def region(self, region, *, both: bool = True) -> "Architecture":
        """Edges inside a region (a string ``'chr1:1-5,000,000'`` or a Locus). ``both=False`` also keeps
        edges with one end inside (cis partners outside the region and trans partners)."""
        loc = _region_of(region)
        mask = np.zeros(len(self._loci), bool)
        mask[self._rows_of(loc)] = True
        hit = (mask[self._src] & mask[self._tgt]) if both else (mask[self._src] | mask[self._tgt])
        label = region if isinstance(region, str) else f"{loc.chrom}:{loc.start}-{loc.end}"
        return self._view(np.flatnonzero(hit), f"{self.name}:{label}")

    # ── adjacency (all edges, both directions) ───────────────────────────
    def _adj(self):
        """CSR over both directions: (indptr, partner row, edge id); a row lists the edges where it
        is ``src`` first, then those where it is ``tgt``, each in edge order."""
        if self._csr is None:
            n = len(self._loci)
            a = np.concatenate([self._src, self._tgt])
            b = np.concatenate([self._tgt, self._src])
            e = np.concatenate([np.arange(self.n_links), np.arange(self.n_links)])
            o = np.argsort(a, kind="stable")
            indptr = np.zeros(n + 1, np.int64)
            np.cumsum(np.bincount(a, minlength=n), out=indptr[1:])
            self._csr = (indptr, b[o].astype(np.int64), e[o])
        return self._csr

    def _vertex(self, x) -> int:
        """One vertex: a row, a uid or a row of ``A.loci`` (``LocusView``)."""
        if isinstance(x, str):
            try:
                return self._loci.uids[x]
            except KeyError:
                raise KeyError(f"{x!r} is not a uid of the vertices") from None
        if isinstance(x, LocusView):
            return x.row
        if isinstance(x, Locus):
            raise TypeError("a Locus is not a vertex: pass its row, its uid or a row of A.loci (A.loci[i])")
        i = operator.index(x)
        n = len(self._loci)
        if not 0 <= i < n:
            raise IndexError(f"vertex row {i} out of range ({n} rows)")
        return i

    def _vertices(self, x) -> np.ndarray:
        """Several vertices, repeats dropped, in the order given."""
        if isinstance(x, np.ndarray) and x.dtype.kind in "iu":
            v = x.astype(np.int64).ravel()
            n = len(self._loci)
            if len(v) and (v.min() < 0 or v.max() >= n):
                raise IndexError(f"vertex rows out of range ({n} rows)")
        else:
            v = np.array([self._vertex(i) for i in x], np.int64)
        _, first = np.unique(v, return_index=True)
        return v[np.sort(first)]

    def neighbors(self, x):
        """Partners of one vertex or of several (row / uid / ``LocusView``, or an int array / list of
        them), cis and trans, as a DataFrame; edges inside the set of ``x`` are left out. With several,
        the first column ``source`` is the vertex of ``x`` each edge leaves from."""
        import pandas as pd
        many = isinstance(x, (list, tuple, np.ndarray)) and not (isinstance(x, np.ndarray) and x.ndim == 0)
        v = self._vertices(x) if many else np.array([self._vertex(x)], np.int64)
        indptr, nb, eid = self._adj()
        k, pos = _expand(indptr, v)
        j, e, src = nb[pos], eid[pos], v[k]
        inset = np.zeros(len(self._loci), bool)
        inset[v] = True
        keep = ~inset[j]
        j, e, src = j[keep], e[keep], src[keep]
        L = self._loci
        d = {"source": src} if many else {}
        d.update({"row": j, "uid": L.uid[j], "chrom": L.chroms[j], "cis": L.codes[j] == L.codes[src]})
        d.update({k_: c[e] for k_, c in self.ep.items()})
        return pd.DataFrame(d)

    def __getitem__(self, key):
        """``A[x]`` -> {neighbour uid: w}; ``A[x, y]`` -> that edge's columns (or None)."""
        if isinstance(key, tuple):
            if len(key) != 2:
                raise TypeError("A[x, y] takes two vertices")
            i, j = sorted((self._vertex(key[0]), self._vertex(key[1])))
            e = self._edge_id(i, j)
            return None if e < 0 else {k: float(v[e]) for k, v in self.ep.items()}
        if isinstance(key, (list, np.ndarray)):
            raise TypeError("A[x] takes one vertex; for several use A.neighbors(rows)")
        i = self._vertex(key)
        indptr, nb, eid = self._adj()
        j, e = nb[indptr[i]:indptr[i + 1]], eid[indptr[i]:indptr[i + 1]]
        w = self.ep["w"][e] if "w" in self.ep else np.zeros(len(e))
        return dict(zip(self._loci.uid[j].tolist(), w.tolist()))

    def _edge_id(self, i, j) -> int:
        if self._keys is None:
            k = self._src.astype(np.int64) * len(self._loci) + self._tgt
            o = np.argsort(k)
            self._keys = (k[o], o)
        k, o = self._keys
        q = np.int64(i) * len(self._loci) + j
        p = np.searchsorted(k, q)
        return int(o[p]) if p < len(k) and k[p] == q else -1

    def __contains__(self, uid) -> bool:
        i = self._loci.uids.get(uid) if isinstance(uid, str) else None
        if i is None:
            return False
        indptr = self._adj()[0]
        return bool(indptr[i + 1] > indptr[i])

    def __iter__(self):
        """The edges as (src row, tgt row) pairs."""
        for s, t in zip(self._src.tolist(), self._tgt.tolist()):
            yield s, t

    # ── CREs near a window, genes ────────────────────────────────────────
    def _linked(self, rows) -> np.ndarray:
        indptr = self._adj()[0]
        return rows[indptr[rows + 1] > indptr[rows]]

    def near(self, region, *, r: int = 0, mode: str = "overlap") -> Loci:
        """The linked CREs in a window (a region string or a Locus, widened by ``r`` on each side), as a
        Loci: ``mode='overlap'`` those intersecting it, ``'center'`` those whose centre lies in it."""
        if mode not in ("overlap", "center"):
            raise ValueError(f"mode must be 'overlap' or 'center', got {mode!r}")
        loc = _region_of(region)
        win = Locus(loc.chrom, max(loc.start - r, 0), loc.end + r)
        rows = self._rows_of(win, "any" if mode == "overlap" else "center")
        return self._loci.take(self._linked(rows))

    def gene_anchors(self, genes, *, r: int = 5000, mode: str = "center", linked: bool = True):
        """The CREs in each gene's start window ``tss ± r`` (``genes.promoters(r)``): one row per
        (gene record, CRE), columns ``gene``, ``gene_name``, ``row``, ordered by gene then CRE start."""
        import pandas as pd
        _need_genes(genes)
        if mode not in ("overlap", "center"):
            raise ValueError(f"mode must be 'overlap' or 'center', got {mode!r}")
        G, L = genes.genes, self._loci
        gtss = np.asarray(G["tss"], np.int64)
        need = np.unique(gtss)                                         # windows once per distinct TSS row
        W, off = _meet(L, genes.promoters(r).take(need))
        pos = np.searchsorted(need, gtss)
        if off.any():
            n_off = int(off[pos].sum())
            warnings.warn(f"{n_off} gene{'s' if n_off != 1 else ''} on chromosomes the CREs lack "
                          f"({_some(_used_names(W.take(off)))}): they have no anchor", UserWarning, stacklevel=2)
        if mode == "overlap":
            wi, ci = W.overlap_pairs(L)
            if linked:
                indptr = self._adj()[0]
                ok = indptr[ci + 1] > indptr[ci]
                wi, ci = wi[ok], ci[ok]
        else:
            rows = np.arange(len(L))
            if linked:
                rows = self._linked(rows)
            wi, ci = _centre_pairs(W, L, rows)
        by = np.argsort(pos, kind="stable")                            # window row -> the genes on it
        b = np.searchsorted(pos[by], np.arange(len(need) + 1))
        n = b[wi + 1] - b[wi]
        gi = by[np.repeat(b[wi], n) + np.arange(int(n.sum())) - np.repeat(np.cumsum(n) - n, n)]
        ci = np.repeat(ci, n)
        o = np.lexsort((ci, gi))
        gi, ci = gi[o].astype(np.int64), ci[o].astype(np.int64)
        names = np.asarray(G["gene_name"], object)
        return pd.DataFrame({"gene": gi, "gene_name": names[gi], "row": ci})

    def gene_links(self, genes, *, r: int = 5000, key: str = "w", activity=None):
        """Element-to-gene links through contacts: per gene record its anchor CREs (``gene_anchors``)
        and every partner joined to them, with ``contact`` (summed ``ep[key]``), ``share`` of the gene's
        partner contact and ``abc`` (``activity × share``, normalised over the gene's partners)."""
        import pandas as pd
        if key not in self.ep:
            raise ValueError(f"edge column {key!r} not found; have: {', '.join(self.ep) or 'none'}")
        n = len(self._loci)
        if isinstance(activity, str):
            if activity not in self.vp:
                raise ValueError(f"activity: vertex column {activity!r} not found")
            activity = self.vp[activity]
        if activity is not None:
            activity = _per_cre(activity, n, "activity")
        ga = self.gene_anchors(genes, r=r)
        g_a, r_a = ga["gene"].to_numpy(np.int64), ga["row"].to_numpy(np.int64)
        indptr, nb, eid = self._adj()
        k, pos = _expand(indptr, r_a)
        gene, partner, w = g_a[k], nb[pos], self.ep[key][eid[pos]]
        akey = g_a * n + r_a                                           # sorted: gene, then row
        pkey = gene * n + partner
        at = np.minimum(np.searchsorted(akey, pkey), max(len(akey) - 1, 0))
        outside = (akey[at] != pkey) if len(akey) else np.ones(len(pkey), bool)
        uk, inv = np.unique(pkey[outside], return_inverse=True)
        contact = np.bincount(inv, w[outside], len(uk))
        pg, pr = uk // max(n, 1), uk % max(n, 1)
        ng = len(genes.genes["tss"])
        total = np.bincount(pg, contact, ng)[pg]
        with np.errstate(invalid="ignore", divide="ignore"):
            share = np.where(total != 0, contact / np.where(total != 0, total, 1.0), np.nan)
            if activity is not None:
                a = activity[pr] * share
                s = np.bincount(pg, np.nan_to_num(a), ng)[pg]
                abc = np.where((s != 0) & np.isfinite(a), a / np.where(s != 0, s, 1.0), np.nan)
        names = np.asarray(genes.genes["gene_name"], object)
        gene_all = np.concatenate([g_a, pg])
        row_all = np.concatenate([r_a, pr])
        role = np.concatenate([np.zeros(len(g_a), np.int8), np.ones(len(pg), np.int8)])
        seq = np.concatenate([np.arange(len(g_a)), pr])
        o = np.lexsort((seq, role, gene_all))
        nan = np.full(len(g_a), np.nan)
        out = pd.DataFrame({
            "gene": gene_all[o], "gene_name": names[gene_all[o]], "row": row_all[o],
            "role": np.array(["anchor", "partner"], object)[role[o]],
            "contact": np.concatenate([nan, contact])[o], "share": np.concatenate([nan, share])[o]})
        if activity is not None:
            out["abc"] = np.concatenate([nan, abc])[o]
        return out

    def group_contact(self, groups, *, key: str = "w", split: Optional[str] = None):
        """Each group's contact with everything outside it: ``contact`` (summed ``ep[key]`` over the
        edges leaving the group) and ``n_partners`` (distinct outside vertices); with ``split``, one row
        per group and value of the partner's flag ``vp[split]``."""
        import pandas as pd
        if key not in self.ep:
            raise ValueError(f"edge column {key!r} not found; have: {', '.join(self.ep) or 'none'}")
        if split is not None and split not in self.vp:
            raise ValueError(f"split: vertex column {split!r} not found")
        names, sets = (list(groups), list(groups.values())) if isinstance(groups, dict) else \
            (list(range(len(groups))), list(groups))
        n = len(self._loci)
        rows = [np.unique(np.asarray(s, np.int64).ravel()) for s in sets]
        gid = np.repeat(np.arange(len(rows)), [len(x) for x in rows])
        rows = np.concatenate(rows) if rows else np.zeros(0, np.int64)
        if len(rows) and (rows.min() < 0 or rows.max() >= n):
            raise IndexError(f"group rows out of range ({n} rows)")
        indptr, nb, eid = self._adj()
        k, pos = _expand(indptr, rows)
        g, partner, w = gid[k], nb[pos], self.ep[key][eid[pos]]
        akey = gid * n + rows
        pkey = g * n + partner
        at = np.minimum(np.searchsorted(akey, pkey), max(len(akey) - 1, 0))
        out = (akey[at] != pkey) if len(akey) else np.ones(len(pkey), bool)
        g, partner, w, pkey = g[out], partner[out], w[out], pkey[out]
        ug = np.unique(pkey) // max(n, 1)                              # one per (group, partner)
        m = len(names)
        if split is None:
            return pd.DataFrame({"group": pd.array(names, dtype=object),
                                 "contact": np.bincount(g, w, m),
                                 "n_partners": np.bincount(ug, minlength=m).astype(np.int64)})
        flag = np.asarray(self.vp[split])
        values = np.unique(flag)
        nv = len(values)
        f = np.searchsorted(values, flag[partner])
        up = np.unique(pkey)
        fu = np.searchsorted(values, flag[up % max(n, 1)])
        contact = np.bincount(g * nv + f, w, m * nv)
        n_p = np.bincount(ug * nv + fu, minlength=m * nv).astype(np.int64)
        return pd.DataFrame({"group": pd.array([x for x in names for _ in range(nv)], dtype=object),
                             "split": np.tile(values, m), "contact": contact, "n_partners": n_p})

    # ── Hi-C weights ──────────────────────────────────────────────────────
    def add_mcool(self, contacts, *, resolution: Optional[int] = None, name: str = "w", weights=None,
                  diagonal: bool = False, balance=False, verbose: bool = True) -> "Architecture":
        """Edge weight = the contact of the pixel (bin of one CRE centre, bin of the other), read through
        ``Contacts.lookup`` and shared among the edges that fall in that pixel, so every pixel's count is
        handed out once.

        The share is equal by default. ``weights`` (one non-negative value per CRE, or the name of a
        vertex column) shares each pixel in proportion to ``weights[i] * weights[j]``; a pixel whose
        edges all weigh 0 is shared equally. Edges whose two CREs fall in one bin get 0 unless
        ``diagonal=True`` (their pixel is the bin's self-contact, not a loop pixel)."""
        from .contacts import Contacts
        L = self._loci
        if isinstance(weights, str):
            if weights not in self.vp:
                raise ValueError(f"weights: vertex column '{weights}' not found.")
            weights = self.vp[weights]
        if weights is not None:
            weights = _per_cre(weights, len(L), "weights")
        if isinstance(contacts, Contacts):
            if resolution is not None:
                contacts = contacts.with_resolution(resolution)
        elif isinstance(contacts, (str, os.PathLike)):
            contacts = Contacts.open(contacts, resolution=resolution)
        else:
            raise TypeError(f"contacts is a Contacts or a .cool / .mcool path, not {type(contacts).__name__}")
        res = contacts.resolution
        if self._bin_size is not None and self._bin_size != res:
            warnings.warn(f"the loops' bin size is {self._bin_size} bp but the matrix resolution is {res} bp",
                          UserWarning, stacklevel=2)
        # global bin of each CRE centre (the rule of Contacts.lookup), -1 off the file
        sizes = contacts.chrom_sizes
        nbins = np.array([-(-s // res) for s in sizes.values()], np.int64)
        start = np.concatenate([[0], np.cumsum(nbins)])
        g = L.genome
        off = np.full(len(g.names), -1, np.int64)
        last = np.full(len(g.names), -1, np.int64)
        for k_, c in enumerate(sizes):
            code = g.code.get(c)
            if code is not None:
                off[code], last[code] = start[k_], start[k_ + 1] - 1
        o = off[L.codes]
        vb = np.where(o >= 0, np.minimum(o + L.centers // res, last[L.codes]), -1)
        b1, b2 = vb[self._src], vb[self._tgt]
        ok = (b1 >= 0) & (b2 >= 0)
        n_diag = int((ok & (b1 == b2)).sum())
        if not diagonal:
            ok &= b1 != b2
        e = np.flatnonzero(ok)
        val = contacts.lookup(L, L, pairs=(self._src[e], self._tgt[e]), balance=balance)
        bad = np.isnan(val)
        if bad.any():
            warnings.warn(f"{int(bad.sum())} edge{'s' if bad.sum() != 1 else ''} on an invalid bin (no balancing "
                          f"weight) set to 0", UserWarning, stacklevel=2)
            e, val = e[~bad], val[~bad]
        nb = int(start[-1])
        key = np.minimum(b1[e], b2[e]) * nb + np.maximum(b1[e], b2[e])
        ukey, first, inv, n_share = np.unique(key, return_index=True, return_inverse=True, return_counts=True)
        count = val[first]
        w = np.zeros(self.n_links)
        if weights is None:
            w[e] = (count / n_share)[inv]
        else:                                            # share ∝ w_i · w_j; equal where every edge weighs 0
            q = weights[self._src[e]] * weights[self._tgt[e]]
            tot = np.bincount(inv, q, len(ukey))[inv]
            w[e] = np.where(tot > 0, count[inv] * q / np.where(tot > 0, tot, 1.0), count[inv] / n_share[inv])
        self.ep[name] = _own(w)
        self._gt = None
        if verbose:
            skip = (f"; {n_diag} edge{'s' if n_diag != 1 else ''} with both CREs in one bin left at 0 "
                    f"(diagonal=False)" if n_diag and not diagonal else "")
            print(f"[INFO] Set distributed weights for {int((w > 0).sum())}/{self.n_links} edges from "
                  f"{contacts.path} at {res} bp{skip}. [{name}]")
        return self

    # ── distance-decay normalisation ─────────────────────────────────────
    def normalize(self, *, source: str = "w", name: str = "n", verbose: bool = True) -> "Architecture":
        """Observed / expected into ``ep[name]``: cis by a power-law fit on distance (``ep.d``, or the
        same CRE centre distance when ``d`` is missing), trans by the mean trans weight. An explicit
        step: nothing runs it implicitly."""
        if source not in self.ep:
            raise ValueError(f"Source edge property '{source}' not found in the graph.")
        cis = self.is_cis
        d = self.ep["d"] if "d" in self.ep else self._distance()
        w = self.ep[source]
        exp = np.empty(self.n_links)
        exp[cis], fit = _pl_expect(d[cis], w[cis])
        if not np.isfinite(fit["alpha"]):
            usable = (d[cis] > 0) & (w[cis] > 0) & np.isfinite(w[cis])
            n_use, n_dist = int(usable.sum()), len(np.unique(d[cis][usable]))
            warnings.warn(f"Power-law fit of ep.{source} on distance failed: {n_use} cis edge"
                          f"{'s' if n_use != 1 else ''} with positive weight and distance at {n_dist} distinct "
                          f"distance{'s' if n_dist != 1 else ''} (the fit needs at least 3 edges at 2 distances); "
                          f"ep.{name} is set to 0 for all {int(cis.sum())} cis edges. Give the graph more weighted "
                          f"cis edges (e.g. ep.{source} from add_mcool()) before normalize().", stacklevel=2)
        tw = w[~cis]
        exp[~cis] = tw.mean() if len(tw) and tw.mean() > 0 else np.nan
        with np.errstate(invalid="ignore", divide="ignore"):
            n = w / np.maximum(exp, 1e-12)
        n[~np.isfinite(n)] = 0.0
        self.ep[name] = _own(n)
        self.fit = fit
        self._gt = None
        if verbose:
            print(f"[INFO] Power-law fit: alpha={fit['alpha']:.3f}, C={fit['C']:.3e} on "
                  f"{int(cis.sum())} cis edges; {int((~cis).sum())} trans edges use the mean trans "
                  f"weight → ep.{name}")
        return self

    def prune(self, *, dist_prop: str = "d", verbose: bool = True) -> "Architecture":
        """Drop zero-distance (co-located) cis edges, and edges whose distance is NaN. Trans edges
        (d = inf) stay."""
        if dist_prop not in self.ep:
            raise ValueError(f"Edge property '{dist_prop}' not found: Architecture.make fills ep.d; for a "
                             f"graph from from_edges / from_frame / from_scipy set A.ep['{dist_prop}'] first.")
        keep = self.ep[dist_prop] > 0
        n0 = int((~keep).sum())
        if n0:
            self._src, self._tgt = _own(self._src[keep]), _own(self._tgt[keep])
            for k in list(self.ep):
                self.ep[k] = _own(self.ep[k][keep])
            self._reset()
        if verbose:
            print(f"[INFO] prune: removed {n0} zero-distance edges → {self.n_links} edges.")
        return self

    # ── gene annotation ───────────────────────────────────────────────────
    def annotate(self, genes, *, key: str = "w", name: str = "gene", verbose: bool = True) -> "Architecture":
        """Region label per CRE (``vp.annot``) + gene assignment (``vp[name]``): promoter CREs get their
        nearest gene (``genes.nearest``); every other CRE gets the gene of its highest-``key`` promoter
        neighbour (cis or trans)."""
        from .genes import LABELS
        _need_genes(genes)
        if key not in self.ep:
            raise ValueError(f"edge column {key!r} not found; have: {', '.join(self.ep) or 'none'} "
                             f"(the default 'w' is the raw contact of add_mcool)")
        L = self._loci
        lab = genes.labels(L)
        is_prom = lab == 5
        gene = np.full(len(L), "", dtype=object)
        pr = np.flatnonzero(is_prom)
        gene[pr] = genes.nearest(L.take(pr))["gene_name"].fillna("").to_numpy(object)
        src, tgt, w = self._src.astype(np.int64), self._tgt.astype(np.int64), self.ep[key]
        eligible = is_prom & (gene != "")
        c1 = ~is_prom[src] & eligible[tgt]
        c2 = ~is_prom[tgt] & eligible[src]
        idx = np.concatenate([src[c1], tgt[c2]])
        pg = np.concatenate([gene[tgt[c1]], gene[src[c2]]])
        we = np.concatenate([w[c1], w[c2]])
        n_assigned = 0
        if idx.size:
            order = np.lexsort((-we, idx))
            _, first = np.unique(idx[order], return_index=True)
            sel = order[first]
            gene[idx[sel]] = pg[sel]
            n_assigned = int((pg[sel] != "").sum())
        self.vp.annot = _own(LABELS[lab])
        self.vp[name] = _own(gene)
        if verbose:
            on = self.degree > 0
            print(f"[INFO] Annotated {int(on.sum())} loci: {int((is_prom & on).sum())} promoter CREs | "
                  f"{n_assigned}/{int((~is_prom & on).sum())} non-promoter CREs assigned to a "
                  f"top-'{key}' promoter gene → vp.{name}.")
        return self

    # ── hubs ──────────────────────────────────────────────────────────────
    def strength(self, key: str = "w", name: str = "strength", *, verbose: bool = True) -> "Architecture":
        """Sum of incident ``ep[key]`` per vertex (self-loops twice) into ``vp[name]``."""
        if key not in self.ep:
            raise ValueError(f"edge column {key!r} not found; have: {', '.join(self.ep) or 'none'}")
        n = len(self._loci)
        w = self.ep[key]
        self.vp[name] = _own(np.bincount(self._src, w, n) + np.bincount(self._tgt, w, n))
        if verbose:
            print(f"[INFO] Summed ep.{key} → vp.{name} (node strength).")
        return self

    def _knee(self, key: str, verbose: bool):
        """(cutoff, rows with vp[key] > 0 by value descending) of the slope-1 knee."""
        from .se import knee
        v = np.asarray(self.vp[key], float)
        cutoff, rows = knee(v)
        if verbose and len(rows):
            ys = v[rows][::-1]
            m, i = len(ys), len(ys) - cutoff
            print(f"[INFO] Slope-1 on vp.{key} (value≈{(ys[i] if i < m else ys[-1]):.3g} at cutoff): "
                  f"cutoff at {cutoff}/{m} ({100 * cutoff / m:.1f}%)")
        return cutoff, np.asarray(rows, np.int64)

    def elbow(self, key: str, *, verbose: bool = True):
        """Slope-1 knee on the sorted ``vp[key]`` curve: (cutoff, uids sorted by value, descending)."""
        cutoff, rows = self._knee(key, verbose)
        return cutoff, self._loci.uid[rows].tolist()

    def prime_hubs(self, key: str = "w", gene: str = "gene", *, verbose: bool = True) -> "Architecture":
        """Hub CREs above the slope-1 knee of their strength: ``vp.primehub`` (bool) and
        ``vp.primehub_rank`` (1-based rank by strength, −1 for rows without strength)."""
        for req in ("annot", gene):
            if req not in self.vp:
                raise ValueError(f"vp.{req} missing — run annotate() first.")
        sname = "strength" if key == "w" else "strength_" + key.replace("n_", "")
        if sname not in self.vp:
            self.strength(key=key, name=sname, verbose=False)
        cutoff, rows = self._knee(sname, False)
        n = len(self._loci)
        hub = np.zeros(n, bool)
        hub[rows[:cutoff]] = True
        rank = np.full(n, -1, np.int64)
        rank[rows] = np.arange(1, len(rows) + 1)
        self.vp.primehub = _own(hub)
        self.vp.primehub_rank = _own(rank)
        if verbose:
            hr = rows[:cutoff]
            prom = np.char.find(np.asarray(self.vp.annot, str)[hr], "Promoter") >= 0
            names = np.asarray(self.vp[gene], object)[hr]
            n_genes = len({x for x in names.tolist() if x})
            print(f"[INFO] Prime hubs on vp.{sname}: {cutoff}/{len(rows)} hubs ({int(prom.sum())} promoters, "
                  f"{int((~prom).sum())} enhancers), {n_genes} prime genes → vp.primehub, vp.primehub_rank")
        return self

    # ── graph algorithms: graph-tool ─────────────────────────────────────
    def graph(self, vprops=()):
        """The graph-tool Graph (cached): vertex i = Loci row i, every edge (cis + trans), edge columns
        as edge properties re-synced on every call, numeric ``vprops`` copied too."""
        if self._gt is None:
            import graph_tool.all as gt
            g = gt.Graph(directed=False)
            g.add_vertex(len(self._loci))
            g.add_edge_list(np.column_stack([self._src, self._tgt]))
            self._gt = g
        g = self._gt
        for k, v in self.ep.items():
            if k not in g.ep:
                g.ep[k] = g.new_ep("double")
            g.ep[k].a[:] = v
        for k in vprops:
            g.vp[k] = g.new_vp("double", vals=np.asarray(self.vp[k], float))
        return g

    def components(self, name: str = "component") -> np.ndarray:
        """Connected component per vertex, numbered by first row (rows without links get -1); stored
        as ``vp[name]``."""
        import graph_tool.all as gt
        comp, _ = gt.label_components(self.graph())
        c = _own(_first_rank(np.asarray(comp.a, np.int64), self.degree > 0))
        self.vp[name] = c
        return c

    def pagerank(self, weight=None, *, damping: float = 0.85, name: str = "pagerank") -> np.ndarray:
        """PageRank per vertex (``weight`` = an edge column, a per-edge array or None), stored as
        ``vp[name]``."""
        import graph_tool.all as gt
        g = self.graph()
        w = None
        if weight is not None:
            w = g.new_ep("double", vals=np.asarray(self.ep[weight] if isinstance(weight, str) else weight,
                                                   np.float64))
        pr = gt.pagerank(g, damping=damping, weight=w, epsilon=1e-10)
        p = _own(np.array(pr.a, np.float64))
        self.vp[name] = p
        return p

    def to_scipy(self, weight: Optional[str] = "w"):
        """Symmetric CSR adjacency over the Loci rows (``weight=None``: 1 per edge; a self-loop puts
        2w on the diagonal)."""
        from scipy.sparse import coo_matrix
        n = len(self._loci)
        if weight is None:
            w = np.ones(self.n_links)
        else:
            if weight not in self.ep:
                raise ValueError(f"edge column {weight!r} not found; have: {', '.join(self.ep) or 'none'}")
            w = self.ep[weight]
        r = np.concatenate([self._src, self._tgt])
        c = np.concatenate([self._tgt, self._src])
        return coo_matrix((np.concatenate([w, w]), (r, c)), shape=(n, n)).tocsr()

    def draw(self, region, **kw):
        """Draw the subgraph of a region; see :func:`genomeblocks.architecture_draw.draw`."""
        from .architecture_draw import draw
        return draw(self, region, **kw)

    def draw_tables(self, region, **kw):
        """The node and edge tables :meth:`draw` draws; see
        :func:`genomeblocks.architecture_draw.draw_tables`."""
        from .architecture_draw import draw_tables
        return draw_tables(self, region, **kw)

    # ── tables out ────────────────────────────────────────────────────────
    def edges_frame(self):
        """One row per edge: src / tgt rows, uids, chromosomes, cis, edge columns."""
        import pandas as pd
        L = self._loci
        d = {"src": self._src, "tgt": self._tgt, "uid1": L.uid[self._src], "uid2": L.uid[self._tgt],
             "chrom1": L.chroms[self._src], "chrom2": L.chroms[self._tgt], "cis": self.is_cis}
        d.update(self.ep)
        return pd.DataFrame(d)

    def to_pandas(self):
        """The edge table as a DataFrame (same as :meth:`edges_frame`)."""
        return self.edges_frame()

    def to_arrow(self):
        """The edge table as a pyarrow Table."""
        import pyarrow as pa
        return pa.Table.from_pandas(self.edges_frame(), preserve_index=False)

    def to_polars(self):
        import polars as pl
        return pl.from_arrow(self.to_arrow())

    @property
    def columns(self) -> list:
        return ["src", "tgt", "uid1", "uid2", "chrom1", "chrom2", "cis"] + list(self.ep)

    @property
    def shape(self):
        return (self.n_links, len(self.columns))

    def head(self, n: int = 5):
        return self.edges_frame().head(n)

    def tail(self, n: int = 5):
        return self.edges_frame().tail(n)

    def _summary(self, key: Optional[str]) -> list:
        b = self._block_ranges()
        rows = [("name", self.name), ("loci (vertices)", len(self._loci)), ("loci with links", self.n_loci),
                ("edges", self.n_links), ("cis edges", self.n_links - self.n_trans), ("trans edges", self.n_trans),
                ("cis blocks (chromosomes)", len(b) - 1),
                ("edge columns", ", ".join(self.ep) or "—"), ("vertex columns", ", ".join(self.vp) or "—")]
        if key is not None:
            v = self.ep[key]
            q = np.percentile(v, [0, 25, 50, 75, 100]) if len(v) else [np.nan] * 5
            rows += [(f"{key} {lab}", float(x)) for lab, x in zip(("min", "25 %", "median", "75 %", "max"), q)]
        return rows

    def describe(self, *, by: Optional[str] = None, key: Optional[str] = None):
        """One-table summary: loci, linked loci, edges (cis / trans / blocks), columns; ``key`` adds the
        distribution of ``ep[key]``, ``by`` gives one column per value of ``vp[by]``."""
        import pandas as pd
        if key is not None and key not in self.ep:
            raise ValueError(f"edge column {key!r} not found; have: {', '.join(self.ep) or 'none'}")
        if by is not None and by not in self.vp:
            raise ValueError(f"vertex column {by!r} not found; have: {', '.join(self.vp) or 'none'}")
        if by is None:
            rows = self._summary(key)
            return pd.DataFrame({"": [k for k, _ in rows], "value": pd.array([v for _, v in rows], dtype=object)}
                                ).set_index("").rename_axis(None)
        cols = {}
        for v in np.unique(np.asarray(self.vp[by])).tolist():
            rows = self.subgraph(vp=by, values=[v])._summary(key)
            cols[v] = pd.array([x for _, x in rows], dtype=object)
        index = [k for k, _ in self._summary(key)]
        return pd.DataFrame(cols, index=index)

    summary = describe

    def vertices_frame(self, linked: bool = True):
        """One row per vertex (with links, unless ``linked=False``): coordinates, uid and every vertex
        column."""
        rows = np.flatnonzero(self.degree > 0) if linked else np.arange(len(self._loci))
        df = self._loci.take(rows).to_pandas(uid=True)
        df.index = rows
        for k, v in self.vp.items():
            df[k] = np.asarray(v)[rows]
        return df

    def to_frame(self):
        """Vertex table for vertices with links (uid + vertex columns)."""
        import pandas as pd
        rows = np.flatnonzero(self.degree > 0)
        d = {"uid": self._loci.uid[rows]}
        d.update({k: np.asarray(v)[rows] for k, v in self.vp.items()})
        return pd.DataFrame(d)

    # ── set operations (edge keys) ────────────────────────────────────────
    def _keyset(self):
        return self._src.astype(np.int64) * len(self._loci) + self._tgt

    def __or__(self, other: "Architecture") -> "Architecture":
        if not isinstance(other, Architecture):
            return NotImplemented
        if other.loci is not self._loci:
            raise ValueError("A | B needs both graphs on the same Loci object (rows are the join key)")
        k = np.concatenate([self._keyset(), other._keyset()])
        _, first = np.unique(k, return_index=True)
        first.sort()                                     # A's edges first, then B's new ones
        keys = list(self.ep) + [e for e in other.ep if e not in self.ep]
        ep = {e: np.concatenate([self.ep[e] if e in self.ep else np.zeros(self.n_links),
                                 other.ep[e] if e in other.ep else np.zeros(other.n_links)])[first]
              for e in keys}
        src = np.concatenate([self._src, other.src])[first]
        tgt = np.concatenate([self._tgt, other.tgt])[first]
        A = Architecture(self._loci, src, tgt, ep=ep, name=f"{self.name}|{other.name}")
        A._bin_size = self._bin_size if self._bin_size == other.bin_size else None
        return A

    def __and__(self, other: "Architecture") -> "Architecture":
        if not isinstance(other, Architecture):
            return NotImplemented
        if other.loci is not self._loci:
            raise ValueError("A & B needs both graphs on the same Loci object (rows are the join key)")
        keep = np.isin(self._keyset(), other._keyset())
        v = self._view(np.flatnonzero(keep), f"{self.name}&{other.name}")
        v.vp = Props({})
        return v

    def copy(self) -> "Architecture":
        """A new graph on the same read-only arrays, with its own ``ep`` / ``vp`` mappings."""
        v = Architecture.__new__(Architecture)
        v._loci, v.name = self._loci, self.name
        v._src, v._tgt = self._src, self._tgt
        v.ep = _EdgeProps(self.ep)
        v.vp = Props(self.vp)
        v._bin_size = self._bin_size
        v._reset()
        return v

    # ── persistence: parquet tables + a small json ───────────────────────
    def save(self, path: str):
        """``path/`` gets vertices.parquet (Loci + vp), edges.parquet (src, tgt, ep), meta.json."""
        import json
        import pyarrow as pa
        import pyarrow.parquet as pq
        os.makedirs(path, exist_ok=True)
        vt = self._loci.to_arrow()
        for k, v in self.vp.items():
            vt = vt.append_column(f"vp:{k}", pa.array(v))
        pq.write_table(vt, os.path.join(path, "vertices.parquet"))
        et = pa.table({"src": self._src, "tgt": self._tgt, **{f"ep:{k}": v for k, v in self.ep.items()}})
        pq.write_table(et, os.path.join(path, "edges.parquet"))
        meta = {"name": self.name, "format": _FORMAT, "bin_size": self._bin_size}
        fit = getattr(self, "fit", None)
        if fit is not None:
            meta["fit"] = {k: (float(v) if np.isfinite(v) else None) for k, v in fit.items()}
        with open(os.path.join(path, "meta.json"), "w") as f:
            json.dump(meta, f)

    @classmethod
    def load(cls, path: str, *, genome=None) -> "Architecture":
        """Read a directory written by :meth:`save` (a fresh ``Genome`` unless ``genome`` is given)."""
        import json
        import pyarrow.parquet as pq
        with open(os.path.join(path, "meta.json")) as f:
            meta = json.load(f)
        if meta.get("format") != _FORMAT:
            raise ValueError(f"{path}: format {meta.get('format')!r} is not {_FORMAT!r}; rebuild the graph "
                             f"(Architecture.make) and save it with this version")
        vfile = os.path.join(path, "vertices.parquet")
        vt = pq.read_table(vfile)
        vp_cols = [c for c in vt.column_names if c.startswith("vp:")]
        L = Loci.load(vfile, genome=genome)
        for c in vp_cols:
            L.cols.pop(c, None)
        L._sorted = True
        vp = {c[3:]: vt.column(c).to_numpy(zero_copy_only=False) for c in vp_cols}
        et = pq.read_table(os.path.join(path, "edges.parquet"))
        ep = {c[3:]: et.column(c).to_numpy() for c in et.column_names if c.startswith("ep:")}
        A = cls(L, et.column("src").to_numpy(), et.column("tgt").to_numpy(), ep=ep, vp=vp,
                name=meta.get("name", "Architecture"), _canonical=True)
        bs = meta.get("bin_size")
        A._bin_size = None if bs is None else int(bs)
        if "fit" in meta:
            A.fit = {k: (np.nan if v is None else float(v)) for k, v in meta["fit"].items()}
        return A

    # ── display ───────────────────────────────────────────────────────────
    def __repr__(self):
        return (f"Architecture(name='{self.name}', loci={self.n_loci:,}, links={self.n_links:,} "
                f"[{self.n_links - self.n_trans:,} cis · {self.n_trans:,} trans], "
                f"edge_props=[{', '.join(self.ep)}], vertex_props=[{', '.join(self.vp)}])")

    def _repr_html_(self):
        from ._display import table_html
        b = self._block_ranges()
        rows = [[c, f"{lo:,}–{hi:,}", f"{hi - lo:,}"] for c, (lo, hi) in b.items() if c != "trans"]
        n_cis = len(rows)
        show = rows[:4] + [["⋮", "", ""]] + rows[-2:] if len(rows) > 6 else rows
        t0, t1 = b["trans"]
        show.append(["trans", f"{t0:,}–{t1:,}", f"{t1 - t0:,}"])
        mb = (self._src.nbytes + self._tgt.nbytes + sum(v.nbytes for v in self.ep.values())) / 1e6
        title = (f"Architecture '{self.name}' · {self.n_loci:,} loci with links · {self.n_links:,} edges "
                 f"({n_cis} cis blocks + trans) · {mb:.1f} MB")
        note = (f"edge columns: {', '.join(self.ep) or '—'}   ·   vertex columns: "
                f"{', '.join(self.vp) or '—'}   ·   vertex i = Loci row i")
        return table_html(title, ["block", "edge rows", "edges"], show, note=note)


def _pairs_of(bedpe, genome):
    """The loops of ``Architecture.make``: a ``Pairs`` as is, a path through ``Pairs.load`` (Parquet)
    or ``Pairs.make`` (BEDPE) on ``genome``."""
    from .bedpe import Pairs
    if isinstance(bedpe, Pairs):
        return bedpe
    if isinstance(bedpe, (str, os.PathLike)):
        p = os.fspath(bedpe)
        return Pairs.load(p, genome=genome) if p.endswith(".parquet") else Pairs.make(p, genome=genome)
    raise TypeError(f"bedpe is a BEDPE / Parquet path or a Pairs, not {type(bedpe).__name__}; build a Pairs "
                    f"from a frame with Pairs.from_frame")


def _centre_pairs(W: Loci, L: Loci, rows: np.ndarray):
    """(window row, CRE row) of every CRE of ``rows`` whose centre lies in a window of ``W``: the
    windows meet the distinct centres ``[c, c + 1)`` once, then each centre gives its CREs."""
    g = L.genome
    codes, cen = L.codes[rows], L.centers[rows]
    rk = g.rank[codes].astype(np.int64)
    o = np.lexsort((cen, rk))
    new = np.ones(len(o), bool)
    new[1:] = (rk[o][1:] != rk[o][:-1]) | (cen[o][1:] != cen[o][:-1])
    pt = np.cumsum(new) - 1                                    # point of each CRE, in o order
    first = o[new]
    P = Loci._new(g, _own(codes[first]), _own(cen[first]), _own(cen[first] + 1),
                  _own(np.zeros(len(first), np.int8)), is_sorted=True)
    wi, pi = W.overlap_pairs(P)
    ptr = np.searchsorted(pt, np.arange(len(first) + 1))       # CREs of point p: o[ptr[p]:ptr[p+1]]
    k, pos = _expand(ptr, pi)
    return wi[k], rows[o[pos]]

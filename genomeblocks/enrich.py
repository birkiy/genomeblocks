"""Which of many interval sets overlap a query more than expected: the question GIGGLE answers.

A :class:`Collection` holds thousands of interval sets (public ChIP-seq peak files, for example)
packed as one table on the genome axis: every interval of every set, in start order, with the
set it belongs to, and one metadata row per set. :func:`enrich` overlaps a query with the whole
collection in one pass of the library's interval kernel and scores every set with GIGGLE's
contingency table and statistics::

    import genomeblocks as gb
    from genomeblocks.enrich import Collection, enrich

    public = Collection.read("chipatlas/", meta="experiments.tsv", pattern=r"^[^.]+")
    public.save("chipatlas.collection")              # later: Collection.load(...) in seconds
    table = enrich(gb.Loci.read("sites.bed"), public)  # one row per set, best score first
"""
from __future__ import annotations

import json
import os
import re
from collections.abc import Mapping
from typing import Optional

import numpy as np

from . import _intervals as K
from ._props import own

__all__ = ["Collection", "enrich", "GENOME_SIZE"]

GENOME_SIZE = 3_095_677_412     # GIGGLE's default genome size (``giggle search -g``)

_SUFFIXES = (".bed", ".narrowpeak", ".broadpeak", ".gappedpeak", ".bedgraph", ".bdg")
_FIXED = ("name", "file", "n_set", "bases")      # the metadata columns every collection has
_FORMAT = "genomeblocks.Collection"
_INFO = "collection.json"
_ARRAYS = ("gs", "ge", "set", "reach")
_MASK = (np.int64(1) << K.STRIDE_BITS) - 1


# ── reading peak files ───────────────────────────────────────────────────────

def _is_bed(path) -> bool:
    low = os.path.basename(str(path)).lower().removesuffix(".gz").removesuffix(".bgz")
    return low.endswith(_SUFFIXES)


def _paths(source) -> list:
    """The files of a directory (its BED-like files, sorted), a glob (sorted), a path or a list."""
    if isinstance(source, (str, os.PathLike)):
        s = os.fspath(source)
        if os.path.isdir(s):
            files = sorted(os.path.join(s, f) for f in os.listdir(s) if _is_bed(f))
            if not files:
                raise ValueError(f"{s}: no BED-like file (.bed, .narrowPeak, .broadPeak, .bedGraph; .gz too) "
                                 f"in this directory")
            return files
        if any(c in s for c in "*?["):
            import glob
            files = sorted(glob.glob(s))
            if not files:
                raise ValueError(f"{s}: the pattern matches no file")
            return files
        return [s]
    return [os.fspath(p) for p in source]


def _set_name(path: str, pattern: Optional[str]) -> str:
    """The name of the set a file holds: its base name without ``.gz`` and the BED suffix, or what
    ``pattern`` finds in the base name (its first group, else the whole match)."""
    base = os.path.basename(path)
    if pattern is not None:
        m = re.search(pattern, base)
        if m is None:
            raise ValueError(f"{path}: pattern {pattern!r} finds no set name in {base!r}")
        return m.group(1) if m.groups() else m.group(0)
    for z in (".gz", ".bgz"):
        if base.lower().endswith(z):
            base = base[:-len(z)]
    low = base.lower()
    for suffix in _SUFFIXES:
        if low.endswith(suffix):
            return base[:-len(suffix)]
    return base


def _read_bed(path: str):
    """(chromosome names, code per row into them, starts, ends) of the first three columns."""
    import polars as pl
    from .backends.tables import _parse_error, read_text, sniff
    skip, ncol = sniff(path)
    if ncol == 0:
        return [], np.zeros(0, np.uint32), np.zeros(0, np.int64), np.zeros(0, np.int64)
    if ncol < 3:
        raise ValueError(f"{path}: expected a tab-separated BED with at least 3 columns (chrom, start, end); "
                         f"the first data line has {ncol}")
    df = read_text(path, [0, 1, 2], skip)
    chrom = df["c0"]
    if chrom.null_count():
        raise ValueError(f"{path}: {chrom.null_count()} rows have no chromosome name")
    names = chrom.unique(maintain_order=True).to_list()
    codes = chrom.cast(pl.Enum(names)).to_physical().to_numpy()
    try:
        starts, ends = (df[c].cast(pl.Int64).to_numpy() for c in ("c1", "c2"))
    except Exception as e:                           # noqa: BLE001 — polars has many error classes
        raise _parse_error(path, e) from None
    bad = np.flatnonzero((starts < 0) | (ends < starts))
    if len(bad):
        k = int(bad[0])
        raise ValueError(f"{path}: {len(bad)} rows have a negative start or an end before the start; the first "
                         f"is {names[codes[k]]}:{starts[k]}-{ends[k]} (data row {k + 1})")
    return names, codes, starts, ends


def _read_all(paths, workers):
    """``_read_bed`` of every path, in order, by ``workers`` threads. Polars parses and inflates a
    file without holding the GIL, so threads read files side by side (8 threads: about 3 ms a
    ChIP-Atlas file against 21 ms one at a time), with none of the hazards of forking a process
    whose polars thread pool is running."""
    if workers <= 1 or len(paths) < 2:
        return [_read_bed(p) for p in paths]
    from concurrent.futures import ThreadPoolExecutor
    with ThreadPoolExecutor(workers) as ex:
        return list(ex.map(_read_bed, paths))


# ── metadata ─────────────────────────────────────────────────────────────────

def _user_meta(meta, names: list):
    """The user's metadata as a frame aligned to ``names`` (None when there is none).

    ``meta``: a pandas (or polars) frame, a tab-separated file with a header, or a mapping
    ``{set name: {column: value}}``. The set name is the ``name`` column when there is one, else
    the frame's index (a mapping's keys; a file's first column)."""
    if meta is None:
        return None
    import pandas as pd
    if isinstance(meta, (str, os.PathLike)):
        meta = pd.read_csv(meta, sep="\t")
        if "name" not in meta.columns:
            meta = meta.set_index(meta.columns[0])
    elif isinstance(meta, Mapping):
        meta = pd.DataFrame.from_dict(dict(meta), orient="index")
    elif hasattr(meta, "to_pandas") and not isinstance(meta, pd.DataFrame):
        meta = meta.to_pandas()
    if not isinstance(meta, pd.DataFrame):
        raise TypeError(f"meta is a DataFrame, a mapping {{set name: {{column: value}}}} or a tab-separated file "
                        f"with a header, not {type(meta).__name__}")
    if "name" in meta.columns:
        meta = meta.set_index("name")
    key = meta.index.astype(str)
    if key.has_duplicates:
        raise ValueError(f"meta names a set more than once: {', '.join(map(repr, key[key.duplicated()][:3]))}")
    clash = [c for c in meta.columns if c in _FIXED]
    if clash:
        raise ValueError(f"meta has column{'s' if len(clash) > 1 else ''} {', '.join(map(repr, clash))}, which every "
                         f"collection fills itself ({', '.join(_FIXED)}); rename {'them' if len(clash) > 1 else 'it'}")
    meta = meta.set_axis(key)
    if len(meta.columns) and not key.isin(names).any():
        raise ValueError(f"no set name is among the meta names: sets {', '.join(map(repr, names[:3]))}, meta "
                         f"{', '.join(map(repr, key[:3]))}; pass pattern= to name the sets from their files")
    meta = meta.reindex(names).reset_index(drop=True)
    for c in meta.columns[meta.dtypes == object]:      # missing text is None, as parquet gives it back
        meta[c] = meta[c].astype(object).where(meta[c].notna(), None)
    return meta


# ── the collection ───────────────────────────────────────────────────────────

class Collection:
    """Many interval sets packed as one table.

    Every interval of every set sits on the genome axis (chromosome rank and position in one
    int64) with the number of the set it belongs to; ``meta`` holds one row per set: ``name``,
    ``file``, ``n_set`` (intervals), ``bases`` (sum of the lengths) and the user's columns. A set
    keeps every row of its file, repeats included, as GIGGLE does. The intervals are kept as the
    layers of the library's interval kernel (:class:`~genomeblocks._intervals.Layers`): a few
    layers in which starts and ends both ascend, then the rows nested deeper with the running
    maximum of their ends. A query asks every layer at once, so the overlaps of a query with all
    sets come from one pass, and a saved collection is loaded memory-mapped and queried without
    any building. Build one with :meth:`read`, keep it with :meth:`save` and :meth:`load`;
    :func:`enrich` scores a query against all sets. ``C["SRX..."]`` is one set as a
    :class:`~genomeblocks.Loci`; ``C[mask]`` (booleans, or a list of names / numbers) a smaller
    collection. Arrays are read-only."""

    __slots__ = ("_chroms", "_index", "_gs", "_ge", "_set", "_reach", "_blocks", "_meta", "_layers")

    def __init__(self, chroms, gs, ge, sets, reach, blocks, meta):
        self._chroms = tuple(chroms)
        self._index = {c: k for k, c in enumerate(self._chroms)}
        self._gs, self._ge, self._set, self._reach = gs, ge, sets, reach
        self._blocks = [int(b) for b in blocks]            # rows per layer, the deeper rows last
        self._meta = meta
        self._layers = None

    # ── construction ──────────────────────────────────────────────────────
    @classmethod
    def read(cls, source, meta=None, pattern: Optional[str] = None, *, workers: Optional[int] = None) -> "Collection":
        """Build a collection from peak files or from tables.

        ``source``: a directory (its ``.bed``, ``.narrowPeak``, ``.broadPeak``, ``.bedGraph`` files,
        ``.gz`` too, sorted by name), a glob, a list of paths, or a mapping ``{name: Loci}``. Only
        the first three columns of a file are read. A set is named by its file name without the
        suffixes, or by what the regular expression ``pattern`` finds in it (first group, else
        the whole match: ``r"^[^.]+"`` turns ``SRX123.20.bed.gz`` into ``SRX123``). ``meta``: a
        frame, a tab-separated file with a header, or a mapping ``{name: {column: value}}``,
        matched to the sets by name (a ``name`` column, else the index / first column); sets it
        does not name get missing values. Files are read by ``workers`` threads (default: the cpus
        this process may use, at most 8)."""
        if isinstance(source, Mapping):
            from .loci import Loci
            names, files, parts = [], [], []
            for name, L in source.items():
                if not isinstance(L, Loci):
                    raise TypeError(f"set {name!r}: expected a Loci, not {type(L).__name__}")
                names.append(str(name))
                files.append(L.filename or "")
                parts.append((list(L.assembly.names), L.codes, L.starts, L.ends))
        else:
            files = _paths(source)
            names = [_set_name(p, pattern) for p in files]
            if workers is None:
                from .backends.bigwig import _cpus
                workers = min(_cpus(), 8)
            parts = _read_all(files, int(workers))
        seen = set()
        dup = [n for n in names if n in seen or seen.add(n)]
        if dup:
            raise ValueError(f"{len(dup)} set names repeat ({', '.join(map(repr, dup[:3]))}): each set needs its own "
                             f"name; pass pattern= to take another part of the file name")
        return cls._pack(names, files, parts, _user_meta(meta, names))

    @classmethod
    def _pack(cls, names, files, parts, user):
        """The collection of the sets ``parts`` (chromosome names, codes, starts, ends per set)."""
        import pandas as pd
        from .assembly import _sort_key
        index = {}
        for chroms, *_ in parts:
            for c in chroms:
                index.setdefault(c, len(index))
        chroms = sorted(index, key=_sort_key)
        rank = np.empty(len(index), np.int64)
        rank[[index[c] for c in chroms]] = np.arange(len(chroms))
        sizes = np.array([len(p[2]) for p in parts], np.int64)
        n = int(sizes.sum())
        code, starts, ends = np.empty(n, np.int64), np.empty(n, np.int64), np.empty(n, np.int64)
        at = 0
        for (cn, c, s, e), k in zip(parts, sizes.tolist()):
            if k:
                lut = rank[[index[x] for x in cn]]
                code[at:at + k] = lut[c]
                starts[at:at + k], ends[at:at + k] = s, e
            at += k
        sets = np.repeat(np.arange(len(sizes), dtype=np.int32), sizes)
        bases = np.bincount(sets, weights=ends - starts, minlength=len(sizes)).astype(np.int64)
        meta = pd.DataFrame({"name": names, "file": files, "n_set": sizes, "bases": bases})
        if user is not None:
            meta = pd.concat([meta, user], axis=1)
        gs = code << K.STRIDE_BITS
        gs += starts
        ge = code << K.STRIDE_BITS
        ge += ends
        del code, starts, ends
        return cls._layered(chroms, gs, ge, sets, meta)

    @classmethod
    def _layered(cls, chroms, gs, ge, sets, meta) -> "Collection":
        """The collection of the intervals (axis starts, ends, set numbers; any order), stored as the
        layers of their start order."""
        if len(gs) > 1 and not K._in_start_order(gs, ge):
            order, gs, ge = K._start_order(gs >> K.STRIDE_BITS, gs & _MASK, gs, ge)
            sets = sets[order]
        L = K.Layers(gs, ge)
        blocks = [len(r) for r in L.ranks] + [len(L.rest)]
        if len(L.ranks) == 1 and not len(L.rest):            # one layer: already in its order
            reach = np.zeros(0, np.int64)
        else:
            pos = np.concatenate(L.ranks + [L.rest])
            gs, ge, sets = gs[pos], ge[pos], sets[pos]
            reach = np.array(L._rest[2]) if L._rest is not None else np.zeros(0, np.int64)
        return cls(chroms, own(gs), own(ge), own(sets), own(reach), blocks, meta)

    # ── keeping ───────────────────────────────────────────────────────────
    def save(self, path) -> str:
        """Write the collection to the folder ``path``: its interval arrays as ``.npy`` files (read
        back memory-mapped), the metadata as ``meta.parquet`` and the chromosome names and layer
        sizes in ``collection.json``. A folder that holds something else is refused."""
        path = os.fspath(path)
        if os.path.exists(path):
            if not os.path.isdir(path) or (os.listdir(path) and not os.path.exists(os.path.join(path, _INFO))):
                raise ValueError(f"{path}: exists and is not a saved collection; choose a new folder")
        os.makedirs(path, exist_ok=True)
        for name, a in zip(_ARRAYS, (self._gs, self._ge, self._set, self._reach)):
            np.save(os.path.join(path, f"{name}.npy"), np.asarray(a))
        self._meta.to_parquet(os.path.join(path, "meta.parquet"), index=False)
        with open(os.path.join(path, _INFO), "w") as f:
            json.dump({"format": _FORMAT, "version": 1, "chroms": list(self._chroms), "intervals": len(self._gs),
                       "sets": len(self._meta), "layers": self._blocks}, f)
        return path

    @classmethod
    def load(cls, path, *, mmap: bool = True) -> "Collection":
        """A collection written by :meth:`save`. With ``mmap=True`` the interval arrays are
        memory-mapped read-only: loading reads the metadata only, and a query reads the pages its
        lookups touch (from disk the first time, from the page cache after). ``mmap=False`` reads
        the arrays into memory in one sequential pass, which is faster on network storage when many
        queries follow."""
        import pandas as pd
        path = os.fspath(path)
        try:
            with open(os.path.join(path, _INFO)) as f:
                info = json.load(f)
        except FileNotFoundError:
            raise ValueError(f"{path}: not a saved collection (no {_INFO}); build one with Collection.read") from None
        if info.get("format") != _FORMAT:
            raise ValueError(f"{path}: {_INFO} is not a genomeblocks collection")
        arrays = [np.load(os.path.join(path, f"{n}.npy"), mmap_mode="r" if mmap else None) for n in _ARRAYS]
        if not mmap:
            own(*arrays)
        meta = pd.read_parquet(os.path.join(path, "meta.parquet"))
        return cls(info["chroms"], *arrays, info["layers"], meta)

    # ── the table ─────────────────────────────────────────────────────────
    def __len__(self) -> int:
        return len(self._meta)

    @property
    def names(self) -> list:
        """Set names, in set order."""
        return self._meta["name"].tolist()

    @property
    def meta(self):
        """One row per set (a pandas DataFrame, a copy): ``name``, ``file``, ``n_set``, ``bases`` and
        the user's columns."""
        return self._meta.copy()

    @property
    def chroms(self) -> tuple:
        """Chromosome names in natural order; ``codes`` index this tuple."""
        return self._chroms

    @property
    def n_intervals(self) -> int:
        return len(self._gs)

    @property
    def sets(self) -> np.ndarray:
        """Set number of each interval (read-only), in the collection's layer order, as ``codes``,
        ``starts`` and ``ends``."""
        return self._set

    @property
    def codes(self) -> np.ndarray:
        """Chromosome code of each interval (a new array)."""
        return np.asarray(self._gs) >> K.STRIDE_BITS

    @property
    def starts(self) -> np.ndarray:
        """Start of each interval (a new array)."""
        return np.asarray(self._gs) & _MASK

    @property
    def ends(self) -> np.ndarray:
        """End of each interval (a new array)."""
        return np.asarray(self._ge) - ((np.asarray(self._gs) >> K.STRIDE_BITS) << K.STRIDE_BITS)

    def _number(self, key) -> int:
        if isinstance(key, (int, np.integer)):
            k = int(key)
            if not -len(self) <= k < len(self):
                raise IndexError(f"set {k} out of range for a collection of {len(self)} sets")
            return k % len(self)
        hit = np.flatnonzero(self._meta["name"].to_numpy() == key)
        if not len(hit):
            raise KeyError(f"no set named {key!r}")
        return int(hit[0])

    def __getitem__(self, key):
        if isinstance(key, (str, int, np.integer)):
            return self._loci(self._number(key))
        key = np.asarray(key)
        if key.dtype == bool:
            if len(key) != len(self):
                raise IndexError(f"a mask of {len(key)} for a collection of {len(self)} sets")
            take = np.flatnonzero(key)
        else:
            take = np.array([self._number(k) for k in key.tolist()], np.int64)
        return self._take(take)

    def _loci(self, k: int):
        """Set ``k`` as a Loci in genome order, each interval once."""
        from .assembly import Assembly
        from .loci import Loci
        rows = np.flatnonzero(np.asarray(self._set) == k)
        gs, ge = np.asarray(self._gs)[rows], np.asarray(self._ge)[rows]
        code = gs >> K.STRIDE_BITS
        base = code << K.STRIDE_BITS
        return Loci(code.astype(np.int32), gs - base, ge - base, assembly=Assembly(self._chroms),
                    filename=str(self._meta["file"].iat[k]) or None, on_duplicate="first").sort()

    def _take(self, take) -> "Collection":
        """The sets ``take`` (numbers), renumbered in that order."""
        if len(np.unique(take)) != len(take):
            raise ValueError("a set is taken twice")
        lut = np.full(len(self), -1, np.int32)
        lut[take] = np.arange(len(take), dtype=np.int32)
        new = lut[np.asarray(self._set)]
        rows = np.flatnonzero(new >= 0)
        meta = self._meta.iloc[take].reset_index(drop=True)
        return Collection._layered(self._chroms, np.asarray(self._gs)[rows], np.asarray(self._ge)[rows], new[rows],
                                   meta)

    def __repr__(self) -> str:
        return f"Collection({len(self):,} sets, {self.n_intervals:,} intervals, {len(self._chroms)} chromosomes)"

    # ── overlap ───────────────────────────────────────────────────────────
    def _kernel_layers(self) -> K.Layers:
        """The stored layers as the kernel's :class:`~genomeblocks._intervals.Layers`, views of the
        arrays (nothing is built). Its row lookup is the set number, so a lookup answers with sets."""
        if self._layers is None:
            L = object.__new__(K.Layers)
            cut = np.cumsum([0] + self._blocks).tolist()
            *layers, rest = [slice(a, b) for a, b in zip(cut[:-1], cut[1:])]
            L.ranks = [self._set[s] for s in layers]
            L._cols = [(self._gs[s], self._ge[s]) for s in layers]
            L.rest = self._set[rest]
            L._rest = (self._gs[rest], self._ge[rest], self._reach) if len(self._reach) else None
            self._layers = L
        return self._layers

    def _met(self, query, closed: bool) -> list:
        """(query rows, sets) of every overlapping (query row, interval) pair, in blocks; ``closed``
        counts both ends of an interval as inside."""
        from .assembly import _check_names
        if not len(query) or not len(self._gs):
            return []
        names = query.assembly.names
        used = np.unique(query.codes)
        _check_names([names[c] for c in used.tolist()], list(self._chroms))
        lut = np.array([self._index.get(c, len(self._chroms)) for c in names], np.int64)  # absent: past every set
        qs = lut[query.codes] << K.STRIDE_BITS
        qe = qs + query.ends
        qs += query.starts
        if closed:                                   # [s, e] meets [s2, e2] iff [s - 1, e + 1) meets [s2, e2)
            qs -= 1
            qe += 1
        return self._kernel_layers()._pairs(qs, qe)

    def _row_sets(self, query) -> np.ndarray:
        """``query row * sets + set`` of every query row and set that overlap, each once, ascending."""
        S = len(self)
        key = np.concatenate([np.zeros(0, np.int64)] + [i * S + s for i, s in self._met(query, False)])
        key.sort()
        first = np.ones(len(key), bool)
        np.not_equal(key[1:], key[:-1], out=first[1:])
        return key[first]

    def _hits(self, query, closed: bool) -> np.ndarray:
        """Per set: the query rows that overlap it (``closed=False``), or every overlapping (query row,
        interval) pair with both ends counted as inside (``closed=True``, GIGGLE's count)."""
        S = len(self)
        if closed:
            return sum((np.bincount(s, minlength=S) for _, s in self._met(query, True)), np.zeros(S, np.int64))
        return np.bincount(self._row_sets(query) % S, minlength=S).astype(np.int64) if S else np.zeros(0, np.int64)

    def _sets_of(self, query):
        """A ``csr_array`` of one row per query row and one column per set, 1 (int64) where the row
        overlaps an interval of the set."""
        from scipy.sparse import csr_array
        S = len(self)
        row, col = np.divmod(self._row_sets(query), max(S, 1))
        ptr = np.concatenate([[0], np.cumsum(np.bincount(row, minlength=len(query)))])
        idx = np.int32 if max(S, len(col)) < 2**31 - 1 else np.int64
        return csr_array((np.ones(len(col), np.int64), col.astype(idx), ptr.astype(idx)), shape=(len(query), S))


# ── statistics ───────────────────────────────────────────────────────────────

_FACTORED = 104_729      # up to this population scipy's cdf and sf factor each term into primes, slowly


def _tail(k, M, D, N, up: bool) -> np.ndarray:
    """P(X >= k) (``up``) or P(X <= k) of each hypergeometric, 0 for a ``k`` past its range. ``k`` lies
    at the mode or on that side of it, so the terms fall from ``k`` outwards: up to a population of
    ``_FACTORED`` they are summed, each from the one before, until they no longer count."""
    from scipy.stats import hypergeom
    out = np.zeros(len(k))
    inside = k <= np.minimum(D, N) if up else k >= np.maximum(D + N - M, 0)
    big = np.flatnonzero(inside & (M > _FACTORED))
    args = M[big], D[big], N[big]
    out[big] = hypergeom.sf(k[big] - 1, *args) if up else hypergeom.cdf(k[big], *args)
    at = np.flatnonzero(inside & (M <= _FACTORED))
    p = np.exp(hypergeom.logpmf(k[at], M[at], D[at], N[at]))
    k, D, N, rest = (v[at].astype(np.float64) for v in (k, D, N, M - D - N))
    out[at] = p
    while len(at):
        if up:
            p = p * ((D - k) * (N - k) / ((k + 1) * (rest + k + 1)))
            k = k + 1
        else:
            p = p * (k * (rest + k) / ((D - k + 1) * (N - k + 1)))
            k = k - 1
        out[at] += p
        go = p > out[at] * 1e-17
        if not go.all():
            at, p, k, D, N, rest = (v[go] for v in (at, p, k, D, N, rest))
    return out


def _fisher_two(n11, n12, n21, n22, floor: float = 1e-200) -> np.ndarray:
    """Two-tailed Fisher p of each 2x2 table as GIGGLE's ``kt_fisher_exact`` gives it: the sum of the
    probabilities of the tables (same margins) at most as likely as the observed one, compared
    with a relative tolerance of 1e-8, the observed probability floored at 1e-200, capped at 1.
    ``floor=0`` leaves the observed probability as it is, which gives scipy's ``fisher_exact``.
    The hypergeometric is unimodal, so each tail ends at a boundary found by bisection
    (:func:`_tail`)."""
    from scipy.stats import hypergeom
    row, col = n11 + n12, n11 + n21
    n = row + n21 + n22
    lo, hi = np.maximum(row + col - n, 0), np.minimum(row, col)
    two = np.ones(len(n11))
    t = np.flatnonzero(lo < hi)
    if not len(t):
        return two
    M, D, N, x, lo, hi = n[t], col[t], row[t], n11[t], lo[t], hi[t]

    def f(k):
        return hypergeom.logpmf(k, M, D, N)

    lq = np.maximum(f(x), np.log(floor)) if floor else f(x)
    below, near = lq + np.log(0.99999999), lq + np.log(1.00000001)
    mode = np.clip((D + 1) * (N + 1) // (M + 2), lo, hi)

    def bisect(a, b, a_below):
        """Boundary between a and b (b - a >= 1): the last k with f below ``below`` going up from a
        (``a_below``) or the first one going down to b."""
        while True:
            go = np.flatnonzero(b - a > 1)
            if not len(go):
                return a, b
            m = (a[go] + b[go]) // 2
            low = f_at(m, go) < below[go]
            if a_below:
                a[go] = np.where(low, m, a[go])
                b[go] = np.where(low, b[go], m)
            else:
                b[go] = np.where(low, m, b[go])
                a[go] = np.where(low, a[go], m)

    def f_at(k, idx):
        return hypergeom.logpmf(k, M[idx], D[idx], N[idx])

    # left tail: tables lo .. kl, the first table at or above the tolerance added when it lies within it
    a, b = bisect(lo - 1, mode.copy(), True)
    take = (b <= hi) & (f(b) < near)
    left = _tail(np.where(take, b, a), M, D, N, up=False)
    # right tail: tables kr .. hi, likewise
    a, b = bisect(mode.copy(), hi + 1, False)
    take = (a >= lo) & (f(a) < near)
    right = _tail(np.where(take, a, b), M, D, N, up=True)
    two[t] = np.minimum(left + right, 1.0)
    return two


def _giggle(n11, n_query: int, q_mean: float, n_set, s_mean, genome_size: float):
    """(odds ratio, two-tailed p, combo score) per set: GIGGLE's table and statistics."""
    n12 = np.maximum(n_query - n11, 0)
    n21 = np.maximum(n_set - n11, 0)
    seen = n11 + n12 + n21
    comp = s_mean + q_mean
    with np.errstate(divide="ignore", invalid="ignore"):
        full = np.where(comp > 0, np.floor(np.maximum(seen, genome_size / np.where(comp > 0, comp, 1))), seen)
    n22 = np.maximum(full.astype(np.int64) - seen, 0)
    ratio = ((n11 + 1) / np.maximum(n12, 1)) / ((n21 + 1) / (n22 + 1))
    p = _fisher_two(n11, n12, n21, n22)
    log2fc = np.where(np.abs(ratio) < 1e-4, 0.0, np.log2(ratio))
    with np.errstate(divide="ignore"):
        score = log2fc * -np.log10(p) + 0.0            # + 0.0: a p of 1 scores 0, not -0
    return ratio, p, score


def enrich(query, collection: Collection, *, genome_size: Optional[int] = None, count: str = "rows"):
    """Score every set of ``collection`` for its overlap with ``query``: GIGGLE's ``search -s``.

    ``query`` is a :class:`~genomeblocks.Loci` (or a path :meth:`Loci.read` takes). The overlaps of
    the query with every set come from one pass of the interval kernel over the packed collection.
    ``count="rows"`` (default) counts the query rows that overlap at least one interval of the set
    (half-open intervals, as everywhere in genomeblocks). ``count="giggle"`` counts what GIGGLE
    counts: every overlapping (query row, set interval) pair, both ends of an interval inside it,
    so a query row touching a peak counts, and so does each repeat of a peak.

    The table of each set follows GIGGLE (``search.c``, version 0.6.3), with ``o`` the overlaps,
    ``n_q`` the query rows, ``n_s`` the set's intervals, ``m_q`` and ``m_s`` their mean lengths and
    ``G`` the genome size (``genome_size``, default GIGGLE's 3,095,677,412)::

        n11 = o                      n12 = max(n_q - o, 0)
        n21 = max(n_s - o, 0)        n22 = max(floor(max(n11 + n12 + n21, G / (m_q + m_s))) - (n11 + n12 + n21), 0)

        odds_ratio = ((n11 + 1) / max(n12, 1)) / ((n21 + 1) / (n22 + 1))
        p          = two-tailed Fisher exact test of the table (klib's kt_fisher_exact: tables at
                     most as likely as the observed one, relative tolerance 1e-8, observed
                     probability floored at 1e-200)
        score      = log2(odds_ratio) * -log10(p)     (0 when odds_ratio < 1e-4)

    n22 stands for the places in the genome where neither falls: the genome cut into pieces of
    the two mean lengths together. Returns a pandas DataFrame, one row per set, best score first:
    ``name``, ``overlaps``, ``n_set``, ``fraction`` (overlaps / query rows), ``odds_ratio``, ``p``,
    ``score``, then ``file``, ``bases`` and the collection's metadata columns. Query rows on
    chromosomes the collection lacks count in ``n_q`` and overlap nothing; chromosome names in
    another naming style (``1`` against ``chr1``) raise."""
    import pandas as pd
    from .loci import Loci
    if isinstance(query, (str, os.PathLike)):
        query = Loci.read(query)
    if not isinstance(query, Loci):
        raise TypeError(f"query is a Loci (or a BED path), not {type(query).__name__}")
    if not isinstance(collection, Collection):
        raise TypeError(f"collection is a Collection, not {type(collection).__name__}; build one with "
                        f"Collection.read or Collection.load")
    if count not in ("rows", "giggle"):
        raise ValueError(f"count is 'rows' or 'giggle', not {count!r}")
    G = GENOME_SIZE if genome_size is None else int(genome_size)
    if G <= 0:
        raise ValueError(f"genome_size must be positive, got {genome_size}")
    n_q = len(query)
    q_mean = float((query.ends - query.starts).mean()) if n_q else 0.0
    o = collection._hits(query, closed=count == "giggle")
    meta = collection._meta
    n_set = meta["n_set"].to_numpy(np.int64)
    s_mean = np.divide(meta["bases"].to_numpy(np.float64), n_set, out=np.zeros(len(n_set)), where=n_set > 0)
    ratio, p, score = _giggle(o, n_q, q_mean, n_set, s_mean, float(G))
    out = pd.DataFrame({"name": meta["name"].to_numpy(), "overlaps": o, "n_set": n_set,
                        "fraction": o / n_q if n_q else np.zeros(len(o)), "odds_ratio": ratio, "p": p,
                        "score": score})
    rest = meta.drop(columns=["name", "n_set"])
    out = pd.concat([out, rest], axis=1)
    return out.sort_values("score", ascending=False, kind="stable").reset_index(drop=True)

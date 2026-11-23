"""bigWig signal over a Loci, as a cube of (rows x tracks x bins), its numeric
summaries, TMM scaling and the bigWig writer.

    S = signal(cre, ["atac.bw", "h3k27ac.bw"], n_bins=200, flank=3000)
    profiles(cre, S, groups={"up": up})          # the curves plot_profiles draws
    order_rows(cre, S, groups={"up": up})        # the rows plot_heatmap draws

Row ``i`` of the cube is row ``i`` of the Loci (rows on chromosomes a bigWig
lacks stay 0), so it lines up with every other table built from them. Rows on
the ``-`` strand are read 5'->3' (bins reversed). Files are read with
pybigtools; every statistic is base-exact. matplotlib-free: the figures live
in :mod:`genomeblocks.signal_draw`.
"""
from __future__ import annotations

import os
import shutil
from typing import List, Tuple

import numpy as np

from ._cores import cores, half_cores

_LOCI_HINT = "build one with Loci.make, Loci.from_frame or Loci.from_records"
_AGGS = ("mean", "min", "max", "sum", "std", "coverage")


def _need_loci(x, what: str = "loci"):
    from .loci import Loci
    if not isinstance(x, Loci):
        raise TypeError(f"{what} must be a Loci, not {type(x).__name__}: {_LOCI_HINT}")
    return x


class _Progress:
    """Progress of a long call: ``True`` a tqdm bar, a callable ``(done, total)``, ``None`` silent."""
    __slots__ = ("_bar", "_fn", "_done", "_total")

    def __init__(self, progress, total: int):
        self._bar, self._fn, self._done, self._total = None, None, 0, None if total is None else int(total)
        if progress is True:
            from tqdm import tqdm
            self._bar = tqdm(total=self._total, dynamic_ncols=True)
        elif callable(progress):
            self._fn = progress
        elif progress is not None and progress is not False:
            raise TypeError(f"progress must be None, True or a callable(done, total), "
                            f"not {type(progress).__name__}")

    def update(self, k: int) -> None:
        self._done += int(k)
        if self._bar is not None:
            self._bar.update(int(k))
        elif self._fn is not None:
            self._fn(self._done, self._total)

    def close(self) -> None:
        if self._bar is not None:
            self._bar.close()


def _progress(progress, total: int) -> _Progress:
    """One progress reporter for ``progress=None | True | callable(done, total)``."""
    return _Progress(progress, total)


def _available_ram_bytes() -> int:
    """Best-effort available physical RAM in bytes."""
    try:
        return os.sysconf("SC_PAGE_SIZE") * os.sysconf("SC_AVPHYS_PAGES")
    except (ValueError, AttributeError, OSError):
        return shutil.disk_usage("/").free


def _even_ranges(total: int, n_chunks: int) -> List[Tuple[int, int]]:
    """Split [0, total) into at most ``n_chunks`` non-empty contiguous ranges."""
    n_chunks = max(1, min(n_chunks, total))
    base, rem = divmod(total, n_chunks)
    ranges, off = [], 0
    for i in range(n_chunks):
        step = base + (1 if i < rem else 0)
        if step == 0:
            break
        ranges.append((off, off + step))
        off += step
    return ranges


def _windows(starts, ends, flank, span):
    """Per row: the window ``[left, right)`` to read. Windows are not clipped:
    the handle bins a window that leaves the chromosome over the full grid
    (bases outside have no data), so edge bins keep the signal they have."""
    if span:
        return starts, ends
    c = (starts + ends) // 2
    return c - flank, c + flank


def _extract(cube, h, t, names, codes, left, right, minus, lo, hi, n_bins, agg):
    """Fill ``cube[lo:hi, t, :]`` from handle ``h``: one base-exact binned read per
    row whose chromosome the file has; ``-`` strand rows are written reversed."""
    sizes = h.chroms()
    has = np.fromiter((n in sizes for n in names), bool, len(names))
    c, a, b = codes[lo:hi], left[lo:hi], right[lo:hi]
    ok = np.flatnonzero(has[c] & (b > a))
    if not len(ok):
        return
    fwd, rev = slice(None), slice(None, None, -1)
    chroms = np.asarray(names, dtype=object)[c[ok]].tolist()
    order = [rev if m else fwd for m in minus[lo:hi][ok].tolist()]
    stats = h.stats_array
    for r, ch, s, e, o in zip((ok + lo).tolist(), chroms, a[ok].tolist(), b[ok].tolist(), order):
        cube[r, t, o] = stats(ch, s, e, n_bins=n_bins, stat=agg, missing=0.0)


def _mp_worker(paths, shm_name, shape, dtype_str, names, codes_b, left_b, right_b, minus_b,
               t_lo, t_hi, lo, hi, n_bins, agg):
    """Process-pool worker: attach the shared cube, extract tracks [t_lo, t_hi) of rows [lo, hi), detach."""
    from multiprocessing import shared_memory
    from .backends.bigwig import open_bigwig
    codes = np.frombuffer(codes_b, dtype=np.int64)
    left = np.frombuffer(left_b, dtype=np.int64)
    right = np.frombuffer(right_b, dtype=np.int64)
    minus = np.frombuffer(minus_b, dtype=bool)
    shm = shared_memory.SharedMemory(name=shm_name)
    try:
        cube = np.ndarray(shape, dtype=np.dtype(dtype_str), buffer=shm.buf)
        for t in range(t_lo, t_hi):
            h = open_bigwig(paths[t])
            try:
                _extract(cube, h, t, names, codes, left, right, minus, lo, hi, n_bins, agg)
            finally:
                h.close()
    finally:
        shm.close()


def _tracks(bigwigs) -> list:
    if isinstance(bigwigs, dict):
        return list(bigwigs.values())
    if isinstance(bigwigs, (str, os.PathLike)) or not hasattr(bigwigs, "__iter__"):
        return [bigwigs]
    return list(bigwigs)


def _is_path(t) -> bool:
    return isinstance(t, (str, os.PathLike))


def signal(loci, bigwigs, *, n_bins: int = 200, flank: int = 3_000, agg: str = "mean", dtype=np.float32,
           progress=None, workers: int | None = 1, span: bool = False, verbose: bool = True) -> np.ndarray:
    """bigWig signal of every row: a new ``(rows, tracks, bins)`` array.

    Args:
        loci: a ``Loci``.
        bigwigs: one bigWig or several: paths, open pybigtools readers or
            ``PyBigToolsHandle`` (left open), or a ``{name: path}`` dict (tracks in its order).
        n_bins: bins per row (the bin rule of ``PyBigToolsHandle.stats_array``).
        flank: bp each side of the centre ``(start + end) // 2`` (ignored with ``span=True``).
        agg: 'mean' | 'min' | 'max' | 'sum' | 'std' | 'coverage', always base-exact.
        progress: None (silent), True (a tqdm bar) or ``callable(done, total)`` over rows x tracks.
        workers: 1 (default) reads in this process; >1 that many processes writing into a
            shared-memory cube (paths only); None half the cores. Capped by the job size and
            the core count; the result does not depend on it.
        span: bin the whole ``[start, end)`` instead of centre ± flank.

    A statistic is taken over the bases of a bin that have data (bases without data or outside
    the chromosome are left out of it); a bin with no data reads 0, and so does a row on a
    chromosome a bigWig lacks (one ``UserWarning`` with the count). ``-`` strand rows are read
    5'->3': bin 0 is the window's right end.
    """
    from .backends.bigwig import open_bigwig
    from .genome import _check_names
    L = _need_loci(loci)
    if agg not in _AGGS:
        raise ValueError(f"agg must be one of {', '.join(_AGGS)}, got {agg!r}")
    tracks = _tracks(bigwigs)
    n_loci, n_tracks, n_bins = len(L), len(tracks), int(n_bins)
    if n_loci == 0:
        raise ValueError("No loci provided.")
    if n_tracks == 0:
        raise ValueError("No bigWig provided.")
    need = n_loci * n_tracks * n_bins * np.dtype(dtype).itemsize
    if need > 0.5 * _available_ram_bytes():
        raise MemoryError(f"The signal cube needs ~{need / 1e9:.1f} GB, over half of the available RAM; "
                          f"extract in chunks of rows (signal(L.take(rows), ...)).")
    if workers is None:
        workers = half_cores()
    if workers > 1 and not all(_is_path(t) for t in tracks):
        raise ValueError("workers > 1 needs bigWig paths (open handles cannot be shared between "
                         "processes); pass the file paths, or workers=1.")
    workers = max(1, min(workers, n_tracks * max(1, (n_loci + 999) // 1000), cores()))
    if verbose:
        print(f"[INFO] Extracting {n_tracks} bigwigs for {n_loci} loci into {n_bins} bins (span={span}, "
              f"agg='{agg}', workers={workers}).")
    names = list(L.genome.names)
    codes = np.asarray(L.codes, np.int64)
    rows_on = np.bincount(codes, minlength=len(names))
    on = {names[c]: int(rows_on[c]) for c in np.flatnonzero(rows_on).tolist()}       # name -> rows on it
    left, right = _windows(np.asarray(L.starts, np.int64), np.asarray(L.ends, np.int64), int(flank), span)
    minus = np.asarray(L.strands) == 2
    cube = np.zeros((n_loci, n_tracks, n_bins), dtype=dtype)
    hs = []
    try:
        if workers <= 1:
            hs.extend(open_bigwig(t) for t in tracks)
        lacking = []
        for t, src in enumerate(tracks):
            h = hs[t] if hs else open_bigwig(src)
            try:
                miss = _check_names(list(on), h.chroms())
            finally:
                if not hs:
                    h.close()
            if miss:
                n_miss = sum(on[m] for m in miss)
                lacking.append(f"{n_miss} on track {t} ({', '.join(miss[:3])}{', ...' if len(miss) > 3 else ''})")
        if lacking:
            import warnings
            warnings.warn("rows on chromosomes a bigWig lacks stay 0: " + "; ".join(lacking),
                          UserWarning, stacklevel=2)
        bar = _progress(progress, n_loci * n_tracks)
        try:
            if workers <= 1:
                step = 512
                for lo in range(0, n_loci, step):
                    hi = min(n_loci, lo + step)
                    for t, h in enumerate(hs):
                        _extract(cube, h, t, names, codes, left, right, minus, lo, hi, n_bins, agg)
                    bar.update((hi - lo) * n_tracks)
            else:
                _run_multiprocess(cube, [str(t) for t in tracks], names, codes, left, right, minus,
                                  n_bins, agg, workers, bar)
        finally:
            bar.close()
    finally:
        for src, h in zip(tracks, hs):
            if _is_path(src):
                h.close()
    return cube


def _run_multiprocess(cube, paths, names, codes, left, right, minus, n_bins, agg, workers, bar):
    from concurrent.futures import ProcessPoolExecutor, as_completed
    from multiprocessing import shared_memory
    n_loci, n_tracks = len(codes), len(paths)
    t_splits = min(workers, n_tracks)
    l_per_t = max(1, workers // t_splits)
    shm = shared_memory.SharedMemory(create=True, size=cube.nbytes)
    try:
        shared = np.ndarray(cube.shape, dtype=cube.dtype, buffer=shm.buf)
        shared[:] = 0
        blobs = (codes.tobytes(), np.ascontiguousarray(left, np.int64).tobytes(),
                 np.ascontiguousarray(right, np.int64).tobytes(), minus.tobytes())
        chunks = [(t_lo, t_hi, lo, hi) for t_lo, t_hi in _even_ranges(n_tracks, t_splits)
                  for lo, hi in _even_ranges(n_loci, l_per_t)]
        with ProcessPoolExecutor(max_workers=workers) as ex:
            futs = {ex.submit(_mp_worker, paths, shm.name, cube.shape, cube.dtype.str, names, *blobs,
                              t_lo, t_hi, lo, hi, n_bins, agg): (t_hi - t_lo) * (hi - lo)
                    for t_lo, t_hi, lo, hi in chunks}
            for f in as_completed(futs):
                f.result()
                bar.update(futs[f])
        cube[:] = shared
    finally:
        shm.close()
        shm.unlink()


# ── numeric twins of the figures ─────────────────────────────────────────────

def _blocks(loci, S, groups, sets):
    """Checked ``(S, block names, boolean masks)`` for a cube read over ``loci``."""
    from .signal_draw import group_mask
    _need_loci(loci)
    S = np.asarray(S)
    if S.ndim != 3 or S.shape[0] != len(loci):
        raise ValueError(f"S must be (rows, tracks, bins) with {len(loci)} rows, got shape {S.shape}")
    if groups is None:
        names = ["all"] if sets is None else list(sets)
        groups = {"all": np.ones(len(loci), dtype=bool)}
    else:
        names = list(groups) if sets is None else list(sets)
    for name in names:
        if name not in groups:
            raise ValueError(f"Group {name!r} not found in groups (have: {', '.join(map(str, groups))})")
    return S, names, [group_mask(loci, groups[name]) for name in names]


def _sample_labels(samples, n: int) -> list:
    if samples is None:
        return [f"track_{i}" for i in range(n)]
    samples = list(samples)
    if len(samples) != n:
        raise ValueError(f"samples must have length {n} (one label per track), got {len(samples)}")
    return samples


def _block_means(S, masks) -> Tuple[np.ndarray, np.ndarray]:
    """``(blocks, tracks, bins)`` mean of each block's rows (NaN for an empty block) and the row counts."""
    out = np.full((len(masks), S.shape[1], S.shape[2]), np.nan)
    n = np.zeros(len(masks), np.int64)
    for j, m in enumerate(masks):
        n[j] = int(np.count_nonzero(m))
        if n[j]:
            out[j] = S[m].mean(axis=0)
    return out, n


def profiles(loci, S: np.ndarray, *, groups: dict | None = None, sets: list[str] | None = None,
             samples: list[str] | None = None):
    """Mean profile of every block and track: the curves of ``plot_profiles`` and of the
    profile row of ``plot_heatmap``.

    Returns a long ``pandas.DataFrame``, one row per (block, track, bin) in ``sets`` order,
    then track, then bin: ``group``, ``track``, ``bin``, ``mean`` (NaN for an empty block),
    ``n_rows``.
    """
    import pandas as pd
    S, names, masks = _blocks(loci, S, groups, sets)
    labels = _sample_labels(samples, S.shape[1])
    means, n = _block_means(S, masks)
    nb, nt, k = S.shape[2], S.shape[1], len(names)
    return pd.DataFrame({
        "group": np.repeat(np.asarray(names, dtype=object), nt * nb),
        "track": np.tile(np.repeat(np.asarray(labels, dtype=object), nb), k),
        "bin": np.tile(np.arange(nb, dtype=np.int64), k * nt),
        "mean": means.ravel(),
        "n_rows": np.repeat(n, nt * nb),
    })


def order_rows(loci, S: np.ndarray, *, groups: dict | None = None, sets: list[str] | None = None,
               sort: str | None = "group") -> dict:
    """Row numbers of each block, top to bottom as ``plot_heatmap`` draws them.

    ``sort="group"`` (or ``"global"``, the same order): by the row mean over tracks and bins,
    descending (ties in ``np.argsort`` order, reversed); ``None``: row order.
    """
    if sort not in ("group", "global", None):
        raise ValueError(f"sort must be 'group', 'global' or None, got {sort!r}")
    S, names, masks = _blocks(loci, S, groups, sets)
    vals = S.mean(axis=(1, 2)) if sort is not None else None
    out = {}
    for name, m in zip(names, masks):
        rows = np.flatnonzero(m).astype(np.int64)
        out[name] = rows[np.argsort(vals[rows])[::-1]] if vals is not None else rows
    return out


# ── normalisation ────────────────────────────────────────────────────────────

def tmm(cube: np.ndarray) -> np.ndarray:
    """TMM-normalise a (rows x tracks x bins) cube: per-track edgeR TMM factors of the row
    means and library-size scaling (counts per million), so tracks become comparable.
    Returns a new cube; tracks without signal stay 0 (``UserWarning``)."""
    from ._norm import lib_sizes, tmm_factors
    cube = np.asarray(cube)
    if cube.ndim != 3:
        raise ValueError(f"tmm needs a (rows, tracks, bins) cube, got shape {cube.shape}")
    means = np.nanmean(cube, axis=2)
    lib_size = lib_sizes(means)                          # summed as inside tmm_factors
    has = lib_size > 0
    if not has.any():
        raise ValueError("tmm: every track is empty (no signal in any region)")
    if not has.all():
        import warnings
        warnings.warn(f"tmm: track(s) {np.flatnonzero(~has).tolist()} have no signal and are left at 0",
                      UserWarning, stacklevel=2)
    scale = np.zeros(cube.shape[1])
    factors = tmm_factors(means[:, has], trim_lfc=0.3, trim_mag=0.05)
    scale[has] = 1.0 / (factors * lib_size[has] / 1_000_000)
    return cube * scale[None, :, None]


# ── writing ──────────────────────────────────────────────────────────────────

def _write_bigwig(path, sizes, chunks) -> str:
    """Write ``chunks`` — ``(chrom, starts, ends, values)`` arrays, sorted and non-overlapping within each
    chromosome — as a bigWig with pybigtools. Chromosomes go in name order (``sort -k1,1``, what bigWig
    writers expect); a chromosome may come in several chunks, in position order."""
    import itertools
    import pybigtools
    sizes = {str(k): int(v) for k, v in sorted(sizes.items())}
    by = {}
    for c, s, e, v in chunks:
        if len(s):
            by.setdefault(str(c), []).append((s, e, v))
    missing = sorted(set(by) - set(sizes))
    if missing:
        raise ValueError(f"no size for chromosome(s) {', '.join(missing[:5])}: pass chrom_sizes")
    recs = itertools.chain.from_iterable(
        zip(itertools.repeat(c), np.asarray(s, np.int64).tolist(), np.asarray(e, np.int64).tolist(),
            np.asarray(v, np.float64).tolist())
        for c in sorted(by) for s, e, v in by[c])
    out = pybigtools.open(str(path), "w")
    out.write(sizes, recs)                      # write() closes the file
    return str(path)


def write_bigwig(loci, path: str, values, *, chrom_sizes=None) -> str:
    """Write one value per row of ``loci`` as a bigWig (bedGraph semantics: each row is an interval
    holding its value).

    Args:
        loci: a ``Loci``; strand is ignored.
        path: the bigWig to write.
        values: a column name of ``loci`` or an array with one value per row. Rows whose value is NaN
            are left out (no data there).
        chrom_sizes: a dict, a .chrom.sizes path or a ``Genome``; default the sizes ``loci``'s genome
            carries. Names in another style than the rows' raise ``ValueError``.

    Rows are written in chromosome-name, then start order; rows that overlap on a chromosome raise
    ``ValueError`` (a bigWig holds one value per base). Returns ``path``.
    """
    from .genome import _check_names, read_sizes
    L = _need_loci(loci)
    if isinstance(values, str):
        if values not in L.cols:
            raise KeyError(f"no column {values!r} (have {', '.join(L.cols) or 'none'})")
        v = np.asarray(L.cols[values], np.float64)
    else:
        v = np.asarray(values, np.float64).ravel()
        if len(v) != len(L):
            raise ValueError(f"values has {len(v)} entries for {len(L)} rows")
    sizes = read_sizes(chrom_sizes) if chrom_sizes is not None else dict(L.genome.sizes)
    if not sizes:
        raise ValueError("write_bigwig needs chromosome sizes: pass chrom_sizes (or a Loci whose Genome has them)")
    names = np.asarray(L.genome.names, dtype=object)
    keep = np.isfinite(v)
    codes, s, e, v = L.codes[keep], L.starts[keep], L.ends[keep], v[keep]
    if len(codes):
        _check_names(names[np.flatnonzero(np.bincount(codes, minlength=len(names)))].tolist(), sizes)
    rank = np.argsort(np.argsort(names, kind="stable"), kind="stable")    # code -> position in name order
    o = np.lexsort((s, rank[codes]))
    codes, s, e, v = codes[o], s[o], e[o], v[o]
    same = codes[1:] == codes[:-1]
    if np.any(same & (s[1:] < e[:-1])):
        i = int(np.flatnonzero(same & (s[1:] < e[:-1]))[0])
        raise ValueError(f"rows overlap ({names[codes[i]]}:{s[i]}-{e[i]} and {s[i + 1]}-{e[i + 1]}): a bigWig "
                         "holds one value per base; merge or average them first")
    cut = np.r_[0, np.flatnonzero(~same) + 1, len(codes)]
    chunks = []
    for a, b in zip(cut[:-1], cut[1:]):
        if a == b:
            continue
        c = str(names[codes[a]])
        if c in sizes and e[b - 1] > sizes[c]:
            raise ValueError(f"{c}:{s[b - 1]}-{e[b - 1]} ends past the chromosome ({sizes[c]:,} bp)")
        chunks.append((c, s[a:b], e[a:b], v[a:b]))
    return _write_bigwig(path, sizes, chunks)

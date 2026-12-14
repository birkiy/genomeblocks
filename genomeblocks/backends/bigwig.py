"""bigWig reading through pybigtools: one handle per file.

    h = open_bigwig("signal.bw")                   # path or an open pybigtools reader
    h.chroms()                                     # {chrom: size}
    h.summary()                                    # header mean, max, bases covered, zoom levels
    h.stats_array(chrom, start, end, n_bins=100, stat="mean", missing=0.0)
    h.stats_windows(chroms, starts, ends, n_bins=1, stat="mean", missing=0.0, workers=None)
    h.values(chrom, start, end)                    # per base, NaN where no data
    h.close()

``stat`` is one of mean, min, max, sum, std (population), coverage. Bin ``b``
of a window of ``n`` bases is ``[start + floor(n*b/n_bins), start + floor(n*(b+1)/n_bins))``
on every path, every statistic is base-exact (zoom levels are never read),
and bins without data are ``missing``. An already-open pybigtools reader is
accepted too, so signal extraction works on files a caller has opened
elsewhere.

``stats_windows`` is ``stats_array`` over many windows, row ``i`` of its result
the bins of window ``i``, bit for bit. It reads the windows grouped by
chromosome and in order, reads a run of adjacent windows of one width (the
tiles of ``Loci.tile_genome``) with one binned call, and with ``workers > 1``
reads in that many processes. Each bin is computed by pybigtools from the
records under it alone, so neither the runs nor the processes change a bit.
Calls from several threads that read in processes take turns.
"""
from __future__ import annotations

import os
import threading
from contextlib import contextmanager

import numpy as np

_NATIVE = {"mean": "mean", "min": "min", "max": "max", "sum": "sum",
           "coverage": "bin_covered", "cov": "bin_covered"}    # stat -> pybigtools summary
_STATS = set(_NATIVE) | {"std"}                                # pybigtools' std is not the population std
_RUN = 256      # windows per binned call at most: runs of 64 to 1,024 5 kb tiles read a dense bigWig 5-8%
                # faster than one call per chromosome, and a sparse one as fast (measured on mm10 H3K27ac tracks)
_AUTO = 8             # workers=None: at most this many processes,
_MIN_WINDOWS = 5_000  # none below this many windows (4,000 windows: 0.05 s in one process, 0.11 s in 8),
_PER_WORKER = 1_000   # else one per this many (8,000 windows: 0.34 s in one, 0.13 s in 8); a tile of a run
                      # costs about what a window read alone costs (39 us per 5 kb tile on a dense track)
_FORK = threading.Lock()    # held while a pool lives: one pool at a time (see _pool)


def _new_lock():
    global _FORK
    _FORK = threading.Lock()


if hasattr(os, "register_at_fork"):            # a child forked while another thread holds the lock gets
    os.register_at_fork(after_in_child=_new_lock)   # a free one (Windows has no fork)


def _cpus() -> int:
    """The cpus this process may use: its scheduler affinity, and ``SLURM_CPUS_PER_TASK`` when set."""
    try:
        n = len(os.sched_getaffinity(0))
    except AttributeError:                                  # no affinity outside Linux
        n = os.cpu_count() or 1
    slurm = os.environ.get("SLURM_CPUS_PER_TASK", "")
    return min(n, int(slurm)) if slurm.isdigit() and int(slurm) > 0 else n


def _daemonic() -> bool:
    """This process may not start processes: a worker of a ``multiprocessing.Pool`` is daemonic."""
    import multiprocessing
    return bool(multiprocessing.current_process().daemon)


def _check(n_bins, stat) -> int:
    n_bins = int(n_bins)
    if n_bins < 1:
        raise ValueError(f"n_bins must be at least 1, got {n_bins}")
    if stat not in _STATS:
        raise ValueError(f"unknown stat {stat!r}; use mean, min, max, sum, std or coverage")
    return n_bins


def _plan(codes, starts, ends, size, n_bins, stat, cap):
    """The reads of windows sorted by (chromosome, start): ``(first, count, native)`` per read, in
    order.

    A read is one window, or a run of adjacent windows of one width that each take pybigtools'
    binned call (inside the chromosome, ``n_bins`` dividing the width; never ``std``), read as
    one window of ``count * n_bins`` bins. No run is longer than ``cap`` windows. ``native`` says
    the read takes the binned call."""
    n = len(codes)
    width = ends - starts
    native = (stat in _NATIVE) & (width > 0) & (starts >= 0) & (ends <= size) & (width % n_bins == 0)
    new = np.ones(n, bool)
    if n > 1:
        new[1:] = ~(native[1:] & native[:-1] & (codes[1:] == codes[:-1]) & (starts[1:] == ends[:-1])
                    & (width[1:] == width[:-1]))
    new[::cap] = True
    first = np.flatnonzero(new)
    return first, np.diff(np.append(first, n)), native[first]


def _read_runs(h, chroms, starts, ends, counts, native, n_bins, stat, missing):
    """The bins of a list of reads (chromosome, start, end, windows, native) as ``(windows, n_bins)``:
    a native read is the call ``stats_array`` makes for it, the others are ``stats_array``."""
    out = np.empty(sum(counts) * n_bins)
    summary, values, at = _NATIVE.get(stat), h._h.values, 0
    for c, s, e, k, nat in zip(chroms, starts, ends, counts, native):
        n = k * n_bins
        out[at:at + n] = (values(c, s, e, bins=n, summary=summary, exact=True, fillna=missing) if nat
                          else h.stats_array(c, s, e, n_bins=n, stat=stat, missing=missing))
        at += n
    if summary == "bin_covered":                            # pybigtools gives 0, not fillna, without data; a
        out[out == 0] = missing                             # coverage read per base is never 0
    return out.reshape(-1, n_bins)


def _read_in_process(path, chroms, starts, ends, counts, native, n_bins, stat, missing):
    """``_read_runs`` in a worker process, on a handle of its own."""
    h = PyBigToolsHandle(path)
    try:
        return _read_runs(h, chroms, starts, ends, counts, native, n_bins, stat, missing)
    finally:
        h.close()


@contextmanager
def _pool(n: int):
    """A process pool of ``n`` workers, shut down on leaving. On Linux the workers are forked:
    they start in a tenth of a second, where a spawned worker spends seconds importing numpy. A
    worker opens a file with pybigtools, bins it with numpy and exits.

    A forked worker holds a copy of every process pool of the parent, and at exit it wakes each
    one, through a pipe guarded by a lock that the pool's thread in the parent may have held at
    the fork: a worker forked while another pool lived in another thread waited there forever,
    and the parent with it. So one lock is held from before the pool is made until its shutdown
    has returned, and calls from several threads take turns; a child forked meanwhile gets a
    lock of its own. The hazard that remains is a process pool of the caller's own, alive in
    another thread while this one forks. The fork warning of Python 3.12 is silenced inside the
    lock, since the filter is process-wide."""
    import multiprocessing
    import sys
    import warnings
    from concurrent.futures import ProcessPoolExecutor
    ctx = multiprocessing.get_context("fork" if sys.platform == "linux" else None)
    with _FORK, warnings.catch_warnings():                  # the workers fork as map submits
        warnings.filterwarnings("ignore", message=r".*use of fork\(\) may lead to deadlocks", category=DeprecationWarning)
        with ProcessPoolExecutor(n, mp_context=ctx) as ex:
            yield ex


def _reduce(vals, n_bins, stat, missing):
    """Bin per-base values (NaN = no data) by the documented bin rule.

    Bin ``b`` covers bases ``[floor(n*b/n_bins), floor(n*(b+1)/n_bins))``, so
    every base lies in exactly one bin. pybigtools computes its bin edges in
    floating point, so when ``n_bins`` does not divide ``n`` an edge can sit
    one base off; such windows are binned here. ``std`` is the population
    standard deviation; ``coverage`` is the fraction of the bin's bases with
    data; a bin without data is ``missing``.
    """
    n = vals.size
    if n == 0:
        return np.full(n_bins, missing, dtype=np.float64)
    edges = (np.arange(n_bins + 1, dtype=np.int64) * n) // n_bins
    lo, hi = edges[:-1], edges[1:]
    width = hi - lo
    finite = np.isfinite(vals)
    v = np.where(finite, vals, 0.0)
    cs = np.concatenate([[0.0], np.cumsum(v)])
    cc = np.concatenate([[0], np.cumsum(finite)])
    k = cc[hi] - cc[lo]                                        # bases with data per bin
    s = cs[hi] - cs[lo]
    with np.errstate(all="ignore"):
        if stat == "sum":
            out = s
        elif stat == "mean":
            out = s / k
        elif stat == "std":
            cs2 = np.concatenate([[0.0], np.cumsum(v * v)])
            m = s / k
            out = np.sqrt(np.maximum((cs2[hi] - cs2[lo]) / k - m * m, 0.0))
        elif stat in ("coverage", "cov"):
            out = k / width
        else:                                                  # min / max
            fill = np.inf if stat == "min" else -np.inf
            w = np.where(finite, vals, fill)
            red = np.minimum.reduceat if stat == "min" else np.maximum.reduceat
            out = red(w, np.minimum(lo, n - 1))
    out = np.asarray(out, np.float64)
    return np.where((k > 0) & (width > 0) & np.isfinite(out), out, missing)


class PyBigToolsHandle:
    """pybigtools: one FFI call per region does I/O, decompression and binning.

    The native binned call runs only where pybigtools' bins equal the bin rule
    (window inside the chromosome, ``n_bins`` dividing its length); every
    other window, and ``std``, is binned from NaN-padded per-base values:
    ``missing`` per bin, NaN per base. ``uncovered`` is left at its default,
    so bases without data stay out of every statistic."""
    __slots__ = ("_h", "_own", "_sizes", "_path")

    def __init__(self, src):
        import pybigtools
        self._own = isinstance(src, str) or hasattr(src, "__fspath__")
        self._path = os.fspath(src) if self._own else None
        self._h = pybigtools.open(str(src), "r") if self._own else src
        self._sizes = None

    def chroms(self):
        if self._sizes is None:
            self._sizes = dict(self._h.chroms())
        return self._sizes

    def summary(self):
        """Mean, maximum, bases covered and zoom-level count from the file header
        (written from the full-resolution data, so exact; no data block is read)."""
        info = self._h.info()
        s = info["summary"]
        return {"mean": float(s["mean"]), "max": float(s["max"]),
                "n_bases_covered": int(s["basesCovered"]), "n_zoom_levels": int(info["zoomLevels"])}

    def _inside(self, chrom, start, end):
        size = self.chroms().get(chrom)
        return size is not None and 0 <= start and end <= size

    def stats_array(self, chrom, start, end, *, n_bins=1, stat="mean", missing=0.0):
        start, end = int(start), int(end)
        n_bins = _check(n_bins, stat)
        n = end - start
        native = _NATIVE.get(stat)
        if native is not None and n > 0 and n % n_bins == 0 and self._inside(chrom, start, end):
            out = np.asarray(self._h.values(chrom, start, end, bins=n_bins, summary=native,
                                            exact=True, fillna=missing), np.float64)
            if native == "bin_covered":                        # pybigtools gives 0, not fillna, without data
                out[out == 0] = missing
            return out
        return _reduce(self.values(chrom, start, end), n_bins, stat, missing)

    def stats_windows(self, chroms, starts, ends, *, n_bins=1, stat="mean", missing=0.0, workers=None):
        """``stats_array`` of every window ``(chroms[i], starts[i], ends[i])``: a new
        ``(windows, n_bins)`` array whose row ``i`` equals ``stats_array`` of window ``i``, bit
        for bit, whatever ``workers``. A window on a chromosome the file lacks is ``missing``.

        ``workers`` reads in that many processes, each opening the file by its path. ``None`` (the
        default) chooses: one process below 5,000 windows (on chromosomes the file has; a tile of a
        run counts), else one process per 1,000 windows, up to the cpus this process may use (its
        scheduler affinity, and ``SLURM_CPUS_PER_TASK`` when set) and at most 8; one for a handle on
        an open pybigtools reader, which reads in this process only, and one inside a daemonic
        process (a worker of a ``multiprocessing.Pool``), which may not start processes of its own.
        Calls from several threads that read in processes take turns: one pool runs at a time."""
        n_bins = _check(n_bins, stat)
        if workers is not None:
            workers = int(workers)
            if workers < 1:
                raise ValueError(f"workers must be at least 1, got {workers}")
            if workers > 1 and self._path is None:
                raise ValueError("workers > 1 reads in other processes, which open the file by its path; this "
                                 "handle reads an open pybigtools reader: pass the path, or workers=1")
            if workers > 1 and _daemonic():
                raise ValueError("workers > 1 reads in other processes, and this process is a daemonic worker (of a "
                                 "multiprocessing.Pool), which may not start any: pass workers=1, or leave workers out")
        from ..assembly import _factorize
        starts, ends = np.asarray(starts, np.int64), np.asarray(ends, np.int64)
        n = len(starts)
        out = np.full((n, n_bins), float(missing))
        if not n:
            return out
        codes, names = _factorize(chroms)
        sizes = self.chroms()
        size = np.array([sizes.get(c, -1) for c in names], np.int64)[codes]
        rows = np.flatnonzero(size >= 0)                    # a chromosome the file lacks: missing
        rows = rows[np.lexsort((starts[rows], codes[rows]))]
        if not len(rows):
            return out
        c, s, e = codes[rows], starts[rows], ends[rows]
        if workers is None:                                 # a tile of a run costs what a lone window does
            workers = (1 if self._path is None or len(rows) < _MIN_WINDOWS or _daemonic()
                       else max(1, min(_cpus(), _AUTO, len(rows) // _PER_WORKER)))
        n_tasks = 1 if workers == 1 else min(len(rows), 4 * workers)
        cap = min(_RUN, -(-len(rows) // n_tasks))
        first, count, native = _plan(c, s, e, size[rows], n_bins, stat, cap)
        last = first + count - 1
        reads = (np.asarray(names, dtype=object)[c[first]], s[first], e[last], count, native)
        if workers == 1:
            out[rows] = _read_runs(self, *(x.tolist() for x in reads), n_bins, stat, missing)
            return out
        task = (first * n_tasks) // len(rows)               # reads of one task are adjacent
        cuts = np.flatnonzero(np.diff(task)) + 1
        jobs = [[x.tolist() for x in part] for part in zip(*(np.split(x, cuts) for x in reads))]
        with _pool(min(workers, len(jobs))) as ex:
            parts = list(ex.map(_read_in_process, *zip(*[(self._path, *j, n_bins, stat, missing) for j in jobs])))
        out[rows] = np.concatenate(parts)
        return out

    def values(self, chrom, start, end):
        start, end = int(start), int(end)
        if start > end:
            raise ValueError(f"start {start} is past end {end}")
        if self._inside(chrom, start, end):
            return self._values(chrom, start, end)
        out = np.full(end - start, np.nan)
        size = self.chroms().get(chrom)
        if size is not None:
            a, b = max(start, 0), min(end, size)
            if b > a:
                out[a - start:b - start] = self._values(chrom, a, b)
        return out

    def close(self):
        if self._own:
            self._h.close()

    def _values(self, chrom, start, end):
        return np.asarray(self._h.values(chrom, start, end, fillna=None), np.float64)


def open_bigwig(src) -> PyBigToolsHandle:
    """A handle for a bigWig path or an open pybigtools reader (a handle is
    returned as it is)."""
    if isinstance(src, PyBigToolsHandle):
        return src
    if isinstance(src, str) or hasattr(src, "__fspath__") or (type(src).__module__ or "").startswith("pybigtools"):
        return PyBigToolsHandle(src)
    raise TypeError(f"a bigWig track is a path, an open pybigtools reader or a PyBigToolsHandle, "
                    f"not {type(src).__name__}")

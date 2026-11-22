"""bigWig reading through pybigtools: one handle per file.

    h = open_bigwig("signal.bw")                   # path or an open pybigtools reader
    h.chroms()                                     # {chrom: size}
    h.stats_array(chrom, start, end, n_bins=100, stat="mean", exact=True, missing=0.0)
    h.values(chrom, start, end)                    # per base, NaN where no data
    h.close()

``stat`` is one of mean, min, max, sum, std (population), coverage. Bin ``b``
of a window of ``n`` bases is ``[floor(n*b/n_bins), floor(n*(b+1)/n_bins))``,
and bins outside the chromosome are ``missing``. An already-open pybigtools
reader is accepted too, so signal extraction works on files a caller has
opened elsewhere.
"""
from __future__ import annotations

import numpy as np

_NATIVE = {"mean", "min", "max"}
_FILL_KW = None


def _fill_kwarg(h) -> str:
    """pybigtools renamed ``missing=`` to ``fillna=`` in 0.3 (and warns on the old one)."""
    try:
        from importlib.metadata import version
        major, minor = (int(x) for x in version("pybigtools").split(".")[:2])
        return "fillna" if (major, minor) >= (0, 3) else "missing"
    except Exception:
        import inspect
        try:
            return "fillna" if "fillna" in inspect.signature(h.values).parameters else "missing"
        except (TypeError, ValueError):
            return "missing"


def _reduce(vals, n_bins, stat, missing):
    """Bin per-base values (NaN = no data) for stats pybigtools lacks natively.

    Bin ``b`` covers bases ``[floor(n*b/n_bins), floor(n*(b+1)/n_bins))`` — the
    integer edges pybigtools uses — so every stat bins alike, whatever the
    bin size. ``std`` is the population standard deviation;
    ``coverage`` is the fraction of the bin's bases with data; a bin without
    data is ``missing``.
    """
    n = vals.size
    if n == 0 or n_bins <= 0:
        return np.full(max(n_bins, 1), missing, dtype=np.float64)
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
        elif stat in ("min", "max"):
            fill = np.inf if stat == "min" else -np.inf
            w = np.where(finite, vals, fill)
            red = np.minimum.reduceat if stat == "min" else np.maximum.reduceat
            out = red(w, np.minimum(lo, n - 1))
        else:
            raise ValueError(f"unknown stat {stat!r}; use mean, min, max, sum, std or coverage")
    out = np.asarray(out, np.float64)
    return np.where((k > 0) & (width > 0) & np.isfinite(out), out, missing)


class PyBigToolsHandle:
    """pybigtools: one FFI call per region does I/O, decompression and binning.

    Windows that leave the chromosome (or name one the file lacks) take a
    clipped, padded path: ``missing`` per bin, NaN per base."""
    __slots__ = ("_h", "_own", "_sizes")

    def __init__(self, src):
        global _FILL_KW
        import pybigtools
        self._own = isinstance(src, str) or hasattr(src, "__fspath__")
        self._h = pybigtools.open(str(src), "r") if self._own else src
        self._sizes = None
        if _FILL_KW is None:
            _FILL_KW = _fill_kwarg(self._h)

    def chroms(self):
        if self._sizes is None:
            self._sizes = dict(self._h.chroms())
        return self._sizes

    def _inside(self, chrom, start, end):
        size = self.chroms().get(chrom)
        return size is not None and 0 <= start and end <= size

    def stats_array(self, chrom, start, end, *, n_bins=1, stat="mean", exact=True, missing=0.0):
        start, end = int(start), int(end)
        if self._inside(chrom, start, end) and n_bins <= end - start:
            return self._stats(chrom, start, end, n_bins, stat, exact, missing)
        return _reduce(self.values(chrom, start, end), n_bins, stat, missing)   # edges / tiny windows

    def values(self, chrom, start, end):
        start, end = int(start), int(end)
        n = max(end - start, 0)
        if self._inside(chrom, start, end):
            return self._values(chrom, start, end)
        out = np.full(n, np.nan)
        size = self.chroms().get(chrom)
        if size is not None and n:
            a, b = max(start, 0), min(end, size)
            if b > a:
                out[a - start:b - start] = self._values(chrom, a, b)
        return out

    def close(self):
        if self._own:
            self._h.close()

    def _stats(self, chrom, start, end, n_bins, stat, exact, missing):
        if stat in _NATIVE:
            return np.asarray(self._h.values(chrom, start, end, bins=n_bins, summary=stat,
                                             exact=exact, **{_FILL_KW: missing}), np.float64)
        return _reduce(self._values(chrom, start, end), n_bins, stat, missing)

    def _values(self, chrom, start, end):
        return np.asarray(self._h.values(chrom, start, end, **{_FILL_KW: np.nan}), np.float64)


def open_bigwig(src) -> PyBigToolsHandle:
    """A handle for a bigWig path or an open pybigtools reader (a handle is
    returned as it is)."""
    if isinstance(src, PyBigToolsHandle):
        return src
    if isinstance(src, str) or hasattr(src, "__fspath__") or (type(src).__module__ or "").startswith("pybigtools"):
        return PyBigToolsHandle(src)
    raise TypeError(f"a bigWig track is a path, an open pybigtools reader or a PyBigToolsHandle, "
                    f"not {type(src).__name__}")

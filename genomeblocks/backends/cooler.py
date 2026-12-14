"""Contact matrices: ``.cool`` and ``.mcool`` files, read with h5py.

    h = open_cooler("LNCaP.mcool", resolution=5000)
    b1, lacking = h.bins(loci_a)                 # the bin of each row's midpoint, -1 off the file
    b2, _ = h.bins(loci_b)
    counts = h.pixels(b1, b2)                    # the stored count of each (bin, bin), 0 when not stored
    h.close()

A cooler stores one matrix as its non-zero pixels ``(bin1, bin2, count)`` sorted by bin, with the
bins numbering the genome chromosome by chromosome. :meth:`CoolerHandle.pixels` reads the parts of
the pixel table the wanted pixels lie in, in bounded pieces, and reads no pixel twice.
"""
from __future__ import annotations

import os
import re
from typing import Optional

import numpy as np

from ..assembly import _check_names

_GAP = 1 << 16      # pixels: a gap this long between two needed matrix rows is skipped, not read
_CHUNK = 1 << 21    # pixels: one read never starts a new row past this many pixels of the previous chunk
_RES = re.compile(r"^(\d+)$")
_DIVISIVE = frozenset(("KR", "VC", "VC_SQRT"))   # weight columns a count is divided by (hic2cool's names)


def is_cooler(x) -> bool:
    """A path that names a ``.cool`` or ``.mcool`` file, with or without a ``::group`` suffix."""
    return isinstance(x, (str, os.PathLike)) and os.fspath(x).partition("::")[0].lower().endswith((".cool", ".mcool"))


def _h5py():
    try:
        import h5py
    except ImportError:                                  # pragma: no cover - h5py is a requirement
        raise ImportError("reading a .cool / .mcool file needs h5py (pip install h5py)") from None
    return h5py


def open_cooler(path, resolution: Optional[int] = None) -> "CoolerHandle":
    """Open one matrix of a ``.cool`` or ``.mcool`` file.

    An ``.mcool`` holds one matrix per resolution: ``resolution`` picks it and may be left out when
    the file holds one. A ``.cool`` holds one matrix, and a ``resolution`` that is not its bin size
    raises. ``"file.mcool::resolutions/5000"`` names a group directly."""
    h5py = _h5py()
    text = os.fspath(path)
    file, _, group = text.partition("::")
    if not os.path.exists(file):
        raise FileNotFoundError(f"{file}: no such file")
    try:
        f = h5py.File(file, "r")
    except OSError as e:
        raise ValueError(f"{file}: not a .cool / .mcool file ({e})") from None
    try:
        held = sorted(int(k) for k in f.get("resolutions", {}) if _RES.match(k))
        if not group and held:
            if resolution is None:
                if len(held) > 1:
                    raise ValueError(f"{file} holds several resolutions: pass resolution= one of "
                                     f"{', '.join(map(str, held))}")
                resolution = held[0]
            elif int(resolution) not in held:
                raise ValueError(f"{file}: no resolution {resolution}; the file holds {', '.join(map(str, held))}")
            group = f"resolutions/{int(resolution)}"
        g = f[group] if group else f
        if not all(k in g for k in ("chroms", "bins", "pixels", "indexes")):
            raise ValueError(f"{text}: not a .cool / .mcool file (no chroms, bins, pixels and indexes"
                             f"{' in group ' + group if group else ''})")
        size = g.attrs.get("bin-size")
        if size is None or isinstance(size, (str, bytes)):
            raise ValueError(f"{file}: variable-size bins; only fixed-bin coolers are read")
        size = int(size)
        if resolution is not None and int(resolution) != size:
            raise ValueError(f"{file}: a matrix at {size} bp; resolution={resolution} is not in the file "
                             f"(resolutions: {', '.join(map(str, held or [size]))})")
        return CoolerHandle(f, g, file, size, held or [size])
    except BaseException:
        f.close()
        raise


class CoolerHandle:
    """One contact matrix at one resolution: its chromosomes, its bins and its pixels."""

    __slots__ = ("_f", "_g", "path", "resolution", "resolutions", "_sizes", "_off", "_index", "_upper", "columns")

    def __init__(self, f, g, path: str, resolution: int, resolutions: list):
        self._f, self._g, self.path, self.resolution, self.resolutions = f, g, path, resolution, list(resolutions)
        names = [n.decode() if isinstance(n, bytes) else str(n) for n in g["chroms/name"][:]]
        self._sizes = dict(zip(names, (int(n) for n in g["chroms/length"][:])))
        self._off = g["indexes/chrom_offset"][:].astype(np.int64)        # first bin of each chromosome, then the total
        self._index = {n: k for k, n in enumerate(names)}
        mode = g.attrs.get("storage-mode", "symmetric-upper")
        self._upper = (mode.decode() if isinstance(mode, bytes) else str(mode)) == "symmetric-upper"
        self.columns = [c for c in g["bins"] if c not in ("chrom", "start", "end")]   # balancing weights

    def chroms(self) -> dict:
        """``{name: size}`` in the order of the file."""
        return dict(self._sizes)

    @property
    def n_bins(self) -> int:
        return int(self._off[-1])

    def close(self):
        self._f.close()

    def __enter__(self):
        return self

    def __exit__(self, *exc):
        self.close()

    def __repr__(self) -> str:
        return f"CoolerHandle({self.path!r}, resolution={self.resolution}, {len(self._sizes)} chroms)"

    # ── rows to bins ─────────────────────────────────────────────────────
    def bins(self, loci):
        """``(bin of each row's midpoint, names the file lacks)``.

        A bin is numbered over the whole genome. A midpoint past the end of its chromosome falls in
        the chromosome's last bin, and a row on a chromosome the file lacks gets -1. Chromosome
        names in another style than the file's (``chr1`` against ``1``) raise."""
        names = loci.assembly.names
        used = np.flatnonzero(np.bincount(loci.codes, minlength=len(names)))
        lacking = _check_names([names[c] for c in used], set(self._sizes))
        first = np.full(len(names), -1, np.int64)
        last = np.full(len(names), -1, np.int64)
        for c in used:
            k = self._index.get(names[c])
            if k is not None:
                first[c], last[c] = self._off[k], self._off[k + 1] - 1
        o = first[loci.codes]
        mid = np.add(loci.starts, loci.ends, dtype=np.int64) // 2
        return np.where(o >= 0, np.minimum(o + mid // self.resolution, last[loci.codes]), -1), list(lacking)

    # ── pixels ───────────────────────────────────────────────────────────
    def _weight_column(self, balance) -> Optional[str]:
        if isinstance(balance, (bool, np.bool_)):
            if not balance:
                return None
            if "weight" not in self.columns:
                raise ValueError(f"{self.path}: no 'weight' column in the bin table; balance the file first "
                                 f"(cooler balance) or pass balance=False")
            return "weight"
        if isinstance(balance, str):
            if balance not in self.columns:
                raise ValueError(f"{self.path}: no bin-table column {balance!r} to balance with "
                                 f"(columns: {', '.join(sorted(self.columns)) or 'none'})")
            return balance
        raise TypeError(f"balance is False, True or a bin-table column name, not {type(balance).__name__}")

    def pixels(self, bin1, bin2, *, balance=False) -> np.ndarray:
        """The value of pixel ``(bin1[k], bin2[k])`` for every ``k``, as float64.

        Raw (``balance=False``): the stored count, 0 where no pixel is stored. ``balance=True``
        multiplies by the two bins' ``weight`` (another column by its name), and a bin without a
        valid weight gives NaN. A negative bin (a row off the file) gives NaN. The matrix is
        symmetric, so the order of the two bins does not matter."""
        col = self._weight_column(balance)
        b1, b2 = np.asarray(bin1, np.int64), np.asarray(bin2, np.int64)
        if b1.shape != b2.shape or b1.ndim != 1:
            raise ValueError(f"pixels(bin1, bin2): two 1-D arrays of one length, got shapes {b1.shape} and {b2.shape}")
        nb = self.n_bins
        if len(b1) and max(int(b1.max()), int(b2.max())) >= nb:
            raise ValueError(f"pixels(bin1, bin2): a bin past the last one ({nb - 1})")
        out = np.full(len(b1), np.nan)
        ok = (b1 >= 0) & (b2 >= 0)
        if not ok.any():
            return out
        lo, hi = (np.minimum(b1[ok], b2[ok]), np.maximum(b1[ok], b2[ok])) if self._upper else (b1[ok], b2[ok])
        ukey, inv = np.unique(lo * nb + hi, return_inverse=True)
        val = self._read(ukey, nb)
        if col is not None:
            u1, u2 = ukey // nb, ukey % nb
            a, z = int(min(u1[0], u2.min())), int(max(u1[-1], u2.max())) + 1
            w = self._g["bins"][col][a:z].astype(np.float64)
            w[~(w > 0) | np.isinf(w)] = np.nan
            if col in _DIVISIVE:
                np.divide(1.0, w, out=w)
            val *= w[u1 - a] * w[u2 - a]
        out[ok] = val[inv]
        return out

    def _read(self, ukey, nb) -> np.ndarray:
        """Raw count of each pixel key ``bin1 * nb + bin2`` (sorted, distinct; 0 when not stored).

        Pixels are stored sorted by ``(bin1, bin2)``. The needed matrix rows are read in runs, a
        run broken at a gap of more than ``_GAP`` pixels or at a ``_CHUNK`` boundary."""
        count = np.zeros(len(ukey))
        ubin1 = ukey // nb
        first = np.flatnonzero(np.r_[True, ubin1[1:] != ubin1[:-1]])         # first key of each needed row
        rows = ubin1[first]
        g = self._g
        idx = g["indexes/bin1_offset"][int(rows[0]):int(rows[-1]) + 2].astype(np.int64)
        starts, ends = idx[rows - rows[0]], idx[rows - rows[0] + 1]
        cut = np.flatnonzero((starts[1:] - ends[:-1] > _GAP) | (starts[1:] // _CHUNK != starts[:-1] // _CHUNK)) + 1
        seg = np.r_[0, cut, len(rows)]
        kfirst = np.r_[first, len(ukey)]
        px1, px2, pxc = g["pixels/bin1_id"], g["pixels/bin2_id"], g["pixels/count"]
        for s, e in zip(seg[:-1], seg[1:]):
            p0, p1 = int(starts[s]), int(ends[e - 1])
            if p1 <= p0:
                continue
            want = ukey[kfirst[s]:kfirst[e]]
            pk = px1[p0:p1].astype(np.int64) * nb + px2[p0:p1]
            at = np.minimum(np.searchsorted(pk, want), len(pk) - 1)
            found = pk[at] == want
            count[kfirst[s]:kfirst[e]][found] = pxc[p0:p1][at[found]]
        return count


def write_cool(path, sizes, resolution: int, bin1, bin2, count, *, weight=None) -> str:
    """Write a fixed-bin cooler from pixels: a small writer for tests, examples and toy data.

    ``sizes`` is ``{chrom: size}``. Bins number the genome chromosome by chromosome in that order,
    each chromosome in steps of ``resolution``. ``bin1``, ``bin2`` and ``count`` are one pixel per
    entry: the two bins are stored in ascending order and pixels given twice are summed.
    ``weight`` is one balancing weight per bin. ``"file.mcool::resolutions/5000"`` writes into a
    group of a file, so several calls build an ``.mcool``."""
    h5py = _h5py()
    text = os.fspath(path)
    file, _, group = text.partition("::")
    res = int(resolution)
    if res < 1:
        raise ValueError(f"resolution must be a positive number of bases, got {resolution}")
    names = [str(c) for c in sizes]
    lengths = np.array([int(sizes[c]) for c in sizes], np.int64)
    per = -(-lengths // res)
    off = np.concatenate([[0], np.cumsum(per)]).astype(np.int64)
    nb = int(off[-1])
    chrom = np.repeat(np.arange(len(names)), per)
    start = (np.arange(nb) - off[:-1][chrom]) * res
    end = np.minimum(start + res, lengths[chrom])
    b1, b2, c = np.asarray(bin1, np.int64), np.asarray(bin2, np.int64), np.asarray(count)
    if not (b1.shape == b2.shape == c.shape) or b1.ndim != 1:
        raise ValueError("bin1, bin2 and count: three 1-D arrays of one length")
    if len(b1) and (min(b1.min(), b2.min()) < 0 or max(b1.max(), b2.max()) >= nb):
        raise ValueError(f"a bin outside 0 to {nb - 1} (the bins of {len(names)} chromosomes at {res} bp)")
    key, inv = np.unique(np.minimum(b1, b2) * nb + np.maximum(b1, b2), return_inverse=True)
    total = np.bincount(inv, weights=c, minlength=len(key))
    p1, p2 = key // nb, key % nb
    with h5py.File(file, "a" if group else "w") as f:
        g = f.require_group(group) if group else f
        for k in ("chroms", "bins", "pixels", "indexes"):
            if k in g:
                raise ValueError(f"{text}: the group holds a matrix already")
        g.create_dataset("chroms/name", data=np.array(names, dtype=f"S{max(map(len, names), default=1)}"))
        g.create_dataset("chroms/length", data=lengths.astype(np.int32))
        enum = h5py.enum_dtype({n: i for i, n in enumerate(names)}, basetype="i4")
        g.create_dataset("bins/chrom", data=chrom.astype(np.int32), dtype=enum)
        g.create_dataset("bins/start", data=start.astype(np.int32))
        g.create_dataset("bins/end", data=end.astype(np.int32))
        if weight is not None:
            w = np.asarray(weight, np.float64)
            if w.shape != (nb,):
                raise ValueError(f"weight: one value per bin ({nb}), got shape {w.shape}")
            g.create_dataset("bins/weight", data=w)
        g.create_dataset("pixels/bin1_id", data=p1)
        g.create_dataset("pixels/bin2_id", data=p2)
        whole = c.dtype.kind in "iu"
        g.create_dataset("pixels/count", data=total.astype(np.int32 if whole else np.float64))
        g.create_dataset("indexes/chrom_offset", data=off)
        g.create_dataset("indexes/bin1_offset", data=np.searchsorted(p1, np.arange(nb + 1)).astype(np.int64))
        g.attrs.update({"format": "HDF5::Cooler", "format-version": 3, "bin-type": "fixed", "bin-size": res,
                        "storage-mode": "symmetric-upper", "nchroms": len(names), "nbins": nb, "nnz": len(key),
                        "sum": float(total.sum()) if not whole else int(total.sum())})
        if group and "format" not in f.attrs:
            f.attrs.update({"format": "HDF5::MCOOL", "format-version": 2})
    return text

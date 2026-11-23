"""Contacts: one fixed-bin ``.cool`` / ``.mcool`` file at one resolution.

A thin handle on top of ``cooler``: it adds what genomeblocks needs (raw or
balanced reads, the naming check, a per-diagonal expected, the pixel under two
intervals) and leaves the rest reachable through ``C.cooler``. Nothing stays
open between calls: ``cooler.Cooler`` opens the HDF5 file for each read.
"""
from __future__ import annotations

import operator
import os
import re
import warnings

import numpy as np

from ._props import freeze
from .genome import Genome, _check_names
from .locus import Locus

_GAP = 1 << 16      # pixels: a gap this long between two needed matrix rows is skipped, not read
_CHUNK = 1 << 21    # pixels: one read never starts a new row past this many pixels of the previous chunk
_MCOOL_GROUP = re.compile(r"^/resolutions/(\d+)$")
_DIVISIVE = frozenset(("KR", "VC", "VC_SQRT"))   # weight columns cooler divides by (hic2cool's names)


def _listed_resolutions(file: str) -> list:
    """Resolutions an ``.mcool`` holds (ascending), ``[]`` for any other cooler file."""
    import cooler
    groups = cooler.fileops.list_coolers(file)
    return sorted(int(m.group(1)) for m in map(_MCOOL_GROUP.match, groups) if m)


def _open_cooler(path, resolution):
    """``(cooler.Cooler, file, resolutions)`` for ``Contacts.open``; the opening rules and their errors."""
    import cooler
    if isinstance(path, cooler.Cooler):
        clr, file = path, path.filename
        held = None
    else:
        text = os.fspath(path)
        file, uri, _ = text.partition("::")
        try:
            held = [] if uri else _listed_resolutions(file)
        except Exception as e:                           # noqa: BLE001 — not an HDF5 file, or no file
            raise ValueError(f"{file}: not a .cool / .mcool file ({e})") from None
        if held:                                         # an .mcool
            if resolution is None:
                if len(held) > 1:
                    raise ValueError(f"{file} holds several resolutions: pass resolution= one of "
                                     f"{', '.join(map(str, held))}")
                resolution = held[0]
            elif resolution not in held:
                raise ValueError(f"{file}: no resolution {resolution}; the file holds "
                                 f"{', '.join(map(str, held))}")
            text = f"{file}::resolutions/{resolution}"
        try:
            clr = cooler.Cooler(text)
        except (KeyError, OSError) as e:
            raise ValueError(f"{file}: not a .cool / .mcool file ({e})") from None
    if clr.binsize is None:
        raise ValueError(f"{file}: variable-size bins; Contacts reads fixed-bin coolers only")
    binsize = int(clr.binsize)
    if resolution is not None and resolution != binsize:
        raise ValueError(f"{file}: a single-resolution cooler at {binsize} bp; resolution={resolution} "
                         f"is not in the file (resolutions: {binsize})")
    if held is None or not held:                         # a .cool, a URI or a Cooler: the file may be an .mcool
        m = _MCOOL_GROUP.match(clr.root)
        held = _listed_resolutions(file) if m and int(m.group(1)) == binsize else [binsize]
    return clr, file, held


class Contacts:
    """A handle on one fixed-bin cooler at one resolution (``Contacts.open``, ``with_resolution``).

    ``balance`` on every member: ``False`` raw ``pixels/count``; ``True`` the ``weight`` column; a
    string another bin-table column. A column multiplies (``count · w_i · w_j``), except ``KR``, ``VC``
    and ``VC_SQRT``, which divide (``count / (w_i · w_j)``, cooler's rule for weights converted from
    ``.hic``). A bin is valid when its weight is finite and positive; pixels on other bins are NaN.
    ``expected`` is cached per ``(chrom, balance)`` as read-only arrays; everything else members
    return is the caller's.
    """

    __slots__ = ("_clr", "_path", "_res", "_resolutions", "_sizes", "_genome", "_index", "_off",
                 "_columns", "_expected", "_before")

    def __init__(self, clr, path: str, resolutions: list):
        """Internal: build through ``Contacts.open``. Reads the header and the chromosome offsets once."""
        self._clr = clr
        self._path = str(path)
        self._res = int(clr.binsize)
        self._resolutions = [int(r) for r in resolutions]
        self._sizes = {str(c): int(n) for c, n in clr.chromsizes.items()}
        self._genome = Genome(list(self._sizes), sizes=self._sizes)
        self._index = {c: k for k, c in enumerate(self._sizes)}
        with clr.open("r") as h5:
            self._off = freeze(h5["indexes/chrom_offset"][:].astype(np.int64))
            self._columns = frozenset(h5["bins"].keys())
        self._expected = {}
        self._before = (0, freeze(np.zeros(int(self._off[-1]), bool)))

    # ── opening ──────────────────────────────────────────────────────────────
    @classmethod
    def open(cls, path, *, resolution=None) -> "Contacts":
        """A ``Contacts`` on a ``.cool``, an ``.mcool`` at ``resolution``, a cooler URI or a ``cooler.Cooler``.

        ``.mcool``: ``resolution`` is required when the file holds several. Anything else: ``None`` or
        the file's own bin size. Errors name the resolutions the file holds."""
        if resolution is not None:
            resolution = operator.index(resolution)
        clr, file, held = _open_cooler(path, resolution)
        return cls(clr, file, held)

    def with_resolution(self, res: int) -> "Contacts":
        """A new ``Contacts`` on the same file at ``res`` (one of ``resolutions``), with an empty cache."""
        res = operator.index(res)
        if res not in self._resolutions:
            raise ValueError(f"{self._path}: no resolution {res}; the file holds "
                             f"{', '.join(map(str, self._resolutions))}")
        if res == self._res:
            return Contacts(self._clr, self._path, self._resolutions)
        return Contacts.open(self._path, resolution=res)

    # ── state ────────────────────────────────────────────────────────────────
    @property
    def path(self) -> str:
        """The file, without the ``::`` group."""
        return self._path

    @property
    def resolution(self) -> int:
        """Bin size in bp of this handle."""
        return self._res

    @property
    def resolutions(self) -> list:
        """Every resolution in the file, ascending (a copy)."""
        return list(self._resolutions)

    @property
    def chrom_sizes(self) -> dict:
        """``{chrom: length}`` in the file's order (a copy)."""
        return dict(self._sizes)

    @property
    def balanced(self) -> bool:
        """``True`` when the bin table has a ``weight`` column (what ``balance=True`` reads)."""
        return "weight" in self._columns

    @property
    def cooler(self):
        """The underlying ``cooler.Cooler`` at ``resolution``."""
        return self._clr

    def __repr__(self) -> str:
        return f"Contacts({self._path!r}, resolution={self._res}, {len(self._sizes)} chroms)"

    # ── shared helpers ───────────────────────────────────────────────────────
    def _column(self, balance):
        """The bin-table column ``balance`` reads (``None`` for raw counts); a missing column raises."""
        if isinstance(balance, (bool, np.bool_)):
            if not balance:
                return None
            if "weight" not in self._columns:
                raise ValueError(f"{self._path}: no 'weight' column in the bin table; balance the file "
                                 f"first (cooler balance) or pass balance=False")
            return "weight"
        if isinstance(balance, str):
            if balance not in self._columns:
                raise ValueError(f"{self._path}: no bin-table column {balance!r} to balance with "
                                 f"(columns: {', '.join(sorted(self._columns))})")
            return balance
        raise TypeError(f"balance is False, True or a bin-table column name, not {type(balance).__name__}")

    def _weights(self, col, lo, hi):
        """float64 factor of global bins ``[lo, hi)`` from column ``col``: a pixel is ``count · f_i · f_j``.

        NaN for an invalid bin (weight not finite or not positive); ``1 / weight`` for a divisive column."""
        with self._clr.open("r") as h5:
            w = h5["bins"][col][lo:hi].astype(np.float64)
        w[~(w > 0) | np.isinf(w)] = np.nan
        if col in _DIVISIVE:
            np.divide(1.0, w, out=w)
        return w

    def _chrom(self, chrom) -> int:
        """Index of ``chrom`` in the file; naming check, and ``ValueError`` for a name the file lacks."""
        chrom = str(chrom)
        if _check_names([chrom], self._genome):
            raise ValueError(f"{chrom!r}: not a chromosome of {self._path}")
        return self._index[chrom]

    def _region(self, region):
        """``(chrom index, first local bin, end local bin)`` of a region string or ``Locus``."""
        loc = Locus.parse(region)
        k = self._chrom(loc.chrom)
        size = self._sizes[loc.chrom]
        if loc.end > size:
            raise ValueError(f"region {loc.chrom}:{loc.start}-{loc.end} out of bounds: "
                             f"{loc.chrom} has {size} bp")
        return k, loc.start // self._res, -(-loc.end // self._res)

    def _dense(self, r1, r2, col):
        """Dense float64 block of local bins ``r1 × r2`` (each ``(chrom index, lo, hi)``), balanced by ``col``."""
        names, res = list(self._sizes), self._res
        if r1[1] == r1[2] or r2[1] == r2[2]:
            return np.zeros((r1[2] - r1[1], r2[2] - r2[1]))
        q = [(names[k], lo * res, min(hi * res, self._sizes[names[k]])) for k, lo, hi in (r1, r2)]
        m = self._clr.matrix(balance=False, sparse=False).fetch(q[0], q[1]).astype(np.float64)
        if col is not None:
            (k1, lo1, hi1), (k2, lo2, hi2) = r1, r2
            m *= self._weights(col, self._off[k1] + lo1, self._off[k1] + hi1)[:, None]
            m *= self._weights(col, self._off[k2] + lo2, self._off[k2] + hi2)[None, :]
        return m

    # ── members ──────────────────────────────────────────────────────────────
    def matrix(self, region, region2=None, *, balance=False, obs_exp=False) -> np.ndarray:
        """Dense float64 matrix of the bins overlapping ``region`` × ``region2`` (default: a square).

        Raw: 0 where no pixel is stored; balanced: NaN on invalid bins. ``obs_exp`` divides each pixel by
        ``expected`` at its diagonal (NaN where expected is 0 or NaN); cis only."""
        col = self._column(balance)
        r1 = self._region(region)
        r2 = r1 if region2 is None else self._region(region2)
        if obs_exp and r1[0] != r2[0]:
            names = list(self._sizes)
            raise ValueError(f"obs_exp=True needs one chromosome; got {names[r1[0]]} and {names[r2[0]]}: "
                             f"there is no per-diagonal expected for a trans block")
        m = self._dense(r1, r2, col)
        if obs_exp:
            e = self.expected(list(self._sizes)[r1[0]], balance=balance)
            d = np.abs(np.arange(r1[1], r1[2])[:, None] - np.arange(r2[1], r2[2])[None, :])
            ed = e[d]
            bad = (ed == 0) | np.isnan(ed)
            with np.errstate(divide="ignore", invalid="ignore"):
                m /= ed
            m[bad] = np.nan
        return m

    def expected(self, chrom: str, *, balance=False) -> np.ndarray:
        """Mean contact per diagonal of ``chrom`` over pairs of valid bins (read-only, cached).

        Valid bins: raw, bins with at least one contact (any partner, trans included); balanced, a finite
        positive weight. Pairs without a stored pixel count as 0; NaN where no pair of valid bins exists."""
        col = self._column(balance)
        k = self._chrom(chrom)
        key = (str(chrom), balance)
        hit = self._expected.get(key)
        if hit is not None:
            return hit
        lo, hi = int(self._off[k]), int(self._off[k + 1])
        n = hi - lo
        with self._clr.open("r") as h5:
            off = h5["indexes/bin1_offset"][lo:hi + 1].astype(np.int64)
            p0, p1 = int(off[0]), int(off[-1])
            i = h5["pixels/bin1_id"][p0:p1]
            j = h5["pixels/bin2_id"][p0:p1]
            c = h5["pixels/count"][p0:p1]
            before = None if col is not None else self._partners_before(h5, p0)
        w = None if col is None else self._weights(col, lo, hi)
        if w is None:                                    # contacts as bin1 (any bin2), and as bin2 of earlier rows
            valid = before[lo:hi].copy()
            pos = c > 0
            valid[i[pos] - lo] = True
            jp = j[pos]
            valid[jp[jp < hi] - lo] = True
        cis = j < hi
        i, j, v = i[cis] - lo, j[cis] - lo, c[cis].astype(np.float64)
        if w is not None:
            valid = np.isfinite(w)
            keep = valid[i] & valid[j]
            i, j = i[keep], j[keep]
            v = v[keep] * w[i] * w[j]
        total = np.bincount(j - i, weights=v, minlength=n)
        size = 1 << int(2 * n - 1).bit_length()        # autocorrelation of the valid mask: n_d per diagonal
        f = np.fft.rfft(valid.astype(np.float64), size)
        n_d = np.rint(np.fft.irfft(f * np.conj(f), size)[:n])
        with np.errstate(divide="ignore", invalid="ignore"):
            out = total / n_d
        out[n_d == 0] = np.nan
        out = freeze(out)
        self._expected[key] = out
        return out

    def _partners_before(self, h5, p_end):
        """Bool per global bin: a contact as ``bin2`` of a pixel among the first ``p_end`` pixels.

        Grown incrementally, so a raw ``expected`` over every chromosome reads the earlier rows once in all
        and ``expected`` of the first chromosome reads nothing extra."""
        pos, mask = self._before
        if p_end > pos:
            mask = mask.copy()
            px2, pxc = h5["pixels/bin2_id"], h5["pixels/count"]
            for s in range(pos, p_end, _CHUNK):
                e = min(s + _CHUNK, p_end)
                mask[px2[s:e][pxc[s:e] > 0]] = True
            self._before = (p_end, freeze(mask))
            mask = self._before[1]
        return mask

    def _row_bins(self, L):
        """Global bin of each row's centre (capped at its chromosome's last bin), −1 off the file.
        Runs the naming check; returns ``(bins, names the file lacks)``."""
        names = L.genome.names
        used = np.flatnonzero(np.bincount(L.codes, minlength=len(names)))
        missing = _check_names([names[c] for c in used], self._genome)
        off = np.full(len(names), -1, np.int64)
        last = np.full(len(names), -1, np.int64)
        for c in used:
            k = self._index.get(names[c])
            if k is not None:
                off[c], last[c] = self._off[k], self._off[k + 1] - 1
        o = off[L.codes]
        centre = np.add(L.starts, L.ends, dtype=np.int64) // 2
        return np.where(o >= 0, np.minimum(o + centre // self._res, last[L.codes]), -1), missing

    def lookup(self, a, b, pairs=None, *, balance=False) -> np.ndarray:
        """The pixel ``(bin of a's row centre, bin of b's row centre)`` for each pair of rows, cis or trans.

        ``pairs = (ia, ib)`` row arrays (``None``: row ``i`` of ``a`` with row ``i`` of ``b``). Raw: 0 where
        no pixel is stored; NaN for invalid bins (balanced) and rows on chromosomes the file lacks. Each
        needed part of the matrix is read once."""
        from .loci import Loci
        for name, x in (("a", a), ("b", b)):
            if not isinstance(x, Loci):
                raise TypeError(f"{name}: a Loci, not {type(x).__name__}")
        col = self._column(balance)
        if pairs is None:
            if len(a) != len(b):
                raise ValueError(f"pairs=None pairs row i of a with row i of b; a has {len(a)} rows, "
                                 f"b has {len(b)}")
            ia = ib = np.arange(len(a))
        else:
            ia, ib = pairs
            ia, ib = self._rows(ia, len(a), "ia"), self._rows(ib, len(b), "ib")
            if len(ia) != len(ib):
                raise ValueError(f"pairs: ia has {len(ia)} entries, ib has {len(ib)}")
        bins_a, miss_a = self._row_bins(a)
        bins_b, miss_b = (bins_a, miss_a) if b is a else self._row_bins(b)
        n_off = int((bins_a < 0).sum()) + (0 if b is a else int((bins_b < 0).sum()))
        if n_off:
            lacking = list(dict.fromkeys(miss_a + miss_b))
            warnings.warn(f"{n_off} row{'s' if n_off != 1 else ''} on chromosomes {self._path} lacks "
                          f"({', '.join(lacking[:5])}{', …' if len(lacking) > 5 else ''}): "
                          f"their pairs are NaN", UserWarning, stacklevel=2)
        b1, b2 = bins_a[ia], bins_b[ib]
        out = np.full(len(b1), np.nan)
        ok = (b1 >= 0) & (b2 >= 0)
        if not ok.any():
            return out
        nb = int(self._off[-1])
        lo, hi = np.minimum(b1[ok], b2[ok]), np.maximum(b1[ok], b2[ok])
        ukey, inv = np.unique(lo * nb + hi, return_inverse=True)
        val = self._pixels(ukey, nb)
        if col is not None:
            u1, u2 = ukey // nb, ukey % nb
            first = int(u1[0])
            w = self._weights(col, first, int(u2.max()) + 1)
            val *= w[u1 - first] * w[u2 - first]
        out[ok] = val[inv]
        return out

    @staticmethod
    def _rows(p, n, name):
        """One row-index array of ``pairs``, checked against a table of ``n`` rows."""
        p = np.asarray(p)
        if p.size == 0:
            return np.zeros(0, np.int64)
        if p.ndim != 1 or p.dtype.kind not in "iu":
            raise TypeError(f"pairs: {name} is a 1-D integer array of row indices")
        if p.min() < 0 or p.max() >= n:
            raise ValueError(f"pairs: {name} holds a row index outside [0, {n})")
        return p.astype(np.int64, copy=False)

    def _pixels(self, ukey, nb):
        """Raw count of each pixel key ``bin1 · nb + bin2`` (sorted, unique; 0 when not stored).

        Pixels are stored sorted by ``(bin1, bin2)``: the needed matrix rows are read in runs, a run
        broken at a gap of more than ``_GAP`` pixels or at a ``_CHUNK`` boundary, so memory stays bounded
        and no pixel is read twice."""
        count = np.zeros(len(ukey))
        ubin1 = ukey // nb
        first = np.flatnonzero(np.r_[True, ubin1[1:] != ubin1[:-1]])   # first key of each needed row
        rows = ubin1[first]
        with self._clr.open("r") as h5:
            idx = h5["indexes/bin1_offset"][int(rows[0]):int(rows[-1]) + 2].astype(np.int64)
            starts, ends = idx[rows - rows[0]], idx[rows - rows[0] + 1]
            cut = np.flatnonzero((starts[1:] - ends[:-1] > _GAP)
                                 | (starts[1:] // _CHUNK != starts[:-1] // _CHUNK)) + 1
            seg = np.r_[0, cut, len(rows)]
            kfirst = np.r_[first, len(ukey)]
            px1, px2, pxc = h5["pixels/bin1_id"], h5["pixels/bin2_id"], h5["pixels/count"]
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

    def virtual4c(self, viewpoint, region, *, flank_bins=1, smooth=1.5, balance=False):
        """Virtual 4C profile of ``viewpoint`` over the bins of ``region`` (``pandas.DataFrame``).

        ``raw`` sums the rows of the viewpoint bin ± ``flank_bins``; ``smoothed`` is the normalised
        convolution ``(G ∗ (raw · m)) / (G ∗ m)`` with the viewpoint masked (``m = 0``), ``G`` a Gaussian of
        σ = ``smooth`` bins truncated at 4σ, zero padding outside ``region``."""
        import pandas as pd
        flank_bins = operator.index(flank_bins)
        if flank_bins < 0:
            raise ValueError(f"flank_bins is >= 0, got {flank_bins}")
        if not smooth >= 0:
            raise ValueError(f"smooth is a σ in bins >= 0, got {smooth}")
        col = self._column(balance)
        vp = Locus.parse(viewpoint)
        kv, _, _ = self._region(vp)
        rr = self._region(region)
        nv = int(self._off[kv + 1] - self._off[kv])
        vb = min(((vp.start + vp.end) // 2) // self._res, nv - 1)
        vlo, vhi = max(vb - flank_bins, 0), min(vb + flank_bins + 1, nv)
        m = self._dense((kv, vlo, vhi), rr, col)
        nan = np.isnan(m)
        raw = np.where(nan, 0.0, m).sum(axis=0)
        raw[nan.all(axis=0)] = np.nan
        k, lo, hi = rr
        local = np.arange(lo, hi)
        inview = (local >= vlo) & (local < vhi) if k == kv else np.zeros(hi - lo, bool)
        keep = ~inview & np.isfinite(raw)
        x, mask = np.where(keep, raw, 0.0), keep.astype(np.float64)
        if smooth > 0:
            from scipy.ndimage import gaussian_filter1d
            x = gaussian_filter1d(x, smooth, mode="constant", cval=0.0, truncate=4.0)
            mask = gaussian_filter1d(mask, smooth, mode="constant", cval=0.0, truncate=4.0)
        with np.errstate(divide="ignore", invalid="ignore"):
            smoothed = np.where(mask > 0, x / mask, np.nan)
        size = self._sizes[list(self._sizes)[k]]
        return pd.DataFrame({"start": local * self._res,
                             "end": np.minimum((local + 1) * self._res, size),
                             "raw": raw, "smoothed": smoothed, "in_viewpoint": inview})

    def decay(self, *, chroms=None, balance=False, progress=None):
        """Contact decay: ``DataFrame[chrom, distance, mean]``, ``expected`` of each chromosome by distance.

        ``chroms=None`` reads every chromosome; ``progress`` is ``None``, ``True`` (a bar) or
        ``callable(done, total)``, called after each chromosome."""
        import pandas as pd
        self._column(balance)
        if chroms is None:
            chroms = list(self._sizes)
        else:
            if isinstance(chroms, str):
                raise TypeError("chroms is a list of chromosome names, not one string")
            chroms = [str(c) for c in chroms]
            lacking = _check_names(chroms, self._genome)
            if lacking:
                raise ValueError(f"chromosomes not in {self._path}: {', '.join(lacking)}")
        bar = None
        if progress is True:
            from tqdm.auto import tqdm
            bar = tqdm(total=len(chroms), desc="decay", dynamic_ncols=True)
        elif progress is not None and progress is not False and not callable(progress):
            raise TypeError("progress is None, True or callable(done, total)")
        parts = []
        try:
            for done, c in enumerate(chroms, 1):
                parts.append(self.expected(c, balance=balance))
                if bar is not None:
                    bar.update(1)
                elif callable(progress):
                    progress(done, len(chroms))
        finally:
            if bar is not None:
                bar.close()
        n = np.array([len(p) for p in parts], np.int64)
        start = np.repeat(np.cumsum(n) - n, n)
        return pd.DataFrame({
            "chrom": np.repeat(np.array(chroms, dtype=object), n),
            "distance": (np.arange(int(n.sum()), dtype=np.int64) - start) * self._res,
            "mean": np.concatenate(parts) if parts else np.zeros(0),
        })

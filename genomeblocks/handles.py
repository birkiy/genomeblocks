"""File handles: a bigWig (:class:`Signal`) or contacts (:class:`Contacts`) and the options
stated for it, opened only when measured onto rows.

    sig = gb.Signal.read("h3k27ac.bw", r=500)
    cre["ac"] = cre.measure(sig)                     # one value per row
    hic = gb.Contacts.read("LNCaP.mcool", resolution=5000)
    loops["hic"] = loops.measure(hic)                # one value per loop, between its two anchors

:func:`read_signal` and :func:`read_contacts` do the reading for every object that measures.
"""
from __future__ import annotations

import os
import sys
import warnings
from typing import Optional

import numpy as np

from .assembly import _check_names
from .backends.cooler import is_cooler
from .backends.readpairs import is_read_pairs

_HERE = os.path.dirname(__file__) + os.sep


def _warn(message: str) -> None:
    """Warn from the first frame outside the package, so the warning names the line of the caller."""
    frame, level = sys._getframe(1), 2
    while frame is not None and frame.f_code.co_filename.startswith(_HERE):
        frame, level = frame.f_back, level + 1
    warnings.warn(message, UserWarning, stacklevel=level)


def _names(values) -> str:
    return ", ".join(repr(v) for v in values) or "none"


def _options(names: list) -> str:
    """``"r= is an option"`` or ``"r=, stat= are options"``, the start of a message."""
    return f"{', '.join(n + '=' for n in names)} {'is an option' if len(names) == 1 else 'are options'}"


def _is_bigwig(x) -> bool:
    return isinstance(x, (str, os.PathLike)) and str(x).lower().endswith((".bw", ".bigwig"))


def _is_contacts(x) -> bool:
    """A path to contacts: a matrix (``.cool``, ``.mcool``) or read pairs (``.pairs``, ``.allValidPairs``)."""
    return is_cooler(x) or is_read_pairs(x)


def _number(x, name: str, least: int) -> int:
    """``x`` as a number of bases of at least ``least`` (0 or 1), or the error that says what it is."""
    if isinstance(x, bool) or not isinstance(x, (int, np.integer)) or x < least:
        raise ValueError(f"{name}= is a {'positive number' if least else 'number'} of bases"
                         f"{'' if least else ', 0 or more'}, got {x!r}")
    return int(x)


def _remade(cls, path, rule):
    return cls.read(path, **rule)


class _Handle:
    """A file and the options stated for it, once: what :class:`Signal` and :class:`Contacts` share.
    It opens nothing, and it cannot be changed. A handle has no rows: it is read onto the rows of
    an object with ``measure`` or ``profile``."""

    __slots__ = ("_path", "_rule")
    _WORD = ""

    def __init__(self, *args, **kwargs):
        raise TypeError(f"a {type(self).__name__} is made with gb.{type(self).__name__}.read(path, ...)")

    def __setattr__(self, name, value):
        raise AttributeError(f"a {type(self).__name__} cannot be changed; read the file again with other options")

    __delattr__ = __setattr__

    @classmethod
    def _made(cls, path, rule: dict) -> "_Handle":
        self = object.__new__(cls)
        object.__setattr__(self, "_path", path)
        object.__setattr__(self, "_rule", rule)
        return self

    @property
    def path(self):
        """The path, or for a :class:`Signal` the tuple of paths."""
        return self._path

    @property
    def rule(self) -> dict:
        """The options stated, ``{option: value}``; an option not stated is left out."""
        return dict(self._rule)

    @property
    def label(self) -> str:
        """The file name (names, for several bigWigs), as messages give it."""
        paths = self._path if isinstance(self._path, tuple) else (self._path,)
        return ", ".join(os.path.basename(p) for p in paths)

    @property
    def kind(self) -> str:
        """``signal``, ``contacts (matrix)`` or ``contacts (read pairs)``."""
        if isinstance(self._path, tuple):
            return "signal"
        return "contacts (read pairs)" if is_read_pairs(self._path) else "contacts (matrix)"

    def __repr__(self) -> str:
        path = self._path[0] if isinstance(self._path, tuple) and len(self._path) == 1 else \
            list(self._path) if isinstance(self._path, tuple) else self._path
        return f"{type(self).__name__}.read({path!r}" + "".join(f", {k}={v!r}" for k, v in self._rule.items()) + ")"

    def __eq__(self, other) -> bool:
        return type(other) is type(self) and other._path == self._path and other._rule == self._rule

    def __hash__(self) -> int:
        return hash((type(self), self._path, tuple(self._rule.items())))

    def __reduce__(self):
        return _remade, (type(self), list(self._path) if isinstance(self._path, tuple) else self._path, self.rule)

    # ── a handle has no rows ─────────────────────────────────────────────
    def _rowless(self) -> TypeError:
        how = "loci.measure(handle) or loci.profile(handle, bins=...)" if self._WORD == "signal" else \
            "pairs.measure(handle) or join.measure(handle)"
        return TypeError(f"{self.label!r} is a {self._WORD} handle: it has no rows; read it onto rows with {how}")

    def __bool__(self) -> bool:
        return True

    def __len__(self):
        raise self._rowless()

    def __iter__(self):
        raise self._rowless()

    def __getitem__(self, value):
        raise self._rowless()

    def where(self, *args, **kwargs):
        """A handle has no rows to keep: raises, naming measure and profile."""
        raise self._rowless()

    def _no(self, other):
        raise self._rowless()

    __and__ = __rand__ = __sub__ = __rsub__ = __matmul__ = __rmatmul__ = _no
    __or__ = __ror__ = __xor__ = __rxor__ = _no


class Signal(_Handle):
    """A bigWig handle that states how it is measured, once: ``gb.Signal.read("h3k27ac.bw", r=500)``.
    ``loci.measure(signal)`` and ``loci.profile(signal, bins=...)`` read it. It opens nothing."""

    __slots__ = ()
    _WORD = "signal"

    @classmethod
    def read(cls, paths, *, stat: Optional[str] = None, r: Optional[int] = None,
             missing: Optional[float] = None) -> "Signal":
        """One bigWig path or a list of them (averaged, as :func:`read_signal` averages several
        files), with the options ``stat``, ``r`` and ``missing`` of ``measure`` and ``profile``
        stated once. A value given in the call wins over the one stated here, and an option stated
        nowhere takes its default."""
        many = isinstance(paths, (list, tuple))
        if not (_is_bigwig(paths) or (many and paths and all(_is_bigwig(p) for p in paths))):
            hint = "; a contact matrix or read pairs is gb.Contacts.read(path)" if _is_contacts(paths) or (
                many and any(_is_contacts(p) for p in paths)) else ""
            raise ValueError(f"gb.Signal.read takes one bigWig path (.bw, .bigWig) or a list of them, not "
                             f"{paths!r}{hint}")
        rule = {}
        if stat is not None:
            from .backends.bigwig import _STATS
            if stat not in _STATS:
                raise ValueError(f"unknown stat {stat!r}; use mean, min, max, sum, std or coverage")
            rule["stat"] = stat
        if r is not None:
            rule["r"] = _number(r, "r", 1)
        if missing is not None:
            rule["missing"] = float(missing)
        return cls._made(tuple(os.fspath(p) for p in paths) if many else (os.fspath(paths),), rule)


class Contacts(_Handle):
    """A contacts handle that states how it is measured, once:
    ``gb.Contacts.read("LNCaP.mcool", resolution=5000)``. ``pairs.measure(contacts)`` and
    ``join.measure(contacts)`` read it. It opens nothing."""

    __slots__ = ()
    _WORD = "contacts"

    @classmethod
    def read(cls, path, *, resolution: Optional[int] = None, balance=False, share: bool = False,
             flank: Optional[int] = None, min_distance: Optional[int] = None) -> "Contacts":
        """A contact matrix (``.cool``, ``.mcool``, with an optional ``::group``) or read pairs
        (``.pairs``, ``.allValidPairs``, gzipped or not), with its options stated once: a matrix
        takes ``resolution``, ``balance`` and ``share``, read pairs ``flank`` and
        ``min_distance``, with the meaning :func:`read_contacts` gives them. A value given in the
        call wins over the one stated here, and an option stated nowhere takes its default."""
        if not _is_contacts(path):
            hint = "; a bigWig is gb.Signal.read(path)" if _is_bigwig(path) else ""
            raise ValueError(f"gb.Contacts.read takes a contact matrix (.cool, .mcool, with an optional ::group) or "
                             f"read pairs (.pairs, .allValidPairs, gzipped or not), not {path!r}{hint}")
        path = os.fspath(path)
        pairs = is_read_pairs(path)
        matrix = {k: v for k, v in (("resolution", resolution), ("balance", balance), ("share", share))
                  if v is not None and v is not False}
        reads = {k: v for k, v in (("flank", flank), ("min_distance", min_distance)) if v is not None}
        wrong = list(matrix if pairs else reads)
        if wrong:
            own = ("read pairs (its options are flank= and min_distance=)" if pairs else
                   "a contact matrix (its options are resolution=, balance= and share=)")
            raise TypeError(f"{_options(wrong)} of {'a contact matrix' if pairs else 'read pairs'}; "
                            f"{os.path.basename(path)} is {own}")
        if "resolution" in matrix:
            matrix["resolution"] = _number(resolution, "resolution", 1)
        if "share" in matrix:
            matrix["share"] = bool(share)
        for k in reads:
            reads[k] = _number(reads[k], k, 0)
        return cls._made(path, reads if pairs else matrix)


def as_handle(x) -> _Handle:
    """A ``gb.Signal`` / ``gb.Contacts`` as it is, or the handle of a bigWig (or a list of them),
    a contact matrix or a read-pairs path."""
    if isinstance(x, _Handle):
        return x
    if _is_bigwig(x) or (isinstance(x, (list, tuple)) and x and all(_is_bigwig(p) for p in x)):
        return Signal.read(x)
    if _is_contacts(x):
        return Contacts.read(x)
    raise TypeError(f"a handle is a gb.Signal, a gb.Contacts, or the path of a bigWig, a .cool / .mcool or read "
                    f"pairs; got {x!r}")


# ── reading ──────────────────────────────────────────────────────────────

def read_signal(loci, handle, *, bins: Optional[int] = None, stat: Optional[str] = None, r: Optional[int] = None,
                missing: Optional[float] = None, workers: Optional[int] = None, verbose: bool = True,
                what: str = "rows") -> np.ndarray:
    """The signal of a bigWig handle on every row of ``loci``: one value per row, or with ``bins``
    an array of (rows, bins) whose ``-`` rows read 5' to 3'. Each option is the value given here,
    else the one the handle states, else the default.

    ``stat`` is a statistic over the bases of the row (mean, min, max, sum, std, coverage; default
    mean), or with ``r`` over the window of ``r`` bases on each side of the row's midpoint. A row
    without data in a file gets ``missing`` (NaN by default), and several files are averaged: NaN
    stays out of the average, so with ``missing=0`` a file without data counts as 0. ``workers``
    reads in that many processes; the default chooses from the number of rows and the cpus this
    process may use (at most 8). The values do not depend on it.

    The bins split the row (or its window) as :meth:`PyBigToolsHandle.stats_array` splits a window.
    A row on the ``-`` strand reads as the mirror image of a ``+`` row: with ``r`` its window is
    centred on ``(start + end + 1) // 2``, and its bin ``b`` covers the bases
    ``[end - floor(n*(b+1)/bins), end - floor(n*b/bins))`` of its window ``[start, end)`` of ``n``
    bases, so bin 0 is the window's right end. One value per row reads every row unstranded.

    A file whose chromosomes are named in another style raises. Rows on chromosomes a file lacks
    get ``missing``, with one warning that ``verbose=False`` leaves out."""
    h = as_handle(handle)
    if not isinstance(h, Signal):
        raise TypeError(f"{h.label!r} is a contacts handle: it is read between two positions, with "
                        f"pairs.measure(handle) or join.measure(handle); measure and profile on {what} read a "
                        f"bigWig (gb.Signal)")
    rule = h._rule
    stat = rule.get("stat", "mean") if stat is None else stat
    r = rule.get("r") if r is None else r
    missing = rule.get("missing", np.nan) if missing is None else float(missing)
    if bins is not None and (isinstance(bins, bool) or not isinstance(bins, (int, np.integer)) or bins < 1):
        raise ValueError(f"bins= is a positive number of bins, got {bins!r}")
    if r is not None and (isinstance(r, bool) or not isinstance(r, (int, np.integer)) or r < 1):
        raise ValueError(f"r= is a positive number of bases, got {r!r}")
    n_bins = 1 if bins is None else int(bins)
    values = _read_bins(loci, h._path, n_bins, r, stat, missing, workers, verbose, bins is not None, what)
    return values[:, 0] if bins is None else values


def _read_bins(loci, paths, n_bins: int, r, stat, missing, workers, verbose, stranded: bool, what: str) -> np.ndarray:
    """(rows, n_bins): the bins of every row of ``loci`` (or of its window of ``r`` bases on each
    side of the midpoint) in each file, averaged over the files without NaN."""
    from .backends.bigwig import open_bigwig
    starts, ends = (loci.starts, loci.ends) if r is None else (loci.centers - r, loci.centers + r)
    chroms = loci.chroms
    minus = np.flatnonzero(np.asarray(loci.strands) == 2) if stranded else np.empty(0, np.int64)
    if r is not None:                                       # a - row centred on (start + end + 1) // 2
        odd = minus[(loci.starts[minus] + loci.ends[minus]) % 2 == 1]
        starts[odd] += 1
        ends[odd] += 1
    width = ends[minus] - starts[minus]
    whole = minus[width % n_bins == 0]                      # bins of one width: the bins of a + row, reversed
    split = minus[width % n_bins != 0]                      # else each bin read as a window of its own
    if len(split):
        k, w, end = np.arange(n_bins), (ends[split] - starts[split])[:, None], ends[split][:, None]
        lo, hi = (end - w * (k + 1) // n_bins).ravel(), (end - w * k // n_bins).ravel()
        rest = np.ones(len(loci), bool)
        rest[split] = False
    on = np.bincount(loci.codes, minlength=len(loci.assembly.names)) if len(loci) else np.zeros(0, np.int64)
    used = loci._used_names()
    per_file = np.empty((len(paths), len(loci), n_bins))
    for f, path in enumerate(paths):
        h = open_bigwig(path)
        try:
            known = set(h.chroms())
            lack = _check_names(used, known)                # another naming style raises
            if used and not known.intersection(used):
                raise ValueError(f"{path}: none of the chromosomes of the {what} ({_names(sorted(used)[:3])}, ...) "
                                 f"is in the file ({_names(sorted(known)[:3])}, ...); rename one side "
                                 f"(Loci.rename_chroms)")
            if lack and verbose:
                rows = int(sum(on[loci.assembly.code[c]] for c in lack))
                _warn(f"{rows:,} {what} lie on chromosomes {path} lacks "
                      f"({', '.join(lack[:3])}{', ...' if len(lack) > 3 else ''}): they get "
                      f"{'NaN' if np.isnan(missing) else missing}")
            out = per_file[f]
            if len(split):
                out[rest] = h.stats_windows(chroms[rest], starts[rest], ends[rest], n_bins=n_bins, stat=stat,
                                            missing=missing, workers=workers)
                out[split] = h.stats_windows(np.repeat(chroms[split], n_bins), lo, hi, stat=stat,
                                             missing=missing, workers=workers).reshape(-1, n_bins)
            else:
                out[:] = h.stats_windows(chroms, starts, ends, n_bins=n_bins, stat=stat, missing=missing,
                                         workers=workers)
            out[whole] = out[whole, ::-1]
        finally:
            h.close()
    if len(per_file) == 1:
        return per_file[0]
    with warnings.catch_warnings(), np.errstate(invalid="ignore"):
        warnings.simplefilter("ignore", RuntimeWarning)      # a row without data in any file stays NaN
        return np.nanmean(per_file, axis=0)


def read_contacts(la, i, lb, j, handle, *, resolution: Optional[int] = None, balance=None,
                  share: Optional[bool] = None, flank: Optional[int] = None, min_distance: Optional[int] = None,
                  verbose: bool = True, what: str = "pairs") -> np.ndarray:
    """The contacts between row ``i[k]`` of ``la`` and row ``j[k]`` of ``lb`` for every ``k``
    (``lb`` may be ``la``). Each option is the value given here, else the one the handle states,
    else the default.

    From a contact matrix the value is the pixel (bin of one row's midpoint, bin of the other's) of
    the matrix at ``resolution``, as stored: 0 where no pixel is stored. ``balance=True``
    multiplies by the bins' ``weight`` (or the bin-table column named), and a bin without a valid
    weight gives NaN. ``share=True`` hands each pixel out once: its value is divided equally among
    the pairs that fall in it, and a pair whose two rows fall in one bin gets 0.

    From read pairs the value is the number of read pairs between the two rows, as
    :meth:`ReadPairsHandle.count <genomeblocks.backends.readpairs.ReadPairsHandle.count>` counts
    them. An end of a read pair belongs to the row that holds it, else to the nearest row within
    ``flank`` bases, else to no row; ``flank`` has no default, and ``flank=0`` counts inside the
    rows only. A cis read pair whose ends are fewer than ``min_distance`` bases apart (1,000 by
    default) is left out. The rows must not overlap, and the counts are raw.

    A file whose chromosomes are named in another style raises. A pair with an end on a chromosome
    the file lacks gets NaN (0 from read pairs), with one warning that ``verbose=False`` leaves out."""
    from .backends.cooler import open_cooler
    from .backends.readpairs import open_read_pairs
    h = as_handle(handle)
    if not isinstance(h, Contacts):
        raise TypeError(f"{h.label!r} is a signal handle: it is read on rows, with loci.measure(handle); the "
                        f"{what} are measured with a contacts handle (gb.Contacts)")
    pairs = is_read_pairs(h._path)
    matrix = [k for k, v in (("resolution", resolution), ("balance", balance), ("share", share)) if v is not None]
    reads = [k for k, v in (("flank", flank), ("min_distance", min_distance)) if v is not None]
    wrong = matrix if pairs else reads
    if wrong:
        own = ("read pairs (its options are flank= and min_distance=)" if pairs else
               "a contact matrix (its options are resolution=, balance= and share=)")
        raise TypeError(f"{_options(wrong)} of {'a contact matrix' if pairs else 'read pairs'}; "
                        f"{h.label!r} is {own}")
    rule, path = h._rule, h._path
    i, j = np.asarray(i), np.asarray(j)
    if pairs:
        flank = rule.get("flank") if flank is None else flank
        if flank is None:
            raise TypeError("read pairs need flank=, since an end of a read pair belongs to the row that holds it, "
                            "else to the nearest row within flank bases, else to no row; flank=0 counts inside the "
                            "rows only")
        min_distance = rule.get("min_distance", 1000) if min_distance is None else min_distance
        rp = open_read_pairs(path)
        values, lacking = rp.count(la, i, j, flank=flank, min_distance=min_distance, b=None if lb is la else lb)
        gone = np.zeros(0, bool)
        if lacking and verbose:
            gone = np.isin(la.chroms[i], lacking) | np.isin(lb.chroms[j], lacking)
        if gone.any():                                      # rows in no pair may lie there too: nothing to say
            on = [n for n in lacking if n in set(la.chroms[i][gone]) | set(lb.chroms[j][gone])]
            _warn(f"{int(gone.sum()):,} {what} have an end on chromosomes no read of {rp.path} lies on "
                  f"({', '.join(on[:3])}{', ...' if len(on) > 3 else ''}): they get 0")
        return values
    resolution = rule.get("resolution") if resolution is None else resolution
    balance = rule.get("balance", False) if balance is None else balance
    share = bool(rule.get("share", False) if share is None else share)
    with open_cooler(path, resolution) as c:
        ba, lacking = c.bins(la)
        bb = ba
        if lb is not la:
            bb, more = c.bins(lb)
            lacking = list(dict.fromkeys(lacking + more))
        b1, b2 = ba[i], bb[j]
        off = (b1 < 0) | (b2 < 0)
        if off.any() and verbose:
            _warn(f"{int(off.sum()):,} {what} have an end on chromosomes {c.path} lacks "
                  f"({', '.join(lacking[:3])}{', ...' if len(lacking) > 3 else ''}): they get NaN")
        values = c.pixels(b1, b2, balance=balance)
        n_bins = c.n_bins
    if share:
        apart = ~off & (b1 != b2)
        key = np.minimum(b1[apart], b2[apart]) * n_bins + np.maximum(b1[apart], b2[apart])
        _, inverse, sharing = np.unique(key, return_inverse=True, return_counts=True)
        values[apart] /= sharing[inverse]
        values[~off & (b1 == b2)] = 0.0
    return values

"""Assembly: chromosome names <-> integer codes, plus sizes.

Each table stores chromosomes as small integer *codes* instead of strings,
relative to its :class:`Assembly`. Tables made from one another (``take``,
``slop``, the anchors of a Pairs, ...) share their Assembly; tables read
separately each get their own, and an operation between two of them
re-codes the second one onto the first (a small lookup table, O(n)). Pass
one Assembly to several constructors (``assembly=a``) to skip even that.

Codes are append-only: a new chromosome name gets the next free code, and
existing codes never change. Ordering (for ``sort``) uses a separate
natural-sort rank (chr1, chr2, ..., chr10, ..., chrX), so results never
depend on the order in which names were seen.

Where two sets of chromosome names meet (two tables, a table and a file),
one naming check runs (:func:`_check_names`): the same chromosomes spelled
in another style (``1`` / ``chr1``, ``MT`` / ``chrM``) raise ``ValueError``
naming the fix, ``rename_chroms(mapping)``.
"""
from __future__ import annotations

import re
from typing import Dict, Iterable, List, Optional, Tuple

import numpy as np

from ._props import freeze

_PRIMARY = re.compile(r"(?:chr)?(?:[0-9]+|X|Y|M|MT)")


def _natural_key(name: str):
    return [int(t) if t.isdigit() else t for t in re.split(r"(\d+)", name)]


def _sort_key(name: str):
    """Natural order (chr1 < chr2 < chr10 < chrX); the name breaks ties such as chr1 / chr01."""
    return _natural_key(name), name


def _canon(name: str) -> str:
    """The style-free spelling of a name: no leading ``chr``, ``MT`` read as ``M``."""
    bare = name[3:] if name.startswith("chr") else name
    return "M" if bare == "MT" else bare


def _arrow(values):
    """``values`` as one pyarrow array of text or of integers, when a pyarrow array, a polars
    Series or a pandas Series that is not of Python objects holds them as such; else None. A
    dictionary (categorical) column gives its values."""
    root = type(values).__module__.partition(".")[0]
    if root not in ("pyarrow", "polars", "pandas"):
        return None
    import pyarrow as pa
    if root == "polars":
        values = values.to_arrow()
    elif root == "pandas":
        if getattr(values, "dtype", object) == object:
            return None
        try:
            values = pa.array(values)
        except pa.ArrowException:                       # a type Arrow has no array for
            return None
    if isinstance(values, pa.ChunkedArray):
        values = values.combine_chunks()
    if pa.types.is_dictionary(values.type):
        values = values.cast(values.type.value_type)
    t = values.type
    if pa.types.is_string(t) or pa.types.is_large_string(t) or pa.types.is_integer(t):
        return values
    return values.cast(pa.large_string()) if str(t) == "string_view" else None


def _factorize(values) -> Tuple[np.ndarray, List[str]]:
    """(codes into the distinct names, distinct ``str()``-ed names in first-appearance order).

    Names held in Arrow (:func:`_arrow`) are numbered there, with no Python string per row.
    Raises ``ValueError`` for a ``None`` / NaN name."""
    held = _arrow(values)
    if held is not None:
        n, missing = len(held), held.null_count
        if not missing:
            coded = held.dictionary_encode()
            inv, uniq = coded.indices.to_numpy(), coded.dictionary.to_pylist()
    else:
        import pandas as pd
        if not isinstance(values, (np.ndarray, list, tuple)):
            values = values.to_pylist() if hasattr(values, "to_pylist") else list(values)
        arr = np.asarray(values, dtype=object)
        if not len(arr):
            return np.zeros(0, np.intp), []
        inv, uniq = pd.factorize(arr, sort=False)
        n, missing = len(arr), int((inv < 0).sum())
    if missing:
        raise ValueError(f"{missing} of {n} chromosome names are missing (None / NaN); "
                         f"drop those rows or fill the chrom column first")
    return inv, [str(u) for u in uniq]


class Assembly:
    """Chromosome names <-> integer codes (+ optional sizes)."""

    def __init__(self, names: Iterable[str] = (), sizes: Optional[Dict[str, int]] = None,
                 name: Optional[str] = None):
        self.name = name
        self.names: List[str] = []
        self.code: Dict[str, int] = {}
        self._sizes: Dict[str, int] = dict(sizes or {})
        self._rank = None
        for n in (*names, *self._sizes):
            self._add(n)

    # ── construction ──────────────────────────────────────────────────────
    @classmethod
    def from_sizes(cls, sizes, name: Optional[str] = None) -> "Assembly":
        """From chromosome sizes: a ``{chrom: length}`` dict, a ``.chrom.sizes``
        path, a pandas Series, or anything with a ``chromsizes`` mapping."""
        return cls(sizes=read_sizes(sizes), name=name)

    @classmethod
    def from_fasta(cls, fasta, name: Optional[str] = None) -> "Assembly":
        """Chromosome names and sizes of a FASTA path or ``{chrom: str}`` dict
        (a source opened from a path is closed before returning)."""
        from .backends.fasta import open_fasta
        src = open_fasta(fasta)
        try:
            return cls(sizes=src.sizes(), name=name)
        finally:
            if src is not fasta:
                src.close()

    @classmethod
    def from_bigwig(cls, bigwig, name: Optional[str] = None) -> "Assembly":
        """Chromosome names and sizes of a bigWig header: a path, an open pybigtools reader, a
        ``PyBigToolsHandle``, or several of them (the files of a ``gb.Signal``, ``signal.path``),
        whose chromosomes are joined. A chromosome two files give
        different sizes raises. No data block is read."""
        import os
        from .backends.bigwig import open_bigwig
        many = isinstance(bigwig, (list, tuple))
        sizes = {}
        for src in (bigwig if many else [bigwig]):
            h = open_bigwig(src)
            try:
                for chrom, n in h.chroms().items():
                    if sizes.setdefault(chrom, n) != n:
                        raise ValueError(f"{os.fspath(src) if isinstance(src, (str, os.PathLike)) else src!r}: "
                                         f"{chrom} is {n:,} bp here and {sizes[chrom]:,} bp in an earlier file")
            finally:
                if h is not src:
                    h.close()
        return cls(sizes=sizes, name=name)

    @property
    def sizes(self) -> Dict[str, int]:
        """{chrom: length} for the chromosomes whose size is known (a copy)."""
        return dict(self._sizes)

    def set_sizes(self, sizes) -> "Assembly":
        """Add or update chromosome sizes (adds unseen chromosomes)."""
        sizes = {k: int(v) for k, v in read_sizes(sizes).items()}
        for k, v in sizes.items():
            self._add(k)
            self._sizes[k] = v
        return self

    def _add(self, n: str) -> int:
        c = self.code.get(n)
        if c is None:
            c = self.code[n] = len(self.names)
            self.names.append(n)
            self._rank = None
        return c

    # ── encode / decode ───────────────────────────────────────────────────
    def encode(self, values) -> np.ndarray:
        """Chromosome names -> int32 codes (unseen names are added, none when one is missing)."""
        held = _arrow(values)
        inv, uniq = _factorize(np.asarray(values, dtype=object) if held is None else held)
        if not uniq:
            return np.zeros(0, np.int32)
        lut = np.fromiter((self._add(u) for u in uniq), np.int32, len(uniq))
        return lut[inv]

    def decode(self, codes) -> np.ndarray:
        """int codes -> object array of names."""
        return np.asarray(self.names, dtype=object)[np.asarray(codes)]

    # ── naming styles ─────────────────────────────────────────────────────
    def match_names(self, names) -> Tuple[str, Dict[str, str]]:
        """``("rename", {name: spelling in self})`` when some of ``names`` are only
        found here under another style (``1`` / ``chr1``, ``MT`` / ``chrM``), else
        ``("same", {})``. Adds nothing to ``self``."""
        return self._match(_factorize(names)[1])

    def _match(self, names: List[str]) -> Tuple[str, Dict[str, str]]:
        counterpart: Dict[str, str] = {}
        for n in self.names:
            counterpart.setdefault(_canon(n), n)
        mapping = {}
        for n in names:
            if n not in self.code and n not in mapping:
                c = counterpart.get(_canon(n))
                if c is not None:
                    mapping[n] = c
        return ("rename", mapping) if mapping else ("same", {})

    def is_primary(self, names) -> np.ndarray:
        """bool per name: a numbered chromosome, X, Y, M or MT, with or without ``chr``."""
        inv, uniq = _factorize(names)
        prim = np.fromiter((_PRIMARY.fullmatch(u) is not None for u in uniq), bool, len(uniq))
        return prim[inv]

    # ── container protocol ────────────────────────────────────────────────
    def __getitem__(self, name: str) -> int:
        return self.code[name]

    def __contains__(self, name: str) -> bool:
        return name in self.code

    def __len__(self) -> int:
        return len(self.names)

    @property
    def rank(self) -> np.ndarray:
        """rank[code] = position of that chromosome in natural sort order (read-only)."""
        if self._rank is None or len(self._rank) != len(self.names):
            order = sorted(range(len(self.names)), key=lambda i: _sort_key(self.names[i]))
            r = np.empty(len(self.names), np.int64)
            r[order] = np.arange(len(order))
            self._rank = freeze(r)
        return self._rank

    def size(self, name: str) -> Optional[int]:
        return self._sizes.get(name)

    def __repr__(self) -> str:
        head = ", ".join(self.names[:5]) + (", ..." if len(self.names) > 5 else "")
        return f"Assembly({self.name or ''}{' · ' if self.name else ''}{len(self)} chroms: {head})"


def _style(names: List[str], other: List[str]) -> str:
    """A few names of one side, labelled UCSC / Ensembl when the prefix tells the two sides apart."""
    shown = ", ".join(names[:3]) + (", …" if len(names) > 3 else "")
    ucsc = [n.startswith("chr") for n in names]
    if all(ucsc) and not any(o.startswith("chr") for o in other):
        return f"UCSC style ({shown})"
    if not any(ucsc) and all(o.startswith("chr") for o in other):
        return f"Ensembl style ({shown})"
    return f"({shown})"


def _check_names(incoming, against) -> List[str]:
    """The naming check, run wherever two sets of chromosome names meet.

    ``incoming`` are the names a caller brings (the chromosomes its rows use);
    ``against`` the names they are checked against: an :class:`Assembly`, or an
    iterable / mapping of names (a FASTA's or a ``chrom_sizes``' keys). Names
    spelled in another style than ``against`` (``Assembly.match_names`` says
    ``"rename"``) raise ``ValueError`` naming both styles and the fix; nothing
    is added to any Assembly. Otherwise returns the distinct incoming names that
    ``against`` lacks, in input order, for the caller's missing-names warning.
    """
    names = _factorize(incoming)[1]
    ref = against if isinstance(against, Assembly) else Assembly(against)
    verdict, mapping = ref._match(names)
    if verdict == "rename":
        keys, vals = list(mapping), list(mapping.values())
        first = ", ".join(f"{k!r}: {v!r}" for k, v in list(mapping.items())[:3])
        raise ValueError(f"chromosome names in another naming style: {_style(keys, vals)} against "
                         f"{_style(vals, keys)}; rename them first with "
                         f"Loci.rename_chroms({{{first}{', ...' if len(mapping) > 3 else ''}}})")
    return [n for n in names if n not in ref.code]


def read_sizes(chromsizes) -> Dict[str, int]:
    """{chrom: length} from a dict, a .chrom.sizes path, a pandas Series, a
    Assembly, or anything with a ``chromsizes`` mapping."""
    if isinstance(chromsizes, Assembly):
        return dict(chromsizes._sizes)
    if isinstance(chromsizes, str) or hasattr(chromsizes, "__fspath__"):
        out = {}
        with open(chromsizes) as f:
            for line in f:
                if line.strip() and not line.startswith("#"):
                    c, n = line.split()[:2]
                    out[c] = int(n)
        return out
    if hasattr(chromsizes, "chromsizes"):
        chromsizes = chromsizes.chromsizes
    if hasattr(chromsizes, "items"):
        return {str(k): int(v) for k, v in chromsizes.items()}
    raise TypeError(f"cannot read chromosome sizes from {type(chromsizes).__name__}")

"""Locus: one genomic interval.

Tables (:class:`~genomeblocks.Loci`, :class:`~genomeblocks.Genes`) hold
intervals as columns; a ``Locus`` is what you get when you look at one row
(``L[i]`` is a :class:`~genomeblocks.loci.LocusView`, a read-only ``Locus``
whose fields read the columns) and what you pass to say "this region".
"""
from __future__ import annotations

import re
from dataclasses import dataclass
from typing import Optional, Tuple

from .genome import _check_names, _sort_key

_REGION = re.compile(r"^\s*([^:\s]+)\s*:\s*([\d,._]+)\s*([kKmM][bB])?\s*[-–]\s*([\d,._]+)\s*([kKmM][bB])?\s*$")
_UNIT = {"kb": 1_000, "mb": 1_000_000}
_STRAND_RANK = {".": 0, "+": 1, "-": 2}


@dataclass
class Locus:
    chrom: str
    start: int
    end: int
    strand: str = "."

    @property
    def uid(s) -> str:
        """``chrom:start-end(strand)``; :meth:`from_uid` reverses it."""
        return f"{s.chrom}:{s.start}-{s.end}({s.strand})"

    @classmethod
    def from_uid(cls, uid: str) -> "Locus":
        """Rebuild a Locus from ``chrom:start-end(strand)`` or ``chrom:start-end``."""
        body, _, strand = uid.partition("(")
        chrom, _, span = body.rpartition(":")
        start, _, end = span.partition("-")
        if not chrom or not end:
            raise ValueError(f"not a locus uid: {uid!r}")
        return cls(chrom, int(start), int(end), strand.rstrip(")") or ".")

    @classmethod
    def parse(cls, region) -> "Locus":
        """A Locus from a region string (``'chr1:1,000-2,000'``, ``'chr8:127.7-128.1 Mb'``,
        ``'chr1:5kb-10kb'``) or anything with ``chrom/start/end`` attributes.

        A ``(chrom, start, end)`` tuple is not a region: build ``Locus(chrom, start, end)``.
        """
        if isinstance(region, (tuple, list)):
            raise TypeError(f"a region is a string or a Locus, not a {type(region).__name__}; "
                            f"build Locus(chrom, start, end)")
        if hasattr(region, "chrom") and hasattr(region, "start"):
            chrom, start, end = str(region.chrom), int(region.start), int(region.end)
        else:
            parsed = _parse_text(region) if isinstance(region, str) else None
            if parsed is None:
                raise ValueError(f"cannot parse region {region!r}; use 'chr1:1,000-2,000', "
                                 f"'chr1:1.2-1.5 Mb' or a Locus")
            chrom, start, end = parsed
        if start < 0 or end < start:
            raise ValueError(f"region {chrom}:{start}-{end} has "
                             f"{'a negative start' if start < 0 else 'end < start'}")
        return cls(chrom, start, end, getattr(region, "strand", ".") or ".")

    @property
    def length(l) -> int:
        return l.end - l.start

    @property
    def center(l) -> int:
        return (l.start + l.end) // 2

    def _key(s):
        """The ``Loci.sort`` key: natural chromosome order, start, end, strand (. < + < -)."""
        return (_sort_key(s.chrom), s.start, s.end, _STRAND_RANK.get(s.strand, 3), s.strand)

    def __eq__(s, o: object) -> bool:
        return isinstance(o, Locus) and s.uid == o.uid

    def __ne__(s, o: object) -> bool:
        return not s.__eq__(o)

    def __hash__(s) -> int:
        return hash(s.uid)

    def __lt__(s, o: "Locus") -> bool:
        return s._key() < o._key() if isinstance(o, Locus) else NotImplemented

    def __le__(s, o: "Locus") -> bool:
        return s._key() <= o._key() if isinstance(o, Locus) else NotImplemented

    def __gt__(s, o: "Locus") -> bool:
        return s._key() > o._key() if isinstance(o, Locus) else NotImplemented

    def __ge__(s, o: "Locus") -> bool:
        return s._key() >= o._key() if isinstance(o, Locus) else NotImplemented

    def distance_to(s, other: "Locus") -> int:
        """|center - other.center| on the same chromosome (NotImplemented across)."""
        return abs(s.center - other.center) if s.chrom == other.chrom else NotImplemented

    def overlaps(s, other: "Locus") -> bool:
        """Same chromosome and intersecting half-open spans."""
        return (s.chrom == other.chrom) and not (s.end <= other.start or s.start >= other.end)

    def sequence(s, fasta, r: Optional[int] = None) -> str:
        """The bases of this locus (or ``center ± r``) from a FASTA path or a
        ``{chrom: str}`` dict, clipped to the chromosome; case kept, strand ignored.
        A source opened from a path is closed before returning."""
        from .backends.fasta import open_fasta
        src = open_fasta(fasta)
        try:
            sizes = src.sizes()
            chrom = str(s.chrom)
            if chrom not in sizes:
                _check_names([chrom], sizes)              # another style raises; else the KeyError below
            n = sizes[chrom]
            a, b = (s.center - r, s.center + r) if r is not None else (s.start, s.end)
            a, b = max(0, a), min(b, n)
            return src.fetch(chrom, a, b) if a < b else ""
        finally:
            if src is not fasta:
                src.close()

    def copy(s) -> "Locus":
        return Locus(s.chrom, s.start, s.end, s.strand)


def _parse_text(text: str) -> Optional[Tuple[str, int, int]]:
    """(chrom, start, end) of a region string, or None when it is not one.

    Thousands separators and kb / Mb units on either number; a unit written
    only after the end also scales the start."""
    m = _REGION.match(text)
    if not m:
        return None
    chrom, a, ua, b, ub = m.groups()
    unit = ub or ua

    def num(x, u):
        return int(round(float(x.replace(",", "").replace("_", "")) * _UNIT.get((u or "").lower(), 1)))
    return chrom, num(a, ua or unit), num(b, unit)


_REGIONS_RE = re.compile(r"[^\s:]+:\s*[\d.,_]+\s*(?:[kKmM][bB])?\s*[-–]\s*[\d.,_]+\s*(?:[kKmM][bB])?")


# 2.0.1 helper: goes with its last caller
def parse_regions(text) -> list:
    """Every region in ``text`` as (chrom, start, end): ``'chr8:127.7-128.0 Mb chr1:1-2 Mb'``
    holds two (a split view). Tuples, Locus-like objects and lists of any of
    these are accepted too."""
    if isinstance(text, (list, tuple)) and not (len(text) == 3 and isinstance(text[0], str)
                                                and not isinstance(text[1], str)
                                                and str(text[1]).lstrip("-").isdigit()):
        return [r for x in text for r in parse_regions(x)]
    if not isinstance(text, str):
        return [parse_region(text)]
    found = _REGIONS_RE.findall(text)
    if not found:
        return [parse_region(text)]
    return [parse_region(x) for x in found]


# 2.0.1 helper: goes with its last caller
def parse_region(region) -> Tuple[str, int, int]:
    """(chrom, start, end) from a region string, a tuple, or a Locus-like object.

    Strings accept thousands separators and kb / Mb units on either number:
    ``'chr1:1,000-2,000'``, ``'chr8:127.7-128.1 Mb'``, ``'chr2:5kb-12kb'``.
    """
    if hasattr(region, "chrom") and hasattr(region, "start"):
        return str(region.chrom), int(region.start), int(region.end)
    if isinstance(region, (tuple, list)) and len(region) == 3:
        return str(region[0]), int(region[1]), int(region[2])
    if isinstance(region, str):
        parsed = _parse_text(region)
        if parsed is not None:
            return parsed
    raise ValueError(f"cannot parse region {region!r}; use 'chr1:1,000-2,000', 'chr1:1.2-1.5 Mb' "
                     f"or (chrom, start, end)")

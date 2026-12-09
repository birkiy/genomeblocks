"""Read pairs: the ``.pairs`` and ``.allValidPairs`` files of Hi-C and HiChIP, plain or gzip.

    h = open_read_pairs("CM.allValidPairs")              # the layout is read from the header or the first line
    counts, lacking = h.count(cre, i, j, flank=2500)     # the read pairs between rows i[k] and j[k] of cre
    counts, _ = h.count(cre, i, j, flank=2500, b=promoters)   # i: rows of cre, j: rows of promoters

A read pair has two ends, each one base: the 1-based position ``pos`` of the file is the 0-based
base ``pos - 1``. An end belongs to the row that holds it, else to the nearest row within ``flank``
bases, else to no row. Two rows count the read pairs with one end in each, at base-pair
resolution: no bins and no division. The file is read once, in pieces parsed on pyarrow's threads
while the piece before is counted, and every end is placed with one bisect on one flat genome axis.
"""
from __future__ import annotations

import gzip
import os
from concurrent.futures import ThreadPoolExecutor
from typing import Optional

import numpy as np

from ..genome import _check_names

_SUFFIXES = (".pairs", ".allvalidpairs", ".pairs.gz", ".allvalidpairs.gz")
_CELL = 1 << 10    # bases: an end in a cell of the flat axis with no base within flank of a row is dropped unplaced
_PM = frozenset(("+", "-"))
_LAYOUTS = {    # name: (chrom1, pos1, chrom2, pos2), {column: values a strand takes}, integer columns besides the positions
    "HiC-Pro": ((1, 2, 4, 5), {3: _PM, 6: _PM}, ()),                    # read chr1 pos1 strand1 chr2 pos2 strand2 ...
    "juicer": ((2, 3, 6, 7), dict.fromkeys((1, 5), _PM | {"0", "16"}), (4, 8)),   # read str1 chr1 pos1 frag1 str2 chr2 pos2 frag2 ...
    "4DN": ((1, 2, 3, 4), {5: _PM, 6: _PM}, ()),                        # readID chr1 pos1 chr2 pos2 strand1 strand2 ...
}


def is_read_pairs(x) -> bool:
    """A path that names a ``.pairs`` or ``.allValidPairs`` file, gzipped (``.gz``) or not."""
    return isinstance(x, (str, os.PathLike)) and os.fspath(x).lower().endswith(_SUFFIXES)


def open_read_pairs(path, columns: Optional[tuple] = None) -> "ReadPairsHandle":
    """A read-pairs file and its layout.

    Lines that start with ``#`` at the top are header. A ``#columns:`` line names the columns,
    ``chr1`` (or ``chrom1``), ``pos1``, ``chr2`` and ``pos2`` among them, as 4DN ``.pairs`` files
    do. Without one the first data line decides: exactly one of three layouts must fit its strand
    and integer fields, HiC-Pro allValidPairs (``read chr1 pos1 strand1 chr2 pos2 strand2 ...``),
    Juicer medium (``read strand1 chr1 pos1 frag1 strand2 chr2 pos2 frag2 ...``) or 4DN pairs
    without a header (``readID chr1 pos1 chr2 pos2 strand1 strand2 ...``); none or two raise.
    ``columns=(chrom1, pos1, chrom2, pos2)``, 0-based column numbers, names another layout. Every
    data line then holds as many fields as the first, and an integer in each position column, or
    the reading raises."""
    text = os.fspath(path)
    if not os.path.exists(text):
        raise FileNotFoundError(f"{text}: no such file")
    head, named, sizes, fields = 0, None, [], None
    with (gzip.open(text) if text.lower().endswith(".gz") else open(text, "rb")) as f:
        for line in f:
            if not line.startswith(b"#"):
                fields = line.rstrip(b"\r\n").decode().split("\t")
                break
            head += len(line)                               # bytes of header, skipped when the text is parsed
            if line.startswith(b"#columns:"):
                named = line[9:].decode().split()
            elif line.startswith(b"#chromsize:"):
                sizes.append(line[11:].decode().split()[0])
    if fields is None:
        raise ValueError(f"{text}: no read pairs (no line that does not start with #)")
    if columns is not None:
        use, layout = tuple(int(c) for c in columns), "given"
        if len(use) != 4 or min(use) < 0:
            raise ValueError(f"columns= is four 0-based column numbers (chrom1, pos1, chrom2, pos2), not {columns!r}")
    elif named is not None:
        find = lambda *keys: next((named.index(k) for k in keys if k in named), None)    # noqa: E731
        use, layout = (find("chr1", "chrom1"), find("pos1"), find("chr2", "chrom2"), find("pos2")), "#columns"
        if None in use:
            raise ValueError(f"{text}: the #columns: header ({' '.join(named)}) lacks chr1, pos1, chr2 or pos2; "
                             f"pass columns=(chrom1, pos1, chrom2, pos2), 0-based")
    else:
        fit = [k for k, (c, strand, more) in _LAYOUTS.items()
               if len(fields) > max(*c, *strand, *more, 0) and all(fields[x] in v for x, v in strand.items())
               and all(fields[x].isdigit() for x in (c[1], c[3], *more))]
        if len(fit) != 1:
            raise ValueError(f"{text}: the first data line fits {'none' if not fit else ' and '.join(fit)} of the "
                             f"layouts read without columns= (HiC-Pro allValidPairs, Juicer medium, 4DN pairs); "
                             f"pass columns=(chrom1, pos1, chrom2, pos2), 0-based")
        layout = fit[0]
        use = _LAYOUTS[layout][0]
    if max(use) >= len(fields) or not (fields[use[1]].isdigit() and fields[use[3]].isdigit()):
        raise ValueError(f"{text}: the first data line has no position in columns {use[1]} and {use[3]} "
                         f"(columns chrom1, pos1, chrom2, pos2 = {use}, 0-based): {' '.join(fields)[:200]}")
    return ReadPairsHandle(text, layout, use, head, len(fields), sizes)


class ReadPairsHandle:
    """One read-pairs file: its layout, and the read pairs counted between rows."""

    __slots__ = ("path", "layout", "columns", "_head", "_width", "_sizes")

    def __init__(self, path: str, layout: str, columns: tuple, head: int, width: int, sizes: list):
        self.path, self.layout, self.columns = path, layout, columns
        self._head, self._width, self._sizes = head, width, sizes

    def __repr__(self) -> str:
        return f"ReadPairsHandle({self.path!r}, layout={self.layout!r}, columns={self.columns})"

    def count(self, a, i, j, *, flank: int, min_distance: int = 1000, b=None, block_size: int = 1 << 24):
        """``(count of each pair, names no read lies on)``: the read pairs between row ``i[k]`` of
        ``a`` and row ``j[k]`` of ``b`` (``a`` unless given), for every ``k``, as float64.

        An end of a read pair belongs to the row that holds it, else to the nearest row within
        ``flank`` bases, else to no row. The distance is how far the row must grow to hold the end,
        ``start - p`` for an end on its left and ``p - end + 1`` for one on its right, and a tie
        goes to the left row. Every row competes, also rows in no pair, so the rows of a block
        must not overlap: rows that do raise ``ValueError``. A cis read pair whose ends are fewer
        than ``min_distance`` bases apart is left out; trans read pairs count.

        On one block the count of rows ``(i, j)`` is the number of read pairs with one end
        belonging to ``i`` and the other to ``j``, so a read pair counts for at most one pair of
        rows, and a row paired with itself gets 0. With ``b`` an end is placed among the rows of
        ``a`` and, apart from that, among the rows of ``b``, and a read pair counts for ``(i, j)``
        when one end belongs to row ``i`` of ``a`` and the other to row ``j`` of ``b``, in either
        order, once even when both orders hold. Rows on chromosomes no read lies on get 0, and
        their names come back as the second value. Chromosome names in another style than the
        file's (``chr1`` against ``1``) raise. ``block_size`` is the bytes of text parsed at a
        time; the counts do not depend on it."""
        import pyarrow as pa
        import pyarrow.csv as pacsv
        flank, min_distance = _bases(flank, "flank"), _bases(min_distance, "min_distance")
        i, j = np.asarray(i, np.int64), np.asarray(j, np.int64)
        if i.shape != j.shape or i.ndim != 1:
            raise ValueError(f"count(a, i, j): two 1-D arrays of one length, got shapes {i.shape} and {j.shape}")
        two = b is not None and b is not a
        b = a if b is None else b
        names = list(dict.fromkeys(a._used_names() + b._used_names()))
        index = {n: k for k, n in enumerate(names)}
        hi = np.zeros(len(names), np.int64)                 # the last end of the rows on each chromosome
        for x in (a, b):
            np.maximum.at(hi, np.array([index.get(n, 0) for n in x.genome.names], np.int64)[x.codes], x.ends)
        lim = hi + flank                                    # an end at or past lim is within flank of no row
        off = np.r_[0, np.cumsum(lim + flank + 1)][:-1]     # more than flank bases between two chromosomes
        sa, ea, ra = _flat(a, index, off, " of a" if two else "")
        sb, eb, rb = _flat(b, index, off, " of b") if two else (sa, ea, ra)
        if not len(i):
            return np.zeros(0), []
        nb = len(sb)
        ki, kj = ra[i], rb[j]
        ukey, inverse = np.unique(ki * nb + kj if two else np.minimum(ki, kj) * nb + np.maximum(ki, kj),
                                  return_inverse=True)
        total = np.zeros(len(ukey))
        near = np.zeros(int(off[-1] + lim[-1]) // _CELL + 2, np.int64)   # cells with a base within flank of a row
        for s, e in ((sa, ea), (sb, eb))[:1 + two]:
            near += np.bincount(np.maximum(s - flank, 0) // _CELL, minlength=len(near))
            near -= np.bincount((e - 1 + flank) // _CELL + 1, minlength=len(near))
        near = np.cumsum(near) > 0
        if self._sizes:
            _check_names(names, self._sizes)
        seen, lacking = set(), names
        cols = [str(c) for c in self.columns]
        dic = pa.dictionary(pa.int32(), pa.string())
        options = dict(read_options=pacsv.ReadOptions(column_names=[str(k) for k in range(self._width)]),
                       parse_options=pacsv.ParseOptions(delimiter="\t", quote_char=False),
                       convert_options=pacsv.ConvertOptions(include_columns=cols, column_types={
                           cols[0]: dic, cols[2]: dic, cols[1]: pa.int64(), cols[3]: pa.int64()}))
        tables = (pacsv.read_csv(pa.BufferReader(text), **options)          # parsed on pyarrow's threads
                  for text in _pieces(self.path, self._head, int(block_size)))
        with ThreadPoolExecutor(1) as ahead:                # the next piece is read while this one is counted
            coming = ahead.submit(next, tables, None)
            while (table := coming.result()) is not None:
                coming = ahead.submit(next, tables, None)
                ends = []
                for c, p in ((cols[0], cols[1]), (cols[2], cols[3])):
                    chrom = table.column(c).combine_chunks()
                    got = chrom.dictionary.to_pylist()
                    if not seen.issuperset(got):
                        seen.update(got)
                        lacking = _check_names(names, seen)     # another naming style raises
                    k = np.array([index.get(n, -1) for n in got], np.int64)[chrom.indices.to_numpy(zero_copy_only=False)]
                    ends.append((k, table.column(p).to_numpy()))
                (k1, q1), (k2, q2) = ends
                keep = (k1 >= 0) & (k2 >= 0)
                if min_distance:
                    keep &= (k1 != k2) | (np.abs(q1 - q2) >= min_distance)
                k1, k2 = k1[keep], k2[keep]
                f1 = off[k1] + np.minimum(q1[keep] - 1, lim[k1])
                f2 = off[k2] + np.minimum(q2[keep] - 1, lim[k2])
                keep = near[f1 // _CELL] & near[f2 // _CELL]        # the ends far from every row go before the bisects
                f1, f2 = f1[keep], f2[keep]
                x, y = _assign(sa, ea, f1, flank), _assign(sa, ea, f2, flank)
                if two:
                    u, v = _assign(sb, eb, f2, flank), _assign(sb, eb, f1, flank)
                    h1 = _lookup(np.where((x >= 0) & (u >= 0), x * nb + u, -1), ukey)
                    h2 = _lookup(np.where((y >= 0) & (v >= 0) & ((x != y) | (u != v)), y * nb + v, -1), ukey)
                    total += np.bincount(h1[h1 >= 0], minlength=len(ukey))
                    total += np.bincount(h2[h2 >= 0], minlength=len(ukey))
                else:
                    ok = (x >= 0) & (y >= 0) & (x != y)
                    h = _lookup(np.minimum(x[ok], y[ok]) * nb + np.maximum(x[ok], y[ok]), ukey)
                    total += np.bincount(h[h >= 0], minlength=len(ukey))
        return total[inverse], lacking


def _pieces(path: str, head: int, size: int):
    """The text after the first ``head`` bytes in pieces of about ``size`` bytes, each ending at a
    line end; a ``.gz`` file is read through gzip."""
    import pyarrow as pa
    with pa.input_stream(path, compression="gzip" if path.lower().endswith(".gz") else None) as f:
        f.read(head)
        rest = b""
        while piece := f.read(size):
            cut = piece.rfind(b"\n") + 1
            if cut:
                yield b"".join((rest, memoryview(piece)[:cut])) if rest or cut < len(piece) else piece
                rest = piece[cut:]
            else:                                           # a line longer than the piece
                rest += piece
        if rest:
            yield rest


def _bases(x, name: str) -> int:
    if isinstance(x, bool) or not isinstance(x, (int, np.integer)) or x < 0:
        raise ValueError(f"{name}= is a number of bases, 0 or more, got {x!r}")
    return int(x)


def _flat(loci, index: dict, off: np.ndarray, which: str):
    """``(starts, ends, rank)``: the rows of ``loci`` on the flat axis, sorted, and the place of
    each row in that order. Two rows that overlap raise."""
    at = off[np.array([index.get(n, 0) for n in loci.genome.names], np.int64)[loci.codes]]
    s, e = at + loci.starts, at + loci.ends
    order = np.argsort(s, kind="stable")
    s, e = s[order], e[order]
    bad = np.flatnonzero(s[1:] < e[:-1])
    if len(bad):
        r1, r2 = sorted(int(order[k]) for k in (bad[0], bad[0] + 1))
        where = [f"{loci.chroms[r]}:{loci.starts[r]}-{loci.ends[r]}" for r in (r1, r2)]
        raise ValueError(f"rows {r1} and {r2}{which} overlap ({where[0]} and {where[1]}): an end in both has no "
                         f"single owner, so read pairs are counted on rows that do not overlap; merge them first")
    rank = np.empty(len(order), np.int64)
    rank[order] = np.arange(len(order))
    return s, e, rank


def _assign(s, e, p, flank: int) -> np.ndarray:
    """The sorted row of each flat position ``p``: the row that holds it, else the nearest within
    ``flank`` bases, else -1. A row must grow by ``p - e + 1`` to hold a ``p`` on its right and by
    ``s - p`` to hold one on its left, and a tie goes to the left row."""
    n, far = len(s), np.iinfo(np.int64).max
    i = np.searchsorted(s, p, "right") - 1              # the last row that starts at or before p
    left = np.where(i >= 0, p - e[np.maximum(i, 0)] + 1, far)    # 0 or less: row i holds p
    right = np.where(i + 1 < n, s[np.minimum(i + 1, n - 1)] - p, far)
    return np.where((left <= right) & (left <= flank), i, np.where(right <= flank, i + 1, -1))


def _lookup(keys: np.ndarray, ukey: np.ndarray) -> np.ndarray:
    """The place of each key in the sorted distinct keys ``ukey``, -1 where it is not one."""
    at = np.minimum(np.searchsorted(ukey, keys), len(ukey) - 1)
    return np.where(ukey[at] == keys, at, -1)

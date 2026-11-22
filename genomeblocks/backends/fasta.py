"""FASTA sources: where sequence comes from.

    src = open_fasta("hg38.fa")                 # path, dict, or a source
    src.sizes()                                 # {chrom: length}
    src.fetch("chr1", 1_000, 1_500)             # str, as stored (case kept)
    src.fetch_many(chroms, starts, ends)        # list[str]

A path goes to :class:`IndexedSource`, a pure-Python reader on the samtools
``.fai`` index (built next to the file when missing), so only the requested
bases are read. A gzip / bgzip FASTA cannot be indexed and is read whole into
a :class:`MemorySource`, which also wraps a ``{chrom: str}`` dict as is.
"""
from __future__ import annotations

import os
from typing import Dict, List


def read_fasta(path: str | os.PathLike) -> dict[str, str]:
    """Every record of a FASTA (plain, .gz or .bgz in any case) as ``{name: sequence}``."""
    import gzip
    out, name, chunks = {}, None, []
    op = gzip.open if str(path).lower().endswith((".gz", ".bgz")) else open
    with op(path, "rt") as f:
        for line in f:
            if line.startswith(">"):
                if name is not None:
                    out[name] = "".join(chunks)
                name, chunks = line[1:].split()[0] if line[1:].strip() else "", []
            else:
                chunks.append(line.rstrip("\n\r"))
    if name is not None:
        out[name] = "".join(chunks)
    return out


def _bad_window(start, end):
    raise ValueError(f"window [{start}, {end}) needs 0 <= start <= end")


class _Source:
    def sizes(self) -> Dict[str, int]:
        raise NotImplementedError

    def fetch(self, chrom: str, start: int, end: int) -> str:
        raise NotImplementedError

    def fetch_many(self, chroms, starts, ends) -> List[str]:
        f = self.fetch
        return [f(c, int(s), int(e)) for c, s, e in zip(chroms, starts, ends)]

    def close(self):
        pass


class IndexedSource(_Source):
    """Random access through a samtools-style .fai (name, length, offset,
    line bases, line width) and a memory map of the file."""

    def __init__(self, src):
        import mmap
        path = str(src)
        if path.lower().endswith((".gz", ".bgz")):
            raise ValueError("a gzip FASTA cannot be indexed; open it with MemorySource")
        fai = path + ".fai"
        if os.path.exists(fai) and os.path.getmtime(fai) >= os.path.getmtime(path):
            self.index = _read_fai(fai)
        else:
            self.index = _build_fai(path)
            try:
                with open(fai, "w") as f:
                    for k, (n, off, lb, lw) in self.index.items():
                        f.write(f"{k}\t{n}\t{off}\t{lb}\t{lw}\n")
            except OSError:
                pass                                      # read-only location: keep it in memory
        self._fh = open(path, "rb")
        self._mm = mmap.mmap(self._fh.fileno(), 0, access=mmap.ACCESS_READ)

    def sizes(self):
        return {k: v[0] for k, v in self.index.items()}

    def fetch(self, chrom, start, end):
        start, end = int(start), int(end)
        if start < 0 or start > end:
            _bad_window(start, end)
        n, off, lb, lw = self.index[chrom]
        end = min(end, n)
        if end <= start:
            return ""
        a = off + (start // lb) * lw + start % lb
        b = off + ((end - 1) // lb) * lw + (end - 1) % lb + 1
        return self._mm[a:b].replace(b"\n", b"").replace(b"\r", b"").decode("ascii")

    def close(self):
        self._mm.close()
        self._fh.close()


def _read_fai(path):
    out = {}
    with open(path) as f:
        for line in f:
            p = line.rstrip("\n").split("\t")
            if len(p) >= 5:
                out[p[0]] = (int(p[1]), int(p[2]), int(p[3]), int(p[4]))
    return out


def _build_fai(path):
    """Index a FASTA in one pass (lines of each record must have one length)."""
    out = {}
    name, length, off, lb, lw, last_short = None, 0, 0, 0, 0, False
    pos = 0
    with open(path, "rb") as f:
        for raw in f:
            if raw.startswith(b">"):
                if name is not None:
                    out[name] = (length, off, lb, lw)
                name = raw[1:].split()[0].decode() if raw[1:].strip() else ""
                length, off, lb, lw, last_short = 0, pos + len(raw), 0, 0, False
            elif name is not None:
                bases = len(raw.rstrip(b"\r\n"))
                if lb == 0:
                    lb, lw = bases, len(raw)
                elif last_short or bases > lb:
                    raise ValueError(f"{path}: uneven line lengths in {name}; the indexed reader needs "
                                     f"fixed-width records — reformat (e.g. `seqkit seq -w 60`) or read it "
                                     f"into memory with MemorySource")
                if bases < lb:
                    last_short = True
                length += bases
            pos += len(raw)
    if name is not None:
        out[name] = (length, off, lb, lw)
    return out


class MemorySource(_Source):
    def __init__(self, src):
        if isinstance(src, str) or hasattr(src, "__fspath__"):
            src = read_fasta(str(src))
        else:
            for k in src.keys():                          # shared, not copied: check the values once
                if not isinstance(src[k], str):
                    raise TypeError(f"a FASTA mapping holds str sequences; {k!r} holds "
                                    f"{type(src[k]).__name__}")
        self.d = src
        self._sizes = None

    def sizes(self):
        if self._sizes is None:
            self._sizes = {k: len(v) for k, v in self.d.items()}
        return self._sizes

    def fetch(self, chrom, start, end):
        if start < 0 or start > end:
            _bad_window(start, end)
        return self.d[chrom][start:end]

    def fetch_many(self, chroms, starts, ends):
        d = self.d
        return [d[c][s:e] if 0 <= s <= e else _bad_window(s, e)
                for c, s, e in zip(chroms, starts.tolist() if hasattr(starts, "tolist") else starts,
                                   ends.tolist() if hasattr(ends, "tolist") else ends)]


def open_fasta(src) -> _Source:
    """A sequence source for a FASTA path, a ``{chrom: str}`` mapping, or a source.

    Sources are returned as they are and mappings are wrapped as they are. A
    path goes to the indexed reader, or into memory for a gzip / bgzip file
    (which cannot be indexed)."""
    if isinstance(src, _Source):
        return src
    if hasattr(src, "keys") and hasattr(src, "__getitem__"):
        return MemorySource(src)
    if not (isinstance(src, str) or hasattr(src, "__fspath__")):
        raise TypeError(f"a FASTA is a path, a {{chrom: str}} mapping or a FASTA source, "
                        f"not {type(src).__name__}")
    if str(src).lower().endswith((".gz", ".bgz")):
        return MemorySource(src)                          # gzip cannot be indexed
    return IndexedSource(src)

"""Motifs: read a motif library, find its sites in the rows of a ``Loci``, rank motifs between sets.

    from genomeblocks import motifs

    lib  = motifs.read_motifs("H14INVIVO_meme_format.meme")     # MEME or JASPAR
    hits = motifs.scan(peaks, lib, fasta="hg38.fa", r=100)        # a block: records at distinct sites
    motifs.summary(hits, len(peaks))                              # per motif: rows with a hit, share, best score
    motifs.compare(hits_a, len(a), hits_b, len(b))                # per motif: shares, log2 ratio, Fisher p, rank

Scanning is MOODS (``pip install MOODS-python``), imported when a scan runs. A motif is scored with
the log-odds matrix MOODS makes from its counts (``MOODS.tools.log_odds``, pseudocount 0.01, base 2,
so scores are bits) and hits where the score reaches the cutoff MOODS computes for the p-value and
the background (``MOODS.tools.threshold_from_p``).
"""
from __future__ import annotations

import os
import re
from collections.abc import Mapping
from typing import Optional

import numpy as np

from .genome import Block, Table

PSEUDOCOUNT = 0.01      # MOODS' default: added to the column total, spread by the background
_NSITES = 100.0         # a MEME matrix without nsites= is scaled to this many sites
_Q = 7                  # MOODS lookahead window; a motif narrower than it is scanned with its own width
_MIN_PER_WORKER = 8     # workers=None: one process per this many motifs at least
_LIBRARIES: dict = {}   # (path, mtime, size, format) -> Motifs, so a library read twice is read once
_FORMATS = ("meme", "jaspar")


# ── the library ────────────────────────────────────────────────────────────

class Motifs:
    """Motifs as count matrices: ``names`` (a tuple), ``matrices`` (one read-only ``(width, 4)``
    float array of A C G T counts per motif) and ``lengths`` (widths, int64).

    ``lib["CTCF.H14INVIVO.0.P.B"]`` or ``lib[0]`` is one matrix; ``lib[["A", "B"]]`` and
    :meth:`select` give a library of those motifs. Cutoffs computed by :func:`scan` are kept on
    the library, so a second scan with the same p-value and background does not compute them again.
    """

    __slots__ = ("names", "matrices", "_index", "_cutoffs")

    def __init__(self, names, matrices):
        names = tuple(str(n) for n in names)
        mats = []
        for n, m in zip(names, matrices):
            a = np.array(m, dtype=np.float64)
            if a.ndim != 2 or a.shape[1] != 4 or a.shape[0] == 0:
                raise ValueError(f"motif {n!r}: a matrix is (width, 4) A C G T counts, got shape {a.shape}")
            if not np.isfinite(a).all() or (a < 0).any():
                raise ValueError(f"motif {n!r}: counts are finite and not negative")
            a.flags.writeable = False
            mats.append(a)
        if len(mats) != len(names):
            raise ValueError(f"{len(names)} names and {len(mats)} matrices")
        index = {}
        for i, n in enumerate(names):
            if n in index:
                raise ValueError(f"motif name {n!r} appears twice; a library names each motif once")
            index[n] = i
        self.names, self.matrices, self._index, self._cutoffs = names, tuple(mats), index, {}

    @property
    def lengths(self) -> np.ndarray:
        """Width of every motif (int64)."""
        return np.fromiter(map(len, self.matrices), np.int64, len(self.matrices))

    def __len__(self) -> int:
        return len(self.names)

    def __iter__(self):
        return iter(self.names)

    def __contains__(self, name) -> bool:
        return name in self._index

    def __getitem__(self, key):
        if isinstance(key, str):
            if key not in self._index:
                raise KeyError(f"no motif named {key!r}")
            return self.matrices[self._index[key]]
        if isinstance(key, (int, np.integer)):
            return self.matrices[int(key)]
        return self.select(key)

    def select(self, names) -> "Motifs":
        """The motifs named in ``names`` (a name or a list of names, exact), in that order."""
        idx = self._indices(names)
        out = Motifs([self.names[i] for i in idx], [self.matrices[i] for i in idx])
        out._cutoffs = {k: v[idx] for k, v in self._cutoffs.items()}
        return out

    def _indices(self, names) -> np.ndarray:
        if isinstance(names, str):
            names = [names]
        names = list(names)
        missing = [n for n in names if n not in self._index]
        if missing:
            raise KeyError(f"{len(missing)} name{'s are' if len(missing) > 1 else ' is'} not in the library: "
                           f"{', '.join(map(repr, missing[:3]))}{', ...' if len(missing) > 3 else ''}")
        idx = np.fromiter((self._index[n] for n in names), np.int64, len(names))
        if len(np.unique(idx)) != len(idx):
            raise ValueError("names= names a motif twice")
        return idx

    def to_pandas(self):
        """One row per motif: name, width and consensus (most counted base per position)."""
        import pandas as pd
        return pd.DataFrame({"name": list(self.names), "width": self.lengths,
                             "consensus": ["".join(np.array(list("ACGT"))[m.argmax(1)]) for m in self.matrices]})

    def __repr__(self) -> str:
        head = ", ".join(self.names[:3]) + (", ..." if len(self) > 3 else "")
        return f"Motifs({len(self):,} motif{'' if len(self) == 1 else 's'}: {head})"


def read_motifs(path, *, format: Optional[str] = None) -> Motifs:
    """A :class:`Motifs` library from a MEME file (minimal or full, as HOCOMOCO and JASPAR ship it)
    or a JASPAR file (``>ID name`` headers, then four rows A C G T of counts, bare or bracketed
    ``A [ 1 2 3 ]``); ``.gz`` too. ``format`` is ``"meme"`` or ``"jaspar"``; ``None`` tells them
    apart by the first line. A MEME probability matrix is turned into counts with its ``nsites=``
    (100 when the header has none)."""
    p = os.fspath(path)
    if not os.path.exists(p):
        raise FileNotFoundError(f"no such motif file: {p!r}")
    if format is not None and format not in _FORMATS:
        raise ValueError(f"format is 'meme' or 'jaspar', not {format!r}")
    with _open_text(p) as f:
        text = f.read()
    if format is None:
        first = next((ln.strip() for ln in text.splitlines() if ln.strip()), "")
        format = ("jaspar" if first.startswith(">") else
                  "meme" if first.startswith("MEME version") or re.search(r"^MOTIF\s", text, re.M) else None)
        if format is None:
            raise ValueError(f"{p}: neither MEME (a 'MEME version' line) nor JASPAR ('>' headers); pass format=")
    names, mats = (_read_meme if format == "meme" else _read_jaspar)(text, p)
    if not names:
        raise ValueError(f"{p}: no {format} motifs found")
    return Motifs(names, mats)


def _open_text(path: str):
    import gzip
    return gzip.open(path, "rt") if path.lower().endswith((".gz", ".bgz")) else open(path)


def _number(tok: str, path, name) -> float:
    try:
        return float(tok)
    except ValueError:
        raise ValueError(f"{path}: motif {name!r}: {tok!r} is not a number") from None


def _read_meme(text: str, path):
    """MEME -> (names, (width, 4) counts): probabilities times ``nsites``."""
    names, mats = [], []
    lines = text.splitlines()
    i, n = 0, len(lines)
    while i < n:
        line = lines[i].strip()
        i += 1
        if not line.startswith("MOTIF"):
            continue
        parts = line.split()
        name = parts[1] if len(parts) > 1 else f"motif{len(names) + 1}"
        while i < n and not lines[i].strip().startswith("letter-probability"):
            if lines[i].strip().startswith("MOTIF"):
                raise ValueError(f"{path}: motif {name!r} has no letter-probability matrix")
            i += 1
        if i >= n:
            raise ValueError(f"{path}: motif {name!r} has no letter-probability matrix")
        head = lines[i]
        i += 1
        w = re.search(r"w=\s*(\d+)", head)
        alen = re.search(r"alength=\s*(\d+)", head)
        if alen is not None and int(alen.group(1)) != 4:
            raise ValueError(f"{path}: motif {name!r} has alength={alen.group(1)}; DNA motifs have 4 letters")
        sites = re.search(r"nsites=\s*([0-9.eE+-]+)", head)
        nsites = _number(sites.group(1), path, name) if sites else _NSITES
        rows = []
        while i < n and (w is None or len(rows) < int(w.group(1))):
            vals = lines[i].split()
            if not vals:
                if w is None and rows:
                    break
                i += 1
                continue
            if w is None and not re.match(r"^[0-9.]", vals[0]):
                break
            if len(vals) != 4:
                raise ValueError(f"{path}: motif {name!r}: a matrix row holds 4 numbers, not {len(vals)}")
            rows.append([_number(v, path, name) for v in vals])
            i += 1
        if w is not None and len(rows) != int(w.group(1)):
            raise ValueError(f"{path}: motif {name!r} has {len(rows)} rows, w={w.group(1)}")
        names.append(name)
        mats.append(np.array(rows) * (nsites if nsites > 0 else _NSITES))
    return names, mats


def _read_jaspar(text: str, path):
    """JASPAR -> (names, (width, 4) counts): ``>ID ...`` then rows A C G T, bare or bracketed."""
    names, mats = [], []
    name, rows = None, []

    def flush():
        if name is None:
            return
        if len(rows) != 4:
            raise ValueError(f"{path}: motif {name!r} has {len(rows)} rows, expected A C G T")
        by = {lab or "ACGT"[k]: vals for k, (lab, vals) in enumerate(rows)}
        if set(by) != set("ACGT") or len({len(v) for v in by.values()}) != 1:
            raise ValueError(f"{path}: motif {name!r} needs four rows A C G T of one length")
        names.append(name)
        mats.append(np.array([by[b] for b in "ACGT"], np.float64).T)

    for raw in text.splitlines():
        line = raw.strip()
        if not line:
            continue
        if line.startswith(">"):
            flush()
            head = line[1:].split()
            name, rows = (head[0] if head else f"motif{len(names) + 1}"), []
            continue
        if name is None:
            continue
        lab = None
        if line[0].upper() in "ACGT" and (len(line) == 1 or not line[1].isalnum()):
            lab, line = line[0].upper(), line[1:]
        rows.append((lab, [_number(t, path, name) for t in line.replace("[", " ").replace("]", " ").split()]))
    flush()
    return names, mats


def _library(motifs) -> Motifs:
    """A library from a :class:`Motifs` or a path (read once per file version)."""
    if isinstance(motifs, Motifs):
        return motifs
    if isinstance(motifs, (str, os.PathLike)):
        p = os.path.realpath(os.fspath(motifs))
        try:
            st = os.stat(p)
        except FileNotFoundError:
            raise FileNotFoundError(f"no such motif file: {os.fspath(motifs)!r}") from None
        key = (p, st.st_mtime_ns, st.st_size)
        lib = _LIBRARIES.get(key)
        if lib is None:
            lib = read_motifs(p)
            if len(_LIBRARIES) >= 8:
                _LIBRARIES.pop(next(iter(_LIBRARIES)))
            _LIBRARIES[key] = lib
        return lib
    raise TypeError(f"motifs is a path to a motif file or a Motifs library (read_motifs), not {type(motifs).__name__}")


# ── scanning ───────────────────────────────────────────────────────────────

class Hits(Block):
    """What :func:`scan` gives: a :class:`~genomeblocks.Block` of hit records standing at distinct
    sites. ``hits.at`` is the ``Loci`` of the sites (each interval and strand once, sorted, on the
    scanned table's Assembly); ``hits.data`` is the table of records, one per (site, motif, scanned
    row), with ``motif``, ``score``, ``row`` (the scanned row) and ``site`` (the row of ``hits.at``).
    ``motif`` is the key. ``genome.add("hits", hits)`` adds both."""

    __slots__ = ()

    def summary(self, n_rows: int):
        """:func:`summary` of these hits over ``n_rows`` scanned rows."""
        return summary(self, n_rows)

    def compare(self, n_rows: int, other, n_other: int):
        """:func:`compare` of these hits (``n_rows`` scanned rows) with ``other`` (``n_other``)."""
        return compare(self, n_rows, other, n_other)


def scan(loci, motifs, *, fasta, p: float = 1e-4, r: Optional[int] = None, strand: str = "both",
         background=None, names=None, workers: Optional[int] = None) -> Hits:
    """Every motif hit in the rows of ``loci`` (or in ``center ± r`` of each row): a :class:`Hits`
    block whose records (``motif``, ``score``, ``row``, ``site``) stand at the distinct hit sites.

    ``motifs`` is a :class:`Motifs` or the path of a MEME / JASPAR file, ``fasta`` a FASTA path or
    a ``{chrom: str}`` dict (windows are clipped to the chromosome; rows on chromosomes the FASTA
    lacks are skipped with a warning). ``names`` restricts the scan to those motifs (exact names).
    A hit is a window position whose score reaches the cutoff for p-value ``p`` under
    ``background`` (A C G T frequencies; ``None`` is uniform); bases other than A C G T (either
    case) never hit. ``strand`` is ``"both"``, ``"+"`` (the motif as given) or ``"-"`` (its reverse
    complement); every site is in plus-strand coordinates, its strand saying which matched. The
    same site reached from two overlapping windows is one record per scanned row.

    ``workers`` scans in that many processes (motifs split between them); ``None`` uses up to 8
    when the library has more than a few motifs."""
    from .loci import Loci
    lib = _library(motifs)
    idx = np.arange(len(lib)) if names is None else lib._indices(names)
    p = float(p)
    if not 0.0 < p < 1.0:
        raise ValueError(f"p is a p-value in (0, 1), got {p}")
    if strand not in ("both", "+", "-"):
        raise ValueError(f"strand is 'both', '+' or '-', not {strand!r}")
    bg = _background(background)
    if not isinstance(loci, Loci):
        raise TypeError(f"scan reads the rows of a Loci, not {type(loci).__name__}")
    if r is not None:
        r = int(r)
        if r < 0:
            raise ValueError(f"r is a radius of at least 0, got {r}")
    try:
        import MOODS.scan  # noqa: F401
        import MOODS.tools  # noqa: F401
    except ImportError:
        raise ImportError("motifs.scan needs MOODS: pip install MOODS-python") from None

    seqs = loci.sequences(fasta, r=r)
    n = len(seqs)
    lens = np.fromiter(map(len, seqs), np.int64, n)
    first = np.zeros(n, np.int64)                           # where each window starts in the text
    if n > 1:
        np.cumsum(lens[:-1] + 1, out=first[1:])
    origin = np.maximum(loci.starts if r is None else loci.centers - r, 0)   # genome start of each window
    text = "N".join(seqs)                                   # N between windows: no hit spans two
    del seqs

    key = (p, bg)
    cut = lib._cutoffs.get(key)
    if cut is None:
        cut = lib._cutoffs[key] = np.full((len(lib), 2), np.nan)
    sym = bg[0] == bg[3] and bg[1] == bg[2]                 # the reverse complement scores alike
    widths = lib.lengths[idx]
    work = [(int(i), lib.matrices[i], cut[i, 0], cut[i, 1]) for i in idx.tolist()] if len(text) else []
    parts = _split(work, widths, _workers(workers, len(work)))
    args = [(text, part, bg, p, strand, sym) for part in parts]
    if len(args) <= 1:
        out = [_scan_part(*a) for a in args]
    else:
        from .backends.bigwig import _pool
        with _pool(len(args)) as ex:
            out = list(ex.map(_scan_part, *zip(*args)))

    got = [part for _, part in out]
    for cutoffs, _ in out:
        for i, cf, cr in cutoffs:
            cut[i] = (cf, cr)
    cols = [np.concatenate([g[j] for g in got]) if got else np.zeros(0, t)
            for j, t in enumerate((np.int64, np.int64, np.float64, bool))]
    return _hits(loci, lib, first, origin, *cols)


def _background(background) -> tuple:
    if background is None:
        return (0.25, 0.25, 0.25, 0.25)
    bg = np.asarray(background, np.float64)
    if bg.shape != (4,) or not np.isfinite(bg).all() or (bg <= 0).any() or abs(bg.sum() - 1.0) > 1e-6:
        raise ValueError("background is four A C G T frequencies above 0 that sum to 1")
    return tuple(float(v) for v in bg / bg.sum())


def _workers(workers, n_motifs: int) -> int:
    from .backends.bigwig import _AUTO, _cpus, _daemonic
    if workers is not None:
        workers = int(workers)
        if workers < 1:
            raise ValueError(f"workers must be at least 1, got {workers}")
        if workers > 1 and _daemonic():
            raise ValueError("workers > 1 scans in other processes, and this process is a daemonic worker (of a "
                             "multiprocessing.Pool), which may not start any: pass workers=1, or leave workers out")
        return max(1, min(workers, n_motifs))
    if _daemonic():
        return 1
    return max(1, min(_AUTO, _cpus(), n_motifs // _MIN_PER_WORKER))


def _split(work, widths, k: int) -> list:
    """``work`` in ``k`` parts of about equal cost: widest motifs first, dealt round the parts."""
    if not work:
        return []
    order = np.argsort(-widths, kind="stable")
    return [[work[j] for j in order[g::k].tolist()] for g in range(k) if g < len(work)]


def _scan_part(text: str, part, bg, p: float, strand: str, sym: bool):
    """Scan ``text`` with the motifs of ``part`` ((library index, counts, cutoff +, cutoff -) each;
    a NaN cutoff is computed). Returns the cutoffs and (motif, position, score, minus) arrays."""
    import MOODS.scan
    import MOODS.tools
    cutoffs, mats = [], []
    for i, counts, cf, cr in part:
        lo = MOODS.tools.log_odds(counts.T.tolist(), list(bg), PSEUDOCOUNT, 2)
        rc = MOODS.tools.reverse_complement(lo)
        if np.isnan(cf):
            cf = MOODS.tools.threshold_from_p(lo, list(bg), p)
        if np.isnan(cr):
            cr = cf if sym else MOODS.tools.threshold_from_p(rc, list(bg), p)
        cutoffs.append((i, cf, cr))
        w = len(counts)
        if strand != "-":
            mats.append((i, False, w, lo, cf))
        if strand != "+":
            mats.append((i, True, w, rc, cr))
    mot, pos, score, minus = [], [], [], []
    for group in ([m for m in mats if m[2] >= _Q], [m for m in mats if m[2] < _Q]):
        if not group:
            continue
        sc = MOODS.scan.Scanner(min(_Q, min(m[2] for m in group)))   # a hit is missed when the window is wider
        sc.set_motifs([m[3] for m in group], list(bg), [float(m[4]) for m in group])
        for (i, neg, _, _, _), found in zip(group, sc.scan(text)):
            k = len(found)
            if not k:
                continue
            pos.append(np.fromiter((h.pos for h in found), np.int64, k))
            score.append(np.fromiter((h.score for h in found), np.float64, k))
            mot.append(np.full(k, i, np.int64))
            minus.append(np.full(k, neg, bool))
    if not pos:
        return cutoffs, (np.zeros(0, np.int64), np.zeros(0, np.int64), np.zeros(0, np.float64), np.zeros(0, bool))
    return cutoffs, tuple(np.concatenate(v) for v in (mot, pos, score, minus))


def _hits(loci, lib: Motifs, first, origin, mot, pos, score, minus) -> Hits:
    """Text positions -> records at distinct sites on the scanned table's Assembly."""
    from .loci import Loci
    row = np.searchsorted(first, pos, side="right") - 1
    start = origin[row] + (pos - first[row])
    end = start + lib.lengths[mot]
    code = loci.codes[row]
    strands = np.where(minus, 2, 1).astype(np.int8)
    rank = loci.assembly.rank[code]
    o = np.lexsort((row, mot, strands, end, start, rank))
    row, mot, score, start, end, code, strands, rank = (a[o] for a in (row, mot, score, start, end, code, strands, rank))
    new = np.ones(len(o), bool)
    if len(o) > 1:
        new[1:] = (rank[1:] != rank[:-1]) | (start[1:] != start[:-1]) | (end[1:] != end[:-1]) | (strands[1:] != strands[:-1])
    site = np.cumsum(new) - 1
    sites = Loci(code[new], start[new], end[new], strands[new], assembly=loci.assembly, is_sorted=True)
    names = np.array(lib.names) if len(lib) else np.zeros(0, "U1")
    records = Table({"motif": names[mot], "score": score, "row": row, "site": site})
    return Hits(records, at=sites, rows="site", key="motif")


# ── per-motif tables ───────────────────────────────────────────────────────

def _records(hits):
    data = hits.data if isinstance(hits, Block) else hits
    if not (isinstance(data, Mapping) or hasattr(data, "columns")):
        raise TypeError(f"hits are what scan gives (a Hits block), not {type(hits).__name__}")
    return np.asarray(data["motif"]), np.asarray(data["row"], np.int64), np.asarray(data["score"], np.float64)


def _per_motif(hits, n_rows: int, what: str):
    """(motif names, rows with a hit, mean best score per row with a hit) of a hits table."""
    motif, row, score = _records(hits)
    n_rows = int(n_rows)
    if len(row) and (row.min() < 0 or row.max() >= n_rows):
        raise ValueError(f"{what}: the hits name scanned row {int(row.max())}, so n_rows is more than {n_rows}")
    if n_rows < 1:
        raise ValueError(f"{what}: n_rows is the number of scanned rows, at least 1, got {n_rows}")
    names, m = np.unique(motif, return_inverse=True)
    pair = m.astype(np.int64) * n_rows + row
    o = np.lexsort((-score, pair))
    pair, score = pair[o], score[o]
    best = np.ones(len(pair), bool)
    best[1:] = pair[1:] != pair[:-1]                          # first of each (motif, row): its best score
    who = pair[best] // n_rows
    k = np.bincount(who, minlength=len(names))
    total = np.bincount(who, weights=score[best], minlength=len(names))
    with np.errstate(invalid="ignore"):
        return names, k, total / k


def summary(hits, n_rows: int):
    """Per motif of ``hits`` (what :func:`scan` gives) over ``n_rows`` scanned rows: ``rows`` with
    at least one hit, their ``share`` of ``n_rows``, and ``best_score``, the mean over those rows of
    the best score in each. A pandas DataFrame, most rows first; motifs with no hit are absent."""
    import pandas as pd
    names, k, best = _per_motif(hits, n_rows, "summary")
    df = pd.DataFrame({"motif": names, "rows": k, "share": k / int(n_rows), "best_score": best})
    return df.sort_values(["rows", "motif"], ascending=[False, True], ignore_index=True)


def compare(hits_a, n_a: int, hits_b, n_b: int):
    """Motifs ranked by enrichment between two scanned sets: per motif hit in either, the rows with
    a hit and their share in each (``rows_a``, ``share_a``, ``rows_b``, ``share_b``),
    ``log2_ratio = log2(share_a / share_b)`` (``inf`` / ``-inf`` when one share is 0), the two-sided
    Fisher exact ``p`` of the 2 x 2 table (rows with / without a hit in a and b), and ``rank``: 1 is
    the motif most significantly higher in a, the last the one most significantly higher in b
    (ordered by ``sign(log2_ratio) * -log10(p)``, then by ``log2_ratio``). A pandas DataFrame in
    rank order."""
    import pandas as pd
    from scipy.stats import fisher_exact
    na, ka, _ = _per_motif(hits_a, n_a, "compare")
    nb, kb, _ = _per_motif(hits_b, n_b, "compare")
    n_a, n_b = int(n_a), int(n_b)
    names = np.union1d(na, nb)
    ra = np.zeros(len(names), np.int64)
    rb = np.zeros(len(names), np.int64)
    ra[np.searchsorted(names, na)] = ka
    rb[np.searchsorted(names, nb)] = kb
    sa, sb = ra / n_a, rb / n_b
    with np.errstate(divide="ignore", invalid="ignore"):
        lr = np.log2(sa) - np.log2(sb)
    pv = np.fromiter((fisher_exact([[x, n_a - x], [y, n_b - y]])[1] for x, y in zip(ra.tolist(), rb.tolist())),
                     np.float64, len(names))
    with np.errstate(divide="ignore"):
        signed = np.sign(lr) * -np.log10(pv)
    order = np.lexsort((names, -lr, -signed))
    rank = np.empty(len(names), np.int64)
    rank[order] = np.arange(1, len(names) + 1)
    df = pd.DataFrame({"motif": names, "rows_a": ra, "share_a": sa, "rows_b": rb, "share_b": sb,
                       "log2_ratio": lr, "p": pv, "rank": rank})
    return df.iloc[order].reset_index(drop=True)

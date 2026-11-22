"""Motifs: one motif library, scanned by lightmotif.

A :class:`Library` holds motifs as count matrices (W x 4, A C G T) whatever
they were read from — a JASPAR / jaspar16 / TRANSFAC / uniprobe / MEME file
(parsed here, in pure Python), Biopython ``Bio.motifs`` objects, lightmotif
motifs, or plain arrays. Each motif is scored with one log-odds matrix,

    log2( (count + 0.1) / (column total + 0.4) / 0.25 )

computed bit for bit the way lightmotif computes it (float32, its summation
order, the platform ``log2f``), and lightmotif (SIMD) scans that matrix. A
hit is a window position whose score is at least the threshold; windows
containing N never hit. :func:`threshold_from_pvalue` turns a p-value into a
per-motif score cutoff.

Sequences are scanned as one block of windows: each motif is scanned once
over the concatenation and the hits are split back per window (a hit that
would straddle two windows is dropped), so per-window results equal scanning
each window on its own.

Every array a :class:`Library` or :class:`Block` holds (count matrices,
cached log-odds, window rows and offsets) is read-only, so objects share
them safely; arrays returned to the caller are new and writable.
"""
from __future__ import annotations

import os
import re
import warnings
from typing import List, Optional, Sequence

import numpy as np

from .._props import freeze
from .._table import TableMixin

_ACGT_FROM_LM = [0, 1, 3, 2]                    # lightmotif columns are A C T G N
_BAD = re.compile(r"[^ACGTN]")
_LOG2F = None


def _log2f(x: np.ndarray) -> np.ndarray:
    """float32 log2 through the platform C library — what lightmotif's Rust
    ``f32::log2`` calls — so the matrices match it bit for bit; a correctly
    rounded float64 log2 when no C library can be loaded."""
    global _LOG2F
    if _LOG2F is None:
        try:
            import ctypes
            import ctypes.util
            libm = ctypes.CDLL(ctypes.util.find_library("m") or "libm.so.6")
            f = libm.log2f
            f.restype, f.argtypes = ctypes.c_float, [ctypes.c_float]
            _LOG2F = np.frompyfunc(lambda v: f(v), 1, 1)
        except (OSError, AttributeError, TypeError):
            _LOG2F = False
    x = np.asarray(x, np.float32)
    if _LOG2F is False:
        return np.log2(x.astype(np.float64)).astype(np.float32)
    return np.asarray(_LOG2F(x), dtype=np.float32)


def _logodds_matrix(counts, pseudocount: float) -> np.ndarray:
    """(W x 4) log2-odds of a (W x 4) A C G T count matrix against a uniform
    background — lightmotif's ``normalize(p).log_odds()``, reproduced exactly
    (float32 arithmetic summed in its A C T G order), returned as a new float64 array."""
    c = np.asarray(counts, np.float32)
    p = np.float32(pseudocount)
    a, cc, g, t = c[:, 0] + p, c[:, 1] + p, c[:, 2] + p, c[:, 3] + p
    total = ((a + cc) + t) + g
    freq = np.stack([a / total, cc / total, g / total, t / total], 1).astype(np.float32)
    return _log2f(freq / np.float32(0.25)).astype(np.float64)


def _dp_tail(q: np.ndarray, floor: int = 0):
    """Distribution of the shifted integer score S = sum_j (q[j, b_j] - min_j) under
    a uniform background, kept only from ``floor`` up (lower partial sums that can
    no longer reach ``floor`` are dropped). Returns (P(S = floor + i))_i."""
    mins = q.min(1)
    d = q - mins[:, None]
    rng = d.max(1)
    rem = np.concatenate([np.cumsum(rng[::-1])[::-1][1:], [0]])       # most the later columns can add
    lo, dist = 0, np.ones(1)
    for j in range(len(d)):
        hi = lo + len(dist) - 1 + int(rng[j])
        new_lo = max(lo, floor - int(rem[j]))
        new = np.zeros(hi - new_lo + 1)
        for b in range(4):
            a = lo + int(d[j, b]) - new_lo                             # where dist[0] lands
            s0 = max(0, -a)
            if s0 < len(dist):
                new[a + s0:a + len(dist)] += 0.25 * dist[s0:]
        lo, dist = new_lo, new
    return lo, dist


def threshold_from_pvalue(lo_matrix, pvalue: float, *, resolution: float = 1e-3) -> float:
    """The smallest score ``s`` with P(score >= s) <= ``pvalue`` for one (W x 4)
    log-odds matrix, under a uniform background — exact on a ``resolution`` grid
    (agrees with MOODS' ``threshold_from_p`` to a few thousandths of a bit).

    A coarse pass bounds the answer from below, so the exact pass only builds
    the upper tail of the score distribution. A motif too short to reach
    ``pvalue`` (a 6-mer at p < 4^-6) gets ``inf``: no window is that rare, so no
    hit — FIMO's rule (a cutoff at the best possible score would hang on
    float32 vs float64 rounding)."""
    m = np.asarray(lo_matrix, np.float64)
    q = np.rint(m / resolution).astype(np.int64)
    base = int(q.min(1).sum())
    coarse = max(resolution * 20, 0.02)
    qc = np.rint(m / coarse).astype(np.int64)
    lo_c, dist_c = _dp_tail(qc)
    tail_c = np.cumsum(dist_c[::-1])[::-1]
    kc = np.flatnonzero(tail_c <= pvalue)
    if len(kc):
        t_c = (lo_c + kc[0] + int(qc.min(1).sum())) * coarse
        floor = int(np.floor((t_c - len(m) * coarse - coarse) / resolution)) - base - 1
        floor = max(floor, 0)
    else:
        floor = 0
    lo, dist = _dp_tail(q, floor)
    tail = np.cumsum(dist[::-1])[::-1]
    k = np.flatnonzero(tail <= pvalue)
    if floor and (not len(k) or k[0] == 0):                            # bound not below the answer: no pruning
        lo, dist = _dp_tail(q, 0)
        tail = np.cumsum(dist[::-1])[::-1]
        k = np.flatnonzero(tail <= pvalue)
    if not len(k):
        return float("inf")
    return float((lo + k[0] + base) * resolution)


# ── the library ────────────────────────────────────────────────────────────

class Library(TableMixin):
    """Motifs as (W x 4) count matrices plus their names.

    As a table (name, description, width, consensus): ``len``, ``shape``,
    ``columns``, ``head()``, ``describe()``, ``to_pandas()`` and the Arrow /
    dataframe protocols; ``lib['CTCF']`` / ``lib[0]`` is a count matrix.
    Count matrices and cached log-odds are read-only, so libraries built by
    ``take`` / ``select`` share them with their source safely."""

    def __init__(self, names: Sequence[str], counts: Sequence, descriptions: Optional[Sequence[str]] = None,
                 *, pseudocount: float = 0.1, _logodds: Optional[List[Optional[np.ndarray]]] = None):
        self.names = list(names)
        self.counts = [freeze(c, np.float64) for c in counts]       # a writable input is copied once
        self.descriptions = list(descriptions) if descriptions is not None else [""] * len(self.names)
        if not len(self.names) == len(self.counts) == len(self.descriptions):
            raise ValueError(f"names, counts and descriptions differ in length "
                             f"({len(self.names)}, {len(self.counts)}, {len(self.descriptions)})")
        for n, c in zip(self.names, self.counts):
            if c.ndim != 2 or c.shape[1] != 4:
                raise ValueError(f"motif {n!r}: count matrix of shape {c.shape}, expected (W, 4) "
                                 f"with A C G T columns")
        self.pseudocount = pseudocount
        self._lo = _logodds
        self._cut = {}                                              # (motif row, pvalue) -> score cutoff

    def __len__(self):
        return len(self.names)

    def __repr__(self):
        head = ", ".join(self.names[:4]) + (", ..." if len(self) > 4 else "")
        return f"Library({len(self)} motifs: {head})"

    @property
    def widths(self) -> np.ndarray:
        return np.array([len(c) for c in self.counts], np.int64)

    # ── like a DataFrame ─────────────────────────────────────────────────
    @property
    def columns(self) -> list:
        return ["name", "description", "width", "consensus"]

    def consensus(self, i: int) -> str:
        """The most frequent base at each position of motif ``i``."""
        return "".join("ACGT"[k] for k in self.counts[i].argmax(1))

    def to_pandas(self):
        import pandas as pd
        return pd.DataFrame({"name": self.names, "description": self.descriptions, "width": self.widths,
                             "consensus": [self.consensus(i) for i in range(len(self))]})

    def to_arrow(self):
        import pyarrow as pa
        return pa.Table.from_pandas(self.to_pandas(), preserve_index=False)

    def head(self, n: int = 5):
        return self.to_pandas().head(n)

    def tail(self, n: int = 5):
        return self.to_pandas().tail(n)

    def describe(self):
        import pandas as pd
        w = self.widths
        rows = [("motifs", len(self)), ("width min", int(w.min()) if len(w) else 0),
                ("width median", float(np.median(w)) if len(w) else 0.0),
                ("width max", int(w.max()) if len(w) else 0), ("pseudocount", self.pseudocount),
                ("log-odds", "log2((count + p) / (total + 4p) / 0.25)")]
        return pd.DataFrame(rows, columns=["", "value"]).set_index("").rename_axis(None)

    summary = describe

    def __iter__(self):
        return iter(self.names)

    def __getitem__(self, key):
        """``lib[i]`` or ``lib['name']``: the (W x 4) count matrix of that motif (read-only)."""
        if isinstance(key, (int, np.integer)):
            return self.counts[int(key)]
        if isinstance(key, str):
            if key in self.names:
                return self.counts[self.names.index(key)]
            hits, _ = self._match(key, "substring")
            if len(hits) == 1:
                return self.counts[hits[0]]
            raise KeyError(f"no motif named {key!r}" + (f" ({len(hits)} match the substring: use select())"
                                                        if hits else ""))
        raise TypeError("index a Library with a motif name or a position")

    def _repr_html_(self):
        from .._display import table_html
        df = self.to_pandas()
        n = len(df)
        import pandas as pd
        show, gap = (pd.concat([df.head(6), df.tail(3)]), 5) if n > 10 else (df, None)
        return table_html(f"Library · {n:,} motifs", list(df.columns),
                          [list(r) for r in show.itertuples(index=False)], gap_after=gap,
                          note=f"pseudocount {self.pseudocount} · lib[name] gives the count matrix")

    def logodds(self, i: int) -> np.ndarray:
        """(W x 4) log2-odds matrix of motif ``i`` (A C G T columns): the cached
        array itself, read-only. The cache is filled lazily and never invalidated."""
        if self._lo is None:
            self._lo = [None] * len(self)
        if self._lo[i] is None:
            lo = _logodds_matrix(self.counts[i], self.pseudocount)
            lo.flags.writeable = False
            self._lo[i] = lo
        return self._lo[i]

    def _cutoff(self, i: int, pvalue: float) -> float:
        """Score cutoff of motif ``i`` at ``pvalue`` (:func:`threshold_from_pvalue`),
        computed once per library, motif and p-value."""
        key = (range(len(self))[i], pvalue)
        cut = self._cut.get(key)
        if cut is None:
            cut = self._cut[key] = threshold_from_pvalue(self.logodds(i), pvalue)
        return cut

    def pfm(self, i: int, pseudo: float = 0.01) -> np.ndarray:
        """(4 x W) probability matrix (rows A C G T)."""
        c = self.counts[i] + pseudo
        return (c / c.sum(1, keepdims=True)).T

    def select(self, motifs=None, match: str = "substring") -> "Library":
        """The motifs named in ``motifs`` (``None`` keeps all). ``match='substring'``
        is case-insensitive and also searches the descriptions (TF symbols in
        JASPAR headers); ``'exact'`` compares names verbatim."""
        idx, missing = self._match(motifs, match)
        _warn_unmatched(missing)
        return self.take(idx)

    def indices(self, motifs=None, match: str = "substring") -> List[int]:
        """Positions of the motifs ``select`` keeps, in library order; queries that
        match nothing raise one ``UserWarning`` naming them."""
        idx, missing = self._match(motifs, match)
        _warn_unmatched(missing)
        return idx

    def _match(self, motifs, match: str):
        """(positions in library order, queries that matched nothing)."""
        if match not in ("exact", "substring"):
            raise ValueError(f"match must be 'exact' or 'substring', got {match!r}")
        if motifs is None:
            return list(range(len(self))), []
        queries = [motifs] if isinstance(motifs, str) else list(motifs)
        if match == "exact":
            wanted, have = set(queries), set(self.names)
            idx = [i for i, n in enumerate(self.names) if n in wanted]
            missing = [q for q in queries if q not in have]
        else:
            low = [q.lower() for q in queries]
            keys = [(n.lower(), d.lower()) for n, d in zip(self.names, self.descriptions)]
            idx = [i for i, (n, d) in enumerate(keys) if any(x in n or (d and x in d) for x in low)]
            missing = [q for q, x in zip(queries, low) if not any(x in n or (d and x in d) for n, d in keys)]
        return idx, list(dict.fromkeys(missing))

    def take(self, idx) -> "Library":
        """A new Library of the motifs at ``idx`` (list semantics), sharing their
        read-only count and log-odds arrays and their cached cutoffs."""
        rows = [range(len(self))[i] for i in idx]
        lo = None if self._lo is None else [self._lo[i] for i in rows]
        out = Library([self.names[i] for i in rows], [self.counts[i] for i in rows],
                      [self.descriptions[i] for i in rows], pseudocount=self.pseudocount, _logodds=lo)
        if self._cut:
            by_row = {}
            for (r, p), cut in self._cut.items():
                by_row.setdefault(r, []).append((p, cut))
            out._cut = {(k, p): cut for k, r in enumerate(rows) for p, cut in by_row.get(r, ())}
        return out

    def factors(self, annotation=None):
        """Motif rows to transcription-factor symbols, as the motif file states them.

        ``annotation=None`` reads ``descriptions`` (the JASPAR header ``>MA0058.1
        MAX::MYC`` gives ``MAX`` and ``MYC``); a path reads the HOCOMOCO v11
        annotation table (``Model`` -> ``Transcription factor``). Returns a long
        DataFrame ``row, name, factor`` in library order; motifs without a factor
        get no row and one ``UserWarning`` with their count."""
        import pandas as pd
        rows, factors = [], []
        if annotation is None:
            source = "descriptions (for HOCOMOCO, pass its annotation file)"
            for i, d in enumerate(self.descriptions):
                for f in (d or "").split("::"):
                    if f.strip():
                        rows.append(i)
                        factors.append(f.strip())
        else:
            path = os.fspath(annotation)
            if not os.path.exists(path):
                raise FileNotFoundError(f"no such annotation file: {path!r}")
            source = f"annotation table {path!r}"
            tf = _hocomoco_factors(path)
            for i, n in enumerate(self.names):
                if tf.get(n):
                    rows.append(i)
                    factors.append(tf[n])
        if not rows:
            raise ValueError(f"no motif of the library gets a factor from the {source}")
        n_none = len(self) - len(set(rows))
        if n_none:
            warnings.warn(f"{n_none} of {len(self)} motifs get no factor from the {source}", UserWarning,
                          stacklevel=2)
        return pd.DataFrame({"row": np.array(rows, np.int64),
                             "name": pd.Series([self.names[i] for i in rows], dtype=object),
                             "factor": pd.Series(factors, dtype=object)})

    # ── export ──────────────────────────────────────────────────────────
    def to_meme(self, path: str, pseudo: float = 0.01):
        """Write the library as MEME minimal format (probabilities)."""
        write_meme({n: self.pfm(i, pseudo) for i, n in enumerate(self.names)}, path)

    def to_jaspar(self, path: str):
        """Write the library as JASPAR (bracketed, jaspar16) counts."""
        with open(path, "w") as f:
            for n, c, d in zip(self.names, self.counts, self.descriptions):
                f.write(f">{n} {d}".rstrip() + "\n")
                for k, b in enumerate("ACGT"):
                    f.write(f"{b}  [ " + " ".join(f"{v:g}" for v in c[:, k]) + " ]\n")


def _warn_unmatched(missing):
    if missing:
        warnings.warn(f"{len(missing)} motif quer{'y' if len(missing) == 1 else 'ies'} matched nothing: "
                      + ", ".join(repr(q) for q in missing), UserWarning, stacklevel=3)


def _hocomoco_factors(path: str) -> dict:
    """``{Model: Transcription factor}`` from a HOCOMOCO v11 annotation table
    (tab-separated, header row; read as text with polars). The first row of a
    repeated model wins; empty factors are left out."""
    import polars as pl
    try:
        table = pl.read_csv(path, separator="\t", infer_schema=False)
    except Exception as e:                           # noqa: BLE001 — polars has many error classes
        raise ValueError(f"{path}: cannot read as a tab-separated table: {e}") from None
    missing = [c for c in ("Model", "Transcription factor") if c not in table.columns]
    if missing:
        raise ValueError(f"{path}: no column {', '.join(repr(c) for c in missing)}; "
                         f"expected the HOCOMOCO v11 annotation table")
    table = (table.select(pl.col("Model"), pl.col("Transcription factor").str.strip_chars())
             .unique(subset="Model", keep="first", maintain_order=True))
    return {m: f for m, f in table.iter_rows() if m and f}


def write_meme(pfms: dict, path: str, *, alphabet: str = "ACGT", bg=(0.25, 0.25, 0.25, 0.25)):
    """Write ``{name: (4 x W) probability matrix}`` as MEME minimal format."""
    bg_str = " ".join(f"{a} {p:.4f}" for a, p in zip(alphabet, bg))
    with open(path, "w") as f:
        f.write(f"MEME version 4\n\nALPHABET= {alphabet}\n\nstrands: + -\n\n"
                f"Background letter frequencies\n{bg_str}\n\n")
        for name, pfm in pfms.items():
            pfm = np.asarray(pfm, float)
            f.write(f"MOTIF {name}\nletter-probability matrix: alength= 4 w= {pfm.shape[1]}\n")
            for j in range(pfm.shape[1]):
                f.write(" ".join(f"{pfm[i, j]:.6f}" for i in range(4)) + "\n")
            f.write("\n")


def _read_meme(path, nsites: float = 100.0):
    """MEME (minimal or full) -> (names, counts, descriptions). Probabilities are
    scaled by the motif's ``nsites`` (100 when absent) to give counts."""
    names, counts, descs = [], [], []
    with _open_text(path) as f:
        lines = f.read().splitlines()
    i = 0
    while i < len(lines):
        line = lines[i].strip()
        if line.startswith("MOTIF"):
            parts = line.split()
            name = parts[1] if len(parts) > 1 else f"motif{len(names) + 1}"
            desc = " ".join(parts[2:])
            i += 1
            while i < len(lines) and not lines[i].strip().startswith("letter-probability"):
                i += 1
            if i >= len(lines):
                break
            hdr = lines[i]
            w = int(re.search(r"w=\s*(\d+)", hdr).group(1))
            m = re.search(r"nsites=\s*([\d.eE+-]+)", hdr)
            n = float(m.group(1)) if m else nsites
            rows = []
            i += 1
            while len(rows) < w and i < len(lines):
                vals = lines[i].split()
                if vals:
                    rows.append([_num(v, path, f"motif {name!r}") for v in vals[:4]])
                i += 1
            names.append(name)
            counts.append(np.array(rows) * n)
            descs.append(desc)
        else:
            i += 1
    return names, counts, descs


def load_motifs(src, format: str = "jaspar") -> Library:
    """A :class:`Library` from a motif file or motif objects.

    ``src`` may be a path (``format`` = 'jaspar' (raw counts), 'jaspar16'
    (bracketed), 'transfac', 'uniprobe' or 'meme'; ``.gz`` too), a
    ``Library`` (returned itself), one or many Biopython ``Bio.motifs.Motif``,
    lightmotif motifs, a ``{name: matrix}`` dict of counts / probabilities
    (4 x W or W x 4, rows or columns in A C G T order), or bare matrices.
    Probability matrices (rows summing to 1) are scaled to 100 sites. Unnamed
    motifs are ``motif1``, ``motif2``, ...
    """
    if isinstance(src, Library):
        return src
    if isinstance(src, str) or hasattr(src, "__fspath__"):
        path = os.fspath(src)
        if not os.path.exists(path):
            raise FileNotFoundError(f"no such motif file: {path!r}")
        if format not in _FORMATS:
            raise ValueError(f"unknown motif format {format!r}; use one of {', '.join(_FORMATS)}")
        reader = {"jaspar": _read_jaspar, "jaspar16": _read_jaspar, "transfac": _read_transfac,
                  "uniprobe": _read_uniprobe, "meme": _read_meme}[format]
        names, counts, descs = reader(path)
        if not names:
            raise ValueError(f"{path}: no {format} motifs found; pass format= for another layout "
                             f"({', '.join(repr(f) for f in _FORMATS)})")
        return Library(names, [_owned(c) for c in counts], descs)
    if isinstance(src, np.ndarray):
        src = [src]
    if isinstance(src, (list, tuple)) and src and all(isinstance(a, (np.ndarray, list, tuple)) for a in src):
        src = {f"motif{k + 1}": a for k, a in enumerate(src)}       # bare matrices
    if isinstance(src, dict):
        names, counts = [], []
        for k, v in src.items():
            a = np.array(v, np.float64)                               # own buffer: the caller's stays apart
            if a.ndim == 2 and a.shape[0] == 4 and a.shape[1] != 4:
                a = a.T
            if a.ndim == 2 and np.allclose(a.sum(1), 1.0):
                a *= 100.0
            names.append(str(k))
            counts.append(_owned(a))
        return Library(names, counts)
    items = list(src) if not hasattr(src, "counts") else [src]
    names, counts, descs = [], [], []
    for m in items:
        c = m.counts
        if hasattr(c, "keys"):                                       # Biopython
            a = np.array([c[b] for b in "ACGT"], np.float64).T
            names.append(getattr(m, "matrix_id", None) or getattr(m, "name", None) or f"motif{len(names) + 1}")
            descs.append(getattr(m, "name", "") or "")
        else:                                                         # lightmotif
            a = np.asarray(c, np.float64)[:, _ACGT_FROM_LM]
            names.append(_lm_name(m, len(names)))
            descs.append(getattr(m, "description", "") or "")
        counts.append(_owned(a))
    return Library(names, counts, descs)


_FORMATS = ("jaspar", "jaspar16", "transfac", "uniprobe", "meme")


def _owned(a: np.ndarray) -> np.ndarray:
    """Freeze a float64 matrix this module built (no caller holds it), so the
    Library shares it instead of copying it."""
    a.flags.writeable = False
    return a


def _open_text(path):
    import gzip
    return gzip.open(path, "rt") if str(path).lower().endswith(".gz") else open(path)


def _num(tok: str, path, what) -> float:
    try:
        return float(tok)
    except ValueError:
        raise ValueError(f"{path}: {what}: {tok!r} is not a number") from None


def _read_jaspar(path):
    """JASPAR, raw (four rows of counts) or bracketed (``A [ ... ]``), one or many
    motifs: ``>ID description`` then the A C G T rows. Names and descriptions
    follow lightmotif: the ID, then the rest of the header line."""
    names, counts, descs = [], [], []
    name, desc, rows = None, "", []

    def flush():
        if name is None:
            return
        if len(rows) != 4:
            raise ValueError(f"{path}: motif {name!r} has {len(rows)} rows, expected A C G T")
        by = {}
        for k, (lab, vals) in enumerate(rows):
            by[lab or "ACGT"[k]] = vals
        if set(by) != set("ACGT") or len({len(v) for v in by.values()}) != 1:
            raise ValueError(f"{path}: motif {name!r} needs four equal-length rows A C G T")
        names.append(name)
        descs.append(desc)
        counts.append(np.array([by[b] for b in "ACGT"], np.float64).T)

    with _open_text(path) as f:
        for raw in f:
            line = raw.strip()
            if not line:
                continue
            if line.startswith(">"):
                flush()
                head = line[1:].strip().split(None, 1)
                name = head[0] if head else f"motif{len(names) + 1}"
                desc = head[1].strip() if len(head) > 1 else ""
                rows = []
                continue
            if name is None:
                continue
            lab = None
            if line[0].upper() in "ACGT" and not line[0].isdigit() and (len(line) == 1 or not line[1].isalnum()):
                lab, line = line[0].upper(), line[1:]
            line = line.replace("[", " ").replace("]", " ")
            rows.append((lab, [_num(t, path, f"motif {name!r}") for t in line.split()]))
    flush()
    return names, counts, descs


def _read_transfac(path):
    """TRANSFAC matrices (``P0`` / ``PO`` header, numbered rows, ``//`` between
    motifs). Name: NA, else ID, else AC (as lightmotif); description: DE.
    Rows of frequencies are scaled to 100 sites."""
    names, counts, descs = [], [], []
    cur = {}

    def flush():
        if cur.get("rows"):
            order = cur.get("order") or list("ACGT")
            rows = np.array(cur["rows"], np.float64)
            m = np.zeros((len(rows), 4))
            for k, b in enumerate(order[:rows.shape[1]]):
                if b in "ACGT":
                    m[:, "ACGT".index(b)] = rows[:, k]
            if np.any(m % 1):                                     # frequencies, not counts
                m = m / np.maximum(m.sum(1, keepdims=True), 1e-12) * 100.0
            names.append(cur.get("NA") or cur.get("ID") or cur.get("AC") or f"motif{len(names) + 1}")
            descs.append(cur.get("DE", ""))
            counts.append(m)
        cur.clear()

    with _open_text(path) as f:
        for raw in f:
            line = raw.rstrip("\n")
            if not line.strip():
                continue
            if line.startswith("//"):
                flush()
                continue
            key, rest = line[:2], line[2:].strip()
            if key in ("AC", "ID", "NA", "DE") and key not in cur:
                cur[key] = rest
            elif key in ("P0", "PO"):
                cur["order"] = [x.upper() for x in rest.split()]
                cur["rows"] = []
            elif "rows" in cur and line.split()[0].isdigit():
                vals = line.split()[1:]
                n = len(cur.get("order") or "ACGT")
                cur["rows"].append([_num(v, path, "matrix row") for v in vals[:n]])
    flush()
    return names, counts, descs


def _read_uniprobe(path):
    """UniPROBE: an optional name line, then ``A:`` ``C:`` ``G:`` ``T:`` rows of
    probabilities (one or many motifs, blank lines between). Scaled to 100 sites."""
    names, counts, descs = [], [], []
    name, rows = None, {}

    def flush():
        if len(rows) == 4:
            m = np.array([rows[b] for b in "ACGT"], np.float64).T
            m = m / np.maximum(m.sum(1, keepdims=True), 1e-12) * 100.0
            names.append(name or f"motif{len(names) + 1}")
            descs.append("")
            counts.append(m)
        elif rows:
            raise ValueError(f"{path}: motif {name!r} needs rows A: C: G: T:")

    with _open_text(path) as f:
        for raw in f:
            line = raw.strip()
            if not line:
                continue
            lab = line[:2].upper()
            if len(lab) == 2 and lab[1] == ":" and lab[0] in "ACGT":
                rows[lab[0]] = [_num(v, path, "uniprobe row") for v in line[2:].split()]
            else:
                flush()
                name, rows = line, {}
    flush()
    return names, counts, descs


def _lm_name(m, k: int) -> str:
    """A lightmotif motif's name: NA, else ID, else AC, else motif<k+1>."""
    for attr in ("name", "id", "accession"):
        v = getattr(m, attr, None)
        if v:
            return str(v)
    return f"motif{k + 1}"


# ── scanning ───────────────────────────────────────────────────────────────

def _rc(mat):
    """Reverse complement of a (W x 4) A C G T matrix."""
    return mat[::-1, ::-1]


def _scan_floor(mat) -> float:
    """The lowest cutoff ``lightmotif.scan`` takes for ``mat``.

    Its u8 prefilter maps a cutoff ``c`` to ``floor((c - lo) / f)``, with ``lo``
    the sum of the row minima and ``f = (hi - lo) / 255``; at 0 every position,
    the padding of the striped text included, passes and lightmotif 0.10.0
    panics (index out of bounds). Two steps above ``lo`` keep clear of float32
    rounding; below, the scores are computed in full and thresholded."""
    lo, hi = mat.min(1).sum(), mat.max(1).sum()
    return float(lo + 2 * (hi - lo) / 255)


class Block:
    """Windows (strings) laid end to end once, scanned per motif by lightmotif."""

    def __init__(self, seqs: Sequence[str]):
        self.n = len(seqs)
        seqs = [s.upper() for s in seqs]
        keep = [i for i, s in enumerate(seqs) if s and not _BAD.search(s)]
        n_bad = sum(1 for s in seqs if s) - len(keep)
        if n_bad:
            warnings.warn(f"{n_bad} window(s) hold characters other than A C G T N; they count 0",
                          UserWarning, stacklevel=2)
        self.rows = freeze(keep, np.int64)                           # block window -> input row
        offsets = np.zeros(len(keep) + 1, np.int64)
        np.cumsum(np.fromiter((len(seqs[i]) for i in keep), np.int64, len(keep)), out=offsets[1:])
        offsets.flags.writeable = False
        self.offsets = offsets
        self.text = "".join(seqs[i] for i in keep)
        self._striped, self._pad = None, -1

    def _prepare(self, w: int):
        """The striped text followed by at least ``w - 1`` N. lightmotif 0.10.0
        reads past its buffer (index out of bounds panic) when a placement that
        runs off the end of a text filling its last stripe passes the u8
        prefilter (a near-match at the very end of a text whose length is a
        multiple of the stripe width); behind an N tail every such placement
        holds only N, which the prefilter scores at the floor."""
        if self._pad < w - 1:
            import lightmotif
            self._pad = max(w - 1, 63)
            self._striped = lightmotif.stripe(self.text + "N" * self._pad)
        return self._striped

    def _positions(self, mat, threshold, dense):
        """Start positions in the block of hits of one (W x 4) log-odds matrix;
        ``dense`` scores every position instead of ``lightmotif.scan``."""
        import lightmotif
        striped = self._prepare(len(mat))
        sm = lightmotif.ScoringMatrix({b: mat[:, k].tolist() for k, b in enumerate("ACGT")}
                                      | {"N": [float("-inf")] * len(mat)})
        if dense:
            return np.asarray(sm.calculate(striped).threshold(threshold), np.int64)
        return np.fromiter((h.position for h in lightmotif.scan(sm, striped, threshold=threshold)), np.int64)

    def hits(self, mat, threshold, both: bool = False):
        """(input row, position in the window, strand) of every hit; strand 0 '+', 1 '-'.

        A cutoff at or below the lowest score the motif can reach raises
        ``ValueError``; a text shorter than the motif or ``threshold = inf``
        gives no hit without calling lightmotif."""
        mat = np.asarray(mat, np.float64)
        w = len(mat)
        threshold = float(threshold)
        lowest = float(mat.min(1).sum())
        if not threshold > lowest:
            raise ValueError(f"threshold {threshold:g} is at or below {lowest:g}, the lowest score this motif "
                             f"can reach: every position would be a hit")
        out_r, out_p, out_s = [], [], []
        if threshold != np.inf and len(self.text) >= w:
            dense = not threshold >= _scan_floor(mat)
            for strand, m in ((0, mat), (1, _rc(mat))) if both else ((0, mat),):
                pos = self._positions(np.ascontiguousarray(m), threshold, dense)
                if not len(pos):
                    continue
                k = np.searchsorted(self.offsets, pos, side="right") - 1
                ok = (k < len(self.rows)) & (pos + w <= self.offsets[np.minimum(k + 1, len(self.rows))])
                out_r.append(self.rows[k[ok]])
                out_p.append(pos[ok] - self.offsets[k[ok]])
                out_s.append(np.full(int(ok.sum()), strand, np.int8))
        if not out_r:
            z = np.zeros(0, np.int64)
            return z, z.copy(), np.zeros(0, np.int8)
        return np.concatenate(out_r), np.concatenate(out_p), np.concatenate(out_s)

    def counts(self, mat, threshold, both: bool = False) -> np.ndarray:
        """Hits per input window (0 for dropped windows)."""
        r, _, _ = self.hits(mat, threshold, both)
        return np.bincount(r, minlength=self.n).astype(np.int64)

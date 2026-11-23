"""Motifs: scanning, contrasts and archetypes.

Scanning reads each window (centre ± ``r``) of a :class:`~genomeblocks.Loci`
from a FASTA (path, ``{chrom: str}`` dict or FASTA source) and scores a motif
library (JASPAR / TRANSFAC / uniprobe / MEME file, Biopython or lightmotif
motifs, or plain matrices — see :func:`~genomeblocks.load_motifs`) with
lightmotif, over one :class:`Block` of all windows.

Results line up with the loci: row ``i`` of a count matrix is row ``i`` of the
``Loci``. Windows that run off a chromosome end, sit on a chromosome missing
from the FASTA, or hold letters other than A C G T N count 0 and are reported
in one ``UserWarning``.
"""
from __future__ import annotations

import os
import warnings
from typing import TYPE_CHECKING

import numpy as np

if TYPE_CHECKING:
    import pandas as pd

from .backends.motifs import Block, Library, load_motifs, write_meme  # noqa: F401  (re-exported)

_ALTERNATIVES = ("two-sided", "greater", "less")


# ── shared helpers ─────────────────────────────────────────────────────────

class _progress:
    """Progress over ``total`` units: ``True`` shows a tqdm bar, a callable is
    called as ``progress(done, total)`` after each update, ``None`` / ``False``
    report nothing."""

    def __init__(self, progress, total: int):
        self.total, self.done = total, 0
        self._bar = self._fn = None
        if progress is True:
            from tqdm import tqdm
            self._bar = tqdm(total=total, dynamic_ncols=True)
        elif callable(progress):
            self._fn = progress
        elif progress not in (None, False):
            raise TypeError(f"progress must be None, True or a callable(done, total), "
                            f"not {type(progress).__name__}")

    def update(self, k: int = 1):
        self.done += k
        if self._bar is not None:
            self._bar.update(k)
        elif self._fn is not None:
            self._fn(self.done, self.total)

    def close(self):
        if self._bar is not None:
            self._bar.close()


def _check_alternative(alternative):
    if alternative not in _ALTERNATIVES:
        raise ValueError(f"alternative must be 'two-sided', 'greater' or 'less', got {alternative!r}")


def _check_rows(mat, name: str):
    if mat.shape[0] == 0:
        raise ValueError(f"{name} has no rows")


def _mwu(X, Y, alternative):
    """Mann-Whitney U of every column of X against Y; columns without a hit on
    either side get U = 0, p = 1 untested."""
    from scipy.stats import mannwhitneyu
    n = X.shape[1]
    U = np.zeros(n)
    p = np.ones(n)
    for j in np.flatnonzero((X.max(axis=0) != 0) | (Y.max(axis=0) != 0)):
        res = mannwhitneyu(X[:, j], Y[:, j], alternative=alternative)
        U[j], p[j] = res.statistic, res.pvalue
    return U, p


# ── scanning ───────────────────────────────────────────────────────────────

def _windows(L, fasta, r: int):
    """Upper-case window sequences ``[c - r, c + r)`` after the naming check
    against the FASTA; ``""`` (count 0) for a window that runs off its
    chromosome, sits on a chromosome the FASTA lacks or holds letters other than
    A C G T N, all reported in one ``UserWarning``."""
    from .backends.fasta import open_fasta
    from .backends.motifs import _BAD
    from .genome import _check_names
    n = len(L)
    names = L.genome.names
    codes = np.asarray(L.codes)
    centre = (np.asarray(L.starts, np.int64) + np.asarray(L.ends, np.int64)) // 2
    lo, hi = centre - r, centre + r
    src = open_fasta(fasta)
    try:
        sizes = src.sizes()
        _check_names([names[c] for c in np.unique(codes).tolist()], sizes)
        size = np.array([sizes.get(c, -1) for c in names], np.int64)[codes]   # -1: not in the FASTA
        rows = np.flatnonzero((lo >= 0) & (hi <= size))
        fetched = (src.fetch_many(np.asarray(names, dtype=object)[codes[rows]], lo[rows], hi[rows])
                   if len(rows) else [])
    finally:
        if src is not fasta:
            src.close()
    seqs = [""] * n
    n_bad = 0
    for i, q in zip(rows.tolist(), fetched):
        q = q.upper()
        if _BAD.search(q):
            n_bad += 1
        else:
            seqs[i] = q
    n_missing = int((size < 0).sum())
    n_off = n - len(rows) - n_missing
    if n_missing or n_off or n_bad:
        warnings.warn(f"{n_missing + n_off + n_bad} of {n} windows score 0: {n_missing} on chromosomes "
                      f"missing from the FASTA, {n_off} running off a chromosome end, {n_bad} holding "
                      f"letters other than A C G T N", UserWarning, stacklevel=3)
    return seqs


def _thresholds(lib: Library, threshold, pvalue):
    """Per-motif score cutoffs: ``threshold`` broadcast to one per motif or, with
    ``pvalue``, the library's cached cutoff of each motif at that p-value."""
    if pvalue is None:
        return np.broadcast_to(np.asarray(threshold, np.float64), (len(lib),)).copy()
    return np.array([lib._cutoff(i, pvalue) for i in range(len(lib))], np.float64)


def _workers(workers, n_motifs, n_seqs):
    if workers is None:
        workers = max(1, (os.cpu_count() or 2) // 2)
    if workers > 1 and (n_motifs < 16 or n_seqs < 200):     # process start-up would dominate
        workers = 1
    return workers


_STATE: dict = {}


def _init(seqs, mats, thr, both):
    _STATE.update(block=Block(seqs), mats=mats, thr=thr, both=both)


def _counts_task(idx):
    st = _STATE
    blk = st["block"]
    return idx, np.column_stack([blk.counts(st["mats"][i], st["thr"][i], st["both"]) for i in idx])


def _count_matrix(seqs, lib, thr, both, workers, progress):
    """(windows x motifs) hit counts, motif batches spread over a process pool."""
    mats = [lib.logodds(i) for i in range(len(lib))]
    n_m = len(mats)
    out = np.zeros((len(seqs), n_m), np.int64)
    workers = _workers(workers, n_m, len(seqs))
    chunk = max(1, n_m // (workers * 4)) if workers > 1 else max(1, min(64, n_m))
    batches = [np.arange(k, min(k + chunk, n_m)) for k in range(0, n_m, chunk)]
    bar = _progress(progress, len(batches))
    try:
        if workers == 1:
            _init(seqs, mats, thr, both)
            try:
                for idx, block in map(_counts_task, batches):
                    out[:, idx] = block
                    bar.update()
            finally:
                _STATE.clear()
            return out
        from concurrent.futures import ProcessPoolExecutor
        with ProcessPoolExecutor(max_workers=workers, initializer=_init,
                                 initargs=(seqs, mats, thr, both)) as ex:
            for idx, block in ex.map(_counts_task, batches):
                out[:, idx] = block
                bar.update()
        return out
    finally:
        bar.close()


def scan_motifs_matrix(loci, fasta, motifs, *, format: str = "jaspar", r: int = 250, threshold=13.0,
                       pvalue: float | None = None, norm: bool = True, both_strands: bool = False,
                       workers: int | None = None, progress=None) -> "pd.DataFrame":
    """Hits of every motif in every window ``[c - r, c + r)``: a DataFrame with one
    row per row of ``loci`` (index ``uid``) and one column per motif.

    Args:
        loci: a :class:`~genomeblocks.Loci`.
        fasta: FASTA path, ``{chrom: str}`` dict or FASTA source (a source opened
            here is closed; one passed in is left open).
        motifs: anything :func:`load_motifs` takes (a file is read with ``format``).
        threshold: log2-odds cutoff (scalar or one per motif); ``pvalue`` gives a
            per-motif cutoff from the library's cutoff cache instead.
        norm: divide counts by motif width.
        both_strands: also count reverse-strand matches.
        workers: processes over motifs (None = half the cores; small jobs stay serial).
        progress: None, True (a bar) or callable(done, total) over motif batches.
    """
    import pandas as pd
    from .loci import Loci
    if not isinstance(loci, Loci):
        raise TypeError(f"loci must be a Loci, not {type(loci).__name__}; build one with "
                        f"Loci.make(path) or Loci.from_frame(df)")
    lib = load_motifs(motifs, format=format)
    thr = _thresholds(lib, threshold, pvalue)
    seqs = _windows(loci, fasta, r)
    counts = _count_matrix(seqs, lib, thr, both_strands, workers, progress)
    vals = counts / lib.widths[None, :] if norm else counts
    return pd.DataFrame(vals, index=pd.Index(loci.uid, name="uid"), columns=lib.names)


# ── contrasts ──────────────────────────────────────────────────────────────

def bootstrap_enrichment(groups: dict, ref: "pd.DataFrame", *, boot: int = 100, sample: int = 500,
                         pseudo: float = 0.1, seed: int | None = 0, progress=None) -> "pd.DataFrame":
    """Bootstrap mean motif counts per group and against ``ref``, with log2 fold changes.

    Each mean is the mean over ``boot`` iterations of the column means of
    ``min(sample, rows)`` rows drawn without replacement, all draws from one
    ``default_rng(seed)`` in a fixed order (``ref``, then the groups), so a
    seed gives the same result as a seeded 2.0.1 run. Returns ``Factor``,
    ``mean_ref``, per group ``mean_<g>`` and ``LFC_<g>``, and ``LFC`` (first
    minus second) for exactly two groups; motifs sorted by name.
    """
    import pandas as pd
    if not groups:
        raise ValueError("groups is empty: give at least one {name: count matrix}")
    mats = {"ref": ref, **{f"group {k!r}": v for k, v in groups.items()}}
    for label, df in mats.items():
        _check_rows(df, label)
    for label, df in mats.items():
        if df.shape[0] < sample:
            warnings.warn(f"{label} has {df.shape[0]} rows, fewer than sample={sample}: every iteration "
                          f"takes all its rows", UserWarning, stacklevel=2)

    rng = np.random.default_rng(seed)
    all_motifs = set(ref.columns)
    for df in groups.values():
        all_motifs.update(df.columns)
    cols = sorted(all_motifs)
    bar = _progress(progress, (1 + len(groups)) * boot)

    def _boot_mean(mat):
        arr = mat.reindex(columns=cols, fill_value=0.0).to_numpy(copy=False, dtype=float)
        n_rows = arr.shape[0]
        k = min(sample, n_rows)
        iter_means = np.empty((boot, arr.shape[1]))
        for i in range(boot):
            idx = rng.choice(n_rows, size=k, replace=False)
            iter_means[i] = arr[idx].mean(axis=0)
            bar.update()
        return iter_means.mean(axis=0)

    try:
        mean_ref = _boot_mean(ref)
        out = {"Factor": cols, "mean_ref": mean_ref}
        lfc_by_group = {}
        for name, df in groups.items():
            m = _boot_mean(df)
            lfc = np.log2((pseudo + m) / (pseudo + mean_ref))
            out[f"mean_{name}"] = m
            out[f"LFC_{name}"] = lfc
            lfc_by_group[name] = lfc
    finally:
        bar.close()
    if len(lfc_by_group) == 2:
        a, b = list(lfc_by_group)
        out["LFC"] = lfc_by_group[a] - lfc_by_group[b]
    return pd.DataFrame(out)


def compare_motifs(mat_a, mat_b, *, weights_b=None, ci: float = 0.95, pseudo: float = 0.1,
                   alternative: str = "two-sided", verbose: bool = True) -> "pd.DataFrame":
    """Per-motif two-sample contrast of count matrices A and B.

    Mann-Whitney U on the per-window counts (``scipy.stats.mannwhitneyu``),
    Benjamini-Hochberg ``p_adj`` (``stats.bh``) and ``LFC = log2((pseudo +
    mean_A) / (pseudo + mean_B))``; columns aligned by motif name (union, a
    missing motif counts 0). With ``weights_b`` (one weight per row of B, e.g.
    from ``stats.matched_background``) also the weighted presence contrast of
    ``stats.rate_ratio(A > 0, B > 0, weights_b=..., ci=ci)``. Sorted by ``LFC``
    descending.
    """
    import pandas as pd
    from .stats import bh, rate_ratio
    _check_alternative(alternative)
    _check_rows(mat_a, "mat_a")
    _check_rows(mat_b, "mat_b")
    cols = sorted(set(mat_a.columns) | set(mat_b.columns))
    A = mat_a.reindex(columns=cols, fill_value=0.0).to_numpy(dtype=float)
    B = mat_b.reindex(columns=cols, fill_value=0.0).to_numpy(dtype=float)
    rr = None if weights_b is None else rate_ratio(A > 0, B > 0, weights_b=weights_b, ci=ci)
    mean_A = A.mean(axis=0)
    mean_B = B.mean(axis=0)
    lfc = np.log2((pseudo + mean_A) / (pseudo + mean_B))
    U, p = _mwu(A, B, alternative)
    out = pd.DataFrame({"Factor": cols, "mean_A": mean_A, "mean_B": mean_B,
                        "LFC": lfc, "U": U, "p": p, "p_adj": bh(p)})
    if rr is not None:
        for c in rr.columns:
            out[c] = rr[c].to_numpy()
    out = out.sort_values("LFC", ascending=False).reset_index(drop=True)
    if verbose:
        sig = int((out["p_adj"] < 0.01).sum())
        print(f"[compare_motifs] {len(cols)} motifs | sig (p_adj<0.01): {sig}")
    return out


def compare_motifs_to_ref(query, ref, *, pseudo: float = 0.1, alternative: str = "two-sided",
                          verbose: bool = True) -> "pd.DataFrame":
    """Per-motif comparison of one or more query matrices against a reference pool.

    ``query`` is one matrix (group ``"query"``) or ``{group: matrix}``. Per group
    ``g``: ``mean_<g>``, ``LFC_<g>`` against ``mean_ref``, Mann-Whitney ``U_<g>`` /
    ``p_<g>`` (query against ``ref``) and ``p_adj_<g>`` (``stats.bh`` within the
    group); ``LFC`` (first minus second) for exactly two groups. Sorted by
    ``LFC``, else by the first group's ``LFC_<g>``, descending.
    """
    import pandas as pd
    from .stats import bh
    groups = dict(query) if isinstance(query, dict) else {"query": query}
    if not groups:
        raise ValueError("query must contain at least one group")
    _check_alternative(alternative)
    _check_rows(ref, "ref")
    for name, df in groups.items():
        _check_rows(df, f"group {name!r}")

    all_cols = set(ref.columns)
    for df in groups.values():
        all_cols.update(df.columns)
    cols = sorted(all_cols)
    R = ref.reindex(columns=cols, fill_value=0.0).to_numpy(dtype=float)
    mean_ref = R.mean(axis=0)
    out = {"Factor": cols, "mean_ref": mean_ref}
    lfc_by_group, n_sig = {}, {}
    for name, df in groups.items():
        G = df.reindex(columns=cols, fill_value=0.0).to_numpy(dtype=float)
        mean_g = G.mean(axis=0)
        lfc = np.log2((pseudo + mean_g) / (pseudo + mean_ref))
        U, p = _mwu(G, R, alternative)
        p_adj = bh(p)
        out[f"mean_{name}"] = mean_g
        out[f"LFC_{name}"] = lfc
        out[f"U_{name}"] = U
        out[f"p_{name}"] = p
        out[f"p_adj_{name}"] = p_adj
        lfc_by_group[name] = lfc
        n_sig[name] = int((p_adj < 0.05).sum())
    if len(lfc_by_group) == 2:
        a, b = list(lfc_by_group)
        out["LFC"] = lfc_by_group[a] - lfc_by_group[b]

    df = pd.DataFrame(out)
    sort_col = "LFC" if "LFC" in df.columns else f"LFC_{next(iter(groups))}"
    df = df.sort_values(sort_col, ascending=False).reset_index(drop=True)
    if verbose:
        per = ", ".join(f"{k}: {v}" for k, v in n_sig.items())
        print(f"[compare_motifs_to_ref] {len(cols)} motifs | sig (p_adj<0.05): {per}")
    return df


# ── motif clustering and archetypes ────────────────────────────────────────
# Pairwise Sandelin-Wasserman PWM similarity → hierarchical clustering →
# consensus archetype PFM per cluster: the recipe of STAMP, RSAT
# matrix-clustering and Vierstra et al. 2020, in numpy / scipy.

def _pwm_rc(pfm):
    """Reverse-complement of a (4, W) PFM (rows ACGT). Reversing both axes
    swaps A↔T / C↔G and reads the sequence 3'→5'."""
    return pfm[::-1, ::-1]


def _pfm_information_content(p):
    """Per-column information content (bits) of a (4, W) PFM."""
    safe = np.where(p > 0, p, 1.0)
    return 2.0 + (p * np.log2(safe)).sum(axis=0)


def _pwm_align(p_anchor, p_other, *, min_overlap=5):
    """Best alignment of `p_other` against `p_anchor`.

    Returns (offset, is_rc, similarity), where `offset` is the position of
    p_other's first column in p_anchor's coordinate frame (may be negative)
    and similarity is the Sandelin-Wasserman score normalized to [0, 1]
    (-1 when no offset has ``min_overlap`` aligned columns).
    """
    W1, W2 = p_anchor.shape[1], p_other.shape[1]
    candidates = ((False, p_other), (True, _pwm_rc(p_other)))
    best = (0, False, -1.0)
    for is_rc, p2 in candidates:
        # Offset range: enough overlap on each side.
        for o in range(-(W2 - min_overlap), W1 - min_overlap + 1):
            a = max(0, o)
            b = min(W1, o + W2)
            n = b - a
            if n < min_overlap:
                continue
            c = a - o
            diff = p_anchor[:, a:b] - p2[:, c:c + n]
            sim = (2.0 - (diff * diff).sum(axis=0)).sum() / (2.0 * n)
            if sim > best[2]:
                best = (o, is_rc, sim)
    return best


def _pwm_similarity(p1, p2, *, min_overlap=5):
    """Just the best-of-all-offsets/strands SW similarity."""
    return _pwm_align(p1, p2, min_overlap=min_overlap)[2]


_PWM_STATE: dict = {}


def _pwm_worker_init(pwms, min_overlap):
    _PWM_STATE['pwms'] = pwms
    _PWM_STATE['min_overlap'] = min_overlap


def _pwm_pairs_chunk(pairs):
    pwms = _PWM_STATE['pwms']
    min_overlap = _PWM_STATE['min_overlap']
    out = []
    for i, j in pairs:
        sim = _pwm_similarity(pwms[i], pwms[j], min_overlap=min_overlap)
        out.append((i, j, 1.0 - sim))
    return out


def _pwm_distance_matrix(pwms, *, min_overlap=5, workers=None, progress=None):
    """(n × n) SW distance matrix of a list of PFMs; pairs over a process pool
    from 1,000 pairs on."""
    from concurrent.futures import ProcessPoolExecutor

    n = len(pwms)
    D = np.zeros((n, n), dtype=float)
    pairs = [(i, j) for i in range(n) for j in range(i + 1, n)]

    if workers is None:
        workers = max(1, (os.cpu_count() or 2) // 2)
    if workers > 1 and len(pairs) < 1000:
        workers = 1

    if workers == 1:
        bar = _progress(progress, len(pairs))
        try:
            for i, j in pairs:
                D[i, j] = D[j, i] = 1.0 - _pwm_similarity(pwms[i], pwms[j], min_overlap=min_overlap)
                bar.update()
        finally:
            bar.close()
        return D
    chunk = max(1, len(pairs) // (workers * 4))
    batches = [pairs[k:k + chunk] for k in range(0, len(pairs), chunk)]
    bar = _progress(progress, len(batches))
    try:
        with ProcessPoolExecutor(max_workers=workers, initializer=_pwm_worker_init,
                                 initargs=(pwms, min_overlap)) as ex:
            for batch_out in ex.map(_pwm_pairs_chunk, batches):
                for i, j, d in batch_out:
                    D[i, j] = D[j, i] = d
                bar.update()
    finally:
        bar.close()
    return D


def pwm_distance_matrix(motifs, *, format: str = "jaspar", pseudo: float = 0.01, min_overlap: int = 5,
                        workers: int | None = None, progress=None):
    """Pairwise PWM distances of a motif library (1 - Sandelin-Wasserman similarity).

    ``motifs`` is anything :func:`load_motifs` takes. Returns ``(D, names, pwms)``:
    the (n x n) distances, the motif names and the (4 x W) probability matrices
    in library order. Distances lie in [0, 1], except 2 for a pair holding a
    motif narrower than ``min_overlap`` (no allowed alignment), which warns."""
    lib = load_motifs(motifs, format=format)
    pwms = [lib.pfm(i, pseudo) for i in range(len(lib))]
    narrow = [lib.names[i] for i, p in enumerate(pwms) if p.shape[1] < min_overlap]
    if narrow:
        shown = ", ".join(narrow[:10]) + (", ..." if len(narrow) > 10 else "")
        warnings.warn(f"{len(narrow)} motif(s) narrower than min_overlap={min_overlap} have no allowed "
                      f"alignment (distance 2 to every other motif): {shown}", UserWarning, stacklevel=2)
    D = _pwm_distance_matrix(pwms, min_overlap=min_overlap, workers=workers, progress=progress)
    return D, list(lib.names), pwms


def cluster_motifs(D, *, cutoff: float = 0.3, linkage_method: str = "average"):
    """Hierarchical clustering on a PWM distance matrix.

    Returns ``(labels, Z)``: 1-based cluster ids (``fcluster`` at distance
    ``cutoff``) and the linkage matrix, the numeric twin of ``plot_dendrogram``.
    """
    from scipy.cluster.hierarchy import fcluster, linkage
    from scipy.spatial.distance import squareform
    condensed = squareform(D, checks=False)
    Z = linkage(condensed, method=linkage_method)
    labels = fcluster(Z, t=cutoff, criterion='distance')
    return labels, Z


def archetype(pwms, *, min_overlap: int = 5, weight_by_ic: bool = True):
    """Build a consensus PFM by aligning cluster members to a medoid.

    Steps:
        1. Pick the medoid (lowest summed SW distance to the rest; ties → first).
        2. Align each remaining member to the medoid (best offset + strand).
        3. Average the aligned PFMs column-wise in a frame anchored on the
           medoid, expanding to fit members that extend past either edge.
           Each motif's contribution is weighted by its mean per-column
           information content if `weight_by_ic`.

    Empty columns (no member overlaps) fall back to uniform (0.25 each).
    """
    n = len(pwms)
    if n == 1:
        return pwms[0].copy()

    D = np.zeros((n, n))
    for i in range(n):
        for j in range(i + 1, n):
            D[i, j] = D[j, i] = 1.0 - _pwm_similarity(pwms[i], pwms[j], min_overlap=min_overlap)
    medoid = int(D.sum(axis=1).argmin())

    p_med = pwms[medoid]
    aligned = [(0, p_med)]
    for k in range(n):
        if k == medoid:
            continue
        offset, is_rc, _ = _pwm_align(p_med, pwms[k], min_overlap=min_overlap)
        p = _pwm_rc(pwms[k]) if is_rc else pwms[k]
        aligned.append((offset, p))

    lo = min(o for o, _ in aligned)
    hi = max(o + p.shape[1] for o, p in aligned)
    Wf = hi - lo

    acc = np.zeros((4, Wf), dtype=float)
    wt = np.zeros(Wf, dtype=float)
    for o, p in aligned:
        w = float(_pfm_information_content(p).mean()) if weight_by_ic else 1.0
        a = o - lo
        acc[:, a:a + p.shape[1]] += w * p
        wt[a:a + p.shape[1]] += w

    out = np.full((4, Wf), 0.25)
    mask = wt > 0
    out[:, mask] = acc[:, mask] / wt[mask][None, :]
    out /= out.sum(axis=0, keepdims=True)
    return out


def archetype_from_names(motifs, names, *, format: str = "jaspar", match: str = "substring",
                         pseudo: float = 0.01, min_overlap: int = 5, weight_by_ic: bool = True,
                         verbose: bool = True) -> dict:
    """One consensus archetype from a named subset of motifs (e.g. the
    top-enriched factors of a differential analysis), without clustering the
    whole library.

    ``names`` are matched case-insensitively as substrings of the motif names
    and descriptions (``match='substring'``) or verbatim (``'exact'``).

    Returns:
        dict with ``archetype`` (4 x W consensus), ``members`` (matched motif
        names) and ``pwms`` (their probability matrices, for a QC plot).
    """
    lib = load_motifs(motifs, format=format)
    idx = lib.indices(names, match)
    if not idx:
        raise ValueError(f"No motifs matched {names!r} (match={match!r}). Check the names exist in the "
                         f"library; try match='substring' for symbol-level lookups.")
    members = [lib.names[i] for i in idx]
    pwms = [lib.pfm(i, pseudo) for i in idx]
    if verbose:
        print(f"[archetype_from_names] {len(members)} motifs → 1 archetype: {', '.join(members[:5])}"
              f"{f' (+{len(members) - 5} more)' if len(members) > 5 else ''}")
    return {"archetype": archetype(pwms, min_overlap=min_overlap, weight_by_ic=weight_by_ic),
            "members": members, "pwms": pwms}


def build_archetypes(motifs, *, format: str = "jaspar", cutoff: float = 0.3, min_overlap: int = 5,
                     linkage_method: str = "average", pseudo: float = 0.01, weight_by_ic: bool = True,
                     workers: int | None = None, name_prefix: str = "ARCH", progress=None,
                     verbose: bool = True) -> dict:
    """End-to-end: load → pairwise distance → cluster → archetype per cluster.

    ``cutoff`` is the ``fcluster`` distance criterion (merge motifs with SW
    similarity ≥ 1 − cutoff); 0.25–0.35 is a typical range, chosen with
    ``plot_dendrogram``. ``workers`` and ``progress`` go to
    :func:`pwm_distance_matrix`.

    Returns a dict with ``D``, ``names``, ``pwms``, ``labels``, ``Z``,
    ``archetypes`` (key → consensus PFM, cluster ids ascending) and ``members``
    (key → motif names), keys ``f"{name_prefix}_{cid:0{w}d}"``.
    """
    D, names, pwms = pwm_distance_matrix(motifs, format=format, pseudo=pseudo, min_overlap=min_overlap,
                                         workers=workers, progress=progress)
    labels, Z = cluster_motifs(D, cutoff=cutoff, linkage_method=linkage_method)

    n_clusters = int(labels.max())
    width = max(2, len(str(n_clusters)))
    archetypes, members = {}, {}
    for cid in range(1, n_clusters + 1):
        idx = np.where(labels == cid)[0]
        arch_pfm = archetype([pwms[i] for i in idx], min_overlap=min_overlap, weight_by_ic=weight_by_ic)
        key = f"{name_prefix}_{cid:0{width}d}"
        archetypes[key] = arch_pfm
        members[key] = [names[i] for i in idx]

    if verbose:
        sizes = sorted([len(v) for v in members.values()], reverse=True)
        print(f"[archetypes] {len(names)} motifs → {n_clusters} archetypes "
              f"(cutoff={cutoff}, linkage={linkage_method}). Top sizes: {sizes[:5]}")

    return {
        'D': D, 'Z': Z, 'labels': labels, 'names': names, 'pwms': pwms,
        'archetypes': archetypes, 'members': members,
    }


def logo_heights(pfm, *, alphabet: str = "ACGT") -> "pd.DataFrame":
    """(W, 4) letter heights in bits of a (4, W) probability matrix: each column
    divided by its sum, then ``p · IC`` with ``IC = 2 + Σ p log2 p`` — the table
    the logo plots draw (``logomaker.transform_matrix(..., to_type='information')``)."""
    import pandas as pd
    p = np.asarray(pfm, dtype=np.float64)
    if p.ndim != 2 or p.shape[0] != len(alphabet):
        raise ValueError(f"pfm must be 2-D with {len(alphabet)} rows (one per letter of {alphabet!r}), "
                         f"got shape {p.shape}")
    if not np.isfinite(p).all() or (p < 0).any():
        raise ValueError("pfm must hold finite, non-negative values")
    total = p.sum(axis=0)
    if (total == 0).any():
        raise ValueError(f"pfm columns {np.flatnonzero(total == 0).tolist()} sum to 0")
    p = p / total
    h = p * _pfm_information_content(p)
    return pd.DataFrame(np.ascontiguousarray(h.T), columns=list(alphabet))

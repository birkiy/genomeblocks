"""BAM pileups for the region browser and BAM → bigWig.

Kept matplotlib-free (drawing lives in ``browserview.py``) and ``pysam`` is
imported lazily so ``import genomeblocks`` stays cheap and pysam remains an
optional dependency — only code paths that actually touch a ``.bam`` pull it
in, mirroring how ``signal.py`` defers ``pybigtools``.

The one hot call is :func:`pileup_counts` → ``pysam``'s ``count_coverage``,
one C-level pass that returns per-base A/C/G/T depth over the window. Total
coverage is the column sum; the reference base (from :func:`reference_seq`)
tells the drawer which allele is the match (gray) and which are mismatches
(colored), exactly the IGV coverage-track look.

Chromosome names are looked up exactly: a name in another naming style than
the file's (``chr1`` / ``1``) raises ``ValueError`` naming both styles.
"""
from __future__ import annotations

import os

import numpy as np

from ._cores import half_cores

# A/C/G/T in the order ``pysam.count_coverage`` returns them.
BASES = ("A", "C", "G", "T")


# ── lazy handles ─────────────────────────────────────────────────────────────

def _pysam():
    try:
        import pysam
    except ImportError as e:  # pragma: no cover - trivial guard
        raise ImportError(
            "BAM support needs pysam — install it with "
            "`pip install genomeblocks[bam]` (or `conda install -c bioconda pysam`)."
        ) from e
    return pysam


def _is_path(x) -> bool:
    return isinstance(x, (str, os.PathLike))


def _contig(names, chrom: str, start: int, end: int, what: str) -> str:
    """``chrom`` when the file (``names``) holds it; ``ValueError`` otherwise, naming both naming
    styles and ``Loci.rename_chroms`` when ``chrom`` is spelled in another style than the file."""
    from .genome import _check_names
    if chrom in names:
        return chrom
    names = list(names)
    _check_names([chrom], names)
    raise ValueError(f"{chrom}:{start}-{end}: the {what} has no chromosome {chrom!r} (it has "
                     f"{', '.join(names[:3])}{', …' if len(names) > 3 else ''})")


# ── extraction ───────────────────────────────────────────────────────────────

def pileup_counts(bam, chrom: str, start: int, end: int, *, min_baseq: int = 15) -> np.ndarray:
    """Per-base A/C/G/T read depth over ``[start, end)``.

    Returns an ``int64`` array of shape ``(4, end - start)`` (rows = A, C, G, T).
    Bases with quality < ``min_baseq`` are skipped, and unmapped / secondary /
    QC-fail / duplicate reads are excluded (``count_coverage``'s ``'all'``
    read filter) — the same reads IGV drops from its coverage track. Parts of
    the window off the contig are 0.

    ``bam`` may be a path (opened and closed here) or an already-open
    ``pysam.AlignmentFile`` (left open).
    """
    opened = _is_path(bam)
    h = _pysam().AlignmentFile(str(bam), "rb") if opened else bam
    try:
        contig = _contig(h.references, chrom, start, end, "BAM")
        span = end - start
        clen = h.get_reference_length(contig)
        lo, hi = max(0, start), min(end, clen)
        if hi <= lo:
            return np.zeros((4, span), dtype=np.int64)
        cov = h.count_coverage(contig, lo, hi, quality_threshold=min_baseq,
                               read_callback="all")
        arr = np.vstack([np.asarray(c, dtype=np.int64) for c in cov])
    finally:
        if opened:
            h.close()
    # Pad back to the full requested window if we clamped to the contig edges.
    if lo != start or hi != end:
        out = np.zeros((4, span), dtype=np.int64)
        out[:, lo - start:hi - start] = arr
        return out
    return arr


def reference_seq(fasta, chrom: str, start: int, end: int) -> str:
    """Uppercased reference bases over ``[start, end)``, padded with ``N`` where the window leaves
    the contig; ``""`` when it lies wholly off it.

    ``fasta`` may be a path, a ``{chrom: str}`` dict or a FASTA source
    (``backends.fasta.open_fasta``); a source opened here is closed.
    """
    from .backends.fasta import open_fasta
    src = open_fasta(fasta)
    try:
        sizes = src.sizes()
        contig = _contig(sizes, chrom, start, end, "FASTA")
        clen = sizes[contig]
        lo, hi = max(0, start), min(end, clen)
        if hi <= lo:
            return ""
        pre = "N" * (lo - start)
        post = "N" * (end - hi)
        return pre + src.fetch(contig, lo, hi).upper() + post
    finally:
        if src is not fasta:
            src.close()


def coverage(bam, region, *, min_baseq: int = 15) -> np.ndarray:
    """Total per-base coverage over ``region`` (an ``int64`` array): the column sum of
    :func:`pileup_counts`. ``region`` is a region string (``'chr1:1,000-2,000'``, kb / Mb units)
    or a ``Locus`` (a row ``L[i]`` included)."""
    from .locus import Locus
    if not isinstance(region, (str, Locus)):
        raise TypeError(f"region is a region string ('chr1:1,000-2,000') or a Locus, not "
                        f"{type(region).__name__}; build Locus(chrom, start, end)")
    loc = Locus.parse(region)
    return pileup_counts(bam, loc.chrom, loc.start, loc.end, min_baseq=min_baseq).sum(axis=0)


# ── BAM -> bigWig ─────────────────────────────────────────────────────────────

EXCLUDE = 0x4 | 0x100 | 0x200 | 0x800       # unmapped, secondary, failed QC, supplementary
NORMALIZE = (None, "CPM", "RPKM", "BPM", "RPGC")


def _runs(s, e):
    """Depth over half-open intervals [s, e) on one axis: the runs with depth > 0 as (starts, ends, depth),
    touching runs of equal depth merged (``bedtools genomecov -bg`` on one chromosome). O(n log n) in the
    intervals, whatever the axis length."""
    if len(s) == 0:
        z = np.zeros(0, np.int64)
        return z, z, z
    s, e = np.sort(s), np.sort(e)
    b = np.unique(np.concatenate([s, e]))
    d = np.searchsorted(s, b, side="right") - np.searchsorted(e, b, side="right")
    a, z, d = b[:-1], b[1:], d[:-1]
    keep = d > 0
    a, z, d = a[keep], z[keep], d[keep]
    if len(d) == 0:
        return a, z, d
    brk = np.r_[True, (a[1:] != z[:-1]) | (d[1:] != d[:-1])]
    first = np.flatnonzero(brk)
    last = np.r_[first[1:], len(d)] - 1
    return a[first], z[last], d[first]


def _contig_coverage(bam, contig, length, bin_size, exclude, min_mapq, extend):
    """One contig's coverage: (contig, run starts, run ends, counts, reads counted, bases they cover, the sum
    of the counts over bases or bins). Reads are taken as their aligned blocks (split at deletions and
    introns), or extended to fragments (``extend``)."""
    import itertools
    pysam = _pysam()
    f = pysam.AlignmentFile(bam, "rb")
    try:
        it = f.fetch(contig)
        q = int(min_mapq)
        # the filters are written out in each comprehension: a filter function costs ~0.4 s per million reads
        if extend is None:
            blocks = ([r.get_blocks() for r in it if not (r.flag & exclude) and r.mapping_quality >= q] if q > 0
                      else [r.get_blocks() for r in it if not (r.flag & exclude)])
            n = len(blocks)
            lens = np.fromiter(map(len, blocks), np.int64, n)
            se = np.fromiter(itertools.chain.from_iterable(itertools.chain.from_iterable(blocks)), np.int64,
                             2 * int(lens.sum())).reshape(-1, 2)
            s, e = se[:, 0], se[:, 1]
            rid = np.repeat(np.arange(n), lens)
        elif extend == "pairs":
            rec = np.array([(r.flag, r.reference_start, r.reference_end, r.next_reference_start, r.template_length)
                            for r in it if not (r.flag & exclude) and r.mapping_quality >= q], np.int64).reshape(-1, 5)
            fl, s, e, ms, tl = rec.T
            proper = (fl & 0x1 > 0) & (fl & 0x2 > 0) & (tl != 0)
            first = proper & (fl & 0x40 > 0)
            take = first | ~proper                                  # one interval per fragment, mates of proper pairs once
            left = np.minimum(s, ms)
            s, e = np.where(first, left, s)[take], np.where(first, left + np.abs(tl), e)[take]
            n = len(s)
            rid = np.arange(n)
        else:
            L = int(extend)
            rec = np.array([(r.reference_start, r.reference_end, r.is_reverse) for r in it
                            if not (r.flag & exclude) and r.mapping_quality >= q], np.int64).reshape(-1, 3)
            s, e, rev = rec[:, 0], rec[:, 1], rec[:, 2].astype(bool)
            s, e = np.where(rev, np.minimum(s, e - L), s), np.where(rev, e, np.maximum(e, s + L))
            n = len(s)
            rid = np.arange(n)
    finally:
        f.close()
    s, e = np.clip(s, 0, length), np.clip(e, 0, length)
    good = e > s
    s, e, rid = s[good], e[good], rid[good]
    nbases = int((e - s).sum())
    if bin_size == 1:
        a, z, d = _runs(s, e)
        total = int((d * (z - a)).sum())
    else:
        b0, b1 = s // bin_size, (e - 1) // bin_size + 1                    # bins [b0, b1) each interval touches
        if extend is None and len(rid) > 1:                                 # a read counts once per bin: merge its blocks
            new = np.r_[True, (rid[1:] != rid[:-1]) | (b0[1:] >= b1[:-1])]
            first = np.flatnonzero(new)
            last = np.r_[first[1:], len(new)] - 1
            b0, b1 = b0[first], b1[last]
        a, z, d = _runs(b0, b1)
        total = int((d * (z - a)).sum())
        a, z = a * bin_size, np.minimum(z * bin_size, length)
    return contig, a, z, d, n, nbases, total


def bam_to_bigwig(bam: str, path: str, *, bin_size: int = 1, normalize: str | None = None, extend=None,
                  effective_genome_size: int | None = None, min_mapq: int = 0, ignore_duplicates: bool = False,
                  exclude: int = EXCLUDE, chroms=None, workers: int | None = 1, progress=None) -> str:
    """A coverage bigWig from a BAM, ``deepTools bamCoverage``'s job.

    Args:
        bam: an indexed BAM (``samtools index``).
        path: the bigWig to write.
        bin_size: 1 (default) writes the depth of every base (``bedtools genomecov -bg``, megadepth);
            ``b`` > 1 writes, per bin of ``b`` bases from each chromosome's start, the number of reads that
            overlap it (deepTools' value; a read counts once per bin).
        normalize: None (raw counts), "CPM" (per million reads counted), "RPKM" (per million reads and
            kilobase of bin), "BPM" (per million of the summed bin values) or "RPGC" (1x average coverage:
            ``effective_genome_size / (reads counted x fragment length)``) — deepTools' formulas.
        extend: None counts each read over its aligned blocks (split at deletions and introns, as deepTools
            does); an int extends every read to that many bases in its direction (reads already longer are
            kept); "pairs" counts properly paired reads once, over the fragment between the mates, and other
            reads over their aligned span.
        effective_genome_size: for "RPGC" (e.g. 2,913,022,398 for GRCh38 reads of 50 bp).
        min_mapq: reads below this mapping quality are left out.
        ignore_duplicates: leave out reads flagged as duplicates (0x400).
        exclude: SAM flags of the reads to leave out; default unmapped, secondary, failed QC and
            supplementary.
        chroms: the chromosomes to write (default every chromosome of the BAM header).
        workers: processes, one chromosome at a time each; ``None`` = half the cores. The output does
            not depend on it.
        progress: None (silent), True (a tqdm bar) or ``callable(done, total)`` over the chromosomes.

    The reads counted are those that pass the filters on the chromosomes written; bases with no read hold
    no data. Returns ``path``.
    """
    import operator
    from .genome import _check_names
    from .signal import _progress, _write_bigwig
    if normalize is not None and normalize not in NORMALIZE:
        raise ValueError(f"normalize must be one of {', '.join(map(str, NORMALIZE))}")
    if normalize == "RPGC" and not effective_genome_size:
        raise ValueError('normalize="RPGC" needs effective_genome_size')
    if extend is not None and extend != "pairs":
        try:
            ok = not isinstance(extend, bool) and operator.index(extend) > 0
        except TypeError:
            ok = False
        if not ok:
            raise ValueError(f'extend must be None, a positive fragment length or "pairs", not {extend!r}')
    bin_size = int(bin_size)
    if bin_size < 1:
        raise ValueError("bin_size must be >= 1")
    pysam = _pysam()
    with pysam.AlignmentFile(str(bam), "rb") as f:
        if not f.has_index():
            raise ValueError(f"{bam}: no index; run `samtools index {bam}` first")
        sizes = dict(zip(f.references, map(int, f.lengths)))
        mapped = {s.contig: s.mapped for s in f.get_index_statistics()}
    if chroms is not None:
        want = [chroms] if isinstance(chroms, str) else list(chroms)
        missing = _check_names(want, sizes)
        if missing:
            raise ValueError(f"not in the BAM: {', '.join(missing[:5])}")
    else:
        want = list(sizes)
    todo = sorted((c for c in want if mapped.get(c, 1) > 0), key=lambda c: -sizes[c])    # longest first
    flags = int(exclude) | (0x400 if ignore_duplicates else 0)
    args = [(str(bam), c, sizes[c], bin_size, flags, int(min_mapq), extend) for c in todo]
    if workers is None:
        workers = half_cores()
    workers = max(1, min(int(workers), len(args) or 1))
    bar = _progress(progress, len(want))
    if len(want) > len(todo):                            # chromosomes without a mapped read: nothing to count
        bar.update(len(want) - len(todo))
    try:
        if workers == 1:
            res = []
            for a in args:
                res.append(_contig_coverage(*a))
                bar.update(1)
        else:
            from concurrent.futures import ProcessPoolExecutor, as_completed
            res = [None] * len(args)
            with ProcessPoolExecutor(max_workers=workers) as ex:
                jobs = {ex.submit(_contig_coverage, *a): k for k, a in enumerate(args)}
                for job in as_completed(jobs):
                    res[jobs[job]] = job.result()
                    bar.update(1)
    finally:
        bar.close()
    n = sum(r[4] for r in res)
    scale = 1.0
    if normalize in ("CPM", "RPKM", "RPGC") and n == 0:
        raise ValueError(f"no reads counted in {bam}: nothing to normalise by")
    if normalize == "CPM":
        scale = 1e6 / n
    elif normalize == "RPKM":
        scale = 1e9 / (n * bin_size)
    elif normalize == "BPM":
        tot = sum(r[6] for r in res)
        scale = 1e6 / tot if tot else 1.0
    elif normalize == "RPGC":
        frag = int(extend) if extend is not None and extend != "pairs" else sum(r[5] for r in res) / n
        scale = float(effective_genome_size) / (n * frag)
    chunks = [(c, a, z, d * scale) for c, a, z, d, *_ in res]
    return _write_bigwig(path, {c: sizes[c] for c in want}, chunks)

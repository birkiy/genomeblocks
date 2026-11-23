"""HiChIP short-range tracks: the ChIP-like signal hidden in HiChIP pairs.

Ligation pairs closer than ~1 kb are mostly undigested ChIP fragments, so
their 5' read ends behave like ChIP-seq reads. This module does, in one
process, what the usual shell recipe does with awk, sort, bedtools and a
bedGraph converter:

    allValidPairs ─▶ cis pairs ≤ max_dist ─▶ both 5' ends (stranded, distinct, n_reads)
                 ─▶ BED6 for MACS3, each end n_reads times  (write_bed / macs3)
                 ─▶ ends extended to 147 bp fragments ─▶ coverage weighted by n_reads ─▶ bigWig

Distinct ends are held once with their read count, so the MACS3 input and the
coverage equal those of one row per read. Peak calling stays with MACS3
(``macs3()`` is a thin wrapper around the CLI).
"""
from __future__ import annotations

import shutil
import subprocess
import warnings
from pathlib import Path
from typing import Iterator

import numpy as np

from .genome import Genome, _check_names, read_sizes
from .loci import Loci

_BUILD = "build one with Loci.make, Loci.from_frame or Loci.from_records"

# HiC-Pro allValidPairs: readID chr1 pos1 strand1 chr2 pos2 strand2 size [frag1 frag2 mapq1 mapq2 ...]
_AVP = {"chr1": 1, "pos1": 2, "strand1": 3, "chr2": 4, "pos2": 5, "strand2": 6}


def _need_loci(x, what: str) -> Loci:
    if not isinstance(x, Loci):
        raise TypeError(f"{what} must be a Loci, not {type(x).__name__}: {_BUILD}")
    return x


def _weights(L: Loci, count) -> np.ndarray | None:
    """The weight of each row: column ``count`` (int64, none negative), or None for 1 per row."""
    if count is None:
        return None
    if count not in L.cols:
        raise KeyError(f"no column {count!r} to weight the rows by (have {', '.join(L.cols) or 'none'}); "
                       f"pass count=None to count each row once")
    w = np.asarray(L.cols[count])
    if w.dtype.kind not in "iub":
        if w.dtype.kind != "f" or not np.array_equal(w, np.floor(w)):
            raise ValueError(f"column {count!r} must hold whole counts")
    w = w.astype(np.int64, copy=False)
    if len(w) and int(w.min()) < 0:
        raise ValueError(f"column {count!r} holds {int((w < 0).sum())} negative count(s)")
    return w


def shortrange_ends(pairs: str, max_dist: int = 1000, *, columns: dict[str, int] | None = None,
                    genome: Genome | None = None) -> Loci:
    """5' read ends of every cis pair with |pos2 - pos1| <= ``max_dist``, each distinct end once.

    A stranded, 1-bp ``Loci`` in genome order (BED start = pos - 1, strands other than ``-`` read
    as ``+``) with ``n_reads``, the number of read ends at that base and strand; both ends of every
    kept pair count. ``columns`` maps chr1/pos1/strand1/chr2/pos2/strand2 to 0-based column numbers
    (defaults: HiC-Pro allValidPairs; 4DN .pairs is {chr1: 1, pos1: 2, chr2: 3, pos2: 4, strand1: 5,
    strand2: 6}). The file is scanned lazily by polars, so only the short-range rows are held.
    """
    import polars as pl
    c = dict(_AVP, **(columns or {}))
    g = genome if genome is not None else Genome()
    src = str(pairs)
    try:
        lf = pl.scan_csv(src, separator="\t", has_header=False, comment_prefix="#", quote_char=None,
                         infer_schema_length=0)
        names = lf.collect_schema().names()              # polars' default names differ by version
    except pl.exceptions.NoDataError:
        return Loci(genome=g, is_sorted=True, cols={"n_reads": np.zeros(0, np.int64)})
    if max(c.values()) >= len(names):
        raise ValueError(f"{src}: rows have {len(names)} columns; the layout reads column {max(c.values())} "
                         f"(0-based)")
    col = lambda k: pl.col(names[c[k]])
    sel = lf.select(col("chr1").alias("c1"), col("pos1").cast(pl.Int64).alias("p1"), col("strand1").alias("s1"),
                    col("chr2").alias("c2"), col("pos2").cast(pl.Int64).alias("p2"), col("strand2").alias("s2"))
    short = (pl.col("c1") == pl.col("c2")) & ((pl.col("p2") - pl.col("p1")).abs() <= max_dist)
    try:
        df = sel.filter(pl.any_horizontal(pl.all().is_null()) | short).collect(engine="streaming")
    except pl.exceptions.PolarsError as e:
        raise ValueError(f"{src}: a malformed row or a non-integer position ({e})") from None
    bad = df.select(pl.any_horizontal(pl.all().is_null()).sum()).item()
    if bad:
        raise ValueError(f"{src}: {bad} malformed row{'s' if bad != 1 else ''} (fewer fields than the "
                         f"columns read)")
    if not df.height:
        return Loci(genome=g, is_sorted=True, cols={"n_reads": np.zeros(0, np.int64)})
    uniq = df["c1"].unique(maintain_order=True).to_list()          # cis pairs: c2 == c1
    k = pl.col("c1").replace_strict(uniq, list(range(len(uniq))), return_dtype=pl.Int32)
    ends = (pl.concat([df.select(k=k, p=pl.col("p1"), m=pl.col("s1") == "-"),
                       df.select(k=k, p=pl.col("p2"), m=pl.col("s2") == "-")])
            .group_by("k", "p", "m").agg(n=pl.len()))
    local = ends["k"].to_numpy()
    if g.names:                                          # the naming check of the Loci builders
        _check_names(uniq, g)
        lacking = [i for i, u in enumerate(uniq) if u not in g._sizes] if g._sizes else []
        if lacking:
            rows = int(np.isin(local, lacking).sum())
            warnings.warn(f"{rows} end{'s' if rows != 1 else ''} on chromosomes without a size in the Genome "
                          f"({', '.join(uniq[i] for i in lacking[:3])}{', …' if len(lacking) > 3 else ''})",
                          UserWarning, stacklevel=2)
    lut = np.fromiter((g._add(u) for u in uniq), np.int32, len(uniq))
    ends = ends.with_columns(r=pl.col("k").replace_strict(list(range(len(uniq))), g.rank[lut].tolist(),
                                                          return_dtype=pl.Int64)).sort("r", "p", "m")
    codes = lut[ends["k"].to_numpy()]
    pos = ends["p"].to_numpy()
    strand = np.where(ends["m"].to_numpy(), 2, 1).astype(np.int8)
    return Loci(codes, pos - 1, pos, strand, genome=g, is_sorted=True,
                cols={"n_reads": ends["n"].to_numpy().astype(np.int64)})


def write_bed(ends, path: str, *, count: str | None = "n_reads") -> str:
    """BED6 of the ends (the MACS3 input), each row written ``ends[count]`` times (once with
    ``count=None``): ``chrom start end . 0 strand``."""
    import polars as pl
    ends = _need_loci(ends, "ends")
    w = _weights(ends, count)
    rows = np.arange(len(ends)) if w is None else np.repeat(np.arange(len(ends)), w)
    names = pl.Series(ends.genome.names, dtype=pl.String)
    pl.DataFrame({"c": names.gather(ends.codes[rows]), "s": ends.starts[rows], "e": ends.ends[rows], "n": ".",
                  "v": 0, "d": pl.Series([".", "+", "-"]).gather(ends.strands[rows].astype(np.int64))}).write_csv(
        str(path), separator="\t", include_header=False)
    return path


def fragments(ends, extsize: int = 147, chrom_sizes=None) -> Loci:
    """Each 5' end extended ``extsize`` bp in its read direction: ``+`` and unstranded ends
    ``[start, start + extsize)``, ``-`` ends ``[end - extsize, end)``, clipped at 0 and, with
    ``chrom_sizes`` (a dict, a .chrom.sizes path or a Genome), at the chromosome end. One row per
    row of ``ends``, in its order, columns carried."""
    ends = _need_loci(ends, "ends")
    extsize = int(extsize)
    if extsize < 1:
        raise ValueError(f"extsize must be >= 1, not {extsize}")
    minus = ends.strands == 2
    s = np.where(minus, ends.ends - extsize, ends.starts)
    e = np.where(minus, ends.ends, ends.starts + extsize)
    np.maximum(s, 0, out=s)
    if chrom_sizes is not None and len(ends):
        sizes = read_sizes(chrom_sizes)
        names = ends.genome.names
        used = np.flatnonzero(np.bincount(ends.codes, minlength=len(names)))
        lacking = _check_names([names[k] for k in used.tolist()], sizes)
        lim = np.full(len(names), np.iinfo(np.int64).max, np.int64)
        for k in used.tolist():
            if names[k] in sizes:
                lim[k] = sizes[names[k]]
        np.minimum(e, lim[ends.codes], out=e)
        if lacking:
            rows = int(np.isin(ends.codes, [ends.genome.code[n] for n in lacking]).sum())
            warnings.warn(f"{rows} row{'s' if rows != 1 else ''} on chromosomes without a size in chrom_sizes "
                          f"({', '.join(lacking[:3])}{', …' if len(lacking) > 3 else ''}): left unclipped",
                          UserWarning, stacklevel=2)
        past = e < s
        if past.any():
            i = int(np.flatnonzero(past)[0])
            raise ValueError(f"{int(past.sum())} end(s) lie past their chromosome's end in chrom_sizes; the "
                             f"first is row {i}: {ends[i].uid}")
    return Loci(ends.codes, s, e, ends.strands, genome=ends.genome, cols=ends.cols)


def coverage(L, *, count: str | None = "n_reads") -> Iterator[tuple[str, np.ndarray, np.ndarray, np.ndarray]]:
    """Per-base depth as runs: yields ``(chrom, starts, ends, depth)`` per chromosome in name order,
    the runs with depth > 0, touching runs of equal depth merged (the records of ``bedtools genomecov
    -bg``). Each row adds ``L[count]`` (1 with ``count=None``) over its bases.

    One pass over the whole genome axis: the starts and the ends are each sorted with their weights,
    and the depth at every breakpoint is the weight of the starts at or before it minus that of the
    ends at or before it."""
    from . import _intervals as K
    L = _need_loci(L, "L")
    w = _weights(L, count)
    return _coverage(L, w, K)


def _coverage(L: Loci, w, K):
    names = L.genome.names
    if len(L) == 0:
        return
    gs, ge = K.gpos(L.codes, L.starts), K.gpos(L.codes, L.ends)
    if w is None:
        gs.sort()
        ge.sort()
        b = np.unique(np.concatenate([gs, ge]))
        depth = np.searchsorted(gs, b, side="right") - np.searchsorted(ge, b, side="right")
    else:
        os_, oe = np.argsort(gs, kind="stable"), np.argsort(ge, kind="stable")
        gs, ge = gs[os_], ge[oe]
        cs, ce = np.r_[0, np.cumsum(w[os_])], np.r_[0, np.cumsum(w[oe])]
        b = np.unique(np.concatenate([gs, ge]))
        depth = cs[np.searchsorted(gs, b, side="right")] - ce[np.searchsorted(ge, b, side="right")]
    a, z, d = b[:-1], b[1:], depth[:-1]
    keep = d > 0                                         # depth 0 separates the chromosomes
    a, z, d = a[keep], z[keep], d[keep]
    if len(d) == 0:
        return
    brk = np.r_[True, (a[1:] != z[:-1]) | (d[1:] != d[:-1])]           # merge touching equal runs
    first = np.flatnonzero(brk)
    last = np.r_[first[1:], len(d)] - 1
    a, z, d = a[first], z[last], d[first]
    code = a // K.STRIDE
    cut = np.r_[0, np.flatnonzero(np.diff(code)) + 1, len(code)]
    seg = {int(code[i]): (i, j) for i, j in zip(cut[:-1], cut[1:])}
    for c in sorted(seg, key=lambda x: names[x]):
        i, j = seg[c]
        off = np.int64(c) * K.STRIDE
        yield names[c], a[i:j] - off, z[i:j] - off, d[i:j]


def to_bigwig(L, path: str, chrom_sizes, *, count: str | None = "n_reads") -> str:
    """Write the depth of ``coverage(L, count=count)`` (``L`` e.g. ``fragments(ends)``) as a bigWig;
    ``chrom_sizes`` is a dict, a .chrom.sizes path or a Genome with sizes."""
    from .signal import _write_bigwig
    L = _need_loci(L, "L")
    w = _weights(L, count)
    sizes = read_sizes(chrom_sizes)
    if not sizes:
        raise ValueError("to_bigwig needs chromosome sizes (a dict, a .chrom.sizes path or a Genome with sizes)")
    if len(L):
        names = L.genome.names
        used = np.flatnonzero(np.bincount(L.codes, minlength=len(names)))
        lacking = _check_names([names[k] for k in used.tolist()], sizes)
        if lacking:
            raise ValueError(f"no size in chrom_sizes for chromosome(s) {', '.join(lacking[:5])}")
    from . import _intervals as K
    return _write_bigwig(path, sizes, _coverage(L, w, K))


def to_bedgraph(L, path: str, *, count: str | None = "n_reads") -> str:
    """Write the records of ``coverage(L, count=count)`` as a bedGraph (tab-separated, no header)."""
    import polars as pl
    runs = coverage(L, count=count)                     # checks L and count before the file is opened
    with open(path, "wb") as f:
        for chrom, a, z, d in runs:
            pl.DataFrame({"c": pl.repeat(chrom, len(a), dtype=pl.String, eager=True), "a": a, "z": z,
                          "d": d}).write_csv(f, separator="\t", include_header=False)
    return path


def macs3(bed: str, name: str, outdir: str, *, gsize: str = "hs", extsize: int = 147, q: float = 0.01,
          exe: str = "macs3") -> str:
    """``macs3 callpeak`` with the HiChIP short-range settings; returns the narrowPeak path."""
    Path(outdir).mkdir(parents=True, exist_ok=True)
    if shutil.which(exe) is None:
        raise RuntimeError(f"{exe!r} not found on PATH: pip install macs3 (or conda install -c bioconda macs3), "
                           f"or pass exe=/path/to/macs3")
    cmd = [exe, "callpeak", "-t", bed, "-f", "BED", "-g", gsize, "-n", name, "--outdir", outdir,
           "--nomodel", "--extsize", str(extsize), "-q", str(q), "--keep-dup", "all"]
    res = subprocess.run(cmd, capture_output=True, text=True)
    if res.returncode != 0:
        raise RuntimeError(f"macs3 callpeak failed (exit {res.returncode}):\n{res.stderr[-2000:]}")
    return str(Path(outdir) / f"{name}_peaks.narrowPeak")


def shortrange_track(pairs: str, out_prefix: str, chrom_sizes, *, max_dist: int = 1000,
                     extsize: int = 147, genome: Genome | None = None) -> dict:
    """The whole recipe minus peak calling: ends BED (for MACS3) + coverage bigWig.
    ``chrom_sizes``: a dict, a .chrom.sizes path or a Genome with sizes."""
    sizes = read_sizes(chrom_sizes)
    ends = shortrange_ends(pairs, max_dist, genome=genome)
    bed = write_bed(ends, f"{out_prefix}_shortrange_ends.bed")
    bw = to_bigwig(fragments(ends, extsize, sizes), f"{out_prefix}_shortrange.bw", sizes)
    return {"ends": ends, "bed": bed, "bigwig": bw}

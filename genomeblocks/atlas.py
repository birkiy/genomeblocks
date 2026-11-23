"""Exact GIGGLE enrichment over many BED files: one interval index kept as layers.

``Atlas`` holds every interval of every track in one index: per chromosome ``int32``
starts / ends and ``uint32`` track ids, sorted by ``(start, end, track id)`` and stored
layer by layer with the rule of :class:`genomeblocks._intervals.Layers` (4 layers with
no nesting, then a remainder). A query interval ``[s, e)`` reads one run per layer,
``[#(ends <= s), #(starts < e))`` (two bisects), and stops at the first layer with no
hit, since every interval of layer k + 1 lies inside one of layer k; the remainder is
scanned from the first interval whose running maximum of ends passes ``s``, with a
filter. Overlap is the half-open rule of ``Loci.overlap_pairs``.

    Atlas.giggle(query)        GIGGLE ``search -s``: pair counts, Fisher p, odds ratio, score
    Atlas.enrich(query, n=10)  Monte-Carlo region counts against a genome-shuffle or pool null
    Atlas.summarise(res, by)   hypergeometric test of metadata groups among the top tracks

References:
  Layer et al. *Nat. Methods* 15, 123-126 (2018).
"""
from __future__ import annotations

import glob
import hashlib
import os
import warnings
from statistics import NormalDist
from typing import TYPE_CHECKING, Iterable, List, Optional, Sequence, Union

import numpy as np

from ._cores import half_cores
from ._intervals import Layers, _rank, _runs_of
from ._props import freeze
from ._table import TableMixin
from .genome import _check_names, read_sizes

if TYPE_CHECKING:                                   # names used in annotations only
    import pandas as pd


_BED_EXT = (".bed", ".bed.gz", ".narrowPeak", ".narrowPeak.gz",
            ".broadPeak", ".broadPeak.gz")
_N_BLOCKS = Layers.N_LAYERS + 1                     # 4 layers, then the remainder
_I32 = np.iinfo(np.int32)
_ALTERNATIVES = ("two-sided", "greater", "less")
_Z95 = NormalDist().inv_cdf(0.975)                  # GIGGLE odds-ratio interval at ci = 0.95


def _not_loci(what: str) -> TypeError:
    return TypeError(f"{what} must be a Loci; build one with Loci.make(path) or Loci.from_frame(df)")


class Atlas(TableMixin):
    """Interval index over many BED files for exact GIGGLE and Monte-Carlo enrichment.

    As a table it is its track table (``name``, ``n_intervals``, ``mean_len`` + metadata):
    ``len``, ``shape``, ``columns``, ``head()``, ``describe()``, ``to_pandas()`` and the
    Arrow / dataframe protocols. Every array it holds is read-only."""

    def __init__(self, *, chrom_names, chrom_sizes, starts, ends, track_ids, layer_offsets,
                 track_names, track_n_intervals, track_mean_len):
        self.chrom_names = list(chrom_names)
        self.chrom_sizes = dict(chrom_sizes)
        self.genome_size = int(sum(self.chrom_sizes.values()))
        self.track_names = list(track_names)
        dup = _first_duplicate(self.track_names)
        if dup is not None:
            raise ValueError(f"track name {dup!r} appears more than once; track names must be unique")
        self.starts = {c: freeze(a) for c, a in starts.items()}
        self.ends = {c: freeze(a) for c, a in ends.items()}
        self.track_ids = {c: freeze(a) for c, a in track_ids.items()}
        self.layer_offsets = {c: freeze(a) for c, a in layer_offsets.items()}
        for c in {*self.starts, *self.ends, *self.track_ids}:
            n = {len(d[c]) if c in d else -1 for d in (self.starts, self.ends, self.track_ids)}
            if len(n) != 1:
                raise ValueError(f"chromosome {c!r}: starts, ends and track_ids differ in length")
        self.track_n_intervals = freeze(track_n_intervals, np.int64)
        self.track_mean_len = freeze(track_mean_len, np.float64)
        self.meta = None  # Optional[pandas.DataFrame] aligned to track_names

    # ---- construction --------------------------------------------------

    @classmethod
    def make(
        cls,
        paths: Union[str, Iterable[str]],
        *,
        chrom_sizes,
        names: Optional[Sequence[str]] = None,
        workers: Optional[int] = None,
        progress=None,
        dedup: bool = False,
        meta: Union[str, os.PathLike, "pd.DataFrame", None] = None,
        meta_columns: Optional[Sequence[str]] = None,
        meta_id_col: Optional[str] = None,
        meta_sep: str = "\t",
        name_pattern: Optional[str] = None,
    ) -> "Atlas":
        """Index BED files (one track per file, in file order) against ``chrom_sizes``.

        Files are read with polars (columns 0-2; leading ``#`` / ``track`` / ``browser`` /
        blank lines skipped). Rows on chromosomes ``chrom_sizes`` lacks are dropped with
        one warning; a naming-style mismatch raises. ``dedup=True`` keeps tracks with
        identical intervals once and lists the dropped ones in ``meta["duplicate_of"]``."""
        files = _resolve_paths(paths)
        if not files:
            raise ValueError(f"No BED files matched: {paths!r}")
        missing = [p for p in files if not os.path.isfile(p)]
        if missing:
            hint = (" Did you pass `os.listdir(dir)`? That returns bare "
                    "filenames -- pass the directory string directly, or "
                    "join it to each name.") if not os.path.isabs(missing[0]) else ""
            raise FileNotFoundError(
                f"{len(missing)}/{len(files)} input files not found. "
                f"First missing: {missing[0]!r}.{hint}"
            )
        if names is None:
            names = [_basename(p, pattern=name_pattern) for p in files]
        elif len(names) != len(files):
            raise ValueError("names length must match number of input files")
        names = [str(n) for n in names]
        dup = _first_duplicate(names)
        if dup is not None:
            where = [f for f, n in zip(files, names) if n == dup]
            raise ValueError(f"track name {dup!r} is given to {len(where)} files ({', '.join(where)}); "
                             "pass names= or name_pattern= so that every track gets its own name")

        sizes = {str(k): int(v) for k, v in read_sizes(chrom_sizes).items()}
        if not sizes:
            raise ValueError("chrom_sizes is empty: pass a {chrom: length} dict, a .chrom.sizes path, "
                             "a Genome with sizes or a cooler")
        big = [c for c, s in sizes.items() if s > _I32.max]
        if big:
            raise ValueError(f"chromosome {big[0]!r} is {sizes[big[0]]:,} bp: sizes above 2**31 - 1 "
                             "cannot be indexed")
        chrom_names = list(sizes)

        if workers is None:
            workers = half_cores()
        index = {c: i for i, c in enumerate(chrom_names)}
        buckets = [[] for _ in chrom_names]              # per chromosome: (track, starts, ends) pieces, int32
        digests = [None] * len(files)                    # per track: its sorted intervals, hashed (dedup)
        seen, lacking, n_drop = set(), [], [0, 0]        # n_drop: rows off the atlas, tracks that had some

        def take(j, table):
            """One file's rows into the buckets of their chromosomes, file order kept inside each."""
            fnames, fcodes, fs, fe = table
            new = [n for n in fnames if n not in seen]
            if new:                                      # another naming style raises
                seen.update(new)
                lacking.extend(_check_names(new, chrom_names))
            lut = np.array([index.get(n, -1) for n in fnames], np.int64)
            c = lut[fcodes] if len(fnames) else np.zeros(0, np.int64)
            keep = c >= 0
            if not keep.all():
                n_drop[0] += int(len(keep) - keep.sum())
                n_drop[1] += 1
                c, fs, fe = c[keep], fs[keep], fe[keep]
            if len(fs) and (min(fs.min(), fe.min()) < _I32.min or max(fs.max(), fe.max()) > _I32.max):
                raise ValueError(f"{files[j]}: a coordinate exceeds 2**31 - 1 (int32), which the index "
                                 "cannot hold")
            if len(c) > 1 and not (c[1:] >= c[:-1]).all():
                o = np.argsort(c, kind="stable")
                c, fs, fe = c[o], fs[o], fe[o]
            s, e = fs.astype(np.int32), fe.astype(np.int32)
            cuts = np.searchsorted(c, np.arange(len(chrom_names) + 1))
            for k in np.flatnonzero(np.diff(cuts)).tolist():
                buckets[k].append((j, s[cuts[k]:cuts[k + 1]], e[cuts[k]:cuts[k + 1]]))
            if dedup:                                    # identical tracks hold the same sorted intervals
                o = np.lexsort((e, s, c))
                h = hashlib.blake2b(digest_size=32)
                for x in (c[o], s[o], e[o]):
                    h.update(np.ascontiguousarray(x).tobytes())
                digests[j] = (len(o), h.digest())

        tick, close = _reporter(progress, len(files), "atlas files")
        try:
            if workers > 1 and len(files) > 1:
                import multiprocessing
                from concurrent.futures import ProcessPoolExecutor
                with ProcessPoolExecutor(max_workers=workers,
                                         mp_context=multiprocessing.get_context("spawn")) as ex:
                    for done, table in enumerate(ex.map(_read_bed, files), 1):   # in file order
                        take(done - 1, table)
                        if tick:
                            tick(done)
            else:
                for done, p in enumerate(files, 1):
                    take(done - 1, _read_bed(p))
                    if tick:
                        tick(done)
        finally:
            if close:
                close()

        if n_drop[0]:
            warnings.warn(f"{n_drop[0]:,} rows in {n_drop[1]} tracks lie on chromosomes chrom_sizes lacks "
                          f"({', '.join(map(repr, lacking[:5]))}{', ...' if len(lacking) > 5 else ''}) "
                          "and are dropped", UserWarning, stacklevel=2)
        keep_track = np.ones(len(files), bool)
        duplicate_of = None
        if dedup:
            first, same = {}, [[] for _ in files]
            for j, d in enumerate(digests):
                k = first.setdefault(d, j)
                if k != j:
                    keep_track[j] = False
                    same[k].append(j)
            duplicate_of = [[names[j] for j in same[k]] for k in np.flatnonzero(keep_track).tolist()]
            names = [n for n, k in zip(names, keep_track) if k]
        index_arrays, n_int, mean_len = _index(buckets, keep_track, chrom_names)
        if not int(n_int.sum()):
            raise ValueError("Atlas index is empty: no BED interval falls on the given chromosomes")
        atlas = cls(chrom_names=chrom_names, chrom_sizes=sizes, **index_arrays, track_names=names,
                    track_n_intervals=_frozen(n_int), track_mean_len=_frozen(mean_len))
        if meta is not None:
            atlas.attach_meta(meta, id_col=meta_id_col, columns=meta_columns, sep=meta_sep)
        if duplicate_of is not None:
            if atlas.meta is None:
                import pandas as pd
                atlas.meta = pd.DataFrame(index=pd.Index(atlas.track_names))
            atlas.meta["duplicate_of"] = duplicate_of
        return atlas

    # ---- metadata ------------------------------------------------------

    def attach_meta(
        self,
        meta: Union[str, os.PathLike, "pd.DataFrame"],
        *,
        id_col: Optional[str] = None,
        columns: Optional[Sequence[str]] = None,
        sep: str = "\t",
    ) -> "Atlas":
        """Attach per-track metadata aligned to ``self.track_names``; returns ``self``.

        ``meta`` is a path to a delimited file (read with polars, every column as text) or
        a ``DataFrame`` (copied). ``columns`` names the columns of a header-less file;
        ``id_col`` (default the first column) joins against ``track_names``. Tracks without
        a row get NaN (one ``UserWarning``); rows for unknown tracks are dropped; no track
        matching raises ``ValueError`` and leaves ``meta`` unchanged."""
        if isinstance(meta, (str, os.PathLike)):
            if len(sep.encode()) != 1:
                raise ValueError(f"sep must be one byte, got {sep!r}")
            import polars as pl
            df = pl.read_csv(meta, separator=sep, has_header=columns is None, infer_schema=False)
            if columns is not None:
                if len(columns) != df.width:
                    raise ValueError(f"{meta}: columns names {len(columns)} columns, the file has {df.width}")
                df.columns = list(columns)               # by position: polars' default names differ by version
            df = df.to_pandas()
        else:
            df = meta.copy()
        if id_col is None:
            id_col = df.columns[0]
        df = df.set_index(id_col)
        df.index = df.index.astype(str)
        known = set(df.index)
        lacking = [t for t in self.track_names if t not in known]
        if len(lacking) == len(self.track_names):
            raise ValueError(
                f"no track name matches an id of column {id_col!r}: tracks {self.track_names[:3]}, "
                f"ids {list(df.index[:3])}; pick the id column with id_col= or shape the track names "
                "with name_pattern= in Atlas.make")
        aligned = df.reindex(self.track_names)
        if lacking:
            warnings.warn(f"{len(lacking)} tracks have no metadata row ({', '.join(lacking[:5])}"
                          f"{', ...' if len(lacking) > 5 else ''}); their metadata is NaN",
                          UserWarning, stacklevel=2)
        self.meta = aligned
        return self

    # ---- the counting kernel -------------------------------------------

    def _rows(self, L, what: str):
        """(atlas chromosome, start, end) of the rows of ``L`` on atlas chromosomes, and the mask of
        those rows. Naming check first; rows elsewhere raise one warning."""
        names = L.genome.names
        codes = np.asarray(L.codes)
        used = [names[i] for i in np.unique(codes)] if len(codes) else []
        lacking = _check_names(used, self.chrom_names)
        index = {c: i for i, c in enumerate(self.chrom_names)}
        lut = np.array([index.get(n, -1) for n in names], np.int64)
        qc = lut[codes] if len(codes) else np.zeros(0, np.int64)
        keep = qc >= 0
        n_off = int(len(keep) - keep.sum())
        if n_off:
            warnings.warn(f"{what}: {n_off:,} rows lie on chromosomes the atlas lacks "
                          f"({', '.join(map(repr, lacking[:5]))}{', ...' if len(lacking) > 5 else ''}) "
                          "and are dropped", UserWarning, stacklevel=3)
        return (qc[keep], np.asarray(L.starts, np.int64)[keep], np.asarray(L.ends, np.int64)[keep]), keep

    def _pairs(self, qc, qs, qe):
        """(query row, track id) of every overlapping (query interval, atlas interval) pair, read
        from the kept layers; ``qc`` indexes ``chrom_names``. Order unspecified."""
        # needles in the index dtype, so no bisect converts the index; every coordinate a
        # chromosome holds fits in int32
        qs = np.clip(qs, _I32.min, _I32.max).astype(np.int32)
        qe = np.clip(qe, _I32.min, _I32.max).astype(np.int32)
        order = np.lexsort((qs, qc))
        cuts = np.searchsorted(qc[order], np.arange(len(self.chrom_names) + 1))
        out_rows, out_tids = [], []
        for ci in np.flatnonzero(cuts[1:] > cuts[:-1]).tolist():
            c = self.chrom_names[ci]
            S, E, T, off = self.starts[c], self.ends[c], self.track_ids[c], self.layer_offsets[c]
            rows = order[cuts[ci]:cuts[ci + 1]]
            s, e = qs[rows], qe[rows]
            for k in range(_N_BLOCKS):
                a, b = int(off[k]), int(off[k + 1])
                if a == b:
                    break
                Sb, Eb = S[a:b], E[a:b]
                rest = k == _N_BLOCKS - 1
                lo = _rank(np.maximum.accumulate(Eb) if rest else Eb, s, "right")
                cnt = _rank(Sb, e, "left")
                cnt -= lo
                hit = cnt > 0
                if not hit.all():
                    if not hit.any():
                        break
                    rows, s, e, lo, cnt = rows[hit], s[hit], e[hit], lo[hit], cnt[hit]
                _, idx = _runs_of(lo, cnt, np.int64)
                r = np.repeat(rows, cnt)
                if rest:                                    # the remainder: filter
                    ok = Eb[idx] > np.repeat(s, cnt)
                    r, idx = r[ok], idx[ok]
                idx += a
                out_rows.append(r)
                out_tids.append(T[idx])
        if not out_rows:
            return np.zeros(0, np.int64), np.zeros(0, np.int64)
        return np.concatenate(out_rows), np.concatenate(out_tids).astype(np.int64)

    def _pair_counts(self, qc, qs, qe) -> np.ndarray:
        """Per track: overlapping (query interval, track interval) pairs."""
        return np.bincount(self._pairs(qc, qs, qe)[1], minlength=len(self.track_names)).astype(np.int64)

    def _region_counts(self, qc, qs, qe) -> np.ndarray:
        """Per track: query rows overlapping at least one track interval, each row once (rows may
        repeat; each counts)."""
        n_tracks = len(self.track_names)
        rows, tids = self._pairs(qc, qs, qe)
        key = np.unique(rows * n_tracks + tids)
        return np.bincount(key % n_tracks, minlength=n_tracks).astype(np.int64)

    # ---- GIGGLE --------------------------------------------------------

    def giggle(self, query, *, ref=None, alternative: str = "two-sided"):
        """GIGGLE ``search -s`` of every track against ``query`` (a ``Loci``).

        ``n11`` counts overlapping (query interval, track interval) pairs; the genome null
        (or ``ref``, a ``Loci``) supplies ``n21`` / ``n22``. ``p`` and ``log10_p`` come from
        :func:`genomeblocks.stats.fisher`; ``odds_ratio`` is GIGGLE's pseudocounted ratio
        with an interval at 0.95; ``giggle_score = log2(odds_ratio) * -log10 p``. One row
        per track, sorted by ``giggle_score`` descending."""
        import pandas as pd
        from . import stats
        from .loci import Loci
        if not isinstance(query, Loci):
            raise _not_loci("query")
        if ref is not None and not isinstance(ref, Loci):
            raise _not_loci("ref")
        if alternative not in _ALTERNATIVES:
            raise ValueError(f"alternative must be 'two-sided', 'greater' or 'less', got {alternative!r}")
        (qc, qs, qe), _ = self._rows(query, "query")
        if not len(qs):
            raise ValueError("query has no intervals on the atlas chromosomes")
        n_query = len(qs)
        n11 = self._pair_counts(qc, qs, qe)
        n12 = np.maximum(0, n_query - n11)
        if ref is None:
            n_ref = None
            n21 = np.maximum(0, self.track_n_intervals - n11)
            base = n11 + n12 + n21
            denom = self.track_mean_len + float((qe - qs).mean())
            full = np.floor(np.divide(float(self.genome_size), denom, out=np.zeros(len(denom)),
                                      where=denom > 0))
            n22 = np.maximum(0, np.maximum(base, full) - base).astype(np.int64)
        else:
            (rc, rs, re_), _ = self._rows(ref, "ref")
            if not len(rs):
                raise ValueError("ref has no intervals on the atlas chromosomes")
            n_ref = len(rs)
            n21 = self._pair_counts(rc, rs, re_)
            n22 = np.maximum(0, n_ref - n21)
        f = stats.fisher(n11, n12, n21, n22, alternative=alternative)
        odds = ((n11 + 1) / np.maximum(1, n12)) / ((n21 + 1) / (n22 + 1))
        se = np.sqrt(1 / (n11 + 1) + 1 / np.maximum(1, n12) + 1 / (n21 + 1) + 1 / (n22 + 1))
        log10_p = f["log10_p"].to_numpy()

        n_tracks = len(self.track_names)
        out = {"name": self.track_names, "n_query": np.full(n_tracks, n_query, np.int64)}
        if n_ref is not None:
            out["n_ref"] = np.full(n_tracks, n_ref, np.int64)
        out["n_track"] = np.array(self.track_n_intervals)
        out["n_overlaps"] = n11
        if n_ref is not None:
            out["n_ref_overlaps"] = n21
        out.update({
            "odds_ratio": odds,
            "odds_ratio_low": np.exp(np.log(odds) - _Z95 * se),
            "odds_ratio_high": np.exp(np.log(odds) + _Z95 * se),
            "p": f["p"].to_numpy(),
            "giggle_score": np.log2(odds) * (0.0 - log10_p),
        })
        df = self._with_meta(pd.DataFrame(out))
        return df.sort_values("giggle_score", ascending=False, kind="stable").reset_index(drop=True)

    # ---- Monte-Carlo enrichment ----------------------------------------

    def enrich(
        self,
        query,
        *,
        n: int = 10,
        pool=None,
        sample: Optional[int] = None,
        replace: bool = False,
        keep_chrom: bool = True,
        weights=None,
        contrast=None,
        ci: float = 0.95,
        seed: Optional[int] = 0,
        progress=None,
    ):
        """Observed region counts per track against a resampled null, over ``n`` iterations.

        A region counts once per track when it overlaps at least one interval of the track
        (a region drawn twice counts twice). Null: genome shuffle in bp (``pool=None``) or
        draws from ``pool``. All draws come from one ``np.random.default_rng(seed)``, in this
        order per iteration: the observed draws of every group in dict order (a subsample of
        ``sample`` rows, or a weighted bootstrap with ``weights``), then the null draws: one
        shared pool draw (``pool`` with ``sample``), one pool draw per group in dict order
        (``pool`` alone), or per group in dict order a chromosome draw (``keep_chrom=False``)
        and a start draw (genome shuffle of the regions drawn for the observed side). With
        ``contrast``, per iteration and pair in order: A's then B's observed draw, then A's
        and B's null (one pool draw of ``nA + nB``, A first)."""
        import pandas as pd
        from .loci import Loci

        single = isinstance(query, Loci)
        if single:
            groups = {"query": query}
        elif isinstance(query, dict):
            for g, v in query.items():
                if not isinstance(v, Loci):
                    raise _not_loci(f"query group {g!r}")
            groups = dict(query)
        else:
            raise _not_loci("query")
        if pool is not None and not isinstance(pool, Loci):
            raise _not_loci("pool")
        pairs = None
        if contrast is not None:
            pairs = []
            for item in contrast:
                if not (isinstance(item, (tuple, list)) and len(item) == 2
                        and all(isinstance(x, str) for x in item)):
                    raise TypeError(f"contrast items are pairs (A, B) of group names, got {item!r}")
                pairs.append((item[0], item[1]))
        if n <= 0:
            raise ValueError("n must be positive.")
        if not groups:
            raise ValueError("query dict is empty.")
        if sample is not None and sample <= 0:
            raise ValueError("sample must be positive.")
        if not 0.0 < float(ci) < 1.0:
            raise ValueError(f"ci must be in (0, 1), got {ci}")
        if pairs is not None:
            if single:
                raise ValueError("contrast needs a dict query of named groups")
            for a, b in pairs:
                unknown = [x for x in (a, b) if x not in groups]
                if unknown:
                    raise ValueError(f"contrast names group {unknown[0]!r}, not a group of the query "
                                     f"({list(groups)})")
                if a == b:
                    raise ValueError(f"contrast pairs group {a!r} with itself")

        # rows on atlas chromosomes, per group and for the pool
        cols, kept = {}, {}
        for g, L in groups.items():
            cols[g], kept[g] = self._rows(L, "query" if single else f"query group {g!r}")
            if not len(cols[g][1]):
                raise ValueError(f"query group {g!r} has no intervals on the atlas chromosomes")
        probs = _weights(weights, groups, kept, single)
        if pool is not None:
            pcols, _ = self._rows(pool, "pool")
            n_pool = len(pcols[1])
            if not n_pool:
                raise ValueError("pool has no intervals on the atlas chromosomes")
        size = {g: sample if sample is not None else len(c[1]) for g, c in cols.items()}
        if sample is not None:
            for g, c in cols.items():
                if probs.get(g) is None and len(c[1]) < sample and not replace:
                    raise ValueError(f"query group {g!r} has {len(c[1])} regions but sample={sample}. "
                                     "Pass replace=True or lower sample.")
            if pool is not None and n_pool < sample and not replace:
                raise ValueError(f"pool has {n_pool} regions but sample={sample}. "
                                 "Pass replace=True or lower sample.")
        if pool is not None and not replace:
            if pairs is not None:
                for a, b in pairs:
                    if size[a] + size[b] > n_pool:
                        raise ValueError(f"contrast ({a!r}, {b!r}) draws {size[a] + size[b]} regions "
                                         f"from a pool of {n_pool}. Pass replace=True or set sample.")
            elif sample is None:
                for g in groups:
                    if size[g] > n_pool:
                        raise ValueError(f"query group {g!r} has {size[g]} regions but pool has "
                                         f"{n_pool}. Pass replace=True or set sample.")

        rng = np.random.default_rng(seed)
        csize = np.array([self.chrom_sizes[c] for c in self.chrom_names], np.int64)
        cprob = csize / csize.sum() if csize.sum() > 0 else None
        n_tracks = len(self.track_names)
        fixed = {}

        def observed(g):
            """(drawn rows or None for all, region counts) of group g's observed side."""
            c = cols[g]
            if probs.get(g) is not None:
                idx = rng.choice(len(c[1]), size=size[g], replace=True, p=probs[g])
            elif sample is not None:
                idx = rng.choice(len(c[1]), size=sample, replace=replace)
            else:
                if g not in fixed:
                    fixed[g] = self._region_counts(*c)
                return None, fixed[g]
            return idx, self._region_counts(*(x[idx] for x in c))

        def shuffled(g, idx):
            """Region counts of group g's drawn regions placed uniformly at random (bp)."""
            qc, qs, qe = cols[g] if idx is None else (x[idx] for x in cols[g])
            if not keep_chrom:
                qc = rng.choice(len(self.chrom_names), size=len(qc), p=cprob)
            room = csize[qc]
            length = np.minimum(qe - qs, room)
            start = rng.integers(0, room - length + 1)
            return self._region_counts(qc, start, start + length)

        def pooled(idx):
            return self._region_counts(*(x[idx] for x in pcols))

        tick, close = _reporter(progress, n, "atlas enrich")
        try:
            if pairs is None:
                obs = {g: np.zeros((n, n_tracks), np.int64) for g in groups}
                null = {g: np.zeros((n, n_tracks), np.int64) for g in groups}
                for i in range(n):
                    drawn = {}
                    for g in groups:
                        drawn[g], obs[g][i] = observed(g)
                    if pool is not None and sample is not None:
                        shared = pooled(rng.choice(n_pool, size=sample, replace=replace))
                        for g in groups:
                            null[g][i] = shared
                    elif pool is not None:
                        for g in groups:
                            null[g][i] = pooled(rng.choice(n_pool, size=size[g], replace=replace))
                    else:
                        for g in groups:
                            null[g][i] = shuffled(g, drawn[g])
                    if tick:
                        tick(i + 1)
            else:
                ratio = [np.zeros((n, n_tracks)) for _ in pairs]
                for i in range(n):
                    for p, (a, b) in enumerate(pairs):
                        (ia, oa), (ib, ob) = observed(a), observed(b)
                        if pool is not None:
                            idx = rng.choice(n_pool, size=size[a] + size[b], replace=replace)
                            na, nb = pooled(idx[:size[a]]), pooled(idx[size[a]:])
                        else:
                            na, nb = shuffled(a, ia), shuffled(b, ib)
                        ratio[p][i] = np.log2((oa + 1.0) / (na + 1.0)) - np.log2((ob + 1.0) / (nb + 1.0))
                    if tick:
                        tick(i + 1)
        finally:
            if close:
                close()

        n_track = np.array(self.track_n_intervals)
        frames: List["pd.DataFrame"] = []
        if pairs is not None:
            lo_q, hi_q = 100.0 * (1.0 - ci) / 2.0, 100.0 * (1.0 + ci) / 2.0
            for (a, b), r in zip(pairs, ratio):
                low, high = np.percentile(r, [lo_q, hi_q], axis=0)
                df = self._with_meta(pd.DataFrame({
                    "name": self.track_names, "log2_ratio": r.mean(axis=0),
                    "log2_ratio_low": low, "log2_ratio_high": high, "n_track": n_track}))
                df = df.sort_values("log2_ratio", ascending=False, kind="stable").reset_index(drop=True)
                df.insert(0, "group_b", b)
                df.insert(0, "group_a", a)
                frames.append(df)
            if not frames:
                cols_out = ["group_a", "group_b", "name", "log2_ratio", "log2_ratio_low", "log2_ratio_high",
                            "n_track"] + ([] if self.meta is None else list(self.meta.columns))
                return pd.DataFrame(columns=cols_out)
            return pd.concat(frames, ignore_index=True)

        zeros = np.zeros(n_tracks)
        for g in groups:
            o, nu = obs[g], null[g]
            diff = o - nu
            std_diff = diff.std(axis=0, ddof=1) if n > 1 else zeros
            mean_obs, mean_null = o.mean(axis=0), nu.mean(axis=0)
            df = self._with_meta(pd.DataFrame({
                "name": self.track_names,
                "observed": mean_obs,
                "expected": mean_null,
                "obs_std": o.std(axis=0, ddof=1) if n > 1 else zeros,
                "null_std": nu.std(axis=0, ddof=1) if n > 1 else zeros,
                "log2fc": np.log2((mean_obs + 1.0) / (mean_null + 1.0)),
                "z": np.divide(diff.mean(axis=0), std_diff, out=np.zeros(n_tracks), where=std_diff > 0),
                "p": (1 + (diff <= 0).sum(axis=0)) / (n + 1),
                "n_track": n_track,
            }))
            df = df.sort_values("z", ascending=False, kind="stable").reset_index(drop=True)
            if not single:
                df.insert(0, "group", g)
            frames.append(df)
        return frames[0] if single else pd.concat(frames, ignore_index=True)

    # ---- summary of a result by metadata group --------------------------

    def summarise(self, res, by: str, *, top_k: int = 50):
        """Per group of ``meta[by]``: hypergeometric test of its share of the first ``top_k``
        rows of a ``giggle`` / ``enrich`` result (:func:`genomeblocks.stats.topk`), per query
        group or contrast pair when ``res`` has them. Tracks whose ``by`` is missing count in
        ``N`` and form no group."""
        import pandas as pd
        from . import stats
        if self.meta is None:
            raise ValueError("the atlas has no metadata: attach it with attach_meta first")
        if top_k < 1:
            raise ValueError(f"top_k must be at least 1, got {top_k}")
        labels = self.meta[by]
        names = res["name"].astype(str)
        unknown = ~names.isin(set(self.track_names))
        if unknown.any():
            raise ValueError(f"res names tracks not in the atlas: {list(names[unknown].unique()[:5])}")
        keys = [k for k in (("group",), ("group_a", "group_b")) if all(c in res.columns for c in k)]
        keys = list(keys[-1]) if keys else []
        frames = []
        parts = res.groupby(keys, sort=False, dropna=False) if keys else [((), res)]
        for key, part in parts:
            codes, uniques = pd.factorize(labels.reindex(part["name"].astype(str)).to_numpy())
            t = stats.topk(np.arange(len(part), 0, -1, dtype=np.float64), codes, top_k)
            if (codes < 0).any():                       # missing values: in N, not a group
                t = t[t["group"] >= 0].reset_index(drop=True)
                t["p_adj"] = stats.bh(t["p"].to_numpy())
            t.insert(0, by, uniques[t.pop("group").to_numpy()])
            key = key if isinstance(key, tuple) else (key,)
            for col, v in reversed(list(zip(keys, key))):
                t.insert(0, col, v)
            frames.append(t)
        return pd.concat(frames, ignore_index=True)

    # ---- subset --------------------------------------------------------

    def subset(self, names) -> "Atlas":
        """A new atlas of the named tracks, in atlas track order, cut from the index (no file read);
        track ids renumbered and the layers built again."""
        names = [str(x) for x in names]
        if not names:
            raise ValueError("names is empty: name at least one track")
        dup = _first_duplicate(names)
        if dup is not None:
            raise ValueError(f"track name {dup!r} is repeated in names")
        known = set(self.track_names)
        unknown = [x for x in names if x not in known]
        if unknown:
            raise KeyError(f"tracks not in the atlas: {unknown}")
        chosen = set(names)
        keep = np.array([t in chosen for t in self.track_names], bool)
        lut = np.where(keep, np.cumsum(keep) - 1, -1)
        starts, ends, layer_offsets, track_ids = {}, {}, {}, {}
        for c in self.chrom_names:
            S, E, T = self.starts[c], self.ends[c], self.track_ids[c]
            new = lut[T]
            rows = new >= 0
            s, e, t = S[rows], E[rows], new[rows].astype(np.uint32)
            o = np.lexsort((t, e, s))
            arrays = _layered(s[o], e[o], t[o])
            starts[c], ends[c], track_ids[c], layer_offsets[c] = arrays
        out = Atlas(chrom_names=self.chrom_names, chrom_sizes=self.chrom_sizes, starts=starts, ends=ends,
                    track_ids=track_ids, layer_offsets=layer_offsets,
                    track_names=[t for t, k in zip(self.track_names, keep) if k],
                    track_n_intervals=_frozen(self.track_n_intervals[keep]),
                    track_mean_len=_frozen(self.track_mean_len[keep]))
        if self.meta is not None:
            out.meta = self.meta[keep].copy()
        return out

    # ---- helpers -----------------------------------------------------

    def _with_meta(self, df):
        if self.meta is None or self.meta.empty:
            return df
        return df.merge(self.meta, left_on="name", right_index=True, how="left")

    # ---- persistence ---------------------------------------------------

    def save(self, path: Union[str, os.PathLike]) -> None:
        """Write the atlas into the directory ``path``: ``intervals.npz`` (the index, layer by layer,
        and the track arrays) and ``meta.parquet`` (metadata, index kept) when there is metadata."""
        os.makedirs(path, exist_ok=True)
        arrays = dict(
            chrom_names=np.array(self.chrom_names, dtype=str),
            chrom_sizes=np.array([self.chrom_sizes[c] for c in self.chrom_names], np.int64),
            track_names=np.array(self.track_names, dtype=str),
            track_n_intervals=self.track_n_intervals,
            track_mean_len=self.track_mean_len,
            layer_offsets=np.array([self.layer_offsets[c] for c in self.chrom_names],
                                   np.int64).reshape(len(self.chrom_names), _N_BLOCKS + 1),
        )
        for i, c in enumerate(self.chrom_names):
            arrays[f"starts_{i}"] = self.starts[c]
            arrays[f"ends_{i}"] = self.ends[c]
            arrays[f"track_ids_{i}"] = self.track_ids[c]
        np.savez(os.path.join(path, "intervals.npz"), **arrays)
        meta_path = os.path.join(path, "meta.parquet")
        if self.meta is not None:
            self.meta.to_parquet(meta_path)
        elif os.path.exists(meta_path):
            os.remove(meta_path)

    @classmethod
    def load(cls, path: Union[str, os.PathLike]) -> "Atlas":
        """An atlas from a directory written by :meth:`save`."""
        npz = os.path.join(path, "intervals.npz")
        if not os.path.isdir(path) or not os.path.isfile(npz):
            raise ValueError(f"{os.fspath(path)!r} is not an atlas directory (intervals.npz); files of "
                             "the bin-matrix layout cannot be read: rebuild with Atlas.make")
        with np.load(npz, allow_pickle=False) as d:
            if "layer_offsets" not in d.files:
                raise ValueError(f"{npz!r} is not of the interval-index layout: rebuild with Atlas.make")
            chrom_names = [str(x) for x in d["chrom_names"].tolist()]
            sizes = {c: int(s) for c, s in zip(chrom_names, d["chrom_sizes"].tolist())}
            offsets = d["layer_offsets"]
            starts = {c: _frozen(d[f"starts_{i}"]) for i, c in enumerate(chrom_names)}
            ends = {c: _frozen(d[f"ends_{i}"]) for i, c in enumerate(chrom_names)}
            track_ids = {c: _frozen(d[f"track_ids_{i}"]) for i, c in enumerate(chrom_names)}
            atlas = cls(chrom_names=chrom_names, chrom_sizes=sizes, starts=starts, ends=ends,
                        track_ids=track_ids,
                        layer_offsets={c: _frozen(offsets[i].copy()) for i, c in enumerate(chrom_names)},
                        track_names=[str(x) for x in d["track_names"].tolist()],
                        track_n_intervals=_frozen(d["track_n_intervals"]),
                        track_mean_len=_frozen(d["track_mean_len"]))
        meta_path = os.path.join(path, "meta.parquet")
        if os.path.isfile(meta_path):
            atlas.meta = _read_meta(meta_path)
        return atlas

    # ---- the track table -------------------------------------------------

    @property
    def columns(self) -> list:
        meta = [] if self.meta is None else [str(c) for c in self.meta.columns]
        return ["name", "n_intervals", "mean_len"] + meta

    def to_pandas(self):
        """One row per track: name, n_intervals, mean_len and the metadata columns."""
        import pandas as pd
        df = pd.DataFrame({"name": self.track_names, "n_intervals": np.array(self.track_n_intervals),
                           "mean_len": np.array(self.track_mean_len)})
        if self.meta is not None and not self.meta.empty:
            m = self.meta.reset_index(drop=True)
            for c in m.columns:
                df[str(c)] = m[c].to_numpy()
        return df

    def to_arrow(self):
        import pyarrow as pa
        return pa.Table.from_pandas(self.to_pandas(), preserve_index=False)

    def head(self, n: int = 5):
        return self.to_pandas().head(n)

    def tail(self, n: int = 5):
        return self.to_pandas().tail(n)

    def describe(self):
        import pandas as pd
        ni = self.track_n_intervals
        total = int(ni.sum())
        bp = float((ni * self.track_mean_len).sum())
        rows = [("tracks", len(self)), ("chromosomes", len(self.chrom_names)),
                ("genome size", self.genome_size), ("intervals", total), ("index bytes", 12 * total),
                ("intervals per track min", int(ni.min()) if len(ni) else 0),
                ("intervals per track median", float(np.median(ni)) if len(ni) else 0.0),
                ("intervals per track max", int(ni.max()) if len(ni) else 0),
                ("mean interval length", bp / total if total else 0.0),
                ("metadata columns", ", ".join(self.columns[3:]) or "—")]
        return pd.DataFrame(rows, columns=["", "value"]).set_index("").rename_axis(None)

    summary = describe

    def __iter__(self):
        return iter(self.track_names)

    def __getitem__(self, key):
        """``atlas['SRX...']`` or ``atlas[i]``: that track's row as a dict."""
        if isinstance(key, str):
            if key not in self.track_names:
                raise KeyError(f"no track named {key!r}")
            key = self.track_names.index(key)
        row = self.to_pandas().iloc[int(key)]
        return {k: (v.item() if hasattr(v, "item") else v) for k, v in row.items()}

    def _repr_html_(self):
        from ._display import table_html
        import pandas as pd
        df = self.to_pandas()
        n = len(df)
        show, gap = (pd.concat([df.head(6), df.tail(3)]), 5) if n > 10 else (df, None)
        return table_html(f"Atlas · {n:,} tracks · {int(self.track_n_intervals.sum()):,} intervals · "
                          f"genome {self.genome_size:,} bp", list(df.columns),
                          [list(r) for r in show.itertuples(index=False)], gap_after=gap)

    # ---- dunders -------------------------------------------------------

    def __len__(self) -> int:
        return len(self.track_names)

    def __str__(self) -> str:
        return (f"Atlas(tracks={len(self.track_names)}, "
                f"intervals={int(self.track_n_intervals.sum()):,}, genome_size={self.genome_size:,})")
    __repr__ = __str__


# ---- the index layout ------------------------------------------------------


def _frozen(a: np.ndarray) -> np.ndarray:
    """Freeze an array this module built (no copy)."""
    a.flags.writeable = False
    return a


def _by_start_end(starts, ends) -> np.ndarray:
    """Positions of one chromosome's rows by (start, end): one stable sort of a packed key, so rows
    that share both keep their order."""
    key = (starts.astype(np.int64) - int(starts.min())).astype(np.uint64)
    key <<= np.uint64(32)
    key |= (ends.astype(np.int64) - int(ends.min())).astype(np.uint64)
    return np.argsort(key, kind="stable")


def _layered(s, e, t):
    """One chromosome's entries (int32 / int32 / uint32), given in (start, end, track id) order,
    stored layer by layer: (starts, ends, track ids, 6 int64 offsets), each frozen."""
    if not len(s):
        return (_frozen(np.zeros(0, np.int32)), _frozen(np.zeros(0, np.int32)),
                _frozen(np.zeros(0, np.uint32)), _frozen(np.zeros(_N_BLOCKS + 1, np.int64)))
    lay = Layers(s, e)
    sizes = np.zeros(_N_BLOCKS, np.int64)                   # fewer layers leave empty blocks
    sizes[:len(lay.ranks)] = [len(r) for r in lay.ranks]
    sizes[-1] = len(lay.rest)
    offsets = np.concatenate(([0], np.cumsum(sizes)))
    perm = np.concatenate([*lay.ranks, lay.rest])
    return _frozen(s[perm]), _frozen(e[perm]), _frozen(t[perm]), _frozen(offsets)


def _index(buckets, keep_track, chrom_names):
    """The index from per-chromosome pieces ``(track, starts, ends)`` given in track order:
    (per-chromosome arrays, intervals per track, mean length per track).

    One chromosome is sorted and laid out at a time, so the working memory is that of the largest
    chromosome; ``buckets`` is emptied on the way. Tracks not in ``keep_track`` are left out and
    the others renumbered."""
    new_id = (np.cumsum(keep_track) - 1).astype(np.uint32)
    n_tracks = int(keep_track.sum())
    n_int, total = np.zeros(n_tracks, np.int64), np.zeros(n_tracks)
    out = {"starts": {}, "ends": {}, "track_ids": {}, "layer_offsets": {}}
    for k, name in enumerate(chrom_names):
        pieces = [p for p in buckets[k] if keep_track[p[0]]]
        buckets[k] = None
        if pieces:
            s = np.concatenate([p[1] for p in pieces])
            e = np.concatenate([p[2] for p in pieces])
            t = np.repeat(new_id[[p[0] for p in pieces]], [len(p[1]) for p in pieces])
            del pieces
            order = _by_start_end(s, e)                     # pieces come in track order: ties keep it
            s, e, t = s[order], e[order], t[order]
            del order
            n_int += np.bincount(t, minlength=n_tracks)
            total += np.bincount(t, weights=np.subtract(e, s, dtype=np.float64), minlength=n_tracks)
        else:
            s = e = np.zeros(0, np.int32)
            t = np.zeros(0, np.uint32)
        out["starts"][name], out["ends"][name], out["track_ids"][name], out["layer_offsets"][name] = \
            _layered(s, e, t)
    mean_len = np.divide(total, n_int, out=np.zeros(n_tracks), where=n_int > 0)
    return out, n_int, mean_len


# ---- enrich helpers --------------------------------------------------------


def _weights(weights, groups, kept, single) -> dict:
    """Per group: draw probabilities over its rows on atlas chromosomes (``None`` when unweighted)."""
    if weights is None:
        return {}
    if single:
        if isinstance(weights, dict):
            raise ValueError("weights of a single Loci query is one array, not a dict")
        weights = {"query": weights}
    else:
        if not isinstance(weights, dict) or set(weights) != set(groups):
            given = sorted(map(str, weights)) if isinstance(weights, dict) else type(weights).__name__
            raise ValueError(f"weights of a dict query is a dict with the group keys {sorted(groups)}, "
                             f"got {given}")
    out = {}
    for g in groups:
        w = np.asarray(weights[g], dtype=np.float64)
        what = "weights" if single else f"weights of group {g!r}"
        if w.ndim != 1 or len(w) != len(kept[g]):
            raise ValueError(f"{what} have {w.size} values for {len(kept[g])} rows")
        if not np.isfinite(w).all() or (w < 0).any():
            raise ValueError(f"{what} must be finite and non-negative")
        w = w[kept[g]]
        total = w.sum()
        if not total > 0:
            raise ValueError(f"{what} sum to 0 over the rows on atlas chromosomes")
        out[g] = w / total
    return out


def _reporter(progress, total: int, desc: str):
    """(tick(done) or None, close() or None) for ``progress``: None, True (a stderr bar) or a
    callable(done, total)."""
    if progress is None or progress is False:
        return None, None
    if progress is True:
        import sys
        from tqdm import tqdm
        bar = tqdm(total=total, desc=desc, file=sys.stderr)
        return (lambda done: bar.update(done - bar.n)), bar.close
    if callable(progress):
        return (lambda done: progress(done, total)), None
    raise TypeError("progress must be None, True or a callable(done, total)")


# ---- persistence helpers ---------------------------------------------------


def _read_meta(path):
    """Metadata frame from parquet, list columns back as lists of Python values."""
    import pandas as pd
    import pyarrow as pa
    import pyarrow.parquet as pq
    table = pq.read_table(path)
    df = table.to_pandas()
    for field in table.schema:
        if (pa.types.is_list(field.type) or pa.types.is_large_list(field.type)) and field.name in df.columns:
            df[field.name] = pd.Series(table.column(field.name).to_pylist(), index=df.index, dtype=object)
    return df


# ---- reading BED files -----------------------------------------------------


def _open_text(path):
    import gzip
    return gzip.open(path, "rt") if str(path).endswith(".gz") else open(path)


def _header_lines(path) -> int:
    """Leading ``#`` / ``track`` / ``browser`` / blank lines."""
    skip = 0
    with _open_text(path) as f:
        for line in f:
            if line.strip() and not line.startswith(("#", "track", "browser")):
                break
            skip += 1
    return skip


def _read_bed(path):
    """(distinct chromosome names, codes into them, starts int64, ends int64) of one BED file."""
    import polars as pl
    empty = ([], np.zeros(0, np.int64), np.zeros(0, np.int64), np.zeros(0, np.int64))
    skip = _header_lines(path)
    try:
        df = pl.read_csv(path, separator="\t", has_header=False, skip_rows=skip, columns=[0, 1, 2],
                         infer_schema=False, quote_char=None, truncate_ragged_lines=True)
        df.columns = ["chrom", "start", "end"]     # by position: polars' default names differ by version
    except pl.exceptions.NoDataError:
        return empty
    except Exception as e:                                  # noqa: BLE001 — polars has many error classes
        raise ValueError(f"{path}: cannot read as a tab-separated BED file: {e}") from None
    df = df.filter(pl.any_horizontal(pl.all().is_not_null()))          # blank lines
    if not len(df):
        return empty
    for k, col in ((0, "chrom"), (1, "start"), (2, "end")):
        n_null = df[col].null_count()
        if n_null:
            raise ValueError(f"{path}: column {k + 1} ({col}) is missing on {n_null} rows")
    out = []
    for k, col in ((1, "start"), (2, "end")):
        try:
            out.append(df[col].str.strip_chars().cast(pl.Int64).to_numpy())
        except Exception:                                   # noqa: BLE001
            bad = df[col].filter(df[col].str.strip_chars().cast(pl.Int64, strict=False).is_null())
            raise ValueError(f"{path}: column {k + 1} ({col}) holds a value that is not an integer: "
                             f"{bad[0]!r}") from None
    names = df["chrom"].unique(maintain_order=True)
    codes = df["chrom"].cast(pl.Enum(names)).to_physical().to_numpy().astype(np.int64)
    return names.to_list(), codes, out[0], out[1]


# ---- file / name helpers ---------------------------------------------------


def _first_duplicate(names) -> Optional[str]:
    seen = set()
    for x in names:
        if x in seen:
            return x
        seen.add(x)
    return None


def _basename(p: str, pattern: Optional[str] = None) -> str:
    """Extract a track id from a file path.

    Default: strip the BED-family extension. If ``pattern`` is given, it's
    used as ``re.search`` against the basename and the first group (or the
    full match if there are no groups) is returned. Useful for ChIP-Atlas
    files like ``SRX10895570.05.bed.gz`` -- pass ``r'^[^.]+'`` to keep
    only the SRX accession.
    """
    b = os.path.basename(p)
    if pattern is not None:
        import re
        m = re.search(pattern, b)
        if m:
            return m.group(1) if m.groups() else m.group(0)
    for ext in sorted(_BED_EXT, key=len, reverse=True):
        if b.endswith(ext):
            return b[: -len(ext)]
    return b


def _resolve_paths(paths) -> List[str]:
    if isinstance(paths, str):
        if any(c in paths for c in "*?["):
            return sorted(glob.glob(paths))
        if os.path.isdir(paths):
            return sorted(
                os.path.join(paths, f)
                for f in os.listdir(paths)
                if f.endswith(_BED_EXT)
            )
        return [paths]
    return list(paths)

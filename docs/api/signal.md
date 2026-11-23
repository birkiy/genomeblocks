---
title: signal
parent: API Reference
layout: default
nav_order: 5
---

# `genomeblocks.signal`
{: .no_toc }

bigWig signal over a `Loci` as a cube of `(rows, tracks, bins)`, its numeric
summaries, TMM scaling and the bigWig writer (`genomeblocks.signal`); the
heatmaps and profiles drawn from a cube (`genomeblocks.signal_draw`);
ROSE-style super-enhancers (`genomeblocks.se`); BAM pileups and BAM → bigWig
(`genomeblocks.bam`); HiChIP short-range tracks (`genomeblocks.hichip`); and
the motif logos and dendrograms (`genomeblocks.motifs_draw`). See the
[Signal guide]({{ '/guide/signal/' | relative_url }}) for the workflow.
{: .fs-5 .fw-300 }

## Table of contents
{: .no_toc .text-delta }

1. TOC
{:toc}

---

## `signal(loci, bigwigs, ...)`
{: #signal .sec-navy }

```python
from genomeblocks.signal import signal

signal(loci, bigwigs, *,
       n_bins: int = 200,
       flank: int = 3_000,
       agg: str = "mean",            # 'mean' | 'min' | 'max' | 'sum' | 'std' | 'coverage'
       dtype=np.float32,
       progress=None,                # None | False | True | callable(done, total)
       workers: int | None = 1,      # 1 = this process; >1 = that many processes; None = half the cores
       span: bool = False,           # True: bin the whole row, not centre ± flank
       verbose: bool = True) -> np.ndarray      # shape (len(loci), n_tracks, n_bins)
```

Also available as `Loci.signal(bigwigs, **kw)`.

| Argument | Meaning |
|---|---|
| `loci` | A `Loci`. Anything else raises `TypeError` naming `Loci.make`, `Loci.from_frame` and `Loci.from_records`. |
| `bigwigs` | One track or a list of tracks. A track is a bigWig path, an open pybigtools reader or a `PyBigToolsHandle`. A `{name: path}` dict gives the tracks in its order. |
| `n_bins` | Bins per row. |
| `flank` | bp on each side of the centre `(start + end) // 2`. Ignored with `span=True`. |
| `agg` | The statistic of each bin: `mean`, `min`, `max`, `sum`, `std` (population) or `coverage` (the fraction of the bin's bases that have data). |
| `dtype` | The dtype of the cube. |
| `progress` | `True` shows a progress bar. A callable is called as `progress(done, total)` over rows × tracks. `None` and `False` are silent. |
| `workers` | `1` reads in the calling process. `n > 1` runs `n` processes that write into one shared-memory cube; every track must then be a path. `None` asks for half the cores. The count is capped at one process per track and per 1,000 rows, and at the core count. The result does not depend on `workers`. |
| `span` | Bin the whole `[start, end)` of each row instead of centre ± `flank`. |
| `verbose` | Print one `[INFO]` line with the tracks, rows, bins, `span`, `agg` and `workers`. |

**Returns** a new array of shape `(len(loci), n_tracks, n_bins)`. Row `i` of
the cube is row `i` of `loci`, so the cube lines up with every other table
built from the same rows.

**Bins.** Every statistic is base-exact: zoom levels are never read. Bin `b`
of a window of `n` bases starting at `start` covers
`[start + floor(n·b/n_bins), start + floor(n·(b+1)/n_bins))`, so bins of a
window that `n_bins` does not divide differ in width by at most one base.
Each statistic is taken over the bases of the bin that have data. Bases
without data and bases outside the chromosome are left out of it, so `mean`
is the sum over the covered bases divided by their number. A bin with no
data at all reads 0. Windows are not clipped to the chromosome.

**Strand.** Rows on the `-` strand are read 5′ → 3′: their bins are reversed,
so bin 0 is the right end of the window, as in deepTools `computeMatrix`.
Rows on `+` and unstranded rows read left to right.

**Files.** Tracks given as paths are opened and closed by the call; open
handles are left open. A row on a chromosome a bigWig lacks stays 0, and one
`UserWarning` gives the count of such rows. A bigWig whose chromosome names
use another style than `loci` (`chr1` against `1`, `M` against `MT`) raises
`ValueError` naming both styles and `Loci.rename_chroms`.

**Errors.** `ValueError` for an empty `loci`, no track, an unknown `agg`
(before any file is opened), and `workers > 1` with an open handle, whatever
the size of the job. `MemoryError` before anything is read when the cube
would take more than half of the available RAM; read it in chunks of rows.

```python
import numpy as np
import genomeblocks as gb
from genomeblocks.signal import signal

cre = gb.Loci.make("peaks.bed", keep=True)
S = signal(cre, ["signal.bw", "signal2.bw"], n_bins=20, flank=500)
# -> [INFO] Extracting 2 bigwigs for 7 loci into 20 bins (span=False, agg='mean', workers=1).
# -> UserWarning: rows on chromosomes a bigWig lacks stay 0: 2 on track 0 (chr2)
S.shape, S.dtype
# -> ((7, 2, 20), dtype('float32'))

S2 = cre.signal({"ATAC": "signal.bw", "H3K27ac": "signal2.bw"}, n_bins=20, flank=500, verbose=False)
np.array_equal(S, S2)
# -> True
cre.signal("signal.bw", span=True, n_bins=1, agg="max", verbose=False).shape   # one max per row
# -> (7, 1, 1)
cre.signal("signal.bw", agg="median", verbose=False)
# -> ValueError: agg must be one of mean, min, max, sum, std, coverage, got 'median'
```

`signal.bw` has no `chr2`, so every call below that reads it for these rows
gives the same warning; it is not repeated.

The bin rule, the statistic over covered bases and the strand rule on a
bigWig that holds the values 1 to 10 on the bases 0 to 9 of `chr1`:

```python
ramp = gb.Loci.tile_genome({"chr1": 10}, 1)                  # ten 1-bp rows
ramp.to_bigwig("ramp.bw", np.arange(1.0, 11.0), chrom_sizes={"chr1": 10})
# -> 'ramp.bw'
rows = gb.Loci.from_records([("chr1", 0, 10, "+"), ("chr1", 0, 10, "-")])
rows.signal("ramp.bw", span=True, n_bins=4, verbose=False)[:, 0]    # edges 0, 2, 5, 7, 10
# -> array([[1.5, 4. , 6.5, 9. ],
# ->        [9. , 6.5, 4. , 1.5]], dtype=float32)
edge = gb.Loci.from_records([("chr1", 2, 3)])
edge.signal("ramp.bw", flank=5, n_bins=4, verbose=False)[0, 0]      # window [-3, 7): edges -3, -1, 2, 4, 7
# -> array([0. , 1.5, 3.5, 6. ], dtype=float32)
edge.signal("ramp.bw", flank=5, n_bins=4, agg="coverage", verbose=False)[0, 0]
# -> array([0.       , 0.6666667, 1.       , 1.       ], dtype=float32)
```

The second window starts three bases before the chromosome. Its first bin
`[-3, -1)` has no data and reads 0. Its second bin `[-1, 2)` holds one base
outside the chromosome and the bases 0 and 1, so its mean is
`(1 + 2) / 2 = 1.5` and its coverage is `2 / 3`.

An open pybigtools reader is a track too; `workers > 1` needs paths:

```python
import pybigtools
h = pybigtools.open("signal.bw")
np.array_equal(cre.signal([h], n_bins=20, flank=500, verbose=False), S[:, :1])
# -> True
cre.signal([h], workers=2, verbose=False)
# -> ValueError: workers > 1 needs bigWig paths (open handles cannot be shared between processes); pass the file paths, or workers=1.
```

The cube converts with `genomeblocks.interop`:
`cube_to_xarray(S, L, tracks=None, *, flank=None, name="signal")` (dims
`region`, `track`, `bin`, with `chrom` / `start` / `end` coordinates),
`cube_to_anndata(S, L, tracks=None, *, agg="mean")` and
`cube_to_pandas(S, L, tracks=None)`; see
[interop]({{ '/api/interop/' | relative_url }}).

---

## `profiles(loci, S, ...)` and `order_rows(loci, S, ...)`
{: #profiles .sec-navy }

```python
from genomeblocks.signal import profiles, order_rows

profiles(loci, S, *, groups=None, sets=None, samples=None) -> pandas.DataFrame
order_rows(loci, S, *, groups=None, sets=None, sort="group") -> dict[str, np.ndarray]
```

The numbers that the figures of `signal_draw` draw. `profiles` gives the mean
profile of each block of rows and each track: the curves of `plot_profiles`
and of the profile row of `plot_heatmap`. `order_rows` gives the rows of each
block from top to bottom as `plot_heatmap` draws them.

| Argument | Meaning |
|---|---|
| `loci` | The `Loci` that `S` was read for. |
| `S` | A `(len(loci), tracks, bins)` cube. |
| `groups` | `{name: rows}`, one block per entry; each value is what [`group_mask`](#group_mask) takes (a `Loci`, a boolean mask or row numbers). `None` makes one block named `"all"`. |
| `sets` | The block order; default the keys of `groups`. |
| `samples` | Track labels for `profiles`; default `track_0`, `track_1`, … |
| `sort` | `"group"` orders the rows of each block by their mean over tracks and bins, highest first. `"global"` uses the same row mean, so it gives the same order. `None` keeps the row order. |

`profiles` returns a long `pandas.DataFrame` with one row per block, track
and bin, in `sets` order, then track, then bin. Its columns are `group`,
`track` (the label), `bin` (0 to `n_bins - 1`, 5′ → 3′ as in `S`), `mean` (the
mean of `S` over the block's rows; NaN for an empty block) and `n_rows` (the
rows in the block).

`order_rows` returns `{block: int64 row numbers}` in `sets` order. The
heatmap cells of a block are `S[rows]`. Ties keep the order `np.argsort`
gives, reversed.

Both raise `ValueError` when `S` is not 3-D with `len(loci)` rows, when a name
in `sets` is not in `groups`, or when `samples` does not have one label per
track; `order_rows` also raises it for another `sort` value.

```python
from genomeblocks.signal import profiles, order_rows

groups = {"strong": cre["score"] > 30, "weak": cre["score"] <= 30}
P = profiles(cre, S, groups=groups, samples=["ATAC", "H3K27ac"])
P.shape, P.columns.tolist()
# -> ((80, 5), ['group', 'track', 'bin', 'mean', 'n_rows'])
P.head(3)
# ->     group track  bin      mean  n_rows
#    0  strong  ATAC    0  2.403723       4
#    1  strong  ATAC    1  1.955390       4
#    2  strong  ATAC    2  0.584719       4
order_rows(cre, S, groups=groups)
# -> {'strong': array([3, 4, 5, 6]), 'weak': array([2, 0, 1])}
order_rows(cre, S, groups=groups, sort=None)
# -> {'strong': array([3, 4, 5, 6]), 'weak': array([0, 1, 2])}
```

---

## `tmm(cube)`
{: #tmm .sec-navy }

```python
from genomeblocks.signal import tmm
tmm(cube: np.ndarray) -> np.ndarray
```

TMM-normalise a `(rows, tracks, bins)` cube so tracks become comparable.
Track `t` is multiplied by `1 / (f_t · L_t / 10^6)`. `L_t` is the sum over rows
of each row's mean signal, and `f_t` is the edgeR TMM factor (Robinson &
Oshlack 2010; `trim_lfc=0.3`, `trim_mag=0.05`) of the rows × tracks matrix of
row means, the rule of edgeR `calcNormFactors(method = "TMM")`.

Returns a new cube of the same shape; the input is not modified. A track with
no signal takes no part in the factors: it is neither the reference nor part
of a trimmed mean, its factor is 1, and it stays 0. One `UserWarning` names
such tracks. Raises `ValueError` when every track is empty or the cube is not
3-D.

```python
from genomeblocks.signal import tmm

N = tmm(S)
N.shape, bool(np.isfinite(N).all())
# -> ((7, 2, 20), True)
S0 = S.copy(); S0[:, 1] = 0
float(tmm(S0)[:, 1].max())
# -> UserWarning: tmm: track(s) [1] have no signal and are left at 0
# -> 0.0
tmm(np.zeros((5, 2, 3)))
# -> ValueError: tmm: every track is empty (no signal in any region)
```

---

## `write_bigwig(loci, path, values, ...)`
{: #write_bigwig .sec-navy }

```python
from genomeblocks.signal import write_bigwig      # also Loci.to_bigwig(path, values, *, chrom_sizes=None)
write_bigwig(loci, path: str, values, *, chrom_sizes=None) -> str
```

Writes one value per row of `loci` as a bigWig, through pybigtools. Each row
is an interval holding its value (bedGraph semantics).

| Argument | Meaning |
|---|---|
| `loci` | A `Loci`. |
| `path` | The bigWig to write or overwrite. |
| `values` | A column name, or an array with one value per row. Rows whose value is NaN are left out. |
| `chrom_sizes` | A dict, a `.chrom.sizes` path or a `Genome`; default the sizes `loci.genome` holds. |

Returns `path`. Rows are written in chromosome-name order, then by start;
strand is ignored. The header holds the chromosomes that have at least one
row written. Raises `KeyError` for an unknown column, and `ValueError` when
`values` has the wrong length, no sizes are given or held, two written rows
overlap on a chromosome, a row ends past its chromosome, a chromosome has no
size, or `chrom_sizes` uses another naming style than `loci`.

```python
from genomeblocks.signal import write_bigwig

cre["mean_atac"] = S[:, 0, :].mean(axis=1)
cre.to_bigwig("cre_atac.bw", "mean_atac", chrom_sizes="genome.chrom.sizes")
# -> 'cre_atac.bw'
write_bigwig(cre, "cre_score.bw", cre["score"], chrom_sizes={"chr1": 20_000, "chr2": 8_000})
# -> 'cre_score.bw'
write_bigwig(cre, "x.bw", cre["score"][:3], chrom_sizes="genome.chrom.sizes")
# -> ValueError: values has 3 entries for 7 rows
```

---

## `genomeblocks.signal_draw`
{: .sec-purple }

Heatmaps and average profiles of a cube (matplotlib, imported on call). Row
groups are a plain `{name: rows}` dict, where `rows` is a `Loci` (matched to
the plotted rows by chromosome, start and end), a boolean mask over the rows,
or row numbers. Each figure draws into the axes given as `ax`, or creates a
figure, and returns the axes it drew on. The numbers behind each figure come
from [`profiles` and `order_rows`](#profiles).

| Function | Returns | One line |
|---|---|---|
| `group_mask(loci, rows)` | `bool` array | One group as a mask over `loci`. |
| `plot_heatmap(loci, S, ...)` | 2-D array of `Axes` | deepTools-style heatmap, one column per track, a mean profile on top. |
| `plot_profiles(loci, S, ...)` | 1-D array of `Axes` | The mean profile of one track per group, side by side. |
| `compare_heatmap(a, b, bigwigs, ...)` | `(axes, union, S, groups)` | Two interval sets as one grid: a-only, common, b-only. |

### `group_mask`

```python
from genomeblocks import signal_draw as sd
sd.group_mask(loci, rows) -> np.ndarray
```

`rows` is a boolean mask of `len(loci)` (an array or a list of booleans), row
numbers (negative numbers count from the end), or a `Loci`, matched by
chromosome, start and end with strand ignored. Returns a boolean mask over
`loci`; a boolean array is returned as it is. Raises `ValueError` for a mask
of the wrong length, `IndexError` for a row number out of range, and
`TypeError` for anything else, a `pandas.DataFrame` included.

```python
from genomeblocks import signal_draw as sd

np.flatnonzero(sd.group_mask(cre, [0, 2]))                      # row numbers
# -> array([0, 2])
np.flatnonzero(sd.group_mask(cre, cre.head(2)))                 # a Loci, matched by coordinates
# -> array([0, 1])
np.flatnonzero(sd.group_mask(cre, cre["score"] > 30))           # a mask
# -> array([3, 4, 5, 6])
sd.group_mask(cre, np.array([True, False]))
# -> ValueError: a group mask has 2 values for 7 rows
sd.group_mask(cre, cre.head(2).to_pandas())
# -> TypeError: a group is a boolean mask, row numbers or a Loci, not DataFrame
```

### `plot_heatmap`

```python
sd.plot_heatmap(loci, S, *,
                groups: dict | None = None,         # {name: Loci | mask | rows}; None = one block
                sets: list[str] | None = None,      # block order (default: the keys of groups)
                samples: list[str] | None = None,   # column titles, one per track
                colors: dict | None = None,         # profile colour per block (default tab10)
                ymax=10, ymin=0,                    # profile y-limits: scalar or one per track
                height: int = 3000,                 # bp from the centre to the edge (x tick labels)
                cmap="Blues",                       # colormap: scalar or one per track
                vmax=None,                          # colour-scale top: None, scalar or one per track
                profile: bool = True,               # mean profile of each block above the heatmaps
                sort: str | None = "group",         # 'group' | 'global' | None, as order_rows
                dpi: int = 100,
                ylabel: str = "CPM signal",
                ax=None) -> np.ndarray              # 2-D array of Axes
```

Also available as `Loci.plot_heatmap(S, **kw)`. The rows of each block are
drawn in the order of [`order_rows`](#profiles), and the profiles are those of
[`profiles`](#profiles). The colour scale runs from 0 to `vmax`. With
`vmax=None` each track takes the 98th percentile of the values drawn
(`numpy.nanpercentile`, so NaN is skipped), and 1 when that percentile is 0
or the track has no finite value. An empty block draws nothing and does not
raise.

`ax` is `None` or a 2-D array of axes of shape (`profile` + blocks, tracks).
Returns the 2-D object array of axes drawn on: row 0 holds the profiles when
`profile` is true, then one row per block, one column per track. The figure
is `axes[0, 0].figure`.

Raises `ValueError` when `S` is not 3-D with `len(loci)` rows, a name in
`sets` is not in `groups`, `samples` or a per-track argument has the wrong
length, or `ax` has the wrong shape.

```python
axes = sd.plot_heatmap(cre, S, samples=["ATAC", "H3K27ac"], height=500)
axes.shape
# -> (2, 2)
axes = cre.plot_heatmap(S, groups={"strong": cre["score"] > 30, "weak": cre["score"] <= 30},
                        samples=["ATAC", "H3K27ac"], vmax=[8, 8], height=500)
axes.shape
# -> (3, 2)
axes[0, 0].figure.savefig("heatmap.png")
sd.plot_heatmap(cre, S, samples=["only one"])
# -> ValueError: samples must have length 2 (one label per track), got 1
sd.plot_heatmap(cre, S, vmax=[8, 8, 8])
# -> ValueError: vmax must have one entry per track, got 3 for 2 tracks
sd.plot_heatmap(cre, S[:3])
# -> ValueError: S must be (rows, tracks, bins) with 7 rows, got shape (3, 2, 20)
```

### `plot_profiles`

```python
sd.plot_profiles(loci, S, *,
                 groups: dict | None = None,
                 sets: list[str] | None = None,
                 colors: dict | None = None,
                 ylim: float | None = None,       # default: each panel's 99th percentile of its curve
                 dpi: int = 100,
                 height: int = 3000,
                 track: int = 0,
                 ax=None) -> np.ndarray           # 1-D array of Axes, one per block
```

Also available as `Loci.plot_profiles(S, **kw)`. One panel per block, all for
the same `track`; the curves are the rows of [`profiles`](#profiles) for that
track. The y axis starts at 0. An empty block draws nothing. Raises the
`plot_heatmap` shape errors, `IndexError` for a `track` out of range, and
`ValueError` when `ax` does not hold one axes per block.

```python
axes = sd.plot_profiles(cre, S, groups={"strong": cre["score"] > 30, "weak": cre["score"] <= 30},
                        track=1, height=500)
len(axes), [t.get_text() for t in axes[0].get_xticklabels()]
# -> (2, ['-0.5kb', 'center', '+0.5kb'])
```

### `compare_heatmap`

```python
sd.compare_heatmap(a, b, bigwigs, *,
                   a_name: str = "A", b_name: str = "B", common_name: str = "common",
                   sets: list[str] | None = None,  # block order; default [a_name, common_name, b_name]
                   samples=None,                   # column titles, or {column: [track indices]} to average replicates
                   n_bins: int = 200, flank: int = 3_000, agg: str = "mean",
                   normalize: bool = True,         # tmm() on the cube read here
                   cmap="Blues", vmax=None, ymax=10, ymin=0,
                   profile: bool = True, sort: str | None = "group",
                   colors=None, dpi: int = 100,
                   S: np.ndarray | None = None,    # a cube already read for the union
                   signal_kw: dict | None = None,  # other keywords for signal()
                   ax=None) -> tuple               # (axes, union, S, groups)
```

`a` and `b` are `Loci`; anything else raises `TypeError`. The union is the
a-only rows, then the rows of `a` that overlap `b`, then the b-only rows, as a
new `Loci`. With `S=None` the cube is read for the union, NaN is set to 0, and
`tmm` is applied when `normalize` is true. A cube given as `S` is used as
given (no NaN replacement and no TMM) and must have `len(union)` rows. A
`samples` dict averages the listed tracks into one column; per-column `cmap`,
`vmax` and `ymax` lists then have one entry per merged column.

Returns `(axes, union, S, groups)`: the axes of `plot_heatmap`, the union
`Loci`, the cube plotted, and `{block name: boolean mask over union}` with
its keys in the row order of the union (a-only, common, b-only).

```python
a, b = cre.head(4), cre.tail(5)
axes, union, S_u, groups = sd.compare_heatmap(a, b, ["signal.bw", "signal2.bw"], n_bins=20, flank=500,
                                              normalize=False)
# -> [INFO] Extracting 2 bigwigs for 7 loci into 20 bins (span=False, agg='mean', workers=1).
len(union), S_u.shape, {k: int(v.sum()) for k, v in groups.items()}
# -> (7, (7, 2, 20), {'A': 2, 'common': 2, 'B': 3})
axes, *_ = sd.compare_heatmap(a, b, ["signal.bw", "signal2.bw"], n_bins=20, flank=500,
                              samples={"mean": [0, 1]})                     # two replicates, one column
# -> [INFO] Extracting 2 bigwigs for 7 loci into 20 bins (span=False, agg='mean', workers=1).
axes.shape                                                                  # the profile row and three blocks
# -> (4, 1)
sd.compare_heatmap(a, b, [], S=S_u, samples={"mean": [0, 1]}, vmax=[8, 8])
# -> ValueError: vmax must have one entry per plotted column (merged sample), got 2 for 1 columns
```

---

## `genomeblocks.se`
{: .sec-navy }

Super-enhancers, ROSE-style: stitch peaks into regions, score each region by
its summed signal, and keep the regions above the slope-1 knee of the ranked
scores. `knee` is also the rule of `Architecture.prime_hubs`.

```python
from genomeblocks import se
```

| Function | Signature | Returns |
|---|---|---|
| `knee` | `knee(values, *, descending=True)` | `(cutoff, order)`: `order` holds the indices of the positive values sorted by value; the first `cutoff` of them lie beyond the knee. |
| `stitch_peaks` | `stitch_peaks(peaks, stitch=12_500)` | A `Loci` of stitched regions in genome order with an `n_peaks` column. |
| `call_se` | `call_se(peaks, bigwigs, *, stitch=12_500, exclude_tss=0, tss=None, workers=1, verbose=False, return_all=False, progress=None, **signal_kw)` | The super-enhancers as a `Loci` with `n_peaks`, `score` and `rank`; with `return_all=True`, `(se, all_regions)`. |

The nearest gene of each region, within a distance, is
[`Genes.nearest(L, max_distance=)`]({{ '/api/genes/' | relative_url }}).

### `knee`

Only positive values take part. The ranked curve is normalised to the unit
square, curves of 50 or more points are smoothed with a uniform filter of
`max(11, m // 200)` points, and the knee is the first point where the slope
reaches 1. `order` is sorted by value, highest first (stable). This is the
published rule, the point where a line of slope 1 touches the ranked curve;
ROSE finds that point with R's `optimize` on the raw curve, and on a real
H3K27ac sample the smoothed rule here called 1 to 3 % more super-enhancers
([benchmarks]({{ '/benchmarks/' | relative_url }}#real-rose)).
`descending=False` finds the knee of the low end: the same rule runs on the
mirrored values, `order` is ascending and `cutoff` counts the values below
the knee.

The curve may have no knee. Then one `UserWarning` says why, and the return
stays `(cutoff, order)`: fewer than 3 positive values give
`cutoff = len(order)`, a flat curve gives 0, and a curve that never comes more
than 0.05 below the diagonal gives what the rule gives.

```python
se.knee([10, 9, 8, 1, 0.5, 0.2, 0])
# -> (4, array([0, 1, 2, 3, 4, 5]))
se.knee([5, 5, 5, 5])
# -> UserWarning: no knee: the curve is flat (all 4 positive values equal); none is kept
# -> (0, array([0, 1, 2, 3]))
```

### `stitch_peaks`

`peaks` is a `Loci`; anything else raises `TypeError`. Peaks whose gap is at
most `stitch` bp form one region, running from its first peak's start to its
last peak's end (`peaks.slop(stitch // 2).merge()` finds the clusters).
Returns a new unstranded `Loci` on `peaks.genome`, in genome order, with the
int64 column `n_peaks`. Raises `ValueError` for a negative `stitch`.

```python
peaks = gb.Loci.from_records([("chr1", 1000, 1500), ("chr1", 1600, 2000), ("chr1", 2500, 3000),
                              ("chr1", 10_000, 11_000), ("chr1", 15_000, 15_500), ("chr2", 100, 200)])
st = se.stitch_peaks(peaks, stitch=1000)
st.to_records(), st["n_peaks"].tolist()
# -> ([('chr1', 1000, 3000, '.'), ('chr1', 10000, 11000, '.'), ('chr1', 15000, 15500, '.'), ('chr2', 100, 200, '.')], [3, 1, 1, 1])
se.stitch_peaks(peaks).to_records()        # the ROSE default, 12.5 kb
# -> [('chr1', 1000, 15500, '.'), ('chr2', 100, 200, '.')]
```

### `call_se`

| Argument | Meaning |
|---|---|
| `peaks` | The constituent peaks, a `Loci`. |
| `bigwigs` | What [`signal`](#signal) takes. The score is the mean over the tracks. |
| `stitch` | As `stitch_peaks`. |
| `exclude_tss` | ROSE's `-t`. `0` excludes nothing. With `w > 0`, peaks that lie wholly inside a TSS ± `w` window are dropped before stitching, and a stitched region that overlaps the TSS ± 50 bp windows of more than two distinct genes is replaced by its peaks, each a region with `n_peaks = 1`. |
| `tss` | A `Genes`, needed with `exclude_tss > 0`. Every row of `G.tss` (gene and transcript starts) is a TSS. |
| `workers`, `progress` | Passed to `signal`. |
| `verbose` | Print one line: peaks, peaks dropped at TSSs, stitched regions, super-enhancers and their median length. |
| `return_all` | Also return every stitched region. |
| `**signal_kw` | Other `signal` keywords. `span=True`, `n_bins=1` and `agg="sum"` are fixed, so passing `span`, `n_bins` or `agg` raises `TypeError`. |

Each stitched region is scored by its summed signal (`signal` with
`span=True`, `n_bins=1`, `agg="sum"`), averaged over the tracks: the total
ROSE ranks by, read from a bigWig instead of from the reads. The
super-enhancers are the regions above `knee(score)`. There is no control
subtraction (ROSE's `-c`); pass the track you want ranked. On a public
H3K27ac sample, against ROSE itself, the stitched regions are the same without
TSS exclusion, and the scores follow ROSE's signal closely, differing mainly
where ROSE leaves out the bases covered by only one read. With `exclude_tss`,
a few regions differ where ROSE's code stores its TSS windows (one gene per
position and strand, the first row of a repeated transcript ID, a
closed-interval window edge); `call_se` counts distinct genes, as ROSE's own
comment describes ([benchmarks]({{ '/benchmarks/' | relative_url }}#real-rose)).

Returns a new `Loci` in genome order with the columns `n_peaks` (int64),
`score` (float64) and `rank` (int64; 1 is the strongest, 0 a score of 0 or
less). The no-knee warning of `knee` passes through. Raises `TypeError` when
`peaks` is not a `Loci` or `tss` is not a `Genes`, and `ValueError` for a
negative `exclude_tss` or `exclude_tss > 0` without `tss`. Also
`Loci.call_se(bigwigs, **kw)`.

```python
ses, every = se.call_se(peaks, "signal.bw", stitch=1000, return_all=True, verbose=True)
# -> [INFO] 6 peaks, 0 dropped at TSSs → 4 stitched regions → 2 SEs (median 1,500 bp)
every.to_pandas()
# ->   chrom  start    end strand  n_peaks        score  rank
#    0  chr1   1000   3000      .        3  5736.456251     1
#    1  chr1  10000  11000      .        1  2925.105512     2
#    2  chr1  15000  15500      .        1   871.042508     3
#    3  chr2    100    200      .        1     0.000000     0
ses
# -> Loci(n=2, chroms=1, cols=[n_peaks, score, rank])
genes = gb.Genes.make("genes.gtf")
ses_t = se.call_se(peaks, "signal.bw", stitch=1000, exclude_tss=600, tss=genes, verbose=True)
# -> [INFO] 6 peaks, 2 dropped at TSSs → 4 stitched regions → 3 SEs (median 500 bp)
# -> UserWarning: no knee: the ranked curve never comes more than 0.05 below the diagonal (at most 0)
peaks.call_se(["signal.bw", "signal2.bw"], stitch=1000, agg="mean")
# -> TypeError: call_se reads the summed signal over each region (span=True, n_bins=1, agg='sum'): agg cannot be passed
```

With `exclude_tss=600` the peaks `chr1:1000-1500` and `chr1:1600-2000` lie
wholly inside the windows around the TSSs at 1,000 and 2,000 and are
dropped, so `chr1:2500-3000` stands alone.

---

## `genomeblocks.bam`
{: .sec-navy }

BAM pileups for the region browser, and BAM → bigWig. pysam is optional
(`pip install genomeblocks[bam]`) and imported on call; without it the calls
raise `ImportError` with the install command. A chromosome named in another
style than the BAM's (`chr1` against `1`) raises `ValueError` naming both
styles and `Loci.rename_chroms`. Module constants: `BASES = ("A", "C", "G",
"T")`, `EXCLUDE = 0x4 | 0x100 | 0x200 | 0x800`, `NORMALIZE = (None, "CPM",
"RPKM", "BPM", "RPGC")`.

| Function | Signature | Returns |
|---|---|---|
| `pileup_counts` | `pileup_counts(bam, chrom, start, end, *, min_baseq=15)` | int64 `(4, end - start)`: the A, C, G, T depth per base. |
| `coverage` | `coverage(bam, region, *, min_baseq=15)` | int64 `(end - start,)`: the total depth per base, the column sum of `pileup_counts`. |
| `reference_seq` | `reference_seq(fasta, chrom, start, end)` | The upper-case bases of `[start, end)`, padded with `N` where the window leaves the contig. |
| `bam_to_bigwig` | see below | `path`. |

`bam` is a path (opened and closed by the call) or an open
`pysam.AlignmentFile` (left open). `pileup_counts` counts with pysam
`count_coverage` and its `"all"` read filter: unmapped, secondary, QC-fail
and duplicate reads are left out, as in IGV's coverage track, and bases below
`min_baseq` are skipped. Parts of the window off the contig are 0. `region`
of `coverage` is a region string (`"chr1:1,000-2,000"`, with kb / Mb units
allowed) or a `Locus`, a row `L[i]` included. `fasta` of `reference_seq` is a
FASTA path, a `{chrom: str}` dict or a FASTA source; a source opened here
from a path is closed before the call returns. A window wholly off the contig
gives `""`. A chromosome the file lacks raises `ValueError`.

```python
from genomeblocks import bam

c = bam.pileup_counts("reads.bam", "chr1", 100, 160)
c.shape, c.sum(axis=1)
# -> ((4, 60), array([31, 15, 27, 17]))
bam.coverage("reads.bam", "chr1:100-160")[::10]
# -> array([1, 2, 2, 2, 1, 1])
int(bam.coverage("reads.bam", gb.Locus("chr1", 100, 160)).max())
# -> 3
bam.reference_seq("genome.fa", "chr1", 19_996, 20_004)       # chr1 is 20,000 bp long
# -> 'TCTGNNNN'
bam.coverage("reads.bam", ("chr1", 100, 160))
# -> TypeError: region is a region string ('chr1:1,000-2,000') or a Locus, not tuple; build Locus(chrom, start, end)
bam.coverage("reads.bam", "1:100-160")
# -> ValueError: chromosome names in another naming style: Ensembl style (1) against UCSC style (chr1); rename them first with Loci.rename_chroms({'1': 'chr1'})
```

### `bam_to_bigwig(bam, path, ...)`
{: #bam_to_bigwig }

```python
from genomeblocks.bam import bam_to_bigwig
bam_to_bigwig(bam: str, path: str, *, bin_size=1, normalize=None, extend=None,
              effective_genome_size=None, min_mapq=0, ignore_duplicates=False,
              exclude=EXCLUDE, chroms=None, workers=1, progress=None) -> str
```

A coverage bigWig from an indexed BAM.

| Argument | Meaning |
|---|---|
| `bin_size` | `1`: the depth of every base, as `bedtools genomecov -bg`. `b > 1`: per bin of `b` bases from each chromosome start, the number of reads overlapping it, a read counted once per bin, as deepTools. |
| `normalize` | `None`; `"CPM"` (× 10⁶ / reads); `"RPKM"` (× 10⁹ / (reads × `bin_size`)); `"BPM"` (× 10⁶ / the summed bin values); `"RPGC"` (× `effective_genome_size` / (reads × fragment length)). These are the formulas of deepTools `--normalizeUsing`. |
| `extend` | `None`: each read over its aligned blocks (split at deletions and introns). An int: each read extended to that length along its strand (longer reads kept). `"pairs"`: proper pairs once, over the fragment between the mates; other reads over their span. |
| `effective_genome_size` | Needed by `"RPGC"`. The fragment length is `extend`, else the mean span of the reads. |
| `min_mapq`, `ignore_duplicates`, `exclude` | Read filters. `exclude` is a SAM flag mask; the default leaves out unmapped, secondary, QC-fail and supplementary reads. `ignore_duplicates=True` also leaves out reads flagged 0x400. |
| `chroms` | A chromosome or a list of them; default every chromosome of the header. |
| `workers` | Processes, one chromosome each at a time; `None` asks for half the cores. The output does not depend on it. |
| `progress` | `None`, `True` or `callable(done, total)` over the chromosomes written. |

The reads in the normalisations are the reads that pass the filters on the
chromosomes written. Bases or bins with no read hold no data. Returns `path`.
Raises `ValueError` for an unknown `normalize`, `"RPGC"` without
`effective_genome_size`, a bad `extend`, `bin_size < 1`, a BAM without an
index, a chromosome the header lacks, and no read counted under a
normalisation that divides by the read count.

```python
from genomeblocks.bam import bam_to_bigwig

bam_to_bigwig("reads.bam", "reads.bw")
# -> 'reads.bw'
gb.Loci.from_records([("chr1", 100, 160)]).signal("reads.bw", span=True, n_bins=6, verbose=False)[0, 0]
# -> array([1. , 2. , 2.5, 2. , 1. , 1. ], dtype=float32)
bam_to_bigwig("reads.bam", "reads.cpm.bw", bin_size=50, normalize="CPM", extend=200, chroms="chr1")
# -> 'reads.cpm.bw'
bam_to_bigwig("reads.bam", "x.bw", normalize="RPGC")
# -> ValueError: normalize="RPGC" needs effective_genome_size
```

---

## `genomeblocks.hichip`
{: .sec-navy }

HiChIP ligation pairs closer than about 1 kb are mostly undigested ChIP
fragments, so their 5′ read ends behave like ChIP-seq reads. This module does
in one process what the usual shell recipe does with awk, sort, bedtools and
a bedGraph converter: cis pairs within `max_dist`, both 5′ ends (stranded), a
BED6 for MACS3, ends extended to fragments, coverage, bigWig. Peak calling
stays with MACS3. Each distinct 5′ end is held once with its read count in
the column `n_reads`, and every writer weights or repeats the rows by that
count.

```python
from genomeblocks import hichip
```

| Function | Signature | Returns |
|---|---|---|
| `shortrange_ends` | `shortrange_ends(pairs, max_dist=1000, *, columns=None, genome=None)` | A stranded `Loci` in genome order: one 1-bp row `[pos - 1, pos)` per distinct 5′ end of the cis pairs with `|pos2 - pos1| <= max_dist`, with the int64 column `n_reads`. |
| `write_bed` | `write_bed(ends, path, *, count="n_reads")` | Writes a BED6 (`chrom start end . 0 strand`), each row repeated `count` times (MACS3 counts lines as reads); returns `path`. |
| `fragments` | `fragments(ends, extsize=147, chrom_sizes=None)` | Each row extended `extsize` bp in its read direction (`-` rows leftwards), clipped at 0 and, with `chrom_sizes`, at the chromosome end; columns carried. |
| `coverage` | `coverage(L, *, count="n_reads")` | A generator of `(chrom, starts, ends, depth)` per chromosome: the runs with depth > 0, touching runs of equal depth merged (the records of `bedtools genomecov -bg`). |
| `to_bigwig` | `to_bigwig(L, path, chrom_sizes, *, count="n_reads")` | The coverage of `L` as a bigWig; returns `path`. |
| `to_bedgraph` | `to_bedgraph(L, path, *, count="n_reads")` | The coverage as bedGraph; returns `path`. |
| `macs3` | `macs3(bed, name, outdir, *, gsize="hs", extsize=147, q=0.01, exe="macs3")` | Runs `macs3 callpeak -f BED --nomodel --keep-dup all`; returns the narrowPeak path. |
| `shortrange_track` | `shortrange_track(pairs, out_prefix, chrom_sizes, *, max_dist=1000, extsize=147, genome=None)` | The recipe without peak calling: `{"ends": Loci, "bed": path, "bigwig": path}`. |

`pairs` is a HiC-Pro `allValidPairs` file (plain or `.gz`); `#` lines are
skipped and the file is read with polars. `columns` maps `chr1`, `pos1`,
`strand1`, `chr2`, `pos2` and `strand2` to 0-based column numbers for other
layouts (4DN `.pairs`: `{"chr1": 1, "pos1": 2, "chr2": 3, "pos2": 4,
"strand1": 5, "strand2": 6}`). A strand other than `-` reads as `+`.
`chrom_sizes` is a dict, a `.chrom.sizes` path or a `Genome` with sizes. `L`
and `ends` are `Loci`. `count` names the column that weights each row;
`count=None` counts each row once, and a missing column raises `KeyError`.
A malformed row raises `ValueError` naming the file; `macs3` raises
`RuntimeError` when the executable is missing or MACS3 fails.

```python
ends = hichip.shortrange_ends("hichip.allValidPairs", 1000)
ends
# -> Loci(n=40, chroms=1, sorted, cols=[n_reads])
ends.head(3).to_pandas()
# ->   chrom  start  end strand  n_reads
#    0  chr1     99  100      +        1
#    1  chr1    109  110      +        1
#    2  chr1    119  120      +        1
int(ends["n_reads"].sum())
# -> 40
hichip.write_bed(ends, "ends.bed")
# -> 'ends.bed'
frags = hichip.fragments(ends, 147, {"chr1": 20_000, "chr2": 8_000})
int(frags.lengths.max())
# -> 147
chrom, starts, stops, depth = next(hichip.coverage(frags))
chrom, starts[:3], stops[:3], depth[:3]
# -> ('chr1', array([ 99, 109, 119]), array([109, 119, 129]), array([1, 2, 3]))
hichip.to_bigwig(frags, "cov.bw", "genome.chrom.sizes")
# -> 'cov.bw'
hichip.to_bedgraph(frags, "cov.bedGraph")
# -> 'cov.bedGraph'
out = hichip.shortrange_track("hichip.allValidPairs", "sample", {"chr1": 20_000, "chr2": 8_000})
out["bed"], out["bigwig"]
# -> ('sample_shortrange_ends.bed', 'sample_shortrange.bw')
hichip.macs3(out["bed"], "sample", "macs_out", exe="macs3-not-installed")
# -> RuntimeError: 'macs3-not-installed' not found on PATH: pip install macs3 (or conda install -c bioconda macs3), or pass exe=/path/to/macs3
```

The file holds 20 cis pairs 500 bp apart, one trans pair and one cis pair
8,900 bp apart; the 20 short pairs give the 40 ends.

---

## `genomeblocks.motifs_draw`
{: .sec-purple }

Sequence logos (logomaker) and the clustering dendrogram (scipy) of the
motif archetypes. matplotlib, logomaker and scipy are imported inside each
function; logos need `logomaker` (`pip install genomeblocks[viz]`). Each
function draws into the axes given as `ax`, or creates a figure, and returns
the axes it drew on.

| Function | Returns | One line |
|---|---|---|
| `plot_archetype(pfm, ax=None, ...)` | `Axes` | One `(4, W)` probability matrix as an information-content logo (bits). |
| `plot_archetypes(archetypes, ...)` | list of `Axes` | A grid of logos, one per archetype. |
| `plot_cluster_members(archetype_pfm, member_pwms, member_names, ...)` | list of `Axes` | The archetype first, then each member (QC). |
| `plot_dendrogram(Z, names=None, ...)` | `Axes` | The clustering tree of `cluster_motifs`, with the cutoff line. |

```python
from genomeblocks import motifs_draw as md

md.plot_archetype(pfm, ax=None, *, title=None, alphabet="ACGT", colors=None, show_xticks=True, ylim=(0, 2)) -> Axes
md.plot_archetypes(archetypes, *, members=None, sort_by_size=True, ncols=4, figsize_per=(2.8, 1.3),
                   ax=None, colors=None) -> list[Axes]
md.plot_cluster_members(archetype_pfm, member_pwms, member_names, *, archetype_title="ARCHETYPE", ncols=3,
                        figsize_per=(2.8, 1.3), ax=None, colors=None) -> list[Axes]
md.plot_dendrogram(Z, names=None, *, cutoff=None, ax=None, color_threshold=None, cutoff_color="red",
                   above_threshold_color="C0", leaf_font_size=6, no_labels=False) -> Axes
```

The letter heights a logo draws are
[`motifs.logo_heights(pfm)`]({{ '/api/motifs/' | relative_url }}): a
`(W, 4)` table in bits, one row per motif column. `archetypes` is the
`{name: pfm}` dict of
[`build_archetypes`]({{ '/api/motifs/' | relative_url }}); with `members=`
(its `{name: [motif names]}` dict) each title carries the cluster size and
the grid is sorted by it. `colors` is logomaker's `color_scheme` (a scheme
name or `{letter: colour}`). `plot_archetypes` and `plot_cluster_members`
raise `ValueError` when `ax` holds fewer axes than logos. `plot_dendrogram`
takes the linkage matrix `Z` of `cluster_motifs` or `build_archetypes` and
draws a dashed line at `cutoff`, labelled `cutoff=<value>`.

```python
from genomeblocks import motifs as gm
from genomeblocks import motifs_draw as md

res = gm.build_archetypes("motifs.jaspar", cutoff=0.5, min_overlap=3, workers=1, verbose=False)
pfm = res["archetypes"]["ARCH_01"]
gm.logo_heights(pfm).round(2).head(3)
# ->       A     C     G    T
#    0  1.96  0.00  0.00  0.0
#    1  0.00  1.96  0.00  0.0
#    2  0.00  0.00  1.96  0.0
ax = md.plot_archetype(pfm, title="ARCH_01")
axes = md.plot_archetypes(res["archetypes"], members=res["members"], ncols=2)
[a.get_title() for a in axes]
# -> ['ARCH_01  (n=1)', 'ARCH_02  (n=1)']
one = gm.archetype_from_names("motifs.jaspar", ["M1", "M2"], min_overlap=3, verbose=False)
axes = md.plot_cluster_members(one["archetype"], one["pwms"], one["members"], archetype_title="M1+M2")
ax = md.plot_dendrogram(res["Z"], res["names"], cutoff=0.5)
ax.get_ylabel()
# -> 'SW distance'
```

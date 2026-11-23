---
title: Signal
parent: Design
layout: default
nav_order: 3
---

# Signal
{: .no_toc }

`signal()` reads bigWig tracks into one dense array, the *signal cube*, with
one row per interval, one plane per track and one column per bin. Heatmaps,
profiles, TMM normalisation and the converters to xarray / AnnData / pandas
all read that array. The files are read with pybigtools.
{: .fs-5 .fw-300 }

1. TOC
{:toc}

## One row per interval, one read per window
{: .sec-green }

<figure class="gb-fig"><div class="gb-fig-body">
{% include diagrams/signal-cube.svg %}
</div><figcaption>
<strong>The cube is filled row by row.</strong> Each interval becomes a window around its centre (± <code>flank</code>), or its full span with <code>span=True</code>. The window is split into <code>n_bins</code>, and the bigWig handle returns all <code>n_bins</code> summaries for it. Those values go straight into <code>cube[i, t, :]</code>, reversed for a row on the <code>-</code> strand.
</figcaption></figure>

```python
import genomeblocks as gb

cre = gb.Loci.make("peaks.bed")
S = cre.signal(["signal.bw", "signal2.bw"], n_bins=10, flank=500)
# -> [INFO] Extracting 2 bigwigs for 7 loci into 10 bins (span=False, agg='mean', workers=1).
# -> UserWarning: rows on chromosomes a bigWig lacks stay 0: 2 on track 0 (chr2)
S.shape, S.dtype
# -> ((7, 2, 10), dtype('float32'))
```

- **Inputs.** `loci` is a `Loci`; `bigwigs` is one path, a list, a
  `{name: path}` dict (tracks in its order), or open pybigtools readers. Row
  `i` of the cube is row `i` of the loci.
- **Chromosomes the file lacks** keep zeros, and one warning gives the count:
  the two `chr2` rows above are 0 in the first track, which has no `chr2`,
  and non-zero in the second.
- **Edges.** A window that runs off a chromosome end is not clipped before
  binning: the bins cover the full window and the bases outside have no
  data, so edge bins keep the signal they do have and the centre bin stays
  the centre bin for every row.
- **Statistics.** `mean`, `min`, `max`, `sum`, `std` (population) and
  `coverage` (the fraction of a bin's bases with data) are all taken over
  the bases of the bin that have data; a bin with no data is 0.
- **Strand.** A row on the `-` strand is read 5′ → 3′, so its bins are
  reversed, as deepTools `computeMatrix` does. There is no flag for this.
- **Memory guard.** `signal()` refuses a cube larger than half the available
  RAM instead of swapping; read big jobs in chunks of rows.

## One reader, one bin rule
{: .sec-green }

Every track is wrapped in one small bigWig handle (`PyBigToolsHandle`, over
pybigtools) with `chroms()`, `stats_array(chrom, start, end, *, n_bins=,
stat=, missing=)`, `values(chrom, start, end)` and `close()`. The extraction
loop only knows that interface. A path is opened and closed by the call; an
open reader you pass is wrapped and left open.

Bin `b` of a window of `n` bases starting at `start` covers
`[start + floor(n·b/n_bins), start + floor(n·(b+1)/n_bins))`. Two paths
produce it:

- When the window lies inside the chromosome and `n_bins` divides `n`, one
  pybigtools call bins it (`values(..., bins=n_bins, summary=..., exact=True)`)
  for `mean`, `min`, `max`, `sum` and `coverage`.
- Every other window, and every `std` window, is read per base (NaN where
  there is no data) and binned by the rule in numpy. pybigtools computes its
  bin edges in floating point, so on a window that `n_bins` does not divide
  an edge can sit one base off the rule; and its `std` is not the population
  standard deviation. Both paths give the same numbers wherever both apply.

The per-base path, written out for one window that 7 bins do not divide:

```python
import numpy as np
import pybigtools

row = gb.Loci.from_records([("chr1", 1000, 1300)])
got = row.signal("signal.bw", span=True, n_bins=7, verbose=False)[0, 0]
v = pybigtools.open("signal.bw").values("chr1", 1000, 1300)          # NaN where there is no data
edges = (300 * np.arange(8)) // 7
want = [np.nanmean(v[a:b]) if np.isfinite(v[a:b]).any() else 0.0 for a, b in zip(edges[:-1], edges[1:])]
edges, np.allclose(got, want)
# -> (array([  0,  42,  85, 128, 171, 214, 257, 300]), True)
```

An open reader passed with `workers > 1` raises: a handle cannot cross a
process boundary, so the call asks for paths instead of reopening the file
behind your back.

```python
h = pybigtools.open("signal.bw")
cre.signal([h], n_bins=10, flank=500, workers=2, verbose=False)
# -> ValueError: workers > 1 needs bigWig paths (open handles cannot be shared between processes); pass the file paths, or workers=1.
```

## Parallel extraction
{: .sec-green }

<figure class="gb-fig"><div class="gb-fig-body">
{% include diagrams/signal-parallel.svg %}
</div><figcaption>
<strong>Processes, shared memory, no pickling of results.</strong> With <code>workers &gt; 1</code> the cube is allocated in <code>SharedMemory</code>. The work is split into (track range × locus range) slabs, and each worker process attaches to the cube and opens its own bigWig handles. It writes its slab in place, and the main process copies the finished cube out once.
</figcaption></figure>

Processes rather than threads: the compiled reader serialises concurrent
calls from Python threads, so threads do not scale. `workers=1` (the
default) is a single pass in the calling process, in chunks of 512 rows,
which is fastest for typical heatmap sizes and needs no `__main__` guard.
`workers=n` runs `n` processes, capped at the core count and at the
available work (one unit per track and per 1,000 rows). `workers=None` uses
half the cores. The cube does not depend on `workers`.

```python
L = gb.Loci.tile_genome({"chr1": 20_000, "chr2": 8_000}, 500)
a = L.signal(["signal.bw", "signal2.bw"], n_bins=8, flank=400, verbose=False)
# -> UserWarning: rows on chromosomes a bigWig lacks stay 0: 16 on track 0 (chr2)
b = L.signal(["signal.bw", "signal2.bw"], n_bins=8, flank=400, workers=2, verbose=False)
# -> UserWarning: rows on chromosomes a bigWig lacks stay 0: 16 on track 0 (chr2)
a.shape, bool((a == b).all())
# -> ((56, 2, 8), True)
```

## After extraction
{: .sec-green }

- **`genomeblocks.signal.tmm(cube)`** scales tracks by edgeR's
  trimmed-mean-of-M-values factors computed on the per-row means, then to
  counts per million, so tracks of different depth become comparable. A
  track with no signal anywhere takes no part in the factors and stays 0,
  with a warning; a cube with no signal at all is an error.
- **Converters** (`genomeblocks.interop`): `cube_to_xarray(S, L, tracks,
  flank=)` labels the three axes with region names, chromosome / start / end
  and bin centres in bp; `cube_to_anndata` puts tracks in `obs`, loci in `var`
  and per-track profiles in `varm`; `cube_to_pandas` gives a region × (track,
  bin) frame.
- **Numbers before pictures.** `genomeblocks.signal.profiles` (the mean
  profile per block and track) and `order_rows` (the row order of each
  heatmap block) are the numbers the figures draw, with no matplotlib.
- **Drawing** lives in `signal_draw`, so extraction never imports matplotlib.
  `plot_heatmap(loci, S, groups=...)`, `plot_profiles` and `compare_heatmap`
  take groups as a plain `{name: rows}` dict where `rows` is a `Loci`
  (matched by coordinates), a boolean mask, or row numbers. They draw into
  the axes given as `ax`, or a new figure, and return the axes they drew on.

```python
from genomeblocks.interop import cube_to_xarray
xa = cube_to_xarray(S, cre, ["ATAC", "H3K27ac"], flank=500)
xa.dims, xa.shape, xa.coords["bin"].values[:3]
# -> (('region', 'track', 'bin'), (7, 2, 10), array([-450., -350., -250.]))

from genomeblocks import signal_draw as sd
axes = sd.plot_heatmap(cre, S, groups={"chr1": cre.chroms == "chr1", "chr2": cre.tail(2)},
                       samples=["ATAC", "H3K27ac"])
axes.shape
# -> (3, 2)
```

## Costs
{: .sec-green }

- **Per window and track:** one pybigtools call that returns `n_bins`
  floats when `n_bins` divides the window inside the chromosome; the Python
  loop costs the call overhead only.
- **Edges, other bin counts and `std`:** one per-base read plus a numpy
  reduction over the window: 62 to 176 µs per window against 13 to 30 µs for
  the native call, measured on real bigWigs. Only windows that take this
  path pay it.
- **Workers:** each process opens its own handles; the cube crosses no pipe.
- **Memory:** `n_loci × n_tracks × n_bins × 4` bytes (`float32`), checked
  before the first read.

Measured numbers are on the [Benchmarks]({{ '/benchmarks/' | relative_url }}) page.

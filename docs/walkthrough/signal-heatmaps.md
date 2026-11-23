---
title: "2. Signal heatmaps"
parent: "Example: AR & FOXA1"
layout: default
nav_order: 2
---

# Signal heatmaps
{: .no_toc }

Turning bigWig coverage into a region x track x bin **signal cube**, averaging
replicates, and drawing grouped heatmaps of AR+F vs AR−F.
{: .fs-5 .fw-300 }

## Table of contents
{: .no_toc .text-delta }

1. TOC
{:toc}

---

## Peaks vs signal

Peaks (last page) are discrete calls: *where* a factor binds. **bigWig** files
hold the continuous read coverage genome-wide: *how strong* the signal is at
every base. Heatmaps and browser tracks are built from bigWigs.

## The signal cube

`genomeblocks.signal.signal()` (also `Loci.signal`) extracts binned coverage
for a set of loci across a list of bigWigs:

```python
import numpy as np

regions = ARpF + ARmF                       # rows: AR+F peaks then AR-F peaks
bw_order = ["ATAC_0h_r1", "ATAC_0h_r2", "ATAC_4h_r1", "ATAC_4h_r2",
            "AR_0h", "AR_4h", "FOXA1_0h", "FOXA1_4h"]
bigwigs = [BW[k] for k in bw_order]

S = regions.signal(bigwigs, n_bins=200, flank=2000, workers=4)
```

```
[INFO] Extracting 8 bigwigs for 3027 loci into 200 bins (span=False, agg='mean', workers=4).
```

`ARpF` and `ARmF` share no interval, so `ARpF + ARmF` holds all 3,027 rows:
the AR+F rows first, then the AR−F rows. The return value `S` is a new
float32 NumPy array of shape **`(n_loci, n_tracks, n_bins)`**, here
`(3027, 8, 200)`:

- **`n_loci`**: one row per row of `regions`, in its order.
- **`n_tracks`**: one slab per bigWig, in the order you passed them (a
  `{name: path}` dict works too, tracks in its order).
- **`n_bins`**: each window is split into `n_bins` bins.

Key arguments:

| arg | meaning |
|---|---|
| `n_bins=200` | bins per region (heatmap column resolution) |
| `flank=2000` | the window is the locus **centre ± `flank`** bp (`span=True` bins the whole interval instead) |
| `agg="mean"` | the statistic per bin: `mean`, `min`, `max`, `sum`, `std` or `coverage` |
| `workers=4` | that many processes write into one shared-memory cube (bigWig paths only); the default `1` reads in the calling process, and the result does not depend on it |

Bin `b` of a window of `n` bases covers
`[start + floor(n·b/n_bins), start + floor(n·(b+1)/n_bins))`, and every
statistic is exact at the base level. Here each window is 4,000 bp, so every
bin covers 20 bases. A bin's mean is taken over its bases that have data, and a
bin with no data reads 0, so the cube holds no `NaN` and needs no cleaning
before averaging. Rows on the `-` strand are read 5′ to 3′ (bin 0 is the
window's right end); ChIP-Atlas peaks carry no strand (`.`), so every row here
reads left to right.

## Grouping replicates by averaging columns

The two ATAC replicates are two adjacent track slabs. Averaging them is a
mean over the track axis, the same averaging the browser applies to a list of
bigWigs. We collapse 8 tracks into 6 conditions:

```python
S6 = np.stack([
    S[:, [0, 1], :].mean(1),   # ATAC 0h  (rep1 + rep2)
    S[:, [2, 3], :].mean(1),   # ATAC 4h  (rep1 + rep2)
    S[:, 4, :], S[:, 5, :],    # AR 0h, AR 4h
    S[:, 6, :], S[:, 7, :],    # FOXA1 0h, FOXA1 4h
], axis=1)
samples = ["ATAC 0h", "ATAC 4h", "AR 0h", "AR 4h", "FOXA1 0h", "FOXA1 4h"]
```

`S[:, [0, 1], :].mean(1)` averages the two ATAC 0 h slabs over axis 1, leaving
`(n_loci, n_bins)`; `np.stack(..., axis=1)` reassembles the six condition slabs
into a `(3027, 6, 200)` cube.

## Drawing the heatmap

`plot_heatmap` (in `genomeblocks.signal_draw`, also `Loci.plot_heatmap`) draws
one heatmap column per track, optionally split into row groups:

```python
from genomeblocks.signal_draw import plot_heatmap

vmax = float(np.percentile(S6, 99))         # robust colour cap: 9.95 here
axes = plot_heatmap(regions, S6,
                    groups={"AR+F": ARpF, "AR-F": ARmF},
                    sets=["AR+F", "AR-F"],
                    samples=samples,
                    vmax=vmax, ymax=vmax,
                    height=2000)                # the flank used above: ticks read -2kb / +2kb
```

![Heatmaps of AR+F and AR-F peaks across six conditions]({{ '/assets/images/ar_foxa1/ar_foxa1_lncap_14_3.png' | relative_url }})

How the arguments shape the figure:

- **`groups`**: a dict `{name: rows}`. Each group becomes a block of rows. A
  group is a `Loci` (rows of `regions` with the same chromosome, start and
  end), a boolean mask over `regions`, or row numbers, so
  `{"AR+F": np.arange(len(ARpF)), "AR-F": np.arange(len(ARpF), len(regions))}`
  draws the same figure.
- **`sets`**: the order (top to bottom) the groups are drawn in.
- **`samples`**: column titles, one per track in `S6`.
- **`vmax` / `ymax`**: colour-scale cap and profile y-max (a scalar, or one per
  track). Using the 99th percentile keeps a few hot bins from washing out the
  rest; without `vmax`, each track is capped at its own 98th percentile.
- Rows are sorted by their mean within each block (`sort="group"`, the default).

`plot_heatmap` returns the 2-D array of `Axes` it drew on: row 0 holds the mean
profiles, then one row per block, one column per track. Pass `ax=` (an array of
that shape) to draw into a figure of your own. `genomeblocks.signal.profiles`
and `genomeblocks.signal.order_rows` return the numbers behind the profile lines
and the row order as tables.

{: .tip }
> To make tracks comparable across libraries of different depth, TMM-normalise
> the cube before grouping: `from genomeblocks import signal`, then
> `S = signal.tmm(S)`. The notebook draws the raw coverage. To slice the cube
> with labelled axes, `genomeblocks.interop.cube_to_xarray(S6, regions, samples, flank=2000)`
> returns it as an xarray `DataArray`.

## Reading the result

Rows are AR peaks, split into the FOXA1-dependent (AR+F) and FOXA1-independent
(AR−F) blocks; columns are the six conditions. The contrasts to read:

- **ATAC 0 h vs 4 h**: is the site already open before androgen, or does it open
  on stimulation? FOXA1-pioneered (AR+F) sites tend to be pre-accessible.
- **AR 0 h vs 4 h**: the DHT-induced AR gain that defines the cistrome.
- **FOXA1 0 h vs 4 h**: by construction, strong in AR+F and weak in AR−F.

Next: **[Genomic annotation →]({{ '/walkthrough/annotation/' | relative_url }})**

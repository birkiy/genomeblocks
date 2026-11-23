---
title: Signal
parent: User Guide
layout: default
nav_order: 5
---

# Signal
{: .no_toc }

bigWig signal over a set of loci as one `(rows × tracks × bins)` cube, TMM
normalization, heatmaps and profiles of that cube, bigWigs written from
tables and BAM files, and ROSE-style super-enhancers. bigWigs are read with
[pybigtools](https://github.com/jackh726/bigtools) (see
[Credits]({{ '/credits/#pybigtools' | relative_url }})).
{: .fs-5 .fw-300 }

## Table of contents
{: .no_toc .text-delta }

1. TOC
{:toc}

---

## `loci.signal()` — pull a `(rows × tracks × bins)` cube
{: .sec-green }

```python
import numpy as np
import genomeblocks as gb

cre = gb.Loci.make("cre.bed", keep=True)                 # keep the name and score columns
S = cre.signal(["atac.bw", "h3k27ac.bw"], n_bins=200, flank=3_000)
# -> [INFO] Extracting 2 bigwigs for 7 loci into 200 bins (span=False, agg='mean', workers=1).
# -> UserWarning: rows on chromosomes a bigWig lacks stay 0: 2 on track 0 (chr2)
S.shape, S.dtype
# -> ((7, 2, 200), dtype('float32'))
```

Row *i* of the cube is row *i* of the loci, so it lines up with every other
table built from them (vertex columns of an
[Architecture]({{ '/guide/architecture/' | relative_url }}), motif matrices,
annotations). The result is a plain `numpy.ndarray`. The warning says that
the two rows on `chr2` read 0 in the first track, whose file has no `chr2`.

<figure class="gb-fig"><div class="gb-fig-body">
{% include diagrams/signal-cube.svg %}
</div><figcaption>
<strong>One row of the cube per locus, one grid per track.</strong> Each row becomes the window centre ± <code>flank</code> (or the interval itself with <code>span=True</code>); the bigWig handle returns its <code>n_bins</code> summaries for the window, and they land in <code>cube[i, t, :]</code>. Row <em>i</em> is still locus <em>i</em>, so a mask over the loci selects the same rows of the cube, and the tracks keep the order you passed.
</figcaption></figure>

| arg | default | meaning |
|---|---|---|
| `bigwigs` | | one track or several: bigWig paths, open pybigtools readers, or a `{name: path}` dict (tracks in its order) |
| `n_bins` | 200 | bins per row |
| `flank` | 3000 | bp on each side of the row's centre (ignored with `span=True`) |
| `span` | `False` | bin the whole interval instead of centre ± flank |
| `agg` | `'mean'` | per-bin statistic: `mean`, `min`, `max`, `sum`, `std`, `coverage` |
| `dtype` | `float32` | cube dtype |
| `workers` | 1 | 1 = in this process; > 1 = that many processes; `None` = half the cores |
| `progress` | `None` | `True` for a progress bar, or a `callable(done, total)` |
| `verbose` | `True` | print the `[INFO]` line |

The function form takes a `Loci` too; a frame or a path raises `TypeError`
naming the constructors:

```python
from genomeblocks.signal import signal
S = signal(cre, {"ATAC": "atac.bw", "H3K27ac": "h3k27ac.bw"}, n_bins=100, flank=1_000, verbose=False)
signal(cre.to_pandas(), "atac.bw")
# -> TypeError: loci must be a Loci, not DataFrame: build one with Loci.make, Loci.from_frame or Loci.from_records
```

### Inputs: paths, handles, dicts

Paths and open pybigtools readers mix freely in one call. The call opens and
closes the paths; a reader you pass stays open:

```python
import pybigtools
h = pybigtools.open("atac.bw")
S = cre.signal([h, "h3k27ac.bw"], n_bins=50, flank=1_000, verbose=False)
S.shape
# -> (7, 2, 50)
```

### Windows, chromosome edges, missing chromosomes

With `span=False` the window of a row is `centre - flank` to `centre + flank`,
where `centre = (start + end) // 2`. With `span=True` it is the row itself.
Windows are not clipped. A window that leaves the chromosome is binned over
its full width: the bases outside have no data, and a bin with no data reads
0. A row on a chromosome the file lacks stays 0 for that track.

```python
edges = gb.Loci.from_records([("chr1", 20, 80), ("chr1", 19_950, 20_000), ("chr3", 10, 20)])
edges.signal("atac.bw", n_bins=5, flank=100, verbose=False)[:, 0].round(2)
# -> UserWarning: rows on chromosomes a bigWig lacks stay 0: 1 on track 0 (chr3)
# -> array([[0.  , 6.73, 6.73, 3.43, 3.43],
# ->        [0.  , 0.  , 0.  , 0.  , 0.  ],
# ->        [0.  , 0.  , 0.  , 0.  , 0.  ]], dtype=float32)
```

The first window starts 50 bases before the chromosome; its first bin lies
wholly outside and reads 0. The second window, `[19,875, 20,075)`, lies past
the last record of `atac.bw` on `chr1`, which ends at 19,850. `chr3` is not in
the file.

### Strand

Rows on the `-` strand are read 5′ → 3′: their bins are reversed, so bin 0 is
the right end of the window, as in deepTools `computeMatrix`. A heatmap of
promoters then runs upstream to downstream for every gene. Rows on `+` and
unstranded rows read left to right.

```python
both = gb.Loci.from_records([("chr1", 1000, 1300, "+"), ("chr1", 1000, 1300, "-")])
both.signal("atac.bw", span=True, n_bins=3, verbose=False)[:, 0].round(3)
# -> array([[8.343, 1.025, 8.717],
# ->        [8.717, 1.025, 8.343]], dtype=float32)
```

### Aggregators

`mean`, `min`, `max`, `sum`, `std` (population) and `coverage` (the fraction
of the bin's bases that have data). Each is taken over the bases of the bin
that have data, so a bin half covered by a value of 4 has a mean of 4, not 2.
A bin without data is 0. Anything else raises before a file is opened:

```python
cre.signal("atac.bw", n_bins=4, flank=100, agg="median", verbose=False)
# -> ValueError: agg must be one of mean, min, max, sum, std, coverage, got 'median'
```

---

## The binning rule
{: .sec-green }

Every statistic is base-exact; zoom levels are never read. Bin `b` of a
window of `n` bases covers `[start + floor(n·b/n_bins), start +
floor(n·(b+1)/n_bins))`, so when `n_bins` does not divide `n` the bins differ
in width by one base at most. pybigtools bins a window in one call when
`n_bins` divides its length; any other window is read per base and binned by
the same rule in numpy.

<figure class="gb-fig"><div class="gb-fig-body">
{% include diagrams/signal-bins-rule.svg %}
</div><figcaption>
<strong>One binning rule.</strong> A 10-base window with <code>n_bins = 4</code> has edges <code>floor(10·b/4) = 0, 2, 5, 7, 10</code>, so the bins are 2, 3, 2 and 3 bases wide and the per-bin means are 2, 3.33, 4 and 4.67. A window that hangs off the start of the chromosome keeps the same edge rule; its first bin lies entirely before base 0, has no data, and reads 0. pybigtools reads a window in one binned call when the window lies inside the chromosome and <code>n_bins</code> divides its length, and base by base otherwise (both windows here); the two paths give the same numbers.
</figcaption></figure>

A bigWig that holds the values 1 to 10 on the bases 0 to 9 shows the rule.
The second window, `[-3, 7)`, starts three bases before the chromosome: its
bin `[-1, 2)` averages the two bases it has data for.

```python
ramp = gb.Loci.tile_genome({"chr1": 10}, 1)                  # ten 1-bp rows
ramp.to_bigwig("ramp.bw", np.arange(1.0, 11.0), chrom_sizes={"chr1": 10})
# -> 'ramp.bw'
gb.Loci.from_records([("chr1", 0, 10)]).signal("ramp.bw", span=True, n_bins=4, verbose=False)[0, 0]
# -> array([1.5, 4. , 6.5, 9. ], dtype=float32)
gb.Loci.from_records([("chr1", 2, 3)]).signal("ramp.bw", flank=5, n_bins=4, verbose=False)[0, 0]
# -> array([0. , 1.5, 3.5, 6. ], dtype=float32)
```

---

## Execution model and sizing
{: .sec-green }

- **`workers=1` (default) runs in the calling process**: one read per row
  and track, which is the fastest choice for typical heatmap-sized jobs, and
  needs no `if __name__ == "__main__"` guard.
- **`workers > 1` uses processes, not threads.** Children write into one
  shared-memory cube; work is split by (track range, row range) and each
  child opens its own handles. This needs **paths**: open handles cannot
  cross a process boundary, so an open handle with `workers > 1` raises,
  whatever the size of the job:

```python
tiles = gb.Loci.tile_genome("genome.chrom.sizes", 500)
S_tiles = tiles.signal(["atac.bw", "h3k27ac.bw"], n_bins=8, flank=400, workers=2, verbose=False)
# -> UserWarning: rows on chromosomes a bigWig lacks stay 0: 16 on track 0 (chr2)
np.array_equal(S_tiles, tiles.signal(["atac.bw", "h3k27ac.bw"], n_bins=8, flank=400, verbose=False))
# -> True
cre.signal([pybigtools.open("atac.bw")], n_bins=8, workers=2, verbose=False)
# -> ValueError: workers > 1 needs bigWig paths (open handles cannot be shared between processes); pass the file paths, or workers=1.
```

<figure class="gb-fig"><div class="gb-fig-body">
{% include diagrams/signal-parallel.svg %}
</div><figcaption>
<strong>Workers fill one shared cube in place.</strong> With <code>workers &gt; 1</code> the cube lives in shared memory; each process opens its own handles for its slab of tracks and loci and writes straight into it, so nothing is copied back through pipes. That is why the call needs file paths rather than open handles, and why the cube is identical to the one <code>workers=1</code> produces.
</figcaption></figure>

- `workers` is capped at `min(workers, n_tracks · ⌈n_loci / 1000⌉, cpu_count)`,
  so a small job runs in fewer processes than asked. `workers=None` asks for
  half the cores.
- The cube takes `n_loci × n_tracks × n_bins × itemsize` bytes. A cube over
  half of the available RAM is refused before anything is read:

```python
cre.signal("atac.bw", n_bins=10**12)
# -> MemoryError: The signal cube needs ~28000.0 GB, over half of the available RAM; extract in chunks of rows (signal(L.take(rows), ...)).
```

Read in chunks of rows (`cre[a:b].signal(...)`) and stream to disk when you
need more.

---

## The cube and its converters
{: .sec-green }

The cube is a numpy array; `genomeblocks.interop` labels it with the loci:

```python
from genomeblocks.interop import cube_to_xarray, cube_to_anndata, cube_to_pandas

S = cre.signal(["atac.bw", "h3k27ac.bw"], n_bins=20, flank=500, verbose=False)
da = cube_to_xarray(S, cre, ["ATAC", "H3K27ac"], flank=500)
da.dims, da.shape
# -> (('region', 'track', 'bin'), (7, 2, 20))
da.coords["bin"].values[:3], da.coords["region"].values[:2]
# -> (array([-475., -425., -375.]), array(['chr1:900-1100', 'chr1:1900-2100'], dtype=object))

ad = cube_to_anndata(S, cre, ["ATAC", "H3K27ac"])        # obs = tracks, var = loci
ad
# -> AnnData object with n_obs × n_vars = 2 × 7
# ->     var: 'chrom', 'start', 'end', 'strand', 'name', 'score'
# ->     varm: 'bins:ATAC', 'bins:H3K27ac'
# ->     layers: None

df = cube_to_pandas(S, cre, ["ATAC", "H3K27ac"])         # (track, bin) columns, indexed by region name
df.shape
# -> (7, 40)
```

`cube_to_anndata` puts the per-row aggregate over bins (`agg='mean'`, `'sum'`
or `'max'`) in `X` and keeps each track's full profile in `varm['bins:<track>']`.
With a single bin, `cube_to_pandas` gives one column per track: the "signal
per region" table. With `span=True` and `n_bins=1` over
`Loci.tile_genome(...)` the same call gives a genome-wide bin table.

```python
cube_to_pandas(cre.signal("atac.bw", n_bins=1, span=True, verbose=False), cre, ["ATAC"])
# ->                       ATAC
#    region
#    chr1:900-1100     8.879168
#    chr1:1900-2100    3.029531
#    chr1:4900-5100    8.288841
#    chr1:9950-10050   5.319891
#    chr1:10900-11100  7.058707
#    chr2:500-600      0.000000
#    chr2:5000-5100    0.000000
```

---

## The numbers behind the figures
{: .sec-green }

Every figure below has a numeric twin in `genomeblocks.signal`, so the
curves and the row order can be saved, tested or drawn with another library.
`profiles` gives the mean profile of each block of rows and each track; it is
what `plot_profiles` and the profile row of `plot_heatmap` draw. `order_rows`
gives the rows of each block from top to bottom as `plot_heatmap` draws them.

```python
from genomeblocks.signal import profiles, order_rows

groups = {"chr1": cre.chroms == "chr1", "chr2": cre.chroms == "chr2"}
P = profiles(cre, S, groups=groups, samples=["ATAC", "H3K27ac"])
P.groupby(["group", "track"])["mean"].max()
# -> group  track
#    chr1   ATAC       5.568432
#           H3K27ac    4.925160
#    chr2   ATAC       0.000000
#           H3K27ac    2.000000
#    Name: mean, dtype: float64
order_rows(cre, S, groups=groups)
# -> {'chr1': array([3, 2, 0, 4, 1]), 'chr2': array([6, 5])}
```

---

## TMM normalization
{: .sec-green }

```python
from genomeblocks.signal import tmm
N = tmm(S)
```

Per-track TMM factors (Robinson & Oshlack 2010, edgeR's rule) computed on the
per-row means, then library-size scaling to counts per million, so tracks
become comparable. The algorithm is part of genomeblocks; there is no
external normalization dependency.

A track with no signal in any row takes no part in the factors, is left at
0, and is named in a warning; a cube with no signal at all raises:

```python
S_with_an_empty_track = S.copy(); S_with_an_empty_track[:, 1] = 0
float(tmm(S_with_an_empty_track)[:, 1].max())
# -> UserWarning: tmm: track(s) [1] have no signal and are left at 0
# -> 0.0
tmm(np.zeros((5, 2, 3)))
# -> ValueError: tmm: every track is empty (no signal in any region)
```

---

## Writing bigWigs
{: .sec-green }

Two writers, both through pybigtools:

| Call | Writes | The job of |
|---|---|---|
| `loci.to_bigwig(path, values)` / `genomeblocks.signal.write_bigwig(loci, path, values)` | one value per row: each row is an interval holding its value (bedGraph semantics) | `bedGraphToBigWig`, rtracklayer `export.bw` |
| `genomeblocks.bam.bam_to_bigwig(bam, path, ...)` | read coverage from an indexed BAM, per base or per bin, raw or normalised | deepTools `bamCoverage`, megadepth, `bedtools genomecov` + `bedGraphToBigWig` |

```python
from genomeblocks.signal import write_bigwig

cre["atac"] = S[:, 0, :].mean(axis=1)                  # any per-row number
cre.to_bigwig("cre_atac.bw", "atac", chrom_sizes="genome.chrom.sizes")
# -> 'cre_atac.bw'
write_bigwig(cre, "cre_score.bw", cre["score"], chrom_sizes="genome.chrom.sizes")
# -> 'cre_score.bw'
```

Rows go out in chromosome-name, then start order; a row whose value is NaN is
left out (no data there), and rows that overlap on a chromosome raise
`ValueError`, since a bigWig holds one value per base. The sizes come from
`chrom_sizes`, or from the table's `Genome` when it holds them.

```python
from genomeblocks.bam import bam_to_bigwig

bam_to_bigwig("chip.bam", "chip.bw")                   # per-base depth, the records of genomecov -bg
# -> 'chip.bw'
bam_to_bigwig("chip.bam", "chip.cpm.bw", bin_size=10, normalize="CPM",
              extend=200, ignore_duplicates=True)
# -> 'chip.cpm.bw'
bam_to_bigwig("atac.bam", "atac.rpgc.bw", extend="pairs", normalize="RPGC",
              effective_genome_size=2_913_022_398)
# -> 'atac.rpgc.bw'
```

`bin_size=1` writes the depth of every base, each read counted over its
aligned blocks (split at deletions and introns). A larger `bin_size` writes,
for each bin from the chromosome's start, the number of reads overlapping it,
a read counting once per bin: deepTools' value. The options map onto
`bamCoverage`'s:

| `bam_to_bigwig` | deepTools `bamCoverage` |
|---|---|
| `bin_size` | `--binSize` |
| `normalize` = `"CPM"`, `"RPKM"`, `"BPM"`, `"RPGC"` | `--normalizeUsing`, the same formulas |
| `effective_genome_size` | `--effectiveGenomeSize` |
| `extend=200` (each read to 200 bases along its strand) | `--extendReads 200` |
| `extend="pairs"` (proper pairs once, over the fragment) | `--extendReads` on paired-end data |
| `min_mapq`, `ignore_duplicates`, `exclude` | `--minMappingQuality`, `--ignoreDuplicates`, `--samFlagExclude` |
| `chroms`, `workers` | the chromosomes written, processes (`-p`) |
| `progress` | a progress bar or `callable(done, total)` over the chromosomes |

By default unmapped, secondary, failed-QC and supplementary reads are left
out; duplicates count unless `ignore_duplicates=True`. The reads counted for
the normalisations are the reads that pass these filters. The BAM needs an
index (`samtools index`); pysam reads it (`pip install genomeblocks[bam]`).

On the [Landscape]({{ '/benchmarks/landscape/' | relative_url }}) page's simulated ChIP BAM (10 M reads,
one core) the per-base track takes 39 s, megadepth 28 s and deepTools 45 min, with the same depth at
every base; at 50 bp bins it takes 33 s against deepTools' 203 s. Writing 10 M values takes 7.6 s
(rtracklayer 10 s, `bedGraphToBigWig` 17 s). `workers=` spreads the chromosomes over processes.

The depth of one window, without writing a file, is `genomeblocks.bam.coverage`
(`pileup_counts` splits it by base); the region is a string or a `Locus`:

```python
from genomeblocks import bam
bam.coverage("chip.bam", "chr1:100-160")[::10]
# -> array([1, 2, 2, 2, 1, 1])
```

---

## `plot_heatmap`
{: .sec-green }

A deepTools-style grid: one column per track, one block of rows per group,
and the mean profile of each group above. `cre.plot_heatmap(S, ...)` and
`genomeblocks.signal_draw.plot_heatmap(cre, S, ...)` are the same function.
It returns the 2-D array of axes it drew on; the figure is
`axes[0, 0].figure`.

```python
axes = cre.plot_heatmap(S, samples=["ATAC", "H3K27ac"], height=500)
axes[0, 0].figure.savefig("heatmap.pdf")
```

### Groups as Loci, masks or rows

`groups` is a `{name: rows}` dict. Each value may be a boolean mask over the
plotted loci, an array of row numbers, or a `Loci`, matched to the plotted
loci by chromosome, start and end:

```python
genes  = gb.Genes.make("genes.gtf")
prom   = genes.promoters(1_000)                           # TSS ± 1 kb
groups = {
    "promoter": cre[cre.overlap_any(prom)],               # a Loci
    "distal":   cre.difference(prom),                     # a Loci
    "top 3":    np.arange(3),                             # row numbers
    "chr2":     cre.chroms == "chr2",                     # a mask
}
axes = cre.plot_heatmap(S, groups=groups, sets=["promoter", "distal"],   # sets: block order
                        samples=["ATAC", "H3K27ac"], height=500)
axes.shape                                                # profiles + two blocks, two tracks
# -> (3, 2)
```

A group name in `sets` that is not in `groups` raises. Omit `groups` to plot
all rows as one block. An empty block draws nothing.

### Scales, colours, order

| arg | meaning |
|---|---|
| `samples` | column titles, one per track (a wrong count raises) |
| `vmax` | colour scale top: `None` (each track's 98th percentile, the default), a scalar, or one value per track |
| `ymax`, `ymin` | profile y-limits: scalar or one per track |
| `cmap` | colormap: a name, or one per track (`["Blues", "Reds"]`) |
| `colors` | `{group: colour}` for the profile lines (default tab10) |
| `height` | bp from the centre to the window edge, for the x tick labels (`-3.0kb`, `center`, `+3.0kb`) |
| `profile` | draw the mean profiles above the heatmaps (default `True`) |
| `sort` | `'group'` (by mean signal within each block, default), `'global'`, or `None` (input order) |
| `ylabel`, `dpi` | profile axis label (default `'CPM signal'`), figure dpi |
| `ax` | a 2-D array of axes to draw on, of shape (`profile` + blocks, tracks) |

```python
axes = cre.plot_heatmap(S, groups=groups, samples=["ATAC", "H3K27ac"],
                        cmap=["Blues", "Reds"], vmax=[8, 8], ymax=[8, 8], sort="global")
```

`plot_heatmap` draws any `(rows, columns, bins)` array aligned to the rows,
not only bigWig signal: give the column titles as `samples` and the profile
axis label as `ylabel`.

---

## `plot_profiles`
{: .sec-green }

The mean profile of one track per group, side by side; it returns one axes
per group:

```python
axes = cre.plot_profiles(S, groups=groups, track=1, ylim=5, height=500)
len(axes)
# -> 4
```

`track` picks the cube column (default 0); `ylim` fixes the y-axis (default:
the 99th percentile of each panel's curve). The y axis starts at 0.

---

## `compare_heatmap` — A-only / shared / B-only
{: .sec-green }

Compare two interval sets across several marks in one figure:

```python
from genomeblocks import signal_draw as sd

cre_mesc, cre_hesc = gb.Loci.make("cre_mesc.bed"), gb.Loci.make("cre_hesc.bed")
axes, union, S_u, groups = sd.compare_heatmap(
    a=cre_mesc, b=cre_hesc,                       # two Loci
    bigwigs=["ATAC_mESC.bw", "ATAC_hESC.bw", "H3K27ac_mESC.bw", "H3K27ac_hESC.bw"],
    a_name="mESC", b_name="hESC", common_name="shared",
    n_bins=200, flank=3_000,
    normalize=True,                               # tmm() before plotting
    samples={"ATAC": [0, 1], "H3K27ac": [2, 3]},  # average tracks 0 and 1 into one column
    cmap=["Blues", "Reds"], vmax=[10, 6],         # one per plotted column (after merging)
)
# -> [INFO] Extracting 4 bigwigs for 7 loci into 200 bins (span=False, agg='mean', workers=1).
# -> UserWarning: rows on chromosomes a bigWig lacks stay 0: 2 on track 0 (chr2); 2 on track 3 (chr2)
axes[0, 0].figure.savefig("compare.pdf")
{k: int(v.sum()) for k, v in groups.items()}
# -> {'mESC': 2, 'shared': 2, 'hESC': 3}
```

The cube is read for the **union** of the two sets in the order a-only,
shared, b-only, and `groups` maps each block name to a boolean mask over
`union`, in that order. `samples` may be a list of titles (no merging) or a
`{column: [track indices]}` dict that averages replicate tracks into one
column; per-column `cmap`, `vmax` and `ymax` lists then have one entry per
merged column. `sets` controls block order (default
`[a_name, common_name, b_name]`); `sort`, `cmap`, `vmax`, `ymax`, `colors`,
`profile` and `ax` are passed through to `plot_heatmap`. Extra reading
arguments go in `signal_kw` (`signal_kw={"workers": 4}`).

The function returns `(axes, union, S, groups)`. `S` is the cube that was
drawn: after TMM, and with the replicates averaged into one column per
`samples` key. Pass it back as `S=` to re-plot with other parameters
without reading the files again. A cube given this way is drawn as given,
without TMM, so give the merged column titles as a list:

```python
S_u.shape
# -> (7, 2, 200)
axes, *_ = sd.compare_heatmap(cre_mesc, cre_hesc, [], S=S_u, samples=["ATAC", "H3K27ac"],
                              a_name="mESC", b_name="hESC", common_name="shared", vmax=4, sort=None)
```

---

## Super-enhancers
{: .sec-green }

`call_se` does ROSE's job on a peak `Loci`: peaks closer than `stitch` bp are
stitched into regions, each region is scored by its summed signal (the mean
over the tracks), and the regions above the slope-1 knee of the ranked
scores are the super-enhancers. `exclude_tss=w` with `tss=` a `Genes` is
ROSE's `-t`: peaks that lie wholly inside a TSS ± `w` window are dropped
before stitching, and a stitched region that overlaps the TSS ± 50 bp windows
of more than two genes is replaced by its peaks. See
[`genomeblocks.se`]({{ '/api/signal/' | relative_url }}#genomeblocksse) for
the arguments.

```python
peaks = gb.Loci.make("cre.bed")
se = peaks.call_se("h3k27ac.bw", stitch=2_000, verbose=True)
# -> [INFO] 7 peaks, 0 dropped at TSSs → 5 stitched regions → 3 SEs (median 1,150 bp)
se.to_pandas()
# ->   chrom  start    end strand  n_peaks        score  rank
#    0  chr1    900   2100      .        2  3347.412795     2
#    1  chr1   4900   5100      .        1   505.116361     3
#    2  chr1   9950  11100      .        2  3764.602172     1
se_far = peaks.call_se("h3k27ac.bw", stitch=2_000, exclude_tss=500, tss=genes, verbose=True)
# -> [INFO] 7 peaks, 3 dropped at TSSs → 4 stitched regions → 3 SEs (median 100 bp)
se_far.to_pandas()
# ->   chrom  start    end strand  n_peaks       score  rank
#    0  chr1   4900   5100      .        1  505.116361     1
#    1  chr1   9950  10050      .        1  420.701599     2
#    2  chr2    500    600      .        1   40.000000     3
```

With `exclude_tss=500`, the three peaks that lie wholly inside a TSS ± 500 bp
window (around 1,000, 2,000 and 10,999) are dropped before stitching. The
four peaks left are more than 2 kb apart, so each is a region of its own.
`genes` is the `Genes` read in the `plot_heatmap` section above.

`call_se` reads the signal from bigWigs and has no control subtraction: ROSE's
`-c` option, which subtracts a control's reads from each region, has no
counterpart, so give the track you want ranked. Against ROSE itself on a public
H3K27ac ChIP-seq sample, the stitched regions are the same without TSS
exclusion; with it, a few differ where ROSE's code stores its TSS windows. The
scores follow ROSE's signal closely and differ mainly where ROSE leaves out the
bases covered by only one read. Both find the knee by the published slope-1
rule, by different methods, and on this sample `call_se` calls a few more
super-enhancers. The [Benchmarks]({{ '/benchmarks/' | relative_url }}#real-rose)
page gives the numbers and the cause of every difference.

---

## Example: histone marks around CRE centres
{: .sec-green }

```python
import genomeblocks as gb
from genomeblocks.signal import tmm

cre = gb.Loci.make("cre.bed")
marks = {"H3K4me1": "H3K4me1.bw", "H3K4me3": "H3K4me3.bw",
         "H3K27ac": "H3K27ac.bw", "H3K27me3": "H3K27me3.bw"}

S = tmm(cre.signal(marks, n_bins=200, flank=3_000))
genes = gb.Genes.make("genes.gtf")
prom = genes.promoters(1_000)

axes = cre.plot_heatmap(S, groups={"promoter": cre[cre.overlap_any(prom)], "distal": cre.difference(prom)},
                        samples=list(marks), vmax=6, height=3_000)
axes[0, 0].figure.savefig("marks.pdf")
```

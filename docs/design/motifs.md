---
title: Motifs
parent: Design
layout: default
nav_order: 4
---

# Motifs
{: .no_toc }

`scan_motifs_matrix` counts position-weight-matrix hits in a fixed window
around every interval, for every motif in a `Library`, and returns a rows ×
motifs table aligned to the input. The sequence comes from a FASTA source,
and lightmotif scans one log-odds matrix per motif that genomeblocks builds
itself.
{: .fs-5 .fw-300 }

1. TOC
{:toc}

## The Library: one matrix format for every source
{: .sec-navy }

`gb.load_motifs(src, format=)` turns any motif source into a `Library`: motif
names, descriptions and one `(W × 4)` count matrix per motif in A C G T
order.

| Source | How it is read |
|---|---|
| JASPAR (raw counts), `jaspar16` (bracketed), TRANSFAC, UniPROBE, `.gz` of any | genomeblocks' own pure-Python readers: the name is the JASPAR ID (TRANSFAC `NA`, else `ID`, else `AC`), the description the rest of the header (TRANSFAC `DE`); TRANSFAC frequency rows and UniPROBE probabilities become counts at 100 sites |
| MEME (minimal or full, `.gz` too) | probabilities × `nsites` (100 when absent); a file without motifs raises `ValueError` |
| Biopython `Bio.motifs.Motif` objects, lightmotif motifs | their count matrices; lightmotif's A C T G columns are reordered to A C G T |
| `{name: matrix}` dicts, lists of arrays, one array | `4 × W` or `W × 4`; a matrix whose rows sum to 1 is scaled to 100 sites |

A motif without a name in its source is named `motif1`, `motif2`, … by its
position. The constructor checks that names, counts and descriptions have
equal lengths and that every matrix is `(W, 4)`.

Each motif is scored with one log-odds matrix,
`log2((count + 0.1) / (column total + 0.4) / 0.25)`. `Library.logodds(i)`
builds it in float32, in lightmotif's summation order and through the
platform `log2f`, so it is bit for bit the matrix lightmotif's
`normalize(0.1).log_odds()` would build.

```python
import genomeblocks as gb

lib = gb.load_motifs("motifs.jaspar")
lib
# -> Library(2 motifs: M1, M2)
lib.to_pandas()
# ->   name description  width consensus
# -> 0   M1         TFA      4      ACGT
# -> 1   M2         TFB      4      GGAA
lib.logodds(0).round(2)[0]
# -> array([ 1.96, -4.7 , -4.7 , -4.7 ])

import numpy as np, lightmotif
theirs = np.asarray(next(iter(lightmotif.load("motifs.jaspar", format="jaspar"))).counts.normalize(0.1).log_odds())
theirs.shape, theirs.dtype                                 # rows A C T G N, columns = positions
# -> ((5, 4), dtype('float32'))
np.array_equal(lib.logodds(0).astype(np.float32).view(np.int32), theirs[[0, 1, 3, 2], :].T.view(np.int32))
# -> True
```

### Read-only arrays and two caches

Every array a `Library` holds is read-only: each count matrix, and each
log-odds matrix once it is computed. `lib[i]` and `lib.logodds(i)` return the
held arrays themselves, not copies. An in-place edit of a count matrix would
change the library and leave its log-odds matrix stale, and an edit of a
log-odds matrix would corrupt every later scan, so both raise `ValueError`.
The constructor copies a writable input once before it freezes it, so the
caller's array stays writable and is not shared.

The library keeps two caches, filled on first use and never invalidated:

- **Log-odds matrices**, one per motif, computed by `logodds(i)`.
- **Cutoffs per p-value**: `scan_motifs_matrix(pvalue=)` reads each motif's
  cutoff from a map `(motif row, pvalue) → score` and calls
  `threshold_from_pvalue` only on a miss. Repeated scans of one `Library` at
  one p-value compute each cutoff once.

`take` and `select` share the arrays and carry the cache entries of the
motifs they keep. Rebinding `lib.counts`, `lib.pseudocount` or an item of
`lib.counts` after the first `logodds()` leaves the caches stale; build a
new `Library` instead.

```python
lib["M1"].flags.writeable, lib.logodds(0).flags.writeable, lib.logodds(0) is lib.logodds(0)
# -> (False, False, True)
lib.select("M2")["M2"] is lib["M2"]
# -> True
```

As a table the `Library` is `(name, description, width, consensus)`, with
`select(names)` (case-insensitive substring over names and descriptions, or
`match="exact"`), `take`, `lib["CTCF"]`, `factors()`, and `to_pandas` /
`to_arrow` / `to_jaspar` / `to_meme` out.

## Windows come from a FASTA source
{: .sec-navy }

Each interval contributes `centre ± r` (`2r` bases). `scan_motifs_matrix`
opens the FASTA with `backends.fasta.open_fasta`, which gives one
`fetch_many` interface over two readers:

| `fasta` | Source |
|---|---|
| a plain path | `IndexedSource`: the samtools `.fai` index (built next to the file when missing) plus a read-only memory map, so only the requested bases are read |
| a `.gz` or `.bgz` path | `MemorySource`: the whole file in a dict, since gzip cannot be indexed |
| a `{chrom: str}` dict | `MemorySource`, sharing the dict |
| a source | used as given |

A source the scan opens from a path is closed before it returns, also when it
raises; a source passed in is left open. Both readers return the same bases.

Before any base is read, the naming check compares the chromosome names of
the `Loci` with those of the FASTA. Names in another style (`1` against
`chr1`) raise `ValueError` naming both styles and the `Loci.rename_chroms`
call that fixes it. A window that runs off a chromosome end, sits on a
chromosome the FASTA lacks, or holds letters other than A C G T N is scanned
as an empty window: its row stays in the result and counts 0 for every motif.
One `UserWarning` per scan gives the three counts.

```python
from genomeblocks.backends.fasta import open_fasta
src = open_fasta("genome.fa")
type(src).__name__, src.fetch("chr1", 1000, 1012)
# -> ('IndexedSource', 'ACGTACGTACGT')
type(open_fasta(gb.read_fasta("genome.fa"))).__name__, open_fasta(gb.read_fasta("genome.fa")).fetch("chr1", 1000, 1012)
# -> ('MemorySource', 'ACGTACGTACGT')
src.close()
```

## Scanning many short windows as one block
{: .sec-navy }

<figure class="gb-fig"><div class="gb-fig-body">
{% include diagrams/motifs-block.svg %}
</div><figcaption>
<strong>One scan per motif, not per window.</strong> A 500-bp window is so short that calling the scanner once per window costs more in call overhead than in scoring. The windows are joined once into a <code>Block</code> and striped once for lightmotif, and each motif is scanned over the whole block in a single call. Each hit is assigned to its window by binary search on the window offsets; a hit that would span two windows is dropped, so the counts equal scanning each window on its own.
</figcaption></figure>

`backends.motifs.Block(seqs)` keeps the windows that are non-empty and hold
only A C G T N after upper-casing, their offsets in the joined text, and the
map back to input rows. `rows` and `offsets` are read-only arrays. The
lightmotif striped sequence is built on the first scan and kept.
`block.hits(mat, threshold, both)` returns `(row, position in window,
strand)` for every hit of one `(W, 4)` log-odds matrix; `block.counts` is
their `bincount` over the input rows. Within a strand, hits come in
lightmotif's scan order, which follows its striped layout and is not sorted
by position.

The scoring matrix lightmotif receives gives `N` a score of minus infinity,
so a placement that covers an `N` never hits. Two rules hold on top of
lightmotif's scan:

- A cutoff at or below the lowest score the motif can reach (the sum over
  positions of the lowest log-odds) raises `ValueError`. Every placement
  would be a hit, and a cutoff of minus infinity would also turn placements
  that cover an `N` into hits.
- A cutoff of `inf` returns no hit without calling lightmotif.

genomeblocks requires `lightmotif>=0.10.1`, which scans texts shorter than
the motif, texts whose length is a multiple of 32, and cutoffs just above
the lowest score correctly. `Block` therefore passes every other text and
cutoff to lightmotif as they are.

```python
from genomeblocks.backends.motifs import Block
L = gb.Loci.from_records([("chr1", 950, 1050), ("chr1", 4950, 5050), ("chr1", 7000, 7100)])
seqs = L.sequences("genome.fa", r=50, upper=True)
blk = Block(seqs)
blk.n, blk.offsets, len(blk.text)
# -> (3, array([  0, 100, 200, 300]), 300)
blk.hits(lib.logodds(0), 7.0)              # rows, positions, strands (in lightmotif's order)
# -> (array([0, 2, 0, 2, 0]), array([58, 35, 54, 43, 50]), array([0, 0, 0, 0, 0], dtype=int8))
blk.counts(lib.logodds(0), 7.0).tolist(), blk.counts(lib.logodds(0), float("inf")).tolist()
# -> ([3, 0, 2], [0, 0, 0])
blk.counts(lib.logodds(0), -18.9)
# -> ValueError: threshold -18.9 is at or below -18.8018, the lowest score this motif can reach: every position would be a hit
```

- **Thresholds.** A hit is any position scoring at least `threshold` (13
  log2-odds by default, scalar or one per motif). `pvalue=` instead sets a
  per-motif cutoff with `backends.motifs.threshold_from_pvalue`: the exact
  distribution of the motif's score under a uniform background, built by a
  dynamic program over the columns on a 0.001-bit grid (a coarse pass first
  bounds the answer from below, so only the upper tail is built). A motif
  too short to reach `pvalue` (a 4-mer at `p < 1/256`) gets the cutoff `inf`
  and no hits, as in FIMO. `norm=True` divides counts by motif width;
  `both_strands=True` also scans the reverse complement of the matrix.
- **Parallelism.** Motifs are independent, so they are split into batches
  across a process pool whose initializer builds the block once per worker.
  `workers=None`, the default, uses half the cores, because scanning is the
  slow step. Jobs with fewer than 16 motifs or 200 windows run in the
  calling process, because process start-up would dominate. A batch holds up
  to 64 motifs in the calling process and `max(1, n_motifs // (4 · workers))`
  motifs with processes; `progress` counts batches. The counts do not depend
  on `workers`.
- **Output.** A `DataFrame` with one row per input interval (index = uid, in
  the input's order) and one column per motif: int64 counts, or float64
  counts divided by the width with `norm=True`.

```python
from genomeblocks.backends.motifs import threshold_from_pvalue
lo = gb.load_motifs([np.random.default_rng(0).integers(0, 40, (12, 4))]).logodds(0)
[threshold_from_pvalue(lo, p) for p in (1e-3, 1e-4)]
# -> [6.92, 8.19]
```

```python
from genomeblocks import motifs as gm
M = gm.scan_motifs_matrix(L, "genome.fa", lib, r=50, threshold=7.0, norm=False)
M
# ->                    M1  M2
# -> uid
# -> chr1:950-1050(.)    3   1
# -> chr1:4950-5050(.)   0   3
# -> chr1:7000-7100(.)   2   0
edge = gb.Loci.from_records([("chr1", 10, 60), ("chr1", 950, 1050), ("chrZ", 0, 100)])
gm.scan_motifs_matrix(edge, "genome.fa", lib, r=50, threshold=7.0, norm=False).M1.tolist()
# -> UserWarning: 2 of 3 windows score 0: 1 on chromosomes missing from the FASTA, 1 running off a chromosome end, 0 holding letters other than A C G T N
# -> [0, 3, 0]
```

## From matrices to enrichment
{: .sec-navy }

- `bootstrap_enrichment(groups, ref, boot=, sample=, seed=0)` resamples rows
  of each matrix and reports per-motif log2 fold changes of the bootstrap
  means against a reference set (and `LFC = LFC_a − LFC_b` when exactly two
  groups are given). Every draw comes from one `numpy.random.default_rng(seed)`
  in a fixed order (`ref`, then the groups), so the default seed makes a
  call reproducible.
- `compare_motifs(mat_a, mat_b)` runs a per-motif Mann-Whitney U test on the
  per-window counts, with the log2 fold change of the means and
  Benjamini-Hochberg `p_adj` from `stats.bh`. With `weights_b`, the weights
  of a control drawn by `stats.matched_background`, it adds the weighted
  presence rates and their Katz rate-ratio interval from `stats.rate_ratio`.
- `compare_motifs_to_ref(query, ref)` runs the U test for one or several
  query sets against a reference pool.

All three take the `DataFrame`s `scan_motifs_matrix` returns, align the motif
columns by name (a missing motif counts 0), and work on arrays. A matrix with
no rows raises `ValueError`.

## Motif archetypes
{: .sec-navy }

Large libraries repeat themselves (dozens of near-identical FOX or ETS
matrices). `pwm_distance_matrix(motifs)` scores every pair of matrices with
the Sandelin-Wasserman similarity over all offsets with at least
`min_overlap` aligned columns and both strands (parallel over pairs from
1,000 pairs on), `cluster_motifs(D, cutoff=)` cuts a hierarchical
clustering, `archetype(pwms)` aligns each cluster to its medoid into one
information-weighted consensus matrix, and `build_archetypes` runs the whole
chain. `archetype_from_names` builds one archetype from a named subset.
`Library.to_meme` / `write_meme` export for MEME tools. `logo_heights`
returns the letter heights in bits of a matrix, and `motifs_draw` draws them
as logos, along with cluster members and the dendrogram (`logomaker` is
optional); every figure function returns the axes it drew on.

```python
D, names, pwms = gm.pwm_distance_matrix(lib, min_overlap=3)
D.round(3), names
# -> (array([[0.   , 0.661],
# ->        [0.661, 0.   ]]), ['M1', 'M2'])
arch = gm.build_archetypes(lib, min_overlap=3, cutoff=0.5, verbose=False)
arch["members"]
# -> {'ARCH_01': ['M1'], 'ARCH_02': ['M2']}
```

## Costs
{: .sec-navy }

- **Sequence:** one `fetch_many` over the readable windows, reading only
  those bases with the indexed reader; the `.fai` is built once.
- **Scanning:** one lightmotif call per motif and strand over the whole
  block, then one `searchsorted` and one `bincount` per motif; the block is
  built once per worker.
- **Thresholds from p-values:** one exact score distribution per motif and
  p-value, upper tail only, in numpy, kept in the `Library`.
- **Distances:** `n² · W²` column comparisons for `n` motifs of width `W`.

Measured numbers are on the [Benchmarks]({{ '/benchmarks/' | relative_url }}) page.

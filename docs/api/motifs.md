---
title: motifs
parent: API Reference
layout: default
nav_order: 8
---

# `genomeblocks.motifs`
{: .no_toc }

Motif scanning over the windows of a `Loci`, contrasts on the resulting
count matrices, and the clustering of a motif library into archetypes.
`scan_motifs_matrix` is the one scan: it reads each window (centre ± `r`)
from a FASTA and counts the hits of every motif with
[lightmotif](https://github.com/althonos/lightmotif). See the
[Motifs guide]({{ '/guide/motifs/' | relative_url }}) for the workflow and
[Design → Motifs]({{ '/design/motifs/' | relative_url }}) for how the scan works.
{: .fs-5 .fw-300 }

```python
import genomeblocks as gb
from genomeblocks import motifs as gm
```

`genomeblocks.motifs` re-exports `Library`, `Block`, `load_motifs` and
`write_meme` from `genomeblocks.backends.motifs`. `gb.load_motifs` is the
top-level name; there is no `gb.Library`. The motif readers, the `Library`
methods and `threshold_from_pvalue` are documented in full on the
[backends page]({{ '/api/backends/' | relative_url }}); the logo and
dendrogram figures of `genomeblocks.motifs_draw` are documented on the
[signal page]({{ '/api/signal/' | relative_url }}#genomeblocksmotifs_draw).

Every matrix, array and frame these functions return is new and writable.
The arrays a `Library` or a `Block` holds are read-only.

## Table of contents
{: .no_toc .text-delta }

1. TOC
{:toc}

---

## Example data
{: .sec-navy }

The examples on this page use two small files. `genome.fa` holds `chr1`
(20,000 bp) and `chr2` (8,000 bp) of random sequence, with `ACGT` written
three times in a row at chr1:1000 and `GGAA` three times at chr1:5000.
`motifs.jaspar` holds two motifs in the raw JASPAR count layout:

```
>M1 TFA
10 0 0 0
0 10 0 0
0 0 10 0
0 0 0 10
>M2 TFB
0 0 10 10
0 0 0 0
10 10 0 0
0 0 0 0
```

`M1` is `ACGT` and `M2` is `GGAA`. The three windows below cover the `ACGT`
sites, the `GGAA` sites and a stretch without planted sites.

```python
L = gb.Loci.from_records([("chr1", 950, 1050), ("chr1", 4950, 5050), ("chr1", 7000, 7100)])
lib = gb.load_motifs("motifs.jaspar")
```

---

## Containers: `Library` and `Block`
{: .sec-navy }

| Class | What it holds | Read-only arrays |
|---|---|---|
| `Library` | Motifs as `(W, 4)` count matrices (columns A C G T), with `names`, `descriptions` and a `pseudocount` (0.1). As a table it has the columns `name`, `description`, `width` and `consensus`. | Each count matrix (`lib[i]`, `lib["name"]`, `lib.counts[i]`) and each cached log-odds matrix (`lib.logodds(i)`). |
| `Block` | A list of windows joined once into one text, scanned motif by motif by lightmotif. `scan_motifs_matrix` builds it; `Block(seqs)` builds one by hand. | `rows` (block window → input row) and `offsets` (start of each kept window in `text`). |

Writing into a held array raises `ValueError: assignment destination is
read-only`. A `Library` computes each motif's log-odds matrix once and keeps
it. With `pvalue=`, `scan_motifs_matrix` also keeps each motif's cutoff per
p-value in the `Library`, so passing the same `Library` to later scans
reuses both.

```python
lib.head()
# ->   name description  width consensus
#    0   M1         TFA      4      ACGT
#    1   M2         TFB      4      GGAA
lib["M1"].flags.writeable, lib.logodds(0) is lib.logodds(0)
# -> (False, True)
lib["M1"][0, 0] = 1
# -> ValueError: assignment destination is read-only
```

`Block(seqs)` keeps the windows that are non-empty and hold only
`A C G T N` after upper-casing; other windows count 0, and windows with other
letters give one `UserWarning` with their count. `Block.hits(mat, threshold,
both=False)` returns `(rows, pos, strand)` for every hit of one `(W, 4)`
log-odds matrix: the input row, the 0-based start in the window and the
strand (0 = `+`, 1 = `−`). `Block.counts(mat, threshold, both=False)` returns
the int64 hit count per input window. Hits within a strand come in
lightmotif's scan order, not by position.

```python
from genomeblocks.motifs import Block
blk = Block(L.sequences("genome.fa", r=50, upper=True))
blk.n, blk.offsets, len(blk.text)
# -> (3, array([  0, 100, 200, 300]), 300)
blk.hits(lib.logodds(0), 7.0)
# -> (array([0, 2, 0, 2, 0]), array([58, 35, 54, 43, 50]), array([0, 0, 0, 0, 0], dtype=int8))
blk.counts(lib.logodds(0), 7.0).tolist(), blk.counts(lib.logodds(0), 7.0, both=True).tolist()
# -> ([3, 0, 2], [6, 0, 4])
```

---

## Scanning
{: .sec-navy }

### `scan_motifs_matrix`

```python
gm.scan_motifs_matrix(loci, fasta, motifs, *, format="jaspar", r=250, threshold=13.0, pvalue=None,
                      norm=True, both_strands=False, workers=None, progress=None) -> pandas.DataFrame
```

Counts, for every row of `loci` and every motif, the positions in the window
`[c − r, c + r)` around the row's centre `c = (start + end) // 2` whose
log2-odds score is at least the motif's cutoff. The same call is the `Loci`
method `loci.scan_motifs_matrix(fasta, motifs, **kw)`.

| Argument | Type, default | Meaning |
|---|---|---|
| `loci` | `Loci` | One window per row. Any other type raises `TypeError` naming `Loci.make` and `Loci.from_frame`. |
| `fasta` | path, `{chrom: str}` dict or FASTA source | The genome sequence, opened with `genomeblocks.backends.fasta.open_fasta`. A plain path is read through its `.fai` index (built next to the file when missing); a `.gz` or `.bgz` path and a dict are held in memory. A source opened here from a path is closed after the read; a source passed in is left open. |
| `motifs` | anything `load_motifs` takes | A motif file, a `Library`, Biopython or lightmotif motif objects, a `{name: matrix}` dict, or matrices. |
| `format` | `str`, `"jaspar"` | Format of a motif file: `jaspar` (raw counts), `jaspar16` (bracketed), `transfac`, `uniprobe` or `meme`. |
| `r` | `int`, `250` | Half-width of the window; each window is `2r` bp. |
| `threshold` | `float` or one value per motif, `13.0` | log2-odds cutoff: a hit is a position scoring at least the cutoff. |
| `pvalue` | `float` or `None`, `None` | When given, replaces `threshold` with a per-motif cutoff: the smallest score that a position reaches with probability at most `pvalue` under a uniform background (`threshold_from_pvalue`). |
| `norm` | `bool`, `True` | Divide each count by the motif width. |
| `both_strands` | `bool`, `False` | Also count the hits of each motif's reverse complement. |
| `workers` | `int` or `None`, `None` | Processes over motifs. `None` uses half the cores; `1` runs in the calling process. |
| `progress` | `None`, `True` or `callable(done, total)`, `None` | `True` shows a progress bar; a callable is called with the motif batches done and the batch total. |

**Returns** a new `pandas.DataFrame` with one row per row of `loci` (index
`loci.uid`, named `uid`, in row order) and one column per motif, in library
order and named by `Library.names`. Values are int64 counts with
`norm=False`, and float64 counts divided by the motif width with
`norm=True`. Per-motif totals over all windows are `M.sum()`.

**Cutoffs.** A cutoff at or below the lowest score a motif can reach raises
`ValueError`, because every position would be a hit. A cutoff of `inf` gives
no hit. `pvalue=` gives a motif the cutoff `inf` when the motif is too short
to reach that p-value: a 4-mer's best match has p = 1/256, so at
`pvalue=1e-3` it has no hits. A `threshold` list whose length is neither 1
nor the number of motifs raises numpy's broadcast `ValueError`.

**Windows that score 0.** A window that runs off a chromosome end, sits on a
chromosome the FASTA lacks, or holds letters other than A C G T N counts 0
for every motif. One `UserWarning` per call gives the three counts. A
placement that covers an `N` never hits. A hit that would straddle two
windows is dropped, so each window's counts equal scanning it alone.

**Naming check.** When the chromosome names of `loci` and of the FASTA follow
different styles (`chr1` against `1`), the call raises `ValueError` naming
both styles and the `Loci.rename_chroms` call that fixes it.

**Workers.** Results do not depend on `workers`. Jobs with fewer than 16
motifs or fewer than 200 windows run in the calling process whatever
`workers` says, because starting processes would cost more than the scan. A
batch holds up to 64 motifs in the calling process, and
`max(1, n_motifs // (4 · workers))` motifs with processes. A script that
calls `scan_motifs_matrix` at import level with `workers` other than 1 needs
an `if __name__ == "__main__":` guard.

```python
M = gm.scan_motifs_matrix(L, "genome.fa", "motifs.jaspar", r=50, threshold=7.0, norm=False)
M
# ->                    M1  M2
#    uid
#    chr1:950-1050(.)    3   1
#    chr1:4950-5050(.)   0   3
#    chr1:7000-7100(.)   2   0
M.sum().to_dict()
# -> {'M1': 5, 'M2': 4}
gm.scan_motifs_matrix(L, "genome.fa", "motifs.jaspar", r=50, threshold=7.0)        # norm=True: / width 4
# ->                      M1    M2
#    uid
#    chr1:950-1050(.)   0.75  0.25
#    chr1:4950-5050(.)  0.00  0.75
#    chr1:7000-7100(.)  0.50  0.00
gm.scan_motifs_matrix(L, "genome.fa", "motifs.jaspar", r=50, pvalue=0.01, norm=False, both_strands=True)
# ->                    M1  M2
#    uid
#    chr1:950-1050(.)    6   1
#    chr1:4950-5050(.)   0   3
#    chr1:7000-7100(.)   4   0

seqs = gb.read_fasta("genome.fa")                      # a {chrom: str} dict and a Library: the same counts
gm.scan_motifs_matrix(L, seqs, lib, r=50, threshold=7.0, norm=False).equals(M)
# -> True
L.scan_motifs_matrix("genome.fa", lib, r=50, threshold=7.0, norm=False).equals(M)
# -> True

gm.scan_motifs_matrix(gb.Loci.from_records([("chr1", 10, 60), ("chrZ", 100, 200)]), "genome.fa", lib, r=50)
# -> UserWarning: 2 of 2 windows score 0: 1 on chromosomes missing from the FASTA, 1 running off a chromosome end, 0 holding letters other than A C G T N
#                     M1   M2
#    uid
#    chr1:10-60(.)    0.0  0.0
#    chrZ:100-200(.)  0.0  0.0
gm.scan_motifs_matrix(L, "genome.fa", lib, r=50, threshold=float("inf"), norm=False).to_numpy().tolist()
# -> [[0, 0], [0, 0], [0, 0]]
gm.scan_motifs_matrix(L, "genome.fa", lib, r=50, threshold=-100.0)
# -> ValueError: threshold -100 is at or below -18.8018, the lowest score this motif can reach: every position would be a hit
gm.scan_motifs_matrix(gb.Loci.from_records([("1", 950, 1050)]), "genome.fa", lib, r=50)
# -> ValueError: chromosome names in another naming style: Ensembl style (1) against UCSC style (chr1); rename them first with Loci.rename_chroms({'1': 'chr1'})
gm.scan_motifs_matrix(L.to_pandas(), "genome.fa", lib, r=50)
# -> TypeError: loci must be a Loci, not DataFrame; build one with Loci.make(path) or Loci.from_frame(df)
```

### `threshold_from_pvalue`

```python
threshold_from_pvalue(lo_matrix, pvalue, *, resolution=1e-3) -> float      # in genomeblocks.backends.motifs
```

Returns the smallest score `s` with `P(score ≥ s) ≤ pvalue` for one `(W, 4)`
log-odds matrix under a uniform background, from the exact score
distribution on a `resolution`-bit grid. It returns `inf` when no score is
that rare. `scan_motifs_matrix(pvalue=)` calls it once per motif and
p-value and keeps the result in the `Library`.

```python
from genomeblocks.backends.motifs import threshold_from_pvalue
[threshold_from_pvalue(lib.logodds(0), p) for p in (0.1, 0.01, 0.001)]
# -> [-5.4830000000000005, 1.175, inf]
```

---

## Contrasts on count matrices
{: .sec-navy }

These functions take the matrices `scan_motifs_matrix` returns (rows =
windows, columns = motifs). They align the columns by motif name: the result
covers the union of the motif names, and a motif missing from one matrix
counts 0 there. A matrix with no rows raises `ValueError`.

| Function | Returns | What it computes |
|---|---|---|
| `bootstrap_enrichment` | `DataFrame` | Resampled mean counts per group against a reference pool, with log2 fold changes; point estimates only. |
| `compare_motifs` | `DataFrame` | A per-motif Mann-Whitney U test of two matrices, log2 fold change and Benjamini-Hochberg `p_adj`; with `weights_b`, the weighted presence rate ratio. |
| `compare_motifs_to_ref` | `DataFrame` | The same test for one or several query matrices against a reference pool. |

The examples use thirty 100-bp windows tiled along chr1:

```python
Lb = gb.Loci.from_records([("chr1", s, s + 100) for s in range(500, 6500, 200)])
Mb = gm.scan_motifs_matrix(Lb, "genome.fa", "motifs.jaspar", r=50, threshold=7.0, norm=False)
```

### `bootstrap_enrichment`

```python
gm.bootstrap_enrichment(groups, ref, *, boot=100, sample=500, pseudo=0.1, seed=0, progress=None)
    -> pandas.DataFrame
```

| Argument | Type, default | Meaning |
|---|---|---|
| `groups` | `dict[str, DataFrame]` | `{group: count matrix}`. |
| `ref` | `DataFrame` | The background matrix, for example the scan of all CREs. |
| `boot` | `int`, `100` | Iterations per matrix. |
| `sample` | `int`, `500` | Rows drawn per iteration, without replacement. |
| `pseudo` | `float`, `0.1` | Added to both means before the log2 ratio. |
| `seed` | `int` or `None`, `0` | Seed of the one `numpy.random.default_rng` that every draw uses; `None` draws fresh entropy. |
| `progress` | `None`, `True` or `callable(done, total)`, `None` | Counts iterations over `ref` and every group, `(1 + len(groups)) · boot` in all. |

**Returns** a new `DataFrame`, one row per motif sorted by name: `Factor`,
`mean_ref`, then per group `g` (in dict order) `mean_<g>` and
`LFC_<g> = log2((pseudo + mean_<g>) / (pseudo + mean_ref))`. With exactly
two groups it also has `LFC = LFC_<first> − LFC_<second>`. Each `mean_*` is
the mean over `boot` iterations of the column means of `min(sample, rows)`
rows. The draws come from one generator in a fixed order (`ref`, then the
groups), so the same `seed`, matrices and dict order give the same result.

An empty `groups` dict raises `ValueError`. A matrix with fewer rows than
`sample` gives a `UserWarning` naming it (`ref` or `group '<name>'`): every
iteration then takes all its rows.

```python
gm.bootstrap_enrichment({"a": Mb.iloc[:10], "b": Mb.iloc[10:]}, Mb, boot=20, sample=5)
# ->   Factor  mean_ref  mean_a     LFC_a  mean_b     LFC_b       LFC
#    0     M1      0.41    0.48  0.185556    0.29 -0.387023  0.572579
#    1     M2      0.36    0.30 -0.201634    0.32 -0.131245 -0.070389
gm.bootstrap_enrichment({"a": Mb.iloc[:10]}, Mb, boot=5, sample=20)
# -> UserWarning: group 'a' has 10 rows, fewer than sample=20: every iteration takes all its rows
#      Factor  mean_ref  mean_a     LFC_a
#    0     M1      0.42     0.5  0.206451
#    1     M2      0.37     0.3 -0.232661
gm.bootstrap_enrichment({}, Mb)
# -> ValueError: groups is empty: give at least one {name: count matrix}
```

### `compare_motifs`

```python
gm.compare_motifs(mat_a, mat_b, *, weights_b=None, ci=0.95, pseudo=0.1, alternative="two-sided",
                  verbose=True) -> pandas.DataFrame
```

| Argument | Type, default | Meaning |
|---|---|---|
| `mat_a`, `mat_b` | `DataFrame` | Count matrices. |
| `weights_b` | array of `float` or `None`, `None` | One non-negative weight per row of `mat_b`, such as the weights `genomeblocks.stats.matched_background` returns for the control rows it draws. Adds the weighted presence columns below. |
| `ci` | `float`, `0.95` | Level of the rate-ratio interval; used only with `weights_b`. |
| `pseudo` | `float`, `0.1` | Added to both means before the log2 ratio. A pseudocount far above the means pulls every `LFC` towards 0; set it near the median non-zero column mean. |
| `alternative` | `"two-sided"`, `"greater"` or `"less"` | Passed to `scipy.stats.mannwhitneyu`. Any other value raises `ValueError`. |
| `verbose` | `bool`, `True` | Print one summary line. |

**Returns** a new `DataFrame`, one row per motif, sorted by `LFC`
descending:

| Column | Meaning |
|---|---|
| `Factor` | Motif name. |
| `mean_A`, `mean_B` | Column means. |
| `LFC` | `log2((pseudo + mean_A) / (pseudo + mean_B))`. |
| `U`, `p` | Mann-Whitney U on the per-window counts. A motif with no hit in either matrix gets `U = 0`, `p = 1` without a test. |
| `p_adj` | Benjamini-Hochberg over all motifs (`stats.bh`). |
| `rate_a`, `rate_b` | With `weights_b`: the fraction of rows of `mat_a` with a hit, and the weighted fraction of rows of `mat_b` with a hit, `Σ w·[M > 0] / Σ w`. |
| `n_a`, `n_b` | With `weights_b`: the rows of `mat_a`, and the Kish size of `mat_b`, `(Σ w)² / Σ w²`. |
| `rate_ratio`, `rate_ratio_low`, `rate_ratio_high` | With `weights_b`: `rate_a / rate_b` and its Katz log interval at level `ci` (`stats.rate_ratio`). |

Presence is `M > 0`. `weights_b` must hold one finite, non-negative value
per row of `mat_b` and must not sum to 0; otherwise the call raises
`ValueError`.

```python
gm.compare_motifs(Mb.iloc[:10], Mb.iloc[10:])
# -> [compare_motifs] 2 motifs | sig (p_adj<0.01): 0
#      Factor  mean_A  mean_B       LFC      U         p     p_adj
#    0     M1     0.5    0.35  0.415037  113.5  0.477653  0.748428
#    1     M2     0.3    0.40 -0.321928   93.5  0.748428  0.748428
w = [2.0] * 5 + [1.0] * 15                             # one weight per row of mat_b
gm.compare_motifs(Mb.iloc[:10], Mb.iloc[10:], weights_b=w, verbose=False).iloc[:, 7:].round(3)
# ->    rate_a  rate_b  n_a     n_b  rate_ratio  rate_ratio_low  rate_ratio_high
#    0     0.4    0.28   10  17.857       1.429           0.494            4.135
#    1     0.3    0.36   10  17.857       0.833           0.269            2.582
gm.compare_motifs(Mb.iloc[:10], Mb.iloc[10:], alternative="bigger")
# -> ValueError: alternative must be 'two-sided', 'greater' or 'less', got 'bigger'
```

### `compare_motifs_to_ref`

```python
gm.compare_motifs_to_ref(query, ref, *, pseudo=0.1, alternative="two-sided", verbose=True) -> pandas.DataFrame
```

`query` is one matrix (the group `query`) or a `{group: matrix}` dict; `ref`
is the reference pool, scanned with the same settings. The result has one
row per motif: `Factor`, `mean_ref`, then per group `g` (dict order)
`mean_<g>`, `LFC_<g>` (`log2((pseudo + mean_<g>) / (pseudo + mean_ref))`),
`U_<g>`, `p_<g>` (Mann-Whitney U of the group against `ref`) and `p_adj_<g>`
(Benjamini-Hochberg within the group). With exactly two groups it also has
`LFC = LFC_<first> − LFC_<second>`. Rows are sorted by `LFC` when present,
else by the first group's `LFC_<g>`, descending. A motif with no hit in the
group and none in `ref` gets `U = 0`, `p = 1` for that group without a test.
An empty dict and an `alternative` outside the three values raise
`ValueError`. `verbose` prints one line with the motifs at `p_adj < 0.05`
per group.

```python
gm.compare_motifs_to_ref({"a": Mb.iloc[:10], "b": Mb.iloc[10:]}, Mb, verbose=False).columns.tolist()
# -> ['Factor', 'mean_ref', 'mean_a', 'LFC_a', 'U_a', 'p_a', 'p_adj_a', 'mean_b', 'LFC_b', 'U_b', 'p_b', 'p_adj_b', 'LFC']
gm.compare_motifs_to_ref(Mb.iloc[:10], Mb, verbose=False).columns.tolist()
# -> ['Factor', 'mean_ref', 'mean_query', 'LFC_query', 'U_query', 'p_query', 'p_adj_query']
```

---

## Archetypes
{: .sec-navy }

Pairwise Sandelin-Wasserman similarity of position weight matrices,
hierarchical clustering, and one consensus matrix per cluster: the recipe of
STAMP, RSAT matrix-clustering and Vierstra et al. 2020, in numpy and scipy.
The matrices here are `(4, W)` probability matrices, rows A C G T, as
`Library.pfm(i)` returns them.

| Function | Returns | What it computes |
|---|---|---|
| `pwm_distance_matrix` | `(D, names, pwms)` | Pairwise distances `1 − SW similarity` of a library. |
| `cluster_motifs` | `(labels, Z)` | Hierarchical clustering of `D`. |
| `archetype` | `(4, W)` array | Consensus of a list of matrices aligned to their medoid. |
| `archetype_from_names` | `dict` | One archetype from a named subset of a library, without clustering. |
| `build_archetypes` | `dict` | Distances, clustering and one archetype per cluster, in one call. |
| `write_meme` | `None` | Writes a `{name: (4, W) matrix}` dict as a MEME file, so archetypes can be scanned. |
| `logo_heights` | `DataFrame` | The `(W, 4)` letter heights in bits that the logo plots draw. |

### `pwm_distance_matrix`

```python
gm.pwm_distance_matrix(motifs, *, format="jaspar", pseudo=0.01, min_overlap=5, workers=None, progress=None)
    -> (np.ndarray, list[str], list[np.ndarray])
```

`motifs` is anything `load_motifs` takes. `pseudo` is passed to
`Library.pfm`. `min_overlap` is the fewest aligned columns an alignment may
have. `workers` spreads the motif pairs over processes (`None` = half the
cores, `1` = the calling process); fewer than 1,000 pairs run in the calling
process. `progress` counts pairs, or pair batches with processes.

**Returns** `(D, names, pwms)`: `D` a new `(n, n)` symmetric float64 matrix
with a zero diagonal, `names` the motif names and `pwms` the `(4, W)`
probability matrices, in library order. `D[i, j] = 1 − s`, where `s` is the
best similarity `Σ (2 − Σ_bases (p₁ − p₂)²) / (2 · n_aligned)` over every
offset with at least `min_overlap` aligned columns, on both strands. A pair
in which a motif is narrower than `min_overlap` has no allowed alignment and
gets the distance 2; one `UserWarning` names such motifs. Results do not
depend on `workers`; a script that calls this at import level with
`workers` other than 1 needs an `if __name__ == "__main__":` guard.

```python
D, names, pwms = gm.pwm_distance_matrix("motifs.jaspar", min_overlap=3)
D.round(3), names, [p.shape for p in pwms]
# -> (array([[0.   , 0.661],
#            [0.661, 0.   ]]), ['M1', 'M2'], [(4, 4), (4, 4)])
gm.pwm_distance_matrix("motifs.jaspar")[0]                 # min_overlap=5 is wider than both 4-mers
# -> UserWarning: 2 motif(s) narrower than min_overlap=5 have no allowed alignment (distance 2 to every other motif): M1, M2
#    array([[0., 2.],
#           [2., 0.]])
```

### `cluster_motifs`

```python
gm.cluster_motifs(D, *, cutoff=0.3, linkage_method="average") -> (np.ndarray, np.ndarray)
```

Returns `(labels, Z)`. `Z` is
`scipy.cluster.hierarchy.linkage(squareform(D, checks=False), method=linkage_method)`;
`labels` are the 1-based cluster ids of `fcluster(Z, t=cutoff,
criterion="distance")`, aligned to the rows of `D`. A cutoff of `c` merges
motifs with SW similarity of at least `1 − c`; 0.25–0.35 is a typical range.
`Z` is the input of `motifs_draw.plot_dendrogram`. Fewer than 2 motifs raise
scipy's `ValueError`.

```python
labels, Z = gm.cluster_motifs(D, cutoff=0.5)
labels, Z.shape
# -> (array([1, 2], dtype=int32), (1, 4))
```

### `archetype`

```python
gm.archetype(pwms, *, min_overlap=5, weight_by_ic=True) -> np.ndarray
```

Picks the medoid (lowest summed distance to the others; ties go to the
first), places every other member at its best offset and strand against the
medoid, and averages the members column by column in a frame that widens to
fit them all. With `weight_by_ic`, each member is weighted by its mean
per-column information content. A column no member covers is uniform
(0.25). Returns a new `(4, W)` float64 matrix whose columns sum to 1; one
member gives a copy of it. An empty `pwms` raises `ValueError`.

```python
gm.archetype(pwms, min_overlap=3).round(2)
# -> array([[1. , 0. , 0. , 0.5, 1. ],
#           [0. , 0.5, 0. , 0. , 0. ],
#           [0. , 0.5, 1. , 0. , 0. ],
#           [0. , 0. , 0. , 0.5, 0. ]])
```

### `archetype_from_names`

```python
gm.archetype_from_names(motifs, names, *, format="jaspar", match="substring", pseudo=0.01,
                        min_overlap=5, weight_by_ic=True, verbose=True) -> dict
```

Picks the motifs with `Library.indices(names, match)`: with
`match="substring"`, a case-insensitive substring of a name or description;
with `match="exact"`, a name equal to a query. Every match is a member; no
clustering runs. Returns `{"archetype": (4, W) consensus, "members": [motif
names], "pwms": [their (4, W) matrices]}`, the input of
`motifs_draw.plot_cluster_members`. When nothing matches, the call raises
`ValueError`. `verbose` prints one summary line.

```python
one = gm.archetype_from_names("motifs.jaspar", ["TFA", "TFB"], min_overlap=3)
# -> [archetype_from_names] 2 motifs → 1 archetype: M1, M2
one["members"], one["archetype"].shape
# -> (['M1', 'M2'], (4, 5))
```

### `build_archetypes`

```python
gm.build_archetypes(motifs, *, format="jaspar", cutoff=0.3, min_overlap=5, linkage_method="average",
                    pseudo=0.01, weight_by_ic=True, workers=None, name_prefix="ARCH", progress=None,
                    verbose=True) -> dict
```

Runs `pwm_distance_matrix` (with `format`, `pseudo`, `min_overlap`,
`workers`, `progress`), `cluster_motifs` (with `cutoff`, `linkage_method`)
and `archetype` per cluster (with `weight_by_ic`). Returns a dict with `D`,
`names`, `pwms`, `labels`, `Z`, `archetypes` (`{key: (4, W) consensus}`,
cluster ids ascending) and `members` (`{key: motif names}`). Keys are
`f"{name_prefix}_{cid:0{w}d}"` with `w` the number of digits of the cluster
count, at least 2. Every motif is in exactly one cluster. `verbose` prints
one summary line. `workers` follows the rules of `pwm_distance_matrix`.

```python
res = gm.build_archetypes("motifs.jaspar", cutoff=0.5, min_overlap=3)
# -> [archetypes] 2 motifs → 2 archetypes (cutoff=0.5, linkage=average). Top sizes: [1, 1]
res["members"]
# -> {'ARCH_01': ['M1'], 'ARCH_02': ['M2']}
```

### `write_meme`

```python
gm.write_meme(pfms, path, *, alphabet="ACGT", bg=(0.25, 0.25, 0.25, 0.25)) -> None
```

Writes a `{name: (4, W) probability matrix}` dict to `path` in MEME version 4
minimal format, overwriting the file. Values are written as given, with 6
decimals. `Library.to_meme` uses it. Read the file back with
`format="meme"`:

```python
gm.write_meme(res["archetypes"], "archetypes.meme")
gm.scan_motifs_matrix(L, "genome.fa", "archetypes.meme", format="meme", r=50, threshold=5.0, norm=False)
# ->                    ARCH_01  ARCH_02
#    uid
#    chr1:950-1050(.)         3        1
#    chr1:4950-5050(.)        0        3
#    chr1:7000-7100(.)        2        0
```

### `logo_heights`

```python
gm.logo_heights(pfm, *, alphabet="ACGT") -> pandas.DataFrame
```

The letter heights in bits of a `(4, W)` matrix (rows in `alphabet` order):
each column is divided by its sum, and each letter's height is `p · IC`,
with `IC = 2 + Σ p log2 p` the column's information content against a
uniform background. Returns a new `(W, 4)` `DataFrame`, one row per motif
column and one float64 column per letter; each row sums to its column's
information content, between 0 and 2 bits. These are the values the logo
plots of `motifs_draw` draw. A matrix that is not 2-D with
`len(alphabet)` rows, holds a negative or non-finite value, or has a column
summing to 0 raises `ValueError`.

```python
gm.logo_heights(pwms[0]).round(3)
# ->        A      C      G      T
#    0  1.960  0.002  0.002  0.002
#    1  0.002  1.960  0.002  0.002
#    2  0.002  0.002  1.960  0.002
#    3  0.002  0.002  0.002  1.960
```

---

## Figures: `genomeblocks.motifs_draw`
{: .sec-navy }

The figures need `logomaker` for the logos (`pip install
'genomeblocks[viz]'`). Each function draws into the axes given as `ax` and
creates a figure through pyplot otherwise. Full signatures are on the
[signal page]({{ '/api/signal/' | relative_url }}#genomeblocksmotifs_draw).

| Function | Returns | Draws |
|---|---|---|
| `plot_archetype(pfm, ax=None, *, title=None, alphabet="ACGT", colors=None, show_xticks=True, ylim=(0, 2))` | `Axes` | One `(4, W)` matrix as an information-content logo of `logo_heights(pfm)`. |
| `plot_archetypes(archetypes, *, members=None, sort_by_size=True, ncols=4, figsize_per=(2.8, 1.3), ax=None, colors=None)` | `list[Axes]` | One logo per archetype; with `members`, each title carries `(n=<members>)`. |
| `plot_cluster_members(archetype_pfm, member_pwms, member_names, *, archetype_title="ARCHETYPE", ncols=3, figsize_per=(2.8, 1.3), ax=None, colors=None)` | `list[Axes]` | The archetype first, then each member. |
| `plot_dendrogram(Z, names=None, *, cutoff=None, ax=None, color_threshold=None, cutoff_color="red", above_threshold_color="C0", leaf_font_size=6, no_labels=False)` | `Axes` | The tree of `cluster_motifs`, with a dashed line at `cutoff`. |

```python
from genomeblocks import motifs_draw as md
md.plot_archetype(lib.pfm(0), title=lib.names[0])
# -> <Axes: title={'center': 'M1'}, ylabel='bits'>
[a.get_title() for a in md.plot_archetypes(res["archetypes"], members=res["members"])]
# -> ['ARCH_01  (n=1)', 'ARCH_02  (n=1)']
[a.get_title() for a in md.plot_cluster_members(one["archetype"], one["pwms"], one["members"])]
# -> ['ARCHETYPE', 'M1', 'M2']
md.plot_dendrogram(Z, names=names, cutoff=0.5).get_ylabel()
# -> 'SW distance'
```

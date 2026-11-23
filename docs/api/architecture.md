---
title: architecture
parent: API Reference
layout: default
nav_order: 4
---

# `genomeblocks.architecture`
{: .no_toc }

A CRE interaction graph stored as two tables: the vertices are the rows of one
`Loci` (vertex `i` = row `i`), the edges are a sorted `src` / `tgt` table.
Edge columns live in `A.ep` (`w` raw contacts, `d` distance, `n` observed /
expected, ...) and vertex columns in `A.vp` (`annot`, `gene`, `strength`,
...); both are [`Props`](#props), dicts of read-only arrays. See the
[Architecture guide]({{ '/guide/architecture/' | relative_url }}) for the
workflow and [Design: architecture]({{ '/design/architecture/' | relative_url }})
for the layout of the edge table.
{: .fs-5 .fw-300 }

## Table of contents
{: .no_toc .text-delta }

1. TOC
{:toc}

---

## `Architecture`
{: .sec-navy }

```python
Architecture(loci, src=(), tgt=(), *, ep=None, vp=None, name="Architecture")
```

The constructor takes vertex rows `src[k]` / `tgt[k]` and dicts of edge and
vertex columns. `loci` is a genome-sorted `Loci` (what `Loci.make` returns,
or call `.sort()`); an unsorted one raises `ValueError`. Each edge is swapped
to `(min, max)` and stored once: a repeated edge raises `ValueError` (sum the
weights of each edge first), and a row outside `[0, len(loci))` raises
`IndexError`. Edge columns are cast to `float64` and follow their edges into
canonical order. The classmethods below are the usual way in.

Edges are kept in canonical order: `src <= tgt`, cis edges grouped by
chromosome in genome order, every trans edge in one final block. `chrom()`,
`chroms()`, `cis` and `trans` slice that order.

`loci`, `src` and `tgt` cannot be reassigned, and every array the graph holds
is read-only: a column is replaced (`A.ep[name] = arr`, `A.vp[name] = arr`),
never edited in place. Only `prune` changes the edges of an existing graph.

```python
import os
import numpy as np
import genomeblocks as gb
from genomeblocks import Architecture

cre   = gb.Loci.make("peaks.bed", keep=True)
genes = gb.Genes.make("genes.gtf")
A = Architecture.make(cre, "loops.bedpe", r=100)
# -> [INFO] 4 loops | 4 with CREs at both anchors (100.0%) | loci=6, links=4 (1 trans)
A
# -> Architecture(name='Skeleton', loci=6, links=4 [3 cis · 1 trans], edge_props=[w, d], vertex_props=[])
list(A)                      # the edges as (src row, tgt row)
# -> [(0, 2), (1, 4), (5, 6), (0, 5)]
A.ep.w, A.ep.d
# -> (array([0., 0., 0., 0.]), array([4000., 9000., 4500.,   inf]))
A.bin_size
# -> 200
```

As a table an `Architecture` *is* its edge table: `shape`, `columns`,
`head()`, `describe()`, `to_pandas()` / `to_polars()` / `to_arrow()` and the
Arrow / dataframe-interchange / narwhals protocols all describe the edges
(see [Tables out](#tables-out)). `len(A)` counts the vertices with at least
one edge.

---

## Construction
{: .sec-green }

| Method | Signature | One line |
|---|---|---|
| `Architecture.make` | `make(loci, bedpe, *, name="Skeleton", r=2500, dmax=1e9, trans=True, verbose=True)` | Edges between every pair of CREs within `r` bp of the two anchor midpoints of each loop. |
| `Architecture.from_edges` | `from_edges(loci, src, tgt, *, name="Architecture", vp=None, **ep)` | From vertex rows; keyword arrays become edge columns. |
| `Architecture.from_frame` | `from_frame(loci, df, *, src="src", tgt="tgt", name="Architecture")` | From an edge table (pandas / polars / arrow) with rows in `src` / `tgt` or uids in `uid1` / `uid2`. |
| `Architecture.from_scipy` | `from_scipy(loci, M, *, weight="w", name="Architecture")` | From a square sparse matrix over the loci rows (strict upper triangle read). |
| `Architecture.load` | `load(path, *, genome=None)` | Read back what [`save`](#copy-save-and-load) wrote. |

Every constructor takes a `Loci` as `loci`; another type raises `TypeError`
naming `Loci.make` and `Loci.from_frame`.

### `make`

`loci` is a genome-sorted `Loci` and becomes `A.loci` as it is, so arrays
aligned to its rows stay aligned to the vertices; an unsorted `Loci` raises
`ValueError`. `bedpe` is a [`Pairs`]({{ '/api/bedpe/' | relative_url }}), a
BEDPE path (read with `Pairs.make`) or a `.parquet` path (read with
`Pairs.load`); a frame raises `TypeError` naming `Pairs.from_frame`. The
window `[mid - r, mid + r)` around each distinct anchor midpoint is matched to
the CREs once; every kept loop then links each CRE of its first anchor to each
CRE of its second anchor. Self-pairs are dropped and a CRE pair joined by
several loops is one edge. Cis loops longer than `dmax` are skipped (`dmax`
does not apply to trans loops); `trans=False` drops trans loops.

The new graph has two edge columns: `w`, set to 0 until
[`add_mcool`](#weights-add_mcool) fills it, and `d`, the distance between the
two CRE centres (`inf` for trans edges). `A.bin_size` keeps
`P.bin_size()` of the loops. The loops meet the CREs through the naming
check: another naming style raises `ValueError` naming both styles and
`Loci.rename_chroms`, and loops on chromosomes the CREs lack give a
`UserWarning` with their count.

```python
A2 = Architecture.make(cre, gb.Pairs.make("loops.bedpe"), r=100, dmax=5000, trans=False, verbose=False)
A2.n_links, A2.n_trans
# -> (2, 0)
Architecture.make(cre.take([2, 0, 1]), "loops.bedpe")
# -> ValueError: Architecture.make needs genome-sorted loci (vertex i = loci row i): call loci.sort() first and align your per-CRE arrays to the sorted table
Architecture.make(cre, gb.Pairs.make("loops.bedpe").to_pandas())
# -> TypeError: bedpe is a BEDPE / Parquet path or a Pairs, not DataFrame; build a Pairs from a frame with Pairs.from_frame
Architecture.make(cre.rename_chroms({"chr1": "1", "chr2": "2"}), "loops.bedpe")
# -> ValueError: chromosome names in another naming style: UCSC style (chr1, chr2) against Ensembl style (1, 2); rename them first with Loci.rename_chroms({'chr1': '1', 'chr2': '2'})
```

### `from_edges`

```python
B = Architecture.from_edges(cre, [0, 0, 1], [2, 5, 4], w=[5.0, 1.0, 3.0])
B
# -> Architecture(name='Architecture', loci=5, links=3 [2 cis · 1 trans], edge_props=[w], vertex_props=[])
list(B), B.ep.w.tolist()          # re-sorted into canonical order, columns follow
# -> ([(0, 2), (1, 4), (0, 5)], [5.0, 3.0, 1.0])
Architecture.from_edges(cre, [0, 2], [2, 0], w=[1.0, 2.0])
# -> ValueError: 1 repeated edge; the first is chr1:900-1100(+) – chr1:4900-5100(+). An Architecture holds each edge once: sum the weights of each edge first
```

### `from_frame` and `from_scipy`

`from_frame` reads what `edges_frame()` writes: every numeric column other
than `src`, `tgt`, `uid1`, `uid2`, `chrom1`, `chrom2`, `cis` becomes an edge
column. A table with neither rows nor uids raises a `ValueError` naming the
accepted columns; a uid that is not in `loci` raises too. `from_scipy`
reads the strict upper triangle of `M`; the diagonal and the lower triangle
give no edge.

```python
df = B.edges_frame()
df["score"] = [1, 2, 3]
Architecture.from_frame(cre, df).ep.keys()
# -> dict_keys(['w', 'score'])
Architecture.from_frame(cre, df[["uid1", "uid2", "w"]]).n_links
# -> 3
Architecture.from_scipy(cre, B.to_scipy("w")).ep.w.tolist()
# -> [5.0, 3.0, 1.0]
Architecture.from_frame(cre, df[["w"]])
# -> ValueError: an edge table needs vertex rows in 'src' / 'tgt' or uids in 'uid1' / 'uid2' (what edges_frame() writes); got columns ['w']
```

---

## Weights: `add_mcool`
{: .sec-navy }

```python
A.add_mcool(contacts, *, resolution=None, name="w", weights=None, diagonal=False, balance=False,
            verbose=True) -> Architecture
```

Edge weight = the contact count of the pixel that holds the two CREs, each
CRE in the bin of its centre `(start + end) // 2`. A pixel's count is handed
out once among the edges of the graph that fall in it, so the edge weights
sum to the counts of the pixels they touch. Edges with no stored pixel get 0.
The method writes `ep[name]` and returns the graph.

| Argument | Default | What it does |
|---|---|---|
| `contacts` | | A [`Contacts`]({{ '/api/bedpe/' | relative_url }}#contacts), or a `.cool`, cooler URI or `.mcool` path opened with `Contacts.open(path, resolution=resolution)`. |
| `resolution` | `None` | For a path: the resolution inside an `.mcool` that holds several. For a `Contacts`: `None` keeps its resolution, an `int` reads `contacts.with_resolution(resolution)`. |
| `name` | `"w"` | The edge column written. Call again with another file and name to keep the weights of several experiments side by side. |
| `weights` | `None` | One finite, non-negative value per CRE (an array, or the name of a vertex column). Each pixel is shared in proportion to `weights[i] * weights[j]` instead of equally; a pixel whose edges all weigh 0 is shared equally. A 0/1 mask of the CREs with a peak in this sample keeps a graph built on the CREs of several samples from handing this sample's reads to CREs that are closed in it. |
| `diagonal` | `False` | Edges whose two CREs fall in one bin get 0: their pixel is the bin's self-contact, not a loop pixel. `diagonal=True` reads it. |
| `balance` | `False` | `False` reads raw counts; `True` the cooler's `weight` column; a string another weight column. Raw is the default because on HiChIP balancing pulls the acetylated bins, the signal, down. With a balanced read, edges on an invalid bin get 0 and one `UserWarning` gives their count. |
| `verbose` | `True` | Print one summary line: the edges weighted and, with `diagonal=False`, those left at 0. |

The CREs meet the matrix through the naming check of `Contacts`. When
`A.bin_size` (the loops' bin size kept by `make`) differs from the matrix
resolution, one `UserWarning` names both. Here the example loops have
200-bp anchors and the cooler has 1-kb bins.

```python
A.add_mcool("hic.cool")
# -> [INFO] Set distributed weights for 4/4 edges from hic.cool at 1000 bp. [w]
#    UserWarning: the loops' bin size is 200 bp but the matrix resolution is 1000 bp
A.ep.w.tolist()
# -> [6.0, 3.0, 4.0, 9.0]
C = gb.Contacts.open("hic.mcool", resolution=1000)
A.add_mcool(C, name="w_bal", balance=True, verbose=False).ep.w_bal.tolist()
# -> UserWarning: the loops' bin size is 200 bp but the matrix resolution is 1000 bp
#    [1.5, 0.75, 1.0, 2.25]
```

How a pixel is shared, on `split.cool` (1-kb bins; pixel (0, 5) = 12,
(5, 10) = 7, bin 0's self-contact (0, 0) = 500), where CREs 0 and 1 share
bin 0:

```python
sc = gb.Loci.from_records([("chr1", 100, 300), ("chr1", 600, 800), ("chr1", 5100, 5300),
                           ("chr1", 9800, 10300), ("chr1", 10500, 10700)])
S = Architecture.from_edges(sc, [0, 1, 2], [2, 2, 4])
S.add_mcool("split.cool")
# -> [INFO] Set distributed weights for 3/3 edges from split.cool at 1000 bp. [w]
S.ep.w.tolist()
# -> [6.0, 6.0, 7.0]
S.add_mcool("split.cool", weights=[1, 0, 1, 1, 1], verbose=False).ep.w.tolist()   # CRE 1 has no peak here
# -> [12.0, 0.0, 7.0]
T = Architecture.from_edges(sc, [0, 0], [1, 2])     # 0–1: both CREs in bin 0
T.add_mcool("split.cool")
# -> [INFO] Set distributed weights for 1/2 edges from split.cool at 1000 bp; 1 edge with both CREs in one bin left at 0 (diagonal=False). [w]
T.add_mcool("split.cool", diagonal=True, verbose=False).ep.w.tolist()   # bin 0's self-contact
# -> [500.0, 12.0]
S.add_mcool("split.cool", resolution=2000)
# -> ValueError: split.cool: a single-resolution cooler at 1000 bp; resolution=2000 is not in the file (resolutions: 1000)
```

Why these rules, and what the alternatives cost: [Sharing a pixel]({{ '/design/architecture/#sharing-a-pixel' | relative_url }}).

---

## Normalize, prune, annotate
{: .sec-navy }

| Method | Signature | One line |
|---|---|---|
| `A.normalize` | `normalize(*, source="w", name="n", verbose=True)` | Observed / expected: a power law on distance for cis edges, the mean trans weight for trans edges; writes `ep[name]` and stores the fit in `A.fit`. |
| `A.prune` | `prune(*, dist_prop="d", verbose=True)` | Drop the edges whose `ep[dist_prop]` is 0 or less, or NaN: with the `d` of `make`, the cis edges whose two CREs share a centre; trans edges (`d = inf`) stay. |
| `A.annotate` | `annotate(genes, *, key="w", name="gene", verbose=True)` | `vp.annot` = region label per CRE; `vp[name]` = the nearest gene for promoter CREs, else the gene of the highest-`key` promoter neighbour (cis or trans). |

Every one of these returns `self`, so they chain.

Contact-weighted steps read the raw-contact column `w` by default.
Normalization is a step you ask for: `normalize` runs only when you call it,
and no default reads its column. Pass `key="n"` to `annotate`, `strength` or
`prime_hubs` to work on observed / expected instead.

`normalize` reads the distance from `ep.d` (which `make` fills), or computes
it without storing it when `d` is missing. The fit needs at least three cis
edges with a positive weight and distance, at two distinct distances or more.
With fewer, `normalize` issues a `UserWarning` that names the usable cis-edge
count, `A.fit` holds `nan` and the cis `ep[name]` values are 0. A missing
`source` raises `ValueError`; so does a missing `dist_prop` in `prune` (set it
first for graphs from `from_edges`, `from_frame` or `from_scipy`).

```python
A.normalize()
# -> [INFO] Power-law fit: alpha=0.802, C=4.143e+03 on 3 cis edges; 1 trans edges use the mean trans weight → ep.n
A.fit
# -> {'alpha': 0.8023539671771274, 'C': 4142.914000692908}
list(A.ep), A.ep.n.round(3).tolist()
# -> (['w', 'd', 'w_bal', 'n'], [1.125, 1.078, 0.824, 1.0])
A.prune()
# -> [INFO] prune: removed 0 zero-distance edges → 4 edges.
A.annotate(genes)
# -> [INFO] Annotated 6 loci: 3 promoter CREs | 2/3 non-promoter CREs assigned to a top-'w' promoter gene → vp.gene.
A.vp.annot.tolist()
# -> ['Promoter-TSS', 'Promoter-TSS', '3UTR', 'Promoter-TSS', 'Promoter-TSS', 'Intergenic', 'Intergenic']
A.vp.gene.tolist()
# -> ['GENE_A', 'GENE_A', 'GENE_A', 'GENE_B', 'GENE_B', 'GENE_A', '']
```

Vertex columns are one value per `Loci` row, so unlinked CREs get a label
too (`annot`) and an empty gene (`''`). `genes` is a
[`Genes`]({{ '/api/genes/' | relative_url }}) table: `annotate` reads its
region labels (`genes.labels`) and, for promoter CREs, the nearest gene start
(`genes.nearest`). `annotate` raises `ValueError` when `ep[key]` is missing.

---

## Sizes and attributes
{: .sec-green }

| Name | Type | Meaning |
|---|---|---|
| `A.loci` | `Loci` | The vertex table (vertex `i` = row `i`). Shared with views and copies. |
| `A.src`, `A.tgt` | read-only `int32` arrays | Edge endpoints, `src <= tgt`, canonical order. |
| `A.ep`, `A.vp` | [`Props`](#props) | Edge / vertex columns; `A.ep.w` is `A.ep["w"]`. Every value stored in `A.ep` is cast to `float64`. |
| `A.name` | `str` | Shown in `repr` and plot titles. |
| `A.n_links` | `int` | Number of edges. |
| `A.n_loci`, `len(A)` | `int` | Vertices with at least one edge. |
| `A.n_trans` | `int` | Number of trans edges. |
| `A.degree` | `int` array, one per Loci row | Edges per vertex (0 for unlinked rows). |
| `A.is_cis` | `bool` array, one per edge | Both ends on one chromosome. |
| `A.bin_size` | `int` or `None` | The loops' bin size, kept by `make`; `None` for graphs not built from loops. |
| `A.fit` | `dict` | `{'alpha', 'C'}` of the last `normalize()` power-law fit; absent until `normalize` runs. |

```python
A.n_links, A.n_trans, A.n_loci, len(A.loci), A.degree.tolist()
# -> (4, 1, 6, 7, [2, 1, 1, 0, 1, 2, 1])
A.is_cis.tolist()
# -> [True, True, True, False]
A.src
# -> array([0, 1, 5, 0], dtype=int32)
A.src[0] = 3
# -> ValueError: assignment destination is read-only
A.ep.w[0] = 1.0
# -> ValueError: assignment destination is read-only
A.ep["w2"] = A.ep.w * 2                 # add or replace a column
del A.ep["w2"]
```

---

## Views
{: .sec-green }

A view shares the `Loci` and the vertex columns with its parent and selects
edges; slices (`chrom`, `cis`, `trans`) copy nothing. A vertex column written
on a view (`strength`, `annotate`, `components`, `pagerank`, `prime_hubs`)
lands in the parent.

| Method | Signature | One line |
|---|---|---|
| `A.chrom` | `chrom(chrom)` | Cis edges of one chromosome; an unknown chromosome gives an empty view. |
| `A.cis` | property | All cis edges. |
| `A.trans` | property | All trans edges. |
| `A.chroms` | `chroms()` | Iterate `(chrom, view)` over the chromosomes with cis edges. |
| `A.region` | `region(region, *, both=True)` | Edges inside a region; `both=False` keeps edges with one end inside (trans partners too). |
| `A.subgraph` | `subgraph(rows=None, *, mask=None, vp=None, values=None, name=None)` | Edges whose two ends are both selected: by rows, a boolean mask, or `vp[vp] in values`. |

```python
A.chrom("chr1").n_links, A.cis.n_links, A.trans.n_links
# -> (2, 3, 1)
for chrom, view in A.chroms():
    print(chrom, view.n_links)
# -> chr1 2
#    chr2 1
A.region("chr1:0-6,000")
# -> Architecture(name='Skeleton:chr1:0-6,000', loci=2, links=1 [1 cis · 0 trans], edge_props=[w, d, w_bal, n], vertex_props=[annot, gene])
A.region("chr1:0-6,000", both=False)
# -> Architecture(name='Skeleton:chr1:0-6,000', loci=5, links=3 [2 cis · 1 trans], edge_props=[w, d, w_bal, n], vertex_props=[annot, gene])
A.region(gb.Locus("chr1", 0, 6000), both=False).n_links
# -> 3
A.subgraph(rows=[0, 2]).n_links
# -> 1
A.subgraph(vp="annot", values="Promoter-TSS")       # after annotate()
# -> Architecture(name='Skeleton_sub', loci=2, links=1 [1 cis · 0 trans], edge_props=[w, d, w_bal, n], vertex_props=[annot, gene])
```

A region is a string or a `Locus`. Region strings accept thousands
separators and units: `'chr1:1,000-2,000'`, `'chr8:127.7-128.1 Mb'`,
`'chr2:5kb-12kb'`. Another type raises `TypeError`.

---

## Lookups
{: .sec-green }

A vertex is named by its row number, its uid (`'chr1:900-1100(+)'`) or a
`LocusView` read from the table; all three work wherever a vertex is
expected. An unknown uid raises `KeyError`.

| Method | Signature | One line |
|---|---|---|
| `A.neighbors` | `neighbors(x)` | The edges from `x` (one vertex, or a list / array of several) to vertices outside `x`, cis and trans: `row` (the partner), `uid`, `chrom`, `cis` and every edge column; with several vertices a first column `source` names the vertex of `x` each edge leaves from. Edges inside the set are left out. |
| `A[x]` | `__getitem__` | `{neighbour uid: w}` for one vertex; a list or array raises `TypeError` pointing to `neighbors`. |
| `A[x, y]` | `__getitem__` | That edge's columns as a dict, or `None` when there is no edge. |
| `uid in A` | `__contains__` | True when the uid is a vertex with at least one edge. |
| `A.near` | `near(region, *, r=0, mode="overlap")` | The linked CREs in a window, as a `Loci` ascending by row; `r` widens the window on each side. |

`mode='overlap'` keeps CREs that intersect the window, `'center'` only those
whose integer centre is in it. For row numbers instead of a `Loci`, use
`np.flatnonzero(A.loci.overlap_any(region) & (A.degree > 0))`.

```python
A.neighbors(0)
# ->    row                uid chrom    cis    w       d  w_bal         n
#    0    2  chr1:4900-5100(+)  chr1   True  6.0  4000.0   1.50  1.124534
#    1    5    chr2:500-600(+)  chr2  False  9.0     inf   2.25  1.000000
A.neighbors([0, 2])                 # the 0–2 edge lies inside the set
# ->    source  row              uid chrom    cis    w    d  w_bal    n
#    0       0    5  chr2:500-600(+)  chr2  False  9.0  inf   2.25  1.0
A[cre.uid[0]]
# -> {'chr1:4900-5100(+)': 6.0, 'chr2:500-600(+)': 9.0}
A[cre.uid[0], cre.uid[2]]
# -> {'w': 6.0, 'd': 4000.0, 'w_bal': 1.5, 'n': 1.1245336516005273}
A[cre.uid[0], cre.uid[1]] is None
# -> True
cre.uid[0] in A, cre.uid[3] in A
# -> (True, False)
A[[0, 2]]
# -> TypeError: A[x] takes one vertex; for several use A.neighbors(rows)
A.near("chr1:0-3,000")
# -> Loci(n=2, chroms=1, cols=[name, score])
A.near("chr1:0-3,000", mode="center").uids
# -> {'chr1:900-1100(+)': 0, 'chr1:1900-2100(-)': 1}
A.near(gb.Locus("chr1", 1000, 1001), r=2000)
# -> Loci(n=2, chroms=1, cols=[name, score])
```

---

## Genes and groups
{: .sec-navy }

| Method | Signature | One line |
|---|---|---|
| `A.gene_anchors` | `gene_anchors(genes, *, r=5000, mode="center", linked=True)` | One row per (gene record, CRE) pair: the CREs in the window `[t − r, t + r + 1)` around each gene's start `t`. |
| `A.gene_links` | `gene_links(genes, *, r=5000, key="w", activity=None)` | Elements linked to each gene through contacts: its anchor CREs and every partner of them, with `contact`, `share` and, given `activity`, `abc`. |
| `A.group_contact` | `group_contact(groups, *, key="w", split=None)` | The contact of each group of vertices with everything outside it, and its number of partners. |

`gene_anchors` returns a `DataFrame` with columns `gene` (the gene record row,
into `genes.genes`), `gene_name` and `row` (the CRE row, into `A.loci`),
ordered by gene, then CRE start; genes without a CRE have no row. Two genes
that share a name are two keys. `mode` is as in `near` (default `"center"`:
the CRE centre must be in the window); `linked=False` includes CREs without
edges. Windows are clipped at chromosome ends when the `Genome` has sizes.
The genes meet the CREs through the naming check (another style raises
`ValueError`; genes on chromosomes the CREs lack give a `UserWarning` with
the count).

`gene_links` has one row per anchor CRE of a gene (`role == "anchor"`) and
one per partner (`role == "partner"`: a vertex outside the gene's anchors,
joined to one of them by an edge), anchors first, then partners by row.
`contact` is the sum of `ep[key]` over the edges from the gene's anchors to
that partner; `share` is `contact` over the summed contact of the gene's
partners. Anchor rows hold NaN in these columns. With `activity` (one finite,
non-negative value per CRE, or the name of a vertex column, for example
H3K27ac signal) the column `abc` is added: `activity × share`, normalised to
sum 1 over the gene's partners, the activity-by-contact score with the
graph's contact. A missing `ep[key]`, an unknown vertex column or an invalid
`activity` raises `ValueError`.

`group_contact` takes `{name: rows}` or a sequence of row arrays (groups may
overlap, for example the anchor CREs of each gene). It returns one row per
group, in input order: `group`, `contact` (the sum of `ep[key]` over the edges
from the group to vertices outside it) and `n_partners` (the distinct
vertices outside it that it touches). With `split`, the name of a vertex
column that flags the partners, there is one row per group and flag value,
`False` before `True`, with the flag value in a column `split`.

```python
A.gene_anchors(genes, r=1000)
# ->    gene gene_name  row
#    0     0    GENE_A    0
#    1     0    GENE_A    1
#    2     1    GENE_B    4
A.gene_anchors(genes, r=1000, mode="overlap", linked=False)
# ->    gene gene_name  row
#    0     0    GENE_A    0
#    1     0    GENE_A    1
#    2     1    GENE_B    3
#    3     1    GENE_B    4
A.gene_links(genes, r=1000)
# ->    gene gene_name  row     role  contact     share
#    0     0    GENE_A    0   anchor      NaN       NaN
#    1     0    GENE_A    1   anchor      NaN       NaN
#    2     0    GENE_A    2  partner      6.0  0.333333
#    3     0    GENE_A    4  partner      3.0  0.166667
#    4     0    GENE_A    5  partner      9.0  0.500000
#    5     1    GENE_B    4   anchor      NaN       NaN
#    6     1    GENE_B    1  partner      3.0  1.000000
A.gene_links(genes, r=1000, activity=[1.0, 2.0, 4.0, 1.0, 1.0, 2.0, 1.0])
# ->    gene gene_name  row     role  contact     share       abc
#    0     0    GENE_A    0   anchor      NaN       NaN       NaN
#    1     0    GENE_A    1   anchor      NaN       NaN       NaN
#    2     0    GENE_A    2  partner      6.0  0.333333  0.533333
#    3     0    GENE_A    4  partner      3.0  0.166667  0.066667
#    4     0    GENE_A    5  partner      9.0  0.500000  0.400000
#    5     1    GENE_B    4   anchor      NaN       NaN       NaN
#    6     1    GENE_B    1  partner      3.0  1.000000  1.000000
ga = A.gene_anchors(genes, r=1000)
groups = {name: g["row"].to_numpy() for name, g in ga.groupby("gene_name")}
A.group_contact(groups)
# ->     group  contact  n_partners
#    0  GENE_A     18.0           3
#    1  GENE_B      3.0           1
A.vp["is_promoter"] = A.vp.annot == "Promoter-TSS"
A.group_contact(groups, split="is_promoter")
# ->     group  split  contact  n_partners
#    0  GENE_A  False     15.0           2
#    1  GENE_A   True      3.0           1
#    2  GENE_B  False      0.0           0
#    3  GENE_B   True      3.0           1
```

---

## Hubs: strength, elbow, prime_hubs
{: .sec-navy }

| Method | Signature | One line |
|---|---|---|
| `A.strength` | `strength(key="w", name="strength", *, verbose=True)` | `vp[name]` = sum of incident `ep[key]` per vertex (node strength). |
| `A.elbow` | `elbow(key, *, verbose=True)` | Slope-1 knee on the sorted `vp[key]` curve; returns `(cutoff, uids sorted by value, descending)`. |
| `A.prime_hubs` | `prime_hubs(key="w", gene="gene", *, verbose=True)` | Marks the vertices above the knee of node strength: `vp.primehub` and `vp.primehub_rank`. Returns `self`. |

`prime_hubs` needs `vp.annot` and `vp[gene]` (run `annotate` first) and
raises `ValueError` without them. Its strength column is `"strength"` for
`key="w"`, otherwise `"strength_" + key`; it computes and stores that column
when it is missing. `vp.primehub` is `True` for the top `cutoff` rows of
`elbow`; `vp.primehub_rank` is each row's 1-based position in descending
strength (every row with strength above 0, hubs or not), and −1 for the
others. Read the hubs and their genes from those columns. The knee is the
same slope-1 rule as [`se.knee`]({{ '/api/signal/' | relative_url }}#knee),
so super-enhancers and hubs are cut the same way; a curve without a knee
gives `knee`'s `UserWarning`, passed on by `elbow` and `prime_hubs`.

```python
A.strength()
# -> [INFO] Summed ep.w → vp.strength (node strength).
A.vp.strength.tolist()
# -> [15.0, 3.0, 6.0, 0.0, 3.0, 13.0, 4.0]
A.elbow("strength")
# -> [INFO] Slope-1 on vp.strength (value≈6 at cutoff): cutoff at 3/6 (50.0%)
#    (3, ['chr1:900-1100(+)', 'chr2:500-600(+)', 'chr1:4900-5100(+)', 'chr2:5000-5100(+)', 'chr1:1900-2100(-)', 'chr1:10900-11100(-)'])
A.prime_hubs(verbose=False)
A.vp.primehub.tolist(), A.vp.primehub_rank.tolist()
# -> ([True, False, True, False, False, True, False], [1, 5, 3, -1, 6, 2, 4])
hubs = np.flatnonzero(A.vp.primehub)
sorted(set(A.vp.gene[hubs]) - {""})
# -> ['GENE_A']
```

---

## Graph algorithms
{: .sec-navy }

Graph algorithms run on graph-tool. Results are numpy arrays aligned to the
`Loci` rows (unlinked rows included) and are also stored as vertex columns.

| Method | Signature | One line |
|---|---|---|
| `A.graph` | `graph(vprops=())` | The cached undirected `graph_tool.Graph`: vertex `i` = row `i`, every edge, the edge columns as edge properties, the numeric vertex columns named in `vprops` copied too. |
| `A.components` | `components(name="component")` | Connected component per vertex (`-1` for unlinked rows), numbered by first row; stored as `vp[name]`. |
| `A.pagerank` | `pagerank(weight=None, *, damping=0.85, name="pagerank")` | PageRank per vertex (`weight` = an edge column, an array per edge, or `None`); stored as `vp[name]`. |
| `A.to_scipy` | `to_scipy(weight="w")` | Symmetric CSR adjacency over the Loci rows (`weight=None`: 1 per edge). A missing column raises `ValueError`. |

`graph()` builds the graph-tool graph on its first call and returns the same
object afterwards; every call writes the current `ep` columns into it.
`add_mcool`, `normalize` and `prune` drop it, so the next call builds it again.
Other graph libraries read `edges_frame()` / `to_arrow()`, `vertices_frame()`
and `to_scipy()`.

```python
A.components().tolist()
# -> [0, 1, 0, -1, 1, 0, 0]
A.pagerank("w").round(4).tolist()
# -> [0.2438, 0.1626, 0.1073, 0.0244, 0.1626, 0.2179, 0.0814]
g = A.graph()
type(g).__module__, g.num_vertices(), g.num_edges(), list(g.ep.keys())
# -> ('graph_tool', 7, 4, ['w', 'd', 'w_bal', 'n'])
A.to_scipy("w")[0, 2]
# -> np.float64(6.0)
A.to_scipy("nope")
# -> ValueError: edge column 'nope' not found; have: w, d, w_bal, n
```

---

## Tables out
{: .sec-green }

| Method | Returns | One line |
|---|---|---|
| `A.edges_frame()` | `DataFrame` | One row per edge: `src`, `tgt`, `uid1`, `uid2`, `chrom1`, `chrom2`, `cis` + every edge column. |
| `A.to_pandas()` | `DataFrame` | Same as `edges_frame()`. |
| `A.to_polars()` | `polars.DataFrame` | The edge table through Arrow. |
| `A.to_arrow()` | `pyarrow.Table` | The edge table. |
| `A.columns` | `list` | Column names of the edge table. |
| `A.shape` | `(n_links, n_columns)` | |
| `A.head(n=5)`, `A.tail(n=5)` | `DataFrame` | First / last edges. |
| `A.describe(*, by=None, key=None)` (alias `summary()`) | `DataFrame` | Name, loci, linked loci, edges (cis / trans / blocks), edge and vertex columns. `key` adds the quartiles of an edge column; `by` gives one column per value of a vertex column, each the summary of `subgraph(vp=by, values=v)`. |
| `A.vertices_frame(linked=True)` | `DataFrame` | One row per vertex with links (`linked=False`: every row): coordinates, uid and every vertex column, indexed by row. |
| `A.to_frame()` | `DataFrame` | Linked vertices: `uid` + vertex columns. |
| `iter(A)` | | Yields `(src row, tgt row)` per edge. |
| `A._repr_html_()` | | Notebook summary. |

The Arrow C stream, `__dataframe__` and narwhals protocols come from the same
`to_arrow()`, so `pl.DataFrame(A)`, `duckdb.sql("select * from A")`,
seaborn, plotly and altair take an `Architecture` as it is.

```python
A.shape, A.columns
# -> ((4, 11), ['src', 'tgt', 'uid1', 'uid2', 'chrom1', 'chrom2', 'cis', 'w', 'd', 'w_bal', 'n'])
A.to_polars()
# -> shape: (4, 11)
#    ┌─────┬─────┬───────────────────┬─────────────────────┬───┬─────┬────────┬───────┬──────────┐
#    │ src ┆ tgt ┆ uid1              ┆ uid2                ┆ … ┆ w   ┆ d      ┆ w_bal ┆ n        │
#    │ --- ┆ --- ┆ ---               ┆ ---                 ┆   ┆ --- ┆ ---    ┆ ---   ┆ ---      │
#    │ i32 ┆ i32 ┆ str               ┆ str                 ┆   ┆ f64 ┆ f64    ┆ f64   ┆ f64      │
#    ╞═════╪═════╪═══════════════════╪═════════════════════╪═══╪═════╪════════╪═══════╪══════════╡
#    │ 0   ┆ 2   ┆ chr1:900-1100(+)  ┆ chr1:4900-5100(+)   ┆ … ┆ 6.0 ┆ 4000.0 ┆ 1.5   ┆ 1.124534 │
#    │ 1   ┆ 4   ┆ chr1:1900-2100(-) ┆ chr1:10900-11100(-) ┆ … ┆ 3.0 ┆ 9000.0 ┆ 0.75  ┆ 1.077749 │
#    │ 5   ┆ 6   ┆ chr2:500-600(+)   ┆ chr2:5000-5100(+)   ┆ … ┆ 4.0 ┆ 4500.0 ┆ 1.0   ┆ 0.823993 │
#    │ 0   ┆ 5   ┆ chr1:900-1100(+)  ┆ chr2:500-600(+)     ┆ … ┆ 9.0 ┆ inf    ┆ 2.25  ┆ 1.0      │
#    └─────┴─────┴───────────────────┴─────────────────────┴───┴─────┴────────┴───────┴──────────┘
A.describe(key="w")
# ->                                                                       value
#    name                                                               Skeleton
#    loci (vertices)                                                           7
#    loci with links                                                           6
#    edges                                                                     4
#    cis edges                                                                 3
#    trans edges                                                               1
#    cis blocks (chromosomes)                                                  2
#    edge columns                                                 w, d, w_bal, n
#    vertex columns            annot, gene, is_promoter, strength, primehub, ...
#    w min                                                                   3.0
#    w 25 %                                                                 3.75
#    w median                                                                5.0
#    w 75 %                                                                 6.75
#    w max                                                                   9.0
A.describe(by="annot").loc[["loci with links", "edges", "cis edges"]]
# ->                 3UTR Intergenic Promoter-TSS
#    loci with links    0          2            2
#    edges              0          1            1
#    cis edges          0          1            1
A.vertices_frame().columns.tolist()
# -> ['chrom', 'start', 'end', 'strand', 'name', 'score', 'uid', 'annot', 'gene', 'is_promoter', 'strength', 'primehub', 'primehub_rank', 'component', 'pagerank']
A.vertices_frame(linked=False).shape
# -> (7, 15)
A.to_frame()
# ->                    uid         annot    gene  is_promoter  strength  primehub  primehub_rank  component  pagerank
#    0     chr1:900-1100(+)  Promoter-TSS  GENE_A         True      15.0      True              1          0  0.243820
#    1    chr1:1900-2100(-)  Promoter-TSS  GENE_A         True       3.0     False              5          1  0.162602
#    2    chr1:4900-5100(+)          3UTR  GENE_A        False       6.0      True              3          0  0.107289
#    3  chr1:10900-11100(-)  Promoter-TSS  GENE_B         True       3.0     False              6          1  0.162602
#    4      chr2:500-600(+)    Intergenic  GENE_A        False      13.0      True              2          0  0.217914
#    5    chr2:5000-5100(+)    Intergenic                False       4.0     False              4          0  0.081383
```

An edge whose two ends carry different values of `vp[by]` falls in no column
of `describe(by=)`; here the three edges between a promoter and a non-promoter
CRE.

---

## Set operations
{: .sec-green }

Both graphs must be built on the *same* `Loci` object; otherwise the
operation raises `ValueError`.

| Expression | Result |
|---|---|
| `A | B` | Union of the edge sets by edge key `(src, tgt)`: `A`'s edges, then `B`'s new ones, in canonical order. An edge in both keeps `A`'s values; the edge columns are `A`'s in order, then `B`'s new ones, 0 on the edges of the graph that lacks them. Vertex columns and `fit` are not carried; `bin_size` is kept when both graphs hold the same value. |
| `A & B` | The edges of `A` that are also in `B`, with `A`'s edge columns and an empty `vp`. |

```python
U = A | B
list(U), U.ep.w.tolist()
# -> ([(0, 2), (1, 4), (5, 6), (0, 5)], [6.0, 3.0, 4.0, 9.0])
list(A & B)
# -> [(0, 2), (1, 4), (0, 5)]
A | Architecture.from_edges(gb.Loci.make("peaks.bed"), [0], [2])
# -> ValueError: A | B needs both graphs on the same Loci object (rows are the join key)
```

---

## Copy, save and load
{: .sec-green }

| Method | Signature | One line |
|---|---|---|
| `A.copy()` | | A new graph with new `ep` and `vp` dicts over the same read-only arrays; adding or replacing a column on the copy leaves `A` unchanged. The `Loci` is shared; `bin_size` is kept, `fit` is not. |
| `A.save` | `save(path)` | Writes a directory: `vertices.parquet` (Loci + `vp:` columns), `edges.parquet` (`src`, `tgt`, `ep:` columns), `meta.json` (name, format, `bin_size`, and `fit` after `normalize`). |
| `Architecture.load` | `load(path, *, genome=None)` | Reads it back; `genome` re-codes the chromosomes into an existing `Genome`. A `meta.json` with another format raises `ValueError`. |

```python
A.save("arch")
sorted(os.listdir("arch"))
# -> ['edges.parquet', 'meta.json', 'vertices.parquet']
back = Architecture.load("arch")
list(back) == list(A), back.loci.equals(A.loci), back.fit == A.fit, back.bin_size
# -> (True, True, True, 200)
```

---

## Drawing
{: .sec-purple }

`A.draw(region, **kw)` calls `genomeblocks.architecture_draw.draw` with the
graph and returns the matplotlib `Axes` it drew on. The CREs of a region
become nodes (merged when closer than `merge_distance`), the edges among them
become lines, and the positions come from the layout. `A.draw_tables(region,
**kw)` returns the node and edge tables `draw` draws, without drawing.

```python
from genomeblocks.architecture_draw import draw, draw_tables

draw(A, region, *,
     layout="spring",                 # 'spring' | 'circular' | 'genomic'
     merge_distance=None,             # merge CREs whose centres are within this many bp
     vertex_size_by=None,             # vertex column name or array (one value per Loci row)
     edge_width_by="w",               # edge column that scales line widths
     vertex_size_range=(40, 400),
     edge_width_range=(0.6, 4.0),
     vertex_color=None,               # a colour, a vertex column name, or an array
     palette="tab10",                 # colormap name or list of colours for string values
     cmap="viridis",                  # for numeric vertex colours
     edge_color="#b8b8b8",
     figsize=(8, 6),
     show_labels=True,
     label_prop="gene",               # vertex column used for node labels
     font_size=8,
     linked_only=True,                # skip CREs without edges
     seed=0,
     title=True,
     ax=None) -> matplotlib.axes.Axes
```

| Argument | Meaning |
|---|---|
| `region` | A region string (`'chr1:1,000-2,000'`, `'chr8:127.5-128.5 Mb'`) or a `Locus`; another type raises `TypeError`. |
| `layout` | `'spring'`: graph-tool's force-directed `sfdp_layout`; `'circular'`; `'genomic'`: nodes on a line at their genomic position, edges as arcs, a browser-like view. |
| `merge_distance` | CREs whose centres are within this many bp become one node; edge weights and size values are summed. |
| `vertex_size_by` | Default: the number of CREs in the node. |
| `vertex_color` | Numbers are mapped through `cmap`; strings get one colour per value from `palette`, in sorted order, and a legend. |
| `label_prop` | Unique non-empty values of that vertex column, joined by `/`; nodes without one are labelled with their coordinates. |
| `seed` | The spring layout's seed: the same seed gives the same layout, and NumPy's global random state is not touched. |
| `ax` | Draw into this Axes; otherwise a new figure is made. |

`draw` raises `ValueError` when the region holds no (linked) CREs or the
layout is unknown. Edges inside a node are dropped and parallel node-to-node
edges are summed.

`draw_tables` takes the arguments of `draw` that set the tables (`layout`,
`merge_distance`, `vertex_size_by`, `edge_width_by`, `vertex_size_range`,
`edge_width_range`, `vertex_color`, `label_prop`, `linked_only`, `seed`); a
styling argument raises `TypeError`. It returns `(nodes, edges)`: nodes with
`node`, `chrom`, `start`, `end`, `n_cres`, `x`, `y`, `size`, `color_value`,
`label`; edges with `node1`, `node2`, `weight` (summed `ep[edge_width_by]`)
and `width`. `draw` with the same arguments draws exactly these tables.

```python
ax = A.draw("chr1:0-12 kb")
ax.get_title()
# -> 'Skeleton: chr1:0-12,000\n4 nodes, 2 edges'
ax = A.draw(gb.Locus("chr1", 0, 12_000), layout="genomic", merge_distance=1500,
            vertex_size_by="strength", vertex_color="annot", palette=["#1b9e77", "#d95f02", "#7570b3"])
ax.get_title()
# -> 'Skeleton: chr1:0-12,000\n3 nodes (4 CREs merged at 1,500 bp), 2 edges'
A.draw("chr2:7,000-8,000")
# -> ValueError: no CREs with links in chr2:7,000-8,000
A.draw(("chr1", 0, 12_000))
# -> TypeError: a region is a string 'chr1:1,000-2,000' or a Locus, not tuple
nodes, edges = A.draw_tables("chr1:0-12 kb", layout="genomic", merge_distance=1500)
nodes
# ->    node chrom  start    end  n_cres        x    y   size color_value   label
#    0     0  chr1    900   2100       2   1500.0  0.0  400.0        None  GENE_A
#    1     1  chr1   4900   5100       1   5000.0  0.0   40.0        None  GENE_A
#    2     2  chr1  10900  11100       1  11000.0  0.0   40.0        None  GENE_B
edges
# ->    node1  node2  weight  width
#    0      0      1     6.0    4.0
#    1      0      2     3.0    0.6
```

For a region view with signal tracks and gene models see
[`browser`]({{ '/api/browser/' | relative_url }}); for a shareable
interactive page of the whole graph see
[`View`]({{ '/api/browser/' | relative_url }}#view) and
[`igv_html`]({{ '/api/browser/' | relative_url }}#igv_html).

---

## `Props`
{: .sec-green }

`genomeblocks.architecture.Props` is a `dict` of read-only numpy arrays with
attribute access: `A.ep.w` is `A.ep["w"]`. It is the type of `A.ep`, `A.vp`,
`Pairs.cols` and the record tables of `Genes`. Every value stored (`p[k] = v`,
`p.k = v`, `update`, `setdefault`) goes through `np.asarray`; an array that is
already read-only is shared, anything else is copied once and the copy is
marked read-only, so the caller's array stays writable. Writing into a stored
array raises `ValueError: assignment destination is read-only`: replace the
column instead. `A.ep` also casts every value to `float64`; other `Props` do
not convert. A missing key read as an attribute raises `AttributeError`, so
`hasattr(p, "k")` works. Keys named like dict methods (`items`, `keys`,
`update`, ...) are read as `p["items"]`. `Props(mapping, *, frozen=())` names
keys that cannot be rebound or removed (`Genes` freezes its index columns);
the graph's `ep` and `vp` have none.

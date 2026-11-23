---
title: Architecture
parent: Design
layout: default
nav_order: 7
---

# Architecture
{: .no_toc }

`Architecture` is a chromatin-contact graph stored as two tables: the CRE
`Loci` are the vertices (row *i* = vertex *i*) and a sorted edge table holds
`src`, `tgt` and the edge columns. Loops make edges, contact counts weigh
them, and graph algorithms run on graph-tool.
{: .fs-5 .fw-300 }

1. TOC
{:toc}

## Two tables
{: .sec-purple }

| Part | What it holds |
|---|---|
| `A.loci` | the CRE `Loci`, genome-sorted; vertex *i* is row *i* |
| `A.src`, `A.tgt` | `int32` row numbers, `src <= tgt`, one entry per edge, each edge once |
| `A.ep` | edge columns: `w` (raw contacts), `d` (distance), `n` (observed / expected), ... `float64` arrays aligned to the edges |
| `A.vp` | vertex columns: `annot`, `gene`, `strength`, `primehub`, `component`, ... arrays aligned to the Loci rows |

```python
import numpy as np
import genomeblocks as gb

cre = gb.Loci.make("peaks.bed")
A = gb.Architecture.make(cre, "loops.bedpe", r=100)
# -> [INFO] 4 loops | 4 with CREs at both anchors (100.0%) | loci=6, links=4 (1 trans)
A.loci is cre
# -> True
A.src, A.tgt
# -> (array([0, 1, 5, 0], dtype=int32), array([2, 4, 6, 5], dtype=int32))
A.degree, A.n_loci, A.n_links, A.n_trans
# -> (array([2, 1, 1, 0, 1, 2, 1]), 6, 4, 1)
```

Because vertex ids are row numbers, every vertex column, annotation and
signal cube built from the same `Loci` lines up with the graph by position:
there is no uid → vertex dictionary. That is why `make` takes the CREs as
they are and raises on an unsorted `Loci` instead of sorting a copy: a sorted
copy would renumber the vertices and misalign every array the caller holds.
Uids are unique in a `Loci`, so `A[uid]` and `A[uid1, uid2]` still work
through `loci.uids` for lookups by name.

Each edge `(src, tgt)` occurs once: the constructor raises on a repeated
edge, and `make`, `from_scipy` and `A | B` never produce one. Every array is
read-only and `loci`, `src` and `tgt` cannot be reassigned, so the cached
block ranges, adjacency and graph cannot go stale; only `prune` replaces the
edge arrays, and it resets the caches.

<figure class="gb-fig"><div class="gb-fig-body">
{% include diagrams/columnar-edges.svg %}
</div><figcaption>
<strong>Views are slices, not copies.</strong> Edges are kept sorted so each chromosome's cis edges form one contiguous block, in natural chromosome order, and every trans edge sits in a final block. <code>A.chrom("chr2")</code>, <code>A.cis</code> and <code>A.trans</code> are slices of the same read-only arrays: writing into an edge column through a view raises <code>ValueError</code>, so no view can change the graph. Views share the vertex columns, so a vertex column assigned on a view is a column of the full graph. <code>A.neighbors</code> reads one adjacency over every edge, trans partners included; <code>A.graph()</code> builds the graph-tool graph from the arrays once and keeps it; <code>A.save</code> writes the vertex and edge tables as parquet.
</figcaption></figure>

- **Canonical order.** The constructor sorts edges by (block, `src`, `tgt`),
  where a cis edge's block is its chromosome's natural rank and every trans
  edge comes after; the block boundaries are found once with `diff` and kept
  internally.
- **Views.** `chrom(c)`, `cis`, `trans`, `region(...)`, `subgraph(rows=,
  vp=, values=)` and `A & B` return an `Architecture` over the same `Loci`
  with a slice (or a selection) of the edge arrays.
- **Neighbours** come from one CSR adjacency over all edges (built on first
  use), so a CRE's trans partners are always included; `neighbors(x)`
  returns them with the edge columns as a DataFrame, for one vertex or a set.

```python
A.chrom("chr1").src, A.cis.n_links, A.trans.src, A.trans.tgt
# -> (array([0, 1], dtype=int32), 3, array([0], dtype=int32), array([5], dtype=int32))
A.neighbors(0)
# ->    row                uid chrom    cis    w       d
# -> 0    2  chr1:4900-5100(+)  chr1   True  0.0  4000.0
# -> 1    5    chr2:500-600(+)  chr2  False  0.0     inf
```

## The pipeline
{: .sec-purple }

<figure class="gb-fig"><div class="gb-fig-body">
{% include diagrams/arch-pipeline.svg %}
</div><figcaption>
<strong>Chained calls, each writing columns.</strong> Edge columns (<code>ep.d</code> from <code>make</code>, <code>ep.w</code> from <code>add_mcool</code>) and vertex columns (<code>vp.annot</code>, <code>vp.gene</code>, <code>vp.strength</code>, <code>vp.primehub</code>, <code>vp.primehub_rank</code>) are plain arrays in two dicts, and every contact-weighted step of the chain reads the raw contact <code>ep.w</code>. <code>normalize</code>, drawn below the chain, is the opt-in step that adds <code>ep.n</code>. Each step reads what an earlier one wrote; a step whose input column is missing raises and names it.
</figcaption></figure>

**Raw contacts by default.** `annotate`, `strength`, `prime_hubs`,
`gene_links`, `group_contact` and `View.loops` read the raw-contact column `w`
unless they are given another column (`key=`, `score=`). Normalisation to observed / expected
is a step the user asks for: `normalize` runs only when called, and no
default reads its column. A distance-normalised weight answers a different
question (which contact is stronger than its distance predicts) and depends
on a power-law fit; a raw count is what the matrix holds. Keeping the
default raw means a result never changes because a fit did.

## From loops to weighted edges
{: .sec-purple }

<figure class="gb-fig"><div class="gb-fig-body">
{% include diagrams/arch-weights.svg %}
</div><figcaption>
<strong>Loops make edges, contact counts weigh them.</strong> <code>make</code> takes every CRE within ± <code>r</code> of each loop anchor's midpoint, links every CRE under one anchor to every CRE under the other and stores their centre distance in <code>ep.d</code>. <code>add_mcool</code> maps each CRE to the cooler bin of its centre and gives each edge the pixel count of its bin pair, divided among the edges that share that pixel. <code>normalize</code>, when called, divides by the expected contact at that distance.
</figcaption></figure>

- **`make(loci, bedpe, r=2500, dmax=1e9, trans=True)`** takes a `Pairs` (or
  reads a BEDPE or Parquet path into one), re-codes the anchors onto the
  CREs' `Genome`, and drops cis loops longer than `dmax` (trans loops stay
  unless `trans=False`). A `Pairs` holds each anchor once, so `make` builds one
  window `[mid − r, mid + r)` per distinct anchor midpoint and lists the CREs
  of all windows in one pass of the rank kernel of `Loci.overlap_pairs` (the
  windows have one width, so they are read as runs, two bisects each). Each
  loop then crosses the CREs of its two windows (a `repeat`-based group
  product), self-pairs are dropped, and `unique` on `lo · n + hi` keys makes
  each CRE pair one edge. `ep.d`, the distance between the two CRE centres
  (`inf` for trans), is filled here, so `prune` needs no normalisation, and
  `A.bin_size` keeps the loops' bin size.
- **`add_mcool(contacts, resolution=, weights=None, diagonal=False, balance=False)`**
  reads each edge's pixel through `Contacts.lookup(A.loci, A.loci,
  pairs=(A.src, A.tgt))`: every CRE goes to the bin holding its centre, the
  pixel key is `(min bin, max bin)`, and the pixel table is read one
  chromosome block of the lower bin at a time, so memory stays bounded and
  trans pixels are found in the same pass. A pixel's count is then split
  across the edges in it (evenly, or in proportion to
  `weights[i] · weights[j]`), so dense clusters of CREs do not multiply one
  contact. Edges with both CREs in one bin, and edges without a pixel, keep
  `w = 0`. See [Sharing a pixel](#sharing-a-pixel).
- **`normalize(source="w", name="n")`** fits `w ≈ C · d^−α` on cis edges with
  positive distance and weight and writes `ep.n = w / E(d)`, reading the
  distance from `ep.d`. The fit needs at least three such edges at two
  distinct distances; without them `normalize` warns (a `UserWarning` naming
  the usable cis-edge count), `A.fit` holds `alpha = NaN` and the cis `n` is
  0. Trans edges have no distance: their expectation is the mean trans
  weight.
- **`prune()`** removes the cis edges whose CREs share a centre (`d = 0`);
  trans edges stay.

```python
A.ep["w"] = np.array([5.0, 3.0, 2.0, 1.0])
A.normalize()
# -> [INFO] Power-law fit: alpha=0.397, C=1.006e+02 on 3 cis edges; 1 trans edges use the mean trans weight → ep.n
A.ep.d, A.ep.n.round(3)
# -> (array([4000., 9000., 4500.,   inf]), array([1.341, 1.11 , 0.562, 1.   ]))
```

`A.ep["w"] = ...` replaces the column; writing into the stored array
(`A.ep["w"][:] = ...`) raises, because the array may be shared with a view
or a copy.

## Sharing a pixel
{: .sec-purple }

A pixel is the finest thing a cooler measures, and CREs are smaller than a
bin, so `add_mcool` has to decide which bin a CRE belongs to and who gets a
pixel that several edges fall in. Both choices shape CRE strengths, and with
them the super-hubs. The effect is largest when the CRE set changes: one
sample's graph against a graph on the CREs of several samples.

<figure class="gb-fig"><div class="gb-fig-body">
{% include diagrams/arch-mcool-binning.svg %}
</div><figcaption>
<strong>Which bin a CRE goes to.</strong> <code>a</code> lies inside bin <i>i</i>. <code>b</code> starts in bin <i>i</i>, crosses the boundary, and has its centre in bin <i>i</i> + 1; <code>add_mcool</code> reads its pixels from the row of the bin that holds its centre.
</figcaption></figure>

**Binning.** A CRE goes to the bin that holds its centre, the bin rule of
`Contacts.lookup`. On ATAC-seq CREs (median ~950 bp) 23% cross a 5 kb
boundary and 11% have their centre in another bin than their start. Binning
by centre puts 89–90% of counted edges on a pixel FitHiChIP called as a loop,
against 82–83% for binning by start. Binning alone fixes neither problem
below.

<figure class="gb-fig"><div class="gb-fig-body">
{% include diagrams/arch-mcool-split.svg %}
</div><figcaption>
<strong>The equal split, its dilution in a union graph, and the peak mask.</strong> Every CRE pair of two bins is usually an edge, so the equal split gives each CRE the pixel count divided by the CREs in its own bin. A CRE with no peak in the sample still counts, so in a union graph it takes half of its neighbour's reads; <code>weights=</code> set to the sample's peak mask hands the pixel to the edges between CREs with a peak.
</figcaption></figure>

**The equal split.** Within one graph the equal split conserves contact
exactly: the edge weights sum to the counts of the pixels they touch. But the
denominator is the number of edges the skeleton puts in the pixel, so it
depends on the CRE set. On H3K27ac HiChIP of naive CD4, Th17 and Treg cells,
a union graph (the CREs with a peak in any of the three states, the loops of
all three) shares 3.5–4.3% of each state's contact with edges that touch a
CRE closed in that state. Those edges land on a few CREs: 42 of the 43
super-hubs Th17 loses between its own graph and the union have such a CRE in
their 5 kb bin and keep 0.54× of their strength (median). `weights=` with
the state's peak mask removes that loss and leaves each state's own graph
as it is, since every CRE of an own graph has a peak.

<figure class="gb-fig"><div class="gb-fig-body">
{% include diagrams/arch-mcool-diagonal.svg %}
</div><figcaption>
<strong>The self-contact pixel.</strong> A loop between adjacent bins has the two bins as anchor windows; a CRE crossing the boundary (<code>y</code>) sits under both, and when the centres of both CREs of an edge (<code>x–y</code>) fall in one bin, the edge's pixel is the bin's self-contact, which <code>diagonal=False</code> leaves at 0.
</figcaption></figure>

**The diagonal.** About 9% of FitHiChIP loops at 5 kb join adjacent bins.
The edges they produce between two CREs of one bin are 0.2–0.3% of the
T-cell edges but carry ~10% of the contact (median self-contact 1,100–1,800
reads against 15 for a counted pixel), and 17–22% of the super-hubs take more
than half of their strength from them. A union graph adds the other states'
adjacent-bin loops, which lifts the knee for everyone else. `diagonal=False`
(the default) gives these edges 0.

<figure class="gb-fig"><div class="gb-fig-body">
{% include diagrams/arch-mcool-rules.svg %}
</div><figcaption>
<strong>Seven rules on the T-cell graphs.</strong> Super-hubs = slope-1 knee on CRE strength; "lost" = own-graph super-hubs that are not super-hubs of the union graph (naive / Th17 / Treg). Conservation = summed edge weight over the summed counts of the pixels touched. Every row bins each CRE by its start, except the centre-binning row; the reference is the equal split that also reads the self-contact pixel.
</figcaption></figure>

The comparison below bins every CRE by its start, except the centre-binning
row; the reference is the equal split that also reads the self-contact
pixel.

| rule | super-hubs lost, N / Th17 / Treg | contact conserved | own graphs vs the reference |
|---|---|---|---|
| equal split, self-contact read (reference) | 76 / 43 / 171 | yes | same |
| no split | 0 / 3 / 2 | +19–27% | 24–32% of super-hubs move |
| each pixel once per CRE | 68 / 51 / 0 | +9–13% | 15–37% move |
| centre binning | 30 / 31 / 49 | yes | 21–26% move |
| ATAC-weighted shares, self-contact read | 31 / 25 / 18 | yes | 5–17% move |
| peak mask, self-contact read | 35 / 0 / 121 | yes | same |
| peak mask, no self-contact | **8 / 0 / 7** | yes | 14–29% move |

The two rules that remove the dilution without double counting are the ones
`add_mcool` offers. The peak mask needs the sample's peaks, which only the
caller has, so `weights=None` stays the default. The self-contact is never a
loop pixel, so `diagonal=False` is the default. In the T-cell graphs the two
together turn 76 / 43 / 171 lost super-hubs into 8 / 0 / 7, and the IKZF2
promoter in Treg (two CREs in one bin, 2,180 counts each in the union) clears
the union cut-off (2,012). `add_mcool` bins by centre, the rule
`Contacts.lookup` uses for every caller; the table was measured with start
binning and has not been re-run with centre binning. The script and these
numbers are in `benchmarks/bench_mcool_split.py` and
`benchmarks/results/mcool_split.json`. The script also runs the comparison on
a seeded synthetic pair of samples: with the equal split ~255 own CREs are
weaker in the union, and the ~360 that share a bin with a CRE closed in the
sample keep 0.62–0.67× of their own-graph strength; with the peak mask 1–2 are
weaker and those ~360 keep 1.11–1.21×.

## Genes and hubs
{: .sec-purple }

<figure class="gb-fig"><div class="gb-fig-body">
{% include diagrams/arch-hubs.svg %}
</div><figcaption>
<strong>Contacts assign genes; strength finds hubs.</strong> <code>annotate</code> labels each CRE with its region class (see <a href="{{ '/design/genes/' | relative_url }}">Genes</a>). A promoter CRE takes its nearest gene. Every other CRE takes the gene of the promoter it contacts most strongly, by the edge column <code>key</code> (raw contact <code>w</code> by default), cis or trans. <code>strength</code> sums each vertex's incident <code>ep[key]</code>. <code>prime_hubs</code> ranks CREs by that strength, cuts at the point where the scaled curve's slope reaches 1, and stores the hubs in <code>vp.primehub</code> and every rank in <code>vp.primehub_rank</code>.
</figcaption></figure>

- `annotate(genes)` is `genes.labels(A.loci)` plus `genes.nearest` on the
  promoter rows; the gene assignment is vectorised over the edge arrays: one
  `lexsort` by (vertex, −weight) and the first row per vertex wins. Use a
  different `name=` per weight key (`key="n", name="gene_n"`) to keep several
  assignments side by side.
- `strength(key)` is two `bincount`s over `src` and `tgt`.
- `elbow(key)` / `prime_hubs` use `se.knee`, the same slope-1 rule on the
  smoothed, 0–1-scaled ranked curve that `call_se` uses for super-enhancers.
  `prime_hubs` stores its answer as vertex columns (`vp.primehub`,
  `vp.primehub_rank`) and returns the graph, so hubs are filtered, saved and
  drawn like any other column.
- `gene_anchors(genes, r=5000)` finds the linked CREs around every gene's
  start in one pair-listing pass (the windows have one width, so they are
  read as runs) and returns one row per (gene record, CRE) pair, keyed by the
  gene's record row so that two genes with one name stay apart.
  `gene_links` adds each anchor's partners through `neighbors`, with their
  contact and share; `group_contact` sums the contact of a set of vertices
  with everything outside it.

```python
genes = gb.Genes.make("genes.gtf")
A.annotate(genes, verbose=False)
A.strength(verbose=False)
A.vp.annot[:3], A.vp.gene
# -> (array(['Promoter-TSS', 'Promoter-TSS', '3UTR'], dtype=object), array(['GENE_A', 'GENE_A', 'GENE_A', 'GENE_B', 'GENE_B', 'GENE_A', ''], dtype=object))
A.gene_anchors(genes, r=5000)
# ->    gene gene_name  row
# -> 0     0    GENE_A    0
# -> 1     0    GENE_A    1
# -> 2     0    GENE_A    2
# -> 3     1    GENE_B    4
```

The chr2 CRE in row 5 is Intergenic and gets GENE_A through its trans edge
to the GENE_A promoter: assignments follow every edge, whatever the block.

## Graph algorithms on graph-tool
{: .sec-purple }

Nothing in the tables depends on a graph library. When an algorithm needs a
graph object, `A.graph()` builds one graph-tool `Graph` from the arrays
(vertex *i* = Loci row *i*, unlinked rows included, every edge, edge columns
as edge properties, numeric vertex columns on request), caches it, and
writes the current edge columns into it on every call; `add_mcool`,
`normalize` and `prune` drop it. One engine means one set of answers:
`components` numbers each component by its first row (rows without links get
−1), and `pagerank` runs graph-tool's PageRank with a convergence tolerance
of `1e-10`; both return one value per Loci row and store it as a vertex
column.

```python
A.components()
# -> array([ 0,  1,  0, -1,  1,  0,  0])
A.pagerank("w").round(4)
# -> array([0.2178, 0.1626, 0.1786, 0.0244, 0.1626, 0.1466, 0.1074])
type(A.graph()).__module__
# -> 'graph_tool'
```

Other libraries read the tables: `edges_frame()` / `to_arrow()` for the
edges, `vertices_frame()` for the vertices, and `to_scipy(weight)` for a
symmetric CSR adjacency.

## Drawing a region
{: .sec-purple }

`A.draw(region, layout="spring" | "circular" | "genomic",
merge_distance=None, vertex_size_by=, vertex_color=, edge_width_by="w")`
(`architecture_draw.draw`) takes the linked CREs of a region from
`loci.overlap_rows`, optionally merges CREs closer than `merge_distance`
into one node, sums parallel edges, places the nodes and draws nodes and
edges with plain matplotlib. The genomic layout puts nodes on a line at their
position and edges as arcs, a browser-like view. The spring layout is
graph-tool's `sfdp_layout`; its start positions come from a local
`np.random.default_rng(seed)`, so the same `seed` gives the same picture in
every process and NumPy's global random state is never touched.
`draw_tables` returns the node and edge tables `draw` draws, so a figure's
numbers can be checked or drawn elsewhere.

```python
ax = A.draw("chr1:0-12 kb", layout="genomic")
ax.get_title().splitlines()[-1]
# -> '4 nodes, 2 edges'
ax = A.draw("chr1:0-12,000", merge_distance=1500, vertex_size_by="strength", vertex_color="annot")
ax.get_title().splitlines()[-1]
# -> '3 nodes (4 CREs merged at 1,500 bp), 2 edges'
```

## Tables out, storing and combining
{: .sec-purple }

- **As a table** an `Architecture` is its edge table: `shape`, `columns`,
  `head()`, `describe()`, `to_pandas()` / `edges_frame()` (`src`, `tgt`,
  uids, chromosomes, `cis`, edge columns), `to_polars`, `to_arrow` and the
  `TableMixin` protocols. `vertices_frame()` is the vertex side with every
  `vp` column.
- **`from_edges(loci, src, tgt, **ep)`, `from_frame(loci, df)`,
  `from_scipy(loci, M)`** build a graph from arrays, an edge table (rows or
  uids) or a sparse matrix.
- **`save(dir)` / `load(dir)`** write `vertices.parquet` (the Loci plus
  `vp:` columns), `edges.parquet` (`src`, `tgt`, `ep:` columns) and
  `meta.json` (name, format, `bin_size`, and the `normalize` fit), readable
  from pandas, polars or R.
- **`G | H`, `G & H`** combine graphs on the same `Loci` object by edge key;
  rows are the join key, so every vertex-aligned array stays aligned.
  `copy()` gives new column dicts over the same read-only arrays: there is
  nothing to copy, and adding a column to the copy leaves the original as
  it was.

```python
B = gb.Architecture.from_frame(cre, A.edges_frame())
list(B) == list(A)
# -> True
A.save("arch")
back = gb.Architecture.load("arch")
list(back) == list(A), list(back.vp), back.fit == A.fit
# -> (True, ['annot', 'gene', 'strength', 'component', 'pagerank'], True)
import polars as pl
pl.DataFrame(A).shape
# -> (4, 10)
```

## Costs
{: .sec-purple }

- **`make`:** one pair listing of the distinct anchor windows against the
  CREs, one group cross product, one `unique`; no Python loop over loops.
- **`add_mcool`:** one pass over the pixel table, chromosome block by block,
  with a `searchsorted` per block.
- **`normalize`, `strength`, `annotate`:** a `curve_fit` on the cis edges,
  `bincount`s, one `lexsort` over the edges.
- **Views:** two offsets, no copy; the adjacency is one `argsort` of
  `2 · n_links` entries, built once.
- **Graph algorithms:** graph-tool's cost plus one array copy in and out;
  the graph object is cached.

Measured numbers are on the [Benchmarks]({{ '/benchmarks/' | relative_url }}) page.

---
title: Architecture
parent: User Guide
layout: default
nav_order: 4
---

# Architecture
{: .no_toc }

Chromatin-contact networks as two tables: build from loops, weigh the edges
with contacts from a `.cool` / `.mcool`, annotate vertices with gene context,
find hub CREs and their genes, link elements to genes, and run graph
algorithms on graph-tool.
{: .fs-5 .fw-300 }

## Table of contents
{: .no_toc .text-delta }

1. TOC
{:toc}

---

## What it is
{: .sec-purple }

`gb.Architecture` is a graph stored as two tables that share one key:

| Table | What it holds | Key |
|---|---|---|
| vertices | a [`Loci`]({{ '/guide/loci/' | relative_url }}), `A.loci`, plus vertex columns in `A.vp` | row number: vertex *i* is `A.loci` row *i* |
| edges | `A.src`, `A.tgt` (int32 row numbers, `src <= tgt`) plus edge columns in `A.ep` | edge number |

Because vertices *are* Loci rows, a signal cube, a motif matrix or any other
array built from the same Loci lines up with the vertex columns by position.
There is no uid-to-vertex dictionary, and uids are unique, so a uid names one
vertex.

The edge columns the pipeline creates:

| Edge column | Set by | Meaning |
|---|---|---|
| `ep.w` | `make` (zeros), `add_mcool` | raw contact weight |
| `ep.d` | `make` | genomic distance between the two CRE centres; `inf` for trans edges |
| `ep.n` | `normalize`, when you ask for it | observed / expected weight |

The vertex columns the pipeline creates: `vp.annot` and `vp.gene`
(`annotate`), `vp.strength` (`strength`), `vp.primehub` and
`vp.primehub_rank` (`prime_hubs`), `vp.component` (`components`),
`vp.pagerank` (`pagerank`). `A.ep.w` and `A.ep["w"]` are the same thing.
Every array the graph holds is read-only: you replace a column
(`A.vp["x"] = arr`), you never edit one in place.

Edges are kept sorted so that the cis edges of each chromosome form one
contiguous block in genome order, followed by one block of trans edges:

```
| cis chr1 | cis chr2 | ... | cis chrX | trans |
```

The views below are zero-copy slices of those blocks. As a table the
Architecture is its edge table: `shape`, `columns`, `head()`, `describe()`,
`to_pandas()` / `to_polars()` / `to_arrow()`, and the Arrow and dataframe
protocols, so `pl.DataFrame(A)` or `duckdb.sql("select * from A")` work as
they are. `len(A)` counts the vertices with at least one edge.

<figure class="gb-fig"><div class="gb-fig-body">
{% include diagrams/columnar-edges.svg %}
</div><figcaption>
<strong>Views are slices.</strong> Edges are stored sorted by block, each chromosome's cis edges together and the trans edges last, so <code>A.chrom('chr2')</code>, <code>A.cis</code> and <code>A.trans</code> are slices of the same arrays, not copies. Every array is read-only, so writing into an edge column through a view raises <code>ValueError</code> instead of changing the graph. Neighbour lookups use one adjacency over every block, so a trans partner is never missed; <code>A.graph()</code> builds the graph-tool graph from the arrays on its first call and keeps it; <code>A.save</code> writes vertices and edges as parquet.
</figcaption></figure>

{: .note }
> The core pipeline is small: **make → add_mcool → annotate → strength →
> prime_hubs**. Every contact-weighted step reads the raw-contact column `w`
> unless you pass another `key=`; `normalize` (observed / expected) is a step
> you add when you want it. Drawing lives in `genomeblocks.architecture_draw`
> (reached as `A.draw`), so the graph object stays free of matplotlib.

<figure class="gb-fig"><div class="gb-fig-body">
{% include diagrams/arch-pipeline.svg %}
</div><figcaption>
<strong>Each call writes columns.</strong> <code>make</code> builds the vertex and edge tables, fills <code>ep.d</code> and keeps <code>A.bin_size</code>; <code>add_mcool</code> fills <code>ep.w</code>, the raw contact; <code>annotate</code> writes <code>vp.annot</code> and <code>vp.gene</code>; <code>strength</code> sums <code>ep.w</code> per vertex into <code>vp.strength</code>; <code>prime_hubs</code> reads that column back and marks the hubs in <code>vp.primehub</code> and <code>vp.primehub_rank</code>. <code>normalize</code>, drawn below the chain, runs only when you call it and adds <code>ep.n</code>, which no default reads. Every method returns the object, so the chain reads top to bottom.
</figcaption></figure>

---

## Build from loops
{: .sec-purple }

`Architecture.make` assumes you already have a CRE catalogue. Each distinct
loop anchor is matched once to the CREs within `±r` bp of its midpoint; every
(CRE at anchor 1, CRE at anchor 2) pair of a loop becomes one edge. A CRE
pair joined by several loops is one edge.

```python
import genomeblocks as gb

cre = gb.Loci.make("peaks.bed")
A = gb.Architecture.make(cre, "loops.bedpe", r=100)        # r: bp around each anchor midpoint (default 2500)
# -> [INFO] 4 loops | 4 with CREs at both anchors (100.0%) | loci=6, links=4 (1 trans)
A
# -> Architecture(name='Skeleton', loci=6, links=4 [3 cis · 1 trans], edge_props=[w, d], vertex_props=[])
```

| arg | meaning |
|---|---|
| `loci` | the CREs: a genome-sorted `Loci`, which becomes `A.loci` as it is |
| `bedpe` | a [`Pairs`]({{ '/guide/bedpe/' | relative_url }}), a BEDPE path or a `.parquet` path written by `Pairs.save`; a frame goes through `Pairs.from_frame` first |
| `r` | radius (bp) around each anchor midpoint to catch CREs (default 2500) |
| `dmax` | skip **cis** loops whose anchor midpoints are farther apart than this (default 1e9) |
| `trans` | keep inter-chromosomal loops (default `True`) |
| `name` | the graph's name, shown in `repr` and plot titles (default `'Skeleton'`) |

The Loci must be in genome order, so that vertex numbers are its rows;
`Loci.make` sorts by default, and an unsorted Loci raises a `ValueError` that
tells you to call `.sort()` first. The loops' chromosome names must follow the
CREs' naming style (`chr1` against `1` raises and names
`Loci.rename_chroms`). `A.bin_size` keeps the bin size of the loops.

Right after `make`, `A.ep.w` is all zeros and `A.ep.d` holds the distances.
Read the edges:

```python
A.head()
# ->    src  tgt               uid1                 uid2 chrom1 chrom2    cis    w       d
# -> 0    0    2   chr1:900-1100(+)    chr1:4900-5100(+)   chr1   chr1   True  0.0  4000.0
# -> 1    1    4  chr1:1900-2100(-)  chr1:10900-11100(-)   chr1   chr1   True  0.0  9000.0
# -> 2    5    6    chr2:500-600(+)    chr2:5000-5100(+)   chr2   chr2   True  0.0  4500.0
# -> 3    0    5   chr1:900-1100(+)      chr2:500-600(+)   chr1   chr2  False  0.0     inf
list(A)                      # (src, tgt) row pairs
# -> [(0, 2), (1, 4), (5, 6), (0, 5)]
A.degree                     # one value per Loci row
# -> array([2, 1, 1, 0, 1, 2, 1])
A.n_links, A.n_trans, A.n_loci
# -> (4, 1, 6)
```

### Other constructors

```python
# from vertex rows: src[k]–tgt[k] is edge k; keyword arrays become edge columns
B = gb.Architecture.from_edges(cre, [0, 0, 1], [2, 5, 4], w=[5.0, 2.0, 6.0])

# from an edge table (pandas / polars / arrow) with src / tgt rows or uid1 / uid2
B = gb.Architecture.from_frame(cre, A.edges_frame())
B = gb.Architecture.from_frame(cre, A.edges_frame()[["uid1", "uid2", "w"]])

# from a square sparse matrix over the Loci rows (upper triangle read)
B = gb.Architecture.from_scipy(cre, A.to_scipy("w"), weight="w")
```

`from_frame` reads what `edges_frame()` writes: every other numeric column
becomes an edge column. A uid that is not in the Loci raises, and so does an
edge given twice: sum the weights of each edge first.

---

## Adding Hi-C weights
{: .sec-purple }

```python
A.add_mcool("hic.cool")
# -> [INFO] Set distributed weights for 4/4 edges from hic.cool at 1000 bp. [w]
# -> UserWarning: the loops' bin size is 200 bp but the matrix resolution is 1000 bp
A.ep.w
# -> array([6., 3., 4., 9.])
```

Each CRE is assigned to the bin holding its centre; the count of the
(bin, bin) pixel the edge spans is shared among the edges that fall in the
same pixel (equally, unless you pass `weights=`; see below), and lands in
`ep.w` (or the `name=` you pass; call it again with another file and name to
stack weights from several experiments). The warning says that the loops
were called on another bin size than the matrix holds; the example loops have
200-bp anchors.

`add_mcool` takes a path or a [`Contacts`]({{ '/guide/bedpe/' | relative_url }}#contact-matrices-contacts),
the handle on one cooler at one resolution. A multi-resolution `.mcool` needs
`resolution=`, which a `Contacts` already carries. Counts are raw by default:
on HiChIP, balancing pulls the acetylated bins, the signal, down.
`balance=True` reads the cooler's `weight` column, and a string another
column.

```python
C = gb.Contacts.open("hic.mcool", resolution=1000)
A.add_mcool(C, name="w_bal", balance=True, verbose=False)
# -> UserWarning: the loops' bin size is 200 bp but the matrix resolution is 1000 bp
A.ep.w_bal
# -> array([1.5 , 0.75, 1.  , 2.25])
```

<figure class="gb-fig"><div class="gb-fig-body">
{% include diagrams/arch-weights.svg %}
</div><figcaption>
<strong>From a loop to a weighted edge.</strong> <code>make</code> links every CRE under one anchor (midpoint ± <code>r</code>) to every CRE under the other, never two CREs under the same anchor, and stores the distance between their centres in <code>ep.d</code>. <code>add_mcool</code> reads the pixel of the two bins that hold the CREs' centres and shares its count equally among the edges in that pixel, so two edges in one 12-count pixel get <code>ep.w = 6</code> each. <code>normalize</code>, when you call it, fits <code>E(d) = C / d^α</code> over the cis edges and stores <code>w / E(d)</code> in <code>ep.n</code>; a trans edge has <code>d = ∞</code> and is divided by the mean trans weight instead.
</figcaption></figure>

### Graphs on the CREs of several samples

A graph built on the CREs of several samples (say, every CRE with a peak in
any of three cell states) holds CREs that are closed in the sample whose
cooler you read. With the equal split, such a CRE takes an equal share of
every pixel it sits in, so an open CRE next to it in the same bin loses half
its reads. Pass the sample's peak mask as `weights=`: the pixel then goes to
the edges between CREs with a peak, and the CRE strengths of the sample's own
graph are kept.

```python
for s, peaks in sample_peaks.items():                       # one cooler per sample, one graph for all
    A.add_mcool(coolers[s], resolution=5000, name=f"w_{s}", weights=A.loci.overlap_any(peaks))
```

<figure class="gb-fig"><div class="gb-fig-body">
{% include diagrams/arch-mcool-split.svg %}
</div><figcaption>
<strong>Who gets a shared pixel.</strong> The equal split gives each of two edges half of a 12-count pixel. In a union graph, CRE <code>b</code> has a peak only in another sample, yet takes half of the reads <code>a</code> had in this sample's own graph. With <code>weights=</code> set to the peak mask, <code>a–c</code> gets all 12 again and the pixel is still handed out once.
</figcaption></figure>

Edges whose two CREs fall in one bin get 0 by default (`diagonal=False`):
their pixel is the bin's self-contact, which in H3K27ac HiChIP at 5 kb is
about a hundred times a loop pixel, and no loop is called inside one bin.
Such edges appear when a CRE crosses the boundary between the two anchors of a
loop between adjacent bins. `diagonal=True` reads them.

<figure class="gb-fig"><div class="gb-fig-body">
{% include diagrams/arch-mcool-diagonal.svg %}
</div><figcaption>
<strong>The self-contact pixel.</strong> A loop between adjacent bins has the two bins as anchor windows. CRE <code>y</code> crosses the boundary, so it sits under both anchors and is linked to <code>x</code> and to <code>z</code>. Its centre lies in bin <i>i</i>, as <code>x</code>'s does, so the edge <code>x–y</code> falls on pixel (<i>i</i>, <i>i</i>), the bin's self-contact, not the loop pixel (<i>i</i>, <i>i</i> + 1); with <code>diagonal=False</code> it gets 0.
</figcaption></figure>

---

## Normalizing to O/E, and pruning
{: .sec-purple }

Observed / expected is a step you ask for. Nothing runs it for you, and no
default reads its column.

```python
A.normalize(source="w", name="n")
# -> [INFO] Power-law fit: alpha=0.802, C=4.143e+03 on 3 cis edges; 1 trans edges use the mean trans weight → ep.n
A.ep.n
# -> array([1.12453365, 1.07774868, 0.8239932 , 1.        ])
A.fit
# -> {'alpha': 0.8023539671771274, 'C': 4142.914000692908}
```

`normalize` fits a power law `w ≈ C · d^-α` over the cis edges with positive
distance and weight, divides each cis weight by its expectation, and stores
the ratio in `ep.n`. The fitted `alpha` and `C` are kept in `A.fit`, which
`save` writes too. Trans edges have no distance: `ep.d` is `inf` for them and
their expectation is the mean trans weight, so a trans `ep.n` reads as "times
the average trans contact". The fit needs at least three cis edges with a
positive weight and distance, at two distinct distances or more. With fewer,
`normalize` issues a `UserWarning` that names the usable cis-edge count,
`A.fit` holds `nan` and the cis `ep.n` is 0.

```python
A.prune()          # drop zero-distance (co-located) cis edges; trans edges stay
# -> [INFO] prune: removed 0 zero-distance edges → 4 edges.
```

`prune` reads `ep.d`, which `make` fills. A graph from `from_edges`,
`from_frame` or `from_scipy` has no `d` column until you set one; `prune`
raises a `ValueError` naming the missing column.

---

## Annotating vertices
{: .sec-purple }

```python
genes = gb.Genes.make("genes.gtf")
A.annotate(genes)
# -> [INFO] Annotated 6 loci: 3 promoter CREs | 2/3 non-promoter CREs assigned to a top-'w' promoter gene → vp.gene.
A.vp.annot
# -> array(['Promoter-TSS', 'Promoter-TSS', '3UTR', 'Promoter-TSS', 'Promoter-TSS', 'Intergenic', 'Intergenic'],
# ->       dtype=object)
A.vp.gene
# -> array(['GENE_A', 'GENE_A', 'GENE_A', 'GENE_B', 'GENE_B', 'GENE_A', ''], dtype=object)
A.annotate(genes, key="n", name="gene_n", verbose=False)     # rank promoter contacts by O/E instead
A.vp.gene_n
# -> array(['GENE_A', 'GENE_A', 'GENE_A', 'GENE_B', 'GENE_B', 'GENE_A', ''], dtype=object)
```

Two-stage gene assignment:

| Vertex column | Value |
|---|---|
| `vp.annot` | region class from the [`Genes`]({{ '/guide/genes/' | relative_url }}) tables: `Promoter-TSS`, `5UTR`, `3UTR`, `Exonic`, `Intronic`, `Intergenic` |
| `vp.gene` | promoter CREs → the gene of their nearest gene start (`genes.nearest`); every other CRE → the gene of its highest-`key` promoter neighbour, cis or trans (`''` if none) |

Both columns have one value per Loci row, including rows without edges. The
default `key="w"` ranks promoter contacts by raw contact; pass a distinct
`name=` per `key` to keep several assignments side by side.

<figure class="gb-fig"><div class="gb-fig-body">
{% include diagrams/arch-hubs.svg %}
</div><figcaption>
<strong>Enhancers take their gene from their strongest promoter contact; hubs are cut at the knee.</strong> <code>annotate</code> gives a promoter CRE the gene of its nearest gene start and every other CRE the <code>vp.gene</code> of the promoter neighbour with the highest <code>ep[key]</code> (raw contact <code>w</code> by default), cis or trans; a CRE with no promoter neighbour gets <code>''</code>. <code>prime_hubs</code> ranks vertices by <code>vp.strength</code>, cuts the [0, 1]-scaled curve where its slope reaches 1, and stores <code>vp.primehub</code> (above the knee) and <code>vp.primehub_rank</code>; the hubs' genes and promoter / enhancer split come from <code>vp.gene</code> and <code>vp.annot</code>.
</figcaption></figure>

---

## Hub genes
{: .sec-purple }

### Node strength: `strength`

```python
A.strength()                         # vp.strength = sum of ep.w per vertex
# -> [INFO] Summed ep.w → vp.strength (node strength).
```

Two `bincount`s over `src` and `tgt`. `strength(key="n", name="strength_n")`
sums observed / expected instead.

### Cutoff: `elbow`

```python
cutoff, uids = A.elbow("strength")
# -> [INFO] Slope-1 on vp.strength (value≈6 at cutoff): cutoff at 3/6 (50.0%)
hub_uids = uids[:cutoff]
hub_uids
# -> ['chr1:900-1100(+)', 'chr2:500-600(+)', 'chr1:4900-5100(+)']
```

Sorts vertices by `vp.strength` descending and finds the **slope-1 knee** of
the normalized curve (the same rule `genomeblocks.se` uses for
super-enhancers). Returns the cutoff and the uids in descending order. A
curve without a knee gives a `UserWarning` that says why.

### Marking the hubs: `prime_hubs`

```python
A.prime_hubs()
# -> [INFO] Prime hubs on vp.strength: 3/6 hubs (1 promoters, 2 enhancers), 1 prime genes → vp.primehub, vp.primehub_rank
import numpy as np
hubs = np.flatnonzero(A.vp.primehub)          # hub rows
hubs, A.vp.primehub_rank[hubs]                # rank 1 = strongest
# -> (array([0, 2, 5]), array([1, 3, 2]))
A.loci.uid[hubs]
# -> array(['chr1:900-1100(+)', 'chr1:4900-5100(+)', 'chr2:500-600(+)'], dtype=object)
promoter_hub = hubs[np.char.startswith(A.vp.annot[hubs].astype(str), "Promoter")]
sorted(set(A.vp.gene[promoter_hub]) - {""}), sorted(set(A.vp.gene[hubs]) - {""})
# -> (['GENE_A'], ['GENE_A'])
```

`prime_hubs` computes the strength column when it is missing (`strength` for
`key="w"`), runs `elbow` on it and stores two vertex columns:
`vp.primehub` (the row is above the knee) and `vp.primehub_rank` (its
1-based place in descending strength, −1 for rows without strength). It
returns the graph, so the hubs, their genes and their promoter / enhancer
split are read from the columns, as above. It needs `vp.annot` and `vp.gene`
from `annotate`. `prime_hubs(key="n")` uses the strength of observed /
expected, stored as `vp.strength_n`.

---

## CREs around a gene, and element–gene links
{: .sec-purple }

```python
A.gene_anchors(genes, r=1000)
# ->    gene gene_name  row
# -> 0     0    GENE_A    0
# -> 1     0    GENE_A    1
# -> 2     1    GENE_B    4
A.gene_anchors(genes, r=1000, mode="overlap", linked=False)
# ->    gene gene_name  row
# -> 0     0    GENE_A    0
# -> 1     0    GENE_A    1
# -> 2     1    GENE_B    3
# -> 3     1    GENE_B    4
```

`gene_anchors(genes, r=5000)` finds, for every gene at once, the linked CREs
within `r` of its start: one row per (gene, CRE) pair, keyed by the gene's
record row (`gene`), so two genes that share a name stay apart. The window
is `[t − r, t + r + 1)` around the start `t` of the gene record (after
`select_isoforms`, of the chosen transcript). `mode="center"` (the default)
keeps CREs whose midpoint is inside the window, `mode="overlap"` those that
intersect it; `linked=False` includes CREs without edges. The single-window
form is `A.near("chr1:0-3,000")`, which returns a Loci.

<figure class="gb-fig"><div class="gb-fig-body">
{% include diagrams/arch-gene-links.svg %}
</div><figcaption>
<strong>From a gene's start to its contacts.</strong> The example of this section: <code>gene_anchors(genes, r=1000)</code> keeps rows 0 and 1, the linked CREs whose centre lies in the window around <code>GENE_A</code>'s start (<code>mode="overlap"</code> would test the interval instead, and <code>linked=False</code> would add CREs without an edge). <code>gene_links</code> adds the CREs in contact with those anchors: rows 2, 4 and 5, with the summed <code>ep.w</code> of their edges to the anchors as <code>contact</code> and its part of the gene's 18.0 as <code>share</code>. <code>group_contact</code> gives the same 18.0 and 3 partners for the group of the two anchors.
</figcaption></figure>

`gene_links` goes one step further: the gene's anchor CREs and every element
in contact with them, with the contact (`ep[key]`, raw by default) and its
share among the gene's partners. Given `activity` (for example H3K27ac
signal per CRE) it adds an activity-by-contact score `abc`.
`group_contact` sums the contact of any groups of vertices, such as the
anchors of each gene, with everything outside them.

```python
A.gene_links(genes, r=1000)
# ->    gene gene_name  row     role  contact     share
# -> 0     0    GENE_A    0   anchor      NaN       NaN
# -> 1     0    GENE_A    1   anchor      NaN       NaN
# -> 2     0    GENE_A    2  partner      6.0  0.333333
# -> 3     0    GENE_A    4  partner      3.0  0.166667
# -> 4     0    GENE_A    5  partner      9.0  0.500000
# -> 5     1    GENE_B    4   anchor      NaN       NaN
# -> 6     1    GENE_B    1  partner      3.0  1.000000
ga = A.gene_anchors(genes, r=1000)
A.group_contact({g: d["row"].to_numpy() for g, d in ga.groupby("gene_name")})
# ->     group  contact  n_partners
# -> 0  GENE_A     18.0           3
# -> 1  GENE_B      3.0           1
```

---

## Views: chromosome, cis, trans, region, subgraph
{: .sec-purple }

Every view is an Architecture over the same Loci and the same vertex columns;
slices of the edge blocks cost nothing. A vertex column written on a view
lands in the parent.

```python
A.chrom("chr1").n_links, A.cis.n_links, A.trans.n_links       # one chromosome, every cis edge, every trans edge
# -> (2, 3, 1)
A.region("chr1:0-6 kb").n_links                     # both ends inside the region
# -> 1
A.region("chr1:0-6 kb", both=False).n_links         # one end inside: trans partners too
# -> 3
A.subgraph(rows=[0, 2, 5]).n_links                  # both ends among these rows
# -> 2
A.subgraph(vp="annot", values="Promoter-TSS").n_links
# -> 1
A.subgraph(mask=A.vp.strength > 5).n_links
# -> 2
for chrom, view in A.chroms():                      # fan out per chromosome
    print(chrom, view.n_links)
# -> chr1 2
# -> chr2 1
```

Regions are written as `'chr1:1,000-2,000'`, `'chr8:127.5-128.5 Mb'` or a
`Locus`.

---

## Neighbours
{: .sec-purple }

```python
A.neighbors(0)                     # partners of one CRE, cis and trans, with the edge columns
# ->    row                uid chrom    cis    w       d  w_bal         n
# -> 0    2  chr1:4900-5100(+)  chr1   True  6.0  4000.0   1.50  1.124534
# -> 1    5    chr2:500-600(+)  chr2  False  9.0     inf   2.25  1.000000
A.neighbors([0, 2])                # partners of a set; edges inside the set are left out
# ->    source  row              uid chrom    cis    w    d  w_bal    n
# -> 0       0    5  chr2:500-600(+)  chr2  False  9.0  inf   2.25  1.0
A["chr1:900-1100(+)"]              # {partner uid: w}
# -> {'chr1:4900-5100(+)': 6.0, 'chr2:500-600(+)': 9.0}
A["chr1:900-1100(+)", "chr1:4900-5100(+)"]   # one edge's columns (None if absent)
# -> {'w': 6.0, 'd': 4000.0, 'w_bal': 1.5, 'n': 1.1245336516005273}
"chr1:900-1100(+)" in A            # True when the CRE has at least one edge
# -> True
A.near("chr1:0-3,000")             # the linked CREs in a window, as a Loci
# -> Loci(n=2, chroms=1)
```

A CRE is named by its row, its uid, or a `Locus` read from the table
(`cre[0]`). Neighbours come from one adjacency index over all edges, so trans
partners are always included.

---

## Graph algorithms
{: .sec-purple }

Graph algorithms run on graph-tool. Results are plain numpy arrays aligned to
the Loci rows and are also stored as vertex columns.

```python
A.components()                     # component per row, -1 without edges -> vp.component
# -> array([ 0,  1,  0, -1,  1,  0,  0])
A.pagerank("n")                    # weighted by an edge column -> vp.pagerank
# -> array([0.2240031 , 0.16260163, 0.12517197, 0.02439024, 0.16260163, 0.20003128, 0.10120015])
```

Components are numbered by their first row. `A.graph()` returns the
graph-tool graph itself, with vertex *i* = Loci row *i*, every edge (cis and
trans), and the edge columns as edge properties; `vprops=` copies numeric
vertex columns too. It is built on the first call and kept; each call writes
the current edge columns into it, and `add_mcool`, `normalize` and `prune`
drop it.

```python
g = A.graph(vprops=["strength"])
g.num_vertices(), g.num_edges(), list(g.vp.keys())
# -> (7, 4, ['strength'])
M = A.to_scipy("n")                # symmetric CSR over the Loci rows; weight=None -> 1 per edge
M.shape, M.nnz
# -> ((7, 7), 8)
```

Other graph libraries read the tables: `edges_frame()` / `to_arrow()` for the
edges, `vertices_frame()` for the vertices, `to_scipy()` for the adjacency.
See [Interoperability]({{ '/interoperability/' | relative_url }}) for what
each export carries.

---

## Tables out
{: .sec-purple }

```python
A.edges_frame()        # one row per edge: src, tgt, uid1, uid2, chrom1, chrom2, cis, edge columns
# ->    src  tgt               uid1                 uid2 chrom1 chrom2    cis    w       d  w_bal         n
# -> 0    0    2   chr1:900-1100(+)    chr1:4900-5100(+)   chr1   chr1   True  6.0  4000.0   1.50  1.124534
# -> 1    1    4  chr1:1900-2100(-)  chr1:10900-11100(-)   chr1   chr1   True  3.0  9000.0   0.75  1.077749
# -> 2    5    6    chr2:500-600(+)    chr2:5000-5100(+)   chr2   chr2   True  4.0  4500.0   1.00  0.823993
# -> 3    0    5   chr1:900-1100(+)      chr2:500-600(+)   chr1   chr2  False  9.0     inf   2.25  1.000000
A.vertices_frame()[["uid", "annot", "gene", "strength", "primehub"]]   # linked vertices, index = row
# ->                    uid         annot    gene  strength  primehub
# -> 0     chr1:900-1100(+)  Promoter-TSS  GENE_A      15.0      True
# -> 1    chr1:1900-2100(-)  Promoter-TSS  GENE_A       3.0     False
# -> 2    chr1:4900-5100(+)          3UTR  GENE_A       6.0      True
# -> 4  chr1:10900-11100(-)  Promoter-TSS  GENE_B       3.0     False
# -> 5      chr2:500-600(+)    Intergenic  GENE_A      13.0      True
# -> 6    chr2:5000-5100(+)    Intergenic               4.0     False
A.describe()           # loci, linked loci, edges (cis / trans / blocks), columns
# ->                                                                       value
# -> name                                                               Skeleton
# -> loci (vertices)                                                           7
# -> loci with links                                                           6
# -> edges                                                                     4
# -> cis edges                                                                 3
# -> trans edges                                                               1
# -> cis blocks (chromosomes)                                                  2
# -> edge columns                                                 w, d, w_bal, n
# -> vertex columns            annot, gene, gene_n, strength, primehub, prime...
```

`to_pandas()` is `edges_frame()`; `to_polars()` and `to_arrow()` give the
same table. `vertices_frame(linked=False)` includes the rows without edges.
`describe(key="w")` adds the quartiles of an edge column and
`describe(by="annot")` gives one column per value of a vertex column.

---

## Drawing a region
{: .sec-purple }

`A.draw` plots the CREs of a region as nodes and the edges among them as
lines, with plain matplotlib, and returns the `Axes`. The spring layout is
graph-tool's `sfdp_layout`, seeded by `seed=` without touching NumPy's global
random state.

```python
ax = A.draw("chr1:0-12 kb")                  # spring layout
ax = A.draw("chr1:0-12,000",
            layout="genomic",            # 'spring' | 'circular' | 'genomic' (nodes on a line, edges as arcs)
            merge_distance=1500,         # collapse CREs within 1.5 kb into one node
            vertex_size_by="strength",   # a vertex column or an array per Loci row
            edge_width_by="n",           # an edge column
            vertex_color="annot",        # a colour, a vertex column, or an array per row
            palette="Set2",              # colours for string values: a colormap name or a list
            label_prop="gene")           # labels: unique values joined by '/', else coordinates
ax.get_title()
# -> 'Skeleton: chr1:0-12,000\n3 nodes (4 CREs merged at 1,500 bp), 2 edges'
ax.figure.savefig("region.pdf")
```

Numeric `vertex_color` columns are mapped through `cmap` (default
`'viridis'`); string columns get one colour per value from `palette` (default
`'tab10'`) and a legend. Edge weights and size values of merged CREs are
summed. `linked_only=True` (default) skips CREs without edges; a region with
nothing to draw raises. `ax=` draws into an existing Axes.

`A.draw_tables` returns the numbers `draw` draws, without a figure:

```python
nodes, edges = A.draw_tables("chr1:0-12,000", layout="genomic", merge_distance=1500)
nodes[["node", "start", "end", "n_cres", "label"]]
# ->    node  start    end  n_cres   label
# -> 0     0    900   2100       2  GENE_A
# -> 1     1   4900   5100       1  GENE_A
# -> 2     2  10900  11100       1  GENE_B
```

---

## Saving and loading
{: .sec-purple }

```python
A.save("A_dir")                       # vertices.parquet (Loci + vp), edges.parquet (src, tgt, ep), meta.json
B = gb.Architecture.load("A_dir")
B.loci.equals(A.loci), list(B) == list(A), B.fit == A.fit
# -> (True, True, True)
```

Everything round-trips: vertex and edge columns, the name, the edge order,
the loops' bin size and the `normalize` fit. `pickle` works too.

---

## Set operations and copies
{: .sec-purple }

```python
union     = A | A.chrom("chr1")    # edge union; edge columns from the first operand where both have the edge
intersect = A & A.chrom("chr1")    # common edges (vertex columns are not carried)
copy      = A.copy()               # new column dicts over the same read-only arrays, vertex columns included
union.n_links, intersect.n_links, copy.n_links
# -> (4, 2, 4)
```

Both operands must be built on the same Loci object. A column added or
replaced on the copy does not change `A`.

---

## End-to-end recipe
{: .sec-purple }

```python
import genomeblocks as gb

cre   = gb.Loci.make("peaks.bed")
genes = gb.Genes.make("genes.gtf")

A = (gb.Architecture.make(cre, "loops.bedpe", r=100, verbose=False)
       .add_mcool("hic.mcool", resolution=1000, verbose=False)
       .annotate(genes, verbose=False)
       .strength(verbose=False)
       .prime_hubs(verbose=False))
# -> UserWarning: the loops' bin size is 200 bp but the matrix resolution is 1000 bp

hubs = A.vertices_frame().query("primehub")
print(f"{len(hubs)} hub CREs, genes: {sorted(set(hubs['gene']) - {''})}")
# -> 3 hub CREs, genes: ['GENE_A']
A.save("architecture")                      # parquet tables
ax = A.draw("chr1:0-12 kb", layout="genomic", vertex_size_by="strength", vertex_color="annot")
```

For the viewers that take an Architecture (`gb.browser`, `gb.igv_html` and
`gb.View`) see [Browser]({{ '/guide/browser/' | relative_url }}).

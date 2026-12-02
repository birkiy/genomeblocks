---
title: Release Notes
layout: default
nav_order: 80
permalink: /release-notes/
---

# Release Notes
{: .no_toc }

## Table of contents
{: .no_toc .text-delta }

1. TOC
{:toc}

---

## Unreleased

- **`gb.Cell`** (new, on the `cell` branch): named blocks on one genome (`Loci`, `Pairs`, record tables, bigWig signal), relations between their rows (`relate(a, b, by="overlap" | by=<pairs block> | on=<column> | rows=<column>)`), and lazy chains over both (`where`, `to`, `having` / `lacking`, `count` / `sum` / `top`, `both` / `minus` / `either`, `collect` / `rows` / `paths`). See [cell]({{ '/api/cell/' | relative_url }}).

## v3.0.0 — one engine per family

`3.0.0` re-implements every class and function from a written specification. The tables keep their shape and the row stays the join key; what changes is listed below, each item with what to write now. There are no compatibility shims: a call through a removed name raises `AttributeError`, and a removed argument raises `TypeError`. Upgrade: install graph-tool from conda-forge, then `pip install -U genomeblocks` (see [Installation]({{ '/installation/' | relative_url }})). The 2.0 documentation stays online: pick **2.0** in the version menu at the top of every page.

### Results you will notice

Each line says what differs from 2.0.1 for the same input, and why.

- **One interval per row.** A `Loci` never holds two rows with the same chrom, start, end and strand: constructors and readers raise `ValueError` on a repeat (`on_duplicate="first"` keeps the first), `|` / `+` / `union` is a set union, and `take`, `slop`, `subtract` and `liftover` raise where two rows would land on one interval. Why: a uid named the last of several rows silently.
- **Read-only arrays.** Every array an object holds (`starts`, `cols`, `ep`, `vp`, `Pairs.a`, `Expression` layers, `Library` matrices, …) raises `ValueError: assignment destination is read-only` on a write. Compute a new array and assign it: `L["score"] = L["score"] * 2`. Arrays a call returns are new and writable. Why: a write left caches and the sortedness flag stale, and a write through a shared slice changed another table.
- **Inputs must be objects.** Arguments that take intervals take a `Loci`, regions are a string or a `Locus`, loops are a `Pairs`; paths, frames, tuples and lists raise `TypeError` naming `Loci.make` / `Loci.from_frame` / `Loci.from_records` or `Locus(chrom, start, end)`. Why: one boundary per class instead of a converter that guessed.
- **The naming check.** Where two sets of chromosome names meet (two tables, a region, a bigWig, BAM, FASTA, cooler, pairs or chrom-sizes file), `chr1` against `1` or `M` against `MT` raises `ValueError` naming both styles and `Loci.rename_chroms`; rows on names the other side lacks give one `UserWarning` with the count. 2.0.1 returned no overlap, `""`, zeros or omitted rows.
- **One engine per family, required versions.** Intervals run on genomeblocks' numpy kernels, bigWigs on pybigtools (≥ 0.3.0), motifs on lightmotif (≥ 0.10.1), FASTA on genomeblocks' readers, text files on polars and graphs on graph-tool. Results equal 2.0.1's default engine apart from the lines below; they differ where 2.0.1 ran another engine: tie rows of `Loci.nearest`, MOODS hit order and the MOODS misses (motifs narrower than 7 ending on the last base or before an `N`), and `pagerank` from scipy or networkx (about 1e-6). lightmotif 0.10.1 fixes three scanner panics that stopped 2.0.1 scans.
- **The bigWig bin rule.** Bin `b` of a window of `n` bases covers `[start + floor(n·b/n_bins), start + floor(n·(b+1)/n_bins))`, and statistics are always base-exact (`exact=` is gone). Bins change only where `n_bins` does not divide the window; the `signal` defaults (200 bins over 6,000 bp) divide. 2.0.1 passed such windows to pybigtools' own binning, which dropped boundary bases and returned NaN bins.
- **Strand-aware signal.** The bins of `-` strand rows are reversed in `signal`, `Loci.signal`, `plot_heatmap`, `plot_profiles` and `compare_heatmap`, so every row reads 5' to 3'. Rows with strand `+` or `.` are unchanged.
- **`giggle` / `enrich`.** The `Atlas` stores the track intervals instead of 1-kb bins, so every count is an exact overlap. `Atlas.search` is now `Atlas.giggle` (GIGGLE's `search -s` score, odds ratio and a two-sided Fisher p by R `fisher.test`'s rule, unclipped; 2.0.1 doubled the smaller tail and clipped at 1e-300); `Atlas.bootstrap` is now `Atlas.enrich`. On `Loci`, `enrich` is now `giggle` and `enrich_mc` is now `enrich`. Against GIGGLE's own program on ChIP-Atlas tracks, the same 2 × 2 table gives the same odds ratio and p-values equal to rounding; counts and scores differ where GIGGLE reads the BED end as inclusive, stops the p-value at 1e-200, or counts rows outside `chrom_sizes` ([Benchmarks]({{ '/benchmarks/' | relative_url }}#real-giggle)).
- **The gene tables.** A `Genes` holds gene, transcript and feature records (`genes`, `transcripts`, `links`) that point into three `Loci` of distinct intervals (`spans`, `tss`, `features`). `G.features` is the distinct feature intervals; the per-transcript records are `G.links`. A `Genes` is immutable: `select_isoforms` returns a new one. The promoter window is an argument of each call (`r=`), not an attribute.
- **Anchors held once.** `P.anchors` holds each anchor once and `P.a` / `P.b` are int64 rows into it (2.0.1: two per-loop `Loci`). A repeated loop raises; `Architecture` holds no repeated edge.
- **Raw contact weights by default.** `Architecture.annotate`, `strength`, `prime_hubs`, `View.loops`, `gb.igv_html` and `view.view_html` default to the raw-contact column `w` (2.0.1: `n`, which existed only after `normalize`). `Architecture.make` fills `ep.d`, so `prune` works without `normalize`; `normalize` runs only when called. Why: normalisation is an explicit step.
- **Plots return Axes.** `plot_heatmap` returns a 2-D array of `Axes`, and `plot_profiles`, `compare_heatmap`, `plot_archetypes`, `plot_cluster_members` return their `Axes` instead of the `Figure`; each takes `ax=`. Each figure has a numeric twin that returns the table it draws: `signal.order_rows`, `signal.profiles`, `motifs.logo_heights`, `browserview.browser_data`, `Architecture.draw_tables`.

### Install

| 2.0.1 | 3.0.0 |
|---|---|
| `pip install "genomeblocks[motifs]"` (MOODS) or `"genomeblocks[lightmotif]"` | `pip install genomeblocks`: lightmotif ≥ 0.10.1 is a requirement |
| `pip install "genomeblocks[fast]"` (polars) | `pip install genomeblocks`: polars is a requirement |
| graph-tool optional (scipy otherwise) | graph-tool required for `graph`, `components`, `pagerank` and the spring layout of `draw`: `conda install -c conda-forge graph-tool` |
| `pybigtools>=0.2.5` | `pybigtools>=0.3.0` |
| extras `motifs`, `lightmotif`, `fast`, `bam`, `viz`, `interop`, `all`, `test` | extras `bam` (pysam), `viz` (logomaker), `interop` (anndata, xarray, pyliftover), `all`, `test` |
| the Bioconda package with MOODS | not yet: the recipe waits for a conda package of lightmotif; use conda for graph-tool and pip for the rest |

### Removed: engine choice

| 2.0.1 | 3.0.0 |
|---|---|
| `gb.backends()`, `gb.backends.families()`, `with gb.use_backend(...)` | none: each family has one engine |
| `backend=` on `Loci`, `Genes`, `Pairs`, `Architecture`, `signal`, `scan_motifs_matrix`, `browser`, `igv_html`, `se`, `Expression.make`, `read_table` | drop the argument |
| `fasta_backend=` of `scan_motifs_matrix` | pass a FASTA path, a `{chrom: str}` dict or a FASTA source as `fasta` |
| the interval engines cgranges, ncls, bioframe, pyranges, bedtools | genomeblocks' numpy kernels; frames of those libraries still come in through `Loci.from_bioframe`, `from_pyranges`, `from_bedtool` |
| the bigWig handles `PyBigWigHandle`, `PythonHandle`, `BigWigReader`; `open_bigwig(..., backend=)` | `PyBigToolsHandle`; `open_bigwig(src)` |
| the FASTA sources `PysamSource`, `PyfaidxSource`, `BiopythonSource`; `open_fasta(..., backend=)` | `IndexedSource` for a path, `MemorySource` for a `{chrom: str}` dict (`{rec.id: str(rec.seq)}` from `SeqRecord`s); `open_fasta(src)` |
| the motif engines MOODS and Biopython; `Block(..., backend=)`, `Block.moods_counts`, `Library.to_moods` | lightmotif; `Block.counts` per motif; `[lib.logodds(i).T.tolist() for i in range(len(lib))]` for MOODS matrices |
| the graph engines scipy, igraph, networkx | graph-tool through `Architecture.graph()`; `to_scipy(k)` for a sparse matrix |
| the pandas readers (`read_columns(..., backend=)`) | polars; a `#` later in a line is now data, not a comment |

### Top-level names

| 2.0.1 | 3.0.0 |
|---|---|
| `gb.as_loci(x)` | `Loci.make(path)`, `Loci.from_frame(df)`, `Loci.from_records(items)`, `Loci.from_uids(uids)`, `Loci.load(parquet)`; a region: `Locus.parse("chr1:1-2")` or the string itself |
| `gb.tmm(S)` | `from genomeblocks import signal; signal.tmm(S)` |
| `gb.compare_heatmap(...)` | `from genomeblocks import signal_draw; signal_draw.compare_heatmap(...)` |
| `gb.write_bigwig(...)` | `signal.write_bigwig(...)` or `Loci.to_bigwig(path, values)` |
| `gb.coverage(...)`, `gb.bam_to_bigwig(...)` | `from genomeblocks import bam; bam.coverage(...)`, `bam.bam_to_bigwig(...)` |
| `gb.plot_motif_heatmap(...)` | none: it drew the cube of the removed `scan_motifs_profile`; `signal_draw.plot_heatmap` draws a cube you build |
| `gb.HiCCUPS` | `genomeblocks.loops.HiCCUPS` |
| — | new: `gb.Contacts`; `gb.__all__` lists the whole surface |

### `Loci`, `Locus`, `Genome`

| 2.0.1 | 3.0.0 |
|---|---|
| `L.intersect(x)` | `L.overlaps(x)`; `L & x` is unchanged |
| `L / x` | `L - x` (`L.difference(x)`) |
| `L.chrom_offsets`, `L.chrom_slice(c)`, `L.by_chrom()` | `L.take(np.flatnonzero(L.codes == L.genome[c]))` |
| `L.to_bioframe()`, `L.to_pyranges()` | `L.to_pandas()` (both libraries read it) or the Arrow protocol |
| `L.to_bedtool()` | `L.to_bed(path)` |
| `L.to_cgranges()` | `L.overlap_rows(...)` / `L.overlap_pairs(...)` |
| `L.to_anndata(X)` | `anndata.AnnData(X, var=L.to_pandas())` |
| `L.to_seqrecords(fasta)` | `L.sequences(fasta)` with `L.uid` |
| `L.scan_motifs(fasta, motifs)` | `L.scan_motifs_matrix(fasta, motifs).sum()` (`.to_dict()` for 2.0.1's dict) |
| `L.scan_motifs_matrix_masked`, `L.scan_motifs_profile` | none: `scan_motifs_matrix` is the one scan |
| `L.enrich(atlas)` (GIGGLE) | `L.giggle(atlas)` |
| `L.enrich_mc(atlas)` | `L.enrich(atlas)` |
| `Loci.tile(..., chromsizes)`, `tile_genome(chromsizes, ...)`, `complement(sizes=)` | `chrom_sizes` |
| `L.overlaps((chrom, start, end))` and other tuple regions | a region string or `Locus(chrom, start, end)` |
| `locus.parse_regions` | none; `View.region` takes a two-locus string |
| `LocusView` field setters (`L[i].start = ...`) | none: build a new table |
| — | new: `Loci.rename_chroms`, `on_duplicate=` on every constructor, `Loci.giggle` |

### `Genes`

| 2.0.1 | 3.0.0 |
|---|---|
| `Genes.make(path, promoter_r=1000)`, `G.promoter_r` | `Genes.make(path)`; pass `r=` to `promoters`, `labels`, `annotations`, `select_isoforms` |
| `G.get_tss()` | `G.tss` (one row per distinct TSS); a gene's TSS: `G.tss[G.genes.tss[g]]`; by names: `G.take(G.rows(names))` |
| `G.get_tss().slop(r)`, `G.annot["prom"]` | `G.promoters(r)`; merged: `G.promoters(r).take(np.unique(G.genes.tss)).merge()` |
| `G.nearest_tss(L)` | `G.nearest(L)` |
| `G.nearest_genes(L)` | `G.nearest(L).query("gene >= 0")`; the distance is to the gene start, signed by the gene's strand |
| `se.nearest_gene_within(regions, tss, maxd)` | `G.nearest(L, max_distance=maxd)` |
| `G.features` (feature records with `kind`, `transcript`, `exon_number`) | `G.links` (records) and `G.features` (distinct intervals) |
| `G.to_pandas("features")` | `G.to_pandas("links")`; the intervals: `G.features.to_pandas()` |
| `G.select_isoforms(...)` changed `G` in place | `G = G.select_isoforms(...)` |
| `cre=` / `L` as a path, frame or region string | `Loci.make(path)` / `Loci.from_frame(df)` first |
| `G.save` / `G.load` folders of 2.0 | save again with 3.0: a 2.0 folder raises `ValueError` |
| — | new: `Genes.take`, `overlaps`, `promoters`, `promoter_signal`, `nearest`; keys resolve without case or version: `G["tp53"]`, `G["ENSG00000141510.5"]` |

### `Expression`

| 2.0 (main) | 3.0.0 |
|---|---|
| `E.to_anndata(layer=)` | build an `AnnData` from `E.to_pandas()` or `E.to_arrow()` |
| `Expression.make(..., backend=)` | drop the argument (polars) |
| `loci=` as a path or frame | a `Loci` |
| `E.layers` as a writable dict | a `Props` of read-only arrays: `E.layers[k] = arr` stores a new layer |

### `Pairs` and `Architecture`

| 2.0.1 | 3.0.0 |
|---|---|
| `bedpe.read_bedpe(path)`, `bedpe.as_pairs(x)` | `Pairs.make(path)`, `Pairs.from_frame(df)`, `Pairs.load(parquet)` |
| `P.a`, `P.b` as `Loci` | `P.anchors` with int64 rows `P.a`, `P.b`: `P.anchors.starts[P.a]`, or the frame `P.to_pandas()` |
| `P.overlapping(loci, r=r, both=b)` | `m1, m2 = P.anchors_overlap(loci, r=r)`, then `P.take(np.flatnonzero(m1 & m2 if b else m1 | m2))`; one region: `P.overlaps(region)` |
| `Architecture.make(cre, df)` with a BEDPE frame | `Architecture.make(cre, Pairs.from_frame(df))`; a path is still read |
| `A.prime_hubs()` returning a dict (`prime_genes`, `hub_uids`, …) | `A.prime_hubs()` returns `A` and writes `vp.primehub`, `vp.primehub_rank` |
| `A.strength(key="n")`, `A.prime_hubs(key="n")` as the default | the default key is `w`; call `A.normalize()` and pass `key="n"` for observed / expected |
| `A.support(genes, ...)` | `A.gene_anchors(genes, r=..., mode="center")` (the default mode keeps CREs whose centre is in the window) |
| `A.neighbor_rows(x)` | `A.neighbors(x)["row"]` |
| `A.near_rows(region)` | `np.flatnonzero(A.loci.overlap_any(region) & (A.degree > 0))` |
| `A.blocks`, `A.block_counts()` | `A.chrom(c)`, `A.chroms`, `A.cis`, `A.trans`; `A.edges_frame().groupby(["chrom1", "chrom2"]).size()` |
| `A.to_graph_tool()` | `A.graph()` |
| `A.to_networkx()`, `A.to_igraph()`, `A.to_anndata()` | `A.edges_frame()`, `A.vertices_frame()`, `A.to_scipy(k)` |
| `A.region(chrom, start=, end=)`, `A.near(chrom, start=, end=)`, `A.draw((chrom, start, end))` | a region string or a `Locus` |
| `A.ep["w"][i] = x` | assign a whole column: `A.ep["w"] = new` (stored as float64, read-only) |
| — | new: `Architecture.gene_anchors`, `gene_links`, `group_contact`, `draw_tables`; `Pairs.overlaps`, `Pairs.bin_size` |

### Contact matrices and loop callers

| 2.0 (main) | 3.0.0 |
|---|---|
| `bedpe.open_cooler(path, resolution)` | `gb.Contacts.open(path, resolution=...)`: `matrix`, `lookup`, `expected`, `virtual4c`, `decay` |
| weight arrays, per-resolution weight dicts, `hiccups(weights=)`, `mustache(weight=)` | `balance=`: `True`, `False`, or a bin-table column name (`True` by default on `mustache` and `hiccups`, `False` on `Contacts` and `add_mcool`) |
| `fithichip(cool, peaks, chromsizes=, low=, high=)` | `fithichip(contacts, peaks, chrom_sizes=, min_distance=, max_distance=)`; `peaks` is a `Loci` |
| `maps(..., count_cutoff=, ratio_cutoff=)` | `maps(..., min_count=, min_ratio=)` |
| `mustache(cool, chromosomes=, distance=, weight=, threads=)` | `mustache(contacts, chroms=, max_distance=, balance=, workers=)`; `Mustache.distance` is `Mustache.max_distance` |
| columns `P`, `Q`, `p` (FitHiChIP); `P1`, `P`, `fdr` (MAPS); `P` (Mustache) | `p`, `p_adj`, `prior`; `p1`, `p`, `p_adj`; `p` |
| `genomeblocks._maps.MAPS`, `_mustache.Mustache`, `_hiccups.HiCCUPS` | `genomeblocks.loops.MAPS`, `.Mustache`, `.HiCCUPS` |

The loop callers compute the same statistics; their tables use distinct anchors, and BH adjustment comes from `stats.bh`, which leaves a NaN p-value NaN and does not count it (this changes `fithichip` and `mustache` only in degenerate runs). `stats.bh` computes R's `n / i · p`, where Mustache and the 2.0 main branch's `mustache` compute statsmodels' `p / (i / n)`, so about a third of `mustache`'s FDR values differ from Mustache's in the last bit; the loops and their scales are the same. `FitHiChIP.write` writes integer coordinates: on a bin of odd width (a chromosome's cut last bin) the IGV anchors sit at the integer centre, where FitHiChIP and the 2.0 main branch write a `.5` midpoint. Measured on real HiChIP samples, each caller calls the original program's loops; the differences are on the [Benchmarks]({{ '/benchmarks/' | relative_url }}#real-data) page.

### `Atlas` and `View`

| 2.0.1 | 3.0.0 |
|---|---|
| `Atlas.make(beds, chromsizes=, bin_size=, verbose=)` | `Atlas.make(beds, chrom_sizes=, progress=)` (no bins) |
| `atlas.search(query)` | `atlas.giggle(query)`; columns `n_query`, `n_ref`, `n_track`, `n_overlaps`, `odds_ratio` (with its interval), `n_ref_overlaps` |
| `atlas.bootstrap(query, verbose=)` | `atlas.enrich(query, progress=)`; columns `p` (was `p_emp`) and `n_track` |
| `atlas.M`, `bin_size`, `n_bins`, `chrom_offsets`, `track_n_bins`, `track_n_peaks` | `atlas.starts`, `ends`, `track_ids`, `layer_offsets`, `genome_size`, `track_n_intervals` |
| `to_pandas()` columns `n_peaks`, `n_bins` | `n_intervals`, `mean_len` |
| an `Atlas` saved as one `.npz` | save again with 3.0: a folder of `intervals.npz` and `meta.parquet`; 2.0 files raise |
| `View(cre=<path or frame>)`, `View.intervals` with frames, `View.region` with tuples | a `Loci`; a region string or `Locus` |
| `View.genes` drawing the gene body's TSS | the TSS of the representative transcript |
| `View.loops()` drawing `ep["n"]` as `"O/E"` | `ep["w"]` as `"score"`; `View.loops(score="n")` for observed / expected |

### Signal

| 2.0.1 | 3.0.0 |
|---|---|
| `signal(loci, bws, backend=, exact=)` | `signal(loci, bws)`: one engine, always base-exact |
| `fig = plot_heatmap(...)`, `fig = plot_profiles(...)` | `axes = plot_heatmap(...)`; `axes[0, 0].figure` is the figure; pass `ax=` to draw into your own |
| `fig, union, S, groups = gb.compare_heatmap(...)` | `axes, union, S, groups = signal_draw.compare_heatmap(...)` |
| tqdm progress bars on long calls | `progress=None | True | callable(done, total)`; problems are `UserWarning`s, and `verbose` prints at most one summary line |
| an open `PyBigToolsHandle` passed in was closed by `signal` | it stays open |
| — | new: `signal.profiles`, `signal.order_rows`, the `genomeblocks.stats` module (`bh`, `fisher`, `rate_ratio`, `topk`, `matched_background`, `balance`) |

### Motifs

| 2.0.1 | 3.0.0 |
|---|---|
| `motifs.scan_motifs(loci, fasta, motifs)` | `motifs.scan_motifs_matrix(loci, fasta, motifs).sum()` |
| `scan_motifs_matrix_masked`, `scan_motifs_profile`, `motifs_draw.plot_motif_heatmap` | none |
| `scan_motifs_matrix(..., verbose=)`, `bootstrap_enrichment(verbose=)`, `pwm_distance_matrix(verbose=)` | `progress=`; problems are `UserWarning`s |
| a threshold at or below the lowest reachable score | raises `ValueError` |
| `backends.motifs.logodds_matrix(counts)` | `load_motifs({"m": counts}).logodds(0)` |
| `Library.to_biopython()` | `to_pandas`, `to_arrow`, `to_meme`, `to_jaspar`; `load_motifs` still reads Biopython motifs |
| `lib.logodds(i)[...] = x`, `lib[k][...] = x` | raise: matrices are read-only |
| `plot_archetypes(...)` returning the `Figure` | a list of `Axes` |
| — | new: `motifs.logo_heights`; `compare_motifs` and `compare_motifs_to_ref` raise on an invalid `alternative` |

### Browser, BAM, pairs files

| 2.0.1 | 3.0.0 |
|---|---|
| `browser(region, tracks, backend=)`; a tuple region | `browser(region, tracks)`; a region string or `Locus`; tracks are bigWig paths or handles, `.bam` paths, a `Loci`, a `Pairs` or a `Genes` |
| `browser` with a chromosome missing from a BAM or FASTA (`KeyError`) | a warning and an empty track |
| `bam` toggling `chr` silently | the naming check |
| `pathlib.Path` arguments to `bam.coverage`, `Atlas.attach_meta`, `View.points` (`AttributeError`) | accepted: every path argument takes `str` or `os.PathLike` |
| `bedpe.read_pairs_chunks` yielding pandas frames | polars frames |
| `count_pairs` with overlapping windows | raises `ValueError` |
| — | new: `browserview.browser_data` |

### First released in 3.0.0

These were added on the main branch after the 2.0.1 release (they are listed in the next section under the names they had there) and first ship in 3.0.0, in 3.0 form:

- `Expression`: RNA-seq quantifications as a features × samples table aligned to the records of a `Genes`, with tximport-style summarising (`to_genes`), TMM, DESeq2 size factors and CPM. Library sizes are summed as R's `colSums` sums them (numpy's double sum could be one unit in the last place off for non-integer counts, which moved TMM factors, by 3.0e-6 on the public GEUVADIS counts), and a featureCounts table is recognised by its header, so a table cut to its ids and counts reads as a matrix. On public count tables (airway, pasilla, GEUVADIS, macrophage) and transcript sets (GEUVADIS salmon, RSEM and kallisto; macrophage salmon) the results agree with edgeR, DESeq2 and tximport to rounding, apart from RSEM effective lengths below 1, which tximport raises to 1 ([Benchmarks]({{ '/benchmarks/' | relative_url }}#real-expression)).
- The loop callers `gb.fithichip`, `gb.maps`, `gb.mustache` and `gb.hiccups`, reproducing FitHiChIP 11.0, MAPS, Mustache 1.3.3 and Juicer's HiCCUPS, with their result classes in `genomeblocks.loops`; on real HiChIP samples each calls the original program's loops ([Benchmarks]({{ '/benchmarks/' | relative_url }}#real-data)).
- Writing bigWigs: `bam.bam_to_bigwig` (deepTools `bamCoverage`'s job), `signal.write_bigwig` and `Loci.to_bigwig`.
- `Loci.count_overlaps`, `coverage`, `subtract` and `complement` (bedtools `intersect -c`, `coverage`, `subtract`, `complement`) and `hichip.coverage` (bedtools `genomecov -bg`).
- `Architecture.add_mcool(weights=, diagonal=False)`, and `se.call_se` ranking stitched regions by summed signal. Against ROSE on a public H3K27ac ChIP-seq sample, `call_se` stitches the same regions without TSS exclusion; with it, a few regions differ where ROSE's code stores its TSS windows, as `call_se` counts distinct genes. Both find the knee by the published slope-1 rule, ROSE with R's `optimize` on the raw curve and `call_se` on the smoothed slope, which called 1 to 3 % more super-enhancers on that sample. `call_se` has no counterpart of ROSE's control subtraction (`-c`) ([Benchmarks]({{ '/benchmarks/' | relative_url }}#real-rose)).
- The [Landscape]({{ '/benchmarks/landscape/' | relative_url }}) benchmark page.

### Defects of 2.0.1 fixed

- `Loci.count_overlaps` counted zero-length rows on zero-length rows wrongly and could return a negative count.
- `Genes.make` and `Genes.from_frame` raised on a `transcript_id` repeated across genes; `Genes.make_ucsc` cut a data line at a `#`; a changed promoter window had no effect on `annot`.
- `Expression.to_genes` under `length_scaled_tpm` set every count to 0 when one gene had no quantified transcript.
- `Pairs.make` raised `KeyError` on an empty file; `Architecture.prune` raised until `normalize` had run.
- `Atlas.bootstrap` (now `Atlas.enrich`) with `pool=None` and `sample` shuffled every interval of the group for the null, which inflated `expected`.
- `View` encoded wrong starts for an unsorted table, and silently wrapped the chromosome codes of a genome with more than 256 chromosomes (3.0 raises).
- `PyBigToolsHandle` returned NaN bins and dropped boundary bases where `n_bins` did not divide the window, and panicked on a reversed window.
- FASTA: sources opened from a path were never closed; `.bgz` and upper-case suffixes raised `UnicodeDecodeError`; a negative start was clipped or counted from the end.
- `bam` functions raised `AttributeError` on a `pathlib.Path`; `count_pairs` sent every end to the last overlapping window; `read_pairs_chunks` broke on a `#` in a read name.
- `compare_motifs` swallowed an invalid `alternative` and returned `p = 1`; `load_motifs` returned an empty `Library` for a MEME file without motifs and raised on a gzipped MEME file.

---

## 2.0 development after v2.0.1 (first released in 3.0.0)

These items were written on the main branch after the 2.0.1 release, under the 2.0 names used below. The 3.0.0 section above gives the names and behaviour they ship with.

- **Fix:** `Atlas.bootstrap` counts regions, not distinct bins. `observed` and `expected` are now the query's (or a null draw's) regions that share an atlas bin with each track, each region once. The distinct-bin count shrank when a query's regions clustered in the same bins, so a clustered query read as depleted against an unclustered null of the same size: on a query 1.44× enriched for a track with its regions two to a bin, the old count gave 0.83× (z −3.8) and the new one 1.44× (z +9.5). On the landscape benchmark's universe task (25,022 query regions, a pool of 300,000) its ranking of 500 tracks now agrees with the exact Fisher test at Spearman 0.96 (−0.41 before; LOLA and regioneR, which compute that test, 1.00), in 1.2 s against LOLA's 12 s. `search` is unchanged.
- Writing bigWigs. `gb.bam_to_bigwig(bam, path, bin_size=1, normalize=None, extend=None, ...)` is deepTools `bamCoverage`'s job from an indexed BAM: per-base depth over each read's aligned blocks, or reads per bin, raw or CPM / RPKM / BPM / RPGC, reads extended to fragments or counted per proper pair, MAPQ / duplicate / flag filters, one process per chromosome with `workers`. `gb.write_bigwig(loci, path, values)` and `Loci.to_bigwig(path, values)` write one value per row (bedGraph semantics). On the landscape benchmark's simulated ChIP BAM (10 M reads, one core) the per-base track takes 39 s (megadepth 28 s, `bedtools genomecov` + `bedGraphToBigWig` 83 s, deepTools 45 min; 33 s at 50 bp bins against deepTools' 203 s), exact against the simulated reads; 10 M values are written in 7.6 s (rtracklayer 10 s, `bedGraphToBigWig` 17 s). `hichip.to_bigwig` uses the same writer.
- `Loci.count_overlaps`, `Loci.coverage`, `Loci.subtract` and `Loci.complement` — bedtools `intersect -c`, `coverage`, `subtract` and `complement` — on genomeblocks' own numpy kernels. At 1 M peaks they take 0.07–0.26 s (bedtools 1.1–4.3 s; GenomicRanges 0.13–0.55 s where it has the operation), with the same answers. `Loci.difference` stays `intersect -v` (rows that overlap nothing); `subtract` cuts out the covered bases.
- `hichip.coverage` (and so `to_bigwig`, `to_bedgraph`, `shortrange_track`) is one vectorised pass over the genome axis, the same records as `bedtools genomecov -bg`; 0.24 s for 1 M intervals.
- Count matrices (featureCounts and other multi-sample tables) parse their numbers while reading instead of casting text afterwards: 96 samples × 60,000 genes in 0.18 s with polars, 0.64 s with pandas.
- Motifs: the automatic engine is now lightmotif when it is installed (MOODS otherwise, as in the bioconda package). Both report the same hits; lightmotif is up to 1.6× faster with a p-value cutoff. A p-value no window can reach (a 6-mer at p < 4⁻⁶) now gives no hits, FIMO's rule, instead of counting only perfect matches; the old fallback made the engines disagree on float rounding.
- Benchmarks: a [Landscape]({{ '/benchmarks/landscape/' | relative_url }}) page compares genomeblocks with ~270 tools theme by theme (intervals, annotation, signal, motifs, co-occupancy, 3D genome, expression, viewers): ten core and ten auxiliary jobs per theme, accuracy against an independent reference or a planted truth, speed, stability and usability, and a per-theme grade. `gb.fithichip`, `gb.maps`, `gb.mustache` and `gb.hiccups` are in its 3D-genome theme, timed against the originals.
- `Architecture.add_mcool(weights=, diagonal=)`. **`weights=`** (one value per CRE, or a vertex column name) shares each pixel in proportion to `weights[i] * weights[j]` instead of equally; a pixel whose edges all weigh 0 is shared equally, so the count is still handed out once. With a sample's peak mask, a graph on the CREs of several samples no longer gives that sample's reads to CREs closed in it: on H3K27ac HiChIP of three T-cell states, 42 of the 43 super-hubs Th17 lost between its own and the union graph had such a CRE in their 5 kb bin and kept 0.54× of their strength. **`diagonal=False` is the new default**: an edge whose two CREs fall in one bin read the bin's self-contact (about 100× a loop pixel, ~10% of all contact in those graphs), not a loop pixel; it now gets 0. This changes `ep.w` and the super-hubs of graphs with such edges (14–29% of super-hubs in the T-cell graphs); `diagonal=True` gives the 2.0.1 weights. Design note with diagrams: [Sharing a pixel]({{ '/design/architecture/#sharing-a-pixel' | relative_url }}); `benchmarks/bench_mcool_split.py` compares eight rules.
- `gb.mustache`: Mustache 1.3.3's multi-scale loop caller on a balanced cooler, in numpy / scipy. On CM HiChIP at 5 and 10 kb, GM12878 HiChIP at 5 kb and a synthetic cooler it calls Mustache's loops (FDR within 1e-11), 9–15× faster with the same 4 cores; the blocks' Gaussians run on the band of tested pixels only, bit-identical to scipy on the full block. `benchmarks/bench_mustache.py` compares it with Mustache.
- `gb.hiccups`: Juicer's HiCCUPS (`juicer_tools 2.13.06 hiccups --cpu`) on an .mcool — the four local backgrounds, lambda-chunk FDR thresholds, clustering and the 5 / 10 / 25 kb merge; with Juicer's SCALE vectors its output files are byte-identical to Juicer's (`benchmarks/bench_hiccups.py`).
- `gb.maps`: MAPS (Juric et al. 2019) HiChIP / PLAC-seq loops from a pairs file — AND / XOR zero-truncated Poisson regression as VGAM fits it, MAPS's calls, clusters and `sig3Dinteractions.bedpe`; same bin pairs and loops as MAPS on the samples of `benchmarks/bench_maps.py`.
- `gb.fithichip` (new module `genomeblocks.loops`): HiChIP loops with FitHiChIP 11.0's peak-to-all model (coverage-bias regression, binomial test, BH, merging of adjacent loops), straight from a cooler. On a synthetic cooler and five HiChIP samples it returns FitHiChIP's tested pairs, loops and merged loops (P and q within 1e-7–1e-5 relative) in 3 s – 1.5 min, where FitHiChIP took 5 min – 19 h. R's `smooth.spline(cv = TRUE)` is ported to numpy for it (`genomeblocks._smoothspline`). `bedpe.open_cooler` opens a .cool / .mcool with the resolution checks `Architecture.add_mcool` had. `benchmarks/bench_loops.py` compares it with FitHiChIP.
- `se.call_se` scores each stitched region by its summed signal (`Loci.signal(agg='sum')`, the total ROSE ranks by) instead of mean signal × width. A bigWig mean averages only the bases with data, so mean × width inflated regions with gaps in coverage (nf-core bigWigs carry no zero intervals). SE calls change at the margin of the knee; `agg` can no longer be passed through.

---

## v2.0.1 — polars 2.0

A bug fix for polars 2.0.0 (released 2026-10-06), which names the columns of a headerless file `column_0, column_1, …` (1.x: `column_1, column_2, …`) and rejects a `new_columns` list shorter than the file. The GTF / GFF3 readers behind `Genes.make`, the BED-like table reader behind `as_loci` / `Loci.make`, and `hichip.shortrange_ends` selected columns through those names: the first two raised a `SchemaError`, the HiChIP reader silently returned no rows. All of them now select columns by position, on polars 1.x and 2.x alike. No API change.

---

## v2.0.0 — columnar only

`2.0.0` makes the columnar tables introduced in 1.1 **the** API. `genomeblocks.Loci`, `Genes`, `Pairs`, `Architecture` and `Atlas` are tables of numpy columns whose row number is the join key; the 1.x object API (`Loci` as a list of `Locus`, `Gene` / `Transcript` / `Exon` trees, `list[Pair]`, `Architecture` as a `graph_tool.Graph`) is gone, and so is the `genomeblocks.columnar` subpackage — its contents are now the top-level names. There are no compatibility shims. Upgrade: `pip install -U genomeblocks`. The 1.1 documentation stays online: pick **1.1** in the version menu at the top of every page.

### What 2.0 is

- **Tables.** `Loci` (`codes` / `starts` / `ends` / `strands` + `cols`), `Genes` (three linked `Loci`: genes, transcripts, features), `Pairs` (BEDPE: anchors `a`, `b` + columns), `Architecture` (vertices = a `Loci`, an edge table with `ep` columns, `vp` vertex columns), `Atlas` (bins × tracks), plus `Locus` / `LocusView`, `GeneView` and `Genome`. Every container has `shape`, `columns`, `head`, `tail`, `describe`, `_repr_html_`.
- **One boundary, explicit exits.** `gb.as_loci(x)` turns a path (BED / narrowPeak / CSV / TSV / parquet), a region string, a `Locus`, pandas / polars / pyarrow / bioframe / PyRanges / pybedtools frames, dicts of columns, structured arrays, an AnnData or a list of regions into a `Loci`, and every public function calls it on its inputs. Out: `to_pandas` / `to_polars` / `to_arrow` / `to_bioframe` / `to_pyranges` / `to_bedtool` / `to_cgranges` / `to_anndata` / `to_records` / `to_numpy` / `to_bed` / `save` (parquet); `Architecture` adds `to_networkx` / `to_igraph` / `to_graph_tool` / `to_scipy`.
- **Protocols.** Arrow C stream, dataframe interchange and narwhals on every container, so polars, DuckDB, seaborn, plotly and altair take the objects as they are.
- **Backends.** Six families — intervals, bigwig, motifs, fasta, tables, graph — with a pip-installable default each and other engines on request (`backend=` on a call, `with gb.use_backend(...)`). `gb.backends()` lists them. A requested backend that is missing raises with the install command; there is no silent fallback. `benchmarks/bench_backends.py` times every engine; the test suite checks they agree.
- **Default install is pure pip.** `pip install genomeblocks` gives every default backend except a motif engine (`genomeblocks[motifs]` adds MOODS, `genomeblocks[lightmotif]` the alternative engine; the conda package ships MOODS), `Architecture` included (graph algorithms run on scipy; graph-tool is picked up automatically when installed). Extras: `fast`, `bam`, `viz`, `interop`, `all`.
- **New dependencies:** `narwhals`, `pyarrow`. **Dropped from core:** `pyranges` (now an optional interval backend).
- **Also new:** `Loci.from_anndata` / `to_anndata`, `Loci.liftover` (pyliftover), `Loci.sequences` / `to_seqrecords` / `to_fasta` on any FASTA backend, `Genes.from_frame` / `to_gtf` / `to_bed12` / `representative`, `Pairs.overlapping` / `filter`, `Architecture.from_edges` / `from_frame` / `from_scipy` / `pagerank` / `vertices_frame` / `draw` on any graph backend, `gb.load_motifs` for JASPAR / jaspar16 / TRANSFAC / uniprobe / MEME / Biopython / arrays, motif p-value thresholds, `scan_motifs_profile`, `gb.plot_motif_heatmap`, `gb.igv_html`, `gb.View`.

### Breaking changes

- **Coordinates.** Every table is 0-based, half-open. `Genes.make` converts GTF / GFF3 starts (`start - 1`); 1.x kept raw 1-based GTF starts. A gene's TSS is the 1-bp interval `[t, t+1)` with `t = start` on `+` and `t = end - 1` on `-`; 1.x stored `-` strand TSSs end-before-start.
- **No global state.** The session-wide default `Genome` is gone: each table carries its own, and operations between tables re-code the other side. `set_backend` is gone: use `backend=` per call or `with gb.use_backend(...)`.
- **No legacy API.** `Loci` is not a `list`; `Locus` objects are views (`L[i]`), not stored. `Gene`, `Transcript`, `Exon`, `CDS`, `UTR`, `Pair`, `make_genome`, `scan_motifs` (top level), `Architecture.to_legacy`, `Loci.cgr` and `genomeblocks.columnar` no longer exist.
- **`Architecture` methods take no `loci` argument.** `make(loci, bedpe)` fixes the vertices; `add_mcool(mcool, resolution=...)`, `normalize()`, `annotate(genes)`, `strength()`, `prime_hubs()` work on them. `make(..., trans=True)` keeps inter-chromosomal loops (they get `ep.d = inf` and are normalised against the mean trans weight); `dmax` applies to cis loops only.
- **Motif functions take `motifs` and `format=`**, not a JASPAR path: `motifs` is a path, a `Library`, Biopython motifs or matrices; `format` is `'jaspar'` (default), `'jaspar16'`, `'transfac'`, `'uniprobe'` or `'meme'`. Results are aligned to the input rows (index = uid); windows that cannot be read count 0. `scan_motifs_profile` returns `(M, names)`.
- **`signal(backend=...)`** names the bigWig engine: `'pybigtools'`, `'pybigwig'` or `'python'` (the pure-Python reader; 1.x called it `'bigwig'`).
- **The browser draws from the tables**: `browser(region, tracks)` takes bigWig paths or handles, BAM paths, `Pairs` or `.bedpe` paths, `Genes`, and anything `as_loci` takes. `architecture_draw.draw(arch, loci, region)` became `A.draw(region, layout=...)`.
- **Graph-tool is optional.** `Architecture` is not a `graph_tool.Graph`; `A.graph()` / `A.to_graph_tool()` build one on demand when graph-tool is installed.

### Migration: 1.x → 2.0

| 1.x | 2.0 |
|---|---|
| `Loci([Locus(...), ...])`, `Loci(list_of_locus)` | `Loci.from_records([...])` or `gb.as_loci([...])` (tuples, region strings and `Locus` objects all work) |
| `Loci(list(genes.annot['prom']))` | `genes.get_tss().slop(genes.promoter_r)` (already a `Loci`; `genes.annot['prom']` is the merged version) |
| `loci.cgr` (the cgranges index) | gone — the interval engine is a backend: `loci.intersect(o, backend="cgranges")` or `with gb.use_backend(intervals="cgranges")`; `loci.to_cgranges()` builds the index for your own code |
| `loci.uids` → `{uid: Locus}` | `loci.uids` → `{uid: row}`; `loci[uid]` → a `LocusView`; `loci.row(uid)` |
| `for locus in loci:` to build columns | vectorised: `loci.starts`, `loci.lengths`, `loci.centers`, `loci["score"]`; `loci["new"] = values` |
| `Pair`, `read_bedpe(path)` → `list[Pair]` | `Pairs.make(path)` (a table; `read_bedpe` returns it too); `P.a`, `P.b`, `P["score"]`, `P.distance`, `P.is_cis` |
| `pair_to_bed(pairs, loci)` | `Pairs.overlapping(loci, r=..., both=...)`; `Pairs.anchors_overlap(loci)` for the two masks |
| `make_genome(fasta)` | `gb.read_fasta(fasta)` (a `{chrom: sequence}` dict) or `Genome.from_fasta(fasta)` (names and sizes); FASTA paths / dicts / handles are accepted directly by `sequences`, `scan_motifs*`, `browser` |
| `scan_motifs(loci, fasta, jaspar_path)` | `loci.scan_motifs(fasta, motifs, format="jaspar")` — `motifs` is a path, a `Library` (`gb.load_motifs`), Biopython motifs or matrices |
| `scan_motifs_matrix(..., jaspar=...)` | `scan_motifs_matrix(loci, fasta, motifs, format=..., threshold=... or pvalue=...)`; the result index is the uid, aligned to the rows |
| `Architecture.make(cre, bedpe).add_mcool(cre, mcool, resolution=r)` | `Architecture.make(cre, bedpe).add_mcool(mcool, resolution=r)` |
| `arch.normalize(cre, source="w", name="n")` | `A.normalize(source="w", name="n")` |
| `arch.annotate(cre, genes)` | `A.annotate(genes)` |
| `arch.strength(key="n")`, `arch.prime_hubs(key="n")` | unchanged names; `A.vp.strength`, `A.vp.gene`, `A.vp.annot` are arrays aligned to `A.loci` |
| `arch.vp.uid[v]`, `arch.vertex(uid)` | vertex `i` is `A.loci` row `i`: `A.loci.uid[i]`, `A.loci.row(uid)`; `A[uid]` and `A.neighbors(uid)` still answer by uid |
| `graph_tool.all` on `arch` | `A.graph()` / `A.to_graph_tool()` (graph-tool), `A.to_networkx()`, `A.to_igraph()`, `A.to_scipy()`; `A.components()`, `A.pagerank()` on any graph backend |
| `architecture_draw.draw(arch, loci, region)` | `A.draw(region, layout="spring" | "circular" | "genomic", backend=None)` |
| `Gene` / `Transcript` / `Exon` / `CDS` / `UTR` objects, `genes.genes[name].transcripts[...]` | the three tables `genes.genes`, `genes.transcripts`, `genes.features` (0-based) + `GeneView`: `genes["TP53"].tss` / `.transcripts` / `.exons` / `.canonical`; `genes.to_pandas("transcripts")` |
| 1-based GTF starts in `Genes` | 0-based: `start - 1` is applied at parse time; `Genes.from_frame(df, one_based=True)` for a frame that still carries GTF starts |
| `-` strand TSS stored as `end` with `start > end` | `[end - 1, end)`: `genes.get_tss()`, `genes["X"].tss` |
| `genes.annotations(loci)` / `nearest_genes(loci)` | unchanged; they take anything `as_loci` takes and return one row per input row |
| `import genomeblocks.columnar as gbc; gbc.Loci` | `import genomeblocks as gb; gb.Loci` — `genomeblocks.columnar.*` → `genomeblocks.*` |
| `gbc.Architecture.make(cre, "loops.bedpe").add_mcool(...)` | unchanged shape; `Pairs` replaces the BEDPE list, `trans=True` by default |
| `set_backend("pyranges")` | `backend="pyranges"` on the call, or `with gb.use_backend(intervals="pyranges"):` |
| `signal(loci, bws, backend="bigwig")` (the pure-Python reader) | `loci.signal(bws, backend="python")`; `"pybigtools"` (default) and `"pybigwig"` are the others |
| `signal(..., bigwig=...)` with the `genomeblocks.bigwig` module | the reader moved to `genomeblocks.backends._bbi`; use the `backend=` name |
| `compare_heatmap(a, b, bigwigs)` | unchanged; `a` and `b` are anything `as_loci` takes |
| `browser(region, {"loops": read_bedpe(p)})` | `browser(region, {"loops": "loops.bedpe"})` or a `Pairs` |
| `Atlas.make(beds)`, `loci.enrich(atlas)` | unchanged; inputs go through `as_loci`, `atlas.to_pandas()` is the track table |
| `Loci.make(path)` returning unsorted rows in file order | `Loci.make` sorts into genome order (`sort=False` keeps file order); `as_loci(path)` keeps file order |

{: .tip }
> If a 1.x script breaks on `AttributeError: module 'genomeblocks' has no attribute ...`, the name is in the table above. `gb.__all__` lists the whole 2.0 surface.

### Also in 2.0

- `Loci.make` reads narrowPeak / broadPeak columns under their standard names with `keep=True` (or a list), refuses `.gtf` / `.bedpe` with a pointer to the right constructor, and reads `.gz`.
- `Genes.make(..., chr_map={'1': 'chr1'})` renames chromosomes while parsing; GFF3 and Ensembl spellings (`five_prime_utr`, `gene_biotype`) are recognised; duplicate gene ids are handled.
- `Loci.tile` / `tile_genome` take sizes from a dict, a `.chrom.sizes` path, a Series, a `Genome` or a cooler.
- `nearest` reports the gap in bases (0 for overlaps and book-ended intervals) and `(-1, -1)` when the chromosome has nothing, on every backend.
- `Loci.liftover(chain)` walks each end inward by up to `1 - min_match` of the length before dropping a row (UCSC's base-fraction rule); `cols['source_row']` says where each row came from.
- `select_isoforms` and `Genes.make(cre=, bw=)` accept any peak input (a list of peak sets is merged) and bigWig paths or handles.
- `count_pairs` / `count_pairs_2d` detect HiC-Pro, 4DN `.pairs` and Juicer layouts; `read_pairs_chunks` streams any of them.
- `se.call_se` returns the stitched regions as a `Loci` with `rank`, `signal` and `is_se` columns; `hichip.shortrange_track` writes coverage bigWigs / MACS3 input from pairs files.
- The one-file viewers (`igv_html`, `View`) draw genes from the 0-based tables and signal through the bigWig backends.

---

## v1.1.0 — columnar foundation

`1.1.0` adds `genomeblocks.columnar`, a table-first foundation that sits next to
the classic API (which is unchanged). It also adds a benchmark suite and fixes
every slow path that suite found. Upgrade: `pip install -U genomeblocks`
(`pip install -U "genomeblocks[columnar]"` adds polars and pyarrow).

### `genomeblocks.columnar` (new)

CREs, genes and the Architecture are numpy tables that share one `Genome`, and
the row number is the join key: row `i` of the CREs is row `i` of the labels,
the signal cube and every graph column.

```python
import genomeblocks.columnar as gbc
cre   = gbc.Loci.make("atac.narrowPeak")
genes = gbc.Genes.make("gencode.gtf")              # GTF or GFF3
A = (gbc.Architecture.make(cre, "loops.bedpe")
       .add_mcool("hic.mcool", resolution=5000)
       .normalize().annotate(genes).strength())
A.chrom("chr8"); A.cis; A.trans                    # zero-copy views
```

- `Loci`: genome-sorted columns, vectorised overlap / merge / nearest, and
  hand-off to pandas, polars, Arrow and parquet. Classic functions such as
  `signal()` run on it unchanged.
- `Genes`: genes ⇄ transcripts ⇄ features linked by row numbers, GTF and GFF3
  (GENCODE and Ensembl style), and a vectorised `select_isoforms`.
- `Architecture`: one edge table sorted into per-chromosome cis blocks plus a
  trans block. Trans loops are kept and normalised against the mean trans
  weight. Includes `near` / `support`, graph-tool on demand, and parquet
  save / load.
- `hichip` (short-range HiChIP ends → coverage bigWig / MACS3 input), `se`
  (ROSE-style super-enhancers), and `view` / `igv` (one-file shareable browsers).
- Measured against 1.0.1, the whole pipeline in a fresh process takes 43 s →
  2.7 s with identical edges, weights, O/E, labels and hubs, and peak memory
  drops from 1.26 GB to 0.78 GB.
- polars and pyarrow are optional: without them parsing falls back to pandas
  with identical results (parquet save / load needs pyarrow).

(In 2.0 these tables became the top-level API; `genomeblocks.columnar` no longer exists.)

### Faster, and one crash fixed (classic API)

The new `benchmarks/` suite times every block against the tools people would
otherwise use (results: [Benchmarks]({{ '/benchmarks/' | relative_url }})). Every fix below was
checked to give output identical to 1.0.1.

- **`Architecture.normalize` no longer crashes on inter-chromosomal edges.**
  Trans edges get `ep.d = inf` and an expectation equal to the mean trans
  weight. The power law is fitted on cis edges only, so cis-only graphs give
  bit-identical O/E, and `prune()` keeps trans edges.
- The pure-Python overlap index (used whenever `cgranges` is missing, i.e. on
  pip installs) is now O(log n + k) per lookup: `A & B` on 100k × 100k peaks
  takes 24.5 s → 0.24 s.
- `add_mcool` 45×, `strength` 150× and `normalize` 14× faster (array work
  instead of per-edge loops).
- `count_pairs` / `count_pairs_2d` are 3–4× faster, `scan_motifs_matrix`
  3.5×, and `Loci.sort` / `merge` 2–3×. The pure-Python bigWig reader is 1.7×
  faster on sorted peaks.
- `from genomeblocks import Loci` no longer imports matplotlib, pandas or
  scipy: ~1.1 s → ~0.2 s.
- `signal()` uses `fillna=` on pybigtools ≥ 0.3, so there is no deprecation
  warning on every call. `Loci[np.int64(i)]` works.
- **Behaviour change:** `signal(workers=n)` now honours `n` up to the core
  count; it used to be silently capped at half the cores. `workers=None`
  asks for half the cores.

### ATAC-supported isoforms

`Genes.make()` / `Genes.make_ucsc()` take `cre` (peaks: a path, a `Loci`, or a list)
and/or `bw` (bigwigs), plus `r` (TSS half-window, defaults to `promoter_r`) and `kw`;
the new `Genes.select_isoforms()` does the same job on an already-parsed object. Each gene is pointed at the longest isoform whose TSS is open
in your data instead of its longest annotated isoform, which keeps long silent
isoforms (TGFBR3 and friends) from dragging a gene's body and TSS across the locus.
Transcripts gain `tss_score` / `tss_support` / `tss`, genes gain `canonical` /
`canonical_transcript` / `set_span()`, and no transcript is dropped. See the
[Genes guide]({{ '/guide/genes/' | relative_url }}).

## v1.0.1 — pip-install fix

`1.0.0` listed `cgranges` (Heng Li's C interval index) as a dependency, but
**`cgranges` is not published on PyPI**, so `pip install genomeblocks` failed
with `No matching distribution found for cgranges`.

- `cgranges` is no longer a pip dependency. When it isn't importable,
  genomeblocks now uses a **pure-Python interval index** with identical overlap
  results, so `pip install genomeblocks` works out of the box. Install
  `cgranges` (conda, or `pip install git+https://github.com/lh3/cgranges`) for
  the fast C path on large sets.

If you installed `1.0.0` from PyPI and hit the error, upgrade:
`pip install -U genomeblocks`.

---

## v1.0.0 — first stable release

`genomeblocks` v1.0 is the first release with a frozen public surface, a full
synthetic test suite, and complete module documentation. The public API is the
set of names re-exported from the top-level package plus the `Atlas` class:

```python
from genomeblocks import (
    Locus, Exon, CDS, UTR,          # single intervals
    Loci,                            # interval container + set algebra
    Gene, Transcript, Genes,         # gene models / GTF parsing
    Architecture,                    # chromatin-contact graph
    Atlas,                           # GIGGLE-style enrichment
    signal, tmm, compare_heatmap,    # bigWig signal
    scan_motifs, make_genome,        # motif scanning
    browser,                         # region viewer
    coverage,                        # BAM per-base coverage
)
```

### Public surface

The building blocks and their entry points:

| Block | Build from | Key methods |
|---|---|---|
| `Loci` | `.make(bed)`, `.tile`, `.from_frame` | `& | - ^`, `slop`, `sort`, `merge`, `nearest`, `signal`, `enrich`, `liftover` |
| `Genes` | `.make(gtf)`, `.make_ucsc` | `annotations`, `nearest_genes` |
| `Architecture` | `.make(bedpe)` | `add_mcool`, `normalize`, `annotate`, `strength`, `prime_hubs` |
| `Atlas` | `.make(beds)` | `search`, `bootstrap`, `save`/`load` |
| `signal` | `loci.signal(bigwigs)` | `tmm`, `plot_heatmap`, `compare_heatmap` |
| `browser` | `browser(region, tracks)` | mixed bigWig / BAM / bed / bedpe / gene tracks |

### Correctness fixes since the pre-1.0 code

- **`Locus` ordering across chromosomes.** `>` and `>=` returned the *less-than*
  result across chromosomes, so `a > b` and `b > a` could disagree with `<`.
  Cross-chromosome comparisons are now consistent. Within-chromosome ordering
  (and therefore `Loci.sort` / `merge`) was already correct.
- **`Locus` is now hashable** (by its UID), so a `Locus` can be used in a `set`
  or as a `dict` key — matching its value-like `__eq__`.
- **`Architecture.copy()` / `subgraph()` preserve property types.** Types were
  inferred from a sampled Python value, but graph-tool returns booleans as
  ints, so `bool` vertex/edge properties were silently copied as `double`.
  Property maps now keep their exact graph-tool value type (and empty graphs
  keep their properties too).
- **`Genes.make` no longer crashes on a generic `UTR` feature without a CDS.**
  A non-coding transcript (or a `UTR` line preceding its `CDS`) used to raise
  `IndexError`; the 5′/3′ inference now falls back safely.
- **Signal memory guard checks RAM, not disk.** The `signal()` size check now
  compares the requested cube against available physical memory (it previously
  measured free space on `/`), and raises a clearer `MemoryError`.

### `browser` import is now unambiguous

The region-viewer drawing code moved from `genomeblocks/browser.py` to
`genomeblocks/browserview.py`, so the public name `browser` is **always the
callable** — the old `'module' object is not callable` footgun (where a stray
`import genomeblocks.browser` shadowed the function) is gone:

```python
from genomeblocks import browser              # the function
from genomeblocks.browserview import browser  # equivalent
```

### Testing

The suite is fully synthetic — no external genome / bigWig / ChIP-Atlas data —
and covers both unit helpers and end-to-end pipelines (a real bigWig written
in-test and read back through both signal backends, motif scanning on a planted
PWM, `Atlas` enrichment, a `Loci → Genes → Architecture` pipeline, and a
headless `browser()` render):

```bash
pip install -e ".[test]"
pytest
```

`graph-tool` must be importable for the `Architecture` tests (it is the one
conda-only dependency).

---

## Upgrade notes (1.0)

There is no prior stable release to migrate from — v1.0 is the baseline. If you
were tracking `main` before the 1.0 tag, note that several exploratory
`Architecture` methods (`make_spread`, `make_clique`, `cluster`, `focus`, …),
the `Tags` layer, and a handful of `Genes` helpers were removed in the run-up to
1.0. Use the public surface in the table above.

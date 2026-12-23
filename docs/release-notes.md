---
title: Release Notes
parent: Advanced
layout: default
nav_order: 3
permalink: /release-notes/
---

# Release Notes
{: .no_toc }

## Table of contents
{: .no_toc .text-delta }

1. TOC
{:toc}

---

## v3.0.0 — a relational model

Version 3 is a relational model for regulatory genomic data. Each dataset is one object that carries its assembly and every column it came with, and operators combine objects row by row. It keeps the tables of 2.x (`Loci`, `Pairs`, `Genes`, `Assembly`, `Locus`), adds records, tables without positions, handles on signal and contact files, joins and three optional modules (`motifs`, `enrich`, `norm`), and removes the analyses and viewers that 2.x built on top. There are no compatibility shims. A removed name raises `AttributeError` or `ImportError`, and a removed argument raises `TypeError`. The 2.0 documentation stays online under **2.0** in the version menu at the top of every page.

```bash
pip install -U genomeblocks        # 3.0
pip install "genomeblocks<3"       # stay on 2.0.1
```

### Renamed

- **`Assembly` holds the chromosomes.** The object of chromosome names, codes and sizes is `gb.Assembly`, passed as `assembly=` and held in `.assembly`.
- **Files are read with `.read`.** `gb.Loci.read`, `gb.Pairs.read`, `gb.Genes.read`, `gb.Genes.read_ucsc`, `gb.Variants.read` and `gb.Table.read` read a file, as `gb.Signal.read` and `gb.Contacts.read` do, where 2.x wrote `.make`.

### The objects

- **Each dataset is one object.** A `Loci` holds positions, each interval once, a `Pairs` two positions per row, and a `Genes` a gene model. Every object carries its `Assembly` and keeps every column it came with. A set of datasets is a plain dict, such as `{"lncap": gb.Loci.read(...), "pc3": gb.Loci.read(...)}`.
- **Records stand at positions.** `gb.Block(table, at=("chrom", "start", "end"))` holds several records at one position, such as copy-number segments of many patients, with a sample as one more column. `block.at` is the `Loci` of their distinct positions. Records take the verbs of a `Loci`, and they meet other objects where they stand. A kind of records of your own is a subclass of `gb.Block`, and its verbs return that subclass.
- **`gb.Variants.read` reads the variant calls of a cohort from VCF** as records. `gb.Variants.read("cohort.vcf.gz")` gives one record per alternate allele that a sample carries, with a `sample` column, so a cohort of any size is one object, and homozygous reference and missing genotypes are not stored. A multi-allelic line is split into its alleles. `dosage` counts the copies of the allele and `phased` says the genotype is written with `|`. Each record stands at the reference bases its allele changes, after REF and ALT are cut to their shortest form, and `type` says `snv`, `deletion`, `insertion`, `mnv`, `delins` or `symbolic`. `pos`, `ref` and `alt` stay as the file writes them. A mapping `{sample: path}` reads one file per sample, `samples=` chooses sample columns, `keep=` and `fields=` add INFO and FORMAT keys with per-allele values split to the record's allele, and `within=` keeps the records that overlap a `Loci` as the file is read in pieces. `genotypes="missing"` reads the genotypes with no called allele as records of their own, which tells a patient not called in a region from one called there without a variant, and `vcf_samples(path)` in `genomeblocks.backends.tables` lists the sample columns of a file. `Loci.read` reads the sites of a VCF, one row per line, and when two lines share a position its message points to `Variants.read`.
- **A table without positions joins by a key.** `gb.Table.read("expression.tsv")` reads a `.tsv`, `.txt` or `.csv` file. `obj.attach(table, on="gene_name")` matches its columns to the rows of a `Loci`, `Pairs`, `Genes` or records on a key column both hold. A row whose key the table lacks gets NaN, and a key the table holds twice raises.
- **Genes meet at their promoters.** A `Genes` meets other objects at one promoter window per gene, 1 kb on each side of its start site, so `genes & cpgs` is the genes with a CpG in their promoter and `cre @ loops @ genes` joins regions to genes through loops at their promoters. `genes["KLK3"]` is one gene and meets other objects the same way, as in `cre & genes["KLK3"] @ loops`. `genes.cols["tpm"]` reads a gene column, as `cols` does on a `Loci` and a `Pairs`. `genes.promoters(r=, by=)` gives the windows as a `Loci` with the gene columns and `transcript_id`, and `by="tpm"` picks the transcript with the highest value of that column.
- **`gb.Pairs.link(table, a, b, on=(key_a, key_b))`** builds pairs from a table of keys, such as eQTL pairs of a variant and a gene. **`Pairs.resize(r)`** gives the same loops with anchors of `r` bases on each side of each anchor's midpoint.
- **Handles.** `gb.Signal.read(path_or_paths, stat=, r=, missing=)` is a bigWig, or several averaged, and `gb.Contacts.read(path, resolution=, balance=, share=, flank=, min_distance=)` a `.cool` or `.mcool` matrix or the read pairs of a `.pairs` or `.allValidPairs` file. A handle reads its file when it is measured. The options of a call win over those of the handle, and those of the handle over the defaults.

### Operators and joins

- **Set algebra keeps rows of the left object.** `a & b` keeps the rows of `a` that meet a row of `b`, and `a - b` the rows that meet none. `a | b` is the rows of `a`, then the rows of `b` that meet no row of `a`, so each site appears once. `a ^ b` is the rows of each that meet none of the other, and `a + b` puts two objects of one kind together, every row of both, an identical interval once. The right-hand side may be a `Loci`, a `Genes` (at its promoters), a `Pairs` (at either anchor), records, a join (the rows it reaches), a `Locus` or a region string. Between two `Pairs`, `&`, `-`, `|` and `^` meet loop by loop, on both anchors.
- **`@` joins.** `a @ b` is the pairs of rows that overlap, `a @ L` the rows of `a` seen through the pairs `L` to their other ends, and `a @ L @ b` the rows of `a` and `b` with a pair between them, one end on each. Longer routes are written the same way, and `@` binds tighter than `&` and `-`. The result is a join, `gb.Chain`.
- **A join is a table of its pairs.** Several loops between the same two rows are one pair, which carries the sum of each numeric loop column, the number of loops `n` and the distance `d` between the midpoints of the two rows. `collect()` returns the pairs as a DataFrame with the columns of every step, and `collect(once=True)` lists each unordered pair of one table once. A column only one step has is written bare (`j.sum("contact")`). A shared name is written `label.column`, with labels by kind (`loci`, `loci_2`, `pairs`, `genes`, `promoters`, `anchors`, `records`, `positions`). A join has `where`, `count`, `sum`, `max`, `min`, `mean`, `measure`, `array`, `collect`, `rows`, `mask`, `block`, `melt`, `head`, `tail`, `shape`, `columns` and the `to_*` converters.
- **Reductions are numpy arrays.** `count`, `sum`, `max`, `min` and `mean` give one value per row of the object a join starts from, and `by=` the label of the last step reduces per row of the object it ends on. A row joined to nothing gets 0 from `count` and `sum` and NaN from `max`, `min` and `mean`, and NaN values are left out. Assign the array to keep it: `genes["loops"] = (genes @ loops @ cre).count()`.
- **`where` filters a join.** `(cre @ loops @ cre).where("d < 1e6 and contact >= 10")` keeps the pairs for which the expression holds. `j["x"] = values` sets a column of the pairs of a two-step join.
- **A join is a sparse array.** `j.array()` is a scipy `csr_array`, rows of the left object by rows of the right one, and `j.array("score")` weighs it by a column. `a @ L.score @ b` and `a @ calls.dosage` make a numeric column of the pairs or of the records the weight of the join. `j @ values` is one value per row of the left object and `values @ j` goes the other way. A per-patient matrix is a product: `(cre @ calls).array() @ M` with `M, patients = calls.indicator("sample", levels=patients)`, where `levels=` keeps a column for every patient, also one without a record.
- **Steps compute as they are written.** Every operator works out its rows on its own line, so a wrong name raises there.
- **Two objects on different assemblies do not combine.** An operator between two objects whose assemblies are named differently raises `ValueError`. An object whose assembly has no name combines with either.

### Measuring

- **`measure` and `profile` return arrays and store nothing.** `cre.measure(signal, stat="mean")` gives one value per row, over each row or with `r=` over the window of `r` bases around its midpoint, and `cre["ac"] = ...` keeps it. `cre.profile(signal, bins=100, r=2000)` gives rows by bins, with `-` strand rows read 5' to 3' as the mirror image of `+` rows, and `gb.Locus("chr8:127,735,000-127,742,000").profile(signal, bins=)` one region. `missing=` is the value of a row without data, so `missing=0` averages several files counting a file without data as 0. The same handle can be measured many times with different options. Records are measured once per distinct position.
- **bigWig reads choose their processes.** `measure`, `profile`, `Genes.select_isoforms` and `Genes.promoter_signal` take `workers=`, and by default they read in one process below 5,000 windows and otherwise in one process per 1,000 windows, up to the cpus the process may use (its scheduler affinity, and `SLURM_CPUS_PER_TASK` when set) and at most 8. A number given wins, and the values are the same, bit for bit, for any number. Rows are read grouped by chromosome, and a run of tiles is read with one binned call.
- **Contacts are measured on pairs and joins.** `loops.measure(hic)` reads, for each loop, the stored count of the pixel that holds the midpoints of its two anchors, and `(cre @ loops @ cre).measure(hic)` the pixel between the two rows of each pair. A column kept on a `Pairs` is summed per pair of rows in every join through it.
- **Read pairs are counted on the rows.** `gb.Contacts.read("hichip.allValidPairs", flank=2500)` counts the read pairs between two rows straight from the file, at base-pair resolution and with no bins. An end of a read pair belongs to the row that holds it, else to the nearest row within `flank` bases (a tie goes left), else to no row, and a read pair counts for at most one pair of rows. `flank` has no default, and `flank=0` counts inside the rows only. A cis read pair closer than `min_distance` (1,000 bases) is left out. The counts are raw. HiC-Pro allValidPairs, Juicer medium and 4DN `.pairs` layouts are read as they are, and `genomeblocks.backends.readpairs` counts on any two arrays of rows.
- **`verbose=False` silences the informational warnings** of `measure` and `profile` (rows on chromosomes a file lacks) and of `Pairs.read` (coordinates truncated to integers).
- **`genomeblocks.contacts`** has `observed_over_expected` and `rank_cutoff` as functions on columns. `rank_cutoff` is the ROSE inflection point of a ranked curve, the first point where its scaled slope reaches `slope=` (1 by default). It keeps every value at or above the value at the cut, so equal values are kept or left out together whatever their order (`ties="drop"` leaves them out, `ties="split"` cuts them by their order), and `verbose=False` leaves out its warnings.

### Optional modules

- **`genomeblocks.motifs`** reads MEME and JASPAR motif libraries (`read_motifs`) and scans them with MOODS: `cre.scan("motifs.meme", fasta="hg38.fa", r=100)` gives the hits as records at their sites, and `summary` and `compare` rank motifs within one set or between two. MOODS installs with `pip install MOODS-python` and is imported when a scan runs.
- **`genomeblocks.enrich`** ranks thousands of interval sets, such as public peak sets, by their overlap with a query, with GIGGLE's contingency table and score. `Collection.read` packs the sets once, `save` and `load` keep them, and `cre.enrich(collection)` gives one row per set, best first.
- **`genomeblocks.features`** puts motif hits, the sets of a `Collection` or any column of records in one sparse matrix of regions by features: `M, motif = features(cre, hits, "motif", rows="row")`. `compare(M, motif, a, b)` ranks the features that one group of regions has more often than another, with Fisher's exact test.
- **`genomeblocks.norm`** computes edgeR's TMM factors (`tmm_factors`), counts per million (`cpm`) and TMM-normalised values (`tmm`) in numpy, on a matrix of features by samples.

### Columns and tables

- **Columns are read and set by name.** `t["x"]` reads a column and `t["x"] = values` sets one, and `cols["x"]` reads one on a `Loci`, a `Pairs` and a `Genes` (its gene columns). `t.where("x > 5")`, `t.where(mask)`, `t.where(name="e1")` and `t.where(klass=[...])` filter rows, `t.top(n, "x")` keeps the `n` rows with the highest values, `t.take(rows)` and `t.sample(n, seed=)` pick rows in table order, and `t.melt(columns, id=)` gives the long form for seaborn. `M, levels = t.indicator(column, levels=None)` is a sparse matrix of rows by the values of a column: the distinct values, sorted, or exactly `levels` in that order, where a level no row holds is a column of zeros and a value not listed raises.
- **`Loci.shuffle(seed=)`** places every row at random on its chromosome, keeping its length, strand and columns.
- **`Pairs.read` keeps every column** of a BEDPE file, and an extra column whose values are all numbers is read as a number. `Loci.liftover` keeps every column and sets the new assembly.
- **`Loci.read` reads bedGraph.** For `.bedGraph` and `.bdg` files, gzip too, column 4 is the float column `value`.
- **`keep=` renames columns as a file is read.** A mapping keeps its keys and names each column by its value, as in `Loci.read("cre.narrowPeak", keep={"signalValue": "signal"})` and `Loci.read("gwas.vcf", keep={"id": "rsid", "P": "pvalue"})`. `Loci.from_frame` and the other frame readers take it too. A new name given twice and a new name that is `chrom`, `start`, `end` or `strand` raise `ValueError`.
- **`keep=` raises on a name that is absent.** `Loci.read("cre.narrowPeak", keep=["signalValue", "nope"])` raises `ValueError`, names the column and lists the columns the file can keep. The frame readers do the same. A string keeps the one column of that name, so `keep="name"` reads like `keep=["name"]`.
- **`Loci.read` reads VCF.** For `.vcf` files, gzip and bgzip too, each record is the one base at POS, whatever the length of REF. `keep=` names `id`, `ref`, `alt`, `qual`, `filter` and INFO keys as the file spells them, and INFO keys are typed by the header. FORMAT and the sample columns are read by `gb.Variants.read`.
- `Loci.count_overlaps`, `Loci.coverage`, `Loci.subtract`, `Loci.complement` and `Loci.rename_chroms`. Every `Loci` constructor takes `on_duplicate=`.
- `Genes.take`, `Genes.overlaps`, `Genes.promoters`, `Genes.promoter_signal` and `Genes.nearest`. Gene keys resolve without case or version, as in `G["tp53"]` and `G["ENSG00000141510.5"]`.
- `Pairs.overlaps` and `Pairs.bin_size`. A loop has no direction: a row from `v` to `u` repeats an earlier row from `u` to `v`, and `on_duplicate=` decides what happens to it, so a loop listed both ways counts once.
- `Assembly.from_bigwig` reads chromosome names and sizes from a bigWig header, so `Loci.tile_genome(Assembly.from_bigwig(path), 5000)` tiles the chromosomes a track covers.
- `gb.__all__` lists the whole public surface: `Assembly`, `Block`, `Chain`, `Contacts`, `Genes`, `Loci`, `Locus`, `Pairs`, `Signal`, `Table`, `Variants` and `read_fasta`.

### Removed

Everything in this table is gone from 3.0. Stay on 2.0.1 if you need it.

| 2.0.1 | 3.0.0 |
|---|---|
| `gb.Architecture`, the contact graph, hubs, `add_mcool` | Loops are a `Pairs` and a contact matrix is a `gb.Contacts`. Most methods are a join. See [Architecture as joins](#architecture-as-joins) |
| `Loci.signal`, signal cubes, `plot_heatmap`, `plot_profiles`, `gb.compare_heatmap` | `cre.measure(signal, stat=)` gives one value per row, and `cre.profile(signal, bins=, r=)` the bins of every row, the rows by bins of a cube. There are no plots |
| `gb.tmm` | `genomeblocks.norm.tmm` |
| `gb.Atlas`, `Loci.enrich_mc` | none. `Loci.enrich(collection)` ranks a collection of interval sets by overlap, and `Loci.shuffle(seed=)` draws a background |
| `motifs_draw`, `gb.load_motifs`, `Loci.scan_motifs`, `Loci.scan_motifs_matrix` and its variants, `gb.plot_motif_heatmap` | `genomeblocks.motifs.read_motifs` and `Loci.scan(motifs, fasta=)`, which gives records of hits. There are no motif plots |
| `genomeblocks.se` and `Loci.call_se` | none |
| `genomeblocks.hichip` | none |
| `genomeblocks.bam`, `gb.coverage` | none |
| `gb.browser`, `gb.View`, `gb.igv_html` | none |
| `bedpe.count_pairs`, `count_pairs_2d`, `read_pairs_chunks`, `Loci.count_pairs`, `Loci.count_pairs_2d` | none. `gb.Contacts.read` counts read pairs on the rows of a `Pairs` or a join |
| `interop.cube_to_xarray`, `cube_to_anndata`, `cube_to_pandas` | none |
| `progress=` of `Genes.select_isoforms` | drop the argument |

Work that sat on the development branch after 2.0.1 and never reached a release is not in 3.0 either. That is `Expression`, the loop callers, the `stats` module and the bigWig writers. It stays in the git history of the `redesign` branch.

### Architecture as joins

`Architecture` held one table of regions and a graph of contacts between them. In 3.0 the regions are a `Loci`, the loops a `Pairs`, the contact matrix a `gb.Contacts`, and the graph is the join of the regions with themselves through the loops. The example runs on the files the [Quickstart]({{ '/quickstart/' | relative_url }}) writes.

```python
import genomeblocks as gb

cre = gb.Loci.read("atac.narrowPeak")                                           # the regions
loops = gb.Pairs.read("loops.bedpe")
cc = cre @ loops.resize(2500) @ cre                                             # A = Architecture.make(cre, loops), r=2500
cc["contact"] = cc.measure(gb.Contacts.read("hic.cool", resolution=5000, share=True))   # A.add_mcool(path, resolution=5000)
cc.sum("contact")                                                               # A.strength("w")
# -> array([30., 25., 50.,  5.,  8.,  8.])
```

The rows marked *same numbers* were compared with `Architecture` of genomeblocks 2.0.1 on one set of synthetic files: 8,888 regions on three chromosomes, 6,000 loops with 5 kb anchors, a 5 kb matrix and `r=2500`. The join listed the same 295,544 pairs of regions as the graph, each once with `cc.collect(once=True)`, with the same distances and the same degree per region. The contacts agreed for every pair except the pairs whose two regions lie in one bin: 3.0 gives them 0, where 2.0.1 gave them a share of the diagonal pixel. 3.0 also places a region in the bin of its midpoint, where 2.0.1 used the bin of its start, so a region that crosses a bin edge reads another pixel. The comparison file held no such region.

| `Architecture` | 3.0 | Checked |
|---|---|---|
| `make(loci, bedpe, r=)` | `cre @ loops.resize(r) @ cre`, with `r=2500` for the default | same numbers |
| `make(..., dmax=, trans=)` | a filter on the joined pairs such as `cc.where("d <= 1e6")` or `cc.where("d < inf")`. `d` is the distance between the two regions, where `dmax` was the distance between the two loop ends | no |
| `ep.d` | the column `d` of the joined pairs | same numbers |
| `add_mcool(path, resolution=)` | `cc.measure(gb.Contacts.read(path, resolution=, share=True))` | same numbers, except for two regions in one bin |
| `add_mcool(..., balance=)` | `balance=` of `gb.Contacts.read` | no |
| `add_mcool(..., weights=)`, `diagonal=True` | none | |
| `normalize()` | `observed_over_expected(e["contact"], e["d"])` on `e = cc.collect()`, kept with `cc["oe"] = ...` | no. It follows the contacts |
| `prune()` | the filter `cc.where("d > 0")` | no. The comparison file held no pair at distance 0 |
| `strength(key)` | `cc.sum("contact")` | same numbers, except for two regions in one bin |
| `degree` | `cc.count()` | same numbers |
| `elbow(key)`, `prime_hubs()` | `rank_cutoff(values, ties="split")` on the strength. The default, `ties="keep"`, also keeps the values equal to the one at the cut, so it differs where values tie there | no |
| `neighbors(x)`, `A[uid]` | `cre.where(...) @ loops.resize(r) @ cre` | same numbers |
| `near(region)` | `(cre & "chr1:1,000,000-1,200,000") & cre @ loops.resize(r)` | same numbers |
| `chrom(c)`, `cis()`, `trans()` | `where("chrom == ...")` on the rows, and `cc.where("d < inf")` or `cc.where("d == inf")` on the pairs | no |
| `subgraph(...)`, `region(...)` | a join of filtered rows, such as `cre.where(...) @ loops @ cre.where(...)` | no |
| `edges_frame()`, `to_scipy(weight)` | `cc.collect(once=True)`, `cc.array("contact")` | no |
| `vertices_frame()` | `cre & cre @ loops` | no |
| `components()`, `pagerank()`, `graph()` | none in the package. `cc.array()` feeds `scipy.sparse.csgraph` or networkx | no |
| `gene_anchors(genes, r=, mode="overlap")` | `(genes.promoters(r) @ cre).collect()` | no |
| `gene_anchors(..., mode="center")` | `(genes.promoters(r) @ cre.resize(1)).collect()`, the regions whose midpoint lies in the window | no |
| `gene_links(genes, r=, activity=)` | the pairs of `(genes @ cre @ loops @ cre).collect()` and a pandas group-by for `contact`, `share` and `abc` | no |
| `group_contact(groups, split=)` | `M.T @ cc.array("contact") @ M` with `M, groups = cre.indicator("group")`: the contact between every two groups | no |
| `annotate(genes)` | `genes.labels(cre)` and `genes.nearest(cre)` give the label and the nearest gene. The gene of the strongest promoter neighbour is a pandas step on `(cre @ loops @ genes).collect()` | |
| `A \| B`, `A & B` on two graphs | `&`, `-`, `\|` and `^` between two `Pairs` meet loop by loop. Two joins do not combine | |
| `save`, `load` | none. A join is rebuilt from its files | |
| `draw`, `draw_tables` | none | |
| `Contacts.matrix`, `expected`, `virtual4c`, `decay` | none. The reader looks up pixels for pairs of rows and does not return dense matrices | |

### Install

| 2.0.1 | 3.0.0 |
|---|---|
| requirements numpy, pandas, pyarrow, narwhals, scipy, matplotlib, pybigtools, cooler, tqdm | numpy, pandas, pyarrow, narwhals, scipy, polars, pybigtools and h5py. matplotlib, cooler and tqdm are no longer used. Contact matrices are read with h5py |
| `pip install "genomeblocks[fast]"` for polars | `pip install genomeblocks`. polars (1.44 or newer) is a requirement |
| `pip install "genomeblocks[motifs]"` or `"genomeblocks[lightmotif]"` | `pip install MOODS-python` for `genomeblocks.motifs`. No extra installs it |
| graph-tool from conda-forge for the graph methods | not needed |
| `pybigtools>=0.2` | `pybigtools>=0.3.0` |
| extras `motifs`, `lightmotif`, `fast`, `bam`, `viz`, `interop`, `all`, `test` | extras `interop` (anndata, pyliftover), `all` and `test` |

A conda recipe for 3.0 is in `conda-recipe/`. Every one of its dependencies has a conda package. It is not on Bioconda yet.

### Results you will notice

Each line says what differs from 2.0.1 for the same input.

- **One interval per row.** A `Loci` never holds two rows with the same chromosome, start, end and strand. Constructors and readers raise `ValueError` on a repeat, and `on_duplicate="first"` keeps the first row. `|` is a union and `+` a concatenation that keeps an identical interval once. `take`, `slop`, `subtract` and `liftover` raise where two rows would land on one interval. In 2.0.1 a uid silently named the last of several rows.
- **Read-only arrays.** Every array an object holds (`starts`, `cols`, `Pairs.a`, the record columns of a `Genes`) raises `ValueError: assignment destination is read-only` on a write. Compute a new array and assign it, as in `L["score"] = L["score"] * 2`. Arrays that a call returns are new and writable.
- **Inputs must be objects.** Arguments that take intervals take a `Loci`, a region is a string or a `Locus`, and loops are a `Pairs`. Paths, frames, tuples and lists raise `TypeError` naming `Loci.read`, `Loci.from_frame`, `Loci.from_records` or `Locus(chrom, start, end)`.
- **The naming check.** Where two sets of chromosome names meet (two tables, a region, a bigWig, a FASTA or a chromosome sizes file), `chr1` against `1` or `M` against `MT` raises `ValueError` naming both styles and `Loci.rename_chroms`. Rows on names the other side lacks give one `UserWarning` with the count. 2.0.1 returned no overlap, `""` or zeros.
- **One engine per family.** Intervals run on the numpy kernels of genomeblocks, bigWig on pybigtools, FASTA on the readers of genomeblocks and text files on polars. Results equal those of the default engine of 2.0.1. They differ where 2.0.1 ran another engine, which is the tie rows of `Loci.nearest`.
- **bigWig statistics are base-exact.** A statistic over a window reads every base of it. 2.0.1 passed some windows to the binning of pybigtools, which dropped boundary bases.
- **The gene tables.** A `Genes` holds gene, transcript and feature records (`genes`, `transcripts`, `links`) that point into three `Loci` of distinct intervals (`spans`, `tss`, `features`). `G.features` is the distinct feature intervals, and the records of each transcript are `G.links`. A `Genes` is immutable, so `select_isoforms` returns a new one. The promoter window is an argument of each call (`r=`), not an attribute.
- **Anchors held once.** `P.anchors` holds each anchor once, and `P.a` and `P.b` are int64 rows into it. In 2.0.1 they were two `Loci` with one row per loop. A repeated loop raises.
- **A loop listed both ways raises.** A loop has no direction, so a row from `v` to `u` after a row from `u` to `v` repeats it: `Pairs` constructors and readers raise `ValueError` on it, and `on_duplicate="first"` keeps the first row. 2.0.1 kept both and gave that pair of anchors its weight twice.

### Migration for the objects that stay

#### Engine choice

| 2.0.1 | 3.0.0 |
|---|---|
| `gb.backends()`, `gb.backends.families()`, `with gb.use_backend(...)` | none. Each family has one engine |
| `backend=` on `Loci`, `Genes` and `Pairs` | drop the argument |
| the interval engines cgranges, ncls, bioframe, pyranges, bedtools | the numpy kernels of genomeblocks. Frames of those libraries still come in through `Loci.from_bioframe`, `from_pyranges` and `from_bedtool` |
| the bigWig handles `PyBigWigHandle`, `PythonHandle`, `BigWigReader`, and `open_bigwig(..., backend=)` | `PyBigToolsHandle` and `open_bigwig(src)` |
| the FASTA sources `PysamSource`, `PyfaidxSource`, `BiopythonSource`, and `open_fasta(..., backend=)` | `IndexedSource` for a path and `MemorySource` for a `{chrom: str}` dict, both through `open_fasta(src)` |
| the pandas readers (`read_columns(..., backend=)`) | polars. A `#` later in a line is data, not a comment |

#### `Loci`, `Locus`, `Assembly`

| 2.0.1 | 3.0.0 |
|---|---|
| the class of chromosome names and sizes, its `from_sizes` and `from_fasta`, the `genome=` argument of every reader, `L.genome` | `gb.Assembly`, `Assembly.from_sizes`, `Assembly.from_fasta`, `assembly=`, `L.assembly` |
| `gb.as_loci(x)` | `Loci.read(path)`, `Loci.from_frame(df)`, `Loci.from_records(items)`, `Loci.from_uids(uids)`, `Loci.load(parquet)`. For one region use `Locus.parse("chr1:1-2")` or the string itself |
| `L.intersect(x)` | `L.overlaps(x)`. `L & x` is unchanged |
| `L / x` | `L - x`, which is `L.difference(x)` |
| `L.chrom_offsets`, `L.chrom_slice(c)`, `L.by_chrom()` | `L.take(np.flatnonzero(L.codes == L.assembly[c]))` |
| `L.to_bioframe()`, `L.to_pyranges()` | `L.to_pandas()`, which both libraries read, or the Arrow protocol |
| `L.to_bedtool()` | `L.to_bed(path)` |
| `L.to_cgranges()` | `L.overlap_rows(...)` and `L.overlap_pairs(...)` |
| `L.to_anndata(X)` | `anndata.AnnData(X, var=L.to_pandas())` |
| `L.to_seqrecords(fasta)` | `L.sequences(fasta)` with `L.uid` |
| `Loci.tile(..., chromsizes)`, `tile_genome(chromsizes, ...)` | the argument is named `chrom_sizes` |
| `L.overlaps((chrom, start, end))` and other tuple regions | a region string or `Locus(chrom, start, end)` |
| `locus.parse_regions` | none |
| `LocusView` field setters such as `L[i].start = ...` | none. Build a new table |

#### `Genes`

| 2.0.1 | 3.0.0 |
|---|---|
| `Genes.make(path, promoter_r=1000)`, `G.promoter_r` | `Genes.read(path)`. Pass `r=` to `promoters`, `labels`, `annotations` and `select_isoforms` |
| `G.get_tss()` | `G.tss`, with one row per distinct start site. The start site of gene `g` is `G.tss[G.genes.tss[g]]`. For genes by name use `G.take(G.rows(names))` |
| `G.get_tss().slop(r)`, `G.annot["prom"]` | `G.promoters(r)` |
| `G.nearest_tss(L)` | `G.nearest(L)` |
| `G.nearest_genes(L)` | `G.nearest(L).query("gene >= 0")`. The distance is to the gene start, signed by the strand of the gene |
| `se.nearest_gene_within(regions, tss, maxd)` | `G.nearest(L, max_distance=maxd)` |
| `G.features` as feature records with `kind`, `transcript`, `exon_number` | `G.links` for the records and `G.features` for the distinct intervals |
| `G.to_pandas("features")` | `G.to_pandas("links")`. The intervals are `G.features.to_pandas()` |
| `G.select_isoforms(...)` changed `G` in place | `G = G.select_isoforms(...)` |
| `cre=` or `L` as a path, frame or region string | `Loci.read(path)` or `Loci.from_frame(df)` first |
| `G.save` and `G.load` folders written by 2.0 | save again with 3.0. A 2.0 folder raises `ValueError` |

#### `Pairs`

| 2.0.1 | 3.0.0 |
|---|---|
| `bedpe.read_bedpe(path)`, `bedpe.as_pairs(x)` | `Pairs.read(path)`, `Pairs.from_frame(df)`, `Pairs.load(parquet)` |
| `P.a`, `P.b` as `Loci` | `P.anchors` with int64 rows `P.a` and `P.b`, as in `P.anchors.starts[P.a]`, or the frame `P.to_pandas()` |
| `P.overlapping(loci, r=r, both=b)` | `m1, m2 = P.anchors_overlap(loci, r=r)`, then `P.take(np.flatnonzero(m1 & m2))` for both ends or `m1 \| m2` for either. For one region use `P.overlaps(region)` |

### Defects of 2.0.1 fixed

- `Genes.make` and `Genes.from_frame` raised on a `transcript_id` repeated across genes. `Genes.make_ucsc` cut a data line at a `#`.
- `Pairs.make` raised `KeyError` on an empty file.
- `PyBigToolsHandle` returned NaN bins and dropped boundary bases where `n_bins` did not divide the window, and it failed on a reversed window.
- FASTA sources opened from a path were never closed. `.bgz` and upper-case suffixes raised `UnicodeDecodeError`. A negative start was clipped or counted from the end.

---

## v2.0.1 — polars 2.0

A bug fix for polars 2.0.0 (released 2026-10-06), which names the columns of a headerless file `column_0, column_1, …` (1.x: `column_1, column_2, …`) and rejects a `new_columns` list shorter than the file. The GTF / GFF3 readers behind `Genes.make`, the BED-like table reader behind `as_loci` / `Loci.make`, and `hichip.shortrange_ends` selected columns through those names: the first two raised a `SchemaError`, the HiChIP reader silently returned no rows. All of them now select columns by position, on polars 1.x and 2.x alike. No API change.

---

## v2.0.0 — columnar only

`2.0.0` makes the columnar tables introduced in 1.1 **the** API. `genomeblocks.Loci`, `Genes`, `Pairs`, `Architecture` and `Atlas` are tables of numpy columns whose row number is the join key; the 1.x object API (`Loci` as a list of `Locus`, `Gene` / `Transcript` / `Exon` trees, `list[Pair]`, `Architecture` as a `graph_tool.Graph`) is gone, and so is the `genomeblocks.columnar` subpackage — its contents are now the top-level names. There are no compatibility shims. Upgrade: `pip install -U genomeblocks`. The 1.1 documentation stays online: pick **1.1** in the version menu at the top of every page.

### What 2.0 is

- **Tables.** `Loci` (`codes` / `starts` / `ends` / `strands` + `cols`), `Genes` (three linked `Loci`: genes, transcripts, features), `Pairs` (BEDPE: anchors `a`, `b` + columns), `Architecture` (vertices = a `Loci`, an edge table with `ep` columns, `vp` vertex columns), `Atlas` (bins × tracks), plus `Locus` / `LocusView`, `GeneView` and the table of chromosome names and codes. Every container has `shape`, `columns`, `head`, `tail`, `describe`, `_repr_html_`.
- **One boundary, explicit exits.** `gb.as_loci(x)` turns a path (BED / narrowPeak / CSV / TSV / parquet), a region string, a `Locus`, pandas / polars / pyarrow / bioframe / PyRanges / pybedtools frames, dicts of columns, structured arrays, an AnnData or a list of regions into a `Loci`, and every public function calls it on its inputs. Out: `to_pandas` / `to_polars` / `to_arrow` / `to_bioframe` / `to_pyranges` / `to_bedtool` / `to_cgranges` / `to_anndata` / `to_records` / `to_numpy` / `to_bed` / `save` (parquet); `Architecture` adds `to_networkx` / `to_igraph` / `to_graph_tool` / `to_scipy`.
- **Protocols.** Arrow C stream, dataframe interchange and narwhals on every container, so polars, DuckDB, seaborn, plotly and altair take the objects as they are.
- **Backends.** Six families — intervals, bigwig, motifs, fasta, tables, graph — with a pip-installable default each and other engines on request (`backend=` on a call, `with gb.use_backend(...)`). `gb.backends()` lists them. A requested backend that is missing raises with the install command; there is no silent fallback. `benchmarks/bench_backends.py` times every engine; the test suite checks they agree.
- **Default install is pure pip.** `pip install genomeblocks` gives every default backend except a motif engine (`genomeblocks[motifs]` adds MOODS, `genomeblocks[lightmotif]` the alternative engine; the conda package ships MOODS), `Architecture` included (graph algorithms run on scipy; graph-tool is picked up automatically when installed). Extras: `fast`, `bam`, `viz`, `interop`, `all`.
- **New dependencies:** `narwhals`, `pyarrow`. **Dropped from core:** `pyranges` (now an optional interval backend).
- **Also new:** `Loci.from_anndata` / `to_anndata`, `Loci.liftover` (pyliftover), `Loci.sequences` / `to_seqrecords` / `to_fasta` on any FASTA backend, `Genes.from_frame` / `to_gtf` / `to_bed12` / `representative`, `Pairs.overlapping` / `filter`, `Architecture.from_edges` / `from_frame` / `from_scipy` / `pagerank` / `vertices_frame` / `draw` on any graph backend, `gb.load_motifs` for JASPAR / jaspar16 / TRANSFAC / uniprobe / MEME / Biopython / arrays, motif p-value thresholds, `scan_motifs_profile`, `gb.plot_motif_heatmap`, `gb.igv_html`, `gb.View`.

### Breaking changes

- **Coordinates.** Every table is 0-based, half-open. `Genes.make` converts GTF / GFF3 starts (`start - 1`); 1.x kept raw 1-based GTF starts. A gene's TSS is the 1-bp interval `[t, t+1)` with `t = start` on `+` and `t = end - 1` on `-`; 1.x stored `-` strand TSSs end-before-start.
- **No global state.** The session-wide default table of chromosome names is gone: each table carries its own, and operations between tables re-code the other side. `set_backend` is gone: use `backend=` per call or `with gb.use_backend(...)`.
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
| `make_genome(fasta)` | `gb.read_fasta(fasta)` (a `{chrom: sequence}` dict) or the chromosome names and sizes through `from_fasta(fasta)` (`Assembly.from_fasta` in 3.0); FASTA paths / dicts / handles are accepted directly by `sequences`, `scan_motifs*`, `browser` |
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
- `Loci.tile` / `tile_genome` take sizes from a dict, a `.chrom.sizes` path, a Series, an object of chromosome names and sizes (`Assembly` in 3.0) or a cooler.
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

CREs, genes and the Architecture are numpy tables that share one table of chromosome names, and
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

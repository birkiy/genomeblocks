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

Version 3 is a relational model for regulatory genomic data, and nothing else. It keeps the tables (`Loci`, `Pairs`, `Genes`, `Assembly`, `Locus`), adds `Genome` and `Chain`, and removes every analysis and viewer that 2.x built on top. There are no compatibility shims. A removed name raises `AttributeError` or `ImportError`, and a removed argument raises `TypeError`. The 2.0 documentation stays online under **2.0** in the version menu at the top of every page.

```bash
pip install -U genomeblocks        # 3.0
pip install "genomeblocks<3"       # stay on 2.0.1
```

### Renamed

- **`Genome` is the container and `Assembly` the chromosomes.** The object of chromosome names, codes and sizes that 2.x called `Genome` is `Assembly`, passed as `assembly=` and held in `.assembly`. The container of named blocks, called `Cell` before this release, is `Genome`.
- **Files are read with `.read`.** `gb.Loci.read`, `gb.Pairs.read`, `gb.Genes.read`, `gb.Genes.read_ucsc`, `gb.Variants.read` and `gb.Table.read` read a file, as `gb.Signal.read` and `gb.Contacts.read` do, where 2.x and earlier 3.0 code wrote `.make`. The alleles of a VCF are a kind of their own, `gb.Variants`, a `gb.Block` read with `gb.Variants.read`; `gb.Block` is the block of your own and has no reader.

### New

- **`gb.Block`** makes a block of your own. `gb.Block(records, at=positions, rows=...)` is a table of records that stand at positions, the way gene records stand at their promoter, so they meet every block with positions, other records included where their positions overlap (`genome.genes & genome.calls`), and a pairs block joins them. A class with a `__genomeblock__` method is added to a genome as the block that the method returns.
- **`gb.Variants.read` reads the variant calls of a cohort from VCF** as a `gb.Variants`, a `gb.Block` of records. `gb.Variants.read("cohort.vcf.gz")` gives one record per alternate allele that a sample carries, with the sample as the key, so a cohort of any size is one block, and homozygous reference and missing genotypes are not stored. A multi-allelic line is split into its alleles. `dosage` counts the copies of the allele and `phased` says the genotype is written with `|`. Each record stands at the reference bases its allele changes, after REF and ALT are cut to their shortest form, and `type` says `snv`, `deletion`, `insertion`, `mnv`, `delins` or `symbolic`. `pos`, `ref` and `alt` stay as the file writes them. A mapping `{sample: path}` reads one file per sample, `samples=` chooses sample columns, `keep=` and `fields=` add INFO and FORMAT keys with per-allele values split to the record's allele, and `within=` keeps the records that overlap a `Loci` as the file is read in pieces. `genotypes="missing"` reads the genotypes with no called allele as a block of their own, which tells a patient not called in a region from one called there without a variant, and `vcf_samples(path)` lists the sample columns of a file, the patients of a cohort. `Loci.read` keeps reading the sites of a VCF, one row per line, and when two lines share a position its message points to `Variants.read`.
- **`gb.Table`** holds records with no position of their own, an expression table or a sample sheet, as the genome holds a table block. `gb.Table.read("expression.tsv")` reads a `.tsv`, `.txt` or `.csv` file as `genome.add(name, path)` reads it, so `genome.add("expression", gb.Table.read("expression.tsv"), key="gene_name")` adds the same block as the path, and `gb.Block(gb.Table.read("segments.tsv"), at=("chrom", "start", "end"))` stands its records at positions.
- **`gb.Genome`** holds named blocks on one assembly: the datasets of a cell type, a sample or a cohort. `genome.blocks` says how each sits on the genome, as `loci`, `pairs`, `table` or `handle` (a bigWig, a contact matrix or a file of read pairs). `genome.add(name, data)` adds a block, and a path is read by its extension. How the rows of two blocks meet is read from the blocks, by overlap for two blocks with positions, on a key column for tables, and through a pairs block named between two blocks. `genome.relate` declares the rest, by a column, by a column of each block, by a column of row numbers or through a pairs block with a window. See the [Genome guide]({{ '/guide/genome/' | relative_url }}).
- **`gb.Chain`** is a question over a genome, written with three operators. `a & b` (`a.having(b)`) keeps the rows of `a` that meet a row of `b`, `a - b` (`a.lacking(b)`) keeps the rows of `a` that meet none, and `a @ b` (`a.join(b)`) is the pairs of rows that meet. `a @ genome.loops @ b` joins through a pairs block, and `genome.promoters - genome.cre @ genome.loops` is the promoters that no loop joins to a region. `a | b` (`a.either(b)`) and `a ^ b` combine rows. The answer of `&`, `-`, `|` and `^` is always rows of the block on the left.
- **Genes bring their promoters.** `genome.add("genes", G)` adds the gene records, keyed by `gene_name`, and one promoter window per gene around the start of its canonical or longest transcript. `promoters=` sets the window. A gene record stands at its promoter, so `genome.cre & genome.genes["KLK3"] @ genome.loops` is the regions that loop to the promoter of KLK3.
- **A join is a table of its pairs.** `count`, `sum`, `max`, `min`, `mean` and `top` reduce it to one value per row of the block it starts from. `sum("cre.signalValue * loops.hic", name="abc")` sums an expression per route.
- **A join is a sparse array too.** `genome.loops.score` makes a column of a pairs block the weight of a join, and `(genome.cre @ genome.loops.score @ genome.cre).array()` hands the join to scipy as a sparse array (`csr_array`) with each loop counted once per pair of rows. On it `*` is element-wise and `@` the matrix product, and a sum along an axis is a 1-D array. `sum(1)` and `sum(0)` give its row and column sums as numpy arrays, and the rest is linear algebra.
- **A block of the join weighs it too.** `genome.calls.dosage` chooses a numeric column of a block with rows as the weight of a join it is part of, so the burden matrix of a cohort, regions by patients with the summed dosage of the calls, is `(genome.cre @ genome.calls.dosage @ genome.patients).array()`, and `sum()` sums the same weight per region. `array("calls.dosage")` names the weight when the array is asked for, and `array("calls")` counts the distinct calls between two rows. A row of the weighted block counts once for each pair of rows it lies between, however many routes pass through it.
- **`max`, `min` and `mean` reduce a join as `sum` does.** They take the same columns, an expression or the weight of the join, and reduce the same rows and pairs. A row joined to nothing gets NaN, never 0, and NaN values are left out, so `(genome.genes @ genome.loops @ genome.ac).max().top(20)` is the genes with the strongest region looped to them.
- **A join times an array.** `join @ values` is `join.array() @ values`, one value per row of the block the join starts from, and `values @ join` goes the other way. It is the plain product: a NaN value stays NaN.
- **A chain is its table.** It is the rows of one block, each once, or the pairs of a join. Printing a chain shows the question and its rows, and `len`, `columns`, `head`, `to_pandas`, `to_polars`, `to_arrow` and the dataframe protocols work on it. `rows` gives the row numbers.
- **Chains compute as they are written.** Every step works out its rows on its own line, so a wrong block or column name raises there. A chain is a value. It holds the rows it had when it was written, and a column the genome gains or replaces later shows in a chain written after that.
- **Replacing a column is explicit.** `genome.column` and `genome.measure` raise when the block or the relation already has a column of that name. `overwrite=True` replaces it. A chain written before keeps its rows, which were chosen on the old values, and its table shows the new ones.
- **The table of a block keeps its columns.** Once a `Loci`, a `Pairs` or a table is a block, `table[name] = values` on a column it already has raises and names `genome.column(block, name, values, overwrite=True)`. Removing a column raises too. A new column can still be added, and a copy of the table is free of the genome.
- **`collect` gives the routes.** `chain.collect()` has one row per route with every block walked. `chain.collect("snps", "genes")` gives each combination of rows of the named blocks once, and `chain.collect(snps="id", cre=["chrom", "start", "end"])` also chooses the columns.
- **A column comes back as an array, a chain as a mask.** `chain.column(name)` is the values of a column of its block (or one `count` or `sum` computed) as a numpy array in the order of `chain.rows()`, so `genome.cre.column("h3k27ac")` is a measured column and `(genome.genes @ genome.cre).count().column("count")` the counts per gene. `chain.mask()` is a boolean array over every row of the block, and a table block reads as a DataFrame with `genome.data(name).to_pandas()`.
- **Handles are measured.** `genome.measure(genome.cre, genome.h3k27ac)` reads a bigWig and returns one value per row as a new array, over each row or with `r=` over the window of `r` bases around its midpoint. Nothing is kept unless a name is given: `name="ac"` keeps the values as a column and makes `ac` a name of the genome, unique in it and checked before any file is read, so `genome.ac` is the rows of `cre` weighted by it. `workers=` reads in processes with the same values bit for bit, rows are read grouped by chromosome, and a run of genome tiles is read with one binned call. `missing=` is the value of a row without data, so `missing=0` averages several files counting a file without data as 0, as 2.x did. `genome.profile(block, signal, bins=)` reads the signal of every row in bins, as an array of rows by bins with `-` strand rows read 5' to 3' as the mirror image of `+` rows, and takes the place of `Loci.signal`. `genome.measure(genome.cre @ genome.loops @ genome.cre, genome.hic(resolution=5000), name="contact")` reads a `.cool` or `.mcool` file into a column of the pairs of rows that `loops` joins, and `genome.contact` is that join weighted by it. The value is the stored count of the pixel that holds the midpoints of the two rows.
- **What was measured can be seen.** `genome.measured` lists each kept column with the options it was read with, defaults filled in, and one sentence saying what it is, and the printed genome shows the same sentence under each block and relation. `gb.Signal.read(...)` and `gb.Contacts.read(...)` state the options of a file once, `genome.hic` is the handle and `genome.hic(resolution=5000)` lays options over it for one call; the call wins over the handle, and the handle over the default. A handle has no rows, and using it as rows raises `TypeError`. A column kept on a pairs block is summed per pair of rows in every relation through it, and gene records in a relation are measured at their promoters.
- **Read pairs are counted on the rows.** A `.pairs` or `.allValidPairs` path, gzipped or not, is a contacts handle like a `.cool` path, and `genome.measure((a, b, "loops"), "hichip", flank=2500)` or `genome.measure("loops", "hichip", flank=2500)` counts the read pairs between the two rows straight from the file, at base-pair resolution and with no bins. An end of a read pair belongs to the row that holds it, else to the nearest row within `flank` bases (a tie goes left), else to no row, and a read pair counts for at most one pair of rows. `flank` has no default, and `flank=0` counts inside the rows only. A cis read pair closer than `min_distance` (1,000 bases) is left out. The counts are raw. HiC-Pro allValidPairs, Juicer medium and 4DN `.pairs` layouts are read as they are, and `genomeblocks.backends.readpairs` counts without a genome. The printed genome says `contacts (matrix)` or `contacts (read pairs)`.
- **Records are measured through their positions.** `genome.measure("genes", "h3k27ac", r=2500)` gives one value per gene record, read at its promoter, and the records of a `gb.Block(..., at=)` are read at the positions they stand at. `genome.profile` does the same. A record at no position gets `missing`, and one at several positions raises and names the positions block to measure.
- **bigWig reads choose their processes.** `genome.measure`, `genome.profile`, `Genes.select_isoforms` and `Genes.promoter_signal` take `workers=`, and by default they read in one process below 5,000 windows and otherwise in one process per 1,000 windows, up to the cpus the process may use (its scheduler affinity, and `SLURM_CPUS_PER_TASK` when set) and at most 8. A number given wins, and the values are the same, bit for bit, for any number. Calls from several threads take turns, one pool of processes at a time.
- **`verbose=False` silences the informational warnings** of `genome.measure` and `genome.profile` (rows on chromosomes a file lacks) and of `Pairs.read` (coordinates truncated to integers).
- **Names may hold spaces.** A block named `"H3K27ac ChIP"` or `"HiChIP loops"`, and the column `measure` names after it, is reached as `genome["H3K27ac ChIP"]` and written in backticks in an expression: `` where("`H3K27ac ChIP` > 5") ``, `` where("`HiChIP loops`.score > 3") ``. `sum("HiChIP loops.score")` takes the path as it is. A block may also take a name `Genome` uses, as `genome["edges"]`. Only `.`, `` ` ``, `@ > ~ & |`, a leading `_` and spaces at either end stay refused.
- **Joined pairs carry columns, and a join filters on them.** A pair of rows that a pairs block joins holds the pairs' numeric columns, the number of pairs `n` and the distance `d` between the two rows. `(genome.cre @ genome.loops @ genome.cre).where("loops.d < 1e6 and loops.hic >= 10")` keeps the pairs for which the expression holds, and on an open join, as in `(genome.cre @ genome.loops).where("loops.d < 1e6") & genome.promoters`, it filters the pairs the join is closed with. `relate(a, b, by="loops", r=2500)` meets rows within 2,500 bases of the midpoints of the ends.
- **A `Loci` that is not a block can be passed in.** `genome.cre & peaks`, `genome.cre.having(peaks)` and `genome.cre @ peaks` take a `Loci` directly, by overlap, and `genome.cre & peaks @ genome.loops` and `peaks @ genome.loops @ genome.cre` go through a pairs block. Adding it as a block stays the encouraged way, since a block keeps what it has built.
- **Joined rows leave the genome as a table.** `genome.edges(a, b, "loops")` is a DataFrame with one row per pair of rows, `genome.array(a, b, "loops", weight=)` is a scipy sparse array, and `genome.column((a, b, "loops"), name, values)` sets a column of those pairs. `genomeblocks.contacts` has `observed_over_expected` and `rank_cutoff` as functions on columns. `rank_cutoff` is the ROSE inflection point of a ranked curve, the first point where its scaled slope reaches `slope=` (1 by default). It keeps every value at or above the value at the cut, so equal values are kept or left out together whatever their order (`ties="drop"` leaves them out, `ties="split"` cuts them by their order), and `verbose=False` leaves out its warnings.
- **`Loci.read` reads bedGraph.** For `.bedGraph` and `.bdg` files, gzip too, column 4 is the float column `value`.
- **`keep=` renames columns as a file is read.** A mapping keeps its keys and names each column by its value, as in `Loci.read("cre.narrowPeak", keep={"signalValue": "signal"})` and `Loci.read("gwas.vcf", keep={"id": "rsid", "P": "pvalue"})`. `Loci.from_frame` and the other frame readers take it too. A new name given twice and a new name that is `chrom`, `start`, `end` or `strand` raise `ValueError`.
- **`keep=` raises on a name that is absent.** `Loci.read("cre.narrowPeak", keep=["signalValue", "nope"])` raises `ValueError`, names the column and lists the columns the file can keep. It used to drop the name silently. The frame readers do the same. A string keeps the one column of that name, so `keep="name"` reads like `keep=["name"]`.
- **`Loci.read` reads VCF.** For `.vcf` files, gzip and bgzip too, each record is the one base at POS, whatever the length of REF. `keep=` names `id`, `ref`, `alt`, `qual`, `filter` and INFO keys as the file spells them, and INFO keys are typed by the header. FORMAT and the sample columns are not read.
- `Loci.count_overlaps`, `Loci.coverage`, `Loci.subtract`, `Loci.complement` and `Loci.rename_chroms`. Every `Loci` constructor takes `on_duplicate=`.
- `Genes.take`, `Genes.overlaps`, `Genes.promoters`, `Genes.promoter_signal` and `Genes.nearest`. Gene keys resolve without case or version, as in `G["tp53"]` and `G["ENSG00000141510.5"]`.
- `Pairs.overlaps` and `Pairs.bin_size`. A loop has no direction: a row from `v` to `u` repeats an earlier row from `u` to `v`, and `on_duplicate=` decides what happens to it, so a file that lists a loop both ways no longer gives its pair of rows the weight twice.
- `Assembly.from_bigwig` reads chromosome names and sizes from a bigWig header, or from the paths of a signal handle (`genome.data("h3k27ac")`), so `Loci.tile_genome(Assembly.from_bigwig(path), 5000)` tiles the chromosomes a track covers.
- `gb.__all__` lists the whole public surface, which is `Assembly`, `Chain`, `Genes`, `Genome`, `Loci`, `Locus`, `Pairs` and `read_fasta`.

### Removed

Everything in this table is gone from 3.0. Stay on 2.0.1 if you need it.

| 2.0.1 | 3.0.0 |
|---|---|
| `gb.Architecture`, the contact graph, hubs, `add_mcool` | Loops are a `Pairs` block and a contact matrix is a handle. The class is gone and most of its methods are a question over a genome. See [Architecture as chains](#architecture-as-chains) |
| `Loci.signal`, `gb.tmm`, signal cubes, `plot_heatmap`, `plot_profiles`, `gb.compare_heatmap` | `genome.measure(block, signal, stat=)` gives one value per row, and `genome.profile(block, signal, bins=, r=)` the bins of every row of one handle, the rows by bins of a cube. There are no plots |
| `gb.Atlas`, `Loci.enrich`, `Loci.enrich_mc` | none |
| `genomeblocks.motifs`, `motifs_draw`, `gb.load_motifs`, `Loci.scan_motifs`, `Loci.scan_motifs_matrix` and its variants, `gb.plot_motif_heatmap` | none |
| `genomeblocks.se` and `Loci.call_se` | none |
| `genomeblocks.hichip` | none |
| `genomeblocks.bam`, `gb.coverage` | none |
| `gb.browser`, `gb.View`, `gb.igv_html` | none |
| `bedpe.count_pairs`, `count_pairs_2d`, `read_pairs_chunks`, `Loci.count_pairs`, `Loci.count_pairs_2d` | none |
| `interop.cube_to_xarray`, `cube_to_anndata`, `cube_to_pandas` | none |
| `progress=` of `Genes.select_isoforms` | drop the argument |

Work that sat on the development branch after 2.0.1 and never reached a release is not in 3.0 either. That is `Expression`, the loop callers, the `Contacts` class, the `stats` module and the bigWig writers. It stays in the git history of the `redesign` branch.

### Architecture as chains

`Architecture` held one table of regions and a graph of contacts between them. In 3.0 the regions are a block, the loops are a pairs block, the contact matrix is a handle, and the graph is the join of the regions with themselves through the loops.

```python
genome = gb.Genome("LNCaP", assembly="hg38")
genome.add("cre", cre)                                                         # the regions
genome.add("loops", "loops.bedpe")
genome.add("hic", "hic.mcool")
genome.relate("cre", "cre", by="loops", r=2500)                                # Architecture.make(cre, bedpe, r=2500)
genome.measure(genome.cre @ genome.loops @ genome.cre, genome.hic(resolution=5000, share=True), name="contact")    # A.add_mcool(mcool, resolution=5000)
cc = genome.cre @ genome.loops @ genome.cre                                        # the graph
```

The rows marked *same numbers* were compared with the last `Architecture` on one set of synthetic files (9,000 regions, 6,000 loops and a 5 kb matrix) and gave equal results.

| `Architecture` | 3.0 | Checked |
|---|---|---|
| `make(loci, bedpe, r=)` | `genome.relate("cre", "cre", by="loops", r=)` | same numbers |
| `make(..., dmax=, trans=)` | a filter on the joined pairs such as `cc.where("loops.d <= 1e6")` or `cc.where("loops.d < inf")`. `d` is the distance between the two regions, where `dmax` was the distance between the two loop ends | no |
| `ep.d` | the column `loops.d` of the joined pairs | same numbers |
| `add_mcool(path, resolution=)` | `genome.measure(genome.cre @ genome.loops @ genome.cre, genome.hic(resolution=, share=True), name=...)` | same numbers |
| `add_mcool(..., balance=)` | `balance=` of `measure` | no |
| `add_mcool(..., weights=)`, `diagonal=True` | none | |
| `normalize()` | `observed_over_expected(e["hic"], e["d"])` on `e = genome.edges("cre", "cre", "loops")`, stored with `genome.column(("cre", "cre", "loops"), "oe", ...)` | same numbers |
| `prune()` | the filter `cc.where("loops.d > 0")` | same numbers |
| `strength(key)` | `cc.sum("loops.hic")` | same numbers |
| `degree` | `cc.count()` | same numbers |
| `elbow(key)`, `prime_hubs()` | `rank_cutoff(values, ties="split")` on the strength column. The default, `ties="keep"`, also keeps the values equal to the one at the cut, so it differs where values tie there | same numbers with `ties="split"` |
| `neighbors(x)`, `A[uid]` | `genome.cre.where(...) @ genome.loops @ genome.cre` | same numbers |
| `near(region)` | `genome.cre.where("chrom == 'chr1' and start < 1200000 and end > 1000000") & genome.cre @ genome.loops` | same numbers |
| `chrom(c)`, `cis()`, `trans()` | `where("chrom == ...")` on the rows, and `cc.where("loops.d < inf")` or `cc.where("loops.d == inf")` on the pairs | no |
| `subgraph(...)`, `region(...)` | a join of filtered rows, such as `genome.cre.where(...) @ genome.loops @ genome.cre.where(...)`. There is no sub-genome object | no |
| `edges_frame()`, `to_scipy(weight)` | `genome.edges("cre", "cre", "loops")`, `genome.array("cre", "cre", "loops", weight=)` | no |
| `vertices_frame()` | `genome.cre & genome.cre @ genome.loops` | no |
| `components()`, `pagerank()`, `graph()` | none in the package. `genome.array` feeds `scipy.sparse.csgraph` or networkx | no |
| `gene_anchors(genes, r=, mode="overlap")` | `(genome.genes @ genome.cre).collect()` after `genome.add("genes", genes, promoters=r)`. The window is around the start of each gene's canonical or longest transcript | no |
| `gene_anchors(..., mode="center")` | none as one question. It needs a block of region midpoints | |
| `gene_links(genes, r=, activity=)` | the routes of `(genome.genes @ genome.cre @ genome.loops @ genome.cre).collect()` and a pandas group-by for `contact`, `share` and `abc` | no |
| `group_contact(groups, split=)` | `genome.edges` and a pandas group-by. A join aggregates per row of a block and has no group-by on a column | |
| `annotate(genes)` | `genes.labels(cre)` and `genes.nearest(cre)` give the label and the nearest gene. The gene of the strongest promoter neighbour is a pandas step on `genome.edges`, since a join has `count` and `sum` and no `max` | |
| `A \| B`, `A & B` on two graphs | none | |
| `save`, `load` | none. A genome is rebuilt from its files | |
| `draw`, `draw_tables` | none | |
| `Contacts.matrix`, `expected`, `virtual4c`, `decay` | none. The reader looks up pixels for pairs of rows and does not return dense matrices | |

### Install

| 2.0.1 | 3.0.0 |
|---|---|
| requirements numpy, pandas, pyarrow, narwhals, scipy, matplotlib, pybigtools, cooler, tqdm | numpy, pandas, pyarrow, narwhals, scipy, polars, pybigtools and h5py. matplotlib, cooler and tqdm are no longer used. Contact matrices are read with h5py |
| `pip install "genomeblocks[fast]"` for polars | `pip install genomeblocks`. polars (1.44 or newer) is a requirement |
| `pip install "genomeblocks[motifs]"` or `"genomeblocks[lightmotif]"` | none. There is no motif engine |
| graph-tool from conda-forge for the graph methods | not needed |
| `pybigtools>=0.2` | `pybigtools>=0.3.0` |
| extras `motifs`, `lightmotif`, `fast`, `bam`, `viz`, `interop`, `all`, `test` | extras `interop` (anndata, pyliftover), `all` and `test` |

A conda recipe for 3.0 is in `conda-recipe/`. Every one of its dependencies has a conda package. It is not on Bioconda yet.

### Results you will notice

Each line says what differs from 2.0.1 for the same input.

- **One interval per row.** A `Loci` never holds two rows with the same chromosome, start, end and strand. Constructors and readers raise `ValueError` on a repeat, and `on_duplicate="first"` keeps the first row. `|`, `+` and `union` are a set union. `take`, `slop`, `subtract` and `liftover` raise where two rows would land on one interval. In 2.0.1 a uid silently named the last of several rows.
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
| the pandas readers (`read_columns(..., backend=)`) | polars. A `#` later in a line is now data, not a comment |

#### `Loci`, `Locus`, `Assembly`

| 2.0.1 | 3.0.0 |
|---|---|
| `gb.Genome`, `Genome.from_sizes`, `Genome.from_fasta`, the `genome=` argument of every reader, `L.genome` | `gb.Assembly`, `Assembly.from_sizes`, `Assembly.from_fasta`, `assembly=`, `L.assembly`. `gb.Genome` is now the container of named blocks |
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
| `P.overlapping(loci, r=r, both=b)` | `m1, m2 = P.anchors_overlap(loci, r=r)`, then `P.take(np.flatnonzero(m1 & m2))` for both ends or `m1 | m2` for either. For one region use `P.overlaps(region)` |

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

# genomeblocks benchmarks

How fast each building block is against the tools people would otherwise use.
The current results, with charts and every table, are on the docs site:
**[birkiy.github.io/genomeblocks/benchmarks](https://birkiy.github.io/genomeblocks/benchmarks/)**.
That page is generated from `results/*.json` by `build_site.py`; each of its
sections says which genomeblocks version its numbers were measured with.

Every comparison first checks that the tools return the same answer
(same intervals, same matrix, same hit counts, same components), then times
them: medians of 3–5 runs after a warm-up, one bench at a time.

## Reproduce

```bash
cd benchmarks
python make_data.py            # synthetic hg38-shaped data, ~1.5 GB, seeded
PY=python ./run_all.sh         # every bench of the default list, then build_site.py
PY=python ./run_all.sh loci atlas        # just these
```

`make_data.py` needs `bioframe` (chromosome sizes), `pyBigWig` (writing the
bigWigs) and `pyjaspar` (JASPAR CORE motifs); nothing is downloaded at run
time. External baselines are found on `PATH`: bedtools, deepTools
`computeMatrix`, cooler. Optional tools are skipped when missing:
`FIMO=/path/to/fimo` (MEME suite), `GIGGLE=/path/to/giggle` (built from
github.com/ryanlayer/giggle), `macs3` and the `intervaltree` package.
`GB_BENCH_TRACKS=10,50` sets the collection sizes of `bench_atlas.py`, and
`GB_BENCH_SIGNAL_SIZES=1000,5000` / `GB_BENCH_SIGNAL_LOCI=1000` the region counts of
`bench_signal.py`, for a quick run. `bench_expression.py` runs R through
`GB_RSCRIPT=/path/Rscript:/other/Rscript` (the first Rscript with the step's
packages is used; steps without one are skipped and listed) and
`GB_BENCH_EXPR=20000x6,60000x24` picks its sizes; `GB_EXPR_REAL=sheet.json` (gene count
matrices with group labels, and salmon / RSEM / kallisto files with their GTF; format in the
script's docstring) adds the real-data comparison, `GB_BENCH_PARTS=real` runs it alone. `bench_loops.py` runs
FitHiChIP when `FITHICHIP_HOME` names its directory (`FITHICHIP_EXEC`, e.g.
`singularity exec fithichip.sif`, prefixes the call; without it genomeblocks is
timed alone) and compares real samples with existing FitHiChIP runs listed in
`GB_BENCH_LOOPS_REAL=samples.tsv`. `bench_maps.py` runs MAPS when `MAPS_HOME` points at a clone of
github.com/ijuric/MAPS (`MAPS_PYTHON` / `MAPS_RSCRIPT`: a Python with pandas and an Rscript with VGAM, MASS,
data.table); without it genomeblocks alone is timed on a made-up features table. `GB_BENCH_MAPS_REAL=samples.tsv`
compares real samples with existing MAPS runs. `bench_hiccups.py` runs Juicer when `JUICER_TOOLS` names
juicer_tools_2.13.06.jar (`JAVA` for the java), with `GB_BENCH_THREADS` threads / workers; real samples (Juicer
output + dumped vectors) via `GB_BENCH_HICCUPS_REAL=samples.tsv`. `bench_mustache.py` runs Mustache when `MUSTACHE` names its
command (`MUSTACHE_EXEC` prefixes it; `GB_BENCH_THREADS`, default 4, sets both tools' cores) and compares real
samples with existing Mustache runs listed in `GB_BENCH_MUSTACHE_REAL=samples.tsv` (name, cool, mustache_tsv,
mustache_seconds, note). `validate_giggle.py` compares `Atlas.giggle` with GIGGLE's `search -s` (`GIGGLE` names
the binary, `GIGGLE_COMMIT` is recorded with it): hand-written cases of each counting rule, and real collections
and queries listed in `GB_VALIDATE_GIGGLE=samples.tsv` (name, tracks, query, chrom_sizes, meta). `validate_rose.py`
compares `se.call_se` with ROSE (github.com/stjude/ROSE; `GB_ROSE_HOME` a checkout, run with the python3, Rscript
and samtools on PATH) on one ChIP-seq sample named by `GB_ROSE_BAM`, `GB_ROSE_PEAKS`, `GB_ROSE_ANNOT` (a UCSC
refGene table), optional `GB_ROSE_CONTROL`, and `GB_ROSE_WORK` (bigWig and ROSE outputs); `GB_ROSE_RUN` starts
ROSE's runs, otherwise their outputs are reused.

Seven scripts time genomeblocks alone, without competitors, and are run by name
(`./run_all.sh intervals loci_api`). Their real-data parts read the tables named by
`GB_BENCH_REAL` (a folder of `.npz` tables with codes, starts and ends:
`peaksA`, `peaksB`, `transcripts`, `fragments`, `atlas`, `atlas_query`, `loops`,
and a `genes.gtf`), `GB_BENCH_GTF` (a GTF / GFF3 annotation) or
`GB_BENCH_BIGWIG` (a bigWig).

## Files

| file | what |
|---|---|
| `make_data.py` | peaks (1k–1M), genome-wide bigWigs, 500 Atlas tracks, a GENCODE-shaped GTF, 5M Hi-C pairs, loops (cis + trans), coolers, HiChIP pairs, JASPAR motifs |
| `bench_loci.py` | intersect, merge, BED parsing, single-query latency and the first call against later calls (what a `Loci` keeps for interval work), against pyranges, bioframe, bedtools, intervaltree and a naive loop |
| `bench_signal.py` | bigWig → matrix: genomeblocks against pybigtools and pyBigWig readers and deepTools `computeMatrix`; scaling with the number of regions; processes vs threads vs deepTools `-p` |
| `bench_atlas.py` | `Atlas.make`; `Atlas.giggle` against the number of tracks, next to a per-track `Loci` loop, pyranges, bedtools and GIGGLE (when available); GIGGLE's agreement with exact counts and with `Atlas.giggle`; `Atlas.load`; `Atlas.enrich` |
| `validate_giggle.py` | `Atlas.giggle` vs GIGGLE `search -s` on the same sorted, bgzipped files — overlap counts traced to the closed / half-open rule and to chromosomes outside the genome, odds ratio, the three Fisher p-values and the score on identical tables, GIGGLE's 1e-200 floor and its phantom interval for an empty file, rank correlation and top 20, wall time |
| `validate_rose.py` | `se.call_se` vs ROSE on one real sample, with `-t 2500`, `-t 0` and a control — stitched regions replayed through ROSE's TSS rules one at a time, signal per region re-counted base by base from the BAM under ROSE's rules and then genomeblocks', ranks, each side's cutoff rule on both sides' scores, SE sets (Jaccard), wall time |
| `bench_motifs.py` | `scan_motifs_matrix` against FIMO, MOODS, lightmotif re-striped per motif, Biopython and numpy, with the hit-count agreement; the whole library; workers |
| `bench_pairs.py` | `count_pairs` / `count_pairs_2d` vs cooler cload, a polars parse-only floor and a per-pair loop |
| `bench_architecture.py` | the Architecture pipeline step by step (`make`, `add_mcool`, `normalize`, `annotate`, `strength`, `prime_hubs`, `gene_anchors`), `components` and `pagerank`, save / load |
| `bench_shortrange.py` | HiChIP short-range track vs the awk / sort / bedtools recipe |
| `bench_loops.py` | HiChIP loop calling: `fithichip` vs FitHiChIP 11.0 on the same cooler and peaks — tested pairs, loops, merged loops, P / q values and FitHiChIP's IGV files compared, wall time and memory; synthetic cooler, plus real samples on request |
| `bench_mcool_split.py` | `add_mcool`'s pixel split: each sample's own graph against a union graph under eight sharing rules (equal split, no split, each pixel once per CRE, centre binning, ATAC-weighted, peak mask, with and without the self-contact pixel) — super-hubs lost, CREs diluted, contact conservation; seeded synthetic cooler, plus the T-cell HiChIP numbers recorded as measured |
| `bench_maps.py` | HiChIP loop calling: `maps` vs MAPS (ijuric/MAPS) on the same pairs and peaks — tested bin pairs, counts, expected / P / fdr, calls and MAPS's sig3Dinteractions.bedpe compared, wall time and memory; synthetic HiChIP pairs with loops, plus real samples on request |
| `bench_mustache.py` | Hi-C / HiChIP loop calling: `mustache()` vs Mustache 1.3.3 on the same balanced cooler — loop sets, FDR / detection scale, Mustache's output file, wall time and memory with the same cores; synthetic cooler (built on first run), plus real samples on request |
| `bench_hiccups.py` | Hi-C loop calling: `hiccups` vs juicer_tools 2.13.06 `hiccups --cpu` on the same matrix and SCALE vectors — merged loops, postprocessed / enriched pixels, thresholds compared file by file, wall time and memory; synthetic Hi-C with planted loops, plus real samples on request |
| `bench_import.py` | import cost of each entry point |
| `bench_expression.py` | reading salmon / featureCounts tables, tximport-style summarising and TMM / size factors / CPM / filterByExpr against R's tximport, edgeR and DESeq2 — exactness (max \|Δ\|) and time; generates its own GTF-scale data, plus real count matrices and transcript quantifications on request (every TMM `ref` / trim / `lib_size` option, log-CPM priors, kept-gene sets, each `countsFromAbundance` rule) |
| `bench_intervals.py` | the interval kernels on raw columns: the pair-listing cases (with ruranges as a check when it can be imported), single windows, layers, the real tables of `GB_BENCH_REAL`, and the measurements behind two implementation choices |
| `bench_loci_api.py` | the interval methods of `Loci` through the public API: construction, `sort`, `merge`, `take`, `slop`, `uid`; `overlap_pairs` / `overlap_any` / `count_overlaps` / `nearest` on the real tables, first and later calls, one or two Genomes; `overlap_rows` for single regions |
| `bench_atlas_index.py` | the Atlas interval index built from the columns of `GB_BENCH_REAL/atlas.npz`, and one `Atlas.giggle` query |
| `bench_signal_cube.py` | `signal.signal` on 10,000 regions of `GB_BENCH_BIGWIG`, with a bin count that divides the window (pybigtools' binned call) and one that does not (per-base values) |
| `bench_bigwig_handle.py` | `PyBigToolsHandle.stats_array`: the native pybigtools path against the per-base path, and how far the raw native call is from the bin rule |
| `bench_genes_api.py` | `Genes.make` on `GB_BENCH_GTF`, `promoters`, the annotation index, `labels`, `annotations` and `nearest` for 1M peaks |
| `bench_architecture_api.py` | `Architecture.make` for 1M CREs and 200k loops, `near`, `gene_links`, the union of two graphs; synthetic, and on `GB_BENCH_REAL` when set |
| `bench_landscape.py` | **the landscape**: genomeblocks against the field, theme by theme — the Bioconductor stack (GenomicRanges, plyranges, valr, data.table, txdbmaker, ChIPseeker, ChIPpeakAnno, EnrichedHeatmap, genomation, universalmotif, Biostrings, motifmatchr, chromVAR, LOLA, regioneR, GenomicInteractions, igraph, edgeR, limma, DESeq2), the newer Python engines (pyranges 1.x, polars-bio, BiocPy, superintervals, AIList, pytximport, PyDESeq2, InMoose, RNAnorm) and CLI tools (BEDOPS, HOMER, UROPA, UCSC, GIGGLE, deepTools, megadepth, WiggleTools, featureCounts, cooltools, hictk, HiCExplorer, bedtools) — accuracy against an independent reference or a planted truth, time, and perturbation (stability) tests. The `hic_loops` part runs genomeblocks' Mustache and HiCCUPS ports next to Mustache 1.3.3 and Juicer on the simulated Hi-C map; the `signal_bigwig` part times `bam_to_bigwig` and `Loci.to_bigwig` on the BAMs and bedGraphs the C1 / C9 competitors ran on. `landscape/worker.R` and `landscape/worker_py.py` run the competitors in their own environments; `landscape/tools.json` is the inventory of ~270 tools (`landscape/merge_inventory.py` builds it) and `landscape/jobs.json` the ten core and ten auxiliary jobs per theme |
| `build_landscape.py` | scores every tool dynverse-style (accuracy · scalability · stability · usability · overall) and grades each theme on the confirmed jobs (coverage × quality), draws the figure and writes `docs/benchmarks/landscape.md`; it also reads the four loop benches' synthetic runs as the `loops_*` tasks |
| `build_site.py` | writes `docs/benchmarks/index.md` |

## The landscape page

`bench_landscape.py` runs one theme per call (`GB_BENCH_PARTS=intervals`) and
can write one results file per call (`GB_BENCH_OUT=landscape_intervals`), so
the themes can run as separate cluster jobs; `landscape/merge_results.py`
folds them back into `results/landscape.json`, and `build_landscape.py` makes
the page and the figure. The competitors run from their own environments (the
page's *Reproduce* section lists every variable): an R with the Bioconductor
packages, a Python with the interval / expression tools plus BEDOPS,
`bigWigAverageOverBed` and a `giggle` binary in its `bin/`, a `bin/` of CLI
tools, a Hi-C environment, and Mustache / Juicer for `hic_loops`.

## Design studies (historical)

`archive/` holds the design studies measured on 1.0.1 and 1.1 that led to the
columnar 2.0 core: `bench_prototype.py` (columnar vs classic), the backend and
column prototypes (`prototypes/`), their reports (`report/`, `figures/`) and
builders (`build_report.py`, `build_proposal.py`, `build_explainer.py`,
`build_prototype_report.py`, `plot.py`), plus `bench_fixes.py`,
`bench_columnar.py`, `bench_genes_make.py`, `bench_motif_backends.py` and
`bench_loci_columnar.py` with their results. They import the 1.x API and are
kept for the record, not to run.

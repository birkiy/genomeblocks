# genomeblocks benchmarks

How fast the building blocks of genomeblocks are, next to the tools people
would otherwise use. The results, with charts and every table, are on the docs
site at
**[birkiy.github.io/genomeblocks/benchmarks](https://birkiy.github.io/genomeblocks/benchmarks/)**.
`build_site.py` makes that page from `results/*.json`. Each of its sections
says which genomeblocks version its numbers were measured with.

Every comparison first checks that the tools return the same intervals, then
times them. Timings are medians of 3–5 runs after a warm-up, one bench at a
time.

## Reproduce

```bash
cd benchmarks
python make_data.py            # synthetic hg38-shaped peak sets, seeded
PY=python ./run_all.sh         # bench_import and bench_loci, then build_site.py
PY=python ./run_all.sh loci    # just this one
```

`make_data.py` needs `bioframe` for the hg38 chromosome sizes. Nothing is
downloaded at run time. `bench_loci.py` needs pyranges and bioframe. It finds
bedtools on `PATH` and times intervaltree when the package is installed.

Five scripts time genomeblocks alone and are run by name, as in
`./run_all.sh intervals loci_api`. `GB_BENCH_REAL` names a folder of `.npz`
tables with codes, starts and ends (`peaksA`, `peaksB`, `genes`,
`transcripts`, `fragments`, `atlas` and `atlas_query`). `bench_intervals.py`
reads them when the variable is set, and `bench_loci_api.py` needs them.
`GB_BENCH_GTF` names the GTF or GFF3 annotation of `bench_genes_api.py`.
`GB_BENCH_BIGWIG` names the bigWig of `bench_bigwig_handle.py`.
`GB_BENCH_SIGNAL_LOCI` (a Parquet or BED table of intervals) and
`GB_BENCH_SIGNAL_BIGWIGS` (comma-separated bigWigs) are the data of
`bench_signal.py`, which also takes them as arguments.
`bench_intervals.py` checks its pairs against ruranges when ruranges can be
imported.

## Files

| file | what |
|---|---|
| `make_data.py` | hg38 chromosome sizes and the synthetic peak sets (1k–1M peaks per set) |
| `common.py` | the timing harness, one results file per bench, and the machine and package versions |
| `bench_loci.py` | intersect, merge, BED parsing, single-query latency and the first call against later calls (what a `Loci` keeps for interval work), against pyranges, bioframe, bedtools, intervaltree and a naive loop |
| `bench_import.py` | import cost of each public name |
| `bench_intervals.py` | the interval kernels on raw columns: the pair-listing cases (with ruranges as a check when it can be imported), single windows, layers, the real tables of `GB_BENCH_REAL`, and the measurements behind two implementation choices |
| `bench_loci_api.py` | the interval methods of `Loci` through the public API: construction, `sort`, `merge`, `take`, `slop`, `uid`; `overlap_pairs` / `overlap_any` / `count_overlaps` / `nearest` on the real tables, first and later calls, both tables on one Assembly or each on its own; `overlap_rows` for single regions |
| `bench_genes_api.py` | `Genes.read` on `GB_BENCH_GTF`, `promoters`, the annotation index, `labels`, `annotations` and `nearest` for 1M peaks |
| `bench_bigwig_handle.py` | `PyBigToolsHandle.stats_array`: the native pybigtools path against the per-base path, and how far the raw native call is from the bin rule (`results/bigwig_handle.json`, not on the page) |
| `bench_signal.py` | `Loci.measure` with a `gb.Signal`, on the rows of a table and on 5 kb genome tiles: one read per row, the 2.x reader with 1 to 16 processes, and `measure(workers=)`, each checked bit for bit against one read per row (`results/signal.json`, not on the page) |
| `build_site.py` | writes `docs/benchmarks/index.md` |

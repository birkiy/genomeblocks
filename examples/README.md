# genomeblocks examples

Each example is a self-contained directory with one focused notebook that runs a
single coherent analysis end to end. `benchmarks/` holds two timing scripts that
take their inputs from the command line.

| example | what it shows |
| --- | --- |
| [`case_study_se/`](case_study_se/) | Case study: H3K27ac HiChIP (BEDPE, .mcool, allValidPairs) + ATAC + GTF/GFF3 → isoform-fixed genes, Architecture, HiChIP short-range track + MACS3, ROSE super-enhancers, prime vs SE genes, and a shareable genomeblocks view. Runs on the synthetic benchmark data (`benchmarks/make_data.py`). |
| [`ar_foxa1_lncap/`](ar_foxa1_lncap/) | AR / FOXA1 cistrome dependence in LNCaP (±DHT), with a `download_data.sh` for its data: accessibility, set logic, signal heatmaps, annotation, motif + ChIP-Atlas enrichment, browser view. Covers `Loci` set ops, `signal`/`plot_heatmap`, `Genes.annotations`, `scan_motifs_matrix`/`bootstrap_enrichment`, `Atlas`, and `browser`. |
| [`benchmarks/`](benchmarks/) | `bench_bigwig.py` times the bigWig handle (`PyBigToolsHandle.stats_array`) on windows the bin count divides and on windows it does not; `bench_signal_parallel.py` times `signal.signal` with `workers=1` against more worker processes. |

# Tests

Fast, synthetic tests for genomeblocks 3: no external genome, bigWig, contact
matrix or ChIP-Atlas data. Every fixture is a tiny file written into a
temporary directory (BED, GTF, BEDPE, bigWig, FASTA, motif, cooler, BAM and
quantification files) or a small in-memory table; the shared ones are in
[`conftest.py`](conftest.py). Expected values come from brute-force oracles
written in the tests, from cases worked out by hand, or from literal outputs
of the reference tool a function reproduces (R, Juicer, FitHiChIP, MAPS,
Mustache), never from the implementation under test.

## Running

The suite needs every requirement of the package, graph-tool included, plus
the `test` extra. graph-tool has no pip distribution, so use the conda
environment of the repository:

```bash
conda env create -f environment.yml && conda activate genomeblocks
pytest                                    # from the repository root
pytest tests/test_loci_intervals.py       # one file
pytest -k giggle                          # tests whose name matches
```

`environment.yml` and the `test` extra (`pip install -e ".[test]"`) install
the optional libraries the tests touch: pysam, logomaker, anndata, xarray,
pyliftover, bioframe, pyranges, pybedtools, duckdb, seaborn, plotly and
altair. Run the full suite with all of them installed; some tests skip when
one is missing.

## Coverage

| file | what |
| --- | --- |
| `test_api.py` | the public surface: every name of `gb.__all__` resolves, removed names stay gone, and `import genomeblocks` stays light |
| `test_props.py` | `Props`, the read-only column dict, and the `freeze` helper |
| `test_genome.py` | `Genome`: codes, natural rank, sizes, naming-style verdicts |
| `test_locus.py` | `Locus`: fields, ordering, hashing, parsing, units and validation |
| `test_intervals.py` | the interval kernels (`genomeblocks._intervals`) against brute force |
| `test_loci_intervals.py` | the interval side of `Loci`: set algebra, overlaps, nearest, merge, coverage, subtract, complement, the naming check |
| `test_loci_tables.py` | the table side of `Loci`: constructors, readers, one interval per row, read-only state, exports and protocols |
| `test_columnar.py` | the table contract every container keeps; seaborn, plotly and altair take a `Loci`; no hidden global state |
| `test_interop.py` | signal cubes handed to pandas, xarray and AnnData |
| `test_genes.py` | `Genes` and `GeneView`: GTF / GFF3 / genePred tables, records over distinct intervals, annotation, nearest genes, promoters, isoform selection, save / load |
| `test_expression.py` | `Expression` and the quantification readers: every format, id matching to `Genes` / `Loci`, tximport summarising, edgeR / DESeq2 normalisation, save / load |
| `test_pairs.py` | `Pairs`: anchors held once, constructors, filters, overlaps, exports, save / load |
| `test_bedpe.py` | `Pairs` from BEDPE files and pairs-file counting |
| `test_count_pairs.py` | `bedpe.count_pairs`, `count_pairs_2d`, `read_pairs_chunks` and the `Loci` forwarders against a brute-force counter |
| `test_architecture.py` | `Architecture`: construction, views, lookups, contact weights from a cooler, hubs, gene anchors, graph algorithms, drawing, exports and persistence |
| `test_contacts.py` | `Contacts`: matrices, balancing, expected, lookup, virtual 4C and decay against a known dense matrix |
| `test_atlas.py` | `Atlas`: the interval index, GIGGLE scores, the Monte-Carlo test, summaries, persistence and the table protocols |
| `test_view.py` | `View` and `view.view_html`: inputs, tracks, regions, the page written |
| `test_bigwig_handle.py` | `PyBigToolsHandle` and `open_bigwig`: values and binned statistics under the bin rule, against the fixture records |
| `test_fasta_sources.py` | `open_fasta`, `IndexedSource`, `MemorySource` and `read_fasta` against a plain-string parse of the fixture FASTA |
| `test_library.py` | `Library`, `Block`, `load_motifs` and p-value cutoffs: formats, log-odds, scans against brute force |
| `test_motifs.py` | `genomeblocks.motifs` and `motifs_draw`: scanning, enrichment, contrasts, distances, clustering, archetypes, logo heights |
| `test_signal.py` | `genomeblocks.signal`: cubes against a brute-force reduction of the fixture bigWigs, strand order, profiles, row order, TMM, bigWig writing |
| `test_signal_draw.py` | `genomeblocks.signal_draw`, headless: each figure draws the numbers of its numeric twin |
| `test_stats.py` | `genomeblocks.stats`: BH, Fisher, rate ratios, top-k, matched backgrounds and balance against R and exact arithmetic |
| `test_se.py` | `genomeblocks.se`: the knee, stitching, ROSE-style super-enhancers against a brute-force signal sum |
| `test_bam.py` | BAM pileups, stitching and super-enhancers, HiChIP short-range tracks, BAM to bigWig |
| `test_bam_functions.py` | `genomeblocks.bam`: pileups and BAM to bigWig against a brute-force walk of each read's CIGAR |
| `test_hichip.py` | `genomeblocks.hichip`: short-range ends, fragments, per-base depth, the writers and the MACS3 call |
| `test_browser.py` | `browserview.browser`, its numeric twin `browser_data`, and `igv.igv_html` |
| `test_loop_callers.py` | the contracts of the four loop callers: result objects, inputs, defaults, the naming check, `workers`, `progress`, empty results and the files `write` produces |
| `test_loops.py` | FitHiChIP's model: R `smooth.spline` parity, the pieces FitHiChIP defines, planted loops |
| `test_maps.py` | MAPS: VGAM / R parity of the pieces, MAPS's quirks, and MAPS on a small pairs file |
| `test_mustache.py` | Mustache: block layout and distance rules, the band scale space against scipy, normalisation and BH, planted loops against Mustache 1.3.3's calls |
| `test_hiccups.py` | HiCCUPS: the kernel, thresholds, Poisson, Java numbers and HashSet order against juicer_tools 2.13.06, planted loops end to end |
| `test_functional.py` | end to end: peaks → genes → architecture → signal → motifs → enrichment → views |

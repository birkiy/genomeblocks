Genomeblocks
============

Fluent building blocks for regulatory genomics, as columnar tables.

- `Loci`: interval tables, each interval stored once, with set algebra (`& | - ^`), `slop` / `sort` / `merge` / `nearest`, region lookups, signal extraction and motif scanning.
- `Genes`: GTF / GFF3 / UCSC gene models as gene, transcript and feature records over distinct intervals; annotation, nearest genes, promoters and ATAC-supported isoforms.
- `Expression`: RNA-seq quantifications (salmon, kallisto, RSEM, featureCounts, STAR, HTSeq, nf-core, any matrix) as a features × samples table on the gene records; tximport-style summarising, TMM / size factors / CPM.
- `Pairs`, `Contacts` and `Architecture`: BEDPE loops with their anchors held once, `.cool` / `.mcool` matrices, and the chromatin-contact graph over CREs, weighted by raw contacts, with hubs; the loop callers `fithichip`, `maps`, `mustache` and `hiccups`.
- `signal`: bigWig signal cubes, TMM normalisation, heatmaps, bigWig writing; `motifs`: motif scanning, contrasts and clustering; `stats`: BH, Fisher, rate ratios; `Atlas`: exact GIGGLE enrichment.
- `browser`, `igv_html`, `View`: a matplotlib region view, a shareable IGV page and a one-file interactive browser.

Every table hands itself to pandas, polars, Arrow, duckdb, seaborn and friends, and is built back from pandas, polars, Arrow, bioframe, PyRanges, pybedtools and AnnData frames. Each family of operations runs on one library: numpy kernels for intervals, pybigtools for bigWigs, lightmotif for motifs, polars for text files, graph-tool for graphs and cooler for contact matrices.

📖 **Documentation**: [birkiy.github.io/genomeblocks](https://birkiy.github.io/genomeblocks/) — start with the [quickstart](https://birkiy.github.io/genomeblocks/quickstart/).

Quick Start
-----------

On the example files that the [quickstart](https://birkiy.github.io/genomeblocks/quickstart/) writes:

```python
import genomeblocks as gb

cre = gb.Loci.make("atac_peaks.narrowPeak").slop(100).merge()   # numpy columns, row = join key
se = gb.Loci.from_records([("chr1", 0, 2500), ("chr1", 9000, 12000)])
cre & se                                         # rows of cre overlapping se

genes = gb.Genes.make("genes.gtf")               # 0-based tables, GTF or GFF3
labels = genes.annotations(cre)                  # Promoter-TSS / Exonic / Intronic / ...

A = (gb.Architecture.make(cre, gb.Pairs.make("loops.bedpe"), r=200)
       .add_mcool("hic.cool")                    # raw contacts in ep.w
       .annotate(genes).strength().prime_hubs())

S = cre.signal(["ATAC.bw", "H3K27ac.bw"], n_bins=50, flank=1000)              # (rows, tracks, bins)
M = cre.scan_motifs_matrix("genome.fa", "motifs.jaspar", r=100, threshold=7.0)   # rows × motifs
cre.to_polars(); A.to_pandas(); genes.to_arrow()                              # and back: Loci.from_frame(df)
```

Setup
-----

graph-tool has no pip distribution and comes from conda-forge; everything else, lightmotif included, comes from pip:

```bash
conda create -n genomeblocks -c conda-forge python=3.12 graph-tool
conda activate genomeblocks
pip install genomeblocks                 # every requirement except graph-tool
pip install "genomeblocks[all]"          # + pysam (BAM), logomaker (logos), anndata / xarray / pyliftover
```

Without graph-tool, everything works except the graph methods of `Architecture` (`graph`, `components`, `pagerank`, the spring layout of `draw`). `environment.yml` builds the full development environment from a clone:

```bash
conda env create -f environment.yml
conda activate genomeblocks
```

The Bioconda recipe in `conda-recipe/` cannot be merged until lightmotif, which is on PyPI only, has a conda package. See [the documentation](https://birkiy.github.io/genomeblocks/) for installation details, the concepts, module guides, interoperability and the API reference.

License
-------

MIT — see [LICENSE](LICENSE).

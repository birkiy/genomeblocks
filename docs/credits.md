---
title: Credits
layout: default
nav_order: 90
description: "Third-party tools that genomeblocks builds on or reproduces, and how to cite them."
permalink: /credits/
---

# Credits & references
{: .no_toc }

`genomeblocks` is a thin, opinionated surface on top of open-source libraries, and several of its functions reproduce published tools. If a library or a reproduced method was load-bearing in your analysis, please cite it in addition to `genomeblocks`. Each family of operations runs on one library; the list below says where each one is used and gives the canonical citation.
{: .fs-5 .fw-300 }

## Table of contents
{: .no_toc .text-delta }

1. TOC
{:toc}

---

## The engines

### pybigtools — bigWig reading and writing
{: #pybigtools }

Every bigWig read goes through pybigtools' Rust core: `loci.signal()`, `signal_draw.compare_heatmap`, `Genes.select_isoforms(bw=...)`, `Genes.promoter_signal`, `se.call_se`, the browser's bigWig tracks, `View.signal` and `igv_html`'s embedded signal. `signal.write_bigwig`, `Loci.to_bigwig`, `bam.bam_to_bigwig` and `hichip.to_bigwig` write through it. genomeblocks requires `pybigtools>=0.3.0`.

- **Author:** Jack Huey (the bigtools project)
- **Repository:** [github.com/jackh726/bigtools](https://github.com/jackh726/bigtools)
- **License:** MIT

> Huey, J. (2023). *bigtools: A high-performance BigWig and BigBed library in Rust, with Python bindings.* GitHub: jackh726/bigtools.

{% raw %}
```bibtex
@misc{pybigtools,
  author = {Huey, Jack},
  title  = {bigtools: A high-performance BigWig/BigBed library in Rust with Python bindings (pybigtools)},
  year   = {2023},
  url    = {https://github.com/jackh726/bigtools}
}
```
{% endraw %}

### lightmotif — PSSM scanning
{: #lightmotif }

The motif engine: `motifs.scan_motifs_matrix` and `Loci.scan_motifs_matrix` hand each log-odds matrix to lightmotif's SIMD scanner over a striped block of the windows. `Library.logodds` reproduces lightmotif's float32 log-odds arithmetic bit for bit, and `load_motifs` accepts lightmotif motif objects. genomeblocks requires `lightmotif>=0.10.1`.

- **Author:** Martin Larralde (EMBL)
- **Repository:** [github.com/althonos/lightmotif](https://github.com/althonos/lightmotif)
- **License:** MIT

> Larralde, M. (2023). *lightmotif: PSSM scoring with SIMD in Python and Rust.* GitHub: althonos/lightmotif.

{% raw %}
```bibtex
@misc{lightmotif,
  author = {Larralde, Martin},
  title  = {lightmotif: A lightweight library for PSSM scoring, with SIMD backends},
  year   = {2023},
  url    = {https://github.com/althonos/lightmotif}
}
```
{% endraw %}

### graph-tool — chromatin-contact networks
{: #graph-tool }

The graph engine: `Architecture.graph()` builds a `graph_tool.Graph` from the edge table, and `components`, `pagerank` and the spring layout of `draw` / `draw_tables` run on it. graph-tool is a compiled Boost / C++ library and comes from conda-forge (`conda install -c conda-forge graph-tool`).

- **Author:** Tiago P. Peixoto
- **Site:** [graph-tool.skewed.de](https://graph-tool.skewed.de/)
- **License:** LGPL-3.0

> Peixoto, T. P. (2014). *The graph-tool python library.* figshare. doi: [10.6084/m9.figshare.1164194](https://doi.org/10.6084/m9.figshare.1164194)

{% raw %}
```bibtex
@article{peixoto_graph-tool_2014,
  author  = {Peixoto, Tiago P.},
  title   = {The graph-tool python library},
  journal = {figshare},
  year    = {2014},
  doi     = {10.6084/m9.figshare.1164194},
  url     = {https://graph-tool.skewed.de/}
}
```
{% endraw %}

{: .note }
> If you run block-model inference, community detection or SBM layouts on `A.graph()`, please also cite the specific method paper; graph-tool keeps [a citation guide](https://graph-tool.skewed.de/static/doc/index.html) for each algorithm.

### cooler — contact matrices
{: #cooler }

`Contacts.open` reads `.cool` and `.mcool` files through cooler, so `Contacts`, `Architecture.add_mcool` and the loop callers `gb.fithichip`, `gb.maps`, `gb.mustache` and `gb.hiccups` read their pixels through it. Chromosome sizes can come from a cooler in `Loci.tile` and `Genome.from_sizes`.

- **Authors:** Nezar Abdennur and Leonid A. Mirny (Open2C)
- **Repository:** [github.com/open2c/cooler](https://github.com/open2c/cooler)
- **License:** BSD-3-Clause

> Abdennur, N. and Mirny, L. A. (2020). *Cooler: scalable storage for Hi-C data and other genomically labeled arrays.* Bioinformatics 36(1): 311–316. doi: [10.1093/bioinformatics/btz540](https://doi.org/10.1093/bioinformatics/btz540)

{% raw %}
```bibtex
@article{abdennur2020cooler,
  author  = {Abdennur, Nezar and Mirny, Leonid A.},
  title   = {Cooler: scalable storage for Hi-C data and other genomically labeled arrays},
  journal = {Bioinformatics},
  volume  = {36},
  number  = {1},
  pages   = {311--316},
  year    = {2020},
  doi     = {10.1093/bioinformatics/btz540}
}
```
{% endraw %}

### polars — text files and a hand-off target
{: #polars }

Every text file is read with polars: BED / narrowPeak in `Loci.make`, GTF / GFF3 / genePred in `Genes.make`, BEDPE in `Pairs.make`, quantification tables and sample sheets in `Expression.make`, the track files of `Atlas.make`, and the pairs files of `bedpe.read_pairs_chunks`, `count_pairs` and `gb.maps`. Also `to_polars()` on every container and `Loci.from_polars`.

- **Authors:** Ritchie Vink and the polars contributors
- **Repository:** [github.com/pola-rs/polars](https://github.com/pola-rs/polars)
- **License:** MIT

> Vink, R. et al. (2023). *Polars: Blazingly fast DataFrames in Rust, Python, Node.js, R and SQL.* GitHub: pola-rs/polars.

{% raw %}
```bibtex
@misc{polars,
  author = {Vink, Ritchie and the Polars contributors},
  title  = {Polars: Blazingly fast DataFrames in Rust, Python, Node.js, R and SQL},
  year   = {2023},
  url    = {https://github.com/pola-rs/polars}
}
```
{% endraw %}

---

## The protocols

### narwhals — one frame API over pandas, polars and Arrow
{: #narwhals }

Used by `Loci.from_frame` and the other `from_frame` constructors to read any pandas, polars (eager or lazy), pyarrow or interchange-protocol table, and by the `__narwhals_dataframe__` protocol that lets altair, plotly and other narwhals-based tools take every genomeblocks table directly.

- **Authors:** Marco Gorelli and the narwhals contributors
- **Repository:** [github.com/narwhals-dev/narwhals](https://github.com/narwhals-dev/narwhals)
- **License:** MIT

> Gorelli, M. et al. (2024). *Narwhals: an extremely lightweight compatibility layer between dataframe libraries.* GitHub: narwhals-dev/narwhals.

{% raw %}
```bibtex
@misc{narwhals,
  author = {Gorelli, Marco and the Narwhals contributors},
  title  = {Narwhals: Extremely lightweight compatibility layer between dataframe libraries},
  year   = {2024},
  url    = {https://github.com/narwhals-dev/narwhals}
}
```
{% endraw %}

### Apache Arrow (pyarrow) — the exchange format
{: #pyarrow }

Every container's `to_arrow()` is the basis of `to_polars()`, the Arrow C stream protocol, the dataframe interchange protocol, and parquet `save` / `load`. Numeric columns cross to polars and DuckDB without a copy.

- **Authors:** The Apache Arrow developers
- **Site:** [arrow.apache.org](https://arrow.apache.org/)
- **License:** Apache-2.0

> Apache Arrow Developers (2016–). *Apache Arrow: A cross-language development platform for in-memory data.* https://arrow.apache.org/

{% raw %}
```bibtex
@misc{arrow,
  author = {{Apache Arrow Developers}},
  title  = {Apache Arrow: A cross-language development platform for in-memory data},
  year   = {2016},
  url    = {https://arrow.apache.org/}
}
```
{% endraw %}

---

## Frames that come in

genomeblocks does not run these libraries; it builds a `Loci` from their frames, so a table made with them enters without a conversion step.

### bioframe — genomic intervals in pandas
{: #bioframe }

`Loci.from_bioframe(df)` reads a bioframe frame; `Loci.to_pandas()` writes the same column convention (`chrom`, `start`, `end`), which bioframe reads as it is.

- **Authors:** Open2C (Nezar Abdennur et al.)
- **Repository:** [github.com/open2c/bioframe](https://github.com/open2c/bioframe)
- **License:** MIT

> Open2C, Abdennur, N., Fudenberg, G., Flyamer, I. M., Galitsyna, A. A., Goloborodko, A., Imakaev, M. and Venev, S. V. (2024). *Bioframe: operations on genomic intervals in Pandas dataframes.* Bioinformatics 40(2): btae088. doi: [10.1093/bioinformatics/btae088](https://doi.org/10.1093/bioinformatics/btae088)

{% raw %}
```bibtex
@article{open2c2024bioframe,
  author  = {{Open2C} and Abdennur, Nezar and Fudenberg, Geoffrey and Flyamer, Ilya M. and Galitsyna, Aleksandra A. and Goloborodko, Anton and Imakaev, Maxim and Venev, Sergey V.},
  title   = {Bioframe: operations on genomic intervals in Pandas dataframes},
  journal = {Bioinformatics},
  volume  = {40},
  number  = {2},
  pages   = {btae088},
  year    = {2024},
  doi     = {10.1093/bioinformatics/btae088}
}
```
{% endraw %}

### PyRanges — genomic interval DataFrames
{: #pyranges }

`Loci.from_pyranges(gr)` reads a PyRanges object, and `Genes.from_frame` takes the result of `pyranges.read_gtf(...)`.

- **Authors:** Endre Bakken Stovner and Pål Sætrom (NTNU)
- **Repository:** [github.com/pyranges/pyranges](https://github.com/pyranges/pyranges)
- **License:** MIT

> Stovner, E. B. and Sætrom, P. (2020). *PyRanges: efficient comparison of genomic intervals in Python.* Bioinformatics 36(3): 918–919. doi: [10.1093/bioinformatics/btz615](https://doi.org/10.1093/bioinformatics/btz615)

{% raw %}
```bibtex
@article{stovner2020pyranges,
  author  = {Stovner, Endre Bakken and S{\ae}trom, P{\aa}l},
  title   = {PyRanges: efficient comparison of genomic intervals in Python},
  journal = {Bioinformatics},
  volume  = {36},
  number  = {3},
  pages   = {918--919},
  year    = {2020},
  doi     = {10.1093/bioinformatics/btz615}
}
```
{% endraw %}

### pybedtools / BEDTools
{: #pybedtools }

`Loci.from_bedtool(bt)` reads a `pybedtools.BedTool`, file-backed or not, and `Loci.to_bed(path)` writes a file BEDTools reads. genomeblocks' `count_overlaps`, `coverage`, `subtract`, `complement`, `difference` and `hichip.coverage` give the answers of `bedtools intersect -c`, `coverage`, `subtract`, `complement`, `intersect -v` and `genomecov -bg`.

- **Authors:** Ryan K. Dale, Brent S. Pedersen and Aaron R. Quinlan (pybedtools); Aaron R. Quinlan and Ira M. Hall (BEDTools)
- **Repository:** [github.com/daler/pybedtools](https://github.com/daler/pybedtools), [github.com/arq5x/bedtools2](https://github.com/arq5x/bedtools2)
- **License:** MIT

> Dale, R. K., Pedersen, B. S. and Quinlan, A. R. (2011). *Pybedtools: a flexible Python library for manipulating genomic datasets and annotations.* Bioinformatics 27(24): 3423–3424. doi: [10.1093/bioinformatics/btr539](https://doi.org/10.1093/bioinformatics/btr539)
>
> Quinlan, A. R. and Hall, I. M. (2010). *BEDTools: a flexible suite of utilities for comparing genomic features.* Bioinformatics 26(6): 841–842. doi: [10.1093/bioinformatics/btq033](https://doi.org/10.1093/bioinformatics/btq033)

{% raw %}
```bibtex
@article{dale2011pybedtools,
  author  = {Dale, Ryan K. and Pedersen, Brent S. and Quinlan, Aaron R.},
  title   = {Pybedtools: a flexible Python library for manipulating genomic datasets and annotations},
  journal = {Bioinformatics},
  volume  = {27},
  number  = {24},
  pages   = {3423--3424},
  year    = {2011},
  doi     = {10.1093/bioinformatics/btr539}
}
@article{quinlan2010bedtools,
  author  = {Quinlan, Aaron R. and Hall, Ira M.},
  title   = {BEDTools: a flexible suite of utilities for comparing genomic features},
  journal = {Bioinformatics},
  volume  = {26},
  number  = {6},
  pages   = {841--842},
  year    = {2010},
  doi     = {10.1093/bioinformatics/btq033}
}
```
{% endraw %}

---

## Optional libraries

### AnnData
{: #anndata }

The `interop` extra. `Loci.from_anndata(adata)` reads scATAC peaks from an AnnData's `var` (columns or `chr1:100-200` names) in its order; `Expression.from_anndata` reads a count matrix; `interop.cube_to_anndata` stores a signal cube.

- **Authors:** Isaac Virshup, Sergei Rybakov, Fabian J. Theis, Philipp Angerer, F. Alexander Wolf
- **Repository:** [github.com/scverse/anndata](https://github.com/scverse/anndata)
- **License:** BSD-3-Clause

> Virshup, I., Rybakov, S., Theis, F. J., Angerer, P. and Wolf, F. A. (2024). *anndata: Access and store annotated data matrices.* Journal of Open Source Software 9(101): 4371. doi: [10.21105/joss.04371](https://doi.org/10.21105/joss.04371)

{% raw %}
```bibtex
@article{virshup2024anndata,
  author  = {Virshup, Isaac and Rybakov, Sergei and Theis, Fabian J. and Angerer, Philipp and Wolf, F. Alexander},
  title   = {anndata: Access and store annotated data matrices},
  journal = {Journal of Open Source Software},
  volume  = {9},
  number  = {101},
  pages   = {4371},
  year    = {2024},
  doi     = {10.21105/joss.04371}
}
```
{% endraw %}

### xarray
{: #xarray }

The `interop` extra. `interop.cube_to_xarray(S, loci, tracks)` labels a `(rows, tracks, bins)` signal cube with region, track and bin-offset coordinates.

- **Authors:** Stephan Hoyer, Joe Hamman and the xarray developers
- **Repository:** [github.com/pydata/xarray](https://github.com/pydata/xarray)
- **License:** Apache-2.0

> Hoyer, S. and Hamman, J. (2017). *xarray: N-D labeled arrays and datasets in Python.* Journal of Open Research Software 5(1): 10. doi: [10.5334/jors.148](https://doi.org/10.5334/jors.148)

{% raw %}
```bibtex
@article{hoyer2017xarray,
  author  = {Hoyer, Stephan and Hamman, Joe},
  title   = {xarray: {N-D} labeled arrays and datasets in {Python}},
  journal = {Journal of Open Research Software},
  volume  = {5},
  number  = {1},
  pages   = {10},
  year    = {2017},
  doi     = {10.5334/jors.148}
}
```
{% endraw %}

### pyliftover — assembly lift-over
{: #pyliftover }

The `interop` extra. `Loci.liftover(chain_file)` reads UCSC chain files through pyliftover; genomeblocks adds the inward walk that implements UCSC liftOver's base-fraction rule.

- **Author:** Konstantin Tretyakov
- **Repository:** [github.com/konstantint/pyliftover](https://github.com/konstantint/pyliftover)
- **License:** MIT

> Tretyakov, K. (2013). *pyliftover: pure-Python implementation of UCSC liftOver genome coordinate conversion.* GitHub: konstantint/pyliftover.

{% raw %}
```bibtex
@misc{pyliftover,
  author = {Tretyakov, Konstantin},
  title  = {pyliftover: Pure-python implementation of UCSC liftOver genome coordinate conversion},
  year   = {2013},
  url    = {https://github.com/konstantint/pyliftover}
}
```
{% endraw %}

### pysam and logomaker

| Library | Extra | Where | Citation |
|---|---|---|---|
| [pysam](https://github.com/pysam-developers/pysam) / htslib (MIT) | `bam` | the `genomeblocks.bam` module (`coverage`, `pileup_counts`, `reference_seq`, `bam_to_bigwig`) and BAM tracks in `gb.browser` | Bonfield, J. K. et al. (2021). HTSlib: C library for reading/writing high-throughput sequencing data. *GigaScience* 10(2): giab007. doi: [10.1093/gigascience/giab007](https://doi.org/10.1093/gigascience/giab007) |
| [logomaker](https://github.com/jbkinney/logomaker) (MIT) | `viz` | motif logos in `genomeblocks.motifs_draw` | Tareen, A. and Kinney, J. B. (2020). Logomaker: beautiful sequence logos in Python. *Bioinformatics* 36(7): 2272–2274. doi: [10.1093/bioinformatics/btz921](https://doi.org/10.1093/bioinformatics/btz921) |

---

## Methods genomeblocks reproduces

These functions reimplement a published method in numpy and are checked against the reference tool in the test suite. The four loop callers, `Atlas.giggle`, `se.call_se` and the `Expression` normalisations and transcript summaries were also compared with the original programs on real data, with genomeblocks 3.0.0; the results and every difference are on the [Benchmarks]({{ '/benchmarks/' | relative_url }}#real-data) page. If you use one, cite the original method.

| genomeblocks | Reproduces | Citation |
|---|---|---|
| `gb.fithichip` | FitHiChIP 11.0's peak-to-all loop model: coverage-bias regression, binomial test, BH, merging of adjacent loops | Bhattacharyya, S., Chandra, V., Vijayanand, P. and Ay, F. (2019). Identification of significant chromatin contacts from HiChIP data by FitHiChIP. *Nature Communications* 10: 4221. doi: [10.1038/s41467-019-11950-y](https://doi.org/10.1038/s41467-019-11950-y) |
| `gb.fithichip` (its spline) | R's `smooth.spline(cv = TRUE)` | R Core Team. *R: A language and environment for statistical computing.* R Foundation for Statistical Computing, Vienna. [r-project.org](https://www.r-project.org/) |
| `gb.maps` | MAPS: AND / XOR zero-truncated Poisson regression, its calls and clusters | Juric, I. et al. (2019). MAPS: Model-based analysis of long-range chromatin interactions from PLAC-seq and HiChIP experiments. *PLoS Computational Biology* 15(4): e1006982. doi: [10.1371/journal.pcbi.1006982](https://doi.org/10.1371/journal.pcbi.1006982) |
| `gb.maps` (its fit) | VGAM's zero-truncated Poisson fit | Yee, T. W. (2015). *Vector Generalized Linear and Additive Models: With an Implementation in R.* Springer. doi: [10.1007/978-1-4939-2818-7](https://doi.org/10.1007/978-1-4939-2818-7) |
| `gb.mustache` | Mustache 1.3.3's multi-scale loop detection | Roayaei Ardakany, A., Gezer, H. T., Lonardi, S. and Ay, F. (2020). Mustache: multi-scale detection of chromatin loops from Hi-C and Micro-C maps using scale-space representation. *Genome Biology* 21: 256. doi: [10.1186/s13059-020-02167-0](https://doi.org/10.1186/s13059-020-02167-0) |
| `gb.hiccups` | Juicer's HiCCUPS: local backgrounds, lambda-chunk FDR, clustering, the resolution merge | Rao, S. S. P. et al. (2014). A 3D map of the human genome at kilobase resolution reveals principles of chromatin looping. *Cell* 159(7): 1665–1680. doi: [10.1016/j.cell.2014.11.021](https://doi.org/10.1016/j.cell.2014.11.021); Durand, N. C. et al. (2016). Juicer provides a one-click system for analyzing loop-resolution Hi-C experiments. *Cell Systems* 3(1): 95–98. doi: [10.1016/j.cels.2016.07.002](https://doi.org/10.1016/j.cels.2016.07.002) |
| `Atlas.giggle`, `Loci.giggle` | GIGGLE's `search -s` score, odds ratio and Fisher test | Layer, R. M. et al. (2018). GIGGLE: a search engine for large-scale integrated genome analysis. *Nature Methods* 15: 123–126. doi: [10.1038/nmeth.4556](https://doi.org/10.1038/nmeth.4556) |
| `signal.tmm`, `Expression.tmm` | edgeR's TMM normalisation (`calcNormFactors`), `cpm` and `filterByExpr` | Robinson, M. D. and Oshlack, A. (2010). A scaling normalization method for differential expression analysis of RNA-seq data. *Genome Biology* 11: R25. doi: [10.1186/gb-2010-11-3-r25](https://doi.org/10.1186/gb-2010-11-3-r25) |
| `Expression.size_factors` | DESeq2's median-of-ratios size factors | Love, M. I., Huber, W. and Anders, S. (2014). Moderated estimation of fold change and dispersion for RNA-seq data with DESeq2. *Genome Biology* 15: 550. doi: [10.1186/s13059-014-0550-8](https://doi.org/10.1186/s13059-014-0550-8) |
| `Expression.to_genes`, `Expression.make` | tximport's `summarizeToGene` | Soneson, C., Love, M. I. and Robinson, M. D. (2015). Differential analyses for RNA-seq: transcript-level estimates improve gene-level inferences. *F1000Research* 4: 1521. doi: [10.12688/f1000research.7563.1](https://doi.org/10.12688/f1000research.7563.1) |
| `se.call_se`, `se.stitch_peaks` | ROSE: stitching, ranking by total signal, the knee ([compared with ROSE]({{ '/benchmarks/' | relative_url }}#real-rose); no control subtraction) | Whyte, W. A. et al. (2013). Master transcription factors and mediator establish super-enhancers at key cell identity genes. *Cell* 153(2): 307–319. doi: [10.1016/j.cell.2013.03.035](https://doi.org/10.1016/j.cell.2013.03.035); Lovén, J. et al. (2013). Selective inhibition of tumor oncogenes by disruption of super-enhancers. *Cell* 153(2): 320–334. doi: [10.1016/j.cell.2013.03.036](https://doi.org/10.1016/j.cell.2013.03.036) |
| `bam.bam_to_bigwig` | deepTools `bamCoverage`: per-base or binned coverage, CPM / RPKM / BPM / RPGC | Ramírez, F. et al. (2016). deepTools2: a next generation web server for deep-sequencing data analysis. *Nucleic Acids Research* 44(W1): W160–W165. doi: [10.1093/nar/gkw257](https://doi.org/10.1093/nar/gkw257) |
| `stats.bh` | R's `p.adjust(p, "BH")` | Benjamini, Y. and Hochberg, Y. (1995). Controlling the false discovery rate: a practical and powerful approach to multiple testing. *Journal of the Royal Statistical Society B* 57(1): 289–300. doi: [10.1111/j.2517-6161.1995.tb02031.x](https://doi.org/10.1111/j.2517-6161.1995.tb02031.x) |
| `stats.fisher` | R's `fisher.test` on 2 × 2 tables (two-sided p by the probability rule) | R Core Team (as above) |

---

## Also used

| Library | Where | Citation |
|---|---|---|
| [NumPy](https://numpy.org/) (BSD-3) | every table | Harris, C. R. et al. (2020). Array programming with NumPy. *Nature* 585: 357–362. doi: [10.1038/s41586-020-2649-2](https://doi.org/10.1038/s41586-020-2649-2) |
| [SciPy](https://scipy.org/) (BSD-3) | the power-law fit of `Architecture.normalize`; sparse matrices of `to_scipy` / `from_scipy`; distributions and filters in the loop callers | Virtanen, P. et al. (2020). SciPy 1.0: fundamental algorithms for scientific computing in Python. *Nature Methods* 17: 261–272. doi: [10.1038/s41592-019-0686-2](https://doi.org/10.1038/s41592-019-0686-2) |
| [pandas](https://pandas.pydata.org/) (BSD-3) | `to_pandas()` and the frames calls return | McKinney, W. (2010). Data structures for statistical computing in Python. *Proceedings of the 9th Python in Science Conference*, 56–61. doi: [10.25080/Majora-92bf1922-00a](https://doi.org/10.25080/Majora-92bf1922-00a) |
| [Matplotlib](https://matplotlib.org/) (PSF-based) | `browser`, `plot_heatmap`, `plot_profiles`, `compare_heatmap`, `Architecture.draw` and the motif figures | Hunter, J. D. (2007). Matplotlib: A 2D graphics environment. *Computing in Science & Engineering* 9(3): 90–95. doi: [10.1109/MCSE.2007.55](https://doi.org/10.1109/MCSE.2007.55) |
| [Biopython](https://biopython.org/) (Biopython License) | `load_motifs` reads `Bio.motifs` objects | Cock, P. J. A. et al. (2009). Biopython: freely available Python tools for computational molecular biology and bioinformatics. *Bioinformatics* 25(11): 1422–1423. doi: [10.1093/bioinformatics/btp163](https://doi.org/10.1093/bioinformatics/btp163) |
| [igv.js](https://github.com/igvteam/igv.js) (MIT) | `gb.igv_html` loads igv.js from a CDN or a local file | Robinson, J. T. et al. (2023). igv.js: an embeddable JavaScript implementation of the Integrative Genomics Viewer (IGV). *Bioinformatics* 39(1): btac830. doi: [10.1093/bioinformatics/btac830](https://doi.org/10.1093/bioinformatics/btac830) |

---

## At-a-glance map

| Family / module | Runs on | Also uses |
|---|---|---|
| [Loci]({{ '/guide/loci/' | relative_url }}) — intervals | genomeblocks' numpy kernels | polars (reading); frames from pandas, polars, Arrow, bioframe, PyRanges, pybedtools, AnnData; pyliftover |
| [Genes]({{ '/guide/genes/' | relative_url }}) — annotation tables | polars (reading), the interval kernels | pybigtools for `bw=` |
| [Expression]({{ '/guide/expression/' | relative_url }}) — RNA-seq tables | polars (reading) | the edgeR, DESeq2 and tximport methods above |
| [Architecture]({{ '/guide/architecture/' | relative_url }}) — contact networks | graph-tool | cooler through `Contacts`; scipy |
| Loop callers | numpy / scipy | cooler through `Contacts`; polars for pairs files |
| [Signal]({{ '/guide/signal/' | relative_url }}) — bigWig cubes | pybigtools | matplotlib; xarray, AnnData out; edgeR TMM |
| [Motifs]({{ '/guide/motifs/' | relative_url }}) — PSSM scanning | lightmotif | genomeblocks' FASTA readers; logomaker for logos |
| [Browser]({{ '/guide/browser/' | relative_url }}) — views | matplotlib | pysam for BAM tracks; igv.js for `igv_html` |
| [Atlas]({{ '/guide/atlas/' | relative_url }}) — enrichment | genomeblocks' interval index | polars (reading); `stats.fisher` |

---

## Citing `genomeblocks`

If `genomeblocks` itself is useful, please also cite the repository:

```
Altintas, U. B. (2024). genomeblocks: Fluent building blocks for regulatory genomics.
https://github.com/birkiy/genomeblocks
```

{% raw %}
```bibtex
@misc{genomeblocks,
  author = {Altintas, Umut Berkay},
  title  = {genomeblocks: Fluent building blocks for regulatory genomics},
  year   = {2024},
  url    = {https://github.com/birkiy/genomeblocks}
}
```
{% endraw %}

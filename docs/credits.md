---
title: Credits
parent: Advanced
layout: default
nav_order: 4
description: "Third-party libraries that genomeblocks builds on, and how to cite them."
permalink: /credits/
---

# Credits & references
{: .no_toc }

`genomeblocks` is a thin, opinionated surface on top of open-source libraries. If a library was load-bearing in your analysis, please cite it in addition to `genomeblocks`. Each family of operations runs on one library. The list below says where each one is used and gives the canonical citation.
{: .fs-5 .fw-300 }

## Table of contents
{: .no_toc .text-delta }

1. TOC
{:toc}

---

## The engines

### pybigtools — bigWig reading
{: #pybigtools }

Every bigWig read goes through pybigtools' Rust core. That is `measure` and `profile` with a `gb.Signal`, `Genes.select_isoforms(bw=...)`, `Genes.promoter_signal` and the handle of `genomeblocks.backends.bigwig`. genomeblocks requires `pybigtools>=0.3.0`.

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

### polars — text files and a hand-off target
{: #polars }

Every text file is read with polars. That is BED, narrowPeak, bedGraph and VCF in `Loci.read`, GTF and GFF3 in `Genes.read`, genePred in `Genes.read_ucsc` and BEDPE in `Pairs.read`. polars is also what `to_polars()` returns on every table, and `Loci.from_polars` reads it.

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

Every table's `to_arrow()` is the basis of the Arrow C stream protocol, the dataframe interchange protocol and parquet `save` / `load`, and `Loci.to_polars()` goes through it. Numeric columns of a `Loci` cross to polars and DuckDB without a copy.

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

`Loci.from_bedtool(bt)` reads a `pybedtools.BedTool`, file-backed or not, and `Loci.to_bed(path)` writes a file BEDTools reads. `count_overlaps`, `coverage`, `subtract`, `complement` and `difference` answer the questions of `bedtools intersect -c`, `coverage`, `subtract`, `complement` and `intersect -v`.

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

The `interop` extra. `Loci.from_anndata(adata)` reads scATAC peaks from an AnnData's `var`, from its columns or from `chr1:100-200` names, in its order.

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

---

## Also used

| Library | Where | Citation |
|---|---|---|
| [NumPy](https://numpy.org/) (BSD-3) | every table | Harris, C. R. et al. (2020). Array programming with NumPy. *Nature* 585: 357–362. doi: [10.1038/s41586-020-2649-2](https://doi.org/10.1038/s41586-020-2649-2) |
| [SciPy](https://scipy.org/) (BSD-3) | the sparse arrays of joins, and the CSR → CSC regrouping of the interval kernels | Virtanen, P. et al. (2020). SciPy 1.0: fundamental algorithms for scientific computing in Python. *Nature Methods* 17: 261–272. doi: [10.1038/s41592-019-0686-2](https://doi.org/10.1038/s41592-019-0686-2) |
| [pandas](https://pandas.pydata.org/) (BSD-3) | `to_pandas()` and the frames calls return | McKinney, W. (2010). Data structures for statistical computing in Python. *Proceedings of the 9th Python in Science Conference*, 56–61. doi: [10.25080/Majora-92bf1922-00a](https://doi.org/10.25080/Majora-92bf1922-00a) |
| [h5py](https://www.h5py.org/) (BSD-3) | reading `.cool` and `.mcool` files, the contact matrices of `gb.Contacts` (`genomeblocks.backends.cooler`). The files follow the cooler format | Collette, A. (2013). *Python and HDF5*. O'Reilly Media. The format is Abdennur, N. & Mirny, L. A. (2020). Cooler: scalable storage for Hi-C data and other genomically labeled arrays. *Bioinformatics* 36(1): 311–316. doi: [10.1093/bioinformatics/btz540](https://doi.org/10.1093/bioinformatics/btz540) |

## Methods of the optional modules

The optional modules follow published methods. Cite the method when you report its results.

| Module | Method | Citation |
|---|---|---|
| `genomeblocks.motifs` | motif scanning with [MOODS](https://github.com/jhkorhonen/MOODS) (`pip install MOODS-python`): log-odds scores and p-value thresholds | Korhonen, J., Martinmäki, P., Pizzi, C., Rastas, P. & Ukkonen, E. (2009). MOODS: fast search for position weight matrix matches in DNA sequences. *Bioinformatics* 25(23): 3181–3182. doi: [10.1093/bioinformatics/btp554](https://doi.org/10.1093/bioinformatics/btp554) |
| `genomeblocks.enrich` | GIGGLE's contingency table and score, computed with the interval kernels of genomeblocks | Layer, R. M. et al. (2018). GIGGLE: a search engine for large-scale integrated genome analysis. *Nature Methods* 15: 123–126. doi: [10.1038/nmeth.4556](https://doi.org/10.1038/nmeth.4556) |
| `genomeblocks.norm` | edgeR's trimmed mean of M-values (TMM) factors, in numpy | Robinson, M. D. & Oshlack, A. (2010). A scaling normalization method for differential expression analysis of RNA-seq data. *Genome Biology* 11: R25. doi: [10.1186/gb-2010-11-3-r25](https://doi.org/10.1186/gb-2010-11-3-r25) |

---

## At-a-glance map

| Family / module | Runs on | Also uses |
|---|---|---|
| [Loci]({{ '/guide/loci/' | relative_url }}) — intervals | genomeblocks' numpy kernels | polars (reading); frames from pandas, polars, Arrow, bioframe, PyRanges, pybedtools, AnnData; pyliftover |
| [Genes]({{ '/guide/genes/' | relative_url }}) — annotation tables | polars (reading), the interval kernels | pybigtools for `bw=` |
| [Pairs]({{ '/guide/bedpe/' | relative_url }}) — loops | polars (reading), the interval kernels | frames through pandas in `from_frame`; Arrow for `save` / `load` |
| [Combining tables]({{ '/guide/combine/' | relative_url }}) — operators, joins, measuring | the interval kernels, scipy's sparse arrays | pybigtools and h5py for `measure` |
| `motifs`, `enrich`, `norm` — optional modules | MOODS, the interval kernels, numpy | |

---

## Citing `genomeblocks`

If `genomeblocks` itself is useful, please also cite the repository:

```
Altintas, U. B. (2024). genomeblocks: a relational model for regulatory genomic data.
https://github.com/birkiy/genomeblocks
```

{% raw %}
```bibtex
@misc{genomeblocks,
  author = {Altintas, Umut Berkay},
  title  = {genomeblocks: a relational model for regulatory genomic data},
  year   = {2024},
  url    = {https://github.com/birkiy/genomeblocks}
}
```
{% endraw %}

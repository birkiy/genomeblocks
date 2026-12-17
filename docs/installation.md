---
title: Installation
layout: default
nav_order: 2
---

# Installation
{: .no_toc }

## Table of contents
{: .no_toc .text-delta }

1. TOC
{:toc}

---

## Install

```bash
pip install genomeblocks
```

This one line installs genomeblocks and every library it needs. Each of them
is on PyPI, so no conda environment and no other step is needed.

## Requirements

`genomeblocks` needs Python 3.10 or newer. It is tested on 3.10, 3.12 and 3.13. Each family of operations runs on one library, and every one of them is a requirement:

| Family | Library | Requirement |
|---|---|---|
| intervals: overlap, nearest, merge, lookups | genomeblocks' numpy kernels | built in |
| bigWig reading | [pybigtools](https://github.com/jackh726/bigtools) | `pybigtools>=0.3.0` |
| contact matrices (`.cool`, `.mcool`) | [h5py](https://www.h5py.org/) | `h5py>=3.0` |
| FASTA | genomeblocks' indexed (`.fai`) and in-memory readers | built in |
| text files: BED, narrowPeak, bedGraph, VCF, BEDPE, GTF / GFF3, genePred | [polars](https://pola.rs/) | `polars>=1.44` |
| frames and the table protocols, read pairs (`.pairs`, `.allValidPairs`) | pandas, [pyarrow](https://arrow.apache.org/), [narwhals](https://github.com/narwhals-dev/narwhals) | `pandas>=2.0`, `pyarrow`, `narwhals>=1.0` |
| arrays, the sparse arrays of joins | numpy, scipy | `numpy`, `scipy>=1.13` |

The pybigtools floor carries an upstream fix. Version 0.3.0 has the `fillna` interface and native binned sums. Heavy modules are imported when they are first used, so `import genomeblocks` stays light. See the [Credits page]({{ '/credits/' | relative_url }}) for the citation of every library.

The test suite runs against the newest release of every library each week. As of November 2026 that includes pandas 3 and polars 2. Text columns of the frames genomeblocks returns have pandas' own text type, `object` on pandas 2 and `str` on pandas 3. Python 3.14 has to wait for a pybigtools wheel.

## Extras

| Extra | Adds | Use it for |
|---|---|---|
| `interop` | `anndata`, `pyliftover` | `Loci.from_anndata`, `Loci.liftover` |
| `all` | `interop` | every optional feature |
| `test` | `pytest`, `anndata`, `pyliftover`, `bioframe`, `pyranges`, `pybedtools`, `duckdb`, `seaborn`, `plotly`, `altair`, `pysam` | running the test suite |

```bash
pip install "genomeblocks[interop]"
```

Motif scanning in `genomeblocks.motifs` runs on MOODS, which no extra installs. Install it with `pip install MOODS-python` before the first scan; it is imported when a scan runs.

## From a clone

An editable install with the `test` extra is the development environment.

```bash
git clone https://github.com/birkiy/genomeblocks.git
cd genomeblocks
pip install -e ".[test]"
```

The repository's `environment.yml` builds the same environment from conda-forge and bioconda, for those who prefer conda. It installs the checkout in editable mode through pip.

```bash
conda env create -f environment.yml      # or: mamba env create -f environment.yml
conda activate genomeblocks
```

## Bioconda

A Bioconda recipe is ready in `conda-recipe/`. It has not been submitted yet, so genomeblocks has no conda package for now. Inside a conda environment, install it with pip.

---

## Verifying the install

```python
import genomeblocks as gb
gb.__version__
# -> '3.0.0'
```

A no-data smoke test:

```python
from genomeblocks import Loci

loci = Loci.from_records([("chr1", 100, 500), ("chr1", 300, 700)])
print(loci)                  # -> Loci(n=2, chroms=1)
print(loci.merge())          # -> Loci(n=1, chroms=1, sorted)
print(loci.slop(100))        # -> Loci(n=2, chroms=1)
print(loci.merge().to_pandas())
#   chrom  start  end strand
# 0  chr1    100  700      .
```

The required libraries import at the required versions.

```python
import numpy, pandas, pyarrow, narwhals, scipy, polars, pybigtools, h5py
from importlib.metadata import version
{m: version(m) for m in ("numpy", "pandas", "pyarrow", "narwhals", "scipy", "polars", "pybigtools", "h5py")}
# -> {'numpy': '2.3.4', 'pandas': '2.3.3', 'pyarrow': '21.0.0', 'narwhals': '2.10.2',
#     'scipy': '1.16.3', 'polars': '1.44.2', 'pybigtools': '0.3.0', 'h5py': '3.15.1'}   on the machine these docs were checked on
```

The public surface is the set of names on the package. The modules (`genomeblocks.interop`, `genomeblocks.backends`, …) are imported by name.

```python
gb.__all__
# -> ['Assembly', 'Block', 'Chain', 'Contacts', 'Genes', 'Loci', 'Locus', 'Pairs', 'Signal', 'Table', 'Variants', 'read_fasta']
```

---

## Running the tests

The suite is synthetic. It writes tiny BED, GTF, BEDPE, bigWig, cooler and FASTA files and needs no download. From a clone, install the `test` extra and run pytest. The whole suite takes about a minute.

```bash
pip install -e ".[test]"
pytest
```

See `tests/README.md` for what each test file covers.

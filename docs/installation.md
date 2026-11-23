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

## Requirements

`genomeblocks` needs Python 3.10 or newer; it is tested on 3.10, 3.12 and 3.13. Each family of operations runs on one library, and every one of them is a requirement:

| Family | Library | Requirement |
|---|---|---|
| intervals: overlap, nearest, merge, lookups | genomeblocks' numpy kernels | built in |
| bigWig reading and writing | [pybigtools](https://github.com/jackh726/bigtools) | `pybigtools>=0.3.0` |
| motif scanning | [lightmotif](https://github.com/althonos/lightmotif) | `lightmotif>=0.10.1` |
| FASTA | genomeblocks' indexed (`.fai`) and in-memory readers | built in |
| text files: BED, BEDPE, GTF / GFF3, pairs, quantification tables | [polars](https://pola.rs/) | `polars>=1.44` |
| graph algorithms on an `Architecture` | [graph-tool](https://graph-tool.skewed.de/) | from conda-forge (no pip distribution) |
| `.cool` / `.mcool` contact matrices | [cooler](https://github.com/open2c/cooler) | `cooler` |
| frames and the table protocols | pandas, [pyarrow](https://arrow.apache.org/), [narwhals](https://github.com/narwhals-dev/narwhals) | `pandas>=2.0`, `pyarrow`, `narwhals>=1.0` |
| arrays, statistics, figures, progress bars | numpy, scipy, matplotlib, tqdm | `numpy`, `scipy`, `matplotlib`, `tqdm` |

The version floors carry upstream fixes: pybigtools 0.3.0 has the `fillna` interface and native binned sums, and lightmotif 0.10.1 fixes three scanner panics on ordinary input. Heavy modules are imported when they are first used, so `import genomeblocks` stays light. See the [Credits page]({{ '/credits/' | relative_url }}) for the citation of every library.

The test suite runs against the newest release of every library each week. As of November 2026 that includes pandas 3 and polars 2: text columns of the frames genomeblocks returns have pandas' own text type, `object` on pandas 2 and `str` on pandas 3. A complete conda environment exists up to Python 3.12 (Bioconda's `cooler` has no build for 3.13 yet); on Python 3.13 install graph-tool with conda and the rest with pip. Python 3.14 has to wait for wheels of pybigtools and lightmotif.

---

## A complete install: conda for graph-tool, pip for the rest

graph-tool is a compiled C++ library with no pip distribution; it comes from conda-forge (Linux and macOS, no Windows build). lightmotif is on PyPI only. A complete install is therefore a conda environment that holds graph-tool, with pip on top:

```bash
conda create -n genomeblocks -c conda-forge python=3.12 graph-tool    # or mamba / micromamba
conda activate genomeblocks
pip install genomeblocks
```

pip installs every other requirement, lightmotif included.

## pip alone

```bash
pip install genomeblocks
```

This installs every requirement except graph-tool. Everything works except the graph methods of `Architecture` (`graph`, `components`, `pagerank`, and the `"spring"` layout of `draw` / `draw_tables`), which import graph-tool and raise `ImportError` without it. `conda install -c conda-forge graph-tool` adds it to an environment that conda manages.

## Extras

| Extra | Adds | Use it for |
|---|---|---|
| `bam` | `pysam` | the `genomeblocks.bam` module (`coverage`, `pileup_counts`, `reference_seq`, `bam_to_bigwig`) and BAM tracks in `gb.browser` |
| `viz` | `logomaker` | motif logos (`genomeblocks.motifs_draw`) |
| `interop` | `anndata`, `xarray`, `pyliftover` | `Loci.from_anndata`, `Expression.from_anndata`, `interop.cube_to_anndata`; `interop.cube_to_xarray`; `Loci.liftover` |
| `all` | `bam` + `viz` + `interop` | every optional feature |
| `test` | `pytest`, the libraries above, and `bioframe`, `pyranges`, `pybedtools`, `duckdb`, `seaborn`, `plotly`, `altair` | running the test suite |

```bash
pip install "genomeblocks[all]"
pip install "genomeblocks[bam,viz]"     # pick the ones you need
```

## From a clone: the development environment

The repository's `environment.yml` builds the whole environment in one step: the requirements and the optional libraries from conda-forge and bioconda, then lightmotif and an editable install of the checkout through pip.

```bash
git clone https://github.com/birkiy/genomeblocks.git
cd genomeblocks
conda env create -f environment.yml      # or: mamba env create -f environment.yml
conda activate genomeblocks
```

## Bioconda

A Bioconda recipe is ready in `conda-recipe/`, but it cannot be merged yet. Bioconda builds only from conda channels, and lightmotif, the motif engine, has no conda package on conda-forge or Bioconda. Until it has one, install with conda and pip as above.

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

The engines import, at the required versions:

```python
import graph_tool, lightmotif, pybigtools, polars, cooler
from importlib.metadata import version
{m: version(m) for m in ("pybigtools", "lightmotif", "polars", "cooler")}
# -> {'pybigtools': '0.3.0', 'lightmotif': '0.10.1', 'polars': '1.44.2', 'cooler': '0.10.4'}   on the machine these docs were checked on
```

The public surface is the set of names on the package. The modules (`genomeblocks.signal`, `genomeblocks.motifs`, `genomeblocks.stats`, `genomeblocks.bam`, …) are imported by name:

```python
gb.__all__
# -> ['Architecture', 'Atlas', 'Contacts', 'Expression', 'Genes', 'Genome', 'Loci', 'Locus', 'Pairs', 'View',
#     'browser', 'fithichip', 'hiccups', 'igv_html', 'load_motifs', 'maps', 'mustache', 'read_fasta']
```

---

## Running the tests

The suite is synthetic: it writes tiny BED, GTF, bigWig, FASTA, motif and cooler files and needs no download. It needs graph-tool, so run it in the conda environment of `environment.yml`:

```bash
conda env create -f environment.yml && conda activate genomeblocks
pytest
```

See `tests/README.md` for what each test file covers.

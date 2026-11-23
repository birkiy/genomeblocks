# Conda packaging (Bioconda)

`genomeblocks/meta.yaml` is the Bioconda recipe of version 3 (`noarch: python`), and
`genomeblocks/run_test.py` is its smoke test. Bioconda is the right channel:
the bioinformatics dependencies (`cooler`, `pybigtools`) live there, everything
else on conda-forge.

## Dependencies (checked 2026-11-23)

| run dependency | channel |
| --- | --- |
| numpy, pandas >=2, pyarrow, narwhals, scipy, matplotlib-base, tqdm, polars | conda-forge |
| graph-tool (graph algorithms on an `Architecture`) | conda-forge |
| cooler, pybigtools >=0.3.0 | bioconda |
| **lightmotif >=0.10.1** (motif scanning) | **PyPI only** |

**lightmotif blocks the submission.** Version 3 has one engine per family, and the
motif engine is lightmotif, which has no conda package on conda-forge or
Bioconda (checked 2026-11-23). Bioconda builds only from conda channels, so the
recipe cannot be merged there until lightmotif is packaged for conda (it is a
Rust extension built with maturin; its wheels on PyPI cover Linux and macOS).
Until then a complete install is a conda environment for the conda-only
libraries plus pip for lightmotif and genomeblocks itself, which is what
`environment.yml` at the top of the repository does.

Optional libraries users can add from conda: `pysam` (BAM pileups),
`logomaker` (motif logos), `anndata`, `xarray`, `pyliftover`.

## Verifying locally

```bash
conda-recipe/build-local.sh /path/to/output     # needs conda-build on PATH
```

builds the recipe from this checkout (the release recipe with its source
pointed here) using only `conda-forge` and `bioconda`, the way Bioconda's CI
will. It can pass only once lightmotif resolves from those channels. The
package test imports genomeblocks, runs interval set algebra, scans a planted
motif with a score and with a p-value cutoff, and builds a small contact graph.

## From a release to Bioconda

1. **Release on PyPI**: push the version tag and
   `.github/workflows/publish.yml` builds, checks and uploads the sdist and
   wheel through PyPI trusted publishing (the project on PyPI trusts this
   repository's `publish.yml` in the `pypi` environment; no token anywhere):
   ```bash
   git tag v3.0.0 && git push origin v3.0.0
   ```
   The tag must name the version in `pyproject.toml`. By hand, for comparison:
   `python -m build && twine upload dist/*`.
2. **Fill the sha256** of the sdist in `genomeblocks/meta.yaml` (the `sha256`
   variable at its top):
   ```bash
   curl -sL https://pypi.org/packages/source/g/genomeblocks/genomeblocks-3.0.0.tar.gz | sha256sum
   ```
3. **Submit**: fork [bioconda-recipes](https://github.com/bioconda/bioconda-recipes),
   copy `genomeblocks/` (meta.yaml and run_test.py) to `recipes/genomeblocks/`,
   open a pull request. Bioconda's CI lints, builds and tests it; a Bioconda
   member reviews and merges. After that, BiocondaBot opens the version-bump
   pull requests itself whenever a new release lands on PyPI.
4. **Install**:
   ```bash
   conda install -c conda-forge -c bioconda genomeblocks     # or mamba / micromamba
   ```

## pip, for comparison

`pip install genomeblocks` installs every requirement except graph-tool, which
has no pip distribution: `Architecture`'s graph methods (`graph`, `components`,
`pagerank`, `draw`) need it from conda-forge
(`conda install -c conda-forge graph-tool`). Everything else works after a
plain pip install.

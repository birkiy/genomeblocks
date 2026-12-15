# Conda packaging (Bioconda)

`genomeblocks/meta.yaml` is the Bioconda recipe of version 3 (`noarch: python`), and
`genomeblocks/run_test.py` is its smoke test. Bioconda is the right channel:
the bioinformatics dependency `pybigtools` lives there, everything else on
conda-forge.

## Dependencies

| run dependency | channel |
| --- | --- |
| numpy, pandas >=2, pyarrow, narwhals, scipy >=1.13, polars, h5py >=3 | conda-forge |
| pybigtools >=0.3.0 | bioconda |

Every run dependency has a conda package, so nothing blocks the submission.
Version 3 dropped lightmotif, which is on PyPI only and blocked the earlier
recipe, along with graph-tool, cooler, matplotlib and tqdm. Contact matrices
are read with h5py.

Optional libraries users can add from conda are `anndata` and `pyliftover`.

## Verifying locally

```bash
conda-recipe/build-local.sh /path/to/output     # needs conda-build on PATH
```

builds the recipe from this checkout (the release recipe with its source
pointed here) using only `conda-forge` and `bioconda`, the way Bioconda's CI
will. The package test imports genomeblocks, runs interval set algebra, builds
a small `Genome` and runs three chains over it.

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

`pip install genomeblocks` installs every requirement. Nothing needs conda.

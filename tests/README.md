# Tests

Fast, synthetic tests for genomeblocks 3. They need no downloaded genome,
annotation or bigWig. Every fixture is a tiny file written into a temporary
directory (BED, GTF, GFF3, genePred, BEDPE, bedGraph, VCF, bigWig and FASTA)
or a small in-memory table. The shared ones are in
[`conftest.py`](conftest.py). Expected values come from brute-force oracles
written in the tests or from cases worked out by hand, never from the
implementation under test.

## Running

Install the package from the checkout with the `test` extra, then run pytest
from the repository root. The whole suite takes about a minute.

```bash
pip install -e ".[test]"
pytest                                    # from the repository root
pytest tests/test_loci_intervals.py       # one file
pytest -k vcf                             # tests whose name matches
```

The `test` extra installs pytest and the other libraries the tests use. They
are anndata, pyliftover, bioframe, pyranges, pybedtools, duckdb, seaborn,
plotly, altair and pysam. Run the full suite with all of them installed,
because a test skips when its library is missing. The repository's
`environment.yml` builds the same environment with conda.

## Coverage

| file | what |
| --- | --- |
| `conftest.py` | the shared fixtures: a BED, a GTF, a BEDPE, chromosome sizes, two bigWigs and a FASTA, plus small in-memory tables |
| `test_api.py` | the public surface: every name of `gb.__all__` resolves, removed names and modules stay gone, and `import genomeblocks` stays light |
| `test_props.py` | `Props`, the read-only column dict, and the `freeze` helper |
| `test_assembly.py` | `Assembly`: codes, natural rank, sizes, naming-style verdicts |
| `test_locus.py` | `Locus`: fields, ordering, hashing, parsing, units and validation |
| `test_intervals.py` | the interval kernels (`genomeblocks._intervals`) against brute force |
| `test_loci_intervals.py` | the interval side of `Loci`: set algebra, overlaps, nearest, merge, coverage, subtract, complement, the naming check |
| `test_loci_tables.py` | the table side of `Loci`: constructors, readers, one interval per row, read-only state, exports and protocols |
| `test_readers.py` | `Loci.read` on bedGraph and VCF files: one base per VCF record, INFO keys typed by the header, gzip, the float column `value`, and both read as `Genome` blocks. `keep=` as a mapping renames the kept columns in every reader that takes it |
| `test_columnar.py` | the table contract every container keeps; seaborn, plotly and altair take a `Loci`; no hidden global state |
| `test_genes.py` | `Genes` and `GeneView`: GTF / GFF3 / genePred tables, records over distinct intervals, annotation, nearest genes, promoters, isoform selection, save / load |
| `test_pairs.py` | `Pairs`: anchors held once, constructors, filters, overlaps, exports, save / load |
| `test_bedpe.py` | `Pairs` from BEDPE files: columns, header lines, frame round trips, filters and overlaps |
| `test_bigwig_handle.py` | `PyBigToolsHandle` and `open_bigwig`: values and binned statistics under the bin rule, against the fixture records, and `stats_windows` equal to `stats_array` of every window bit for bit, in one process or several |
| `test_fasta_sources.py` | `open_fasta`, `IndexedSource`, `MemorySource` and `read_fasta` against a plain-string parse of the fixture FASTA |
| `test_genome.py` | `Genome`: blocks, how two blocks meet, gene records and their promoters, and the operators `&`, `-` and `@` with their methods, checked against joins written out by hand. A join as the table of its pairs, `count`, `sum` and `top`, a chain as a table and as a value, `collect` for the routes, tables that are not blocks, and `overwrite=` for replacing a column. `measure` and `profile` on a bigWig: the same bits for every `workers`, the window `r=`, `-` strand rows read 5' to 3', `missing=` for several files, and `verbose=False`. A genome of every kind of block pickles and answers the same |
| `test_genome_matrix.py` | a join as a matrix: `a @ genome.loops.w @ b`, `matrix()` with and without a weight, `sum(1)` and `sum(0)`, each loop counted once per pair of rows, against a matrix worked out by hand and a product written loop by loop: a short loop under two wide rows, a loop whose two ends are one interval, a block with itself, a loop listed both ways, and the same bits on every call and in `sum()` and the row sums of `matrix()` |
| `test_contacts.py` | contact matrices in a `Genome`: the cooler reader and writer against a dense numpy matrix and against the cooler library, `measure` on joined pairs of rows and on a pairs block, the columns of the joined pairs and `where` on them, the anchor window `r=`, `edges` / `matrix`, `relate` refusing a relation that holds columns, and the functions of `genomeblocks.contacts` |
| `test_functional.py` | end to end: files become blocks, and questions are expressions over them |
| `test_docs.py` | the code blocks of the README, the landing page, the quickstart, the concepts page and the Genome guide run, and the concept reads the same in the README, the landing page and the package docstring |

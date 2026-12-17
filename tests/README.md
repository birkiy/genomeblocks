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
| `test_readers.py` | `Loci.read` on bedGraph and VCF files: one base per VCF record, INFO keys typed by the header, gzip, the float column `value`, and `where` on what was read. `keep=` as a mapping renames the kept columns in every reader that takes it |
| `test_columnar.py` | the table contract every container keeps; seaborn, plotly and altair take a `Loci`; no hidden global state |
| `test_genes.py` | `Genes` and `GeneView`: GTF / GFF3 / genePred tables, records over distinct intervals, annotation, nearest genes, promoters, isoform selection, save / load |
| `test_pairs.py` | `Pairs`: anchors held once, constructors, filters, overlaps, exports, save / load |
| `test_bedpe.py` | `Pairs` from BEDPE files: columns, header lines, frame round trips, filters and overlaps |
| `test_bigwig_handle.py` | `PyBigToolsHandle` and `open_bigwig`: values and binned statistics under the bin rule, against the fixture records, and `stats_windows` equal to `stats_array` of every window bit for bit, in one process or several |
| `test_fasta_sources.py` | `open_fasta`, `IndexedSource`, `MemorySource` and `read_fasta` against a plain-string parse of the fixture FASTA |
| `test_joins.py` | joins between objects and set algebra through them, checked against joins written out by hand: overlap, loops and the positions records stand at, `&` and `-` through loops, a join as the table of its pairs, `collect` for the routes, `where` on the joined pairs or on the rows, `count`, `sum`, `max`, `min` and `mean`, `Pairs.resize`, gene records at their promoters, names in backticks. `measure` and `profile` on a bigWig: the same bits for every `workers`, the window `r=`, `-` strand rows read 5' to 3', `missing=` for several files, warnings that point at the call, and `verbose=False` |
| `test_join_array.py` | a join as a matrix: `a @ loops.w @ b`, `array()` with and without a weight, `sum(1)` and `sum(0)`, each loop counted once per pair of rows, against a matrix worked out by hand and a product written loop by loop: a short loop under two wide rows, a loop whose two ends are one interval, a table with itself, a loop listed both ways, and the same bits on every call and in `sum()` and the row sums of `array()` |
| `test_join_weight.py` | the weight of a join from a column of records, `a @ calls.dosage`, and per-patient matrices `(cre @ calls).array() @ M`, against the pivot of the routes |
| `test_block.py` | records of one's own: `gb.Block` at a Loci or at position columns, a subclass whose subsets keep their class, `+` of two blocks of one kind, records meeting other objects where they stand, `gb.Table` |
| `test_bare.py` | every kind of object combined with every other: set algebra, joins, columns of a join, `where`, `measure` and `profile`, `sample`, `shuffle`, `attach`, `top`, `indicator`, `Pairs.link`, against brute force |
| `test_contacts.py` | contact matrices: the cooler reader and writer against a dense numpy matrix and against the cooler library, `measure` on loops and on joins, the columns of the joined pairs and `where` on them, resized anchors, a join as an array, and the functions of `genomeblocks.contacts` |
| `test_functional.py` | end to end: files become objects, and questions are expressions over them |
| `test_docs.py` | the code blocks of the README and the documentation pages run, and the concept reads the same in the README, the landing page and the package docstring |

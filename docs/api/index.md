---
title: API Reference
layout: default
nav_order: 6
has_children: true
permalink: /api/
---

# API Reference

Signatures and short descriptions for every public name, grouped by module. The names used day to day are one import away.

```python
import genomeblocks as gb
```

| Top-level name | What it is | Page |
|---|---|---|
| `gb.Chain` | A join, what `a @ b` returns: joined pairs of rows that reduce to arrays and become sparse arrays. | [chain]({{ '/api/chain/' | relative_url }}) |
| `gb.Block` | Records of your own: a table of records and the positions they stand at. | [records]({{ '/api/records/' | relative_url }}#block) |
| `gb.Variants`, `gb.Table` | The alleles of a VCF as a `gb.Block` of records (`gb.Variants.read`), and records with no position (`gb.Table.read`). | [records]({{ '/api/records/' | relative_url }}#variants), [records]({{ '/api/records/' | relative_url }}#table) |
| `gb.Signal`, `gb.Contacts` | Files that stay on disk until they are measured: a value per base (`gb.Signal.read`) and a value per pair of positions (`gb.Contacts.read`), each with the options it is read with. | [handles]({{ '/api/handles/' | relative_url }}) |
| `gb.Loci`, `gb.Locus` | Positions on the genome as a table, and one position. | [loci]({{ '/api/loci/' | relative_url }}), [locus]({{ '/api/locus/' | relative_url }}) |
| `gb.Pairs` | Two positions per row, as pairs of rows of one anchor table. | [bedpe]({{ '/api/bedpe/' | relative_url }}) |
| `gb.Genes` | Gene, transcript and feature records that point to interval tables. | [genes]({{ '/api/genes/' | relative_url }}) |
| `gb.Assembly` | Chromosome names, integer codes and sizes. | [loci]({{ '/api/loci/' | relative_url }}) |
| `gb.read_fasta` | A FASTA as `{chrom: sequence}`. | [backends]({{ '/api/backends/' | relative_url }}) |

These are the names of `gb.__all__`. Names are imported on first use, so `import genomeblocks` stays light.

## Modules

| Module | Public names | Page |
|---|---|---|
| `genomeblocks.chain` | `Chain` | [chain]({{ '/api/chain/' | relative_url }}) |
| `genomeblocks.handles` | `Signal`, `Contacts`, `as_handle`, `read_signal`, `read_contacts` | [handles]({{ '/api/handles/' | relative_url }}) |
| `genomeblocks.records` | `Block`, `Variants`, `Table` | [records]({{ '/api/records/' | relative_url }}) |
| `genomeblocks.contacts` | `observed_over_expected`, `rank_cutoff` | [contacts]({{ '/api/contacts/' | relative_url }}) |
| `genomeblocks.motifs` (`gb.motifs`) | `read_motifs`, `scan`, `summary`, `compare`, `Motifs`, `Hits`; also `Loci.scan`. Needs MOODS. | [motifs]({{ '/api/motifs/' | relative_url }}) |
| `genomeblocks.enrich` (`gb.enrich`) | `Collection`, `enrich`, `GENOME_SIZE`; also `Loci.enrich` | [enrich]({{ '/api/enrich/' | relative_url }}) |
| `genomeblocks.features` (`gb.features`) | `features`, `compare` | [features]({{ '/api/features/' | relative_url }}) |
| `genomeblocks.norm` (`gb.norm`) | `tmm_factors`, `cpm`, `tmm` | [norm]({{ '/api/norm/' | relative_url }}) |
| `genomeblocks.loci` | `Loci`, `LocusView`, `STRANDS` | [loci]({{ '/api/loci/' | relative_url }}) |
| `genomeblocks.locus` | `Locus`, `parse_region` | [locus]({{ '/api/locus/' | relative_url }}) |
| `genomeblocks.bedpe` | `Pairs` | [bedpe]({{ '/api/bedpe/' | relative_url }}) |
| `genomeblocks.genes` | `Genes`, `GeneView`, `tss_base`, `LABELS`, `KINDS` | [genes]({{ '/api/genes/' | relative_url }}) |
| `genomeblocks.assembly` | `Assembly`, `read_sizes` | [loci]({{ '/api/loci/' | relative_url }}), [Concepts]({{ '/concepts/' | relative_url }}) |
| `genomeblocks.interop` | `frame`, `loci_from_frame`, `loci_from_pyranges`, `loci_from_bedtool`, `loci_from_anndata`, `loci_to_pandas`, `loci_to_arrow`, `sequences`, `gc`, `windows`, `revcomp`, `write_fasta`, `liftover` | [interop]({{ '/api/interop/' | relative_url }}) |
| `genomeblocks.backends.tables` | `read_columns`, `read_vcf`, `read_vcf_records`, `vcf_samples`, `sniff`, `first_fields` | [backends]({{ '/api/backends/' | relative_url }}) |
| `genomeblocks.backends.bigwig` | `open_bigwig`, `PyBigToolsHandle` | [backends]({{ '/api/backends/' | relative_url }}) |
| `genomeblocks.backends.cooler` | `open_cooler`, `CoolerHandle`, `write_cool`, `is_cooler` | [backends]({{ '/api/backends/' | relative_url }}) |
| `genomeblocks.backends.readpairs` | `open_read_pairs`, `ReadPairsHandle`, `is_read_pairs` | [backends]({{ '/api/backends/' | relative_url }}) |
| `genomeblocks.backends.fasta` | `read_fasta`, `open_fasta`, `IndexedSource`, `MemorySource` | [backends]({{ '/api/backends/' | relative_url }}) |

## Conventions

- **Coordinates** are 0-based and half-open in every table. A GTF start becomes `start - 1` while parsing, and a VCF record at POS becomes `[POS - 1, POS)`. A start site is the one base `[t, t + 1)` with `t = start` on `+` and `t = end - 1` on `-`. See [Concepts]({{ '/concepts/' | relative_url }}).
- **The row number is the key.** A column, a joined pair and the position of a record all name an interval by its row.
- **Objects carry their assembly.** Each object knows its `Assembly`. An operation between two objects whose assemblies carry different names (`hg19` and `hg38`) raises `ValueError`. Datasets are held in variables or plain dicts, as `{"lncap": gb.Loci.read(...), "pc3": gb.Loci.read(...)}`.
- **Nothing is stored by a computation.** `measure`, `profile` and the reductions of a join return new arrays. `L["x"] = values` keeps one as a column.
- **Each interval once.** A `Loci` never holds the same interval twice, so a uid such as `chr1:100-200(+)` names one row. Records that share an interval point to its row.
- **Inputs are objects.** An argument that takes intervals takes a `Loci`, loops are a `Pairs` and genes are a `Genes`. One region is a string such as `"chr1:1,000-2,000"` or a `Locus`. A `(chrom, start, end)` tuple raises `TypeError`. File paths are `str` or `os.PathLike`.
- **The naming check.** Where two sets of chromosome names meet, another naming style (`chr1` against `1`) raises `ValueError` naming `Loci.rename_chroms`. Rows on names the other side lacks give one `UserWarning` with their count.
- **Read-only arrays.** Every array a table holds is read-only. Replace a column with `L["x"] = arr`. Arrays that a call returns are new and writable.
- **Outputs.** Every table has `shape`, `columns`, `head()`, `tail()`, `describe()`, `to_pandas()`, `to_polars()`, `to_arrow()`, `_repr_html_()` and the Arrow C stream, dataframe interchange and narwhals protocols. polars, pyarrow, DuckDB, seaborn, plotly and altair take a table as it is. A join is a table of its joined pairs too. It has all of these but `describe()`, and `collect()` gives its routes.
- **Contacts are read where they are used.** A `.cool` or `.mcool` file is read onto the loops of a `Pairs` or the joined pairs of a join by `measure`. A pixel is the bin of one row's midpoint against the bin of the other's, at one resolution. A `.pairs` or `.allValidPairs` file is read the same way, and its value is the number of read pairs between the two rows, counted at base-pair resolution. See [Handles]({{ '/api/handles/' | relative_url }}).
- **One engine per family.** No call takes an engine argument. There is no global `Assembly` and no global setting. See [Backends]({{ '/backends/' | relative_url }}).
- **Signatures** on these pages are copied from the source. Keyword-only arguments follow the `*`.

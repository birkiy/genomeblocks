---
title: genome
parent: API Reference
layout: default
nav_order: 1
---

# `genomeblocks.genome`
{: .no_toc }

A `Genome` holds named blocks on one assembly: the datasets of a cell type, a sample or a cohort. A block is any dataset that sits on the genome, together with whatever else it holds. A **question** over them is an expression of three operators. `a & b` keeps the rows of `a` that meet a row of `b`, `a - b` keeps the rows of `a` that meet none, and `a @ b` is the pairs of rows that meet. Nothing is joined by name or by coordinate string. How two blocks meet is read from the blocks, and `relate` declares the rest. The [Genome guide]({{ '/guide/genome/' | relative_url }}) works through every member on an example.
{: .fs-5 .fw-300 }

## Table of contents
{: .no_toc .text-delta }

1. TOC
{:toc}

---

## `Genome`
{: .sec-navy }

```python
Genome(name, assembly=None)
```

```python
genome = gb.Genome("LNCaP", assembly="hg19")

genome.add("cre", peaks)                             # a Loci: positions, with any columns
genome.add("snps", sites, key="id")                  # a Loci again, here of single bases
genome.add("genes", annot)                           # a Genes: gene records, and their promoters
genome.add("eqtl", table)                            # a DataFrame: a table, no position of its own
genome.add("loops", hichip)                          # a Pairs: two positions per row
genome.add("h3k27ac", "h3k27ac.bw")                  # a bigWig path (or a list of them): a handle
genome.add("hic", "LNCaP.mcool")                     # a .cool / .mcool path: a handle on a contact matrix
genome.add("hichip", "LNCaP.allValidPairs")          # a .pairs / .allValidPairs path: a handle on read pairs
genome.add("hic5k", gb.Contacts.read("LNCaP.mcool", resolution=5000))  # a handle that states its rule
genome.add("tfbs", "tfbs.bed", keep=["name"])        # any other path is read by its extension

genome.measure(genome.cre, genome.h3k27ac, stat="sum", r=500, name="lncap_ac")       # read once, kept as a name
genome.lncap_ac                                                         # the rows of cre, weighted by the column
genome.measure(genome.cre @ genome.loops @ genome.cre, genome.hic(resolution=5000), name="hic_cf")
genome.hic_cf.sum(1)                                                     # the contacts of each region
v = genome.measure(genome.cre, genome.h3k27ac)                           # an array, one value per row; nothing kept
genome.measured                                                          # how each kept column was made
```

`assembly` is the name of the assembly, as `"hg19"`. A block whose `Assembly` carries another name raises `ValueError`, and so does a set operation between two genomes whose assemblies differ.

### Blocks

Every kind is read the same way, with `.read` on its class.

| Read with | Gives |
|---|---|
| `gb.Loci.read(path)` | intervals |
| `gb.Pairs.read(path)` | pairs of intervals |
| `gb.Genes.read(path)` | gene records, which stand at their promoters |
| `gb.Variants.read(path)` | variant records of samples, the alleles of a VCF |
| `gb.Table.read(path)` | records with no position of their own |
| `gb.Signal.read(path)` | a value per base; the file stays on disk |
| `gb.Contacts.read(path)` | a value per pair of positions; the file stays on disk |
| `gb.Block(data, at=...)` | records of your own, standing at positions |

A plain path given to `genome.add(name, path)` is read by the reader its extension names (a `.vcf` as the sites, with `Loci.read`).

`genome.blocks` says how each block sits on the genome.

| `genome.blocks` says | Stored object | Rows |
|---|---|---|
| `loci` | a `Loci`, of single bases or longer intervals | one per position. A loci block also has the columns `chrom`, `start`, `end`, `strand` and `length` |
| `pairs` | a `Pairs` | one per pair of positions |
| `table` | a `Props` (a `gb.Table` when one was added), a dict of equal-length columns or a DataFrame | one per record, with no position of its own |
| `handle` | a bigWig path or a list of them (averaged), a `.cool` or `.mcool` path with or without a `::group` suffix, or a `.pairs` or `.allValidPairs` path, gzipped or not, or one of these read with its rule as `gb.Signal.read(...)` or `gb.Contacts.read(...)` | none. `genome.measure` reads a bigWig onto a loci block, and a contact matrix or read pairs onto joined pairs of rows or a pairs block. The printed genome says `signal`, `contacts (matrix)` or `contacts (read pairs)` after the kind, then the file and the options its rule states, as `hic  handle  contacts (matrix), LNCaP.mcool, resolution 5,000` |

Every block keeps the columns it came with.

#### `gb.Block(data, at=None, *, rows=None, key=None, place=None)`

A block of your own, as [A block of your own]({{ '/guide/genome/' | relative_url }}#a-block-of-your-own) shows. `genome.add(name, block)` adds `data` as a `table` block whose records stand at the positions `at` gives.

| Argument | Meaning |
|---|---|
| `data` | the records, as a DataFrame, a dict of equal-length columns or a `Props`; kept as a `gb.Table` (`block.data`) |
| `at` | where the records stand. A `Loci`, the name of a loci block of the genome or the block itself, or the names of the `chrom`, `start` and `end` columns of `data` (and a strand column). Position columns are read when the block is made: `block.at` becomes the `Loci` of the distinct positions, in the order met, and `block.rows` the row of each record's position. Without `at` the block is `data` as it is |
| `rows` | the row of `at` each record stands at, as a column of `data` or an integer array, with `-1` for none. Without it each record stands at the row with its own number |
| `key` | the column that `genome[name][value]` looks up. `genome.add(..., key=)` takes its place |
| `place` | the name of the loci block the positions are added as. The default is `<name>_loci`. A `Loci` that is a block of the genome already keeps its name |

The relation between the records and their positions is named `position`. `TypeError` is raised for `at` that is a `Pairs`, for `rows` or `place` without `at`, and for `data` that already sits on the genome. `ValueError` is raised for row numbers out of range, for lengths that differ without `rows`, and for a name in `at` that is not a loci block.

An object whose class has a `__genomeblock__()` method is added as what the method returns, a `gb.Block`, a `Loci`, a `Pairs` or a table. `Genes.__genomeblock__()` returns the gene records standing at one promoter each.

A block is a table of its records, and meets the other objects without a genome where its records stand:

| Name | Signature | One line |
|---|---|---|
| `len(b)`, `b.columns`, `b.shape` | | The records and the columns of `data`. |
| `b["col"]`, `b["col"] = values` | | A column (numpy), or a column added or replaced with one value per record. The columns that place the records (`rows=` and the position columns of `at=`) raise `KeyError`. |
| `take`, `head`, `tail`, `b[mask]` | `take(idx) -> Block` | The records chosen (int array, bool mask, slice or list), as a block of the same class (`Variants`, `Hits`) at the same positions. |
| `where` | `where(expr=None, **equals) -> Block` | The records for which an expression over the columns holds, or a boolean mask; `column=value` keywords test equality, a list or array value means "is in". |
| `sample`, `top`, `attach`, `indicator` | | As on a [`Loci`]({{ '/api/loci/' | relative_url }}#without-a-genome): `n` records at random, the `n` with the highest of a number column, the columns of another table matched on a key column, and the records grouped by a column as a `csr_array`: `(cre @ calls).array() @ M` is elements x samples. |
| `to_pandas`, `to_polars`, `to_arrow` | | The table of records. |
| `&`, `-` | `b & x`, `b - x` | The records whose position meets `x` (`&`), or meets nothing of it (`-`); `x` takes the kinds [`Loci & x`]({{ '/api/loci/' | relative_url }}#set-operators) takes. A record that stands nowhere meets nothing. |
| `@` | `b @ x`, `x @ b` | A join of the records, at their positions, as `Loci @ x`. |
| `b.dosage` | | A number column as an attribute: the records with that column as the weight of the join they stand in, `cre @ calls.dosage`, whose `array()`, `sum()` and `@ values` read it. |
| `measure`, `profile` | `measure(handle, **options)`, `profile(handle, *, bins, **options) -> ndarray` | The signal at the position of every record, each distinct position read once and its value given to every record there; NaN for a record that stands nowhere. Options as `Loci.measure` and `Loci.profile`. |

```python
import pandas as pd
cre, genes = gb.Loci.read("peaks.bed", keep=True), gb.Genes.read("genes.gtf")      # the files of the Loci and Genes pages
calls = gb.Block(pd.DataFrame({"sample": ["P1", "P2", "P1", "P3"], "chrom": ["chr1", "chr1", "chr1", "chr2"],
                               "start": [950, 950, 4999, 550], "end": [951, 951, 5000, 551], "dosage": [1, 2, 1, 1]}),
                 at=("chrom", "start", "end"), key="sample")
calls, calls.at.to_records(), calls.rows
# -> (Block(4 records, at=Loci[3], key='sample', columns=[sample, chrom, start, end, dosage]), [('chr1', 950, 951, '.'), ('chr1', 4999, 5000, '.'), ('chr2', 550, 551, '.')], array([0, 0, 1, 2]))

(calls & genes)["sample"].tolist(), (cre & calls)["name"].tolist(), calls.where("dosage > 1")["sample"].tolist()
# -> (['P1', 'P2'], ['p1', 'p3', 'p6'], ['P2'])
M, samples = calls.indicator("sample")
((cre @ calls.dosage).array() @ M).toarray()[:3], samples          # dosage per element and sample
# -> (array([[1., 2., 0.],
#           [0., 0., 0.],
#           [1., 0., 0.]]), array(['P1', 'P2', 'P3'], dtype=object))
```

#### `gb.Table(data)` and `gb.Table.read(path, **options)`

Records with no position of their own, as an expression table or a sample sheet: a dict of read-only numpy columns, the table a `table` block holds. `data` is a dict of equal-length columns, a DataFrame or another table. Columns of different lengths raise `ValueError`, and other data `TypeError`. `gb.Table.read` reads a `.tsv`, `.txt` or `.csv` file, gzipped or not, as `genome.add(name, path)` reads it: `pandas.read_csv` with a tab as separator (a comma for `.csv`) unless `sep=` says otherwise, with `options` passed to it. Another file raises `ValueError` and names the reader that takes it.

```python
genome.add("expression", gb.Table.read("expression.tsv"), key="gene_name")      # as genome.add("expression", "expression.tsv", key="gene_name")
genome.add("segments", gb.Block(gb.Table.read("segments.tsv"), at=("chrom", "start", "end"), key="sample"))
```

#### `gb.Variants.read(source, *, samples=None, keep=False, fields=None, within=None, genotypes="alt")`
{: #gbvariantsreadsource--samplesnone-keepfalse-fieldsnone-withinnone }

The alleles of a VCF (`.vcf`, `.vcf.gz`, `.vcf.bgz`) as a `gb.Variants`, a `gb.Block` of records, `Variants(records, at=("chrom", "start", "end"), key="sample")`: `at` is the `Loci` of the distinct positions and `rows` the position of each record. There is one record per alternate allele that a sample carries. `Loci.read` reads the sites of a VCF, one row per line at POS, and `Variants.read` reads the alleles. Another file raises `ValueError` and names the reader that takes it. `genome.add("calls", gb.Variants.read(path))` adds the records and their positions as `calls_loci`, as for any `gb.Block`, and the block is a table of its records as above.

`source` is one path, whose sample columns name the records, or a mapping `{sample: path}` of one file per sample, read in its order. Each file of a mapping gives at most one sample column after `samples=`, or none. A file without sample columns (sites only) gives every alternate allele of every line to the sample of its key, and one path without sample columns raises. The files of one mapping all have sample columns or all have none.

`genotypes="missing"` reads the genotypes that hold no called allele instead, every allele `.` (`.`, `./.`, `.|.`; `./1` is called): one record per line and sample, with the columns `sample`, `chrom`, `start`, `end`, `pos` and `ref`, standing at the bases of REF. A missing genotype is not an allele, so it is a block of its own: added as `uncalled` next to the calls, `genome.patients & (genome.uncalled & genome.cre)` is the patients that were not called in a region, which the calls alone cannot tell from the patients called there without a variant. A file without sample columns has no genotype to be missing and raises `ValueError`, and so does another value of `genotypes`. [`vcf_samples(path)`]({{ '/api/backends/' | relative_url }}#vcf_samples) lists the sample columns of a VCF, the rows of a patients table with `key="sample"`.

| Column | dtype | Value |
|---|---|---|
| `sample` | object | the sample column, or the key of the mapping |
| `chrom`, `start`, `end` | object, int64, int64 | the reference bases the allele changes, 0-based with the end excluded (below) |
| `pos` | int64 | POS as the file writes it |
| `ref`, `alt` | object | REF and the one alternate allele, as the file spells them. A line with several alternate alleles is split, so `1/2` gives two records |
| `type` | object | `snv`, `deletion`, `insertion`, `mnv`, `delins` or `symbolic` |
| `dosage` | int8 | the copies of the allele in the genotype: `0/1`, `./1` and haploid `1` give 1, `1/1` gives 2, for any ploidy. Not for sites |
| `phased` | bool | the genotype is written with `\|` only. Not for sites |

Then come the columns that `keep=` and `fields=` ask for. A genotype without the allele gives no record, so homozygous reference and missing genotypes (`./.`, `.`) are not stored, and neither are the alleles `*` and `<NON_REF>`. The records come in file order, and within a line by sample column and then by allele.

Where a record stands. REF and ALT are cut to their shortest form: equal last bases are dropped while both alleles are longer than one base, then equal first bases, each moving the position one base to the right. Upper and lower case compare equal. With the cut alleles `r` and `a` at the 0-based position `q`:

| `type` | Alleles | `start`, `end` | POS 100 |
|---|---|---|---|
| `snv` | one base each | `q`, `q + 1` | `A>T`: 99, 100 |
| `deletion` | `a` is one base and `r` starts with it | the deleted bases, `q + 1`, `q + len(r)` | `ACGT>A`: 100, 103. `CAA>CA`: 100, 101 |
| `insertion` | `r` is one base and `a` starts with it | the base before the inserted ones, `q`, `q + 1` | `A>ACG`: 99, 100 |
| `mnv` | both of one length, longer than one base | `q`, `q + len(r)` | `ACG>TCA`: 99, 102 |
| `delins` | any other pair of plain alleles | `q`, `q + len(r)` | `ACG>TT`: 99, 102 |
| `symbolic` | an allele that is not plain bases (`<DEL>`, a breakend) | POS to `END` when the allele is in angle brackets and INFO holds an integer `END` greater than POS, else the base at POS | `<DEL>` with `END=600`: 100, 600 |

Nothing is left-aligned against a reference sequence and no `mnv` is split, which is `bcftools norm`, run before.

| Argument | Meaning |
|---|---|
| `samples` | the sample columns to read, as a name or a list. All by default. A name that the file lacks raises `ValueError` listing the samples it has |
| `keep` | INFO keys and `id`, `qual`, `filter`, as for `Loci.read`. `True` keeps them all and a mapping renames them |
| `fields` | FORMAT keys, as a name, a list or a mapping that renames them, typed by the `##FORMAT` header. `True` keeps every key the header declares |
| `within` | a `Loci`. Only the records that overlap one of its rows are kept, and the others are dropped as the file is read. Chromosome names in another style than its raise |

A key with one value per alternate allele (`Number=A`) gives the value of the record's allele, and a key with one value per allele (`Number=R`) gives `<name>_ref` and `<name>_alt`, so `fields="AD"` gives `AD_ref` and `AD_alt`. Other keys are typed as `Loci.read` types INFO keys. `ValueError` is raised for a line whose FORMAT does not start with GT, for a file of a mapping with several sample columns, for a mapping that mixes files with and without sample columns, and for two columns of one name. [`read_vcf_records`]({{ '/api/backends/' | relative_url }}#read_vcf_records) does the reading.

#### `genome.add`

```python
genome.add(name, data, *, key=None, promoters=1000, **read)
```

| Argument | Meaning |
|---|---|
| `name` | The block name. A name the genome already has raises `ValueError`, since a block is added once. |
| `data` | A `Loci`, a `Pairs`, a table of columns, a `Genes`, or a handle: a bigWig, `.cool`, `.mcool`, `.pairs` or `.allValidPairs` path, or a `gb.Signal` / `gb.Contacts`. Another path is read first by its extension. `.gtf`, `.gff` and `.gff3` go to `Genes.read`, `.bedpe` to `Pairs.read`, `.tsv`, `.txt` and `.csv` to `pandas.read_csv`, and anything else to `Loci.read`. A `.gz` suffix is looked through. |
| `key` | The column that `genome[name][value]` looks values up in, and the column other tables meet this one by. A name that is not a column raises `ValueError`. |
| `promoters` | For a `Genes` only. The window of each gene's promoter, as a number of bases on each side of the start or `(upstream, downstream)`. `None` adds the gene records alone. |
| `read` | Options of the reader, as in `genome.add("cre", "atac.narrowPeak", keep=["signalValue"])`. With data that is not a path they raise `TypeError`. |

A block name may hold spaces between words, as in `genome.add("H3K27ac ChIP", "h3k27ac.bw")`, and may be a name `Genome` uses itself, as `edges`. Such a block is reached as `genome["H3K27ac ChIP"]`, and `genome.cre` stays the short form for names that are identifiers and not attributes of `Genome`. A name with `.`, a tab or a newline, a space at either end, or any of `` @ > ~ & | ` `` raises `ValueError`, and so do the name `overlap` and a name that starts with `_`. Columns added through the genome (`measure`, `column`, `count`, `sum`) follow the same rule without the symbols: a space is fine, and `.` or `` ` `` raises. In an expression a name with spaces is written in backticks: `` where("`H3K27ac ChIP` > 5") ``, `` where("`HiChIP loops`.score > 3") ``, `` sum("`HiChIP loops`.score * cre.signalValue", name="abc") ``. A path is written as it is: `sum("HiChIP loops.score")`.

A `Genes` gives two blocks. `name` is a table of the gene records, with `gene_name` as the key unless `key` names another column. `promoters`, or `<name>_promoters` for a name other than `"genes"`, is a loci block with one window per gene around the start of its transcript. The transcript is the canonical one when isoforms were selected, else the one with the longest body. A gene record without a transcript uses its own start, and two genes that start at the same base share one window. A block named `promoters` that is already in the genome is used as it is when it holds the key column, and raises `ValueError` when it does not. `add` returns the genome.

| Member | Does |
|---|---|
| `genome[name] = data` | `genome.add(name, data)`. |
| `genome[name]`, `genome.name` | A [`Chain`](#chain) of every row of the block. A handle gives its `gb.Signal` or `gb.Contacts`, named after the block, which has no rows. A kept measurement gives the thing measured, see [Measure](#measure). |
| `name in genome` | Whether the genome has a block or a kept measurement of that name. |
| `genome.data(name)` | The stored object. While it is a block, the table refuses to replace or remove one of its columns in place (`ValueError` naming `genome.column(..., overwrite=True)`). A new column can be added to it, and a copy is free of the genome. A table comes back as a `Props`, and `genome.data(name).to_pandas()` reads it as a DataFrame. |
| `genome.blocks` | `{name: kind}` in the order added. The kind is `loci`, `pairs`, `table` or `handle`. |
| `genome.column(block, name, values, *, overwrite=False)` | Add a column of a block, one value per row. The column is kept in the genome, and the stored object is not changed. `block` may be a relation, `(a, b)` or `(a, b, pairs)`. The column is then a column of the joined pairs, one value per pair, in the order of `genome.edges`. A name the block or the relation already has raises `ValueError`. `overwrite=True` replaces the column. A question written before keeps its rows, which were chosen on the old values, and its table shows the new ones. `genome.measured` records the column as set by hand. |
| `genome.measure(target, handle, *, name=None, stat=None, r=None, missing=None, workers=None, resolution=None, balance=None, share=None, flank=None, min_distance=None, overwrite=False, verbose=True)` | Read a handle and return the values as a new array. `name=` also keeps them, as a name of the genome. See [Measure](#measure). |
| `genome.profile(target, handle, *, bins, name=None, r=None, stat=None, missing=None, workers=None, overwrite=False, verbose=True)` | The signal of every row of a loci block in `bins` bins, as a new array of rows by bins. `name=` also keeps it as a profile of the block. See [Measure](#measure). |
| `genome.measured` | How each column added through the genome was made, as a DataFrame. See [Measure](#measure). |

### Measure

```python
genome.measure(target, handle, *, name=None, stat=None, r=None, missing=None, workers=None, resolution=None, balance=None, share=None, flank=None, min_distance=None, overwrite=False, verbose=True)
genome.profile(target, handle, *, bins, name=None, r=None, stat=None, missing=None, workers=None, overwrite=False, verbose=True)
```

```python
genome.measure(genome.cre, genome.h3k27ac, stat="sum", r=500, name="lncap_ac")
genome.measure(genome.cre @ genome.loops @ genome.cre, genome.hic(resolution=5000), name="hic_cf")
genome.measure(genome.loops, genome.hichip(flank=2500), name="reads")
genome.lncap_ac.where("lncap_ac > 5")              # genome.cre.lncap_ac: the rows of cre with the column as weight
genome.hic_cf.sum(1), genome.hic_cf.array(), genome.hic_cf.top(20), genome.hic_cf.where("loops.hic_cf > 5")
```

`target` is what is measured: a block, `genome.cre` (a block of rows, records or a pairs block), or a join of two blocks, `genome.cre @ genome.loops @ genome.cre` through a pairs block or `genome.cre @ genome.promoters` for two blocks that meet without one. Names and tuples are taken too: `"cre"`, `("cre", "cre", "loops")`, `("cre", "promoters")`. Some rows of one block, `genome.cre.where("chrom == 'chr8'")`, `genome.cre & genome.snps` or a key lookup, are read alone when nothing is kept: the array has one value per row of `chain.rows()`, in that order, and `name=` with them raises `ValueError`, since a kept column has one value per row of the block. A longer route, a join left open (`genome.cre @ genome.loops`), a filtered join (measure the whole relation, then filter with `where`), a join or block with a weight or a computed column, and a chain of another genome raise `ValueError` naming what a target is.

`handle` is a handle of the genome, `genome.h3k27ac`, its name, `"h3k27ac"`, the handle called with options, `genome.hic(resolution=5000)`, or a `gb.Signal` / `gb.Contacts` that is not in the genome. Each option is the value given to `measure`, else the one the handle states, else the default.

`measure` returns a new numpy array: one value per row of a block, per pair of a pairs block, or per pair of rows of a relation in the order of `genome.edges`. That is what `genome.column` takes. Nothing is kept unless a name is given. `name=` keeps the values as a column of the target and makes the name a name of the genome, and the call still returns them. `genome.<name>` and `genome[name]` then give the thing measured, ready to use as it is or in a join:

| Measured on | `genome.<name>` |
|---|---|
| a block with rows | `genome.cre.<name>`: the rows of the block with the column as the weight |
| a pairs block | `genome.loops.<name>` |
| a relation through a pairs block, `(a, b, "loops")` | the join `genome.a @ genome.loops.<name> @ genome.b`, so `.sum(1)`, `.array()`, `.top(n)` and `.where("loops.<name> > 5")` work on it directly |
| a relation of two blocks of their own, `(a, b)` | the join `genome.a @ genome.b`, weighted by the column (its relation is named in `array("overlap.<name>")`) |
| a profile | its array of rows by bins, read-only |

The name is unique in the genome and is checked before any file is read: the name of a block (handles included), of another kept measurement, a column the target already has, a column of the target set by hand, a name `Genome` uses itself (`measure`, `edges`) and a name the rule of block names refuses raise `ValueError`. `overwrite=True` replaces a kept measurement on the same target; on another target it raises and says where the name is kept, and without a name it raises `TypeError`. `genome.add` with the name of a kept measurement raises. `name in genome` is True for it, `genome.blocks` lists blocks only, and the per-block forms work as for any column: `genome.cre.where("lncap_ac > 5")`, `sum("loops.hic_cf")`, `genome.loops.hic_cf`. A column set with `genome.column` is not a name of the genome: it stays a column of its block or relation, and the same name may be set on several.

| Handle | `block` | Result, one value per |
|---|---|---|
| a bigWig (signal) | a loci block | row. `stat` is a statistic of the bigWig handle (`mean`, `min`, `max`, `sum`, `std`, `coverage`, default `mean`) over the bases of the row, or of the window of `r` bases on each side of its midpoint. A row without data in a file gets `missing`. Several files are averaged, NaN left out. |
| a bigWig (signal) | records that stand at positions: gene records at their promoter, the records of a `gb.Block(..., at=)` | record, read through their positions: each record takes the value of its position, so two genes that share a start each get it, and a record that stands at none gets `missing`. A record that stands at several positions (genes added after a `promoters` block of your own that holds a gene twice) raises `ValueError` naming the positions block to measure instead. |
| a contact matrix or read pairs (contacts) | a relation of two blocks with positions, `(a, b, pairs)` for the rows a pairs block joins or `(a, b)` for two blocks that meet without one | pair of rows, between the two rows. Kept, a column of those pairs of rows. |
| a contact matrix or read pairs (contacts) | a pairs block | pair, between its two ends. Kept, a column of that block. |

The value read from a contact matrix is the pixel (bin of one row's midpoint, bin of the other's) of the matrix at `resolution`, as the file stores it, and 0 where no pixel is stored.

A block of records that stand at positions (gene records at their promoter, the records of a `gb.Block(..., at=)`) named in a relation stands for the block of its positions, as it does for signal: `genome.measure(genome.genes @ genome.loops @ genome.cre, genome.hic, name="hic_gc")` is measured on, and kept on, `("promoters", "cre", "loops")`, and `genome.genes @ genome.loops.hic_gc @ genome.cre` reads it. A record that stands at several positions raises `ValueError` naming the relation of the positions to measure.

The value read from read pairs is the number of read pairs between the two rows, counted from the file at base-pair resolution, with no bins. A read pair has two ends of one base each, and position `pos` of the file is the 0-based base `pos - 1`. An end belongs to the row that holds it, else to the nearest row within `flank` bases, else to no row. The distance is how far the row must grow to hold the end, and a tie goes to the left row. Every row of the block competes, also rows in no pair, so rows that overlap raise `ValueError` naming the first two. On one block the count of rows `i` and `j` is the number of read pairs with one end belonging to `i` and the other to `j`, so a read pair counts for at most one pair of rows and a row paired with itself gets 0. For a relation of two blocks an end is placed among the rows of each block apart, and a read pair counts for a pair of rows when one end belongs to its row of `a` and the other to its row of `b`, in either order, and once when both orders hold. The counts are raw. Rows on chromosomes no read lies on get 0. See [`ReadPairsHandle.count`]({{ '/api/backends/' | relative_url }}#readpairshandle) for the layouts read.

| Argument | Handle | Meaning |
|---|---|---|
| `stat` | signal | The statistic, `mean` by default. |
| `name` | all | Keeps the values under that name, a name of the genome. Without it nothing is kept. |
| `r` | signal | Read the window of `r` bases on each side of the row's midpoint, `(start + end) // 2`, in place of the row (`profile` centres a `-` row on `(start + end + 1) // 2`). Two rows that share a midpoint each get the window. The window is not clipped: bases past the end of a chromosome have no data. |
| `missing` | signal | The value of a row without data in a file, NaN unless given. A row on a chromosome the file lacks has no data. Several files are averaged with NaN left out, so the default averages the files with data, and `missing=0` counts a file without data as 0. |
| `workers` | signal | Read in that many processes. The default, `None`, reads in one process below 5,000 rows and otherwise in one process per 1,000 rows, up to the cpus this process may use (its scheduler affinity, and `SLURM_CPUS_PER_TASK` when set) and at most 8. Inside a worker of a `multiprocessing.Pool`, which may not start processes, it reads in that worker. A number given wins. The values are the same, bit for bit, for every number of workers. Calls from several threads that read in processes take turns, one pool of processes at a time. |
| `resolution` | contact matrix | The bin size of the matrix to read. It may be left out for a file with one resolution, and `genome.measured` then gives the one read. An `.mcool` with several raises `ValueError` naming them. |
| `balance` | contact matrix | `True` multiplies the count by the `weight` of the two bins. A string names another column of the bin table, as [`CoolerHandle.pixels`]({{ '/api/backends/' | relative_url }}#coolerhandle) reads it. A bin without a valid weight gives NaN. |
| `share` | contact matrix | `True` divides each pixel equally among the pairs of rows that fall in it, and gives 0 to one whose two rows fall in one bin. |
| `flank` | read pairs | How far, in bases, an end outside every row may lie from the row it belongs to. It has no default: a missing `flank` raises `TypeError` stating the rule. `flank=0` counts inside the rows only. |
| `min_distance` | read pairs | A cis read pair whose ends are fewer than `min_distance` bases apart is left out, as the short-range signal. 1,000 by default; trans read pairs count. |
| `overwrite` | all | `True` replaces the kept measurement of that name on the same target. |
| `verbose` | all | `False` leaves out the warning for rows on chromosomes a file lacks. |

The rows are read grouped by chromosome and in order, and a run of adjacent rows of one width, as `Loci.tile_genome` gives, is read with one binned call. Each value equals [`PyBigToolsHandle.stats_array`]({{ '/api/backends/' | relative_url }}#pybigtoolshandle) over its row.

`stat`, `r`, `missing` and `workers` on a contacts handle raise `TypeError`, and so do `resolution`, `balance` and `share` on read pairs, `flank` and `min_distance` on a contact matrix, the options of either on a signal handle, a relation measured with a signal handle and a loci block measured with a contacts handle. Each message names the options of the handle given. A file whose chromosomes are named in another style raises `ValueError` naming `Loci.rename_chroms`, and so does a bigWig that shares no chromosome with the block. Rows on chromosomes the file lacks get NaN (`missing` for signal; 0 for read pairs, on chromosomes no read lies on), with one `UserWarning` that counts them unless `verbose=False`.

A column kept on a pairs block is a column of its pairs, and in every relation through it, as `(a, b, "loops")`, it is summed per pair of rows over the pairs that join them, each pair once, as a numeric column of the `Pairs` file is: `a @ genome.loops.pixel @ b`, `sum("loops.pixel")`, `where("loops.pixel > 5")`. A relation built before the column was kept takes it too, and a replaced column replaces its sums. A column kept on a relation through a pairs block, `(a, b, "loops")`, is `genome.loops.hic_cf` in a join of `a` and `b`, and in a join of two other blocks through `loops` it raises `ValueError` naming the `genome.measure` call that measures it between them. A name means one thing per pairs block: keeping a measured column on the pairs block under a name a relation through it holds, or on such a relation under a name the pairs block has (`score` included), raises `ValueError` before any file is read, `overwrite=True` included.

#### Handles: `genome.hic(...)`, `gb.Signal.read` and `gb.Contacts.read`

`genome.hic` is the handle of the block `hic`, a `gb.Contacts` (a bigWig gives a `gb.Signal`) that goes by the block name. Its repr says the name, the kind, the file and the options it states. Calling it gives a new handle of the same file and name with the options given laid over its rule: `genome.hic(resolution=5000)`, `genome.hichip(flank=2500, min_distance=5000)`, `genome.h3k27ac(r=500, stat="sum")`. The call takes the options of `read` for its kind, validated the same way; an option of the other kind, or another name, raises `TypeError`. The block keeps its own rule. Handles cannot be changed, and two are equal when their files, name and rule are. A handle has no rows: `len`, `&`, `-`, `@`, `|`, `where`, `[...]` and iteration raise `TypeError` saying it is read onto rows with `genome.measure` or `genome.profile`. A kept measurement records the handle by its block name.

```python
gb.Signal.read(paths, *, stat=None, r=None, missing=None)
gb.Contacts.read(path, *, resolution=None, balance=False, share=False, flank=None, min_distance=None)
```

`read` gives a handle that states how it is measured, once. `paths` is one bigWig path or a list of them. `path` is a `.cool` or `.mcool` path, with or without a `::group` suffix, or a `.pairs` or `.allValidPairs` path, gzipped or not. It opens nothing. `genome.add(name, handle)` adds it as a handle, as a path is added, and a plain path is a handle that states no rule. The same file may be added under two names with two rules, as `genome.add("hic", gb.Contacts.read(path))` and `genome.add("hic_balanced", gb.Contacts.read(path, balance=True))`. Given to `measure` without being added, it goes by its file name.

`measure` and `profile` take each option from the call, else from the handle's rule, else the default: `stat` mean, `r` the whole row, `missing` NaN, `balance` and `share` False, `min_distance` 1,000. `flank` has no default, so read pairs measured with no `flank` in the call or the rule raise `TypeError`. An option of the other kind of file raises `TypeError` naming the options of the file, as in `gb.Contacts.read("x.mcool", flank=100)`, and a path of another kind raises `ValueError` naming what the class takes.

#### `genome.measured`

A DataFrame with one row per column kept through the genome (`measure` and `profile` with `name=`, and `column`), in the order added. A replaced column replaces its row. An empty genome gives an empty frame with the same columns.

| Column | Value |
|---|---|
| `on` | the block, or the relation as `cre -- promoters by loops` |
| `column` | the name of the column |
| `handle` | the handle read, by its block name, or its file name for a `gb.Signal` / `gb.Contacts` that is not in the genome. None for a column set by hand |
| `kind` | `signal`, `contacts (matrix)`, `contacts (read pairs)` or `set by hand` |
| `stat`, `r`, `missing`, `files`, `bins`, `resolution`, `balance`, `share`, `flank`, `min_distance` | the options used, with the defaults filled in. `r` None is the whole row, `files` the number of bigWig files averaged, `bins` 1 for `measure`, `resolution` the one read. None or NaN where an option does not apply |
| `says` | the recipe as one sentence, as `mean of h3k27ac (1 file) over each row`, `pixel of hic at 5,000 between the two rows, raw` or `read pairs of hichip between the two ends of each pair, flank 2,500, cis pairs under 1,000 bases left out, raw` |

`print(genome)` gives the same sentence under each block, and under each relation that holds kept columns, declared or not, one line per column.

`genome.profile` reads a signal handle as `measure` does, in `bins` bins per row: a new float64 array of rows by bins, in the order of the block's rows. The bins split the row, or the window of `r` bases, as `stats_array` splits a window. A row on the `-` strand reads 5' to 3', as the mirror image of a `+` row: with `r` its window is centred on `(start + end + 1) // 2`, and its bin `b` covers the bases `[end - floor(n*(b+1)/bins), end - floor(n*b/bins))` of its window `[start, end)` of `n` bases, so its bin 0 is the window's right end. A `+` row and a `-` row that mirror each other over mirrored signal give the same profile. `measure` reads every row unstranded, so `profile(block, signal, bins=1)[:, 0]` is the array `measure` gives for rows read without `r`, and with `r` for every row not on the `-` strand or with an even `start + end`. It feeds a heatmap (`plt.imshow(p)`) or a mean profile (`np.nanmean(p, axis=0)`). `name=` keeps it as a profile of the block, with its row in `genome.measured` and its line in the printed genome stating the number of bins, and `genome.<name>` and `chain.column(name)` give it, rows by bins. It is not a column of a table (`to_pandas`, `collect` and the printed rows leave it out), and `where`, `sum`, `top` and a weight on it raise `TypeError`.

```python
genome.measure(genome.cre, genome.h3k27ac(r=500), name="h3k27ac_1kb")  # the 1 kb around each midpoint, kept
genome.measure(genome.bins, genome.h3k27ac, workers=16)                 # 5 kb tiles, sixteen processes, an array
p = genome.profile(genome.cre, genome.h3k27ac(r=3000), bins=200)        # rows x 200 bins over 6 kb
```

### How blocks meet

Nothing is declared for these.

| Blocks | Meet by |
|---|---|
| two loci blocks | overlap, rows that share a base |
| two blocks with positions and a pairs block named between them, `a @ genome.loops @ b` | a pair with one end overlapping a row of `a` and the other a row of `b` |
| a table with a `key`, and a table that holds that column | equal values in the column |
| gene records and a block with positions | the promoter of each gene |
| two blocks of records that stand at positions (gene records, the records of a `gb.Block(..., at=)`) | where they stand: overlap of their positions at two loci blocks, the same row at one. A key column or a declared relation between the two still wins |

A relation read from the blocks is built the first time a question needs it, and kept. Two tables that can meet by two key columns raise `ValueError` naming them. Two blocks that do not meet by themselves raise `ValueError` naming the `relate` call to add.

```python
genome.relate(a, b, by=None, *, rows=None, r=None)
```

```python
genome.relate("eqtl", "snps", by="rsid")              # a column both tables hold
genome.relate("eqtl", "snps", by=("variant", "id"))   # a column of each
genome.relate("motifs", "cre", rows="peak")           # a column of row numbers of the other (-1: none)
genome.relate("cre", "promoters", by="loops", r=2500) # a pairs block, with a window
```

| Argument | The rows that meet | Name of the relation |
|---|---|---|
| `by=<column>` | rows with the same value in a column both blocks hold | the column |
| `by=(<column of a>, <column of b>)` | rows whose values in the two columns are equal | `"col_a=col_b"` |
| `rows=<column>` | a column of one block holding row numbers of the other, with `-1` for none | the column |
| `by=<pairs block>` | a row of `a` and a row of `b` joined by a pair, one end meeting each. A row meets an end when it overlaps the end's interval, or with `r` when it overlaps the window of `r` bases on each side of the end's midpoint. `a` and `b` may be the same block | the pairs block |

`a`, `b` and `by` take block names or the blocks themselves (`genome.eqtl`). `by` and `rows` together raise `ValueError`, and so does `r` without a pairs block or one that is not a positive number. Two blocks have one relation of their own and one more for each pairs block, so a second relation of their own raises `ValueError`. A declared relation takes the place of the one read from the blocks. When that one already holds columns set or measured on it, `relate` raises `ValueError` naming them, so declare a relation before columns are added to it. A string with `&`, `>`, `~`, `@` or `|` in place of a block name raises `ValueError`. `relate` returns the genome.

The pairs of rows that a pairs block joins carry three kinds of columns.

| Column | Value |
|---|---|
| each numeric column of the pairs (`score`) | the sum over the pairs that join the two rows, each pair once |
| `n` | the number of those pairs |
| `d` | the distance between the midpoints of the two rows, `inf` when they lie on two chromosomes |

`genome.measure` and `genome.column` add more, on the relation or on the pairs block, as [Measure](#measure) says. A question reads them as `"loops.score"` in `where`, `sum` and `collect`.

| Member | Does |
|---|---|
| `genome.relations` | `(a, b, name)` of every declared relation, in the order declared, the relation of gene records to their promoters included. The relations the genome reads from its blocks are not listed. |
| `genome.edges(a, b, via=None)` | A relation as a DataFrame with one row per pair of rows. Its columns are the row of `a`, the row of `b`, then the columns of the pairs. `via` names a pairs block, and the relation through it is built when needed. The two row columns are named after the blocks. A block joined to itself gives `name` and `name_2`, the lower row first. A block named twice without `via` raises `ValueError`, and a `via` block that is not a pairs block raises `TypeError`. |
| `genome.array(a, b, via=None, weight=None)` | The same as a scipy sparse array (`csr_array`) over (rows of `a`, rows of `b`). It holds 1 (int8) for every pair of rows, or the column `weight` (float64). A block joined to itself gives a symmetric array. An unknown `weight` raises `ValueError` naming the columns. It is the array of the whole join, `(genome.a @ genome.loops @ genome.b).array("loops.weight")`, and [`Chain.array`](#chain) takes any join. |
| `genome.column((a, b, pairs), name, values, *, overwrite=False)` | Add a column of the joined pairs, one value per pair in the order of `edges`. A name the relation already has raises `ValueError` unless `overwrite=True`. A filter written after a replacement sees the new values. |

---

## `Chain`
{: .sec-navy }

A chain is the rows of one block, or the pairs of rows of two blocks that meet. `genome.cre` is a chain of every row. Every operator and method below returns a new chain and computes its rows as it is written, so a wrong block or column name raises on the line that names it. A chain is a value. It holds the rows it had when it was written. A column the genome gains later can be used by any chain, and a column replaced with `overwrite=True` shows in a chain written after that. The values that a table shows are the genome's own, read when the table is made. The class is exported as `gb.Chain`.

| Operator or method | Does |
|---|---|
| `.where(expr)`, `.where(column=value)` | Keep the rows for which an expression over the block's columns holds (`"h3k27ac > 10 and chrom == 'chr8'"`). A loci block also has `chrom`, `start`, `end`, `strand` and `length`. A keyword tests equality, and a list tests membership. On a join the rows are those of the block it ends on. An expression over the columns of the joined pairs, each written after the name of the pairs block (`"loops.d < 5e5 and loops.score > 3"`), filters the pairs instead. On an open join, `a @ genome.loops`, it filters the pairs the join is closed with, as in `(a @ genome.loops).where("loops.d < 1e6") & b`. One expression over both raises `ValueError`. |
| `chain[value]` | Keep the rows whose key column holds `value`, or one of a list. A block without a key raises `ValueError`. |
| `a & b`, `.having(b)` | The rows of `a` that meet a row of `b`. |
| `a - b`, `.lacking(b)` | The rows of `a` that meet no row of `b`. |
| `a @ b`, `.join(b)` | The pairs of rows of `a` and `b` that meet. `.join(b, c)` is `a @ b @ c`. |
| `a @ genome.loops @ b`, `.join(genome.loops, b)` | The pairs of rows that a pair of `loops` joins, one end on each row. A pairs block filtered before the join raises `ValueError`. Filter the joined pairs with `where` instead. |
| `a @ genome.loops` | Left open, `a` seen through its pairs. `(a @ genome.loops) & b` and `a & b @ genome.loops` both keep the rows of `a` that a pair joins to a row of `b`. |
| `a | b`, `.either(b)` | The rows of either. On another table (another block, another genome or a `Loci`) the result is a new table, the rows of `a` then the rows of `b` that `a & b` would not match. |
| `a ^ b` | The rows of either that the other does not match. |
| `.count(by=None, name="count")` | Of a join, per row of the block it starts from, the number of distinct rows it is joined to. `by` names another block of the join. The result is the rows of that block with the new column, and a row joined to nothing gets 0. |
| `.sum(col, by=None, name=None)` | The same, summing `col` over the distinct rows or pairs. `col` is a column of the block the join ends on, `"block.column"` of another block of the join, or `"loops.score"` of the pairs joined through `loops`. Each row and each pair counts once per row of `by`. NaN adds 0. An expression over such names (`"cre.signalValue * loops.hic"`) is summed over the distinct routes through the blocks it names and needs `name`. |
| `.top(n, col=None)` | The `n` rows with the highest `col`, by default the column of the last `count` or `sum`, else, on a join with a weight, the summed weight, and on a block with a weight, that column: `genome.contact.top(20)`. |
| `genome.loops.score` | The pairs block with one of its numeric columns chosen as the weight of a join through it. `a @ genome.loops.score @ b` is `a @ genome.loops @ b` whose `array()` and `sum()` read `loops.score`. A column kept on the pairs block with `measure` or `column` is such a column. A column kept on a relation through it, `genome.measure(genome.cre @ genome.loops @ genome.promoters, genome.hic, name="hic_cp")`, is `genome.loops.hic_cp` too: a join of `cre` and `promoters` through `loops` reads it, and a join of two other blocks through `loops` raises `ValueError` naming the call that measures it between them. A column that is not a number raises `TypeError`. |
| `genome.calls.dosage` | A block with rows (loci, a table or records) with one of its numeric columns chosen as the weight of a join it is part of. `genome.cre @ genome.calls.dosage @ genome.patients` is `genome.cre @ genome.calls @ genome.patients` whose `array()` and `sum()` read `calls.dosage`. The weight belongs to the block where it is written, so in `a @ genome.loops @ a.x` it is on the second `a`, and a filtered block keeps its filter, as in `genome.calls.where("type == 'deletion'").dosage`. A join has one weight: a second weighted block or pairs block in it raises `ValueError`, since more than one weight is a product of matrices. A column that is not a number raises `TypeError`. A column named as a method or attribute of a chain (`count`, `block`) is that method or attribute, and is named as a weight in `array("calls.count")`. A column of a join, as `(genome.cre @ genome.calls).dosage`, raises `AttributeError`. |
| `.array(weight=None)` | The join as a scipy sparse array (`csr_array`), one row per row of the block it starts from and one column per row of the block it ends on. Without a weight an entry is 1 (int8) where two rows are joined. `weight` is one of three names. `"loops.hic"`, a column of the pairs a join was made through, gives the sum of that column over the pairs that join the two rows, each pair once (float64). `"calls.dosage"`, a numeric column of a block of the join named by its label in the join (`cre_2` for a block met twice), gives the sum of that column over the distinct rows of that block on a route between the two rows (float64). It is `compose(start, calls) @ diag(dosage) @ compose(calls, end)` with the 0/1 patterns of the two sides, so a row counts once for a pair of rows however many routes pass through it, and NaN adds 0. `"calls"`, a block of the join, gives the number of its distinct rows between the two rows (int64). A name that is a column of the pairs and of a block is the column of the pairs. A join written with a weight uses it when none is named. A column that is not a number raises `TypeError`, and another name raises `ValueError` listing the blocks of the join and the pairs blocks it goes through. Past the array it is linear algebra: on a sparse array `*` multiplies entry by entry and `@` is the matrix product, so `C * a` weighs each entry by the value of its column and `C @ a` sums them per row, and `C.sum(axis=1)` is a 1-D numpy array. `np.asarray(chain)` is not this array but the table of the chain, as `to_pandas()` gives it. |
| `.sum()`, `.sum(1)`, `.sum(0)` | On a join with a weight, `sum()` sums the weight per row of the block the join starts from, as `sum("loops.score")` or `sum("calls.dosage")` does. It adds each pair, or each row of the weighted block, once per row of the block the join starts from, and the row sums of `array()` add it once for every row of the block the join ends on that it leads to. On a join of two blocks through one pairs block, `a @ genome.loops.score @ b`, the two have the same bits, and on a join weighted on the block it ends on the same values; on a longer route they differ where a pair or a row leads to several rows. `sum(1)` and `sum(0)` are the row sums and the column sums of `array()` as numpy arrays, one value per row of the block the join starts from or ends on. A block joined to itself gives `sum(0)` equal to `sum(1)`. Another number raises `ValueError`, and `sum()` on a join without a weight raises `TypeError`. |
| `.max(col=None, by=None, name=None)`, `.min(...)`, `.mean(...)` | The largest, the smallest and the mean value per row of the block the join starts from (or of `by`), with the forms of `sum` and over the same rows and pairs: a column of the block the join ends on, `"block.column"`, `"loops.score"`, an expression over such names with `name=` (reduced over the distinct routes), or without `col` the weight of a join written with one. NaN values are left out, and a row joined to nothing, or to values that are all NaN, gets NaN, so the column is float64. `mean` is the sum of the values that are not NaN divided by their number. The column is named as by `sum`, and `top(n)` after it keeps the highest rows, as in `(genome.genes @ genome.loops @ genome.ac).max().top(20)`. `max(1)` and `max(0)` (and `min`, `mean`) reduce the stored entries of `array()` along that axis as numpy arrays, NaN for a row with none. |
| `join @ values`, `values @ join` | The product of `array()` with a numpy array, as a numpy array: `values` holds one number per row of the block the join ends on and the result one per row of the block it starts from (the other way for `values @ join`), and a 2-D `values` with that many rows (columns for `values @ join`) gives the 2-D product. A list, a tuple of numbers or a pandas Series is taken as `np.asarray` gives it. It is the plain product, so a NaN value stays NaN where it is used (`sum` leaves NaN out). The rows of one block raise `ValueError` naming the join to write, a wrong length raises `ValueError` naming the block and the length, and an array that is not numbers raises `TypeError`. |

The answer of `&`, `-`, `|` and `^` is always rows of the block on the left. A join on the left of `&` or `-` answers with the rows of the block it starts from, so `(a @ b) & c` is the rows of `a` that meet a row of `b` that meets `c`. A join on the right is tested on the rows it ends on. `|` and `^` combine rows, and a join on either side of them raises `ValueError`. `@` joins blocks of one genome, and `&` and `-` also compare two genomes, by overlap for loci blocks and by key for tables. `count`, `sum`, `max`, `min`, `mean` and `array` on the rows of one block, or on a join left open after a pairs block, raise `ValueError`. A weight, on a block or on a pairs block, stays on the rows of one block kept by `&` or `-`, so `(genome.calls.dosage & genome.cre) @ genome.patients` is weighted. A join on the left of `&` or `-` answers without it, and the right side of `&` or `-` and both sides of `|` and `^` give rows only.

Rows meet as [How blocks meet](#how-blocks-meet) says. A block meets itself only through a pairs block, and a row is never joined to itself. Gene records stand at their promoter, so `genome.genes @ genome.loops @ genome.cre` walks `genes`, `promoters`, `loops` and `cre`, and `genome.genes @ genome.calls` walks `genes`, `promoters`, `calls_loci` and `calls`.

A `Loci` that is not a block of the genome stands where a block stands, as in `a & loci`, `a - loci` and `a @ loci`. On the right of `&` or `-`, `loci @ genome.loops` stands for the rows a pairs block joins to it, and `loci @ genome.loops @ b` joins it through the pairs block to a block of the genome. The test or the join is by overlap. It is called `loci` in a join. Nothing is added to the genome and the match is made again each time, so a `Loci` several questions share is better added. A `Loci` on another assembly raises `ValueError`. `a | loci` and `a ^ loci` make the union of the block and the `Loci`.

Python sets the order of the operators. `@` binds tighter than `-`, and `-` binds tighter than `&`, so `a - b @ genome.loops` is `a - (b @ genome.loops)` and `a & b - c` is `a & (b - c)`.

| The table | Returns |
|---|---|
| `repr(chain)`, `print(chain)`, `._repr_html_()` | The question, then `N rows of <block>` and the rows, or `N pairs of <a> and <b>` and the pairs. A longer table shows the first and last five. |
| `.to_pandas(at=None)` | Rows of a block give `row`, the block's columns and the columns computed by `count` / `sum`. A join gives its pairs, with the row of the block it starts from and the row of the block it ends on, each with its key and its coordinates, and the columns of the pair when the two blocks are joined directly. `at` names a block of the join and gives its selected rows instead. |
| `len(chain)`, `.shape`, `.columns`, `.head(n=5)`, `.tail(n=5)` | As on the DataFrame of `to_pandas()`. |
| `.to_polars()`, `.to_arrow()`, `np.asarray(chain)` | The same table in polars, Arrow or numpy. The Arrow C stream, dataframe interchange and narwhals protocols hand it over as it is, so `pl.DataFrame(chain)` and `pa.table(chain)` work. |
| `.block` | The block the chain stands on, the one a join ends on. |
| `.rows(at=None)` | Row numbers selected at block `at` of the join, by default the block the chain stands on. They are the rows that lie on a complete route. |
| `.column(name, at=None)` | The values of a column as a new numpy array, one per row of `.rows(at)` and in its order. `name` is a column of the block, the columns added through the genome included, or a column `count` or `sum` computed: `(genome.genes @ genome.cre).count().column("count")` is the counts per gene. A kept profile comes back as rows by bins. |
| `.mask(at=None)` | The rows of `.rows(at)` as a new boolean array over every row of the block, True on the rows the chain holds. |
| `.collect()` | Every complete route as a DataFrame, one row per route. Each block gives its row number in a column named after it (a block met twice is `name_2`), `block.key` when it has a key, and the columns computed by `count` / `sum`. A join through a pairs block gives the columns of the pair as `loops.column`, after the block it leaves. |
| `.collect("snps", "genes")` | Each combination of rows of the named blocks, once. Blocks that are not next to each other on the route are joined through the rows between them. The columns of a pair come only when both of its blocks are named. |
| `.collect(snps="id", cre=["chrom", "start"])` | The same, and a keyword chooses the columns of its block. That block gives its row number and those columns as `block.column`. The two forms mix. The table reads along the route whatever the order the blocks are named in. A name that is not a block of the route raises `ValueError`. |
| `iter(chain)` | Raises `TypeError`. A chain is a table and not a sequence of rows, and `chain[value]` is a key lookup. |

```python
genome.cre & genome.snps                                      # regions that hold a SNP
genome.cre - genome.promoters                                 # regions that overlap no promoter
genome.cre & genome.promoters @ genome.loops                    # regions that a loop joins to a promoter
genome.promoters - genome.cre @ genome.loops                    # promoters that no loop joins to a region
genome.snps & (genome.cre & genome.genes["KLK3"] @ genome.loops)  # SNPs in a region that loops to KLK3
genome.genes & genome.eqtl                                    # genes that an eQTL record names
lncap.cre - vcap.cre                                      # two genomes, compared by overlap

(genome.genes @ genome.loops @ genome.cre).count()                         # regions looping to each gene
(genome.genes @ genome.loops @ genome.cre).sum("loops.score").top(20)
(genome.genes @ genome.loops @ genome.cre).sum("cre.signalValue * loops.hic", name="abc")
(genome.cre @ genome.loops @ genome.cre).where("loops.d < 5e5 and loops.hic >= 70")

(genome.snps.where("P < 5e-8")
     @ genome.cre.where("h3k27ac > 10")
     @ genome.loops
     @ (genome.genes & genome.expression.where("tpm > 1"))).collect("genes", snps="id")
```

Errors name the fix. A block name written as a string names the block to write (`genome.snps`). `>>` says that `@` joins and `&` keeps rows. An unknown column lists the columns of the block, or of the joined pairs. Two blocks that do not meet name the `relate` call to add, and a block joined to itself without a pairs block names `a @ genome.loops @ a`.

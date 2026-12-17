---
title: records
parent: API Reference
layout: default
nav_order: 5
permalink: /api/records/
---

# Records: `gb.Block`, `gb.Variants`, `gb.Table`
{: .no_toc }

A `Loci` holds each interval once, so data with several records at one position needs another object. A `gb.Block` is a table of records and the positions they stand at: the calls of many samples at one site, the copy-number segments of each patient, the motif hits of a scan. `gb.Variants` is the block of the alleles of a VCF. A `gb.Table` is a table of records with no position, such as a sample sheet or an expression table. A sample, a patient or a motif is a column of the records, filtered with `where` and grouped with `indicator`.
{: .fs-5 .fw-300 }

The examples use the files of the [Quickstart]({{ '/quickstart/' | relative_url }}), and a small VCF of three samples written below.

```python
import pandas as pd
import genomeblocks as gb
cre = gb.Loci.read("atac.narrowPeak", keep=["name", "signalValue"])
genes = gb.Genes.read("genes.gtf")
with open("cohort.vcf", "w") as f:
    f.write("##fileformat=VCFv4.2\n"
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tP1\tP2\tP3\n"
            "chr19\t11301\t.\tA\tG\t.\tPASS\t.\tGT\t0/1\t1/1\t0/0\n"
            "chr19\t52101\t.\tCAG\tC\t.\tPASS\t.\tGT\t0/0\t0/1\t0/1\n"
            "chr19\t72201\t.\tT\tC,G\t.\tPASS\t.\tGT\t1/2\t./.\t0/0\n")
```

## Table of contents
{: .no_toc .text-delta }

1. TOC
{:toc}

---

## `gb.Block`
{: .sec-navy #block }

```python
gb.Block(data, at, *, rows=None)
```

| Argument | Meaning |
|---|---|
| `data` | The records: a DataFrame, a dict of equal-length columns or a `gb.Table`. Kept as a `gb.Table`, `block.data`. |
| `at` | Where the records stand. The names of the `chrom`, `start` and `end` columns of `data`, and of a strand column if it has one, as a tuple: each distinct position becomes one row of `block.at`, in the order met, and `block.rows` holds the row of each record's position. Or a `Loci`: with `rows` the records stand at the rows it names, without `rows` record `i` stands at row `i`. |
| `rows` | With a `Loci` as `at`: the row of `at` each record stands at, as the name of a column of `data` or an integer array, `-1` for a record that stands nowhere. |

`at` of another kind (a `Pairs` included) raises `TypeError`, and so does `rows` with position columns. A `Loci` and a number of records that differ without `rows`, and row numbers out of range, raise `ValueError` when the block is made. Records with no position at all are a [`gb.Table`](#table).

| Member | Signature | One line |
|---|---|---|
| `b.at`, `b.rows`, `b.data` | | The `Loci` of the positions, the row of `b.at` of each record (or `None` when record `i` stands at row `i`), and the table of records. |
| `len(b)`, `b.columns`, `b.shape` | | The records and the columns of `data`. |
| `b["col"]`, `b["col"] = values` | | A column (numpy), or a column added or replaced with one value per record. The columns that place the records (`rows=` and the position columns of `at=`) raise `KeyError`. |
| `take`, `head`, `tail`, `b[mask]` | `take(idx) -> Block` | The records chosen (int array, bool mask, slice or list), as a block of the same class at the same positions. |
| `where` | `where(expr=None, **equals) -> Block` | The records for which an expression over the columns holds, or a boolean mask; `column=value` keywords test equality, and a list or array value means "is in". |
| `sample` | `sample(n, seed=None) -> Block` | `n` records drawn without replacement, in table order. |
| `top` | `top(n, by) -> Block` | The `n` records with the highest `by` (a number column or an array of one number per record), highest first; NaN is never on top, ties keep record order. |
| `attach` | `attach(table, on) -> Block` | A new block with the columns of a DataFrame, a `gb.Table` or a dict of arrays, matched on the key column `on`, as [`Loci.attach`]({{ '/api/loci/' | relative_url }}#joins-columns-and-measurements). |
| `indicator` | `indicator(column, levels=None) -> (csr_array, ndarray)` | The records grouped by the values of a column: a scipy `csr_array` of one row per record and one column per distinct value (sorted), and the values in column order. With `levels` (a list) the columns are exactly those values in that order: a level no row holds is a column of zeros, and a value the list lacks raises `ValueError`. |
| `to_pandas`, `to_polars`, `to_arrow`, `melt` | | The table of records. |
| `&`, `-` | `b & x`, `b - x` | The records whose position meets `x` (`&`), or meets nothing of it (`-`). `x` takes the kinds [`Loci & x`]({{ '/api/loci/' | relative_url }}#set-operators) takes. A record that stands nowhere meets nothing. |
| `+` | `b + c` | The records of `b`, then those of `c`, two blocks of one kind (two cohorts read apart). Their positions are `b.at + c.at`, a position both hold once, and the columns of both are kept, NaN where one side lacks one. Blocks of two kinds raise `TypeError`. |
| `x & b`, `x - b` | | The rows of `x` that meet the position of a record, or of none. |
| `@` | `b @ x`, `x @ b` | A [join]({{ '/api/chain/' | relative_url }}) of the records at their positions. Its steps are `records` and `positions`. |
| `b.dosage` | | A number column written as an attribute: the records with that column as the weight of a join, `cre @ calls.dosage`, whose `array()`, `sum()` and `@ values` read it. A column that is not a number raises `AttributeError`. |
| `measure`, `profile` | `measure(handle, **options)`, `profile(handle, *, bins, **options) -> ndarray` | The signal at the position of every record, each distinct position read once and its value given to every record there; NaN for a record that stands nowhere. See [Handles]({{ '/api/handles/' | relative_url }}). |

A record is one row of `data`; the block never merges two records at one position. `iter(b)` raises `TypeError`, since a block is a table of records.

```python
segs = gb.Block(pd.DataFrame({"sample": ["P1", "P2", "P2"], "chrom": ["chr19"] * 3,
                              "start": [10_000, 10_000, 60_000], "end": [40_000, 40_000, 80_000], "cn": [3, 1, 4]}),
                at=("chrom", "start", "end"))
len(segs), len(segs.at), segs.rows
# -> (3, 2, array([0, 0, 1]))
(cre & segs)["name"], (segs & cre.where("signalValue > 20"))["sample"]
# -> (array(['e1', 'e2', 'p_klk2'], dtype=object), array(['P1', 'P2'], dtype=object))
(cre @ segs.cn).array().toarray()
# -> array([[3., 1., 0.],
#           [3., 1., 0.],
#           [0., 0., 0.],
#           [0., 0., 4.],
#           [0., 0., 0.],
#           [0., 0., 0.]])
hits = gb.Block(pd.DataFrame({"motif": ["AR", "FOXA1", "AR"], "peak": [0, 2, -1]}), at=cre, rows="peak")
hits.measure("h3k27ac.bw")
# -> array([14., 35., nan])
(hits & genes)["motif"]
# -> array(['FOXA1'], dtype=object)
```

### Per-sample arrays

A sample is a column. `indicator("sample")` gives an array of records by samples, and a join to the records multiplied by it gives one value per row and sample. `levels=` names the columns: a cohort list gives a column to a patient with no record, and two subsets of the records share their columns.

```python
calls = gb.Variants.read("cohort.vcf")
M, samples = calls.indicator("sample")
samples
# -> array(['P1', 'P2', 'P3'], dtype=object)
((cre @ calls.dosage).array() @ M).toarray()
# -> array([[1., 2., 0.],
#           [0., 0., 0.],
#           [0., 1., 1.],
#           [2., 0., 0.],
#           [0., 0., 0.],
#           [0., 0., 0.]])
((cre @ calls).array() @ M).toarray() > 0
# -> array([[ True,  True, False],
#           [False, False, False],
#           [False,  True,  True],
#           [ True, False, False],
#           [False, False, False],
#           [False, False, False]])
calls.where(sample="P1")["alt"]
# -> array(['G', 'C', 'G'], dtype=object)
cohort = ["P1", "P2", "P3", "P4"]                     # P4 carries no allele
M, samples = calls.indicator("sample", levels=cohort)
((cre @ calls.dosage).array() @ M).toarray()[:3]
# -> array([[1., 2., 0., 0.],
#           [0., 0., 0., 0.],
#           [0., 1., 1., 0.]])
M_snv, _ = calls.where(type="snv").indicator("sample", levels=cohort)
M_snv.shape
# -> (4, 4)
calls.indicator("sample", levels=["P1", "P2"])
# -> ValueError: indicator('sample', levels=...): the column holds 'P3', which levels does not list
both = calls.where(sample="P1") + calls.where(sample="P3")
type(both).__name__, both["sample"], len(both.at)
# -> ('Variants', array(['P1', 'P1', 'P1', 'P3'], dtype=object), 3)
```

### A kind of records of your own

A class of records of your own is a subclass of `gb.Block`. The records and their positions come from `gb.Block.__init__`, and every table verb (`take`, `where`, `&`, ...) returns an object of the subclass, so methods added to it stay available on every subset. `gb.Variants` and the hits of [`gb.motifs.scan`]({{ '/api/motifs/' | relative_url }}#hits) are made this way.

```python
class Segments(gb.Block):
    """Copy-number segments: one record per segment and sample."""
    __slots__ = ()

    @classmethod
    def read(cls, path):
        return cls(gb.Table.read(path), at=("chrom", "start", "end"))

    def gains(self, least=3):
        return self.where(f"cn >= {least}")
```

```python
segs.to_pandas().to_csv("segments.tsv", sep="\t", index=False)
s = Segments.read("segments.tsv")
type(s.gains()).__name__, s.gains()["sample"], type((s & cre).gains(4)).__name__
# -> ('Segments', array(['P1', 'P2'], dtype=object), 'Segments')
```

---

## `gb.Variants.read`
{: .sec-navy #variants }

```python
gb.Variants.read(source, *, samples=None, keep=False, fields=None, within=None, genotypes="alt")
```

The alleles of a VCF (`.vcf`, `.vcf.gz`, `.vcf.bgz`) as a `gb.Variants`, a `gb.Block` of records standing at the columns `chrom`, `start` and `end`. There is one record per alternate allele that a sample carries. `Loci.read` reads the sites of a VCF, one row per line at POS, and `Variants.read` reads the alleles. Another file raises `ValueError` and names the reader that takes it.

`source` is one path, whose sample columns name the records, or a mapping `{sample: path}` of one file per sample, read in its order. A multi-sample VCF, with many samples as columns of one file, is read as one path. Each file of a mapping gives at most one sample column after `samples=`, or none. A file without sample columns (sites only) gives every alternate allele of every line to the sample of its key, and one path without sample columns raises. The files of one mapping all have sample columns or all have none.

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

```python
calls.to_pandas()
# ->   sample  chrom  start    end    pos  ref alt      type  dosage  phased
#    0     P1  chr19  11300  11301  11301    A   G       snv       1   False
#    1     P2  chr19  11300  11301  11301    A   G       snv       2   False
#    2     P2  chr19  52101  52103  52101  CAG   C  deletion       1   False
#    3     P3  chr19  52101  52103  52101  CAG   C  deletion       1   False
#    4     P1  chr19  72200  72201  72201    T   C       snv       1   False
#    5     P1  chr19  72200  72201  72201    T   G       snv       1   False
len(calls.at), calls.rows
# -> (3, array([0, 0, 1, 1, 2, 2]))
(calls & cre)["sample"], (cre & calls)["name"]
# -> (array(['P1', 'P2', 'P2', 'P3', 'P1', 'P1'], dtype=object), array(['e1', 'p_klk3', 'p_klk2'], dtype=object))
(genes @ calls).collect()[["gene_name", "sample", "type", "dosage"]]
# ->   gene_name sample      type  dosage
#    0      KLK3     P2  deletion       1
#    1      KLK3     P3  deletion       1
#    2      KLK2     P1       snv       1
#    3      KLK2     P1       snv       1
```

Where a record stands. REF and ALT are cut to their shortest form: equal last bases are dropped while both alleles are longer than one base, then equal first bases, each moving the position one base to the right. Upper and lower case compare equal. With the cut alleles `r` and `a` at the 0-based position `q`:

| `type` | Alleles | `start`, `end` | POS 100 |
|---|---|---|---|
| `snv` | one base each | `q`, `q + 1` | `A>T`: 99, 100 |
| `deletion` | `a` is one base and `r` starts with it | the deleted bases, `q + 1`, `q + len(r)` | `ACGT>A`: 100, 103. `CAA>CA`: 100, 101 |
| `insertion` | `r` is one base and `a` starts with it | the base before the inserted ones, `q`, `q + 1` | `A>ACG`: 99, 100 |
| `mnv` | both of one length, longer than one base | `q`, `q + len(r)` | `ACG>TCA`: 99, 102 |
| `delins` | any other pair of plain alleles | `q`, `q + len(r)` | `ACG>TT`: 99, 102 |
| `symbolic` | an allele that is not plain bases (`<DEL>`, a breakend) | POS to `END` when the allele is in angle brackets and INFO holds an integer `END` greater than POS, else the base at POS | `<DEL>` with `END=600`: 100, 600 |

Nothing is left-aligned against a reference sequence and no `mnv` is split; run `bcftools norm` first for that.

| Argument | Meaning |
|---|---|
| `samples` | the sample columns to read, as a name or a list. All by default. A name that the file lacks raises `ValueError` listing the samples it has |
| `keep` | INFO keys and `id`, `qual`, `filter`, as for `Loci.read`. `True` keeps them all and a mapping renames them |
| `fields` | FORMAT keys, as a name, a list or a mapping that renames them, typed by the `##FORMAT` header. `True` keeps every key the header declares |
| `within` | a `Loci`. Only the records that overlap one of its rows are kept, and the others are dropped as the file is read. Chromosome names in another style than its raise |
| `genotypes` | `"alt"` (the default) reads the alleles; `"missing"` reads the genotypes that hold no called allele (below) |

A key with one value per alternate allele (`Number=A`) gives the value of the record's allele, and a key with one value per allele (`Number=R`) gives `<name>_ref` and `<name>_alt`, so `fields="AD"` gives `AD_ref` and `AD_alt`. Other keys are typed as `Loci.read` types INFO keys. `ValueError` is raised for a line whose FORMAT does not start with GT, for a file of a mapping with several sample columns, for a mapping that mixes files with and without sample columns, and for two columns of one name. [`read_vcf_records`]({{ '/api/backends/' | relative_url }}#read_vcf_records) does the reading, and [`vcf_samples(path)`]({{ '/api/backends/' | relative_url }}#vcf_samples) lists the sample columns of a VCF.

`genotypes="missing"` reads the genotypes that hold no called allele, every allele `.` (`.`, `./.`, `.|.`; `./1` is called): one record per line and sample, with the columns `sample`, `chrom`, `start`, `end`, `pos` and `ref`, standing at the bases of REF. A missing genotype is not an allele, so it is a block of its own. With it, a sample that was not called in a region can be told from a sample called there without a variant. A file without sample columns has no genotype to be missing and raises `ValueError`, and so does another value of `genotypes`.

```python
uncalled = gb.Variants.read("cohort.vcf", genotypes="missing")
uncalled.to_pandas()
# ->   sample  chrom  start    end    pos ref
#    0     P2  chr19  72200  72201  72201   T
(uncalled & cre)["sample"], (cre & uncalled)["name"]
# -> (array(['P2'], dtype=object), array(['p_klk2'], dtype=object))
```

---

## `gb.Table`
{: .sec-navy #table }

```python
gb.Table(data) -> Table
gb.Table.read(path, **options) -> Table
```

Records with no position, as an expression table or a sample sheet: a dict of read-only numpy columns of equal length. `data` is a dict of columns, a DataFrame or another table. Columns of different lengths raise `ValueError`, and other data `TypeError`. `gb.Table.read` reads a `.tsv`, `.txt` or `.csv` file, gzipped or not, with `pandas.read_csv`: a tab as separator (a comma for `.csv`) unless `sep=` says otherwise, and `options` passed to it. Another file raises `ValueError` and names the reader that takes it.

A table has no position, so it joins nothing by itself. Its columns reach an object with positions through a key column: `obj.attach(table, on=key)` on a `Loci`, `Pairs`, `Genes` or `gb.Block` adds them as columns. [`gb.Pairs.link(table, a, b, on=...)`]({{ '/api/bedpe/' | relative_url }}#joins-columns-and-measurements) turns a table of two keys (an eQTL table, say) into loops, and `gb.Block(table, at=...)` stands the records of a table with position columns at their positions.

```python
expr = gb.Table.read("expression.tsv")
expr
# -> {'gene_name': array(['KLK3', 'KLK2', 'KLK4'], dtype=object), 'tpm': array([8.5e+02, 3.1e+02, 4.0e-01])}
genes.attach(expr, on="gene_name").cols["tpm"]
# -> array([8.5e+02, 3.1e+02, 4.0e-01])
sheet = gb.Table({"sample": ["P1", "P2", "P3"], "age": [61, 70, 55]})
calls.attach(sheet, on="sample").where("age > 60")["sample"]
# -> array(['P1', 'P2', 'P2', 'P1', 'P1'], dtype=object)
```

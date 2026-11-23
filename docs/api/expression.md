---
title: expression
parent: API Reference
layout: default
nav_order: 3.5
---

# `genomeblocks.expression`
{: .no_toc }

A features × samples matrix whose rows, once aligned, are the records of a
[`Genes`]({{ '/api/genes/' | relative_url }}) record table (`genes.genes` or
`genes.transcripts`) or the rows of a [`Loci`]({{ '/api/loci/' | relative_url }}).
Layers are read-only float64 arrays of shape `(n, m)`; `counts` is the
default layer when present. With `genes=` the rows line up exactly: an input
feature that matches no row is dropped and counted, and a row the input did
not quantify is NaN. Transcript tables summarise to genes as tximport does;
normalisation follows edgeR and DESeq2; on real data both agree with R to
rounding (see the [benchmarks]({{ '/benchmarks/' | relative_url }}#real-expression)).
See the
[Expression guide]({{ '/guide/expression/' | relative_url }}) for the workflow.
{: .fs-5 .fw-300 }

```python
import numpy as np
import genomeblocks as gb
from genomeblocks import Expression
from genomeblocks.expression import sniff_format, sample_name, read_table, LEVELS, HOW
```

The examples use the three-gene GTF of the [Genes API]({{ '/api/genes/' | relative_url }})
page and six salmon runs of it (`WT_1`–`WT_3`, `KO_1`–`KO_3`), passed as a
list so the samples keep that order. A spike-in, `ERCC-00002`, is quantified
but not in the GTF.

## Table of contents
{: .no_toc .text-delta }

1. TOC
{:toc}

---

## `Expression`
{: .sec-navy }

```python
Expression(layers, samples, *, ids, names=None, rows=None, level=None, filename=None, meta=None, unmatched=None)
```

`layers` is a dict of `(n, m)` arrays (at least one; normally `counts`),
`samples` a DataFrame indexed by sample name or a list of names, and `ids` one
id per row. `rows` and `level` are set by `make` and `align`, not by hand. The
constructor stores every layer and `ids` / `names` / `unmatched` read-only,
sharing an array that is already read-only and of the right dtype and copying
any other once. It raises `ValueError` when `layers` is empty, a layer is not
2-D or has another shape, `ids` / `names` / `samples` have the wrong length,
two samples share a name, `level` is not in `LEVELS`, or `rows` has a
different number of records.

| Attribute | Type | One line |
|---|---|---|
| `layers` | `Props` of read-only arrays | Every layer, `(n, m)` float64. Replace a layer, never edit one: `E.layers["x"] = arr` stores a read-only copy (a read-only float64 `arr` is shared). |
| `default_layer` | `str` | `'counts'` when present, else the first layer. |
| `X` | `ndarray` | The default layer itself. |
| `counts`, `length` | `ndarray` | The layers by name; `AttributeError` when absent (so `hasattr(E, "counts")` is `False` on a TPM-only table). |
| `tpm` | `ndarray` | The stored `tpm` layer, or a new array computed from `counts / length` (rescaled to a million per sample) when the quantifier gave lengths but no TPM. |
| `layer(name=None)` | `ndarray` | A stored layer by name; `KeyError` for an unknown name. |
| `ids`, `names` | object arrays | Feature ids (`gene_id`, `transcript_id`, the Loci `name` or uid once aligned) and gene names (`None` when unknown). |
| `samples` | `DataFrame` | Sample metadata indexed by sample name, in column order. Returned by reference, so `E.samples["cond"] = [...]` edits `E`. Assigning a frame whose index is a permutation of the names reorders it to the column order; any other index renames the samples. |
| `sample_names`, `n_samples` | `list`, `int` | The index of `samples` and its length. |
| `rows`, `table`, `level` | `Genes` / `Loci` / `None`, `Props` / `Loci` / `None`, `str` / `None` | What the rows are aligned to (shared, not copied), its row table (`rows.genes`, `rows.transcripts` or the `Loci`), and `'gene'` / `'transcript'` / `'loci'`. |
| `missing` | bool array | Rows that are NaN in every sample of the default layer. |
| `unmatched` | object array | Input ids that matched no row in the last alignment. |
| `meta` | `dict` | Provenance: `format`, `sources`, `key_rule`, `rows`, `counts_from`. |
| `lib_size` | `ndarray` | Column totals of `counts`, NaN cells ignored. |
| `shape`, `columns`, `len(E)` | | `(n, m)`, the sample names, `n`. |

Nothing computed is cached: `tpm` (when not stored), `missing`, `lib_size` and
the normalisations are computed on each access.

```python
genes = gb.Genes.make("genes.gtf")
files = [f"salmon/{s}/quant.sf" for s in ("WT_1", "WT_2", "WT_3", "KO_1", "KO_2", "KO_3")]
E = Expression.make(files, genes=genes, samples="samples.tsv", verbose=False)
E
# -> Expression(3 genes × 6 samples, layers=[counts, tpm, length], aligned to genes.genes)
E.shape, E.columns, E.default_layer, E.level, E.table is genes.genes
# -> ((3, 6), ['WT_1', 'WT_2', 'WT_3', 'KO_1', 'KO_2', 'KO_3'], 'counts', 'gene', True)
E.ids, E.names, E.missing, E.unmatched
# -> (array(['G1', 'G2', 'G3'], dtype=object), array(['GENE_A', 'GENE_B', 'GENE_C'], dtype=object),
#     array([False, False, False]), array(['ERCC-00002'], dtype=object))
E.meta
# -> {'format': 'salmon', 'sources': 6, 'key_rule': 'transcript_id, pipe header cut + version stripped', 'rows': 'genes.genes', 'counts_from': 'length_scaled_tpm'}
E.counts[0, 0] = 1.0
# -> ValueError: assignment destination is read-only
Expression({"counts": np.array([[1.0, 2.0], [3.0, 4.0]])}, ["a", "b"], ids=["x", "y"])
# -> Expression(2 features × 2 samples, layers=[counts])
Expression({}, ["a"], ids=["x"])
# -> ValueError: Expression: at least one layer (normally 'counts') is required
```

### Construction

| Method | Signature | One line |
|---|---|---|
| `Expression.make` | `make(source, *, genes=None, loci=None, level=None, how="length_scaled_tpm", samples=None, key="auto", sample_names=None, strand="auto", strict=False, verbose=True)` | Read quantification files and, with `genes=` / `loci=`, align them. |
| `Expression.from_frame` | `from_frame(df, *, ids=None, names=None, layer="counts", genes=None, loci=None, level=None, how="length_scaled_tpm", samples=None, key="auto", strict=False, verbose=True)` | From any table: `ids` the id column (default the first), `names` a gene-name column, numeric columns are samples, `layer` names what the numbers are. |
| `Expression.from_anndata` | `from_anndata(adata, *, layer=None, genes=None, loci=None, level=None, how="length_scaled_tpm", key="auto", strict=False, verbose=True)` | From an AnnData of samples (obs) × features (var). |
| `Expression.load` | `load(path, *, genes=None, loci=None, key="auto", verbose=False)` | Read a directory written by [`save`](#conversions-and-persistence); `genes=` / `loci=` re-align by id. |

Every constructor returns a new `Expression`; with `verbose` each prints one
`[INFO]` line, and `align` adds its own.

**`make`** takes a path, a glob, a list of paths, or a `{sample: path}` dict.
A glob is sorted; a list keeps its order; a dict names the samples. Every file
is read with polars. The format is decided from the file's first lines (see
[`sniff_format`](#module-functions)):

| Format | Files | Layers | Samples |
|---|---|---|---|
| salmon | `quant.sf` (transcripts), `quant.genes.sf` (genes) | `counts`, `tpm`, `length` (effective length) | the parent directory |
| kallisto | `abundance.tsv` | `counts`, `tpm`, `length` | the parent directory |
| RSEM | `*.isoforms.results`, `*.genes.results` | `counts`, `tpm`, `length` | the file name |
| featureCounts | one file, all samples | `counts`, `length` | the BAM columns, suffixes stripped (`bam/WT_1.sorted.bam` → `WT_1`) |
| STAR | `*ReadsPerGene.out.tab` | `counts` (the `N_*` rows dropped) | the file-name prefix |
| HTSeq-count | two columns | `counts` (the `__*` rows dropped) | the file name |
| matrix | an id column, an optional name column, sample columns: tab-, comma- or whitespace-separated text, or parquet | one layer named from the file name (`tpm`, `fpkm`, `counts_length_scaled`, `counts_scaled`, else `counts`), plus `length` when a length column exists | the columns |
| Human Protein Atlas | long table: `Gene`, `Gene name`, one sample column (`Tissue`, `Cell line`, ...), `nTPM` or `nCPM` | `ntpm` (else `ncpm`), level `"gene"` | the values of the sample column |

Text may be gzipped (`.gz`), and any of these may come as a `.zip` holding
one file. Several matrices of one run (for example nf-core's
`salmon.merged.gene_counts.tsv` and `…gene_tpm.tsv`) fill several layers.
Per-sample files that list different features are joined on the union of
their ids, NaN where a file lacks one, with a `UserWarning`. `strand` picks
the STAR column: `"auto"` takes a stranded column when one strand has more
than twice the reads of the other, else the unstranded one; `"none"`,
`"forward"` and `"reverse"` choose. `sample_names` renames the samples (one
per file, or one per sample of a single matrix). `samples` is a DataFrame or
a TSV / CSV path (read with polars) whose first column or index is the sample
name; it is reordered to the column order and extra rows are ignored. A
`.zip` sample sheet raises `ValueError`. `level` is the level of the result
(`"gene"` by default with `genes=`; a transcript input is then summarised
with `how`); a `level` outside `LEVELS` raises `ValueError`. `key` and
`strict` are passed to `align`.

```python
Expression.make("counts.featureCounts.txt", genes=genes)
# -> [INFO] Expression: 3 features × 6 samples from featurecounts (counts.featureCounts.txt); layers counts, length
# -> [INFO] Aligned to genes.genes by gene_id: 3/3 input ids matched; 0 of 3 rows not quantified
# -> Expression(3 genes × 6 samples, layers=[counts, length], aligned to genes.genes)
Expression.make("salmon/*/quant.sf", verbose=False)                   # no genes=: file order, a glob sorts
# -> Expression(5 transcripts × 6 samples, layers=[counts, tpm, length])
Expression.make(["nfcore/salmon.merged.gene_counts.tsv", "nfcore/salmon.merged.gene_tpm.tsv"], verbose=False).layers.keys()
# -> dict_keys(['counts', 'tpm'])
Expression.make({"a": "salmon/WT_1/quant.sf", "b": "salmon/KO_1/quant.sf"}, verbose=False).sample_names
# -> ['a', 'b']
open("hpa_tissue.tsv", "w").write("Gene\tGene name\tTissue\tnTPM\nG1\tGENE_A\tliver\t3.5\nG1\tGENE_A\tlung\t1.0\n"
                                  "G2\tGENE_B\tliver\t0.0\nG2\tGENE_B\tlung\t7.2\n")
H = Expression.make("hpa_tissue.tsv", genes=genes, verbose=False)
H, H.columns
# -> (Expression(3 genes × 2 samples, layers=[ntpm], aligned to genes.genes), ['liver', 'lung'])
H.X                                                                   # GENE_C is not in the table
# -> array([[3.5, 1. ],
#           [0. , 7.2],
#           [nan, nan]])
```

**`from_frame`** takes any table pandas, polars or pyarrow can give, or a dict
of columns. Sample columns are the columns whose values are all finite numbers
or at least half parse as numbers. A column named `length`, `gene_length`,
`eff_length`, `effectivelength` or `effective_length` becomes a `length`
layer. Columns named `chr`, `start`, `end`, `strand`, `gene_type`,
`gene_biotype`, `biotype`, `transcript_type`, `gene_id`, `transcript_id`,
`tx` or `transcript` are ignored; any other column with fewer than half its
values numeric is dropped with a `UserWarning` naming it. It raises
`TypeError` when `df` is not a table, `KeyError` when the `ids` / `names`
column is absent, and `ValueError` when no numeric column remains.

**`from_anndata`** reads `X` (or the `adata.layers` entry named by `layer`)
as the main layer, named `counts` (or `layer`); every other `adata.layers`
entry becomes a layer, `obs` becomes `samples`, and the first gene-name
column of `var` the names. Sparse matrices are densified, and `adata` is not
changed.

```python
Expression.from_frame({"symbol": ["GENE_A", "GENE_B"], "a": [1, 2], "b": [3, 4]}, ids="symbol", layer="tpm", verbose=False)
# -> Expression(2 features × 2 samples, layers=[tpm])
import anndata as ad
a = ad.AnnData(E.counts.T, obs=E.samples, var=E.to_pandas().set_index("gene_id")[["gene_name"]],
               layers={"tpm": E.tpm.T})
Expression.from_anndata(a, genes=genes, verbose=False)
# -> Expression(3 genes × 6 samples, layers=[counts, tpm], aligned to genes.genes)
```

### Alignment and summarisation

| Method | Signature | One line |
|---|---|---|
| `align` | `align(genes=None, loci=None, *, level=None, how="length_scaled_tpm", key="auto", strict=False, verbose=True) -> Expression` | The same numbers on the records of `genes.genes` / `genes.transcripts`, or on the rows of a `Loci`. |
| `to_genes` | `to_genes(how="length_scaled_tpm", *, verbose=True) -> Expression` | A transcript-level table aligned to a `Genes`, summarised to its gene records as `tximport::summarizeToGene`. |

`align` takes exactly one of `genes` (a `Genes`) and `loci` (a `Loci`); any
other type raises `TypeError` naming `Loci.make` / `Loci.from_frame`. The
result has one row per record or row, in table order, with `rows` the
`Genes` or `Loci` itself. `level` is `"gene"` (the default) or
`"transcript"` with `genes=`, and `None` or `"loci"` with `loci=`. Every
candidate matching rule is tried and the one that matches the most input ids
wins (the first on a tie); the rule used goes to `meta["key_rule"]`:

| Rows | Rules (`key=`) |
|---|---|
| `Genes` | the id exactly (`"gene_id"` / `"transcript_id"` / `"id"`); cut at the first `|` (a GENCODE pipe header); version suffix removed (a trailing `.N`; a following `_PAR_Y` is kept); both; `gene_name` at gene level (`"gene_name"`) |
| `Loci` | the `name` column (`"name"`); the uid (`"uid"`); a `chrom:start-end` region in any spelling of `chrom[:_-]start[-_:]end` (`"region"`) |

Input ids that match no row are dropped and kept in `unmatched`
(`strict=True` raises instead). Rows no input matched are NaN. Several inputs
on one row are summed. A transcript table aligned at `level="gene"` is
aligned to the transcripts and then summarised with `to_genes(how)`.
`ValueError` when no id matches (the message names the rule tried), for an
invalid `key` or `level`, for a gene-level table asked for
`level="transcript"`, and for `key="gene_name"` at transcript level.

`to_genes` groups the transcripts by `transcripts.gene`. Counts and TPM sum.
The gene length is the TPM-weighted mean of its transcripts' lengths; where a
gene has no abundance in a sample it takes the geometric mean of its lengths
in the other samples, and where it has none anywhere the plain mean of its
transcripts' lengths. A gene with no quantified transcript is NaN. `how` (one
of `HOW`) sets the counts:

| `how` | Gene counts | tximport |
|---|---|---|
| `"counts"` | the summed transcript counts | `countsFromAbundance="no"` |
| `"scaled_tpm"` | gene TPM rescaled per sample to the summed-count library size | `"scaledTPM"` |
| `"length_scaled_tpm"` | gene TPM × the gene's mean length over samples, then rescaled the same way | `"lengthScaledTPM"` |

The per-sample totals of the rescaling ignore NaN, so a gene with no
quantified transcript leaves the other genes' counts unchanged. On salmon,
RSEM and kallisto sets the gene tables equal `summarizeToGene`'s to rounding
under each `how`; an RSEM effective length below 1 stays as the file gives it,
where tximport's importer raises it to 1, so those lengths differ
([benchmarks]({{ '/benchmarks/' | relative_url }}#real-expression)). `to_genes`
raises `ValueError` without a `Genes` alignment at transcript level, for `how`
not in `HOW`, without `counts` and `tpm` layers (for the two TPM modes), and
without `length` (for `"length_scaled_tpm"`).

```python
U = Expression.make(files, verbose=False)
U.align(genes=genes, level="transcript", verbose=False)
# -> Expression(4 transcripts × 6 samples, layers=[counts, tpm, length], aligned to genes.transcripts)
T = Expression.make(files, genes=genes, level="transcript", verbose=False)
T.to_genes(how="counts", verbose=False).counts
# -> array([[150., 160., 170., 300., 310., 275.],
#           [300., 280., 310.,   0.,   0., 160.],
#           [  0.,   0.,   0.,   0.,   0.,   0.]])
T.to_genes(how="counts", verbose=False).length.round(3)
# -> array([[1872.408, 1807.398, 1900.234, 2234.001, 2293.408, 2229.889],
#           [ 620.   ,  625.   ,  630.   ,  629.931,  629.931,  645.   ],
#           [9632.5  , 9632.5  , 9632.5  , 9632.5  , 9632.5  , 9632.5  ]])
T.to_genes(verbose=False).counts.round(3)
# -> array([[157.866, 172.517, 178.762, 300.   , 310.   , 269.14 ],
#           [292.134, 267.483, 301.238,   0.   ,   0.   , 165.86 ],
#           [  0.   ,   0.   ,   0.   ,   0.   ,   0.   ,   0.   ]])
Expression.make(files, genes=genes, strict=True, verbose=False)
# -> ValueError: 1 of 5 input ids match no transcript row (first: ['ERCC-00002']); strict=False keeps going
cre = gb.Loci.make("peaks.bed")
Expression.from_frame({"Geneid": ["chr1:900-1100", "chr1_1900_2100", "chr9:1-2"], "a.bam": [12, 3, 1]}, loci=cre, verbose=False)
# -> Expression(7 loci × 1 samples, layers=[counts], aligned to Loci(n=7))
Expression.from_frame({"Geneid": ["chr1:900-1100"], "a.bam": [12]}, loci="peaks.bed", verbose=False)
# -> TypeError: loci= must be a Loci; build one with Loci.make (a path) or Loci.from_frame (a table), got str
```

### Normalisation

| Method | Signature | Returns |
|---|---|---|
| `cpm` | `cpm(*, log=False, prior=2.0, norm=None, factors=None) -> ndarray` | Counts per million of the library size, as edgeR's `cpm`. `norm="tmm"` scales the library sizes by `tmm()`, `norm="size"` (or `"size_factors"`, `"deseq2"`) by `size_factors()`; `factors=` passes factors computed once. `log=True` adds a library-scaled prior count before `log2`, as `cpm(log=TRUE)`. |
| `log_cpm` | `log_cpm(*, prior=2.0, norm=None, factors=None) -> ndarray` | `cpm(log=True, ...)`. |
| `tmm` | `tmm(*, trim_lfc=0.3, trim_mag=0.05, ref=None, lib_size=None) -> ndarray` | edgeR's TMM factors (`calcNormFactors(method="TMM")`), one per sample, geometric mean 1. |
| `size_factors` | `size_factors() -> ndarray` | DESeq2's median-of-ratios size factors (`estimateSizeFactorsForMatrix`). |
| `filter_by_expr` | `filter_by_expr(group=None, *, lib_size=None, min_count=10, min_total_count=15, large_n=10, min_prop=0.7) -> bool array` | edgeR's `filterByExpr` mask over the rows; `group` is a `samples` column name or an array. |

Every method reads `counts` (`AttributeError` without it) and returns a new
array. NaN cells stay NaN; `tmm`, `size_factors` and `filter_by_expr` leave
out rows with any NaN. `cpm` raises `ValueError` for an unknown `norm` and
when both `norm` and `factors` are given; `tmm` raises `ValueError` when a
library size is not positive; `size_factors` raises `ValueError` when no row
is positive in every sample. The test suite pins every rule against edgeR and
DESeq2 on a reference matrix; on real count tables the factors, CPM and log-CPM
agree with edgeR and DESeq2 to rounding, and the kept-gene sets are identical
([benchmarks]({{ '/benchmarks/' | relative_url }}#real-expression)).

```python
E.lib_size, E.tmm().round(3), E.size_factors().round(3)
# -> (array([450., 440., 480., 300., 310., 435.]), array([0.711, 0.697, 0.703, 2.025, 2.025, 0.701]),
#     array([0.709, 0.775, 0.803, 1.347, 1.392, 1.209]))
E.cpm().round(1)[0], E.log_cpm(norm="tmm").round(2)[1]
# -> (array([ 350813.4,  392083. ,  372421.3, 1000000. , 1000000. ,  618711.6]),
#     array([19.8 , 19.73, 19.76, 12.21, 12.21, 19.05]))
E.filter_by_expr("condition"), E.filter_by_expr()
# -> (array([ True,  True, False]), array([ True, False, False]))
```

### Lookups and subsets

| Name | Returns | One line |
|---|---|---|
| `E.row(key)` | `int` | The row of a key; `KeyError` otherwise. |
| `E.get(key, layer=None)` | `Series` | One feature over the samples, from `layer` (default layer); a copy. |
| `E['TP53']` | `Series` | `get(key)`. |
| `E[['TP53', 'MYC']]` | `DataFrame` | Several features × samples, default layer. |
| `E[i]` | `Series` | Row `i` of `X` (negative rows allowed; `IndexError` out of range); a copy. |
| `E.lookup(keys, values=None, *, layer=None, agg="mean", missing=nan)` | `ndarray` | One value per key: `values` (one per row; default `agg` of `layer` over the samples, NaN ignored) at the key's row, `missing` for an unknown, `None` or empty key. |
| `E[mask]`, `E[rows]`, `E[a:b]`, `E.take(idx)` | `Expression` | A row subset in `idx` order; the alignment is dropped (`rows=None`), ids and names stay. |
| `E[:, s]`, `E.take_samples(s)` | `Expression` | A sample subset (name, names, bool mask or Series, positions, slice) in `s` order; the alignment is kept. |
| `E[r, s]` | `Expression` | `take(r)` then `take_samples(s)`. |
| `key in E`, `for id in E` | `bool`, `str` | Membership; iterate the ids. |

A key resolves in this order. On a gene-level table aligned to a `Genes`, the
`Genes` lookup rules apply: an exact `gene_id`, then `gene_name` ignoring case
and `gene_id` ignoring case and version; two or more candidates raise
`KeyError` listing them (`lookup` too), and no candidate falls through. On a
table aligned to a `Loci`, the uid. Otherwise the first row with that id,
else the first with that gene name. A key that matches nothing raises
`KeyError` (with up to three close matches on a gene-level `Genes`-aligned
table). `key in E` is `True` for a key with two or more `Genes` candidates,
although `E[key]` raises. A 2-tuple is always `(rows, samples)`; use a list
for several keys.

```python
E["GENE_A"].round(2).tolist(), E["gene_a"].name, E[["GENE_A", "G2"]].shape
# -> ([157.87, 172.52, 178.76, 300.0, 310.0, 269.14], 'gene_a', (2, 6))
E.get("GENE_B", "tpm").round(1).tolist()
# -> [824756.8, 793282.9, 822351.9, 0.0, 0.0, 623464.7]
E.lookup(["GENE_C", "", "nope", "GENE_A"]), E.lookup(["GENE_B", "GENE_A"], E.tpm.mean(axis=1))
# -> (array([  0.        ,          nan,          nan, 231.38071973]), array([510642.7322565 , 411571.04314533]))
E[:, E.samples.condition == "KO"]
# -> Expression(3 genes × 3 samples, layers=[counts, tpm, length], aligned to genes.genes)
E[E.counts.mean(axis=1) > 100]
# -> Expression(2 genes × 6 samples, layers=[counts, tpm, length])
E.row("G3"), "GENE_B" in E, list(E)
# -> (2, True, ['G1', 'G2', 'G3'])
```

### Conversions and persistence

| Method | Signature | One line |
|---|---|---|
| `to_pandas` | `to_pandas(layer=None, *, long=False) -> DataFrame` | The wide table of `layer` (default layer): id column, `gene_name`, one column per sample. `long=True` gives one row per (feature, sample) with the sample metadata joined on. |
| `to_arrow` | `to_arrow(layer=None) -> pyarrow.Table` | The wide table; NaN stays NaN. The Arrow / dataframe / narwhals protocols read `to_arrow()`. |
| `to_polars` | `to_polars(layer=None) -> polars.DataFrame` | `pl.from_arrow(to_arrow(layer))`. |
| `save` | `save(path)` | Write a directory: `samples.parquet`, `features.parquet` (`id`, `gene_name`, `missing`), one `<layer>.parquet` per layer, and `meta.json`. |
| `head`, `tail` | `head(n=5)`, `tail(n=5) -> DataFrame` | First / last rows of `to_pandas()`. |
| `describe` | `describe(*, min_value=None) -> DataFrame` | One column `value`: rows, level, samples, layers, alignment, quantified rows, rows not quantified, input ids dropped, id rule, counts from, library size min / median / max; with `min_value`, also the rows `>= min_value` per sample, min / median / max. Alias `summary`. |

The id column is `gene_id`, `transcript_id` or `uid` when the table is
aligned at that level, else `id`. Ids must be strings for `to_arrow`,
`to_polars` and `save` (`pyarrow.ArrowTypeError` otherwise). `save` does not
store `rows`; `load` returns an unaligned table unless `genes=` / `loci=` is
given, and then re-aligns by the saved ids at the saved level.

```python
E.to_pandas().round(2)
# ->   gene_id gene_name    WT_1    WT_2    WT_3   KO_1   KO_2    KO_3
#    0      G1    GENE_A  157.87  172.52  178.76  300.0  310.0  269.14
#    1      G2    GENE_B  292.13  267.48  301.24    0.0    0.0  165.86
#    2      G3    GENE_C    0.00    0.00    0.00    0.0    0.0    0.00
E.to_pandas(long=True).columns.tolist()
# -> ['gene_id', 'gene_name', 'sample', 'counts', 'condition', 'batch']
import polars as pl
pl.DataFrame(E).shape, E.to_arrow().schema.names[:3]
# -> ((3, 8), ['gene_id', 'gene_name', 'WT_1'])
import os
E.save("expr")
sorted(os.listdir("expr"))
# -> ['counts.parquet', 'features.parquet', 'length.parquet', 'meta.json', 'samples.parquet', 'tpm.parquet']
Expression.load("expr"), Expression.load("expr", genes=genes)
# -> (Expression(3 genes × 6 samples, layers=[counts, tpm, length]),
#     Expression(3 genes × 6 samples, layers=[counts, tpm, length], aligned to genes.genes))
E.describe(min_value=100)
# ->                                                                                        value
#    rows                                                                                       3
#    level                                                                                   gene
#    samples                                                                                    6
#    layers                                                                   counts, tpm, length
#    aligned to                                                                       genes.genes
#    quantified rows                                                                            3
#    rows not quantified                                                                        0
#    input ids dropped                                                                          1
#    id rule                                    transcript_id, pipe header cut + version stripped
#    counts from                                                                length_scaled_tpm
#    library size min / median / max                                              300 / 438 / 480
#    rows >= 100 per sample min / median / max                                          1 / 2 / 2
```

---

## Module functions
{: .sec-navy }

The readers under `Expression.make`, for code that needs to know what a file
is before building a table.

| Name | Signature | One line |
|---|---|---|
| `sniff_format` | `sniff_format(path) -> dict` | `{'format', 'header', 'skip', 'sep', 'level'}` of a quantification file, read from its first lines (the schema of a parquet file). |
| `sample_name` | `sample_name(path) -> str` | The sample a per-sample file belongs to, from its path alone. |
| `read_table` | `read_table(path, *, strand="auto", sample=None)` | One file's content as an internal table object. |
| `LEVELS` | `('gene', 'transcript', 'loci')` | The row levels. |
| `HOW` | `('counts', 'scaled_tpm', 'length_scaled_tpm')` | The summarisation modes of `to_genes`. |

**`sniff_format`** returns `format` (`salmon`, `kallisto`, `rsem`,
`featurecounts`, `star`, `htseq`, `hpa` or `matrix`), whether there is a
`header`, the number of lines to `skip`, the separator `sep` (`" "` for a
whitespace-separated table, where a run of spaces and tabs is one separator),
and the `level` (`'gene'`, `'transcript'` or `None` when unknown). It takes
plain text, gzip, a zip with one member, or parquet. It raises `ValueError`
for an empty file, a file with no data line, a one-column matrix, a zip with
more than one member, and a compressed suffix other than gzip or zip.

**`sample_name`** returns the parent directory for `quant.sf`,
`quant.genes.sf` and `abundance.tsv` (salmon and kallisto layouts), the
prefix of `ReadsPerGene.out.tab` (STAR), else the file name with its format
suffixes (`.gz`, `.txt`, `.tsv`, `.csv`, `.counts`, `.genes.results`, ...)
removed. It reads no file and never returns an empty name.

**`read_table`** reads one file with polars and returns an object with `ids`
(object array), `names` (object array or `None`), `layers` (a dict of float64
`(n, k)` arrays), `samples` (a list), `level`, `fmt` and `notes` (format
notes, such as the STAR column picked, that `make` reports). It never prints
or warns. `strand` and `sample` (default `sample_name(path)`) are as in
`make`. It raises the `sniff_format` errors, and `ValueError` for an unknown
`strand`, a matrix with no numeric sample column, a file polars cannot read
(naming the file), and a Human Protein Atlas table with a repeated
(gene, sample) pair.

```python
sniff_format("salmon/WT_1/quant.sf")
# -> {'format': 'salmon', 'header': True, 'skip': 0, 'sep': '\t', 'level': 'transcript'}
sniff_format("counts.featureCounts.txt")
# -> {'format': 'featurecounts', 'header': True, 'skip': 1, 'sep': '\t', 'level': None}
sniff_format("hpa_tissue.tsv")
# -> {'format': 'hpa', 'header': True, 'skip': 0, 'sep': '\t', 'level': 'gene'}
sample_name("salmon/WT_1/quant.sf"), sample_name("star/KO_3.ReadsPerGene.out.tab"), sample_name("rsem/WT_2.isoforms.results")
# -> ('WT_1', 'KO_3', 'WT_2')
t = read_table("star/KO_3.ReadsPerGene.out.tab")
t.ids, list(t.layers), t.samples, t.level, t.fmt, t.notes
# -> (array(['G1', 'G2', 'G3'], dtype=object), ['counts'], ['KO_3'], None, 'star',
#     ['STAR strand=auto: reverse-stranded counts (column 4; the other strand has far fewer reads)'])
```

---
title: backends
parent: API Reference
layout: default
nav_order: 11
---

# `genomeblocks.backends`
{: .no_toc }

The objects of the engine layer that a user can hold: the bigWig handle
(pybigtools), the FASTA sources, and the motif `Library` and `Block`
(lightmotif). Each family has one engine and no call takes an engine
argument. The library opens these objects itself when you pass a path;
you open them yourself to read a file directly, or to pass one open
object to many calls. See [Backends]({{ '/backends/' | relative_url }}) for
which library does what and the rules each one follows.
{: .fs-5 .fw-300 }

```python
import numpy as np
import genomeblocks as gb
from genomeblocks.backends.bigwig import open_bigwig, PyBigToolsHandle
from genomeblocks.backends.fasta import open_fasta, read_fasta, IndexedSource, MemorySource
from genomeblocks.backends.motifs import Library, Block, load_motifs, threshold_from_pvalue, write_meme
```

| Module | Names | Top-level |
|---|---|---|
| `backends.bigwig` | `open_bigwig`, `PyBigToolsHandle` | |
| `backends.fasta` | `open_fasta`, `read_fasta`, `IndexedSource`, `MemorySource` | `gb.read_fasta` |
| `backends.motifs` | `Library`, `load_motifs`, `threshold_from_pvalue`, `write_meme`, `Block` | `gb.load_motifs` |

`Library`, `Block` and `load_motifs` are also importable from
`genomeblocks.motifs`. None of these objects is a context manager: call
`close()` on what you opened.

The examples use the small files of the test suite: `peaks.bed` (seven
intervals on chr1 and chr2), `signal.bw` (50-bp records every 100 bp on
chr1, nothing on chr2), `genome.fa` (chr1, 20 kb; chr2, 8 kb) and
`motifs.jaspar` (`M1` = ACGT, `M2` = GGAA).

## Table of contents
{: .no_toc .text-delta }

1. TOC
{:toc}

---

## `backends.bigwig`
{: .sec-green }

### `open_bigwig(src)`

```python
open_bigwig(src) -> PyBigToolsHandle
```

| `src` | Result |
|---|---|
| a `PyBigToolsHandle` | returned unchanged |
| an open pybigtools reader | wrapped in a handle that does not own it |
| a path (`str` or `os.PathLike`) | a new handle that owns the file |
| anything else | `TypeError` |

`PyBigToolsHandle(src)` takes a path or an open pybigtools reader and does
the same. Only a handle built from a path owns its file, and `close()`
closes owned files only, so a reader you wrapped stays open. Chromosome
names are taken as stored in the file: the naming check runs in the calls
that read through the handle (`signal`, `View.signal`, `browser`,
`igv_html`), not in its methods.

### `PyBigToolsHandle`

| Method | Returns |
|---|---|
| `h.chroms()` | `{chrom: size}` for every chromosome of the file header, with or without records. Built once and cached: the same dict on every call. |
| `h.summary()` | A new dict from the file header: `mean` and `max` of the values over every base with data, `n_bases_covered` and `n_zoom_levels`. No data block is read. |
| `h.stats_array(chrom, start, end, *, n_bins=1, stat="mean", missing=0.0)` | A new float64 array of `n_bins` values. |
| `h.values(chrom, start, end)` | A new float64 array of one value per base, NaN where there is no data, outside the chromosome, or on an unknown chromosome. |
| `h.close()` | Closes the file when the handle owns it; calling it twice is safe. Queries that need the file raise afterwards. |

`stats_array` arguments:

| Argument | Type, default | Meaning |
|---|---|---|
| `chrom` | `str` | Chromosome name as stored in the file. |
| `start`, `end` | `int` | Window `[start, end)`; it may extend past the chromosome. |
| `n_bins` | `int`, `1` | Bin `b` covers `[start + floor(n·b/n_bins), start + floor(n·(b+1)/n_bins))`, `n = end − start`. |
| `stat` | `str`, `"mean"` | `mean`, `min`, `max`, `sum`, `std` (population), or `coverage` / `cov` (the fraction of the bin's bases with data). |
| `missing` | `float`, `0.0` | Value of a bin without data. |

Every statistic is base-exact and taken over the bases of the bin that have
data. When the window lies inside the chromosome and `n_bins` divides its
length, `mean`, `min`, `max`, `sum` and `coverage` come from one pybigtools
call; every other window, and every `std`, is reduced from per-base values
by the same bin rule. `ValueError` for an unknown `stat` and for
`n_bins < 1`; `values` raises `ValueError` for `start > end`.

```python
h = open_bigwig("signal.bw")
type(h).__name__, h.chroms()
# -> ('PyBigToolsHandle', {'chr1': 20000})
h.summary()
# -> {'mean': 5.854394876178185, 'max': 9.974889755249023, 'n_bases_covered': 9950, 'n_zoom_levels': 1}
h.stats_array("chr1", 0, 1000, n_bins=5).round(3)
# -> array([5.08 , 1.259, 8.767, 7.013, 7.654])
h.stats_array("chr1", 0, 1000, n_bins=5, stat="coverage")        # 50 bp of data per 100 bp
# -> array([0.5, 0.5, 0.5, 0.5, 0.5])
h.values("chr1", 45, 55)                                         # data ends at base 50
# -> array([6.73265505, 6.73265505, 6.73265505, 6.73265505, 6.73265505,
#                  nan,        nan,        nan,        nan,        nan])
h.stats_array("chr9", 0, 100, n_bins=2, missing=np.nan)          # a chromosome the file lacks
# -> array([nan, nan])
h.stats_array("chr1", 0, 100, stat="median")
# -> ValueError: unknown stat 'median'; use mean, min, max, sum, std or coverage
h.close()
open_bigwig(object())
# -> TypeError: a bigWig track is a path, an open pybigtools reader or a PyBigToolsHandle, not object
```

---

## `backends.fasta`
{: .sec-green }

### `read_fasta(path)`

```python
gb.read_fasta(path: str | os.PathLike) -> dict[str, str]
```

Reads every record of a FASTA file into a new dict `{name: sequence}`, in
file order. The name is the first word of the header line; the sequence
keeps its case. A suffix `.gz` or `.bgz` (any case) is read with gzip. A
repeated name keeps the later record; a missing file raises
`FileNotFoundError`.

### `open_fasta(src)`

```python
open_fasta(src) -> IndexedSource | MemorySource
```

| `src` | Result |
|---|---|
| a FASTA source | returned unchanged |
| a mapping of `str` values (`{chrom: str}`) | a `MemorySource` sharing the mapping; a value of another type (bytes, a `SeqRecord`) raises `TypeError` naming its key |
| a path ending in `.gz` or `.bgz` (any case) | a `MemorySource`: the file is read whole |
| any other path | an `IndexedSource`, which owns the file |
| anything else | `TypeError` (pysam, pyfaidx and Biopython objects included) |

`Genome.from_fasta`, `Locus.sequence`, `Loci.sequences`, `Loci.gc`,
`Loci.to_fasta`, `scan_motifs_matrix` and `browser(reference=)` read
through `open_fasta`. A source they open from a path is closed before they
return; a source or dict you pass is left open.

### The source interface

| Method | Returns |
|---|---|
| `src.sizes()` | `{chrom: length}` in record order. |
| `src.fetch(chrom, start, end)` | The bases of `[start, end)` as a `str`, case kept, `end` clipped to the record (`''` past its end). `ValueError` for `start < 0` or `start > end`; `KeyError` for an unknown chromosome. |
| `src.fetch_many(chroms, starts, ends)` | A list of `str`, one per window. |
| `src.close()` | Releases what the source opened; calling it twice is safe. |

**`IndexedSource(path)`** reads an uncompressed FASTA through its samtools
`.fai` index and a read-only memory map, so only the requested bytes are
read. `<path>.fai` is used when it is not older than the FASTA; otherwise
the index is built in the constructor and written next to the file (kept in
memory when it cannot be written). Every line of a record but the last must
have one length: otherwise the constructor raises `ValueError` suggesting
`seqkit seq -w 60` or a `MemorySource`. A `.gz` / `.bgz` path raises
`ValueError`. Attribute `index`: `{name: (length, byte offset, line bases,
line width)}`. After `close()`, `fetch` raises `ValueError` and `sizes()`
still works.

**`MemorySource(src)`** holds a `{chrom: str}` mapping as `d`: a mapping
you pass is shared, not copied; a path is read with `read_fasta`.
`sizes()` is cached on its first call. `close()` does nothing.

```python
d = gb.read_fasta("genome.fa")
list(d), len(d["chr1"])
# -> (['chr1', 'chr2'], 20000)
src = open_fasta("genome.fa")
type(src).__name__, src.sizes()
# -> ('IndexedSource', {'chr1': 20000, 'chr2': 8000})
src.fetch("chr1", 1000, 1012), src.fetch_many(["chr1", "chr2"], [5000, 0], [5012, 4])
# -> ('ACGTACGTACGT', ['GGAAGGAAGGAA', 'ATGT'])
src.fetch("chr1", 19_995, 20_100)                         # clipped to the record
# -> 'ATCTG'
src.fetch("chr1", -1, 10)
# -> ValueError: window [-1, 10) needs 0 <= start <= end
src.close()
m = open_fasta({"chr1": "acgtACGT"})
type(m).__name__, m.fetch("chr1", 2, 6)
# -> ('MemorySource', 'gtAC')
open_fasta({"chr1": b"ACGT"})
# -> TypeError: a FASTA mapping holds str sequences; 'chr1' holds bytes
gb.Genome.from_fasta("genome.fa")
# -> Genome(2 chroms: chr1, chr2)
```

---

## `backends.motifs`
{: .sec-green }

Motifs are held as `(W × 4)` count matrices with columns A C G T, whatever
they were read from, and scanned with lightmotif. Each motif is scored with
one log-odds matrix, `log2((count + p) / (total + 4p) / 0.25)` with
`p = pseudocount`, computed in float32 in lightmotif's summation order.

### `load_motifs(src, format="jaspar")`

```python
gb.load_motifs(src, format: str = "jaspar") -> Library
```

| `src` | Result |
|---|---|
| a `Library` | returned itself |
| a path (`.gz` too) | parsed by `format`: `jaspar` (raw or bracketed counts), `jaspar16` (bracketed), `transfac`, `uniprobe` or `meme` |
| a `{name: matrix}` dict | counts or probabilities, `(W, 4)` or `(4, W)`; rows summing to 1 are scaled to 100 sites |
| one array, or a list of arrays | as the dict, named `motif1`, `motif2`, … |
| Biopython `Bio.motifs.Motif` objects, lightmotif motifs | their counts |

It returns a new `Library` unless `src` is one. `ValueError` for an
unknown `format`, for a file in which the format finds no motif, and for a
malformed matrix; `FileNotFoundError` for a missing path.

### `Library`

```python
Library(names, counts, descriptions=None, *, pseudocount=0.1)
```

A table of motifs with the columns `name`, `description`, `width` and
`consensus`. The three lists must have one length and every matrix the
shape `(W, 4)`, or the constructor raises `ValueError`. Count matrices are
read-only: an array you pass is copied once unless it already is a
read-only float64 array.

| Member | Returns |
|---|---|
| `len(lib)`, `lib.shape`, `lib.columns` | the number of motifs; `(n, 4)`; `['name', 'description', 'width', 'consensus']` |
| `lib.names`, `lib.descriptions`, `lib.counts`, `lib.pseudocount` | the lists and the pseudocount (settable) |
| `lib.widths` | an int64 array of motif widths |
| `lib[i]`, `lib["CTCF"]` | the count matrix itself (read-only). A name matches exactly first, else as the one case-insensitive substring of the names and descriptions; several or no matches raise `KeyError`. |
| `for name in lib` | the names |
| `consensus(i)` | the most frequent base per position (ties to the first of A C G T) |
| `logodds(i)` | the `(W × 4)` log2-odds matrix, computed once and cached, read-only |
| `pfm(i, pseudo=0.01)` | a new `(4 × W)` probability matrix, rows A C G T |
| `indices(motifs=None, match="substring")` | positions of the motifs named, in library order; `"substring"` is case-insensitive over names and descriptions, `"exact"` compares names. Queries that match nothing give one `UserWarning`. |
| `select(motifs=None, match="substring")`, `take(idx)` | a new `Library` sharing the count and cached log-odds arrays |
| `factors(annotation=None)` | a frame `row`, `name`, `factor`: the transcription factors the motif file names (JASPAR headers, split on `::`), or the HOCOMOCO v11 annotation table given as `annotation` |
| `to_pandas()`, `to_arrow()`, `head()`, `tail()`, `describe()` | the motif table, and the Arrow / dataframe protocols |
| `to_meme(path, pseudo=0.01)`, `to_jaspar(path)` | write the library as MEME probabilities or bracketed JASPAR counts |

```python
lib = gb.load_motifs("motifs.jaspar")
lib, lib.shape
# -> (Library(2 motifs: M1, M2), (2, 4))
lib.to_pandas()
# ->   name description  width consensus
#    0   M1         TFA      4      ACGT
#    1   M2         TFB      4      GGAA
lib["M1"]
# -> array([[10.,  0.,  0.,  0.],
#           [ 0., 10.,  0.,  0.],
#           [ 0.,  0., 10.,  0.],
#           [ 0.,  0.,  0., 10.]])
lib.widths, lib.consensus(1), lib.pfm(0).shape
# -> (array([4, 4]), 'GGAA', (4, 4))
lib.logodds(0).round(2)
# -> array([[ 1.96, -4.7 , -4.7 , -4.7 ],
#           [-4.7 ,  1.96, -4.7 , -4.7 ],
#           [-4.7 , -4.7 ,  1.96, -4.7 ],
#           [-4.7 , -4.7 , -4.7 ,  1.96]])
lib.select("TF"), lib.select("M1", match="exact"), lib.indices("tfb"), lib.take([1])
# -> (Library(2 motifs: M1, M2), Library(1 motifs: M1), [1], Library(1 motifs: M2))
lib.factors()
# ->    row name factor
#    0    0   M1    TFA
#    1    1   M2    TFB
lib["M1"][0, 0] = 5
# -> ValueError: assignment destination is read-only
lib.to_meme("lib.meme"); lib.to_jaspar("lib.jaspar")
gb.load_motifs("lib.meme", format="meme"), gb.load_motifs("lib.jaspar", format="jaspar16")
# -> (Library(2 motifs: M1, M2), Library(2 motifs: M1, M2))
gb.load_motifs({"X": np.array([[10, 0, 0, 0], [0, 10, 0, 0]])}), gb.load_motifs([np.eye(4)])
# -> (Library(1 motifs: X), Library(1 motifs: motif1))
gb.load_motifs("motifs.jaspar", format="nope")
# -> ValueError: unknown motif format 'nope'; use one of jaspar, jaspar16, transfac, uniprobe, meme
```

### `threshold_from_pvalue` and `write_meme`

```python
threshold_from_pvalue(lo_matrix, pvalue: float, *, resolution: float = 1e-3) -> float
write_meme(pfms: dict, path: str, *, alphabet="ACGT", bg=(0.25, 0.25, 0.25, 0.25))
```

`threshold_from_pvalue` returns the smallest score `s` on a
`resolution`-bit grid with `P(score ≥ s) ≤ pvalue` under a uniform
background, from the exact score distribution of the log-odds matrix. When
no score is that rare (a 4-mer at `p < 4⁻⁴`) it returns `inf`, so the motif
has no hit. `scan_motifs_matrix(pvalue=)` computes each motif's cutoff once
per library and p-value. `write_meme` writes `{name: (4 × W) probability
matrix}` in MEME minimal format.

```python
for p in (0.1, 0.01, 1e-3):
    print(p, threshold_from_pvalue(lib.logodds(0), p))
# -> 0.1 -5.4830000000000005
#    0.01 1.175
#    0.001 inf                  # a 4-mer: no window is that rare
```

### `Block`

```python
Block(seqs: Sequence[str])
```

The scanning unit behind `scan_motifs_matrix`. The windows are upper-cased;
empty windows and windows holding letters other than A C G T N are dropped
(the second kind with one `UserWarning` giving their count), and the rest
are laid end to end in `text`. Each motif is scanned once over the whole
text and the hits are split back per window; a hit that would straddle two
windows is dropped, so per-window results equal scanning each window alone.
A placement that covers an `N` never hits.

| Member | Returns |
|---|---|
| `n` | the number of input windows, dropped ones included |
| `rows`, `offsets` | read-only int64 arrays: input row of each kept window, and the start of each kept window in `text` (one more entry than `rows`) |
| `text` | the upper-cased kept windows, joined |
| `hits(mat, threshold, both=False)` | `(rows, pos, strand)`: input row, 0-based position in the window and strand (0 `+`, 1 `−`) of every hit of a `(W × 4)` log-odds matrix; `both` also scans its reverse complement. All `+` hits come first; within a strand the order is lightmotif's, so sort when order matters. |
| `counts(mat, threshold, both=False)` | an int64 array of hits per input window (0 for dropped windows) |

`hits` and `counts` raise `ValueError` for a `threshold` at or below the
lowest score the motif can reach (every position would be a hit), and
return no hit for `threshold = inf`.

```python
cre = gb.Loci.make("peaks.bed")
seqs = cre.sequences("genome.fa", r=50)                   # seven 100-bp windows
blk = Block(seqs)
blk.n, len(blk.text), blk.offsets
# -> (7, 700, array([  0, 100, 200, 300, 400, 500, 600, 700]))
r, p, s = blk.hits(lib.logodds(0), 7.0, both=True)        # ACGT is its own reverse complement
o = np.lexsort((p, r, s))
r[o], p[o], s[o]
# -> (array([0, 0, 0, 5, 0, 0, 0, 5]), array([50, 54, 58, 44, 50, 54, 58, 44]), array([0, 0, 0, 0, 1, 1, 1, 1], dtype=int8))
blk.counts(lib.logodds(0), 7.0, both=True)
# -> array([6, 0, 0, 0, 0, 2, 0])
blk.counts(lib.logodds(0), -100.0)
# -> ValueError: threshold -100 is at or below -18.8018, the lowest score this motif can reach: every position would be a hit
Block(["ACGTNACGT", "", "ACRT"]).rows                      # an empty window and an IUPAC window are dropped
# -> UserWarning: 1 window(s) hold characters other than A C G T N; they count 0
#    array([0])
```

---

## `backends.tables`
{: .sec-green }

The polars reader behind `Loci.make`, `Pairs.make` and the other text
readers: it parses the requested columns of a tab-separated file into numpy
arrays (positions int64, the rest strings), after the leading `#`, `track`
and `browser` lines. It is internal to those readers; read a table with a
header row through `Loci.from_frame(polars.read_csv(path, separator="\t"))`.

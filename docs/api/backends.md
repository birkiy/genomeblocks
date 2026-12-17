---
title: backends
parent: API Reference
layout: default
nav_order: 11
---

# `genomeblocks.backends`
{: .no_toc }

The parts of the engine layer that a user can hold or call. They are the
bigWig handle (pybigtools), the contact matrix handle (h5py), the read-pairs
handle (pyarrow), the FASTA sources and the VCF reader (polars).
Each family has one engine and no call takes an engine argument. The library
opens these objects itself when you pass a path; you open them yourself to
read a file directly, or to pass one open object to many calls. See [Backends]({{ '/backends/' | relative_url }}) for
which library does what and the rules each one follows.
{: .fs-5 .fw-300 }

```python
import numpy as np
import genomeblocks as gb
from genomeblocks.backends.bigwig import open_bigwig, PyBigToolsHandle
from genomeblocks.backends.cooler import open_cooler, CoolerHandle, write_cool, is_cooler
from genomeblocks.backends.readpairs import open_read_pairs, ReadPairsHandle, is_read_pairs
from genomeblocks.backends.fasta import open_fasta, read_fasta, IndexedSource, MemorySource
from genomeblocks.backends.tables import read_vcf, read_vcf_records, vcf_samples
```

| Module | Names | Top-level |
|---|---|---|
| `backends.bigwig` | `open_bigwig`, `PyBigToolsHandle` | |
| `backends.cooler` | `open_cooler`, `CoolerHandle`, `write_cool`, `is_cooler` | |
| `backends.readpairs` | `open_read_pairs`, `ReadPairsHandle`, `is_read_pairs` | |
| `backends.fasta` | `open_fasta`, `read_fasta`, `IndexedSource`, `MemorySource` | `gb.read_fasta` |
| `backends.tables` | `read_vcf`, `read_vcf_records`, `vcf_samples` | |

A `CoolerHandle` is a context manager, and a `ReadPairsHandle` holds no open
file. The other objects are neither, so call `close()` on what you opened.

The examples use the small files of the test suite: `peaks.bed` (seven
intervals on chr1 and chr2), `signal.bw` (50-bp records every 100 bp on
chr1, nothing on chr2) and `genome.fa` (chr1 of 20 kb, chr2 of 8 kb).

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
names are taken as stored in the file, and the methods run no naming check.
The calls that read through a handle run it (`Loci.measure` and the other `measure` and `profile` calls,
`Genes.promoter_signal`, `Genes.select_isoforms`).

### `PyBigToolsHandle`

| Method | Returns |
|---|---|
| `h.chroms()` | `{chrom: size}` for every chromosome of the file header, with or without records. Built once and cached: the same dict on every call. |
| `h.summary()` | A new dict from the file header: `mean` and `max` of the values over every base with data, `n_bases_covered` and `n_zoom_levels`. No data block is read. |
| `h.stats_array(chrom, start, end, *, n_bins=1, stat="mean", missing=0.0)` | A new float64 array of `n_bins` values. |
| `h.stats_windows(chroms, starts, ends, *, n_bins=1, stat="mean", missing=0.0, workers=None)` | A new float64 array of windows by `n_bins`: row `i` is `stats_array` of window `i`, bit for bit. |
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

`stats_windows` takes one chromosome, start and end per window and the
arguments of `stats_array`. It reads the windows grouped by chromosome and in
order, reads a run of adjacent windows of one width with one binned call, and
with `workers > 1` reads in that many processes, each opening the file by its
path. `workers=None` (the default) chooses the number as
[Parallel reading]({{ '/api/handles/' | relative_url }}#parallel-reading) describes, and one process for a handle
of an open pybigtools reader. Every bin is computed by pybigtools from the records under it alone, so
the result does not depend on the runs or on `workers`. Calls from several threads that read in
processes take turns, one pool of processes at a time. A window on a
chromosome the file lacks is `missing`. `workers > 1` on a handle of an open
pybigtools reader raises `ValueError`, and so does `workers < 1`.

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
h.stats_windows(["chr1", "chr1", "chr9"], [0, 50, 0], [100, 100, 100], missing=np.nan)[:, 0].round(3)
# -> array([6.733,   nan,   nan])                                  # [50, 100) holds no data
h.stats_array("chr1", 0, 100, stat="median")
# -> ValueError: unknown stat 'median'; use mean, min, max, sum, std or coverage
h.close()
open_bigwig(object())
# -> TypeError: a bigWig track is a path, an open pybigtools reader or a PyBigToolsHandle, not object
```

---

## `backends.cooler`
{: .sec-green }

The reader behind a contact matrix handle, `gb.Contacts.read("x.mcool")`. It reads `.cool` and `.mcool`
files with h5py. A cooler stores one matrix as its non-zero pixels
`(bin1, bin2, count)` sorted by bin, the bins numbering the genome
chromosome by chromosome. `measure` opens the file, finds the bin of
each row's midpoint and reads the pixels it needs.

### `open_cooler(path, resolution=None)`

```python
open_cooler(path, resolution=None) -> CoolerHandle
```

| `path` | The matrix opened |
|---|---|
| a `.cool` file | Its one matrix. A `resolution` that is not its bin size raises `ValueError`. |
| an `.mcool` file | The matrix at `resolution`. It may be left out when the file holds one resolution. Otherwise `ValueError` names the resolutions the file holds. |
| `"file.mcool::resolutions/5000"` | The group named after `::`. |

A missing file raises `FileNotFoundError`, and a file that is not a cooler
raises `ValueError`. Only coolers with bins of one size are read. Variable-size
bins raise `ValueError`.

### `CoolerHandle`

| Member | Returns |
|---|---|
| `h.path`, `h.resolution`, `h.resolutions` | The file, the bin size of the open matrix and every bin size the file holds. |
| `h.chroms()` | `{chrom: size}` in the order of the file. |
| `h.n_bins` | The number of bins of the matrix. |
| `h.columns` | The columns of the bin table other than `chrom`, `start` and `end`. These are the balancing weights. |
| `h.bins(loci)` | `(bins, lacking)`. The bin of each row's midpoint, numbered over the whole genome, and the chromosome names of `loci` that the file lacks. A row on such a chromosome gets -1, and a midpoint past the end of its chromosome falls in the chromosome's last bin. Names in another style than the file's raise `ValueError` naming `Loci.rename_chroms`. |
| `h.pixels(bin1, bin2, *, balance=False)` | A new float64 array with the value of pixel `(bin1[k], bin2[k])` for every `k`. |
| `h.close()` | Closes the file. `with open_cooler(...) as h:` closes it on leaving the block. |

`pixels` follows these rules.

- **Raw.** With `balance=False` the value is the stored count, and 0 where
  no pixel is stored.
- **Balanced.** `balance=True` multiplies the count by the `weight` of the
  two bins. A string names another column of the bin table. The columns
  named `KR`, `VC` and `VC_SQRT` (hic2cool's names) divide the count instead.
  A bin without a valid weight, 0, negative, infinite or NaN, gives NaN.
  A column the bin table lacks raises `ValueError`.
- **Off the file.** A negative bin gives NaN. A bin past the last one raises
  `ValueError`.
- **Symmetric.** The order of the two bins does not matter.
- **Reads.** Only the matrix rows that hold a wanted pixel are read, in
  bounded pieces, and no pixel is read twice.

### `write_cool`

```python
write_cool(path, sizes, resolution, bin1, bin2, count, *, weight=None) -> str
```

A small writer of fixed-bin coolers for tests, examples and toy data. It
returns `path`.

| Argument | Meaning |
|---|---|
| `path` | A `.cool` file, written anew. `"file.mcool::resolutions/5000"` writes into a group of a file, so several calls build an `.mcool`. A group that holds a matrix already raises `ValueError`. |
| `sizes` | `{chrom: size}`. The bins number the genome chromosome by chromosome in that order, each chromosome in steps of `resolution`. |
| `resolution` | The bin size in bases. |
| `bin1`, `bin2`, `count` | One pixel per entry. The two bins are stored in ascending order, and pixels given twice are summed. Integer counts are stored as int32, others as float64. A bin outside the genome raises `ValueError`. |
| `weight` | One balancing weight per bin, stored as the bin-table column `weight`. |

### `is_cooler(x)`

`True` for a path (`str` or `os.PathLike`) that ends in `.cool` or `.mcool`,
any case, with or without a `::group` suffix. This is how `gb.Contacts.read` and `measure` tell a
contact matrix handle from other paths. The file is not opened.

```python
sizes = {"chr1": 20_000, "chr2": 8_000}                    # 10 + 4 bins of 2 kb
w = np.full(14, 0.5)
w[12] = np.nan                                             # one bin without a weight
write_cool("toy.mcool::resolutions/2000", sizes, 2000, [0, 1, 10, 0], [2, 5, 12, 10], [7, 4, 3, 1], weight=w)
write_cool("toy.mcool::resolutions/4000", sizes, 4000, [0, 0, 5], [1, 2, 6], [9, 4, 3])
open_cooler("toy.mcool")
# -> ValueError: toy.mcool holds several resolutions: pass resolution= one of 2000, 4000
h = open_cooler("toy.mcool", resolution=2000)
h, h.resolutions, h.n_bins, h.columns
# -> (CoolerHandle('toy.mcool', resolution=2000, 2 chroms), [2000, 4000], 14, ['weight'])
h.chroms()
# -> {'chr1': 20000, 'chr2': 8000}
bins, lacking = h.bins(gb.Loci.read("peaks.bed"))         # the seven peaks
bins, lacking
# -> (array([ 0,  1,  2,  5,  5, 10, 12]), [])
h.pixels(bins[[0, 1, 5]], bins[[2, 3, 6]])               # three peak pairs
# -> array([7., 4., 3.])
h.pixels([2, 5, -1], [0, 0, 0])                           # either order; 0 when not stored; NaN off the file
# -> array([ 7.,  0., nan])
h.pixels([0, 10], [2, 12], balance=True)                  # 7 * 0.5 * 0.5; bin 12 has no weight
# -> array([1.75,  nan])
h.pixels([0], [1], balance="KR")
# -> ValueError: toy.mcool: no bin-table column 'KR' to balance with (columns: weight)
h.close()
with open_cooler("toy.mcool::resolutions/4000") as h:
    print(h.resolution, h.n_bins, h.pixels([0, 1], [1, 0]))
# -> 4000 7 [9. 9.]
is_cooler("toy.mcool::resolutions/4000"), is_cooler("TOY.COOL"), is_cooler("signal.bw")
# -> (True, True, False)
```

---

## `backends.readpairs`
{: .sec-green }

The reader behind a read-pairs handle, `gb.Contacts.read("x.allValidPairs")`: the valid pairs of a Hi-C
or HiChIP run, as `.pairs` and `.allValidPairs` files, gzipped or not.
`measure` counts the read pairs between two rows straight from the
file, at base-pair resolution, with no bins. The text is streamed once, in
blocks, with pyarrow's CSV reader, reading only the chromosome and position
columns, and every end is placed with one bisect on one flat genome axis.

### `open_read_pairs(path, columns=None)`

```python
open_read_pairs(path, columns=None) -> ReadPairsHandle
```

Reads the header and the first data line, and decides the layout. Lines
that start with `#` at the top are header.

| The file | Its columns |
|---|---|
| a `#columns:` header line, as 4DN `.pairs` files have | the columns it names `chr1` (or `chrom1`), `pos1`, `chr2` and `pos2`. A header without them raises `ValueError`. |
| no `#columns:` line | the one layout among three that fits the strand and integer fields of the first data line: HiC-Pro allValidPairs (`read chr1 pos1 strand1 chr2 pos2 strand2 ...`), Juicer medium (`read strand1 chr1 pos1 frag1 strand2 chr2 pos2 frag2 ...`, the strands `+`/`-` or `0`/`16`) or 4DN pairs (`readID chr1 pos1 chr2 pos2 strand1 strand2 ...`). A line that fits none, or more than one, raises `ValueError`. |
| `columns=(chrom1, pos1, chrom2, pos2)` | those 0-based column numbers, for any other layout. |

Every data line must then hold as many fields as the first and an integer
in each position column, or the count raises `ValueError`, so a wrong
layout raises and does not miscount. A missing file raises
`FileNotFoundError`, and a file without a data line raises `ValueError`.

### `ReadPairsHandle`

| Member | Returns |
|---|---|
| `h.path`, `h.layout`, `h.columns` | The file, the layout (`"HiC-Pro"`, `"juicer"`, `"4DN"`, `"#columns"` or `"given"`) and the 0-based columns of chrom1, pos1, chrom2 and pos2. |
| `h.count(a, i, j, *, flank, min_distance=1000, b=None, block_size=16777216)` | `(counts, lacking)`. A new float64 array with the number of read pairs between row `i[k]` of `a` and row `j[k]` of `b` (`a` unless given) for every `k`, and the chromosome names of the rows on which no read lies. |

`count` follows these rules.

- **Ends.** A read pair has two ends of one base each. Position `pos` of the
  file is the 0-based base `pos - 1`.
- **Rows.** An end belongs to the row that holds it, else to the nearest
  row within `flank` bases, else to no row. The distance is how far the
  row must grow to hold the end, `start - p` for a row to the right of base
  `p` and `p - end + 1` for a row to its left, and a tie goes to the left
  row. `flank` has no default, and `flank=0` counts inside the rows only.
- **Every row competes.** Rows in no pair take ends too, so rows that
  overlap have no single owner for an end and raise `ValueError` naming the
  first two. Book-ended rows are fine.
- **One table.** The count of rows `i` and `j` is the number of read pairs
  with one end belonging to `i` and the other to `j`. A read pair counts for
  at most one pair of rows, nothing is shared or split, and a row paired
  with itself gets 0. A pair listed twice, or turned round, gets the count
  each time.
- **Two tables.** With `b`, an end is placed among the rows of `a` and,
  apart from that, among the rows of `b`. A read pair counts for `(i, j)`
  when one end belongs to row `i` of `a` and the other to row `j` of `b`, in
  either order, and once when both orders hold.
- **Short range.** A cis read pair whose ends are fewer than
  `min_distance` bases apart is left out. Trans read pairs count.
- **Raw.** A count is a number of read pairs. Nothing divides it.
- **Chromosomes.** Names in another style than the file's (`chr1` against
  `1`) raise `ValueError` naming `Loci.rename_chroms`; the check runs
  against the `#chromsize:` header lines when there are some, and against
  the names the reads carry as they are read. Rows on chromosomes no read
  lies on get 0, and their names are `lacking`.
- **One pass.** The file is read once per call, `block_size` bytes of text
  at a time. The counts do not depend on `block_size`. Ends on chromosomes
  without rows, and ends far from every row, are dropped before the
  bisects.

### `is_read_pairs(x)`

`True` for a path (`str` or `os.PathLike`) that ends in `.pairs` or
`.allValidPairs`, any case, with `.gz` or not. This is how `gb.Contacts.read` and `measure` tell a
read-pairs handle from other paths. The file is not opened.

```python
from pathlib import Path
Path("toy.allValidPairs").write_text(                     # HiC-Pro: read chrom1 pos1 strand1 chrom2 pos2 strand2
    "r1\tchr1\t1001\t+\tchr1\t5001\t-\n"                  # the first bases of rows 0 and 1
    "r2\tchr1\t1150\t+\tchr1\t5100\t-\n"                  # 50 bases right of row 0, inside row 1
    "r3\tchr1\t1050\t-\tchr1\t9050\t+\n"                  # rows 0 and 2
    "r4\tchr1\t1050\t+\tchr1\t1500\t-\n"                  # 450 bases apart: short range
    "r5\tchr1\t5100\t+\tchr2\t100\t+\n")                  # trans, to a chromosome without rows
rows = gb.Loci.from_records([("chr1", 1000, 1100), ("chr1", 5000, 5200), ("chr1", 9000, 9100)])
h = open_read_pairs("toy.allValidPairs")
h
# -> ReadPairsHandle('toy.allValidPairs', layout='HiC-Pro', columns=(1, 2, 4, 5))
h.count(rows, [0, 0, 1], [1, 2, 2], flank=100)
# -> (array([2., 1., 0.]), [])
h.count(rows, [0, 0, 1], [1, 2, 2], flank=0)               # inside the rows only
# -> (array([1., 1., 0.]), [])
h.count(gb.Loci.from_records([("chr1", 1000, 1100), ("chr1", 1050, 1200)]), [0], [1], flank=0)
# -> ValueError: rows 0 and 1 overlap (chr1:1000-1100 and chr1:1050-1200): an end in both has no single owner, so read pairs are counted on rows that do not overlap; merge them first
is_read_pairs("CM.allValidPairs"), is_read_pairs("CM.pairs.gz"), is_read_pairs("CM.mcool")
# -> (True, True, False)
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

`Assembly.from_fasta`, `Locus.sequence`, `Loci.sequences`, `Loci.gc` and
`Loci.to_fasta` read through `open_fasta`. A source they open from a path is closed before they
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
gb.Assembly.from_fasta("genome.fa")
# -> Assembly(2 chroms: chr1, chr2)
```

---

## `backends.tables`
{: .sec-green }

The polars reader behind `Loci.read`, `Pairs.read` and the other text
readers: it parses the requested columns of a tab-separated file into numpy
arrays (positions int64, the rest strings), after the leading `#`, `track`
and `browser` lines. It is internal to those readers; read a table with a
header row through `Loci.from_frame(polars.read_csv(path, separator="\t"))`.
BED, narrowPeak, broadPeak and bedGraph files go through it, and so do BEDPE
files.

### `read_vcf`

```python
read_vcf(path, keep=False) -> (chrom, pos, cols)
```

The records of a VCF (`.gz` and `.bgz` too) as three things. `chrom` is an
object array of chromosome names, `pos` the 1-based POS as int64, and `cols`
a dict of the kept columns as numpy arrays. `Loci.read` calls it for a VCF
path and builds the one-base rows `start = pos - 1`, `end = pos`. The `#`
header lines are skipped, and the `##INFO` lines give the INFO keys their
types.

`keep=False` reads positions only. A list names the columns to keep, and a
string names one. They are
`id`, `ref`, `alt`, `qual` and `filter` in lower case, and INFO keys spelled
as in the file. `keep=True` keeps the five fixed columns and every INFO key
the header declares, or every key the records use when it declares none. A
mapping keeps its keys and returns each column under the name given as its
value. The
types are those of the [`Loci.read` table]({{ '/api/loci/' | relative_url }}#construction).
An undeclared key is float64 when every value it has is a number, bool when
it only occurs as a flag, and text otherwise. FORMAT and the sample columns
are not read.

A key that the header does not declare and no record holds raises
`ValueError` listing the declared keys. So does a POS that is not an
integer, and a record too short to hold a kept column.

```python
from pathlib import Path
Path("calls.vcf").write_text("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
                             "chr1\t1001\trs1\tA\tG\t30\tPASS\tDP=12;DB\n"
                             "chr2\t521\t.\tG\tA\t.\tPASS\tDP=7\n")
chrom, pos, cols = read_vcf("calls.vcf", keep=["id", "qual", "DP", "DB"])
chrom, pos                                       # file order; Loci.read sorts
# -> (array(['chr1', 'chr2'], dtype=object), array([1001,  521]))
cols                                             # DP undeclared, all numbers: float64; DB a flag: bool
# -> {'id': array(['rs1', None], dtype=object), 'qual': array([30., nan]), 'DP': array([12.,  7.]), 'DB': array([ True, False])}
read_vcf("calls.vcf", keep=["AF"])
# -> ValueError: calls.vcf: no record has the INFO key 'AF'; the header declares: none
```

### `read_vcf_records`

```python
read_vcf_records(path, *, name=None, samples=None, genotypes="alt", keep=False, fields=None,
                 within=None, block_size=1 << 24) -> dict
```

The alleles of a VCF (`.gz` and `.bgz` too) as records, a dict of numpy
columns with one record per alternate allele that a sample carries.
`gb.Variants.read` calls it once per file, and its
[table]({{ '/api/records/' | relative_url }}#variants)
gives the columns, where each record stands, and the options. `name` is the
sample of every record, which `Variants.read` sets to the key of a mapping. With
`name` the file gives at most one sample column after `samples=`, or none, and
without it the file must have sample columns.

The file is read once, in pieces of about `block_size` bytes cut at line
ends, and the next piece is read on a thread while this one is parsed.
Within a piece the genotypes are scanned with numpy, one byte of every open
genotype at a time, and only the lines with a record are kept as text, so
memory follows the records and one piece, not the file. The FORMAT string
may change from line to line: the place of each key in `fields=` is looked
up once per distinct FORMAT string. The records do not depend on
`block_size`. Every line has the columns of the `#CHROM` line, or the
reading raises `ValueError`.

```python
Path("trio.vcf").write_text(
    "##fileformat=VCFv4.2\n"
    '##FORMAT=<ID=GT,Number=1,Type=String,Description="genotype">\n'
    '##FORMAT=<ID=AD,Number=R,Type=Integer,Description="reads per allele">\n'
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tP1\tP2\n"
    "chr1\t1001\trs1\tA\tG,T\t.\tPASS\t.\tGT:AD\t1/2:0,5,6\t0/0:9,0,0\n")
r = read_vcf_records("trio.vcf", fields="AD")
list(zip(r["sample"], r["alt"], r["dosage"].tolist(), r["AD_ref"].tolist(), r["AD_alt"].tolist()))
# -> [('P1', 'G', 1, 0, 5), ('P1', 'T', 1, 0, 6)]
```

`genotypes="missing"` reads the genotypes that hold no called allele instead,
one record per line and sample. Every allele of such a genotype is `.`, as in
`.`, `./.`, `.|.` and `./././.`. A genotype with one called allele, `./1` or
`./0`, is not missing. A missing genotype is not an allele, so it never
enters the `"alt"` records: whoever needs to tell "not called" from "no
variant" reads the missing genotypes as records of their own. Each genotype
of a file then gives an `"alt"` record, a `"missing"` record, or neither,
when its called alleles are all reference.

| Column | dtype | Value |
|---|---|---|
| `sample` | object | the sample column, or `name` |
| `chrom`, `start`, `end` | object, int64, int64 | the reference bases the line describes, `start = POS - 1` and `end = POS - 1 + len(REF)` |
| `pos` | int64 | POS as the file writes it |
| `ref` | object | REF as the file writes it |

There is no `alt`, `type`, `dosage` or `phased`. The columns that `keep=`
and `fields=` ask for come next. `keep=` may also name `alt`, the whole ALT
field as text (`"G,T"`). Every key is typed as `read_vcf` types a line, so a
`Number=A` or `Number=R` key, in INFO or FORMAT, stays text, and a FORMAT key
declared `Number=1` is typed by its `Type`. `samples=`, `name=`, `within=`
(tested on the interval above), the order of the records and the reading in
pieces are those of `"alt"`. A file without sample columns raises
`ValueError`, and so does any other value of `genotypes`.

```python
Path("gaps.vcf").write_text(
    "##fileformat=VCFv4.2\n"
    '##FORMAT=<ID=GT,Number=1,Type=String,Description="genotype">\n'
    '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="read depth">\n'
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tP1\tP2\tP3\n"
    "chr1\t1001\t.\tACT\tA\t.\tPASS\t.\tGT:DP\t./.:2\t0/1:30\t./1:4\n"
    "chr1\t2001\t.\tG\tC\t.\tPASS\t.\tGT:DP\t0/0:25\t.:0\t./.\n")
m = read_vcf_records("gaps.vcf", genotypes="missing", fields="DP")
list(zip(m["sample"], m["start"].tolist(), m["end"].tolist(), m["DP"].tolist()))
# -> [('P1', 1000, 1003, 2.0), ('P2', 2000, 2001, 0.0), ('P3', 2000, 2001, nan)]
```

### `vcf_samples`

```python
vcf_samples(path) -> list
```

The names of the sample columns of a VCF (`.gz` and `.bgz` too), as its
`#CHROM` line gives them, in file order, and `[]` for a file without sample
columns. A sample that carries no allele has no record, so the samples of a
cohort file are read here.

```python
vcf_samples("gaps.vcf")
# -> ['P1', 'P2', 'P3']
```

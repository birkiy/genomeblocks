---
title: Backends
parent: Advanced
layout: default
nav_order: 2
permalink: /backends/
---

# Backends
{: .no_toc }

The heavy work on genomeblocks tables runs on one library per family of
operations, chosen as the fastest and correct one. There is no engine
switch: no call takes an engine argument, and the answer of a call does not
depend on what else is installed. This page says which library does what,
the rules each one is held to, and how the objects you hand in are used.
{: .fs-5 .fw-300 }

## Table of contents
{: .no_toc .text-delta }

1. TOC
{:toc}

---

## Which library does what
{: .sec-navy }

| Family | What it does | Library | Where you meet it |
|---|---|---|---|
| intervals | overlap, count, nearest, merge, subtract, complement, coverage, single-region lookups | genomeblocks' own numpy kernels | every `Loci` method that takes another `Loci` or a region; the operators and joins of `Loci`, `Genes`, `Pairs` and records, by overlap and through pairs |
| bigWig | reading signal | pybigtools (`>=0.3.0`), through `PyBigToolsHandle` | `measure` and `profile` with a `gb.Signal`, `Genes.promoter_signal`, `Genes.select_isoforms` |
| contacts | reading the pixels of `.cool` and `.mcool` files | h5py (`>=3.0`), through `CoolerHandle` | `measure` with a `gb.Contacts`, on a `Pairs` or a join |
| read pairs | counting the read pairs of `.pairs` and `.allValidPairs` files, gzip too, between rows | pyarrow's CSV reader and genomeblocks' numpy kernels, through `ReadPairsHandle` | `measure` with a `gb.Contacts`, on a `Pairs` or a join |
| FASTA | fetching sequence | genomeblocks' `.fai` + mmap reader (`IndexedSource`); in memory (`MemorySource`) for dicts and gzip files | `Assembly.from_fasta`, `Locus.sequence`, `Loci.sequences`, `Loci.gc`, `Loci.to_fasta` |
| text tables | parsing BED, narrowPeak, bedGraph, VCF, BEDPE, GTF / GFF3, UCSC genePred | polars | `Loci.read`, `Pairs.read`, `Genes.read`, `Genes.read_ucsc` |
| joins | walking the pairs of rows that `@` joins | scipy.sparse | `&`, `-`, `@`, `count`, `sum`, `max`, `min`, `mean`, `array`, `collect` |

Every library above is a requirement and installs with genomeblocks (see
[Installation]({{ '/installation/' | relative_url }})). Each library is
imported on first use, so `import genomeblocks` stays light and a script
pays only for what it calls.

The [Benchmarks]({{ '/benchmarks/' | relative_url }}) page shows what each
family costs; [API → backends]({{ '/api/backends/' | relative_url }})
documents the objects you can hold. They are the bigWig handle, the contact
matrix handle, the read-pairs handle, the FASTA sources and the VCF reader.

---

## The rules each family is held to
{: .sec-purple }

The examples use the small files of the test suite: `peaks.bed` (seven
intervals), `genes.gtf` (three genes), `signal.bw` and `genome.fa` (chr1
holds `ACGT` three times from base 1,000 and `GGAA` three times from base
5,000).

### Intervals

- **Half-open.** `[s1, e1)` and `[s2, e2)` overlap when `s1 < e2 and s2 < e1`.
- **Zero-length intervals** are points between two bases: `[p, p)` overlaps
  `[s, e)` exactly when `s < p < e`. A point at the start of an interval
  does not overlap it.
- **Pairs** come in (self row, other row) order.
- **Nearest** gives distance 0 to an overlap and otherwise the gap in bases
  (book-ended intervals are 0 apart); `-1` when the chromosome has nothing.
- **Merge** fuses overlapping and book-ended intervals, as bedtools `merge`.

The kernels place every interval on one genome-wide axis (chromosome rank
× 2⁴⁰ + position), so a whole-table operation is a handful of numpy sorts
and searches, with no Python loop over rows.

```python
import genomeblocks as gb
r = gb.Loci.from_records([("chr1", 5, 10)])
inside, at_start = gb.Loci.from_records([("chr1", 7, 7)]), gb.Loci.from_records([("chr1", 5, 5)])
inside.overlap_pairs(r)
# -> (array([0]), array([0]))
at_start.overlap_pairs(r)
# -> (array([], dtype=int64), array([], dtype=int64))
r.overlap_rows("chr1:10-10")                 # the end is exclusive
# -> array([], dtype=int64)

q = gb.Loci.from_records([("chr1", 0, 100), ("chr1", 100, 200), ("chr1", 250, 300), ("chr2", 0, 10)])
ref = gb.Loci.from_records([("chr1", 200, 210), ("chr1", 400, 500)])
q.merge().to_records()
# -> [('chr1', 0, 200, '.'), ('chr1', 250, 300, '.'), ('chr2', 0, 10, '.')]
q.nearest(ref)
# -> (array([ 0,  0,  0, -1]), array([100,   0,  40,  -1]))
```

### bigWig

- **The bin rule.** Bin `b` of a window of `n` bases covers
  `[start + floor(n·b/n_bins), start + floor(n·(b+1)/n_bins))`, so the bins
  tile the window whatever its length.
- **Base-exact statistics.** `mean`, `min`, `max`, `sum` and `std` are taken
  over the bases of the bin that have data (bases without data are left
  out, not counted as 0); `std` is the population standard deviation;
  `coverage` is the fraction of the bin's bases with data. Zoom levels are
  never read.
- **Missing data.** A bin without data is `missing` (0 by default); per-base
  values are NaN where the file has none. Windows that leave the
  chromosome, or name one the file lacks, are padded the same way.
- **Native or per-base.** pybigtools computes its own bin edges in floating
  point, which agrees with the rule only when `n_bins` divides the window.
  So the handle asks pybigtools for the binned statistic (one call) when the
  window lies inside the chromosome and `n_bins` divides it, for `mean`,
  `min`, `max`, `sum` and `coverage`; every other window, and every `std`,
  is reduced from per-base values by the rule above. Both paths give the
  same numbers.

```python
from genomeblocks.backends.bigwig import open_bigwig
h = open_bigwig("signal.bw")
h.stats_array("chr1", 0, 1000, n_bins=5).round(3)       # 5 divides 1,000: one pybigtools call
# -> array([5.08 , 1.259, 8.767, 7.013, 7.654])
h.stats_array("chr1", 0, 1003, n_bins=7).round(3)       # 7 does not divide 1,003: per-base values
# -> array([5.205, 1.622, 3.781, 8.95 , 6.728, 6.57 , 9.355])
h.stats_array("chr1", 19_950, 20_050, n_bins=2, missing=-1)   # past the chromosome end
# -> array([-1., -1.])
h.close()
```

### Contacts

- **One pixel per pair of rows.** A row stands for the bin of its midpoint,
  and a pair of rows reads the pixel of their two bins. A midpoint past the
  end of its chromosome falls in the chromosome's last bin.
- **As stored.** A raw value is the count the file stores, and 0 where it
  stores no pixel. The matrix is symmetric, so the order of the two rows
  does not matter.
- **Balancing.** `balance=True` multiplies by the `weight` of the two bins,
  and a bin without a valid weight gives NaN. Another column of the bin
  table is named with a string. The columns `KR`, `VC` and `VC_SQRT` divide.
- **Only what is needed.** The pixels are stored sorted by bin. The reader
  reads the matrix rows that hold a wanted pixel, in bounded pieces, and no
  pixel twice.
- **Fixed bins.** Coolers with bins of one size are read. An `.mcool`
  holds one such matrix per resolution.

```python
from genomeblocks.backends.cooler import open_cooler, write_cool
write_cool("toy.cool", {"chr1": 20_000, "chr2": 8_000}, 2000, [0, 1, 10], [2, 5, 12], [7, 4, 3])
h = open_cooler("toy.cool")
bins, lacking = h.bins(gb.Loci.read("peaks.bed"))      # the bin of each peak's midpoint
bins
# -> array([ 0,  1,  2,  5,  5, 10, 12])
h.pixels(bins[[0, 1, 5, 0]], bins[[2, 3, 6, 1]])       # the last pair has no stored pixel
# -> array([7., 4., 3., 0.])
h.close()
```

### Read pairs

- **Base-pair resolution.** A read pair has two ends of one base each, and
  position `pos` of the file is the 0-based base `pos - 1`. There are no
  bins: an end belongs to the row that holds it, else to the nearest row
  within `flank` bases (a tie goes to the left row), else to no row.
- **Counted once.** The count of two rows is the number of read pairs with
  one end belonging to each. A read pair counts for at most one pair of
  rows of a table, and nothing is shared, split or divided.
- **Rows that do not overlap.** Every row competes for the ends, also rows
  in no pair, so overlapping rows raise `ValueError`.
- **Short range left out.** A cis read pair whose ends are fewer than
  `min_distance` bases apart (1,000 by default) is not counted. Trans read
  pairs are.
- **Three layouts read as they are.** HiC-Pro allValidPairs, Juicer medium
  and 4DN `.pairs` are told apart by the `#columns:` header or the first
  data line; `columns=` names any other. A line that does not fit the
  layout raises.
- **One pass.** The file is read once per call, in pieces parsed on
  pyarrow's threads while the piece before is counted. Only the chromosome
  and position columns are converted, and the ends far from every row are
  dropped before each end is placed with one bisect on one flat genome
  axis.

```python
from pathlib import Path
from genomeblocks.backends.readpairs import open_read_pairs
Path("toy.pairs").write_text("## pairs format v1.0\n#columns: readID chr1 pos1 chr2 pos2 strand1 strand2\n"
                             "r1\tchr1\t1001\tchr1\t5001\t+\t-\nr2\tchr1\t1150\tchr1\t5100\t+\t-\n")
rows = gb.Loci.from_records([("chr1", 1000, 1100), ("chr1", 5000, 5200)])
open_read_pairs("toy.pairs").count(rows, [0], [1], flank=100)   # base 1149 is 50 bases right of row 0
# -> (array([2.]), [])
```

### FASTA

`IndexedSource` reads a FASTA through its samtools `.fai` index (built and
written next to the file when missing) and a memory map, so only the
requested bases are read. `MemorySource` holds `{chrom: str}`: a dict you
pass, or a `.gz` / `.bgz` file read whole (a gzip file cannot be indexed).
Both return the same bases: case kept, end clipped to the record, `''` for
a window past the end. A negative start or a start after the end raises
`ValueError`, an unknown chromosome `KeyError`. The indexed reader needs
records whose lines all have one length except the last; a file with
uneven lines raises `ValueError` suggesting `seqkit seq -w 60` or reading
the file into memory.

```python
from genomeblocks.backends.fasta import open_fasta
src = open_fasta("genome.fa")
type(src).__name__, src.fetch("chr1", 998, 1014)
# -> ('IndexedSource', 'GCACGTACGTACGTCT')
src.close()
open_fasta({"chr1": "acgtACGT"}).fetch("chr1", 2, 6)
# -> 'gtAC'
```

### Text tables

polars parses every text table into numpy columns: positions as int64,
names as strings. Header lines (`#`, `track`, `browser`) are skipped, a `#`
later in a line is data, and `.gz` files are read directly. A column-name
header line in a BED file is not skipped: it raises `ValueError` naming the
file and the column. A file with a header row is read with
`Loci.from_frame(polars.read_csv(path, separator="\t"))`.

A bedGraph's fourth column becomes the float column `value`. A VCF goes
through `read_vcf`, which reads the `##INFO` header for the types of the INFO
keys and gives every record the one base at POS. FORMAT and the sample
columns are not read.

```python
from pathlib import Path
Path("calls.vcf").write_text("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
                             "chr1\t1001\trs1\tACT\tA\t30\tPASS\tDP=12\n")
calls = gb.Loci.read("calls.vcf", keep=["ref", "DP"])
calls.to_records(), calls["ref"], calls["DP"]    # a 3-base REF, one row on its first base
# -> ([('chr1', 1000, 1001, '.')], array(['ACT'], dtype=object), array([12.]))
```

---

## Objects you hand in
{: .sec-green }

A bigWig or FASTA argument may be a path or an object that is already
open. A path is opened for the call and closed before it returns, also
when it raises. An object you pass is used as it is and left open, so a
long session can open a file once and pass it to many calls.

| Argument | Accepted | Anything else |
|---|---|---|
| bigWig | a path (`str` or `os.PathLike`), a `PyBigToolsHandle`, an open pybigtools reader | `TypeError` |
| FASTA | a path, a `{chrom: str}` dict, a FASTA source (`IndexedSource`, `MemorySource`) | `TypeError` (pysam, pyfaidx and Biopython objects included; a dict holding bytes or `SeqRecord` values names the key) |

A handle is narrower. `gb.Signal.read` takes a path that ends in `.bw` or
`.bigWig`, or a list of such paths, and `measure` opens and closes each file.
`gb.Contacts.read` takes a contact matrix, a path that ends in `.cool` or
`.mcool`, with or without a `::group` suffix, which `measure` opens and closes
the same way, or read pairs, a path that ends in `.pairs` or
`.allValidPairs`, with `.gz` or not, which `measure` reads once per call.

```python
genes = gb.Genes.read("genes.gtf")
h = open_bigwig("signal.bw")
values, transcript = genes.promoter_signal(h, r=200)   # the handle stays open
# -> UserWarning: rows on chromosomes a bigWig lacks stay 0: 1 on track 0 (chr2)
h.stats_array("chr1", 0, 100)
# -> array([6.73265505])
h.close()
open_fasta({"chr1": b"ACGT"})
# -> TypeError: a FASTA mapping holds str sequences; 'chr1' holds bytes
open_bigwig(42)
# -> TypeError: a bigWig track is a path, an open pybigtools reader or a PyBigToolsHandle, not int
```

---

## Names checked where tables meet files
{: .sec-green }

The handles and sources take chromosome names as stored in the file. The
calls that read them run the naming check: rows or a region named in
another style than the file (`1` against `chr1`) raise `ValueError` naming
`Loci.rename_chroms`, and rows on chromosomes the file lacks give one
`UserWarning` with their count and read as empty (0, NaN or `''`).

```python
cre = gb.Loci.read("peaks.bed")
cre.sequences("genome.fa", r=2)[:2]
# -> ['GCAC', 'TGTT']
cre.rename_chroms({"chr1": "1", "chr2": "2"}).sequences("genome.fa", r=2)
# -> ValueError: chromosome names in another naming style: Ensembl style (1, 2) against UCSC style (chr1, chr2); rename them first with Loci.rename_chroms({'1': 'chr1', '2': 'chr2'})
```

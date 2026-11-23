---
title: Backends
layout: default
nav_order: 4.6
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
| intervals | overlap, count, nearest, merge, subtract, complement, coverage, single-region lookups | genomeblocks' own numpy kernels | every `Loci` method that takes another `Loci` or a region; `Genes`, `Pairs`, `Architecture`, `Atlas` |
| bigWig | reading signal | pybigtools (`>=0.3.0`), through `PyBigToolsHandle` | `Loci.signal`, `signal.signal`, `call_se`, `View.signal`, `browser`, `igv_html` |
| motifs | scoring motif matrices along sequences | lightmotif (`>=0.10.1`), through `Block` | `scan_motifs_matrix` |
| FASTA | fetching sequence | genomeblocks' `.fai` + mmap reader (`IndexedSource`); in memory (`MemorySource`) for dicts and gzip files | `Genome.from_fasta`, `Locus.sequence`, `Loci.sequences`, `Loci.gc`, `scan_motifs_matrix`, `browser(reference=)` |
| text tables | parsing BED, BEDPE, GTF / GFF3, pairs files, quantification tables | polars | `Loci.make`, `Pairs.make`, `Genes.make`, `Expression.make`, `Atlas.make`, pair counting |
| contact matrices | reading `.cool` / `.mcool` files | cooler, through `Contacts` | `Contacts`, `Architecture.add_mcool`, the loop callers |
| graphs | components, PageRank, spring layouts | graph-tool | `Architecture.components`, `pagerank`, `graph`, `draw` |
| BAM | per-base pileups | pysam (optional, `genomeblocks[bam]`) | BAM tracks of `browser`, `bam.coverage`, `bam.bam_to_bigwig` |

Every library above but pysam is a requirement. graph-tool has no pip
distribution, so genomeblocks installs through conda (`conda-forge` and
`bioconda`); see [Installation]({{ '/installation/' | relative_url }}).
Each library is imported inside the function that uses it, so
`import genomeblocks` stays light and a script pays only for what it calls.

The [Benchmarks]({{ '/benchmarks/' | relative_url }}) page shows what each
family costs; [API → backends]({{ '/api/backends/' | relative_url }})
documents the objects you can hold: the bigWig handle, the FASTA sources,
the motif `Library` and `Block`.

---

## The rules each family is held to
{: .sec-purple }

The examples use the small files of the test suite: `peaks.bed` (seven
intervals), `signal.bw`, `genome.fa` (chr1 holds `ACGT` three times from
base 1,000 and `GGAA` three times from base 5,000), `motifs.jaspar` (`M1` =
ACGT, `M2` = GGAA) and `loops.bedpe`.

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

### Motifs

Every motif is scored with one log-odds matrix,
`log2((count + 0.1) / (total + 0.4) / 0.25)`, computed in float32 in
lightmotif's summation order, so genomeblocks' matrix and lightmotif's
agree bit for bit. A `pvalue=` cutoff comes from genomeblocks'
`threshold_from_pvalue` (the matrix's exact score distribution on a
0.001-bit grid), and is `inf` (no hit) for a motif too short to reach that
p-value. A hit is a window position whose score reaches the cutoff;
placements that cover an `N` never hit; a hit that would straddle two
windows is dropped. A cutoff at or below the lowest score a motif can reach
raises `ValueError`, because every position would be a hit.

```python
from genomeblocks import motifs
cre = gb.Loci.make("peaks.bed")
M = motifs.scan_motifs_matrix(cre, "genome.fa", "motifs.jaspar", r=50, threshold=7.0, norm=False, workers=1)
M.sum().to_dict()
# -> {'M1': 4, 'M2': 4}
```

### Text tables

polars parses every text table into numpy columns: positions as int64,
names as strings. Header lines (`#`, `track`, `browser`) are skipped, a `#`
later in a line is data, and `.gz` files are read directly. A column-name
header line in a BED file is not skipped: it raises `ValueError` naming the
file and the column. A file with a header row is read with
`Loci.from_frame(polars.read_csv(path, separator="\t"))`.

### Contact matrices

A `.cool` or `.mcool` file is opened once as a `Contacts` (cooler under
it); every caller takes a `Contacts` or a path it opens that way. `balance`
selects raw counts (`False`) or a weight column (`True` for `weight`, or a
column name). See [API → bedpe]({{ '/api/bedpe/' | relative_url }}).

### Graphs

An `Architecture` is two tables (vertices = `Loci` rows, edges = `src` /
`tgt` and edge columns); `A.graph()` builds the graph-tool `Graph` once
(vertex `i` = row `i`) and keeps it. Components are numbered by their first
row, rows without links get `-1`; PageRank runs to `epsilon = 1e-10`;
spring layouts are seeded from `np.random.default_rng(seed)`, so the same
seed gives the same drawing in every process.

```python
A = gb.Architecture.make(cre, gb.Pairs.make("loops.bedpe"), r=100, verbose=False)
A.components().tolist()
# -> [0, 1, 0, -1, 1, 0, 0]
A.pagerank().round(3).tolist()
# -> [0.211, 0.163, 0.114, 0.024, 0.163, 0.211, 0.114]
type(A.graph()).__module__
# -> 'graph_tool'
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
| contact matrix | a path, a `Contacts` | `TypeError` |

```python
h = open_bigwig("signal.bw")
S = cre.signal([h], n_bins=4, flank=100)       # the handle stays open
# -> UserWarning: rows on chromosomes a bigWig lacks stay 0: 2 on track 0 (chr2)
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
cre.sequences("genome.fa", r=2)[:2]
# -> ['GCAC', 'TGTT']
cre.rename_chroms({"chr1": "1", "chr2": "2"}).sequences("genome.fa", r=2)
# -> ValueError: chromosome names in another naming style: Ensembl style (1, 2) against UCSC style (chr1, chr2); rename them first with Loci.rename_chroms({'1': 'chr1', '2': 'chr2'})
```

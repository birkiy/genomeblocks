---
title: handles
parent: API Reference
layout: default
nav_order: 6
permalink: /api/handles/
---

# Handles: `gb.Signal` and `gb.Contacts`
{: .no_toc }

A handle names a file that stays on disk and is read only when it is measured. `gb.Signal` is a bigWig, a value per base. `gb.Contacts` is a value per pair of positions: a contact matrix (`.cool`, `.mcool`) or the read pairs of a Hi-C or HiChIP run (`.pairs`, `.allValidPairs`). A handle states the options it is read with, once. `measure` and `profile` on a table read it and return a new numpy array; nothing is stored on the table.
{: .fs-5 .fw-300 }

The examples use the files of the [Quickstart]({{ '/quickstart/' | relative_url }}).

```python
import numpy as np
import genomeblocks as gb
cre = gb.Loci.read("atac.narrowPeak", keep=["name", "signalValue"])
genes = gb.Genes.read("genes.gtf")
loops = gb.Pairs.read("loops.bedpe")
```

## Table of contents
{: .no_toc .text-delta }

1. TOC
{:toc}

---

## Reading a handle
{: .sec-navy }

```python
gb.Signal.read(paths, *, stat=None, r=None, missing=None)
gb.Contacts.read(path, *, resolution=None, balance=False, share=False, flank=None, min_distance=None)
```

`paths` is one bigWig path (`.bw`, `.bigWig`) or a list of them, averaged when measured. `path` is a `.cool` or `.mcool` path, with or without a `::group` suffix, or a `.pairs` or `.allValidPairs` path, gzipped or not. `read` opens nothing. A path of another kind raises `ValueError` naming the class that takes it, and an option of the other kind of file raises `TypeError` naming the options of the file: a contact matrix takes `resolution`, `balance` and `share`, read pairs take `flank` and `min_distance`.

Wherever a handle is taken, a plain path is taken too. It is a handle that states no option.

| Member | Gives |
|---|---|
| `h.path` | The path, or for a `gb.Signal` the tuple of paths. |
| `h.rule` | The options the handle states, as a dict; an option it does not state is left out. |
| `h.kind` | `"signal"`, `"contacts (matrix)"` or `"contacts (read pairs)"`. |
| `h.label` | The file name, or the names of several bigWig files, as messages give it. |
| `h == other`, `hash(h)` | Two handles are equal when their files and rules are. |

A handle cannot be changed. Other options for the same file go to another `read`, or to the `measure` or `profile` call, where they win over the handle's rule: `cre.measure(ac500, stat="max")`. A handle has no rows, so `len`, iteration, `[...]`, `where` and the operators `&`, `-`, `|`, `^` and `@` raise `TypeError`. Handles pickle, so they can be sent to worker processes.

```python
ac = gb.Signal.read("h3k27ac.bw")
ac, ac.rule, ac.kind
# -> (Signal.read('h3k27ac.bw'), {}, 'signal')
ac500 = gb.Signal.read("h3k27ac.bw", stat="sum", r=500)
ac500, ac500.rule
# -> (Signal.read('h3k27ac.bw', stat='sum', r=500), {'stat': 'sum', 'r': 500})
hic = gb.Contacts.read("hic.cool", resolution=5000)
reads = gb.Contacts.read("hichip.allValidPairs", flank=500)
hic.kind, reads.kind, reads.rule
# -> ('contacts (matrix)', 'contacts (read pairs)', {'flank': 500})
gb.Contacts.read("hichip.allValidPairs", resolution=5000)
# -> TypeError: resolution= is an option of a contact matrix; hichip.allValidPairs is read pairs (its options are flank= and min_distance=)
gb.Signal.read("hic.cool")
# -> ValueError: gb.Signal.read takes one bigWig path (.bw, .bigWig) or a list of them, not 'hic.cool'; a contact matrix or read pairs is gb.Contacts.read(path)
```

### Which option wins

`measure` and `profile` take each option from the call, else from the rule of the handle, else the default.

| Option | Kind | Default |
|---|---|---|
| `stat` | signal | `"mean"` |
| `r` | signal | none: the whole row |
| `missing` | signal | NaN |
| `resolution` | contact matrix | the one resolution of the file (a file with several raises `ValueError` naming them) |
| `balance`, `share` | contact matrix | `False` |
| `flank` | read pairs | no default: read pairs measured with no `flank` in the call or the rule raise `TypeError` |
| `min_distance` | read pairs | 1,000 |

`workers` and `verbose` are options of the call only.

```python
cre.measure(ac500)
# -> array([ 8400., 13200., 24500.,  8000.,   750.,  1800.])
cre.measure(ac500, stat="mean")
# -> array([14. , 22. , 35. , 16. ,  1.5,  3. ])
loops.measure("hichip.allValidPairs")
# -> TypeError: read pairs need flank=, since an end of a read pair belongs to the row that holds it, else to the nearest row within flank bases, else to no row; flank=0 counts inside the rows only
```

---

## What `measure` and `profile` read
{: .sec-navy }

| Call | Handle | Result |
|---|---|---|
| `loci.measure(signal)` | signal | One value per row of a `Loci`. |
| `loci.profile(signal, bins=)` | signal | A float64 array of rows by `bins`. |
| `genes.measure(signal)` | signal | One value per gene, read at its promoter: 1,000 bases on each side of the start of its canonical, else its longest, transcript. For other windows measure `genes.promoters(r=...)`. |
| `block.measure(signal)`, `block.profile(signal, bins=)` | signal | One value (or row of bins) per record of a [`gb.Block`]({{ '/api/records/' | relative_url }}), read at its position. Each distinct position is read once and its value given to every record there; a record that stands nowhere gets NaN. |
| `gb.Locus(...).profile(signal, bins=)` | signal | A 1-D array of `bins` values. |
| `pairs.measure(contacts)` | contacts | One value per loop of a `Pairs`, between its two anchors. |
| `join.measure(contacts)` | contacts | One value per joined pair of a [join]({{ '/api/chain/' | relative_url }}) of two steps, between its two rows, in the order of `collect()`. |

A `Loci` measured with a contacts handle, and a `Pairs` or a join measured with a signal handle, raise `TypeError`. The values come back as an array and nothing is kept; `loci["x"] = loci.measure(...)` keeps them as a column.

```python
cre.measure(ac)
# -> array([14. , 22. , 35. , 16. ,  1.5,  3. ])
cre["h3k27ac"] = cre.measure("h3k27ac.bw", stat="max", r=1000)
cre["h3k27ac"]
# -> array([14. , 22. , 35. , 16. ,  1.5,  3. ])
genes.measure(ac)
# -> array([35., 16., nan])
cre.profile(ac, bins=3, r=1000)
# -> array([[ nan, 14. ,  nan],
#           [ nan, 22. ,  nan],
#           [35. , 35. , 35. ],
#           [ nan, 16. ,  nan],
#           [ nan,  1.5,  nan],
#           [ nan,  3. ,  nan]])
gb.Locus("chr19:51,000-53,000").profile(ac, bins=4)
# -> array([nan, 35., 35., nan])
loops.measure(hic), loops.measure(reads)
# -> (array([30., 20.,  5.,  8.]), array([6., 4., 2., 0.]))
```

### Signal

The value of a row is `stat` over the bases of the row, or with `r` over the window of `r` bases on each side of its midpoint, `(start + end) // 2`. Two rows that share a midpoint each get the window. The window is not clipped, so bases past the end of a chromosome have no data. `stat` is `mean`, `min`, `max`, `sum`, `std` or `coverage` (the fraction of bases with data), each over the bases that have data. Each value equals [`PyBigToolsHandle.stats_array`]({{ '/api/backends/' | relative_url }}#pybigtoolshandle) over its row.

A row without data in a file gets `missing`. Several files are averaged with NaN left out, so the default averages the files that have data, and `missing=0` counts a file without data as 0. A row on a chromosome the file lacks has no data; one `UserWarning` counts such rows unless `verbose=False`. A file whose chromosomes are named in another style raises `ValueError` naming `Loci.rename_chroms`, and so does a bigWig that shares no chromosome with the table.

`profile` splits the row, or its window, into `bins` bins, as `stats_array` splits a window. A row on the `-` strand reads 5' to 3': with `r` its window is centred on `(start + end + 1) // 2`, and its bin 0 is the right end of the window. A `+` row and a `-` row that mirror each other over mirrored signal give the same profile. `measure` reads every row without regard to strand.

```python
gb.Loci.from_records([("chr19", 0, 500), ("chr7", 0, 10)]).measure(ac)
# -> UserWarning: 1 rows lie on chromosomes h3k27ac.bw lacks (chr7): they get NaN
# -> array([nan, nan])
gb.Loci.from_records([("chr19", 0, 500), ("chr7", 0, 10)]).measure(ac, missing=0, verbose=False)
# -> array([0., 0.])
```

### Contact matrix

The value of a pair of rows is the pixel (the bin of one row's midpoint, the bin of the other's) of the matrix at `resolution`, as the file stores it, and 0 where no pixel is stored. Two rows in one bin read the diagonal pixel. `balance=True` multiplies the pixel by the `weight` of its two bins; a string names another column of the bin table, as [`CoolerHandle.pixels`]({{ '/api/backends/' | relative_url }}#coolerhandle) reads it. A bin without a valid weight gives NaN, and a file without the column raises `ValueError`. `share=True` divides each pixel equally among the pairs of rows that fall in it, and gives 0 to a pair whose two rows fall in one bin.

### Read pairs

The value of a pair of rows is the number of read pairs between them, counted from the file at base-pair resolution, with no bins. A read pair has two ends of one base each; position `pos` of the file is the 0-based base `pos - 1`. An end belongs to the row that holds it, else to the nearest row within `flank` bases, else to no row; the distance is how far the row must grow to hold the end, and a tie goes to the left row. `flank=0` counts inside the rows only. A cis read pair whose ends are fewer than `min_distance` bases apart is left out, as the short-range signal; trans read pairs count. The counts are raw.

Every row competes for the ends, also rows in no pair, so rows that overlap raise `ValueError` naming the first two (for a `Pairs`, its anchors). On one table (`cre @ loops @ cre`, or the anchors of a `Pairs`) the count of rows `i` and `j` is the number of read pairs with one end belonging to `i` and the other to `j`, so a read pair counts for at most one pair of rows. For a join of two tables an end is placed among the rows of each table apart, and a read pair counts for a pair of rows when one end belongs to its row of the first table and the other to its row of the second, in either order, and once when both orders hold. Rows on chromosomes no read lies on get 0. [`ReadPairsHandle.count`]({{ '/api/backends/' | relative_url }}#readpairshandle) lists the file layouts read.

```python
pc = genes.promoters() @ loops @ cre
pc.measure(reads), pc.measure(reads, flank=0)
# -> (array([6., 4., 2.]), array([6., 4., 1.]))
loops.measure(reads, min_distance=50_000)
# -> array([0., 0., 0., 0.])
```

---

## Parallel reading
{: .sec-navy }

A bigWig is read in parallel. `workers` sets the number of processes. The default, `None`, reads in one process below 5,000 rows, and otherwise in one process per 1,000 rows, up to the cpus this process may use (its scheduler affinity, and `SLURM_CPUS_PER_TASK` when set) and at most 8. Inside a worker of a `multiprocessing.Pool`, which may not start processes, it reads in that worker. A number given wins. The values are the same, bit for bit, for every number of workers. Calls from several threads that read in processes take turns, one pool of processes at a time.

The rows are read grouped by chromosome and in order, and a run of adjacent rows of one width, as `Loci.tile_genome` gives, is read with one binned call. Several bigWig files are each read this way and then averaged.

```python
cre.measure(ac, workers=2)
# -> array([14. , 22. , 35. , 16. ,  1.5,  3. ])
```

---

## The functions underneath
{: .sec-navy }

```python
from genomeblocks.handles import as_handle, read_signal, read_contacts
as_handle(x)
read_signal(loci, handle, *, bins=None, stat=None, r=None, missing=None, workers=None, verbose=True)
read_contacts(la, i, lb, j, handle, *, resolution=None, balance=None, share=None, flank=None, min_distance=None, verbose=True)
```

Every `measure` and `profile` call reads through these. `as_handle` gives a `gb.Signal` or `gb.Contacts` as it is, and the handle of a bigWig path (or a list of them), a contact matrix path or a read-pairs path; anything else raises `TypeError`. `read_signal` gives the signal of every row of a `Loci`, one value per row, or a rows-by-`bins` array with `bins`. `read_contacts` gives, for every `k`, the contacts between row `i[k]` of the `Loci` `la` and row `j[k]` of the `Loci` `lb` (which may be `la`). The options, their precedence and what is read are those of the sections above.

```python
import numpy as np
from genomeblocks.handles import as_handle, read_signal, read_contacts
as_handle("hic.cool"), as_handle(["h3k27ac.bw"])
# -> (Contacts.read('hic.cool'), Signal.read('h3k27ac.bw'))
read_signal(cre, "h3k27ac.bw", stat="max")
# -> array([14. , 22. , 35. , 16. ,  1.5,  3. ])
read_contacts(cre, np.array([0, 1]), cre, np.array([2, 2]), "hic.cool")
# -> array([30., 20.])
```

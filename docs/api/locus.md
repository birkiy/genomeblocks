---
title: locus
parent: API Reference
layout: default
nav_order: 1
---

# `genomeblocks.locus`
{: .no_toc }

One genomic interval. Tables
([`Loci`]({{ '/api/loci/' | relative_url }}), [`Genes`]({{ '/api/genes/' | relative_url }}))
hold intervals as columns; a `Locus` is what you get when you look at one row
(`L[i]` is a `LocusView`, a read-only `Locus` whose fields read the columns)
and what you pass to say "this region". Coordinates are 0-based, half-open
everywhere, as in [Concepts]({{ '/concepts/' | relative_url }}).
{: .fs-5 .fw-300 }

```python
import genomeblocks as gb
from genomeblocks import Locus
```

## Table of contents
{: .no_toc .text-delta }

1. TOC
{:toc}

---

## `Locus`
{: .sec-navy }

```python
@dataclass
class Locus:
    chrom: str
    start: int          # 0-based
    end: int            # exclusive
    strand: str = "."   # '.', '+' or '-'
```

A plain dataclass: four fields, no index, no assembly. The constructor checks
nothing when given the fields; `Locus.parse` checks the coordinates. Given one
region string, `Locus("chr19:50,840,000-50,880,000")`, it reads it as `parse`
does (and raises as `parse` raises); given a chromosome without `start` and
`end`, it raises `TypeError`. Two loci are equal when their
`uid` is equal (so strand counts), and a `Locus` works as a dict key or set
member. Changing a field changes the hash, so do not change a `Locus` that
sits in a set or a dict.

### Properties

| Name | Type | Description |
|---|---|---|
| `uid` | `str` | `"chrom:start-end(strand)"`; `Locus.from_uid` reverses it. |
| `length` | `int` | `end - start`. |
| `center` | `int` | `(start + end) // 2`. |

### Constructors

```python
Locus.from_uid(uid) -> Locus    # 'chr1:100-200(+)' or 'chr1:100-200' (strand '.')
Locus.parse(region) -> Locus    # a region string, or an object with chrom / start / end
```

`from_uid` reads the uid spelling and raises `ValueError` when the chromosome
or the end is missing. `parse` reads a region string or copies the fields of
an object with `chrom`, `start` and `end` (a `Locus`, a `LocusView`, a gene
row), keeping its `strand` when it has one. A string takes thousands
separators (`,` or `_`), a hyphen or an en dash, and a `kb` / `Mb` unit on
either number; a unit written only after the end also scales the start.
Numbers are taken as written, with no 1-based conversion.

| Input | Result |
|---|---|
| `"chr1:1,000-2,000"`, `"chr1:1_000–2_000"` | `Locus('chr1', 1000, 2000)` |
| `"chr8:127.7-128.1 Mb"` | `Locus('chr8', 127700000, 128100000)` |
| `"chr2:5kb-12kb"` | `Locus('chr2', 5000, 12000)` |
| a `Locus` or a row `L[i]` | a new `Locus` with the same fields |
| a `(chrom, start, end)` tuple or a list | `TypeError`: build `Locus(chrom, start, end)` |
| any other string or type | `ValueError("cannot parse region ...")` |
| `end < start` or `start < 0` | `ValueError` naming the region |

Every argument that takes one region (`Loci.overlaps`, `Loci.overlap_rows`,
`Genes.overlaps`, `Pairs.overlaps`, ...) reads it with `Locus.parse`.

```python
a = Locus("chr1", 100, 200, "+")
a.uid, a.length, a.center
# -> ('chr1:100-200(+)', 100, 150)
Locus.from_uid("chr1:100-200(+)") == a
# -> True
Locus.from_uid("chr1:100-200")
# -> Locus(chrom='chr1', start=100, end=200, strand='.')
Locus.parse("chr8:127.7-128.1 Mb"), Locus.parse("chr1:1_000–2_000"), Locus.parse("chr2:5kb-12kb")
# -> (Locus(chrom='chr8', start=127700000, end=128100000, strand='.'), Locus(chrom='chr1', start=1000, end=2000, strand='.'), Locus(chrom='chr2', start=5000, end=12000, strand='.'))
Locus.parse(a)
# -> Locus(chrom='chr1', start=100, end=200, strand='+')
Locus.parse(("chr3", 5, 9))
# -> TypeError: a region is a string or a Locus, not a tuple; build Locus(chrom, start, end)
Locus.parse("chr1")
# -> ValueError: cannot parse region 'chr1'; use 'chr1:1,000-2,000', 'chr1:1.2-1.5 Mb' or a Locus
Locus.parse("chr1:2,000-1,000")
# -> ValueError: region chr1:2000-1000 has end < start
```

### Methods

```python
Locus.overlaps(other) -> bool       # same chromosome and intersecting half-open spans
Locus.distance_to(other) -> int     # |center - other.center|; NotImplemented across chromosomes
Locus.sequence(fasta, r=None) -> str
Locus.copy() -> Locus               # a plain Locus (also from a LocusView)
Locus.profile(handle, *, bins, **options) -> ndarray
```

`overlaps` is the one overlap definition of the library: the loci share a
chromosome and `self.start < other.end` and `other.start < self.end`. So
`[100, 200)` and `[200, 300)` do not overlap, and a zero-length `[p, p)`
overlaps `[s, e)` only when `s < p < e`. Strand is ignored. `distance_to`
returns the `NotImplemented` singleton for loci on different chromosomes
rather than raising, so check for it.

`sequence` reads the bases of the locus, or of `[center - r, center + r)`
when `r` is given, as they are in the source: case unchanged and no reverse
complement. `fasta` is a FASTA path (read through its `.fai` index, built when
missing; a `.gz` / `.bgz` file is loaded into memory) or a `{chrom: str}`
dict, such as `gb.read_fasta` returns. A source opened from a path is closed
before the call returns. The window is clipped at 0 and at the chromosome
end, so it can come back shorter. A chromosome in another naming style than
the FASTA (`1` against `chr1`) raises `ValueError`; a chromosome the FASTA
lacks raises `KeyError`.

```python
b = Locus("chr1", 150, 250)
a.overlaps(b), a.overlaps(Locus("chr1", 200, 300))      # [100, 200) and [200, 300) do not touch
# -> (True, False)
Locus("chr1", 150, 150).overlaps(a), Locus("chr1", 100, 100).overlaps(a)   # zero-length: inside, at the edge
# -> (True, False)
a.distance_to(Locus("chr1", 300, 400)), a.distance_to(Locus("chr2", 0, 10))
# -> (200, NotImplemented)
Locus("chr1", 1000, 1012).sequence("genome.fa")
# -> 'ACGTACGTACGT'
Locus("chr1", 1006, 1006).sequence("genome.fa", r=6)   # the same 12 bases around the centre
# -> 'ACGTACGTACGT'
Locus("chr2", 7990, 8000).sequence("genome.fa", r=20)  # clipped at the chromosome end
# -> 'CCGGGTGATCCAGTGTACTGCCTGG'
Locus("chr1", 1000, 1012).sequence({"chr1": "A" * 2000})
# -> 'AAAAAAAAAAAA'
Locus("1", 1000, 1012).sequence("genome.fa")
# -> ValueError: chromosome names in another naming style: Ensembl style (1) against UCSC style (chr1); rename them first with Loci.rename_chroms({'1': 'chr1'})
```

`profile` reads the signal of the locus in `bins` bins as a 1-D numpy array,
a `-` locus 5' to 3'. `handle` is a `gb.Signal` or a bigWig path, and the
options (`stat`, `r`, `missing`, `workers`) are those of
[`Loci.profile`]({{ '/api/loci/' | relative_url }}#joins-columns-and-measurements) ([Handles]({{ '/api/handles/' | relative_url }})).

```python
Locus("chr1:1,000-2,000")
# -> Locus(chrom='chr1', start=1000, end=2000, strand='.')
Locus("chr1:1,000-2,000").profile("signal.bw", bins=4).round(2)
# -> array([6.03, 4.43, 5.74, 4.25])
```

### Ordering and hashing

`<`, `<=`, `>` and `>=` use the key of `Loci.sort`: natural chromosome order
(`chr1 < chr2 < chr10 < chrX`), then start, then end, then strand (`.` < `+`
< `-`). Two loci tie in that order exactly when their uids are equal, so
ordering and `==` agree. `__eq__` and `__hash__` use the `uid`.

```python
sorted([Locus("chr10", 5, 9), Locus("chr2", 50, 60), Locus("chr2", 5, 9, "-"), Locus("chr2", 5, 9)])
# -> [Locus(chrom='chr2', start=5, end=9, strand='.'), Locus(chrom='chr2', start=5, end=9, strand='-'), Locus(chrom='chr2', start=50, end=60, strand='.'), Locus(chrom='chr10', start=5, end=9, strand='.')]
a == Locus("chr1", 100, 200, "+"), a != Locus("chr1", 100, 200), hash(a) == hash(Locus("chr1", 100, 200, "+"))
# -> (True, True, True)
```

{: .note }
A `Locus` is a region, not a table. Calls that take one region
(`L.overlaps(locus)`, `L.overlap_rows(locus)`, `P.overlaps(locus)`) take it
as is; calls that take a set of intervals take a `Loci`:
`gb.Loci.from_records([locus])` is a one-row table.

---

## `LocusView(Locus)`
{: .sec-navy }

```python
from genomeblocks.loci import LocusView
LocusView(owner: Loci, i: int)       # made by Loci[i], Loci[uid], iter(Loci), Pairs[i]; not built by hand
```

A read-only `Locus` whose fields live in a `Loci`: nothing is copied. Reading
`chrom`, `start`, `end` and `strand` reads the table's columns at row `i`;
extra columns of the table are attributes (`L[i].score`, `L[i].name`),
returned as Python scalars. Setting or deleting any attribute raises
`AttributeError` naming the fix: build a new table (`L.slop(n)`,
`L.resize(width)`, or a new `Loci` from new arrays), or take `v.copy()`, a
plain `Locus` you can edit. The table's coordinate arrays are read-only, so a
view's coordinates and hash never change.

| Name | Description |
|---|---|
| `row` | The row number in the owning table. |
| `chrom`, `start`, `end`, `strand` | Read-only properties reading the columns. |
| *column name* | The value of that extra column at this row; an unknown name raises `AttributeError`. |
| `uid`, `length`, `center`, `overlaps`, `distance_to`, `sequence`, ordering, `==`, `hash` | Inherited from `Locus`. |
| `copy()` | A detached, plain `Locus`. |
| `repr` | `Locus[row](uid)`. |

```python
cre = gb.Loci.read("peaks.bed", keep=True)
v = cre[0]
v, type(v).__name__, isinstance(v, Locus)
# -> (Locus[0](chr1:900-1100(+)), 'LocusView', True)
v.row, v.name, v.score                 # extra columns come along
# -> (0, 'p1', 10.0)
cre[-1]                                # negative indices count from the end
# -> Locus[6](chr2:5000-5100(+))
v.start = 850
# -> AttributeError: cannot set 'start': a LocusView is read-only. Build a new table (L.slop(n), L.resize(width), or Loci(codes, new_starts, new_ends, strands, assembly=L.assembly)); view.copy() gives a Locus you can edit
w = cre[2].copy()                      # a plain Locus, detached from the table
w.start = 4800
w, cre[2]
# -> (Locus(chrom='chr1', start=4800, end=5100, strand='+'), Locus[2](chr1:4900-5100(+)))
```

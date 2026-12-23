---
title: motifs
parent: API Reference
layout: default
nav_order: 9
---

# `genomeblocks.motifs`
{: .no_toc }

Motif libraries and motif scanning. Read a MEME or JASPAR file, find every
hit of every motif in the rows of a `Loci`, and rank motifs by how often they
hit one set of rows against another. Scanning runs on
[MOODS](https://github.com/jhkorhonen/MOODS) (`pip install MOODS-python`),
which is loaded only when a scan runs.
{: .fs-5 .fw-300 }

```python
import genomeblocks as gb
from genomeblocks import motifs
```

## Table of contents
{: .no_toc .text-delta }

1. TOC
{:toc}

---

## `read_motifs`
{: .sec-navy }

```python
read_motifs(path, *, format=None) -> Motifs
```

Reads a motif file into a `Motifs` library. Two formats are read, plain or `.gz`:

| `format` | What the file holds |
|---|---|
| `"meme"` | MEME minimal or full format, as HOCOMOCO and JASPAR ship it: `MOTIF name`, then a `letter-probability matrix` with `w=` rows of A C G T probabilities. Each row is multiplied by the motif's `nsites=` to give counts, or by 100 when the header has no `nsites=`. |
| `"jaspar"` | `>ID name` headers, each followed by four rows of counts for A, C, G and T. The rows can be bare (`1 2 3`) or bracketed (`A [ 1 2 3 ]`). |

With `format=None` the first line decides: `>` means JASPAR and
`MEME version` means MEME. A motif is named by the first word after `MOTIF`
or `>`.

```python
lib = motifs.read_motifs("H14INVIVO_meme_format.meme")
lib                     # -> Motifs(1,595 motifs: AHR.H14INVIVO.0.P.B, AHRR.H14INVIVO.0.P.C, ALX1.H14INVIVO.0.SM.D, ...)
```

## `Motifs`
{: .sec-navy }

```python
Motifs(names, matrices)
```

A library of motifs, each a `(width, 4)` matrix of A C G T counts.
`read_motifs` builds one, and you can also build one from arrays. Names must
be unique.

| Member | Gives |
|---|---|
| `names` | The motif names, as a tuple. |
| `matrices` | One read-only `(width, 4)` float array of counts per motif. |
| `lengths` | The width of each motif (int64). |
| `lib["name"]`, `lib[0]` | One matrix. |
| `lib[["a", "b"]]`, `lib.select(names)` | A library of those motifs, in the order given. |
| `len`, `in`, iteration | Count, membership and iteration over the names. |
| `to_pandas()` | One row per motif: name, width and consensus. |

```python
import numpy as np
lib = motifs.Motifs(["GATTACA"], [np.eye(4)[[2, 0, 3, 3, 0, 1, 0, 1, 2, 3]] * 100])   # GATTACACGT, 100 sites
lib, lib.lengths        # -> (Motifs(1 motif: GATTACA), array([10]))
```

## `scan`
{: .sec-navy }

```python
scan(loci, motifs, *, fasta, p=1e-4, r=None, strand="both", background=None, names=None, workers=None) -> Hits
```

Finds every hit of every motif in each row of `loci`, or in `center ± r` of
each row when `r` is given. It returns a `Hits` block: one record per hit,
placed at the distinct hit sites.

| Parameter | Default | Meaning |
|---|---|---|
| `motifs` | | A `Motifs` library, or the path of a MEME or JASPAR file. A library read from a path is kept, so scanning two sets with one path reads the file once. |
| `fasta` | | The path of a FASTA file (indexed with a `.fai`, which is built if missing) or a `{chrom: str}` dict. Windows are clipped to the chromosome. Rows on chromosomes the FASTA lacks are skipped, with one warning. |
| `p` | `1e-4` | The p-value of a hit. Each motif's score cutoff is the one MOODS computes for `p` under the background (`MOODS.tools.threshold_from_p`). |
| `r` | `None` | Scan `center - r` to `center + r` instead of the row itself. |
| `strand` | `"both"` | `"+"` scans the motif as given, `"-"` scans its reverse complement, and `"both"` scans both. |
| `background` | `None` | A, C, G and T frequencies. `None` means uniform (0.25 each). |
| `names` | `None` | Scan only these motifs (one name or a list, matched exactly). |
| `workers` | `None` | Scan in this many processes, with the motifs split between them. `None` uses up to 8 processes when the library holds more than a few motifs. |

Each motif is scored with the log-odds matrix that MOODS makes from its counts
(`MOODS.tools.log_odds`, pseudocount 0.01, base 2). Scores are therefore in
bits. A window position is a hit when its score reaches the cutoff. A base
other than A, C, G or T (upper or lower case) never hits. Sites are given in
plus-strand coordinates, and the strand of a site says which strand matched.
The cutoffs are kept on the library, so a second scan with the same `p` and
background does not compute them again.

```python
fasta = {"chr1": "TTTTGATTACACGTTTTTTTTTTTTACGTGTAATCTTTTTTTTTTTTTTTTTTTTTTGATTACACGTTTTT"}
peaks = gb.Loci.from_records([("chr1", 0, 40), ("chr1", 20, 72)])
hits = motifs.scan(peaks, lib, fasta=fasta, p=1e-5)
len(hits), hits.columns  # -> (4, ['motif', 'score', 'row', 'site'])
hits.at.to_records()    # -> [('chr1', 4, 14, '+'), ('chr1', 25, 35, '-'), ('chr1', 57, 67, '+')]
hits.data.to_pandas()
# ->      motif      score  row  site
#    0  GATTACA  19.998918    0     0
#    1  GATTACA  19.998918    0     1
#    2  GATTACA  19.998918    1     1
#    3  GATTACA  19.998918    1     2
```

The site at 25–35 lies in both rows, so it is one site with two records,
one for each scanned row.

## `Hits`
{: .sec-navy }

A subclass of [`gb.Block`]({{ '/api/records/' | relative_url }}#block): hit records placed at sites.

| Member | Gives |
|---|---|
| `hits.at` | A `Loci` of the distinct sites (each interval and strand once), sorted, on the Assembly of the scanned table. |
| `hits.data` | The records, one per (site, motif, scanned row): `motif`, `score`, `row` (the scanned row) and `site` (the row of `hits.at`). |
| `hits.summary(n_rows)` | `summary(hits, n_rows)`. |
| `hits.compare(n_rows, other, n_other)` | `compare(hits, n_rows, other, n_other)`. |

`Hits` is a table of its records, with the verbs of every
[`gb.Block`]({{ '/api/records/' | relative_url }}#block): `len`, `columns`,
`hits["score"]`, `where`, `take`, `top`, `indicator`, `to_pandas`, ...; a subset
is a `Hits`. A motif is a column: `hits.where(motif="GATTACA")` keeps its
records. `hits & x` keeps the records whose site meets `x`, `x & hits` the rows
of `x` that hold a site, `x @ hits` joins rows to records through their sites,
and `hits.measure(signal)` reads the signal once per site and gives each record
the value of its site, as `hits.at.measure(signal)[hits["site"]]`.

```python
type(hits).__name__, len(hits), hits.columns
# -> ('Hits', 4, ['motif', 'score', 'row', 'site'])
type(hits.where(motif="GATTACA").top(2, "score")).__name__
# -> 'Hits'
(peaks & hits.where(motif="GATTACA")).to_records()
# -> [('chr1', 0, 40, '.'), ('chr1', 20, 72, '.')]
(peaks @ hits).count()
# -> array([3, 3])
(hits & "chr1:50-72")["row"]
# -> array([1])
```

## `summary`
{: .sec-navy }

```python
summary(hits, n_rows) -> pandas.DataFrame
```

Gives, for each motif in `hits` over the `n_rows` rows that were scanned:

| Column | Meaning |
|---|---|
| `rows` | Number of scanned rows with at least one hit. |
| `share` | `rows / n_rows`. |
| `best_score` | The best score in each of those rows, averaged over those rows. |

The motifs with the most rows come first. A motif with no hit does not appear.

```python
motifs.summary(hits, len(peaks))
# ->      motif  rows  share  best_score
#    0  GATTACA     2    1.0   19.998918
```

## `compare`
{: .sec-navy }

```python
compare(hits_a, n_a, hits_b, n_b) -> pandas.DataFrame
```

Ranks motifs by enrichment between two scanned sets. For each motif that hit
in either set it gives:

| Column | Meaning |
|---|---|
| `rows_a`, `share_a`, `rows_b`, `share_b` | Rows with a hit, and their share of `n_a` or `n_b`. |
| `log2_ratio` | `log2(share_a / share_b)`. It is `inf` or `-inf` when one share is 0. |
| `p` | Two-sided Fisher exact p of the 2 × 2 table of rows with and without a hit in each set. |
| `rank` | 1 is the motif most significantly higher in a and the last is the one most significantly higher in b. Motifs are ordered by `sign(log2_ratio) * -log10(p)`, then by `log2_ratio`. |

Rows come in rank order, so `head(10)` lists the motifs most enriched in a
and `tail(10)` those most enriched in b. For two groups of rows of one scan, and
for the same test on other annotations, see
[features]({{ '/api/features/' | relative_url }}).

```python
other = gb.Loci.from_records([("chr1", 36, 56), ("chr1", 0, 20), ("chr1", 14, 24)])
motifs.compare(hits, len(peaks), motifs.scan(other, lib, fasta=fasta, p=1e-5), len(other))
# ->      motif  rows_a  share_a  rows_b   share_b  log2_ratio    p  rank
#    0  GATTACA       2      1.0       1  0.333333    1.584963  0.4     1
```

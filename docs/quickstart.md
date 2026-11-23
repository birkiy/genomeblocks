---
title: Quickstart
layout: default
nav_order: 3
---

# Quickstart
{: .no_toc }

One short path through `genomeblocks` 3: read peaks as a table, annotate them with genes, build a chromatin-contact graph from loops and a contact matrix, read bigWig signal into a cube, scan motifs, and open a view of a region.
{: .fs-5 .fw-300 }

The outputs shown (`# ->`) come from the tiny files that the first block writes: 7 peaks, 3 genes, 4 loops, two bigWigs, a FASTA with planted motif sites, two motifs and a contact matrix at 200 bp. Swap in your own files; nothing else changes.

## Table of contents
{: .no_toc .text-delta }

1. TOC
{:toc}

---

## 0. The example files

<details markdown="block">
<summary>A block that writes the example files into the working directory</summary>

```python
import numpy as np, pandas as pd, pybigtools, cooler

sizes = {"chr1": 20_000, "chr2": 8_000}
rng = np.random.default_rng(0)

peaks = [("chr1", 900, 1100), ("chr1", 1900, 2100), ("chr1", 4900, 5100), ("chr1", 9950, 10050),
         ("chr1", 10900, 11100), ("chr2", 500, 600), ("chr2", 5000, 5100)]
with open("atac_peaks.narrowPeak", "w") as f:
    for i, (c, s, e) in enumerate(peaks):
        f.write(f"{c}\t{s}\t{e}\tp{i + 1}\t{10 * (i + 1)}\t.\t{i + 1:.1f}\t5.0\t3.0\t100\n")

gtf = [("chr1", "gene", 1001, 5000, "+", 'gene_id "G1"; gene_name "GENE_A"; gene_type "protein_coding";'),
       ("chr1", "transcript", 1001, 5000, "+", 'gene_id "G1"; transcript_id "T1"; gene_name "GENE_A";'),
       ("chr1", "exon", 1001, 1200, "+", 'gene_id "G1"; transcript_id "T1"; exon_number "1";'),
       ("chr1", "exon", 4001, 5000, "+", 'gene_id "G1"; transcript_id "T1"; exon_number "2";'),
       ("chr1", "transcript", 2001, 5000, "+", 'gene_id "G1"; transcript_id "T1b"; gene_name "GENE_A";'),
       ("chr1", "exon", 2001, 5000, "+", 'gene_id "G1"; transcript_id "T1b"; exon_number "1";'),
       ("chr1", "gene", 10001, 11000, "-", 'gene_id "G2"; gene_name "GENE_B"; gene_type "lncRNA";'),
       ("chr1", "transcript", 10001, 11000, "-", 'gene_id "G2"; transcript_id "T2"; gene_name "GENE_B";'),
       ("chr1", "exon", 10001, 11000, "-", 'gene_id "G2"; transcript_id "T2"; exon_number "1";'),
       ("chr2", "gene", 6001, 7800, "+", 'gene_id "G3"; gene_name "GENE_C"; gene_type "protein_coding";'),
       ("chr2", "transcript", 6001, 7800, "+", 'gene_id "G3"; transcript_id "T3"; gene_name "GENE_C";'),
       ("chr2", "exon", 6001, 7800, "+", 'gene_id "G3"; transcript_id "T3"; exon_number "1";')]
with open("genes.gtf", "w") as f:
    for c, kind, s, e, strand, attrs in gtf:
        f.write(f"{c}\tdemo\t{kind}\t{s}\t{e}\t.\t{strand}\t.\t{attrs}\n")

with open("loops.bedpe", "w") as f:
    f.write("chr1\t900\t1100\tchr1\t4900\t5100\tl1\t5\n"
            "chr1\t1900\t2100\tchr1\t10900\t11100\tl2\t3\n"
            "chr1\t900\t1100\tchr2\t500\t600\tl3\t1\n"
            "chr2\t500\t600\tchr2\t5000\t5100\tl4\t2\n")

for name in ("ATAC", "H3K27ac"):
    recs = [(c, s, s + 50, float(v)) for c, n in sizes.items()
            for s, v in zip(range(0, n - 100, 100), rng.uniform(1, 10, n // 100))]
    pybigtools.open(f"{name}.bw", "w").write(sizes, recs)

seq = {c: "".join(rng.choice(list("ACGT"), n)) for c, n in sizes.items()}
seq["chr1"] = seq["chr1"][:1000] + "ACGT" * 3 + seq["chr1"][1012:5000] + "GGAA" * 3 + seq["chr1"][5012:]
with open("genome.fa", "w") as f:
    for c, s in seq.items():
        f.write(f">{c}\n" + "".join(s[k:k + 60] + "\n" for k in range(0, len(s), 60)))
with open("motifs.jaspar", "w") as f:
    f.write(">M1 TFA\n10 0 0 0\n0 10 0 0\n0 0 10 0\n0 0 0 10\n"
            ">M2 TFB\n0 0 10 10\n0 0 0 0\n10 10 0 0\n0 0 0 0\n")

bins = pd.DataFrame([(c, s, min(s + 200, n)) for c, n in sizes.items() for s in range(0, n, 200)],
                    columns=["chrom", "start", "end"])
pixels = pd.DataFrame({"bin1_id": [5, 5, 5, 10, 102], "bin2_id": [5, 25, 102, 55, 125],
                       "count": [40, 12, 2, 7, 5]})
cooler.create_cooler("hic.cool", bins, pixels, ordered=True)
```

</details>

---

## 1. Read peaks as a `Loci`

```python
import genomeblocks as gb
from genomeblocks import Loci, Locus

peaks = Loci.make("atac_peaks.narrowPeak", keep=True)   # keep the narrowPeak columns too
peaks
# -> Loci(n=7, chroms=2, sorted, cols=[name, score, signalValue, pValue, qValue, peak])
peaks.columns
# -> ['chrom', 'start', 'end', 'strand', 'name', 'score', 'signalValue', 'pValue', 'qValue', 'peak']

peaks[0]                      # -> Locus[0](chr1:900-1100(.))   a read-only view on row 0
peaks[0].uid                  # -> 'chr1:900-1100(.)'
peaks[0].signalValue          # -> 1.0                           extra columns are attributes
peaks["start"][:3]            # -> array([ 900, 1900, 4900])     columns are numpy arrays
```

A `Loci` is a table: `codes` / `starts` / `ends` / `strands` columns on a `Genome`, plus `cols` for everything else. Each interval is stored once, and `Loci.make` sorts the rows into genome order. Tables come from files, frames or records through named constructors, and a single region is a string or a `Locus`:

```python
df = pd.DataFrame({"chrom": ["chr1", "chr1"], "start": [100, 300], "end": [500, 700]})
Loci.from_frame(df)                                        # -> Loci(n=2, chroms=1)
Loci.from_records([("chr1", 100, 200), ("chr2", 50, 80)])  # -> Loci(n=2, chroms=2)
Locus.parse("chr1:1,000-2,000")
# -> Locus(chrom='chr1', start=1000, end=2000, strand='.')
```

---

## 2. Interval algebra

```python
cre = peaks.slop(200).merge()         # widen each peak by 200 bp, then fuse touching rows
cre                                   # -> Loci(n=7, chroms=2, sorted)

se = Loci.from_records([("chr1", 0, 2500), ("chr1", 9000, 12000)])
cre & se                              # -> Loci(n=4, chroms=1, sorted)   rows of cre overlapping se
cre - se                              # -> Loci(n=3, chroms=2, sorted)   rows of cre overlapping nothing in se
cre | se                              # -> Loci(n=9, chroms=2)           the set union

cre.overlap_any(se)                   # -> array([ True,  True, False,  True,  True, False, False])
cre.nearest(se)                       # row of se and gap in bp per row of cre (0 = overlap, -1 = none)
# -> (array([ 0,  0,  0,  1,  1, -1, -1]), array([   0,    0, 2200,    0,    0,   -1,   -1]))
cre.overlaps("chr1:900-2,000")        # -> Loci(n=2, chroms=1, sorted)   rows overlapping one region
```

`&` keeps whole rows of the left side (bedtools `intersect -u`) and `-` drops them (`-v`); results carry the left side's extra columns. Three rules hold everywhere. Arrays held by a table are read-only. An argument that takes intervals takes a `Loci`. Two sets of chromosome names in different styles do not meet silently:

```python
peaks["start"][0] = 0
# ValueError: assignment destination is read-only
cre & df
# TypeError: expected a Loci, a region string ('chr1:1,000-2,000') or a Locus, not DataFrame: build Locus(chrom, start, end)
#            for one region, or a table with Loci.make / Loci.from_frame / Loci.from_records
cre & Loci.from_records([("1", 900, 1100)])
# ValueError: chromosome names in another naming style: Ensembl style (1) against UCSC style (chr1);
#             rename them first with Loci.rename_chroms({'1': 'chr1'})
```

See the [Loci guide]({{ '/guide/loci/' | relative_url }}).

---

## 3. Annotate with genes

`Genes.make` reads a GTF or GFF3 file into linked tables in the **same 0-based, half-open coordinates as every other table** (a GTF start becomes `start - 1`).

```python
from genomeblocks import Genes

genes = Genes.make("genes.gtf")
genes                               # -> Genes(3 genes, 4 transcripts, 5 exons)
g = genes["GENE_A"]                 # -> Gene(GENE_A, chr1:1,000-5,000(+), protein_coding)
g.tss                               # -> Locus(chrom='chr1', start=1000, end=1001, strand='+')
genes.promoters(1000)               # -> Loci(n=4, chroms=2)   distinct TSS ± 1 kb windows

annot = genes.annotations(cre)      # one row per row of cre
annot
#                    uid    annotation
# 0     chr1:700-1300(.)  Promoter-TSS
# 1    chr1:1700-2300(.)  Promoter-TSS
# 2    chr1:4700-5300(.)        Exonic
# 3   chr1:9750-10250(.)  Promoter-TSS
# 4  chr1:10700-11300(.)  Promoter-TSS
# 5      chr2:300-800(.)    Intergenic
# 6    chr2:4800-5300(.)  Promoter-TSS

genes.nearest(cre)                  # nearest gene start, distance signed by the gene's strand
#    gene gene_name  distance
# 0     0    GENE_A       0.0
# 1     0    GENE_A     699.0
# 2     0    GENE_A    3699.0
# 3     1    GENE_B     749.0
# 4     1    GENE_B       0.0
# 5     2    GENE_C   -5200.0
# 6     2    GENE_C    -700.0
```

See the [Genes guide]({{ '/guide/genes/' | relative_url }}).

---

## 4. Build an architecture from loops

A BEDPE file is a `Pairs` table. Its anchors are held once, in `loops.anchors`, and each loop points at two of them.

```python
from genomeblocks import Pairs, Architecture

loops = Pairs.make("loops.bedpe")
loops                               # -> Pairs(n=4, anchors=6, cis=3, trans=1, cols=[name, score])
loops.distance                      # -> array([4000., 9000.,   inf, 4500.])   inf = trans
```

`Architecture.make` links two CREs when they lie within `r` bp of the two anchors of a loop. The vertices are the rows of `cre`; the edges are a table (`src`, `tgt` and the `ep` columns). `add_mcool` reads the contact of each edge from a `.cool` or `.mcool` file into `ep.w`:

```python
A = Architecture.make(cre, loops, r=200).add_mcool("hic.cool")
# [INFO] 4 loops | 4 with CREs at both anchors (100.0%) | loci=6, links=4 (1 trans)
# [INFO] Set distributed weights for 4/4 edges from hic.cool at 200 bp. [w]
A
# -> Architecture(name='Skeleton', loci=6, links=4 [3 cis · 1 trans], edge_props=[w, d], vertex_props=[])
A.to_pandas()                       # the edge table: src, tgt, uid1, uid2, ..., cis, w, d
```

Annotation, strength and hub calling work on the raw contacts `w`. The `vp` columns line up with `cre` by row:

```python
A.annotate(genes).strength().prime_hubs()
A.vp.gene        # -> array(['GENE_A', 'GENE_A', 'GENE_A', 'GENE_B', 'GENE_B', 'GENE_C', 'GENE_C'], dtype=object)
A.vp.strength    # -> array([14.,  7., 12.,  0.,  7.,  7.,  5.])
A.vp.primehub    # -> array([ True,  True,  True, False,  True,  True,  True])

A.normalize()    # an explicit step: observed / expected in ep.n, for key="n" in the calls above
A.components()   # -> array([ 0,  1,  0, -1,  1,  0,  0])   -1 = no links
```

See the [Architecture guide]({{ '/guide/architecture/' | relative_url }}).

---

## 5. Read signal

`cre.signal(bigwigs)` returns one `(rows, tracks, bins)` array; row `i` is row `i` of the `Loci`. The bins of a `-` strand row are reversed, so every row reads from 5' to 3'.

```python
from genomeblocks import signal

S = cre.signal(["ATAC.bw", "H3K27ac.bw"], n_bins=50, flank=1000)
S.shape, S.dtype                    # -> ((7, 2, 50), dtype('float32'))
N = signal.tmm(S)                   # TMM-normalised cube, same shape

promoter = annot["annotation"].to_numpy() == "Promoter-TSS"
axes = cre.plot_heatmap(S, groups={"promoters": promoter, "other": ~promoter}, samples=["ATAC", "H3K27ac"])
axes.shape                          # -> (3, 2)   rows: the profiles, then one per group; one column per track
axes[0, 0].figure.savefig("heatmap.png")
```

See the [Signal guide]({{ '/guide/signal/' | relative_url }}).

---

## 6. Scan motifs

`scan_motifs_matrix` counts the hits of every motif in the window `[centre - r, centre + r)` of every row:

```python
M = cre.scan_motifs_matrix("genome.fa", "motifs.jaspar", r=100, threshold=7.0, norm=False)
M
#                      M1  M2
# uid
# chr1:700-1300(.)      3   0
# chr1:1700-2300(.)     0   0
# chr1:4700-5300(.)     1   3
# chr1:9750-10250(.)    0   2
# chr1:10700-11300(.)   1   2
# chr2:300-800(.)       0   2
# chr2:4800-5300(.)     1   0
```

The three planted copies of each motif are found in the first and third windows. See the [Motifs guide]({{ '/guide/motifs/' | relative_url }}).

---

## 7. Open a view

Three ways to look at a region. All of them take the tables as they are:

```python
# a matplotlib figure: bigWig paths, a Loci, a Pairs, a Genes
fig, axes = gb.browser("chr1:0-12 kb", {"ATAC": "ATAC.bw", "CREs": cre, "loops": loops, "genes": genes})
list(axes)                          # -> ['ATAC', 'CREs', 'loops', 'genes', '_axis']
fig.savefig("browser.png")

# one HTML file that opens igv.js on the regions, with the tracks embedded
gb.igv_html("igv.html", regions=["chr1:0-12 kb"], loci={"CREs": cre}, genes=genes,
            signal={"ATAC": "ATAC.bw"}, architecture=A)

# one interactive HTML file over an Architecture: signal, CREs, loops and genes
v = gb.View(A, genes=genes).signal("ATAC", "ATAC.bw").cres().loops().genes()
v.save("view.html")
```

See the [Browser guide]({{ '/guide/browser/' | relative_url }}).

---

## 8. Hand off to pandas and polars

Every table converts explicitly, and the Arrow protocol lets other libraries take it as it is:

```python
cre.to_pandas()                     # chrom (categorical, genome order), start, end, strand, + cols
import polars as pl
pl.DataFrame(cre).shape             # -> (7, 4)
Loci.from_frame(cre.to_polars()).equals(cre)       # -> True
```

See [Interoperability]({{ '/interoperability/' | relative_url }}) for every input and output.

---

## Next steps

- [Concepts →]({{ '/concepts/' | relative_url }}): the tables, the row as join key, and the rules every call follows.
- [Example: AR & FOXA1 →]({{ '/walkthrough/' | relative_url }}): a complete real-data walkthrough.
- [User Guide →]({{ '/guide/' | relative_url }}): every class and module in depth.

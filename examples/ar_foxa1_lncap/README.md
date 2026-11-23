# AR & FOXA1 in LNCaP (±DHT)

A single, self-contained genomeblocks analysis: how the androgen receptor (AR)
cistrome depends on the pioneer factor FOXA1 after androgen (DHT) stimulation in
LNCaP prostate cancer cells. The notebook runs on genomeblocks 3.0 and holds the
outputs of a full run.

## The workflow ([`ar_foxa1_lncap.ipynb`](ar_foxa1_lncap.ipynb))

1. **Accessible chromatin**: union of ATAC-seq peaks (0h + 4h), merged.
2. **Inside vs outside**: fraction of AR / FOXA1 binding in accessible chromatin.
3. **Filter** to accessible peaks.
4. **Venn**: FOXA1 (0h, 4h) vs AR (4h), defining:
   - **AR+F**: AR 4h peaks that *are* FOXA1-bound (FOXA1-dependent AR)
   - **AR−F**: AR 4h peaks that are *not* FOXA1-bound (FOXA1-independent AR)
5. **Heatmaps** of AR+F / AR−F across all 6 conditions (ATAC reps averaged).
6. **Genomic annotation** pie charts (AR+F vs AR−F).
7. **Motif enrichment**: AR+F vs AR−F, ATAC union as background pool.
8. **ChIP-Atlas enrichment**: GIGGLE scores of every ChIP-Atlas hg38 experiment,
   AR+F against AR−F and the other way round.
9. **Browser view** of `chr19:50,792,009-50,923,669`.

## Data

```bash
./download_data.sh        # → ./data/*.bed, ./data/*.bw  (ChIP-Atlas, hg38)
```

The ChIP-Atlas accessions are documented at the top of `download_data.sh`.

### hg38 reference files

The script does not download these. The notebook expects them under
`data/ref/` (edit the paths in its first code cell to point elsewhere):

| what | path in the notebook |
| --- | --- |
| genome FASTA, with its `.fai` index | `data/ref/hg38.fa` |
| gene GTF (GENCODE v49, protein-coding genes) | `data/ref/gencode.v49.annotation_protein_coding.gtf` |
| motif database (HOCOMOCO v14 core, JASPAR count format) | `data/ref/H14CORE_jaspar_format_lightmotif.txt` |
| chromosome sizes (main chromosomes) | `data/ref/hg38.chrom.sizes` |
| ChIP-Atlas metadata: id, antigen, cell type class, cell type; tab-separated, no header | `data/ref/hg38_tfs_meta.tsv` |
| ChIP-Atlas peak files, one `<SRX>.20.bed.gz` per hg38 experiment | `data/ref/ChIP-Atlas/` |

## Resources

The ChIP-Atlas index is the heavy step: in the run stored in the notebook,
`Atlas.make` read 33,368 files (116.7 million intervals) in 60 s, and the
notebook's memory peaked at 4.3 GB. Every other step takes seconds.

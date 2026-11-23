# Case study: HiChIP + ATAC → super-enhancers, prime hubs, shareable view

Runs the whole recipe with genomeblocks 3:

```
chrom sizes ─▶ Genome
ATAC peaks ─▶ CREs        GTF/GFF3 + ATAC bw ─▶ Genes (isoform-fixed)
HiChIP bedpe + mcool ─▶ Architecture ─▶ O/E · genes · prime hubs
HiChIP allValidPairs ─▶ short-range ends ─▶ MACS3 peaks + coverage bigWig ─▶ SEs
                     ─▶ shared / SE-only / prime-only genes ─▶ View (one HTML)
```

| file | what |
| --- | --- |
| `case_study_se.ipynb` | the notebook, built by `make_notebook.py`; the first code cell holds the input paths |
| `make_notebook.py` | builds the notebook and executes it (`--no-run` builds it without executing) |

Inputs: ATAC peaks and bigWig, H3K27ac HiChIP loops (BEDPE), a 5 kb .mcool,
HiC-Pro allValidPairs, and a GTF or GFF3. The notebook points at the synthetic
benchmark data in `benchmarks/data` (`benchmarks/make_data.py` writes it;
`benchmarks/bench_architecture.py` builds the .mcool). The notebook in this
folder is stored without outputs: run `make_notebook.py` once that data is in
place, or put your own paths in the first code cell. MACS3 must be on `PATH` or
next to the Python interpreter for the short-range peaks. The run writes
`work/` (short-range bigWig, MACS3 peaks, `mesc_view.html`).

The short-range step (`hichip.shortrange_ends` → `fragments` → `to_bigwig`)
replaces an awk | sort | `bedtools genomecov` recipe;
`benchmarks/bench_shortrange.py` times both and compares their ends and their
bedGraphs.

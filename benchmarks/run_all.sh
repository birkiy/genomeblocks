#!/usr/bin/env bash
# Run the benchmarks one at a time, then rebuild the docs Benchmarks page.
# Running them side by side would skew each other's timings.
#
#   PY=/path/to/python ./run_all.sh                  # data, the default benches, the page
#   PY=/path/to/python ./run_all.sh loci intervals   # just these benches, then the page
#
# The default benches run on the synthetic data of make_data.py.
#   import          import cost of each public name
#   loci            Loci against pyranges, bioframe, bedtools (found on PATH) and intervaltree
#
# The others time genomeblocks alone. Run them by name with their data.
#   intervals       GB_BENCH_REAL=dir adds the real tables (optional)
#   loci_api        GB_BENCH_REAL=dir (required)
#   genes_api       GB_BENCH_GTF=annotation.gtf
#   bigwig_handle   GB_BENCH_BIGWIG=file.bw (its results are not on the page)
#   signal          GB_BENCH_SIGNAL_LOCI=table GB_BENCH_SIGNAL_BIGWIGS=a.bw,b.bw (its results are not on the page)
set -euo pipefail
cd "$(dirname "$0")"
PY=${PY:-python}

[[ -f data/hg38.chrom.sizes ]] || "$PY" make_data.py

BENCHES=("$@")
[[ ${#BENCHES[@]} -gt 0 ]] || BENCHES=(import loci)

for b in "${BENCHES[@]}"; do
    echo "=== bench_$b ==="
    "$PY" -W ignore "bench_$b.py" 2>&1 | tee "results/$b.log"
done
"$PY" build_site.py           # the docs Benchmarks page

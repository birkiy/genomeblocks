#!/usr/bin/env python3
"""Genes API of version 3: building the six tables and the per-call interval queries.

The annotation is the GTF / GFF3 named by ``GB_BENCH_GTF`` (for example GENCODE basic);
the queries are the 1M benchmark peaks (``peaks_A_1000000.bed`` in the benchmark data
folder, read as ``bench_intervals.py`` reads them; repeated intervals dropped, since a
``Loci`` holds each interval once).

  make          Genes.make(gtf): parse with polars, records + distinct spans / tss / features
  promoters     G.promoters(1000): start windows of every distinct gene / transcript start
  annot         first build of the annotation index (body, exon, utr5, utr3)
  labels        G.labels(peaks, r=1000), index built
  annotations   G.annotations(peaks, r=1000)
  nearest       G.nearest(peaks): nearest gene start per peak, signed distance
"""
from __future__ import annotations

import os
import sys

import numpy as np
import pandas as pd

from common import DATA, Recorder, timeit

from genomeblocks import Genes, Loci

PEAKS = DATA / "peaks_A_1000000.bed"


def read_peaks(path, assembly) -> Loci:
    """The peaks as a Loci on ``assembly``, each interval once (first row kept)."""
    f = pd.read_csv(path, sep="\t", header=None, usecols=[0, 1, 2], names=["c", "s", "e"])
    codes = assembly.encode(f.c.to_numpy(object))
    s, e = f.s.to_numpy(np.int64), f.e.to_numpy(np.int64)
    _, first = np.unique(np.stack([codes.astype(np.int64), s, e], 1), axis=0, return_index=True)
    keep = np.sort(first)
    return Loci(codes[keep], s[keep], e[keep], assembly=assembly)


def build_annot(G):
    G._annot = None
    return G.annot


if __name__ == "__main__":
    gtf = os.environ.get("GB_BENCH_GTF")
    if not gtf:
        sys.exit("set GB_BENCH_GTF to a GTF / GFF3 annotation (e.g. GENCODE basic)")
    rec = Recorder("genes_api")

    t = timeit(lambda: Genes.make(gtf), repeat=3)
    G = Genes.make(gtf)
    c = G.counts()
    rec.add(step="Genes.make", genes=c["genes"], transcripts=c["transcripts"], links=len(G.links["feature"]),
            spans=len(G.spans), tss=len(G.tss), features=len(G.features), seconds=t["median"], runs=t["runs"])

    t = timeit(lambda: G.promoters(1000), repeat=5)
    rec.add(step="promoters(1000)", n=len(G.tss), seconds=t["median"], runs=t["runs"])

    t = timeit(lambda: build_annot(G), repeat=3)
    rec.add(step="annot (first build)", seconds=t["median"], runs=t["runs"])

    peaks = read_peaks(PEAKS, G.spans.assembly)
    n = len(peaks)
    G.annot
    t = timeit(lambda: G.labels(peaks, r=1000), repeat=3)
    rec.add(step="labels(peaks, r=1000)", n=n, seconds=t["median"], runs=t["runs"], rate=n / t["median"])

    t = timeit(lambda: G.annotations(peaks, r=1000), repeat=3)
    rec.add(step="annotations(peaks, r=1000)", n=n, seconds=t["median"], runs=t["runs"], rate=n / t["median"])

    t = timeit(lambda: G.nearest(peaks), repeat=3)
    rec.add(step="nearest(peaks)", n=n, seconds=t["median"], runs=t["runs"], rate=n / t["median"])

    rec.save(annotation=os.path.basename(gtf), peaks=PEAKS)

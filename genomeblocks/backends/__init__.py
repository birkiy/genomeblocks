"""The engines behind genomeblocks: one per family, no switch.

    module      what it does                               engine
    ─────────   ─────────────────────────────────────────  ─────────────────────────────────────
    intervals   overlap, nearest, merge, point lookups     genomeblocks numpy kernels
    bigwig      reading bigWig signal                      pybigtools
    motifs      scoring motif matrices along sequences     lightmotif
    fasta       fetching sequence                          indexed reader (.fai + mmap) for
                                                           files, in memory for dicts and gzip
    tables      parsing text tables (BED, GTF, pairs)      polars
    graph       graph algorithms on an Architecture        graph-tool
"""

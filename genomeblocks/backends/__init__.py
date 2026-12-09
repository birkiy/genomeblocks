"""The engines behind genomeblocks: one per family, no switch.

    module      what it does                               engine
    ─────────   ─────────────────────────────────────────  ─────────────────────────────────────
    intervals   overlap, nearest, merge, point lookups     genomeblocks numpy kernels
    bigwig      reading bigWig signal                      pybigtools
    cooler      reading contact matrices (.cool, .mcool)   h5py
    readpairs   counting read pairs between rows           pyarrow CSV reader, numpy
                (.pairs, .allValidPairs)
    fasta       fetching sequence                          indexed reader (.fai + mmap) for
                                                           files, in memory for dicts and gzip
    tables      parsing text tables (BED, bedGraph, VCF,   polars
                BEDPE, GTF)
"""

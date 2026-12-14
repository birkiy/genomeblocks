"""Smoke test of the conda package: blocks, relations between their rows, chains over both."""
import numpy as np

import genomeblocks as gb

assert gb.__version__.startswith("3.")

# intervals: set algebra on the numpy kernels
a = gb.Loci.from_records([("chr1", 100, 200), ("chr1", 500, 900), ("chr2", 10, 50)])
b = gb.Loci.from_records([("chr1", 150, 160), ("chr2", 40, 80)])
assert len(a & b) == 2 and len(a - b) == 1
assert a.to_pandas().shape == (3, 4)
assert a.overlap_rows("chr1:150-600").tolist() == [0, 1]

# a genome: regions, promoters, loops between them, and gene records pointing to promoters by row
cre = gb.Loci.from_records([("chr1", 100, 200), ("chr1", 5000, 5100), ("chr1", 9000, 9100)])
promoters = gb.Loci.from_records([("chr1", 1000, 1200), ("chr1", 7000, 7200)])
loops = gb.Pairs(gb.Loci.from_records([("chr1", 0, 500), ("chr1", 1000, 1500), ("chr1", 5000, 5500)]),
                 [0, 1], [1, 2], {"score": np.array([2.0, 5.0])})
genome = gb.Genome("demo", assembly="hg38")
genome["cre"] = cre
genome["promoters"] = promoters
genome["loops"] = loops
genome.add("genes", {"gene_name": np.array(["A", "B"], object), "tss": np.array([0, 1])}, key="gene_name")
genome.relate("cre", "promoters", by="loops")
genome.relate("genes", "promoters", rows="tss")

assert (genome.genes["A"] @ genome.promoters @ genome.loops @ genome.cre).rows().tolist() == [0, 1]
per_gene = (genome.genes @ genome.promoters @ genome.loops @ genome.cre).sum("loops.score").to_pandas()
assert per_gene["loops_score"].tolist() == [7.0, 0.0], per_gene
assert (genome.cre - genome.promoters @ genome.loops).rows().tolist() == [2]
print("genomeblocks", gb.__version__, "ok")

"""Smoke test of the conda package: tables, set algebra, joins through pairs."""
import numpy as np

import genomeblocks as gb

assert gb.__version__.startswith("3.")

# intervals: set algebra on the numpy kernels
a = gb.Loci.from_records([("chr1", 100, 200), ("chr1", 500, 900), ("chr2", 10, 50)])
b = gb.Loci.from_records([("chr1", 150, 160), ("chr2", 40, 80)])
assert len(a & b) == 2 and len(a - b) == 1
assert len(a | b) == 3 and len(a + b) == 5                 # a union of sites, and every row of both
assert a.to_pandas().shape == (3, 4)
assert a.overlap_rows("chr1:150-600").tolist() == [0, 1]

# regions, promoters and the loops between them
cre = gb.Loci.from_records([("chr1", 100, 200), ("chr1", 5000, 5100), ("chr1", 9000, 9100)])
promoters = gb.Loci.from_records([("chr1", 1000, 1200), ("chr1", 7000, 7200)])
loops = gb.Pairs(gb.Loci.from_records([("chr1", 0, 500), ("chr1", 1000, 1500), ("chr1", 5000, 5500)]),
                 [0, 1], [1, 2], {"score": np.array([2.0, 5.0])})

join = promoters @ loops @ cre                             # pairs of a promoter and a region that a loop joins
assert join.count().tolist() == [2, 0]
assert join.sum("score").tolist() == [7.0, 0.0]
assert (cre - promoters @ loops).starts.tolist() == [9000]
print("genomeblocks", gb.__version__, "ok")

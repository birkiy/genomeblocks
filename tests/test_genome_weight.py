"""The weight of a join from a block of its route: ``a @ genome.calls.dosage @ b``, ``matrix("calls.dosage")``.

The example is small enough to check by hand. Four CREs, the first two overlapping; six variant
records of three patients, two of them at one base that lies in both overlapping CREs; a fourth
patient without a record; two loops, and two genes that stand at loop anchors.

    cre   span               x       records in it (sample, dosage)
    c0    chr1:100-200       1       r0 (P1, 1), r1 (P2, 2), r2 (P1, 1)
    c1    chr1:150-300       10      r0 (P1, 1), r1 (P2, 2), r5 (P2, 1)
    c2    chr1:1000-1100     100     r3 (P1, 2, deletion)
    c3    chr2:0-100         NaN     none; r4 (P3) lies in no CRE

    loop  end 1             end 2              score   joins
    L0    chr1:100-110      chr1:1000-1010     3       c0 - c2, gene G1 at end 2
    L1    chr1:290-300      chr2:10-20         5       c1 - c3, gene G2 at end 2
"""
import numpy as np
import pandas as pd
import pytest

import genomeblocks as gb

CARRIER = np.array([[1, 1, 0, 0],
                    [1, 1, 0, 0],
                    [1, 0, 0, 0],
                    [0, 0, 0, 0]])
DOSAGE = np.array([[2, 2, 0, 0],                             # P1: r0 + r2, P2: r1
                   [1, 3, 0, 0],                             # P1: r0, P2: r1 + r5
                   [2, 0, 0, 0],                             # P1: r3
                   [0, 0, 0, 0]], float)
COUNT = np.array([[2, 1, 0, 0],
                  [1, 2, 0, 0],
                  [1, 0, 0, 0],
                  [0, 0, 0, 0]])


def frame(rows, names=("chrom", "start", "end")):
    return pd.DataFrame(rows, columns=list(names))


@pytest.fixture
def genome():
    g = gb.Genome("cohort")
    cre = gb.Loci.from_frame(frame([("chr1", 100, 200), ("chr1", 150, 300), ("chr1", 1000, 1100), ("chr2", 0, 100)]))
    cre["x"] = np.array([1.0, 10.0, 100.0, np.nan])
    g.add("cre", cre)
    calls = pd.DataFrame({"sample": ["P1", "P2", "P1", "P1", "P3", "P2"],
                          "chrom": ["chr1"] * 6,
                          "start": [160, 160, 120, 1050, 5000, 250],
                          "end": [161, 161, 121, 1052, 5001, 251],
                          "type": ["snv", "snv", "snv", "deletion", "snv", "snv"],
                          "dosage": np.array([1, 2, 1, 2, 1, 1], np.int8),
                          "vaf": [0.5, np.nan, 0.25, 0.75, 0.5, 0.125]})
    g.add("calls", gb.Block(calls, at=("chrom", "start", "end"), key="sample"))
    g.add("patients", {"sample": np.array(["P1", "P2", "P3", "P4"], object), "age": np.array([61, 70, 55, 48])},
          key="sample")
    g.add("loops", gb.Pairs.from_frame(frame(
        [("chr1", 100, 110, "chr1", 1000, 1010, 3.0, "L0"), ("chr1", 290, 300, "chr2", 10, 20, 5.0, "L1")],
        ("chrom1", "start1", "end1", "chrom2", "start2", "end2", "score", "name"))))
    genes = pd.DataFrame({"gene_name": ["G1", "G2"], "chrom": ["chr1", "chr2"], "start": [1000, 10], "end": [1010, 20]})
    g.add("genes", gb.Block(genes, at=("chrom", "start", "end"), key="gene_name"))
    return g


def test_the_carrier_and_the_burden_matrix_of_a_cohort(genome):
    burden = genome.cre @ genome.calls @ genome.patients
    carrier = burden.matrix()
    assert carrier.dtype == np.int8 and np.array_equal(carrier.toarray(), CARRIER)
    m = burden.matrix("calls.dosage")
    assert m.dtype == np.float64 and np.array_equal(m.toarray(), DOSAGE)
    count = burden.matrix("calls")
    assert count.dtype == np.int64 and np.array_equal(count.toarray(), COUNT)


def test_a_column_of_a_block_chosen_as_the_weight_of_the_join(genome):
    burden = genome.cre @ genome.calls.dosage @ genome.patients
    assert repr(burden).startswith("Chain(cohort: cre @ calls_loci @ calls.dosage @ patients)")
    assert np.array_equal(burden.matrix().toarray(), DOSAGE)
    assert np.array_equal(burden.matrix("calls").toarray(), COUNT)               # a weight named wins
    per_cre = burden.sum().to_pandas()
    assert per_cre["calls_dosage"].tolist() == [4.0, 4.0, 2.0, 0.0]               # r0 + r1 + r2, r0 + r1 + r5, r3
    assert per_cre.equals((genome.cre @ genome.calls @ genome.patients).sum("calls.dosage").to_pandas())
    assert np.array_equal(burden.sum(1), DOSAGE.sum(1)) and np.array_equal(burden.sum(0), DOSAGE.sum(0))


def test_sum_counts_a_weighted_row_once_per_starting_row_and_the_matrix_once_per_pair(genome):
    k = genome.calls.dosage @ genome.cre                                           # r0 and r1 lie in c0 and c1
    assert k.sum().to_pandas()["calls_dosage"].tolist() == [1.0, 2.0, 1.0, 2.0, 0.0, 1.0]
    assert np.array_equal(k.sum(1), [2.0, 4.0, 1.0, 2.0, 0.0, 1.0])


def test_the_weight_on_the_first_and_on_the_last_block(genome):
    pattern = (genome.calls @ genome.cre).matrix().toarray()
    dosage = np.array([1, 2, 1, 2, 1, 1], float)
    assert np.array_equal((genome.calls.dosage @ genome.cre).matrix().toarray(), dosage[:, None] * pattern)
    assert np.array_equal((genome.cre @ genome.calls.dosage).matrix().toarray(), pattern.T * dosage[None, :])
    assert np.array_equal((genome.calls @ genome.cre).matrix("cre.x").toarray(),
                          pattern * np.nan_to_num([1.0, 10.0, 100.0, np.nan])[None, :])


def test_the_weight_belongs_to_the_occurrence_where_it_is_written(genome):
    pattern = (genome.cre @ genome.loops @ genome.cre).matrix().toarray()
    assert np.array_equal(pattern, [[0, 0, 1, 0], [0, 0, 0, 1], [1, 0, 0, 0], [0, 1, 0, 0]])
    second = genome.cre @ genome.loops @ genome.cre.x
    assert repr(second).startswith("Chain(cohort: cre @ loops @ cre.x)")
    assert np.array_equal(second.matrix().toarray(), [[0, 0, 100, 0], [0, 0, 0, 0], [1, 0, 0, 0], [0, 10, 0, 0]])
    assert np.array_equal(second.matrix().toarray(), second.matrix("cre_2.x").toarray())
    first = genome.cre.x @ genome.loops @ genome.cre
    assert np.array_equal(first.matrix().toarray(), [[0, 0, 1, 0], [0, 0, 0, 10], [100, 0, 0, 0], [0, 0, 0, 0]])
    assert np.array_equal(first.matrix().toarray(), first.matrix("cre.x").toarray())


def test_a_block_weight_through_a_pairs_block(genome):
    j = genome.genes @ genome.loops @ genome.cre.x
    assert np.array_equal(j.matrix().toarray(), [[1, 0, 0, 0], [0, 10, 0, 0]])
    assert np.array_equal(j.matrix("loops.score").toarray(), [[3, 0, 0, 0], [0, 5, 0, 0]])     # the pairs column
    assert j.sum().to_pandas()["cre_x"].tolist() == [1.0, 10.0]


def test_nan_adds_nothing(genome):
    m = (genome.cre @ genome.calls.vaf @ genome.patients).matrix().toarray()
    assert np.array_equal(m, [[0.75, 0, 0, 0], [0.5, 0.125, 0, 0], [0.75, 0, 0, 0], [0, 0, 0, 0]])   # r1 is NaN
    assert np.array_equal((genome.cre @ genome.loops @ genome.cre.x).matrix().toarray()[1], [0, 0, 0, 0])


def test_a_filtered_block_keeps_its_filter_and_its_weight(genome):
    deletions = genome.calls.where("type == 'deletion'").dosage
    j = genome.cre @ deletions @ genome.patients
    assert np.array_equal(j.matrix().toarray(), [[0, 0, 0, 0], [0, 0, 0, 0], [2, 0, 0, 0], [0, 0, 0, 0]])
    p1 = genome.cre @ genome.calls["P1"].dosage
    assert np.array_equal(p1.matrix().sum(1).A1, [2, 1, 2, 0])


def test_the_set_operators_treat_a_weighted_block_as_a_weighted_pairs_block(genome):
    kept = genome.calls.dosage & genome.cre.where("x >= 100")                    # rows of calls, weight kept
    assert kept.rows().tolist() == [3]
    assert np.array_equal((kept @ genome.patients).matrix().toarray(), [[0, 0, 0, 0]] * 3 + [[2, 0, 0, 0]] + [[0] * 4] * 2)
    assert (genome.cre & genome.calls.dosage).rows().tolist() == [0, 1, 2]      # on the right: rows only
    started = (genome.cre @ genome.calls.dosage) & genome.patients["P2"]           # a join answers with its start
    assert started.rows().tolist() == [0, 1]
    with pytest.raises(TypeError, match="needs a column"):
        (started @ genome.calls @ genome.patients).sum()
    either = genome.calls.dosage | genome.calls["P3"]
    with pytest.raises(TypeError, match="needs a column"):
        (genome.cre @ either @ genome.patients).sum()


def test_what_cannot_weigh_a_join_raises(genome):
    with pytest.raises(AttributeError, match=r"calls.type is not a number column, so it cannot weigh a join; read it "
                                             r"with column\('type'\) or where\(\)"):
        genome.calls.type
    with pytest.raises(TypeError, match="loops.name is not a number column"):        # the pairs block as before
        genome.loops.name
    assert hasattr(genome.cre, "chrom") is False and hasattr(genome.cre, "strand") is False
    with pytest.raises(TypeError, match="expected a Loci, a region string .* not Chain"):   # its own message
        genome.data("cre").overlap_rows(genome.cre)
    with pytest.raises(ValueError, match="cannot parse region"):
        gb.Locus.parse(genome.cre)
    with pytest.raises(TypeError, match="calls.type is not a number column"):
        (genome.cre @ genome.calls @ genome.patients).matrix("calls.type")
    with pytest.raises(ValueError, match="one weight, and cre.x and calls.dosage are two"):
        genome.cre.x @ genome.calls.dosage
    with pytest.raises(ValueError, match="one weight, and cre.x and loops.score are two"):
        genome.cre.x @ genome.loops.score @ genome.cre
    with pytest.raises(ValueError, match="one weight"):
        genome.calls.dosage.vaf
    j = genome.cre @ genome.calls @ genome.patients
    with pytest.raises(ValueError, match=r"block of the route \('cre', 'calls_loci', 'calls', 'patients'\)"):
        j.matrix("dosage")
    with pytest.raises(ValueError, match="neither a block of the route"):
        j.matrix("nope.dosage")
    with pytest.raises(ValueError, match="no column 'nope'"):
        j.matrix("calls.nope")
    with pytest.raises(AttributeError, match=r"named in matrix\('calls.dosage'\)"):
        (genome.cre @ genome.calls).dosage                                          # a join: name it in matrix()
    assert callable(genome.calls.count)                                            # a method of Chain is never a column


@pytest.mark.parametrize("seed", [0, 1, 2, 3, 4])
def test_the_weighted_matrix_is_the_pivot_of_the_routes(seed):
    rng = np.random.default_rng(seed)
    g = gb.Genome("random")
    s = rng.integers(0, 5_000, 30)
    g.add("cre", gb.Loci.from_frame(frame([("chr1", int(a), int(a + w)) for a, w in zip(s, rng.integers(20, 600, 30))]),
                                    on_duplicate="first"))
    n = 200
    start = rng.integers(0, 5_000, n)
    end = start + rng.integers(1, 30, n)
    start[n // 2:], end[n // 2:] = start[: n - n // 2], end[: n - n // 2]       # records that share a position
    patients = np.array([f"P{k}" for k in range(12)], object)
    calls = pd.DataFrame({"sample": rng.choice(patients[:10], n), "chrom": "chr1", "start": start, "end": end,
                          "dosage": rng.integers(1, 3, n).astype(np.int8)})
    g.add("calls", gb.Block(calls, at=("chrom", "start", "end"), key="sample"))
    g.add("patients", {"sample": patients}, key="sample")
    j = g.cre @ g.calls @ g.patients
    routes = j.collect()[["cre", "calls", "patients"]].drop_duplicates().to_numpy()
    shape = (len(g.cre), len(patients))
    dosage, count = np.zeros(shape), np.zeros(shape, np.int64)
    np.add.at(dosage, (routes[:, 0], routes[:, 2]), calls["dosage"].to_numpy()[routes[:, 1]])
    np.add.at(count, (routes[:, 0], routes[:, 2]), 1)
    assert np.array_equal(j.matrix("calls.dosage").toarray(), dosage)
    assert np.array_equal((g.cre @ g.calls.dosage @ g.patients).matrix().toarray(), dosage)
    assert np.array_equal(j.matrix("calls").toarray(), count)
    assert np.array_equal(j.matrix().toarray(), (count > 0).astype(np.int8))

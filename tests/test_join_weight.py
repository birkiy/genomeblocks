"""The weight of a join from a step of its route: ``a @ calls.dosage``, ``array("records.dosage")``.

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

# per CRE and patient (P1, P2, P3: the patients with a record)
DOSAGE = np.array([[2, 2, 0],                                # P1: r0 + r2, P2: r1
                   [1, 3, 0],                                # P1: r0, P2: r1 + r5
                   [2, 0, 0],                                # P1: r3
                   [0, 0, 0]], float)
COUNT = np.array([[2, 1, 0],
                  [1, 2, 0],
                  [1, 0, 0],
                  [0, 0, 0]])
PATTERN = np.array([[1, 1, 1, 0, 0, 0],                      # CRE x record: the record stands in the CRE
                    [1, 1, 0, 0, 0, 1],
                    [0, 0, 0, 1, 0, 0],
                    [0, 0, 0, 0, 0, 0]])
DOSE = np.array([1, 2, 1, 2, 1, 1], float)


def frame(rows, names=("chrom", "start", "end")):
    return pd.DataFrame(rows, columns=list(names))


@pytest.fixture
def cohort():
    cre = gb.Loci.from_frame(frame([("chr1", 100, 200), ("chr1", 150, 300), ("chr1", 1000, 1100), ("chr2", 0, 100)]))
    cre["x"] = np.array([1.0, 10.0, 100.0, np.nan])
    calls = gb.Block(pd.DataFrame({"sample": ["P1", "P2", "P1", "P1", "P3", "P2"],
                                   "chrom": ["chr1"] * 6,
                                   "start": [160, 160, 120, 1050, 5000, 250],
                                   "end": [161, 161, 121, 1052, 5001, 251],
                                   "type": ["snv", "snv", "snv", "deletion", "snv", "snv"],
                                   "dosage": np.array([1, 2, 1, 2, 1, 1], np.int8),
                                   "vaf": [0.5, np.nan, 0.25, 0.75, 0.5, 0.125]}), at=("chrom", "start", "end"))
    loops = gb.Pairs.from_frame(frame(
        [("chr1", 100, 110, "chr1", 1000, 1010, 3.0, "L0"), ("chr1", 290, 300, "chr2", 10, 20, 5.0, "L1")],
        ("chrom1", "start1", "end1", "chrom2", "start2", "end2", "score", "name")))
    genes = gb.Block(pd.DataFrame({"gene_name": ["G1", "G2"], "chrom": ["chr1", "chr2"], "start": [1000, 10],
                                   "end": [1010, 20]}), at=("chrom", "start", "end"))
    return cre, calls, loops, genes


def test_products_of_join_arrays_count_past_a_small_integer():
    n = 256 + 300                                                            # P1 256 records, P2 300, in one region
    calls = gb.Block(pd.DataFrame({"chrom": "chr1", "start": np.arange(n), "end": np.arange(n) + 1,
                                   "sample": ["P1"] * 256 + ["P2"] * 300, "one": np.ones(n, np.int8)}),
                     at=("chrom", "start", "end"))
    cre = gb.Loci.from_records([("chr1", 0, 1000), ("chr1", 5000, 6000)])
    M, _ = calls.indicator("sample")
    C = (cre @ calls).array()
    assert (C @ M).toarray().tolist() == [[256, 300], [0, 0]]
    assert (C @ C.T).toarray().tolist() == [[n, 0], [0, 0]]
    assert (M.T @ M).toarray().tolist() == [[256, 0], [0, 300]]
    assert ((cre @ calls) @ calls["one"]).tolist() == [n, 0]


def test_the_carrier_and_the_burden_matrix_of_a_cohort(cohort):
    cre, calls, loops, genes = cohort
    M, samples = calls.indicator("sample")
    assert samples.tolist() == ["P1", "P2", "P3"]
    j = cre @ calls
    pattern = j.array()
    assert pattern.dtype == np.int64 and np.array_equal(pattern.toarray(), PATTERN)
    assert np.array_equal((pattern @ M).toarray(), COUNT) and np.array_equal((pattern @ M > 0).toarray(), COUNT > 0)
    m = j.array("records.dosage")
    assert m.dtype == np.float64 and np.array_equal((m @ M).toarray(), DOSAGE)
    count = j.array("records")
    assert count.dtype == np.int64 and np.array_equal(count.toarray(), PATTERN)


def test_a_column_of_records_chosen_as_the_weight_of_the_join(cohort):
    cre, calls, loops, genes = cohort
    M, _ = calls.indicator("sample")
    burden = cre @ calls.dosage
    assert repr(burden).startswith("Chain(loci @ positions @ records.dosage)")
    assert np.array_equal((burden.array() @ M).toarray(), DOSAGE)
    assert np.array_equal(burden.array("records").toarray(), PATTERN)           # a weight named wins
    per_cre = burden.sum()
    assert per_cre.tolist() == [4.0, 4.0, 2.0, 0.0]                             # r0 + r1 + r2, r0 + r1 + r5, r3
    assert np.array_equal(per_cre, (cre @ calls).sum("dosage"))
    assert np.array_equal(burden.sum(1), DOSAGE.sum(1)) and np.array_equal(burden.sum(0), PATTERN.T @ np.ones(4) * DOSE)


def test_sum_counts_a_weighted_row_once_per_starting_row_and_the_matrix_once_per_pair(cohort):
    cre, calls, loops, genes = cohort
    k = calls.dosage @ cre                                                      # r0 and r1 lie in c0 and c1
    assert k.sum().tolist() == [1.0, 2.0, 1.0, 2.0, 0.0, 1.0]
    assert np.array_equal(k.sum(1), [2.0, 4.0, 1.0, 2.0, 0.0, 1.0])


def test_the_weight_on_the_first_and_on_the_last_step(cohort):
    cre, calls, loops, genes = cohort
    pattern = (calls @ cre).array().toarray()
    assert np.array_equal(pattern, PATTERN.T)
    assert np.array_equal((calls.dosage @ cre).array().toarray(), DOSE[:, None] * pattern)
    assert np.array_equal((cre @ calls.dosage).array().toarray(), pattern.T * DOSE[None, :])
    assert np.array_equal((calls @ cre).array("loci.x").toarray(),
                          pattern * np.nan_to_num([1.0, 10.0, 100.0, np.nan])[None, :])


def test_the_weight_belongs_to_the_step_it_names(cohort):
    cre, calls, loops, genes = cohort
    j = cre @ loops @ cre
    assert np.array_equal(j.array().toarray(), [[0, 0, 1, 0], [0, 0, 0, 1], [1, 0, 0, 0], [0, 1, 0, 0]])
    assert np.array_equal(j.array("loci_2.x").toarray(), [[0, 0, 100, 0], [0, 0, 0, 0], [1, 0, 0, 0], [0, 10, 0, 0]])
    assert np.array_equal(j.array("loci.x").toarray(), [[0, 0, 1, 0], [0, 0, 0, 10], [100, 0, 0, 0], [0, 0, 0, 0]])


def test_a_step_weight_through_pairs(cohort):
    cre, calls, loops, genes = cohort
    j = genes @ loops @ cre
    assert np.array_equal(j.array("loci.x").toarray(), [[1, 0, 0, 0], [0, 10, 0, 0]])
    assert np.array_equal(j.array("score").toarray(), [[3, 0, 0, 0], [0, 5, 0, 0]])     # the pairs column
    assert j.sum("loci.x").tolist() == [1.0, 10.0]


def test_nan_adds_nothing(cohort):
    cre, calls, loops, genes = cohort
    M, _ = calls.indicator("sample")
    m = ((cre @ calls.vaf).array() @ M).toarray()
    assert np.array_equal(m, [[0.75, 0, 0], [0.5, 0.125, 0], [0.75, 0, 0], [0, 0, 0]])   # r1 is NaN
    assert np.array_equal((cre @ loops @ cre).array("loci_2.x").toarray()[1], [0, 0, 0, 0])


def test_a_subset_of_records_keeps_its_weight(cohort):
    cre, calls, loops, genes = cohort
    deletions = calls.where("type == 'deletion'")
    M, samples = deletions.indicator("sample")
    assert samples.tolist() == ["P1"]
    assert np.array_equal(((cre @ deletions.dosage).array() @ M).toarray(), [[0], [0], [2], [0]])
    assert np.array_equal((cre @ calls.where(sample="P1").dosage).array().sum(1), [2, 1, 2, 0])
    assert (cre & calls).starts.tolist() == [100, 150, 1000]
    started = (cre @ calls.dosage) & calls.where(sample="P2")                    # a join answers with its start
    assert started.starts.tolist() == [100, 150]


def test_what_cannot_weigh_a_join_raises(cohort):
    cre, calls, loops, genes = cohort
    with pytest.raises(AttributeError, match=r"Block.type: 'type' is not a number column, so it does not weigh a join; "
                                             r"read it as obj\['type'\]"):
        calls.type
    with pytest.raises(AttributeError, match="Pairs.name: 'name' is not a number column"):
        loops.name
    with pytest.raises(TypeError, match="overlap_rows takes one region"):
        cre.overlap_rows(cre)
    with pytest.raises(ValueError, match="cannot parse region"):
        gb.Locus.parse(cre @ calls)
    with pytest.raises(TypeError, match="records.type is not a number column"):
        (cre @ calls).array("records.type")
    with pytest.raises(ValueError, match="a join has one weight, and pairs.score and records.dosage are two"):
        cre @ loops.score @ calls.dosage
    with pytest.raises(AttributeError, match="no attribute 'vaf'"):
        calls.dosage.vaf
    j = cre @ calls
    assert np.array_equal(j.array("dosage").toarray(), j.array("records.dosage").toarray())   # one step has it
    with pytest.raises(ValueError, match="neither a step of the route"):
        j.array("nope.dosage")
    with pytest.raises(ValueError, match="no column 'nope'"):
        j.array("records.nope")
    with pytest.raises(AttributeError, match="no attribute 'dosage'"):
        (cre @ calls).dosage                                                    # a join: name it in array()


@pytest.mark.parametrize("seed", [0, 1, 2, 3, 4])
def test_the_weighted_matrix_is_the_pivot_of_the_routes(seed):
    rng = np.random.default_rng(seed)
    s = rng.integers(0, 5_000, 30)
    cre = gb.Loci.from_frame(frame([("chr1", int(a), int(a + w)) for a, w in zip(s, rng.integers(20, 600, 30))]),
                             on_duplicate="first")
    n = 200
    start = rng.integers(0, 5_000, n)
    end = start + rng.integers(1, 30, n)
    start[n // 2:], end[n // 2:] = start[: n - n // 2], end[: n - n // 2]       # records that share a position
    patients = np.array([f"P{k}" for k in range(10)], object)
    frame_ = pd.DataFrame({"sample": rng.choice(patients, n), "chrom": "chr1", "start": start, "end": end,
                           "dosage": rng.integers(1, 3, n).astype(np.int8)})
    calls = gb.Block(frame_, at=("chrom", "start", "end"))
    M, samples = calls.indicator("sample")
    col = {p: k for k, p in enumerate(samples)}
    j = cre @ calls
    routes = j.collect()[["loci", "records"]].drop_duplicates().to_numpy()
    shape = (len(cre), len(samples))
    dosage, count = np.zeros(shape), np.zeros(shape, np.int64)
    patient = np.array([col[p] for p in frame_["sample"]])
    np.add.at(dosage, (routes[:, 0], patient[routes[:, 1]]), frame_["dosage"].to_numpy()[routes[:, 1]])
    np.add.at(count, (routes[:, 0], patient[routes[:, 1]]), 1)
    assert np.array_equal((j.array("records.dosage") @ M).toarray(), dosage)
    assert np.array_equal(((cre @ calls.dosage).array() @ M).toarray(), dosage)
    assert np.array_equal((j.array() @ M).toarray(), count)

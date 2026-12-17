"""Pairs (reference/04-pairs-architecture.md, section `Pairs`), written from the page.

Expected values are worked out by hand in each test or by brute force over the
anchors (half-open overlap, strand ignored).
"""
import gzip
import re
import warnings

import numpy as np
import pandas as pd
import pytest

from genomeblocks import Assembly, Loci, Locus, Pairs
from genomeblocks._props import Props

SYM = np.array([".", "+", "-"], dtype=object)
BEDPE_COLUMNS = ["chrom1", "start1", "end1", "chrom2", "start2", "end2"]
FULL_COLUMNS = BEDPE_COLUMNS + ["name", "score", "strand1", "strand2"]

# The conftest `bedpe_path` file:
#   l1 chr1 900 1100 + | chr1 4900 5100 -    score 5
#   l2 chr1 1900 2100 + | chr1 10900 11100 + score 3
#   l3 chr1 900 1100 - | chr2 500 600 +      score 1   (trans)
#   l4 chr2 500 600 + | chr2 5000 5100 +     score 2
# Distinct anchor ends in genome order (chrom rank, start, end, strand . < + < -):
FIXTURE_ANCHORS = ["chr1:900-1100(+)", "chr1:900-1100(-)", "chr1:1900-2100(+)", "chr1:4900-5100(-)",
                   "chr1:10900-11100(+)", "chr2:500-600(+)", "chr2:5000-5100(+)"]
FIXTURE_A = [0, 2, 1, 5]
FIXTURE_B = [3, 4, 5, 6]


def uids(L):
    """`chrom:start-end(strand)` per row, from the basic columns."""
    return [f"{c}:{s}-{e}({SYM[t]})" for c, s, e, t in zip(L.chroms, L.starts.tolist(), L.ends.tolist(),
                                                          L.strands.tolist())]


def loops(P):
    """Each loop as its two anchor uids, in loop order."""
    u = uids(P.anchors)
    return [(u[i], u[j]) for i, j in zip(P.a.tolist(), P.b.tolist())]


def write(tmp_path, name, text):
    p = tmp_path / name
    p.write_text(text)
    return str(p)


def bedpe(*rows):
    return "".join("\t".join(str(x) for x in r) + "\n" for r in rows)


def anchors4():
    """Four distinct anchors on one Assembly: rows 0..3."""
    a = Assembly(["chr1", "chr2"])
    return Loci(np.array([0, 0, 0, 1], np.int32), [100, 500, 900, 100], [200, 600, 1000, 200],
                np.array([0, 1, 0, 2], np.int8), assembly=a)


def brute_any(anchor_rows, query_rows, r=0):
    """Per anchor (chrom, start, end): does it, widened by r (start clipped at 0), share a base with a query?"""
    out = []
    for c, s, e in anchor_rows:
        s, e = max(s - r, 0), e + r
        out.append(any(qc == c and s < qe and qs < e for qc, qs, qe in query_rows))
    return np.array(out, bool)


def anchor_rows(P):
    return list(zip(P.anchors.chroms, P.anchors.starts.tolist(), P.anchors.ends.tolist()))


# ── __init__ ─────────────────────────────────────────────────────────────────

def test_init_stores_anchors_by_reference_and_pointers_as_int64():
    L = anchors4()
    P = Pairs(L, [0, 1, 2], [3, 3, 0])
    assert P.anchors is L and P.assembly is L.assembly
    assert P.a.dtype == np.int64 and P.b.dtype == np.int64
    assert P.a.tolist() == [0, 1, 2] and P.b.tolist() == [3, 3, 0]
    assert len(P) == 3 and P.filename is None and P.meta == {}
    assert loops(P) == [("chr1:100-200(.)", "chr2:100-200(-)"), ("chr1:500-600(+)", "chr2:100-200(-)"),
                        ("chr1:900-1000(.)", "chr1:100-200(.)")]


def test_init_freezes_pointers_sharing_read_only_and_copying_writable():
    L = anchors4()
    ro = np.array([0, 1], np.int64)
    ro.flags.writeable = False
    w = np.array([2, 3], np.int64)
    P = Pairs(L, ro, w)
    assert np.shares_memory(P.a, ro)                      # read-only int64 input is shared
    assert not np.shares_memory(P.b, w)                   # writable input is copied once
    assert not P.a.flags.writeable and not P.b.flags.writeable
    w[0] = 0                                              # the caller's array stays writable
    assert P.b.tolist() == [2, 3]
    i32 = np.array([0, 1], np.int32)                      # another dtype is cast, not shared
    Q = Pairs(L, i32, [1, 2])
    assert Q.a.dtype == np.int64 and not Q.a.flags.writeable


def test_init_pointer_lengths_must_match():
    with pytest.raises(ValueError, match="both ends need one row per loop"):
        Pairs(anchors4(), [0, 1], [2])


@pytest.mark.parametrize("bad", [-1, 4])
def test_init_row_outside_anchors_raises_index_error(bad):
    with pytest.raises(IndexError):
        Pairs(anchors4(), [0, bad], [1, 2])
    with pytest.raises(IndexError):
        Pairs(anchors4(), [0, 1], [bad, 2])


def test_init_repeated_loop_raises_naming_loop_and_fix():
    with pytest.raises(ValueError) as e:
        Pairs(anchors4(), [0, 2, 0], [1, 3, 1])
    msg = str(e.value)
    assert "chr1:100-200(.)" in msg and "chr1:500-600(+)" in msg   # the first repeated loop, as uids
    assert "on_duplicate" in msg and "first" in msg


def test_init_repeated_loop_count_is_rows_repeating_an_earlier_loop():
    # loop (0, 1) on three rows (2 repeats), loop (2, 3) on four rows (3 repeats), and (1, 0) repeats (0, 1)
    with pytest.raises(ValueError) as e:
        Pairs(anchors4(), [0, 0, 0, 2, 2, 2, 2, 1], [1, 1, 1, 3, 3, 3, 3, 0])
    assert re.search(r"\b6\b", str(e.value))


def test_init_a_loop_has_no_direction_but_keeps_the_order_it_was_given():
    with pytest.raises(ValueError, match="1 loop\\(s\\) repeat an earlier loop; the first is row 1"):
        Pairs(anchors4(), [0, 1], [1, 0])
    assert loops(Pairs(anchors4(), [1], [0])) == [("chr1:500-600(+)", "chr1:100-200(.)")]


def test_init_requires_a_loci():
    with pytest.raises(TypeError):
        Pairs(pd.DataFrame({"chrom": ["chr1"], "start": [0], "end": [10]}), [0], [0])


def test_init_cols_become_a_props_of_read_only_arrays():
    L = anchors4()
    w = np.array([1.0, 2.0])
    ro = np.array(["x", "y"], dtype=object)
    ro.flags.writeable = False
    src = {"score": w, "name": ro, "lst": [7, 8]}
    P = Pairs(L, [0, 1], [2, 3], src)
    assert isinstance(P.cols, Props) and P.cols is not src
    assert list(P.cols) == ["score", "name", "lst"]
    assert all(isinstance(v, np.ndarray) and not v.flags.writeable for v in P.cols.values())
    assert np.shares_memory(P.cols["name"], ro)
    assert not np.shares_memory(P.cols["score"], w)
    w[0] = 99.0                                           # the caller's array stays writable and apart
    assert P.cols["score"].tolist() == [1.0, 2.0] and P.cols["lst"].tolist() == [7, 8]
    assert P.cols.score is P.cols["score"]                # Props attribute access


def test_init_cols_lengths_are_not_checked_and_filename_is_stored():
    P = Pairs(anchors4(), [0, 1, 2, 3], [1, 2, 3, 0], {"x": [1]}, filename="loops.bedpe")
    assert len(P) == 4 and P.cols["x"].tolist() == [1] and P.filename == "loops.bedpe"


# ── class invariants: read-only state, derived columns ──────────────────────

def test_pointers_are_read_only_and_have_no_setter(bedpe_path):
    P = Pairs.read(bedpe_path)
    with pytest.raises(ValueError, match="read-only"):
        P.a[0] = 1
    with pytest.raises(ValueError, match="read-only"):
        P.b[:] = 0
    for name in ("anchors", "a", "b"):
        with pytest.raises(AttributeError):
            setattr(P, name, getattr(P, name))
    with pytest.raises(ValueError, match="read-only"):
        P.anchors.starts[0] = 0
    assert P.a.tolist() == FIXTURE_A and P.b.tolist() == FIXTURE_B


@pytest.mark.parametrize("name", ["assembly", "mids1", "mids2", "is_cis", "distance", "columns", "shape"])
def test_derived_attributes_have_no_setter(bedpe_path, name):
    P = Pairs.read(bedpe_path)
    with pytest.raises(AttributeError):
        setattr(P, name, getattr(P, name))


def test_cols_values_are_read_only_and_replaced_not_edited(bedpe_path):
    P = Pairs.read(bedpe_path)
    with pytest.raises(ValueError, match="read-only"):
        P.cols["score"][0] = 0.0
    new = np.array([1.0, 2.0, 3.0, 4.0])
    P.cols["score"] = new
    assert not P.cols["score"].flags.writeable and not np.shares_memory(P.cols["score"], new)
    new[0] = -1.0
    assert P.cols["score"].tolist() == [1.0, 2.0, 3.0, 4.0]


def test_cols_filename_meta_are_plain_settable_attributes(bedpe_path):
    P = Pairs.read(bedpe_path)
    P.filename = None
    P.meta = {"k": 1}
    P.cols = Props({"w": np.arange(4.0)})
    assert P.filename is None and P.meta == {"k": 1} and P.cols["w"].tolist() == [0.0, 1.0, 2.0, 3.0]


def test_derived_columns_on_anchors(bedpe_path):
    P = Pairs.read(bedpe_path)
    assert P.assembly is P.anchors.assembly
    assert P.mids1.dtype == np.int64 and P.mids1.tolist() == [1000, 2000, 1000, 550]
    assert P.mids2.tolist() == [5000, 11000, 550, 5050]
    assert P.is_cis.dtype == bool and P.is_cis.tolist() == [True, True, False, True]
    assert P.distance.dtype == np.float64 and P.distance.tolist() == [4000.0, 9000.0, np.inf, 4500.0]


def test_distance_is_a_new_writable_array_each_access(bedpe_path):
    P = Pairs.read(bedpe_path)
    d = P.distance
    d[0] = -1.0
    assert P.distance[0] == 4000.0 and P.distance is not P.distance


def test_columns_and_shape(tmp_path, bedpe_path):
    P = Pairs.read(bedpe_path)
    assert P.columns == FULL_COLUMNS and P.shape == (4, 10)
    six = Pairs.read(write(tmp_path, "six.bedpe", bedpe(("chr1", 0, 10, "chr1", 50, 60))))
    assert six.columns == BEDPE_COLUMNS + ["strand1", "strand2"] and six.shape == (1, 8)
    P.cols["extra"] = np.arange(4)
    assert P.columns == FULL_COLUMNS + ["extra"] and P.shape == (4, 11)


# ── read ─────────────────────────────────────────────────────────────────────

def test_make_holds_distinct_anchors_in_genome_order(bedpe_path):
    P = Pairs.read(bedpe_path)
    assert uids(P.anchors) == FIXTURE_ANCHORS                     # 8 ends, 7 distinct; + and - are two
    assert P.a.tolist() == FIXTURE_A and P.b.tolist() == FIXTURE_B
    assert loops(P)[2] == ("chr1:900-1100(-)", "chr2:500-600(+)")
    assert P.cols["name"].dtype == object and P.cols["name"].tolist() == ["l1", "l2", "l3", "l4"]
    assert P.cols["score"].dtype == np.float64 and P.cols["score"].tolist() == [5.0, 3.0, 1.0, 2.0]
    assert list(P.cols) == ["name", "score"] and isinstance(P.cols, Props)
    assert P.filename == bedpe_path and P.meta["truncated"] == 0


def test_make_skips_leading_header_lines(tmp_path):
    text = ("\n\ntrack name=loops\nbrowser position chr1:1-1000\n# a comment\n"
            "chrom1\tstart1\tend1\tchrom2\tstart2\tend2\tname\tscore\tstrand1\tstrand2\n"
            + bedpe(("chr1", 100, 200, "chr1", 1000, 1100, "x", 4, "+", "-"),
                    ("chr1", 1000, 1100, "chr2", 10, 20, "y", 6, "-", "+")))
    P = Pairs.read(write(tmp_path, "h.bedpe", text))
    assert loops(P) == [("chr1:100-200(+)", "chr1:1000-1100(-)"), ("chr1:1000-1100(-)", "chr2:10-20(+)")]
    assert P.cols["name"].tolist() == ["x", "y"] and P.cols["score"].tolist() == [4.0, 6.0]


@pytest.mark.parametrize("text", ["", "track name=x\n# only headers\n\n",
                                  "chrom1\tstart1\tend1\tchrom2\tstart2\tend2\n"])
def test_make_empty_file_gives_empty_pairs(tmp_path, text):
    P = Pairs.read(write(tmp_path, "e.bedpe", text))
    assert len(P) == 0 and len(P.anchors) == 0 and len(P.a) == 0 and len(P.b) == 0
    assert P.meta["truncated"] == 0


def test_make_truncates_fractional_coordinates_with_one_warning(tmp_path):
    path = write(tmp_path, "igv.bedpe", bedpe(("chrM", "15783.5", "15785.5", "chrM", 20000, 20002),
                                             ("chrM", 15783, 15785, "chrM", 30000, 30002),
                                             ("chrM", 100, "102.7", "chrM", 20000, 20002)))
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always")
        P = Pairs.read(path)
    user = [x for x in w if issubclass(x.category, UserWarning)]
    assert len(user) == 1 and "2" in str(user[0].message)        # two rows truncated
    assert P.meta["truncated"] == 2
    # truncation happens before anchors are matched: rows 1 and 2 share chrM:15783-15785
    assert uids(P.anchors) == ["chrM:100-102(.)", "chrM:15783-15785(.)", "chrM:20000-20002(.)",
                               "chrM:30000-30002(.)"]
    assert P.a.tolist() == [1, 1, 0] and P.b.tolist() == [2, 3, 2]
    with warnings.catch_warnings():                              # verbose=False: no warning, the count kept
        warnings.simplefilter("error")
        assert Pairs.read(path, verbose=False).meta["truncated"] == 2


def test_make_integer_file_issues_no_warning(bedpe_path):
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        assert Pairs.read(bedpe_path).meta["truncated"] == 0


def test_make_reads_gzip(tmp_path, bedpe_path):
    gz = tmp_path / "loops.bedpe.gz"
    with open(bedpe_path, "rb") as src, gzip.open(gz, "wb") as dst:
        dst.write(src.read())
    P = Pairs.read(str(gz))
    assert uids(P.anchors) == FIXTURE_ANCHORS and P.a.tolist() == FIXTURE_A and P.b.tolist() == FIXTURE_B
    assert P.cols["score"].tolist() == [5.0, 3.0, 1.0, 2.0] and P.filename == str(gz)


def test_make_takes_a_path_object(tmp_path, bedpe_path):
    p = tmp_path / "copy.bedpe"
    p.write_text(open(bedpe_path).read())
    P = Pairs.read(p)
    assert P.filename == str(p) and len(P) == 4


def test_make_needs_six_columns_and_names_the_file(tmp_path):
    path = write(tmp_path, "short.bedpe", bedpe(("chr1", 1, 2, "chr1", 5)))
    with pytest.raises(ValueError, match="a BEDPE needs at least 6 columns") as e:
        Pairs.read(path)
    assert "short.bedpe" in str(e.value)


def test_make_six_column_file_has_no_name_score_and_unstranded_anchors(tmp_path):
    P = Pairs.read(write(tmp_path, "six.bedpe", bedpe(("chr2", 10, 20, "chr1", 30, 40),
                                                     ("chr1", 30, 40, "chr1", 50, 60))))
    assert len(P.cols) == 0 and P.anchors.strands.tolist() == [0, 0, 0]
    assert uids(P.anchors) == ["chr1:30-40(.)", "chr1:50-60(.)", "chr2:10-20(.)"]
    assert P.a.tolist() == [2, 0] and P.b.tolist() == [0, 1]           # anchors are not swapped


def test_make_extra_columns_and_unknown_strand_symbols(tmp_path):
    P = Pairs.read(write(tmp_path, "x.bedpe", bedpe(
        ("chr1", 0, 10, "chr1", 100, 110, "n1", 1.5, "*", "-", "alpha", 0.25),
        ("chr1", 100, 110, "chr1", 200, 210, "n2", 2.5, "+", "?", "beta", 0.75))))
    assert list(P.cols) == ["name", "score", "col11", "col12"]
    assert P.columns == FULL_COLUMNS + ["col11", "col12"]
    assert P.cols["col11"].dtype == object and P.cols["col11"].tolist() == ["alpha", "beta"]
    assert P.cols["col12"].dtype == np.float64 and P.cols["col12"].tolist() == [0.25, 0.75]   # numbers
    # "*" and "?" are unknown symbols, read as "."; chr1:100-110 occurs as "-" and as "+"
    assert uids(P.anchors) == ["chr1:0-10(.)", "chr1:100-110(+)", "chr1:100-110(-)", "chr1:200-210(.)"]
    assert P.a.tolist() == [0, 1] and P.b.tolist() == [2, 3]


def test_make_keeps_columns_9_and_10_that_are_not_strands(tmp_path):
    # bug: a ninth column (a p-value) read as strand1 and lost
    P = Pairs.read(write(tmp_path, "p.bedpe", bedpe(("chr1", 0, 10, "chr1", 100, 110, "l1", 7, 0.01),
                                                    ("chr1", 100, 110, "chr1", 200, 210, "l2", 9, 2.5))))
    assert list(P.cols) == ["name", "score", "col9"] and P.cols["col9"].tolist() == [0.01, 2.5]
    assert P.anchors.strands.tolist() == [0, 0, 0]
    Q = Pairs.read(write(tmp_path, "q.bedpe", bedpe(("chr1", 0, 10, "chr1", 100, 110, "l1", 7, "+", "x", "y"),
                                                    ("chr1", 100, 110, "chr1", 200, 210, "l2", 9, "-", "z", "w"))))
    assert list(Q.cols) == ["name", "score", "col10", "col11"] and Q.cols["col10"].tolist() == ["x", "z"]
    assert uids(Q.anchors) == ["chr1:0-10(+)", "chr1:100-110(.)", "chr1:100-110(-)", "chr1:200-210(.)"]
    text = "#chr1\tx1\ty1\tchr2\tx2\ty2\tlabel\tPET\tPADJ\n" + bedpe(("chr1", 0, 10, "chr1", 100, 110, "a", 3, 0.5))
    H = Pairs.read(write(tmp_path, "h.bedpe", text))                   # names from the header
    assert list(H.cols) == ["label", "PET", "PADJ"] and H.cols["PET"].tolist() == [3.0]
    assert H.cols["PADJ"].dtype == np.float64 and H.cols["PADJ"].tolist() == [0.5]
    D = Pairs.read(write(tmp_path, "d.bedpe", bedpe(("chr1", 0, 10, "chr1", 100, 110, "a", 3, 0.5, ".", "x"),
                                                    ("chr1", 100, 110, "chr1", 200, 210, "b", 4, ".", 2, "y"))))
    assert np.array_equal(D.cols["col9"], [0.5, np.nan], equal_nan=True)  # "." is a missing number
    assert np.array_equal(D.cols["col10"], [np.nan, 2.0], equal_nan=True) and D.cols["col11"].tolist() == ["x", "y"]
    T = Pairs.read(write(tmp_path, "t.bedpe", bedpe(("chr1", 0, 10, "chr1", 100, 110, "a", "high"))))
    assert T.cols["score"].tolist() == ["high"]                         # not a number: kept as written


LOOPS = "/groups/lackgrp/projects/inv-berkay-gbcases/data/ar/zenodo/H3K27ac_Loops.bedpe"


def test_make_keeps_the_ninth_column_of_a_real_loop_file(tmp_path):
    import os
    if not os.path.exists(LOOPS):
        pytest.skip("the loop file of the AR case is not on this machine")
    with open(LOOPS) as f:
        head = [next(f) for _ in range(1000)]
    path = write(tmp_path, "loops.bedpe", "".join(head))
    P = Pairs.read(path, on_duplicate="first")
    raw = pd.read_csv(path, sep="\t", header=None, dtype=str)
    assert raw.shape[1] == 9 and list(P.cols) == ["name", "score", "col9"] and P.cols["col9"].dtype == np.float64
    by_name = dict(zip(raw[6], raw[8].astype(float)))
    assert len(P) == raw[6].nunique() and all(by_name[n] == v for n, v in zip(P.cols["name"], P.cols["col9"]))
    assert np.allclose(P.cols["score"], raw.set_index(6)[7].astype(float).loc[P.cols["name"]].to_numpy())
    assert (P.anchors.strands == 0).all()


DUP_ROWS = [("chr1", 0, 10, "chr1", 100, 110, "d1", 1, "+", "+"),
            ("chr1", 0, 10, "chr2", 0, 10, "d2", 2, "+", "+"),
            ("chr1", 0, 10, "chr1", 100, 110, "d3", 9, "+", "+"),       # repeats d1
            ("chr1", 100, 110, "chr1", 0, 10, "d4", 4, "+", "+"),       # repeats d1, the other way round
            ("chr1", 0, 10, "chr1", 100, 110, "d5", 5, "-", "+"),       # d1 with another strand
            ("chr1", 0, 10, "chr2", 0, 10, "d6", 6, "+", "+")]          # repeats d2


def test_make_repeated_loop_raises_by_default(tmp_path):
    path = write(tmp_path, "dup.bedpe", bedpe(*DUP_ROWS))
    with pytest.raises(ValueError, match="on_duplicate"):
        Pairs.read(path)
    with pytest.raises(ValueError, match="on_duplicate"):
        Pairs.read(path, on_duplicate="raise")


def test_make_repeated_loop_count_is_rows_repeating_an_earlier_loop(tmp_path):
    rows = [("chr1", 0, 10, "chr1", 100, 110)] * 3 + [("chr2", 0, 10, "chr2", 300, 310)] * 4
    path = write(tmp_path, "rep.bedpe", bedpe(*rows, ("chr1", 100, 110, "chr1", 0, 10)))
    with pytest.raises(ValueError) as e:
        Pairs.read(path)
    # 2 + 3 rows repeat an earlier loop, and so does the reversed last row: a loop has no direction
    assert re.search(r"\b6\b", str(e.value).replace(path, ""))


def test_make_on_duplicate_first_keeps_first_row_of_each_loop(tmp_path):
    P = Pairs.read(write(tmp_path, "dup.bedpe", bedpe(*DUP_ROWS)), on_duplicate="first")
    assert P.cols["name"].tolist() == ["d1", "d2", "d5"]
    assert P.cols["score"].tolist() == [1.0, 2.0, 5.0]
    assert loops(P) == [("chr1:0-10(+)", "chr1:100-110(+)"), ("chr1:0-10(+)", "chr2:0-10(+)"),
                        ("chr1:0-10(-)", "chr1:100-110(+)")]


def test_make_unknown_on_duplicate_raises(bedpe_path):
    with pytest.raises(ValueError):
        Pairs.read(bedpe_path, on_duplicate="last")


@pytest.mark.parametrize("kw, names", [({"min_score": 2}, ["l1", "l2", "l4"]),
                                       ({"max_distance": 5000}, ["l1", "l4"]),
                                       ({"min_score": 3, "max_distance": 5000}, ["l1"])])
def test_make_passes_min_score_and_max_distance_to_filter(bedpe_path, kw, names):
    P = Pairs.read(bedpe_path, **kw)
    assert P.cols["name"].tolist() == names
    u = dict(zip(["l1", "l2", "l3", "l4"], loops(Pairs.read(bedpe_path))))
    assert loops(P) == [u[n] for n in names]
    # read builds anchors from the kept rows only: no anchor that only a dropped row used
    used = {x for n in names for x in u[n]}
    assert uids(P.anchors) == [x for x in FIXTURE_ANCHORS if x in used]


def test_make_assembly_argument_is_used_and_gains_names(bedpe_path):
    a = Assembly(["chr2"])
    P = Pairs.read(bedpe_path, assembly=a)
    assert P.assembly is a and P.anchors.assembly is a and "chr1" in a.names
    assert uids(P.anchors) == FIXTURE_ANCHORS                     # genome order is natural, not code order
    Q, R = Pairs.read(bedpe_path), Pairs.read(bedpe_path)
    assert Q.assembly is not R.assembly


# ── from_frame ───────────────────────────────────────────────────────────────

def frame():
    """Anchor columns found by name (any case, any position), strands as symbols."""
    return pd.DataFrame({"Score": [3, 1, 2], "CHROM1": ["chr2", "chr1", "chr1"], "Start1": [10, 0, 50],
                         "end1": [20, 10, 60], "chrom2": ["chr1", "chr1", "chr2"], "start2": [0, 50, 10],
                         "END2": [10, 60, 20], "strand1": ["+", ".", "-"], "strand2": ["-", "+", "+"],
                         "tag": ["p", "q", "r"]})


FRAME_ANCHORS = ["chr1:0-10(.)", "chr1:0-10(-)", "chr1:50-60(+)", "chr1:50-60(-)", "chr2:10-20(+)"]
FRAME_LOOPS = [("chr2:10-20(+)", "chr1:0-10(-)"), ("chr1:0-10(.)", "chr1:50-60(+)"),
               ("chr1:50-60(-)", "chr2:10-20(+)")]


def test_from_frame_finds_anchor_columns_by_name():
    P = Pairs.from_frame(frame())
    assert uids(P.anchors) == FRAME_ANCHORS and loops(P) == FRAME_LOOPS
    assert P.a.tolist() == [4, 0, 3] and P.b.tolist() == [1, 2, 4]
    assert set(P.cols) == {"Score", "tag"} and isinstance(P.cols, Props)
    assert P.cols["Score"].dtype == np.int64 and P.cols["Score"].tolist() == [3, 1, 2]   # no float cast
    assert P.cols["tag"].tolist() == ["p", "q", "r"]
    assert P.filename is None and P.meta == {}


def test_from_frame_reads_polars_and_arrow_frames():
    import polars as pl
    import pyarrow as pa
    for df in (pl.from_pandas(frame()), pa.Table.from_pandas(frame(), preserve_index=False)):
        P = Pairs.from_frame(df)
        assert uids(P.anchors) == FRAME_ANCHORS and loops(P) == FRAME_LOOPS
        assert P.cols["tag"].tolist() == ["p", "q", "r"] and P.cols["Score"].tolist() == [3, 1, 2]


def test_from_frame_falls_back_to_first_six_columns():
    df = pd.DataFrame([[1, 100, 200, 2, 300, 400, "z"], [2, 300, 400, 1, 500, 600, "w"]],
                      columns=["c", "s", "e", "c2", "s2", "e2", "lab"])
    P = Pairs.from_frame(df)
    # chromosomes go through str; no strand columns: every anchor is "."
    assert uids(P.anchors) == ["1:100-200(.)", "1:500-600(.)", "2:300-400(.)"]
    assert P.a.tolist() == [0, 2] and P.b.tolist() == [2, 1]
    assert list(P.cols) == ["lab"] and P.cols["lab"].tolist() == ["z", "w"]
    assert P.anchors.starts.dtype == np.int64


def test_from_frame_needs_six_columns_or_the_anchor_names():
    with pytest.raises(ValueError):
        Pairs.from_frame(pd.DataFrame({"chrom1": ["chr1"], "start1": [0], "end1": [10], "x": [1]}))


def test_from_frame_missing_chromosome_raises():
    df = frame()
    df.loc[1, "CHROM1"] = None
    with pytest.raises(ValueError):
        Pairs.from_frame(df)


def test_from_frame_on_duplicate():
    df = pd.concat([frame(), frame().iloc[[0]]], ignore_index=True)
    df.loc[3, "tag"] = "again"
    with pytest.raises(ValueError, match="on_duplicate"):
        Pairs.from_frame(df)
    P = Pairs.from_frame(df, on_duplicate="first")
    assert loops(P) == FRAME_LOOPS and P.cols["tag"].tolist() == ["p", "q", "r"]
    with pytest.raises(ValueError):
        Pairs.from_frame(df, on_duplicate="drop")


def test_from_frame_assembly_argument():
    a = Assembly(["chr2"])
    P = Pairs.from_frame(frame(), assembly=a)
    assert P.assembly is a and "chr1" in a.names and uids(P.anchors) == FRAME_ANCHORS


# ── take ─────────────────────────────────────────────────────────────────────

def test_take_slice_shares_anchors_and_views_the_arrays(bedpe_path):
    P = Pairs.read(bedpe_path)
    S = P.take(slice(1, 3))
    assert S.anchors is P.anchors and S.assembly is P.assembly
    assert S.filename == P.filename and S.meta == P.meta
    assert S.a.tolist() == [2, 1] and S.b.tolist() == [4, 5] and S.cols["name"].tolist() == ["l2", "l3"]
    for x, y in ((S.a, P.a), (S.b, P.b), (S.cols["score"], P.cols["score"])):
        assert np.shares_memory(x, y) and not x.flags.writeable
    assert len(S.anchors) == 7                                     # anchors of dropped loops stay


def test_take_mask_and_int_array_copy_and_follow_order(bedpe_path):
    P = Pairs.read(bedpe_path)
    M = P.take(np.array([True, False, False, True]))
    assert M.cols["name"].tolist() == ["l1", "l4"] and M.a.tolist() == [0, 5] and M.b.tolist() == [3, 6]
    R = P.take(np.array([3, 0, 2]))
    assert R.cols["name"].tolist() == ["l4", "l1", "l3"] and R.a.tolist() == [5, 0, 1]
    assert R.b.tolist() == [6, 3, 5] and R.cols["score"].tolist() == [2.0, 5.0, 1.0]
    for Q in (M, R):
        assert Q.anchors is P.anchors and Q.filename == P.filename
        for x, y in ((Q.a, P.a), (Q.b, P.b), (Q.cols["score"], P.cols["score"])):
            assert not np.shares_memory(x, y) and not x.flags.writeable
    assert P.a.tolist() == FIXTURE_A and P.cols["name"].tolist() == ["l1", "l2", "l3", "l4"]


def test_take_repeated_row_raises(bedpe_path):
    P = Pairs.read(bedpe_path)
    with pytest.raises(ValueError):
        P.take(np.array([0, 2, 0]))


# ── container protocol ───────────────────────────────────────────────────────

def test_getitem_int_gives_read_only_anchor_views(bedpe_path):
    P = Pairs.read(bedpe_path)
    x, y = P[2]
    assert isinstance(x, Locus) and isinstance(y, Locus)
    assert (x.uid, y.uid) == ("chr1:900-1100(-)", "chr2:500-600(+)")
    assert (x.row, y.row) == (1, 5)                                 # rows in P.anchors, not the loop index
    for field, value in (("start", 0), ("chrom", "chr9"), ("strand", "+")):
        with pytest.raises(AttributeError):
            setattr(x, field, value)
    assert uids(P.anchors) == FIXTURE_ANCHORS


def test_getitem_str_gives_the_stored_column(bedpe_path):
    P = Pairs.read(bedpe_path)
    assert P["score"] is P.cols["score"] and not P["score"].flags.writeable
    for core in BEDPE_COLUMNS:
        with pytest.raises(KeyError):
            P[core]


def test_getitem_selections_are_take(bedpe_path):
    P = Pairs.read(bedpe_path)
    assert P[np.array([False, True, True, False])].cols["name"].tolist() == ["l2", "l3"]
    assert P[np.array([3, 1])].cols["name"].tolist() == ["l4", "l2"]
    S = P[1:]
    assert S.cols["name"].tolist() == ["l2", "l3", "l4"] and np.shares_memory(S.a, P.a)
    assert S.anchors is P.anchors
    with pytest.raises(ValueError):
        P[np.array([1, 1])]


def test_len_and_iter(bedpe_path):
    P = Pairs.read(bedpe_path)
    assert len(P) == 4
    got = [(x.uid, y.uid) for x, y in P]
    assert got == loops(P) == [(FIXTURE_ANCHORS[i], FIXTURE_ANCHORS[j]) for i, j in zip(FIXTURE_A, FIXTURE_B)]
    x, _ = next(iter(P))
    with pytest.raises(AttributeError):
        x.end = 5


def test_repr_html_is_text_and_changes_nothing(bedpe_path):
    P = Pairs.read(bedpe_path)
    html = P._repr_html_()
    assert isinstance(html, str) and html.strip()
    assert uids(P.anchors) == FIXTURE_ANCHORS and P.a.tolist() == FIXTURE_A and list(P.cols) == ["name", "score"]


# ── filter ───────────────────────────────────────────────────────────────────

def test_filter_min_score_keeps_order_and_shares_anchors(bedpe_path):
    P = Pairs.read(bedpe_path)
    F = P.filter(min_score=2)                                      # scores 5, 3, 1, 2
    assert F is not P and F.cols["name"].tolist() == ["l1", "l2", "l4"]
    assert F.a.tolist() == [0, 2, 5] and F.b.tolist() == [3, 4, 6] and F.anchors is P.anchors
    for x, y in ((F.a, P.a), (F.b, P.b), (F.cols["score"], P.cols["score"])):
        assert not np.shares_memory(x, y)
    assert P.filter(min_score=3).cols["name"].tolist() == ["l1", "l2"]   # >= keeps the boundary


def test_filter_max_distance_always_drops_trans(bedpe_path):
    P = Pairs.read(bedpe_path)                                     # distances 4000, 9000, inf, 4500
    assert P.filter(max_distance=4500).cols["name"].tolist() == ["l1", "l4"]
    assert P.filter(max_distance=np.inf).cols["name"].tolist() == ["l1", "l2", "l4"]
    assert P.filter(min_score=3, max_distance=5000).cols["name"].tolist() == ["l1"]


def test_filter_returns_self_when_nothing_is_dropped(bedpe_path):
    P = Pairs.read(bedpe_path)
    assert P.filter() is P and P.filter(min_score=1) is P
    cis = P.filter(max_distance=1e9)
    assert cis.filter(max_distance=9000) is cis


def test_filter_min_score_without_score_column_raises(tmp_path):
    P = Pairs.read(write(tmp_path, "six.bedpe", bedpe(("chr1", 0, 10, "chr1", 50, 60))))
    with pytest.raises(ValueError):
        P.filter(min_score=0)


# ── anchors_overlap ──────────────────────────────────────────────────────────

def query_loci():
    """Query intervals on an Assembly of its own, coded chr2 first."""
    a = Assembly(["chr2", "chr1"])
    rows = [("chr1", 1000, 1950), ("chr2", 5100, 5200), ("chr2", 0, 50)]
    codes = np.array([a.code[c] for c, _, _ in rows], np.int32)
    return Loci(codes, [s for _, s, _ in rows], [e for _, _, e in rows], assembly=a), rows


@pytest.mark.parametrize("r", [0, 1, 500])
def test_anchors_overlap_matches_brute_force(bedpe_path, r):
    P = Pairs.read(bedpe_path)
    Q, rows = query_loci()
    m1, m2 = P.anchors_overlap(Q, r=r)
    m = brute_any(anchor_rows(P), rows, r)
    assert m1.dtype == bool and m2.dtype == bool and len(m1) == len(m2) == len(P)
    assert m1.tolist() == m[P.a].tolist() and m2.tolist() == m[P.b].tolist()


def test_anchors_overlap_hand_worked(bedpe_path):
    P = Pairs.read(bedpe_path)
    Q, _ = query_loci()
    m1, m2 = P.anchors_overlap(Q)                                  # chr1:1000-1950 hits rows 0, 1, 2
    assert m1.tolist() == [True, True, True, False] and m2.tolist() == [False, False, False, False]
    m1, m2 = P.anchors_overlap(Q, r=1)                             # chr2:4999-5101 now meets chr2:5100-5200
    assert m2.tolist() == [False, False, False, True]
    m1, m2 = P.anchors_overlap(Q, r=500)                           # chr2:500-600 widens to 0-1100 (clipped)
    assert m1.tolist() == [True, True, True, True] and m2.tolist() == [False, False, True, True]


def test_anchors_overlap_on_a_take_result(bedpe_path):
    P = Pairs.read(bedpe_path)
    Q, _ = query_loci()
    m1, m2 = P.take(np.array([3, 1])).anchors_overlap(Q)
    assert m1.tolist() == [False, True] and m2.tolist() == [False, False]


@pytest.mark.parametrize("bad", ["chr1:0-1000", ("chr1", 0, 1000),
                                 pd.DataFrame({"chrom": ["chr1"], "start": [0], "end": [1000]})])
def test_anchors_overlap_requires_a_loci(bedpe_path, bad):
    with pytest.raises(TypeError) as e:
        Pairs.read(bedpe_path).anchors_overlap(bad)
    assert "Loci.read" in str(e.value) and "Loci.from_frame" in str(e.value)


def test_anchors_overlap_naming_style_mismatch_raises(bedpe_path):
    a = Assembly(["1"])
    Q = Loci(np.array([0], np.int32), [1000], [1950], assembly=a)
    with pytest.raises(ValueError, match="rename_chroms"):
        Pairs.read(bedpe_path).anchors_overlap(Q)


def test_anchors_overlap_warns_on_names_the_anchors_lack(bedpe_path):
    P = Pairs.read(bedpe_path, assembly=Assembly.from_sizes({"chr1": 20_000, "chr2": 8_000}))
    a = Assembly(["chr1", "chr9"])
    Q = Loci(np.array([0, 1], np.int32), [1000, 0], [1950, 100], assembly=a)
    with pytest.warns(UserWarning):
        m1, m2 = P.anchors_overlap(Q)
    assert m1.tolist() == [True, True, True, False] and m2.tolist() == [False] * 4


def test_anchors_overlap_without_sizes_runs_the_style_check_only(bedpe_path):
    P = Pairs.read(bedpe_path)                                     # its Assembly holds no sizes
    a = Assembly(["chr1", "chr9"])
    Q = Loci(np.array([0, 1], np.int32), [1000, 0], [1950, 100], assembly=a)
    m1, m2 = no_warning(lambda: P.anchors_overlap(Q))
    assert m1.tolist() == [True, True, True, False] and m2.tolist() == [False] * 4


# ── overlaps ─────────────────────────────────────────────────────────────────

@pytest.mark.parametrize("region, window, names", [
    ("chr1:1,000-2,000", ("chr1", 1000, 2000), ["l1", "l2", "l3"]),
    (Locus("chr2", 0, 1000), ("chr2", 0, 1000), ["l3", "l4"]),          # trans l3 kept whole
    ("chr1:5000-11000", ("chr1", 5000, 11000), ["l1", "l2"]),
    ("chr1:1100-1900", ("chr1", 1100, 1900), []),                      # touches both, half-open
])
def test_overlaps_keeps_loops_with_an_anchor_in_the_region(bedpe_path, region, window, names):
    P = Pairs.read(bedpe_path)
    O = P.overlaps(region)
    m = brute_any(anchor_rows(P), [window])
    keep = m[P.a] | m[P.b]
    assert O.cols["name"].tolist() == P.cols["name"][keep].tolist() == names
    assert O.anchors is P.anchors and O.a.tolist() == P.a[keep].tolist() and O.b.tolist() == P.b[keep].tolist()


def test_overlaps_unknown_chromosome_gives_empty_pairs(bedpe_path):
    P = Pairs.read(bedpe_path)
    O = P.overlaps("chr9:0-100000")
    assert isinstance(O, Pairs) and len(O) == 0


def test_overlaps_naming_style_mismatch_raises(bedpe_path):
    with pytest.raises(ValueError, match="rename_chroms"):
        Pairs.read(bedpe_path).overlaps("1:1000-2000")


@pytest.mark.parametrize("bad", [("chr1", 1000, 2000), ["chr1", 1000, 2000], 5])
def test_overlaps_takes_a_string_or_locus_only(bedpe_path, bad):
    with pytest.raises(TypeError):
        Pairs.read(bedpe_path).overlaps(bad)


def test_overlaps_rejects_a_loci(bedpe_path):
    P = Pairs.read(bedpe_path)
    with pytest.raises(TypeError):
        P.overlaps(query_loci()[0])


# ── bin_size ─────────────────────────────────────────────────────────────────

def bins_pairs(chroms, starts, ends, strands=None):
    """A Pairs over the given anchors (genome order as given), loops (0, 1), (1, 2), ..."""
    a = Assembly(sorted(set(chroms)))
    L = Loci(np.array([a.code[c] for c in chroms], np.int32), starts, ends,
             None if strands is None else np.array(strands, np.int8), assembly=a)
    n = len(L)
    return Pairs(L, np.arange(n - 1), np.arange(1, n))


def no_warning(fn):
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        return fn()


def test_bin_size_most_common_width(bedpe_path):
    assert no_warning(Pairs.read(bedpe_path).bin_size) == 200      # widths 200 x5, 100 x2


def test_bin_size_tie_takes_smallest_and_half_is_not_under_half():
    P = bins_pairs(["chr1"] * 4, [0, 1000, 2000, 3000], [100, 1200, 2100, 3200])    # 100, 200, 100, 200
    assert no_warning(P.bin_size) == 100


def test_bin_size_warns_when_no_width_covers_half():
    P = bins_pairs(["chr1"] * 4, [0, 1000, 2000, 3000], [100, 1200, 2300, 3400])    # 100, 200, 300, 400
    with pytest.warns(UserWarning):
        assert P.bin_size() == 100


def test_bin_size_counts_every_anchor_row():
    P = bins_pairs(["chr1"] * 5, [0, 1000, 2000, 3000, 4000], [100, 1100, 2100, 3200, 4200])
    Q = P.take(np.array([3]))                                      # its loop uses the two 200 bp anchors
    assert no_warning(Q.bin_size) == 100                           # 3 of the 5 anchor rows are 100 bp


def test_bin_size_igv_anchors_use_the_centre_gap():
    # FitHiChIP IGV anchors c - 1 .. c + 1; chr1:4999-5001 occurs on two strands (one centre)
    P = bins_pairs(["chr1"] * 5 + ["chr2"] * 2,
                   [4999, 4999, 9999, 14999, 24999, 4999, 9999],
                   [5001, 5001, 10001, 15001, 25001, 5001, 10001],
                   [1, 2, 0, 0, 0, 0, 0])
    # distinct centres chr1 5000, 10000, 15000, 25000 -> gaps 5000, 5000, 10000; chr2 -> 5000
    assert no_warning(P.bin_size) == 5000


def test_bin_size_igv_irregular_gaps_warn_and_take_smallest():
    P = bins_pairs(["chr1"] * 4, [999, 1999, 4999, 11999], [1001, 2001, 5001, 12001])   # gaps 1000, 3000, 7000
    with pytest.warns(UserWarning):
        assert P.bin_size() == 1000


def test_bin_size_empty_anchors_is_none(tmp_path):
    assert Pairs.read(write(tmp_path, "e.bedpe", "")).bin_size() is None


def test_bin_size_reads_anchors_when_there_are_no_loops(bedpe_path):
    assert no_warning(Pairs(anchors4(), [], []).bin_size) == 100            # four 100 bp anchors
    assert no_warning(Pairs.read(bedpe_path).take(slice(0, 0)).bin_size) == 200


# ── to_pandas / to_polars / to_arrow / to_numpy ──────────────────────────────

FIXTURE_TABLE = {
    "chrom1": ["chr1", "chr1", "chr1", "chr2"], "start1": [900, 1900, 900, 500], "end1": [1100, 2100, 1100, 600],
    "chrom2": ["chr1", "chr1", "chr2", "chr2"], "start2": [4900, 10900, 500, 5000],
    "end2": [5100, 11100, 600, 5100], "name": ["l1", "l2", "l3", "l4"], "score": [5.0, 3.0, 1.0, 2.0],
    "strand1": ["+", "+", "-", "+"], "strand2": ["-", "+", "+", "+"]}
COORDS = ["start1", "end1", "start2", "end2"]


def test_to_pandas_one_bedpe_row_per_loop(bedpe_path):
    P = Pairs.read(bedpe_path)
    df = P.to_pandas()
    assert isinstance(df, pd.DataFrame) and list(df.columns) == P.columns == FULL_COLUMNS
    assert {k: df[k].tolist() for k in df.columns} == FIXTURE_TABLE
    df.loc[0, "start1"] = 0                                        # a new object: P is untouched
    assert P.to_pandas()["start1"].tolist() == [900, 1900, 900, 500]
    assert all(df[k].dtype == np.int64 for k in COORDS)


def test_to_pandas_extra_cols_follow_and_unused_anchors_are_absent(bedpe_path):
    P = Pairs.read(bedpe_path)
    P.cols["q"] = np.array([0.1, 0.2, 0.3, 0.4])
    S = P.take(np.array([3, 0]))
    df = S.to_pandas()
    assert list(df.columns) == FULL_COLUMNS + ["q"]
    assert df["chrom1"].tolist() == ["chr2", "chr1"] and df["start2"].tolist() == [5000, 4900]
    assert df["strand2"].tolist() == ["+", "-"] and df["q"].tolist() == [0.4, 0.1]


def test_to_polars_and_to_arrow(bedpe_path):
    import polars as pl
    import pyarrow as pa
    P = Pairs.read(bedpe_path)
    pdf = P.to_polars()
    assert isinstance(pdf, pl.DataFrame) and pdf.columns == FULL_COLUMNS
    assert {k: pdf[k].to_list() for k in pdf.columns} == FIXTURE_TABLE
    t = P.to_arrow()
    assert isinstance(t, pa.Table) and t.column_names == FULL_COLUMNS
    assert t.to_pydict() == FIXTURE_TABLE
    assert all(pdf.schema[k] == pl.Int64 and t.schema.field(k).type == pa.int64() for k in COORDS)


def test_to_numpy_is_a_record_array(bedpe_path):
    rec = Pairs.read(bedpe_path).to_numpy()
    assert isinstance(rec, np.recarray) and rec.dtype.names == tuple(FULL_COLUMNS)
    assert {k: rec[k].tolist() for k in FULL_COLUMNS} == FIXTURE_TABLE
    assert rec.dtype["chrom1"] == object and rec.dtype["strand1"] == object and rec.dtype["name"] == object
    assert all(rec.dtype[k] == np.int64 for k in COORDS)


# ── to_bedpe ─────────────────────────────────────────────────────────────────

def read_fields(path):
    with open(path) as f:
        return [line.rstrip("\n").split("\t") for line in f]


def test_to_bedpe_writes_one_row_per_loop_and_reads_back(tmp_path, bedpe_path):
    P = Pairs.read(bedpe_path)
    out = str(tmp_path / "out.bedpe")
    with open(out, "w") as f:
        f.write("old content that must go\n" * 9)
    assert P.to_bedpe(out) == out
    rows = read_fields(out)
    assert len(rows) == 4 and all(len(r) == 10 for r in rows)    # no header, overwritten
    assert [r[:7] for r in rows] == [[str(FIXTURE_TABLE[k][i]) for k in FULL_COLUMNS[:7]] for i in range(4)]
    assert [float(r[7]) for r in rows] == [5.0, 3.0, 1.0, 2.0] and [r[8:] for r in rows] == [
        ["+", "-"], ["+", "+"], ["-", "+"], ["+", "+"]]
    Q = Pairs.read(out)
    assert uids(Q.anchors) == uids(P.anchors) and Q.a.tolist() == FIXTURE_A and Q.b.tolist() == FIXTURE_B
    assert Q.cols["name"].tolist() == ["l1", "l2", "l3", "l4"] and Q.cols["score"].tolist() == [5.0, 3.0, 1.0, 2.0]


def test_to_bedpe_fills_name_and_score_so_strands_land_in_columns_9_10(tmp_path):
    df = pd.DataFrame({"chrom1": ["chr1"], "start1": [0], "end1": [10], "chrom2": ["chr2"], "start2": [5],
                       "end2": [15], "strand1": ["-"], "strand2": ["+"], "tag": ["t1"]})
    P = Pairs.from_frame(df)
    rows = read_fields(P.to_bedpe(str(tmp_path / "f.bedpe")))
    assert len(rows) == 1 and len(rows[0]) == 11
    r = rows[0]
    assert r[:6] == ["chr1", "0", "10", "chr2", "5", "15"] and r[6] == "." and float(r[7]) == 0.0
    assert r[8:10] == ["-", "+"] and r[10] == "t1"                 # extra cols follow
    Q = Pairs.read(str(tmp_path / "f.bedpe"))
    assert loops(Q) == loops(P) == [("chr1:0-10(-)", "chr2:5-15(+)")] and Q.cols["col11"].tolist() == ["t1"]


def test_to_bedpe_writes_only_the_loops_of_a_take(tmp_path, bedpe_path):
    S = Pairs.read(bedpe_path).take(np.array([2]))
    rows = read_fields(S.to_bedpe(str(tmp_path / "s.bedpe")))
    assert len(rows) == 1 and rows[0][:6] == ["chr1", "900", "1100", "chr2", "500", "600"]
    assert rows[0][8:10] == ["-", "+"]


# ── save / load ──────────────────────────────────────────────────────────────

def test_save_load_round_trip(tmp_path, bedpe_path):
    P = Pairs.read(bedpe_path)
    P.cols["q"] = np.array([0.5, 1.5, 2.5, 3.5])
    path = str(tmp_path / "p.parquet")
    assert P.save(path) is None
    table = pd.read_parquet(path)                                  # one Parquet file, one row per loop
    assert list(table.columns) == P.columns and len(table) == 4
    Q = Pairs.load(path)
    assert uids(Q.anchors) == uids(P.anchors) and Q.a.tolist() == FIXTURE_A and Q.b.tolist() == FIXTURE_B
    assert list(Q.cols) == ["name", "score", "q"]
    assert Q.cols["name"].tolist() == ["l1", "l2", "l3", "l4"]
    assert Q.cols["score"].dtype == np.float64 and Q.cols["score"].tolist() == [5.0, 3.0, 1.0, 2.0]
    assert Q.cols["q"].tolist() == [0.5, 1.5, 2.5, 3.5]
    assert Q.filename is None and Q.meta == {} and Q.assembly is not P.assembly


def test_load_assembly_argument(tmp_path, bedpe_path):
    path = str(tmp_path / "p.parquet")
    Pairs.read(bedpe_path).save(path)
    a = Assembly(["chr2"])
    Q = Pairs.load(path, assembly=a)
    assert Q.assembly is a and "chr1" in a.names and uids(Q.anchors) == FIXTURE_ANCHORS


def test_save_writes_only_the_anchors_the_loops_use(tmp_path, bedpe_path):
    S = Pairs.read(bedpe_path).take(np.array([3, 0]))
    path = str(tmp_path / "s.parquet")
    S.save(path)
    Q = Pairs.load(path)
    assert uids(Q.anchors) == ["chr1:900-1100(+)", "chr1:4900-5100(-)", "chr2:500-600(+)", "chr2:5000-5100(+)"]
    assert loops(Q) == loops(S) and Q.a.tolist() == [2, 0] and Q.b.tolist() == [3, 1]
    assert Q.cols["name"].tolist() == ["l4", "l1"]


def test_load_on_duplicate(tmp_path, bedpe_path):
    df = Pairs.read(bedpe_path).to_pandas()
    df = pd.concat([df, df.iloc[[1]]], ignore_index=True)
    df.loc[4, "name"] = "again"
    path = str(tmp_path / "dup.parquet")
    df.to_parquet(path, index=False)
    with pytest.raises(ValueError, match="on_duplicate"):
        Pairs.load(path)
    Q = Pairs.load(path, on_duplicate="first")
    assert Q.cols["name"].tolist() == ["l1", "l2", "l3", "l4"] and Q.a.tolist() == FIXTURE_A


# ── head / tail ──────────────────────────────────────────────────────────────

def test_head_and_tail_are_views_sharing_anchors(bedpe_path):
    P = Pairs.read(bedpe_path)
    H, T = P.head(2), P.tail(2)
    assert H.cols["name"].tolist() == ["l1", "l2"] and T.cols["name"].tolist() == ["l3", "l4"]
    assert H.a.tolist() == [0, 2] and T.b.tolist() == [5, 6]
    for V in (H, T):
        assert V.anchors is P.anchors
        for x, y in ((V.a, P.a), (V.b, P.b), (V.cols["score"], P.cols["score"])):
            assert np.shares_memory(x, y) and not x.flags.writeable
    assert P.head().cols["name"].tolist() == ["l1", "l2", "l3", "l4"]          # n = 5 > len
    assert P.tail().cols["name"].tolist() == ["l1", "l2", "l3", "l4"]
    assert P.tail(1).cols["name"].tolist() == ["l4"]


# ── describe ─────────────────────────────────────────────────────────────────

DESCRIBE_LOOPS = bedpe(("chr1", 0, 100, "chr1", 1000, 1100, "c1", 1, ".", "."),       # 1000
                       ("chr1", 0, 100, "chr1", 2000, 2100, "c2", 2, ".", "."),       # 2000
                       ("chr1", 4000, 4100, "chr1", 0, 100, "c3", 3, ".", "."),       # 4000
                       ("chr1", 0, 100, "chr1", 8000, 8100, "c4", 4, ".", "."),       # 8000
                       ("chr1", 16000, 16100, "chr1", 0, 100, "c5", 5, ".", "."),     # 16000
                       ("chr1", 0, 100, "chr2", 0, 100, "t1", 10, ".", "."))          # trans
CORE_ROWS = ["pairs", "anchors", "cis", "trans", "chromosomes", "cis distance min", "cis distance 25%",
             "cis distance median", "cis distance 75%", "cis distance max"]
CIS_ROWS = CORE_ROWS[5:]


def test_describe_rows_and_values(tmp_path):
    P = Pairs.read(write(tmp_path, "d.bedpe", DESCRIBE_LOOPS))
    d = P.describe()
    assert isinstance(d, pd.DataFrame) and list(d.columns) == ["value"] and d["value"].dtype == object
    assert list(d.index) == CORE_ROWS + ["score min", "score median", "score max"]
    v = {k: float(x) for k, x in d["value"].items()}
    # five cis distances 1000, 2000, 4000, 8000, 16000: quartiles fall on samples under every method
    assert v == {"pairs": 6, "anchors": 7, "cis": 5, "trans": 1, "chromosomes": 2,
                 "cis distance min": 1000, "cis distance 25%": 2000, "cis distance median": 4000,
                 "cis distance 75%": 8000, "cis distance max": 16000,
                 "score min": 1, "score median": 3.5, "score max": 10}


def test_describe_counts_anchors_not_anchor_ends(bedpe_path):
    d = Pairs.read(bedpe_path).describe()
    assert float(d.loc["anchors", "value"]) == 7 and float(d.loc["pairs", "value"]) == 4


def test_describe_without_score_column_has_no_score_rows(tmp_path):
    P = Pairs.read(write(tmp_path, "six.bedpe", bedpe(("chr1", 0, 100, "chr1", 1000, 1100),
                                                     ("chr1", 0, 100, "chr1", 3000, 3100))))
    d = P.describe()
    assert list(d.index) == CORE_ROWS


def test_describe_quartiles_use_linear_interpolation(tmp_path):
    P = Pairs.read(write(tmp_path, "q.bedpe", bedpe(("chr1", 0, 100, "chr1", 1000, 1100),      # 1000
                                                   ("chr1", 0, 100, "chr1", 2000, 2100),      # 2000
                                                   ("chr1", 0, 100, "chr1", 4000, 4100),      # 4000
                                                   ("chr1", 0, 100, "chr1", 8000, 8100))))    # 8000
    v = {k: float(x) for k, x in P.describe()["value"].items()}
    # linear: 25 % at position 0.75 -> 1750, median at 1.5 -> 3000, 75 % at 2.25 -> 5000
    assert [v[k] for k in CIS_ROWS] == [1000, 1750, 3000, 5000, 8000]


def test_describe_chromosomes_counts_the_loops_chromosomes_only(bedpe_path):
    P = Pairs.read(bedpe_path, assembly=Assembly(["chr1", "chr2", "chr3", "chrX"]))
    assert float(P.describe().loc["chromosomes", "value"]) == 2           # the Assembly codes 4 names
    S = P.take(np.array([0, 1]))                                           # l1, l2: chr1 only
    d = S.describe()
    assert float(d.loc["chromosomes", "value"]) == 1 and float(d.loc["anchors", "value"]) == 7


def test_describe_without_cis_loops_gives_nan_distances(tmp_path):
    P = Pairs.read(write(tmp_path, "t.bedpe", bedpe(("chr1", 0, 100, "chr2", 0, 100),
                                                   ("chr2", 500, 600, "chr1", 0, 100))))
    d = P.describe()
    assert list(d.index) == CORE_ROWS
    v = {k: float(x) for k, x in d["value"].items()}
    assert [v[k] for k in CORE_ROWS[:5]] == [2, 3, 0, 2, 2]
    assert all(np.isnan(v[k]) for k in CIS_ROWS)


def test_describe_with_no_loops_counts_zero(tmp_path, bedpe_path):
    d = Pairs.read(write(tmp_path, "e.bedpe", "")).describe()
    assert list(d.index) == CORE_ROWS
    v = {k: float(x) for k, x in d["value"].items()}
    assert [v[k] for k in CORE_ROWS[:5]] == [0, 0, 0, 0, 0] and all(np.isnan(v[k]) for k in CIS_ROWS)
    d = Pairs.read(bedpe_path).take(slice(0, 0)).describe()                # a score column but no row
    assert list(d.index) == CORE_ROWS
    v = {k: float(x) for k, x in d["value"].items()}
    assert [v[k] for k in CORE_ROWS[:5]] == [0, 7, 0, 0, 0] and all(np.isnan(v[k]) for k in CIS_ROWS)


def test_summary_is_describe(bedpe_path):
    P = Pairs.read(bedpe_path)
    pd.testing.assert_frame_equal(P.summary(), P.describe())

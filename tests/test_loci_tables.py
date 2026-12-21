"""Table side of ``Loci``: constructors, readers, state, exports and protocols.

Written from reference/01-intervals.md (``TableMixin``, ``Loci``, ``LocusView``)
and the README reading rules, without reading the implementation. Expected
values are hand-computed in each test.
"""
from __future__ import annotations

import bz2
import gzip
import re
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from genomeblocks import Assembly, Loci, Locus
from genomeblocks._props import Props
from genomeblocks.loci import STRANDS, LocusView


# ── helpers ──────────────────────────────────────────────────────────────────

def _table(**kw):
    """chr1:10-20(+), chr1:30-40(-), chr2:5-15(.) with three extra columns (genome order)."""
    a = Assembly(["chr1", "chr2"])
    return Loci(np.array([0, 0, 1]), np.array([10, 30, 5]), np.array([20, 40, 15]),
                np.array([1, 2, 0]), assembly=a,
                cols={"score": np.array([1.5, 2.5, 3.5]),
                      "name": np.array(["a", "b", "c"], dtype=object),
                      "n": np.array([7, 8, 9])}, **kw)


def _unsorted():
    """chr2:5-15(.), chr1:30-40(-), chr1:10-20(+): not in genome order."""
    a = Assembly(["chr1", "chr2"])
    return Loci(np.array([1, 0, 0]), np.array([5, 30, 10]), np.array([15, 40, 20]),
                np.array([0, 2, 1]), assembly=a, cols={"score": np.array([3.5, 2.5, 1.5])})


def _flag_shown(L) -> bool:
    """repr prints ``sorted`` only when the flag is already True, without computing it."""
    return re.search(r"\bsorted\b", repr(L)) is not None


def _write(path: Path, text: str) -> str:
    path.write_text(text)
    return str(path)


RECORDS = [("chr1", 10, 20, "+"), ("chr1", 30, 40, "-"), ("chr2", 5, 15, ".")]


# ── TableMixin ───────────────────────────────────────────────────────────────

def test_to_polars_has_the_arrow_columns_and_rows():
    pl = pytest.importorskip("polars")
    L = _table()
    df = L.to_polars()
    assert isinstance(df, pl.DataFrame)
    assert df.columns == L.columns == ["chrom", "start", "end", "strand", "score", "name", "n"]
    assert df["chrom"].cast(pl.String).to_list() == ["chr1", "chr1", "chr2"]
    assert df["start"].to_list() == [10, 30, 5]
    assert df["end"].to_list() == [20, 40, 15]
    assert df["strand"].cast(pl.String).to_list() == ["+", "-", "."]
    assert df["score"].to_list() == [1.5, 2.5, 3.5]
    assert df["name"].to_list() == ["a", "b", "c"]


def test_to_polars_builds_a_new_frame_each_call_and_caches_nothing():
    L = _table()
    a = L.to_polars()
    assert L.to_polars() is not a
    L["extra"] = np.array([1, 2, 3])                     # a cached table would miss the new column
    b = L.to_polars()
    assert b.columns[-1] == "extra" and b["extra"].to_list() == [1, 2, 3]
    assert "extra" not in a.columns


def test_shape_counts_rows_and_columns():
    L = _table()
    assert L.shape == (3, 7)
    assert Loci().shape == (0, 4)


def test_arrow_c_stream_gives_the_to_arrow_table():
    pa = pytest.importorskip("pyarrow")
    L = _table()
    t = pa.table(L)                                      # reads __arrow_c_stream__
    assert t.column_names == L.columns
    assert t.column("start").to_pylist() == [10, 30, 5]
    assert t.column("chrom").to_pylist() == ["chr1", "chr1", "chr2"]
    assert t.equals(L.to_arrow())


def test_dataframe_interchange_reads_the_table():
    L = _table()
    df = pd.api.interchange.from_dataframe(L)            # reads __dataframe__
    assert list(df.columns) == L.columns
    assert [str(x) for x in df["chrom"]] == ["chr1", "chr1", "chr2"]
    assert df["end"].tolist() == [20, 40, 15]
    assert [str(x) for x in df["strand"]] == ["+", "-", "."]


def test_narwhals_reads_the_table():
    nw = pytest.importorskip("narwhals")
    L = _table()
    f = nw.from_native(L, eager_only=True)               # reads __narwhals_dataframe__
    assert f.columns == L.columns
    assert f["start"].to_list() == [10, 30, 5]
    assert len(f) == 3


def test_protocols_leave_the_table_unchanged():
    pa = pytest.importorskip("pyarrow")
    L = _table()
    before = (L.to_records(), list(L.cols), L.cols["score"].tolist())
    pa.table(L)
    pd.api.interchange.from_dataframe(L)
    L.to_polars()
    assert (L.to_records(), list(L.cols), L.cols["score"].tolist()) == before
    assert L.to_arrow() is not L.to_arrow()


# ── Loci: class invariants and state ─────────────────────────────────────────

def test_core_dtypes_are_fixed():
    L = Loci([0, 0], [1, 5], [3, 9], [1, 2], assembly=Assembly(["chr1"]))
    assert L.codes.dtype == np.int32
    assert L.starts.dtype == np.int64 and L.ends.dtype == np.int64
    assert L.strands.dtype == np.int8
    assert Loci([0], [1], [3], assembly=Assembly(["chr1"])).strands.tolist() == [0]  # None means '.'


def test_core_arrays_are_read_only():
    L = _table()
    for name in ("codes", "starts", "ends", "strands"):
        arr = getattr(L, name)
        assert not arr.flags.writeable
        with pytest.raises(ValueError, match="read-only"):
            arr[0] = 1
    with pytest.raises(ValueError, match="read-only"):
        L.ends += 1
    assert L.ends.tolist() == [20, 40, 15]


@pytest.mark.parametrize("name", ["codes", "starts", "ends", "strands", "assembly"])
def test_core_attributes_have_no_setter(name):
    L = _table()
    value = Assembly(["chr1", "chr2"]) if name == "assembly" else np.zeros(3, dtype=getattr(L, name).dtype)
    with pytest.raises(AttributeError):
        setattr(L, name, value)
    assert L.to_records() == RECORDS


def test_cols_is_a_props_of_read_only_arrays():
    L = _table()
    assert isinstance(L.cols, Props)
    assert list(L.cols) == ["score", "name", "n"]
    for k in L.cols:
        assert isinstance(L.cols[k], np.ndarray) and not L.cols[k].flags.writeable
    with pytest.raises(ValueError, match="read-only"):
        L.cols["score"][0] = 9.0
    with pytest.raises(ValueError, match="read-only"):
        L["n"][:] = 0
    assert L.cols["score"].tolist() == [1.5, 2.5, 3.5] and L["n"].tolist() == [7, 8, 9]


def test_init_copies_writable_inputs_once():
    starts = np.array([10, 30], dtype=np.int64)
    ends = np.array([20, 40], dtype=np.int64)
    score = np.array([1.0, 2.0])
    L = Loci(np.zeros(2, np.int32), starts, ends, assembly=Assembly(["chr1"]), cols={"score": score})
    assert not np.shares_memory(L.starts, starts) and not np.shares_memory(L["score"], score)
    starts[0] = 99
    score[0] = 99.0                                      # the caller's arrays stay writable
    assert L.starts.tolist() == [10, 30] and L["score"].tolist() == [1.0, 2.0]


def test_init_shares_read_only_inputs_of_the_target_dtype():
    L = _table()
    M = Loci(L.codes, L.starts, L.ends, L.strands, assembly=L.assembly, cols={"score": L.cols["score"]})
    for name in ("codes", "starts", "ends", "strands"):
        assert np.shares_memory(getattr(M, name), getattr(L, name))
    assert np.shares_memory(M["score"], L["score"])
    assert M.assembly is L.assembly


def test_init_assembly_is_shared_or_new():
    assembly = Assembly(["chr1"])
    assert Loci([0], [1], [2], assembly=assembly).assembly is assembly
    a, b = Loci(), Loci()
    assert isinstance(a.assembly, Assembly) and len(a.assembly) == 0
    assert a.assembly is not b.assembly
    assert len(a) == 0


def test_init_length_checks():
    a = Assembly(["chr1"])
    with pytest.raises(ValueError):
        Loci([0, 0], [1, 5], [3], assembly=a)
    with pytest.raises(ValueError):
        Loci([0, 0], [1, 5], [3, 9], [0], assembly=a)
    with pytest.raises(ValueError):
        Loci([0, 0], [1, 5], [3, 9], assembly=a, cols={"x": np.arange(3)})


@pytest.mark.parametrize("key", ["chrom", "start", "end", "strand"])
def test_init_rejects_core_named_cols_keys(key):
    with pytest.raises(ValueError, match=key):
        Loci([0], [1], [3], assembly=Assembly(["chr1"]), cols={key: np.array([1])})


def test_init_rejects_unknown_on_duplicate():
    with pytest.raises(ValueError):
        Loci([0], [1], [3], assembly=Assembly(["chr1"]), on_duplicate="last")


def test_init_checks_coordinates_and_counts_offenders():
    a = Assembly(["chr1"])
    starts = [100, 200, 300, 400, 900, -5, 700]
    ends = [150, 250, 350, 450, 800, 10, 600]               # rows 4, 5, 6 are bad: 3 offenders
    with pytest.raises(ValueError) as e:
        Loci([0] * 7, starts, ends, assembly=a)
    assert re.search(r"\b3\b", str(e.value))
    with pytest.raises(ValueError):
        Loci([0], [-1], [5], assembly=a)                     # start < 0 alone
    with pytest.raises(ValueError):
        Loci([0], [6], [5], assembly=a)                      # end < start alone
    assert len(Loci([0], [5], [5], assembly=a)) == 1         # zero-length rows are valid


def test_coordinate_error_wins_over_duplicate_error():
    a = Assembly(["chr1"])
    for on_duplicate in ("raise", "first"):
        with pytest.raises(ValueError) as e:
            Loci([0, 0], [9, 9], [5, 5], assembly=a, on_duplicate=on_duplicate)
        assert "on_duplicate" not in str(e.value)


def test_init_duplicate_interval_raises_naming_count_uid_and_fix():
    a = Assembly(["chr1", "chr2"])
    # rows 2 and 3 repeat row 0: two repeated rows, one repeated uid
    codes = [0, 1, 0, 0, 0]
    starts = [10, 10, 10, 10, 50]
    ends = [20, 20, 20, 20, 60]
    strands = [1, 1, 1, 1, 1]
    with pytest.raises(ValueError) as e:
        Loci(codes, starts, ends, strands, assembly=a)
    msg = str(e.value)
    assert "chr1:10-20(+)" in msg
    assert 'on_duplicate="first"' in msg or "on_duplicate='first'" in msg
    assert re.search(r"\b2\b", msg)


def test_strand_is_part_of_the_interval():
    L = Loci([0, 0, 0], [1, 1, 1], [5, 5, 5], [0, 1, 2], assembly=Assembly(["chr1"]))
    assert L.uid.tolist() == ["chr1:1-5(.)", "chr1:1-5(+)", "chr1:1-5(-)"]


def test_init_on_duplicate_first_keeps_the_first_row_and_its_cols():
    a = Assembly(["chr1"])
    L = Loci([0, 0, 0, 0], [10, 30, 10, 30], [20, 40, 20, 40], [1, 1, 1, 2], assembly=a,
             cols={"score": np.array([1.0, 2.0, 3.0, 4.0])}, on_duplicate="first")
    assert L.to_records() == [("chr1", 10, 20, "+"), ("chr1", 30, 40, "+"), ("chr1", 30, 40, "-")]
    assert L.cols["score"].tolist() == [1.0, 2.0, 4.0]
    assert not L.starts.flags.writeable and not L.cols["score"].flags.writeable


def test_init_is_sorted_argument_is_trusted():
    L = _unsorted()
    assert not L.is_sorted
    M = Loci(L.codes, L.starts, L.ends, L.strands, assembly=L.assembly, is_sorted=True)
    assert M.is_sorted                                   # wrong, but trusted without a check


def test_computed_properties():
    L = _table()
    assert L.chroms.tolist() == ["chr1", "chr1", "chr2"]
    assert L.centers.tolist() == [15, 35, 10]
    assert L.lengths.tolist() == [10, 10, 10]
    assert L.strand.tolist() == ["+", "-", "."]
    assert L.uid.tolist() == ["chr1:10-20(+)", "chr1:30-40(-)", "chr2:5-15(.)"]
    assert L.names.tolist() == ["chr1:10-20", "chr1:30-40", "chr2:5-15"]
    assert L.uids == {"chr1:10-20(+)": 0, "chr1:30-40(-)": 1, "chr2:5-15(.)": 2}
    assert L.columns == ["chrom", "start", "end", "strand", "score", "name", "n"]


def test_computed_properties_are_new_writable_arrays():
    L = _table()
    for name in ("chroms", "centers", "lengths", "strand"):
        a = getattr(L, name)
        assert a is not getattr(L, name)
        assert a.flags.writeable
        a[0] = a[1]
    assert L.chroms.tolist() == ["chr1", "chr1", "chr2"]
    assert L.centers.tolist() == [15, 35, 10]
    assert L.strand.tolist() == ["+", "-", "."]


def test_uid_cache_is_read_only():
    L = _table()
    u = L.uid
    assert not u.flags.writeable
    with pytest.raises(ValueError, match="read-only"):
        u[0] = "x"


def test_strands_constant():
    assert STRANDS.dtype == object and STRANDS.tolist() == [".", "+", "-"]
    L = _table()
    assert L.strand.tolist() == STRANDS[L.strands].tolist()


def test_column_assignment_copies_writable_and_shares_read_only():
    L = _table()
    arr = np.array([4, 5, 6])
    L["x"] = arr
    assert not L["x"].flags.writeable and not np.shares_memory(L["x"], arr)
    arr[0] = 99                                          # the caller's array stays writable
    assert L["x"].tolist() == [4, 5, 6]
    ro = np.array([1.0, 2.0, 3.0])
    ro.flags.writeable = False
    L["y"] = ro
    assert np.shares_memory(L["y"], ro)
    w = np.array([0, 0, 1])
    L.cols["z"] = w
    assert not L.cols["z"].flags.writeable and not np.shares_memory(L.cols["z"], w)
    assert L.columns[-3:] == ["x", "y", "z"]


def test_column_assignment_broadcasts_scalars_and_checks_keys():
    L = _table()
    L["k"] = 7
    assert L["k"].tolist() == [7, 7, 7] and not L["k"].flags.writeable
    with pytest.raises(TypeError):
        L[3] = np.arange(3)
    for core in ("chrom", "start", "end", "strand"):
        with pytest.raises(KeyError):
            L[core] = np.arange(3)
    with pytest.raises(ValueError):
        L["bad"] = np.arange(2)
    assert "bad" not in L.cols


def test_assigning_cols_wraps_a_new_props():
    L = _table()
    a = np.array([1, 2, 3])
    L.cols = {"a": a}
    assert isinstance(L.cols, Props)
    assert list(L.cols) == ["a"] and L.columns == ["chrom", "start", "end", "strand", "a"]
    assert not L.cols["a"].flags.writeable and not np.shares_memory(L.cols["a"], a)


# ── Loci.read ────────────────────────────────────────────────────────────────

BED = (
    "# a comment\n"
    "track name=peaks\n"
    "browser position chr1:1-100\n"
    "chr10\t100\t200\tp1\t10\t+\n"
    "chr2\t50\t80\tp2\t20\t-\n"
    "chr1\t500\t600\tp3\t30\t*\n"
    "chr2\t10\t40\tp4\t40\t.\n"
)


def test_make_skips_header_lines_and_sorts_in_natural_order(tmp_path):
    p = _write(tmp_path / "peaks.bed", BED)
    L = Loci.read(p)
    assert L.to_records() == [("chr1", 500, 600, "."), ("chr2", 10, 40, "."),
                              ("chr2", 50, 80, "-"), ("chr10", 100, 200, "+")]
    assert L.is_sorted and _flag_shown(L)
    assert L.filename == p
    assert list(L.cols) == []                            # keep=False: coordinates and strand only


def test_make_without_sort_keeps_file_order(tmp_path):
    p = _write(tmp_path / "peaks.bed", BED)
    L = Loci.read(p, sort=False)
    assert L.uid.tolist() == ["chr10:100-200(+)", "chr2:50-80(-)", "chr1:500-600(.)", "chr2:10-40(.)"]
    assert not L.is_sorted


def test_make_bed_without_header_lines(tmp_path):
    p = _write(tmp_path / "plain.bed", "chr1\t5\t9\nchr1\t1\t3\n")
    L = Loci.read(p, sort=False)
    assert L.to_records() == [("chr1", 5, 9, "."), ("chr1", 1, 3, ".")]


def test_make_accepts_a_path_object(tmp_path):
    p = tmp_path / "plain.bed"
    p.write_text("chr1\t5\t9\n")
    assert Loci.read(p).to_records() == [("chr1", 5, 9, ".")]


def test_make_keep_true_names_bed6_columns(tmp_path):
    p = _write(tmp_path / "peaks.bed", BED)
    L = Loci.read(p, keep=True, sort=False)
    assert list(L.cols) == ["name", "score"]
    assert L.cols["name"].tolist() == ["p1", "p2", "p3", "p4"]
    assert L.cols["score"].dtype.kind == "f" and L.cols["score"].tolist() == [10.0, 20.0, 30.0, 40.0]
    assert L.columns == ["chrom", "start", "end", "strand", "name", "score"]


def test_make_keep_list_takes_strand_as_read_and_raises_on_unknown_names(tmp_path):
    p = _write(tmp_path / "peaks.bed", BED)
    L = Loci.read(p, keep=["score", "strand"], sort=False)         # strand is in the table anyway
    assert list(L.cols) == ["score"]
    assert L.columns.count("strand") == 1
    assert L.strand.tolist() == ["+", "-", ".", "."]
    with pytest.raises(ValueError, match=r"peaks\.bed: keep= names 'nope', not a column this file can keep; "
                                         r"it has 'name', 'score' \(chrom, start, end and strand are always read\)"):
        Loci.read(p, keep=["score", "strand", "nope"], sort=False)


NARROWPEAK = (
    "chr1\t100\t300\tpk1\t.\t+\t13.5\t35.25\t30.75\t120\n"
    "chr1\t500\t900\tpk2\t515\t.\t12.5\t56.5\t51.25\t218\n"
)


def test_make_reads_narrowpeak_columns_with_types(tmp_path):
    p = _write(tmp_path / "x.narrowPeak", NARROWPEAK)
    L = Loci.read(p, keep=True, sort=False)
    assert list(L.cols) == ["name", "score", "signalValue", "pValue", "qValue", "peak"]
    assert np.isnan(L.cols["score"][0]) and L.cols["score"][1] == 515.0     # '.' is not a number
    assert L.cols["signalValue"].tolist() == [13.5, 12.5]
    assert L.cols["pValue"].tolist() == [35.25, 56.5] and L.cols["qValue"].tolist() == [30.75, 51.25]
    assert L.cols["peak"].dtype.kind == "i" and L.cols["peak"].tolist() == [120, 218]
    assert L.cols["name"].dtype == object
    assert L.strand.tolist() == ["+", "."]


def test_make_reads_narrowpeak_named_bed(tmp_path):
    p = _write(tmp_path / "peaks.bed", NARROWPEAK)        # columns 7-9 are not BED12 integers
    L = Loci.read(p, keep=True, sort=False)
    assert list(L.cols) == ["name", "score", "signalValue", "pValue", "qValue", "peak"]


def test_make_reads_gzip(tmp_path):
    p = tmp_path / "peaks.bed.gz"
    with gzip.open(p, "wt") as f:
        f.write(BED)
    plain = Loci.read(_write(tmp_path / "peaks.bed", BED), keep=True)
    L = Loci.read(str(p), keep=True)
    assert L.equals(plain, cols=True)


def test_make_rejects_other_compression(tmp_path):
    p = tmp_path / "peaks.bed.bz2"
    with bz2.open(p, "wt") as f:
        f.write(BED)
    with pytest.raises(ValueError):
        Loci.read(str(p))


def test_make_empty_and_header_only_files(tmp_path):
    for name, text in (("e.bed", ""), ("h.bed", "# only a comment\ntrack name=x\n")):
        L = Loci.read(_write(tmp_path / name, text))
        assert isinstance(L, Loci) and len(L) == 0


def test_make_first_data_line_needs_three_fields(tmp_path):
    with pytest.raises(ValueError):
        Loci.read(_write(tmp_path / "s.bed", "# x\nchr1\t5\n"))


def test_make_non_integer_coordinate_names_the_file(tmp_path):
    p = _write(tmp_path / "bad_start.bed", "chr1\t1\t5\nchr1\tten\t20\n")
    with pytest.raises(ValueError, match="bad_start.bed"):
        Loci.read(p)


def test_make_inverted_row_names_the_file_and_count(tmp_path):
    p = _write(tmp_path / "inverted.bed", "chr1\t1\t5\nchr1\t30\t20\nchr1\t50\t40\n")
    with pytest.raises(ValueError, match="inverted.bed") as e:
        Loci.read(p)
    assert re.search(r"\b2\b", str(e.value).replace("inverted.bed", ""))


def test_make_duplicates_raise_or_keep_the_first_in_file_order(tmp_path):
    p = _write(tmp_path / "dups.bed", "chr2\t1\t5\tq1\t0\t+\nchr1\t7\t9\tq2\t0\t+\nchr2\t1\t5\tq3\t0\t+\n")
    with pytest.raises(ValueError, match="dups.bed") as e:
        Loci.read(p)
    assert "chr2:1-5(+)" in str(e.value) and "on_duplicate" in str(e.value)
    L = Loci.read(p, keep=True, on_duplicate="first")
    assert L.uid.tolist() == ["chr1:7-9(+)", "chr2:1-5(+)"]     # then sorted
    assert L.cols["name"].tolist() == ["q2", "q1"]


@pytest.mark.parametrize("suffix, fix", [(".gtf", "Genes.read"), (".gff", "Genes.read"),
                                         (".gff3", "Genes.read"), (".bedpe", "Pairs.read")])
def test_make_refuses_other_formats(tmp_path, suffix, fix):
    p = _write(tmp_path / f"x{suffix}", "chr1\t1\t5\tchr1\t10\t20\n")
    with pytest.raises(ValueError, match=re.escape(fix)):
        Loci.read(p)


def test_make_adds_names_to_the_given_assembly(tmp_path):
    a = Assembly(["chr1"])
    L = Loci.read(_write(tmp_path / "x.bed", "chr1\t1\t5\nchr3\t1\t5\n"), assembly=a)
    assert L.assembly is a and a.names == ["chr1", "chr3"]


def test_make_naming_style_mismatch_raises_before_adding_names(tmp_path):
    a = Assembly(["chr1", "chr2"])
    p = _write(tmp_path / "ensembl.bed", "1\t1\t5\n2\t1\t5\n")
    with pytest.raises(ValueError, match="rename_chroms"):
        Loci.read(p, assembly=a)
    assert a.names == ["chr1", "chr2"]


def test_make_rows_without_a_size_warn_once_with_the_count(tmp_path):
    a = Assembly.from_sizes({"chr1": 1000})
    p = _write(tmp_path / "x.bed", "chr1\t1\t5\nchr5\t1\t5\nchr5\t10\t15\n")
    with warnings.catch_warnings(record=True) as rec:
        warnings.simplefilter("always")
        L = Loci.read(p, assembly=a)
    user = [w for w in rec if issubclass(w.category, UserWarning)]
    assert len(user) == 1
    assert re.search(r"\b2\b", str(user[0].message)) and "chr5" in str(user[0].message)
    assert len(L) == 3


# ── Loci.from_frame ──────────────────────────────────────────────────────────

def _frame():
    return pd.DataFrame({"chrom": ["chr2", "chr1", "chr1", "chr1", "chr1"],
                         "start": [5, 30, 10, 50, 70], "end": [15, 40, 20, 60, 80],
                         "strand": ["+", "-", "1", "-1", "*"],
                         "score": [1.0, 2.0, 3.0, 4.0, 5.0], "label": list("abcde")})


def test_from_frame_keeps_frame_order_strand_codes_and_columns():
    L = Loci.from_frame(_frame())
    assert L.to_records() == [("chr2", 5, 15, "+"), ("chr1", 30, 40, "-"), ("chr1", 10, 20, "+"),
                              ("chr1", 50, 60, "-"), ("chr1", 70, 80, ".")]
    assert L.strands.tolist() == [1, 2, 1, 2, 0]
    assert list(L.cols) == ["score", "label"]
    assert L.cols["label"].tolist() == list("abcde")
    assert not L.is_sorted


def test_from_frame_keep_rules():
    df = _frame()
    assert list(Loci.from_frame(df, keep=False).cols) == []
    assert list(Loci.from_frame(df, keep=["label"]).cols) == ["label"]
    assert list(Loci.from_frame(df, keep="label").cols) == ["label"]
    with pytest.raises(ValueError, match="keep= names 'missing', not a column of the table; it has "):
        Loci.from_frame(df, keep=["label", "missing"])


def test_from_pandas_is_from_frame():
    df = _frame()
    assert Loci.from_pandas(df).equals(Loci.from_frame(df), cols=True)


def test_from_frame_finds_columns_case_insensitively():
    df = pd.DataFrame({"Chromosome": ["chr1", "chr2"], "chromStart": [1, 2], "chromEnd": [5, 6],
                       "Strand": ["-", "+"]})
    assert Loci.from_frame(df).to_records() == [("chr1", 1, 5, "-"), ("chr2", 2, 6, "+")]
    df2 = pd.DataFrame({"seqnames": ["chr1"], "begin": [3], "stop": [9]})
    assert Loci.from_frame(df2).to_records() == [("chr1", 3, 9, ".")]
    df3 = pd.DataFrame({"#chrom": ["chr1"], "txStart": [3], "txEnd": [9]})
    assert Loci.from_frame(df3).to_records() == [("chr1", 3, 9, ".")]


def test_from_frame_explicit_names_and_positional_fallback():
    df = pd.DataFrame({"c": ["chr1"], "s": [3], "e": [9], "o": ["-"]})
    assert Loci.from_frame(df, chrom="c", start="s", end="e", strand="o").to_records() == \
        [("chr1", 3, 9, "-")]
    fallback = pd.DataFrame({"x": ["chr1", "chr2"], "y": [3, 4], "z": [9, 10], "w": [0.5, 0.25]})
    L = Loci.from_frame(fallback)                        # first three columns: string, int, int
    assert L.to_records() == [("chr1", 3, 9, "."), ("chr2", 4, 10, ".")]
    assert L.cols["w"].tolist() == [0.5, 0.25]


def test_from_frame_reads_every_table_kind():
    pl = pytest.importorskip("polars")
    pa = pytest.importorskip("pyarrow")
    cols = {"chrom": ["chr1", "chr2"], "start": [1, 2], "end": [5, 6], "score": [0.5, 1.5]}
    ref = Loci.from_frame(pd.DataFrame(cols))
    for src in (cols, pl.DataFrame(cols), pl.DataFrame(cols).lazy(), pa.table(cols)):
        L = Loci.from_frame(src)
        assert L.equals(ref, cols=True), type(src)


def test_from_frame_numbers_names_the_same_however_the_frame_holds_them():
    pl = pytest.importorskip("polars")
    pa = pytest.importorskip("pyarrow")
    chrom, strand = ["chr2", "chr10", "chr2", "chr1", "chr10"], ["+", "-", None, "1", "-1"]
    rest = {"start": [5, 1, 9, 3, 7], "end": [8, 4, 12, 6, 10]}
    ref = Loci.from_frame(pd.DataFrame({"chrom": pd.Series(chrom, dtype=object), **rest,
                                        "strand": pd.Series(strand, dtype=object)}))
    assert ref.assembly.names == ["chr2", "chr10", "chr1"] and ref.strands.tolist() == [1, 2, 0, 1, 2]
    text = pl.DataFrame({"chrom": chrom, **rest, "strand": strand})
    chunks = pa.table({"chrom": pa.chunked_array([chrom[:2], chrom[2:]]), **rest,
                       "strand": pa.chunked_array([strand[:3], strand[3:]])})
    frames = {"polars text": text,
              "polars categories": text.with_columns(pl.col("chrom").cast(pl.Categorical),
                                                     pl.col("strand").cast(pl.Categorical)),
              "polars enum": text.with_columns(pl.col("chrom").cast(pl.Enum(["chrX", "chr1", "chr2", "chr10"]))),
              "arrow chunks": chunks,
              "arrow dictionary": chunks.set_column(0, "chrom", pa.array(chrom).dictionary_encode()),
              "pandas categories": pd.DataFrame({"chrom": pd.Categorical(chrom, ["chrX", "chr10", "chr2", "chr1"]),
                                                 **rest, "strand": pd.array(strand, dtype="string")})}
    for held, frame in frames.items():
        L = Loci.from_frame(frame)
        assert L.assembly.names == ref.assembly.names, held                  # first appearance; an unused category adds none
        assert L.codes.tolist() == ref.codes.tolist() and L.strands.tolist() == ref.strands.tolist(), held
    numbers = Loci.from_frame(pl.DataFrame({"chrom": [2, 10, 2], "start": [5, 1, 9], "end": [8, 4, 12],
                                            "strand": [1, -1, 0]}))
    assert numbers.to_records() == [("2", 5, 8, "+"), ("10", 1, 4, "-"), ("2", 9, 12, ".")]


def test_from_frame_reads_a_narwhals_frame():
    nw = pytest.importorskip("narwhals")
    cols = {"chrom": ["chr1", "chr2"], "start": [1, 2], "end": [5, 6]}
    L = Loci.from_frame(nw.from_native(pd.DataFrame(cols), eager_only=True))
    assert L.to_records() == [("chr1", 1, 5, "."), ("chr2", 2, 6, ".")]


def test_from_frame_categorical_columns_come_back_as_values():
    pl = pytest.importorskip("polars")
    df = pd.DataFrame({"chrom": pd.Categorical(["chr1", "chr2"]), "start": [1, 2], "end": [5, 6],
                       "grp": pd.Categorical(["x", "y"])})
    L = Loci.from_frame(df)
    assert L.chroms.tolist() == ["chr1", "chr2"]
    assert not isinstance(L.cols["grp"], pd.Categorical) and L.cols["grp"].tolist() == ["x", "y"]
    pdf = pl.DataFrame({"chrom": ["chr1", "chr2"], "start": [1, 2], "end": [5, 6],
                        "grp": ["x", "y"]}).with_columns(pl.col("grp").cast(pl.Categorical))
    assert Loci.from_frame(pdf).cols["grp"].tolist() == ["x", "y"]


def test_from_frame_errors():
    with pytest.raises(TypeError):
        Loci.from_frame(42)
    with pytest.raises(KeyError):
        Loci.from_frame(_frame(), chrom="nope")
    with pytest.raises(ValueError):
        Loci.from_frame(pd.DataFrame({"a": [1.5], "b": [2.5]}))           # no chrom/start/end
    with pytest.raises(ValueError):
        Loci.from_frame(pd.DataFrame({"chrom": ["chr1", None], "start": [1, 2], "end": [5, 6]}))
    with pytest.raises(ValueError):
        Loci.from_frame(pd.DataFrame({"chrom": ["chr1", "chr1"], "start": [1.0, np.nan], "end": [5, 6]}))
    with pytest.raises(ValueError):
        Loci.from_frame(pd.DataFrame({"chrom": ["chr1"], "start": [9], "end": [5]}))


def test_from_frame_duplicates():
    df = pd.DataFrame({"chrom": ["chr1", "chr1", "chr1"], "start": [1, 7, 1], "end": [5, 9, 5],
                       "v": [10, 20, 30]})
    with pytest.raises(ValueError, match=re.escape("chr1:1-5(.)")) as e:
        Loci.from_frame(df)
    assert "on_duplicate" in str(e.value)
    L = Loci.from_frame(df, on_duplicate="first")
    assert L.uid.tolist() == ["chr1:1-5(.)", "chr1:7-9(.)"] and L.cols["v"].tolist() == [10, 20]


def test_from_frame_assembly_and_naming_check():
    a = Assembly(["chr1"])
    L = Loci.from_frame(pd.DataFrame({"chrom": ["chr2", "chr1"], "start": [1, 2], "end": [5, 6]}), assembly=a)
    assert L.assembly is a and a.names == ["chr1", "chr2"]
    with pytest.raises(ValueError, match="rename_chroms"):
        Loci.from_frame(pd.DataFrame({"chrom": ["1", "3"], "start": [1, 2], "end": [5, 6]}), assembly=a)
    assert a.names == ["chr1", "chr2"]


# ── Loci.from_polars / from_arrow / from_bioframe / from_pyranges / from_bedtool ──

def test_from_polars_and_from_arrow_are_from_frame():
    pl = pytest.importorskip("polars")
    pa = pytest.importorskip("pyarrow")
    cols = {"chrom": ["chr2", "chr1"], "start": [1, 2], "end": [5, 6], "strand": ["-", "+"], "v": [1, 2]}
    ref = Loci.from_frame(pd.DataFrame(cols))
    assert Loci.from_polars(pl.DataFrame(cols)).equals(ref, cols=True)
    assert Loci.from_arrow(pa.table(cols)).equals(ref, cols=True)
    assert list(Loci.from_polars(pl.DataFrame(cols), keep=False).cols) == []
    a = Assembly(["chr1"])
    assert Loci.from_arrow(pa.table(cols), assembly=a).assembly is a


def test_from_polars_forwards_on_duplicate():
    pl = pytest.importorskip("polars")
    df = pl.DataFrame({"chrom": ["chr1", "chr1"], "start": [1, 1], "end": [5, 5]})
    with pytest.raises(ValueError, match="on_duplicate"):
        Loci.from_polars(df)
    assert len(Loci.from_polars(df, on_duplicate="first")) == 1


def test_from_bioframe():
    pytest.importorskip("bioframe")
    df = pd.DataFrame({"chrom": ["chr3", "chr1"], "start": [1, 2], "end": [5, 6], "name": ["a", "b"]})
    L = Loci.from_bioframe(df)
    assert L.to_records() == [("chr3", 1, 5, "."), ("chr1", 2, 6, ".")]
    assert L.cols["name"].tolist() == ["a", "b"]


def test_from_pyranges_keeps_source_row_order_and_strand():
    pr = pytest.importorskip("pyranges")
    gr = pr.PyRanges(pd.DataFrame({"Chromosome": ["chr2", "chr1", "chr1"], "Start": [1, 30, 10],
                                   "End": [5, 40, 20], "Strand": ["+", "-", "+"], "v": [1, 2, 3]}))
    src = getattr(gr, "df", gr)
    expected = list(zip(src["Chromosome"].astype(str), src["Start"].astype(int),
                        src["End"].astype(int), src["Strand"].astype(str)))
    L = Loci.from_pyranges(gr)
    assert L.to_records() == expected
    assert L.cols["v"].tolist() == src["v"].tolist()
    with pytest.raises(ValueError):
        Loci.from_pyranges(pr.PyRanges(pd.DataFrame({"Chromosome": ["chr1", "chr1"], "Start": [1, 1],
                                                     "End": [5, 5]})))


def test_from_bedtool_file_backed_reads_like_make_in_file_order(tmp_path):
    pybedtools = pytest.importorskip("pybedtools")
    p = _write(tmp_path / "peaks.bed", BED)
    L = Loci.from_bedtool(pybedtools.BedTool(p))
    ref = Loci.read(p, keep=True, sort=False)
    assert L.equals(ref, cols=True)
    assert L.columns == ["chrom", "start", "end", "strand", "name", "score"]   # keep defaults to True
    a = Assembly(["chr1"])
    M = Loci.from_bedtool(pybedtools.BedTool(p), assembly=a, keep=False)
    assert M.assembly is a and list(M.cols) == []


def test_from_bedtool_forwards_on_duplicate_to_the_reader(tmp_path):
    pybedtools = pytest.importorskip("pybedtools")
    p = _write(tmp_path / "dups.bed", "chr1\t1\t5\nchr1\t1\t5\nchr1\t7\t9\n")
    with pytest.raises(ValueError, match="on_duplicate"):
        Loci.from_bedtool(pybedtools.BedTool(p))
    assert Loci.from_bedtool(pybedtools.BedTool(p), on_duplicate="first").uid.tolist() == \
        ["chr1:1-5(.)", "chr1:7-9(.)"]


def test_from_bedtool_reads_a_tsv_with_its_header_row(tmp_path):
    pybedtools = pytest.importorskip("pybedtools")
    p = _write(tmp_path / "named.tsv", "#chrom\tstart\tend\tpeak_id\nchr1\t1\t5\tq\nchr2\t3\t8\tr\n")
    L = Loci.from_bedtool(pybedtools.BedTool(p))
    assert L.to_records() == [("chr1", 1, 5, "."), ("chr2", 3, 8, ".")]
    assert L.cols["peak_id"].tolist() == ["q", "r"]


# ── Loci.from_anndata ────────────────────────────────────────────────────────

def test_from_anndata_parses_index_names():
    ad = pytest.importorskip("anndata")
    a = ad.AnnData(X=np.zeros((2, 3)),
                   var=pd.DataFrame(index=["chr1:100-200", "chr2-5-10", "chr1_300_400"]))
    L = Loci.from_anndata(a)
    assert L.to_records() == [("chr1", 100, 200, "."), ("chr2", 5, 10, "."), ("chr1", 300, 400, ".")]


def test_from_anndata_reads_columns_and_the_obs_axis():
    ad = pytest.importorskip("anndata")
    obs = pd.DataFrame({"chrom": ["chr3", "chr1"], "start": [1, 2], "end": [5, 6], "gene": ["g1", "g2"]},
                       index=["r0", "r1"])
    a = ad.AnnData(X=np.zeros((2, 1)), obs=obs, var=pd.DataFrame(index=["chr9:1-2"]))
    L = Loci.from_anndata(a, axis="obs")
    assert L.to_records() == [("chr3", 1, 5, "."), ("chr1", 2, 6, ".")]
    assert L.cols["gene"].tolist() == ["g1", "g2"]
    assert "gene" not in Loci.from_anndata(a, axis="obs", keep=False).cols
    assembly = Assembly(["chr1"])
    assert Loci.from_anndata(a, axis="obs", assembly=assembly).assembly is assembly and "chr3" in assembly


def test_from_anndata_errors():
    ad = pytest.importorskip("anndata")
    bad = ad.AnnData(X=np.zeros((1, 2)), var=pd.DataFrame(index=["chr1:1-5", "geneA"]))
    with pytest.raises(ValueError, match="geneA"):
        Loci.from_anndata(bad)
    dup = ad.AnnData(X=np.zeros((1, 2)), var=pd.DataFrame(index=["chr1:1-5", "chr1_1_5"]))
    with pytest.raises(ValueError, match="on_duplicate"):
        Loci.from_anndata(dup)
    assert Loci.from_anndata(dup, on_duplicate="first").uid.tolist() == ["chr1:1-5(.)"]


# ── Loci.from_records / Loci.from_uids ───────────────────────────────────────

def test_from_records_reads_every_item_kind_in_order():
    L = Loci.from_records([("chr1", 5, 15, "+"), ("chr2", 1, 4), "chr2:100-200", "chr1:1,000-2,000",
                           "chr3:7-9(-)", Locus("chr1", 50, 60, "-"), ("chr1", 70, 80, "*")])
    assert L.to_records() == [("chr1", 5, 15, "+"), ("chr2", 1, 4, "."), ("chr2", 100, 200, "."),
                              ("chr1", 1000, 2000, "."), ("chr3", 7, 9, "-"), ("chr1", 50, 60, "-"),
                              ("chr1", 70, 80, ".")]
    assert list(L.cols) == []


def test_from_records_takes_row_views():
    L = _table()
    M = Loci.from_records(list(L))
    assert M.to_records() == RECORDS and list(M.cols) == []


def test_from_records_errors():
    with pytest.raises(ValueError):
        Loci.from_records(["not a region"])
    with pytest.raises(ValueError):
        Loci.from_records([("chr1", 9, 5)])
    with pytest.raises(ValueError):
        Loci.from_records([("chr1", -1, 5)])


def test_from_records_duplicates():
    items = [("chr1", 1, 5, "+"), Locus("chr1", 7, 9), Locus("chr1", 1, 5, "+")]
    with pytest.raises(ValueError, match=re.escape("chr1:1-5(+)")) as e:
        Loci.from_records(items)
    assert "on_duplicate" in str(e.value)
    assert Loci.from_records(items, on_duplicate="first").uid.tolist() == ["chr1:1-5(+)", "chr1:7-9(.)"]


def test_from_records_assembly_and_naming_check():
    a = Assembly(["chr1"])
    L = Loci.from_records([("chr4", 1, 5)], assembly=a)
    assert L.assembly is a and a.names == ["chr1", "chr4"]
    with pytest.raises(ValueError, match="rename_chroms"):
        Loci.from_records([("1", 1, 5)], assembly=a)
    assert a.names == ["chr1", "chr4"]


def test_from_uids_inverts_uid_without_cols():
    L = _unsorted()
    M = Loci.from_uids(L.uid)
    assert M.equals(L) and M.to_records() == L.to_records()
    assert list(M.cols) == []


def test_from_uids_errors_and_duplicates():
    with pytest.raises(ValueError):
        Loci.from_uids(["chr1:5"])
    with pytest.raises(ValueError):
        Loci.from_uids(["chr1:20-10(.)"])
    uids = ["chr1:1-5(+)", "chr1:7-9(.)", "chr1:1-5(+)"]
    with pytest.raises(ValueError, match="on_duplicate"):
        Loci.from_uids(uids)
    assert Loci.from_uids(uids, on_duplicate="first").uid.tolist() == uids[:2]
    a = Assembly(["chr1"])
    assert Loci.from_uids(["chr2:1-5(.)"], assembly=a).assembly is a and "chr2" in a


# ── Loci.tile / Loci.tile_genome ─────────────────────────────────────────────

def test_tile_clips_the_last_tile():
    T = Loci.tile("chr1", 400, 1000)
    assert T.to_records() == [("chr1", 0, 400, "."), ("chr1", 400, 800, "."), ("chr1", 800, 1000, ".")]
    assert list(T.cols) == []
    assert Loci.tile("chr2", 100, {"chr1": 50, "chr2": 250}).to_records() == \
        [("chr2", 0, 100, "."), ("chr2", 100, 200, "."), ("chr2", 200, 250, ".")]


def test_tile_genome_follows_the_given_order_and_sets_no_flag():
    T = Loci.tile_genome({"chr10": 6, "chr2": 4}, 5)
    assert T.to_records() == [("chr10", 0, 5, "."), ("chr10", 5, 6, "."), ("chr2", 0, 4, ".")]
    assert not T.is_sorted
    S = Loci.tile_genome(chrom_sizes={"chr1": 10, "chr2": 4}, size=5)    # natural order input
    assert not _flag_shown(S)
    assert S.is_sorted


def test_tile_genome_chroms_subset_and_errors():
    sizes = {"chr1": 10, "chr2": 4, "chr3": 3}
    T = Loci.tile_genome(sizes, 5, chroms=["chr3", "chr1"])
    assert T.to_records() == [("chr3", 0, 3, "."), ("chr1", 0, 5, "."), ("chr1", 5, 10, ".")]
    assert len(Loci.tile_genome(sizes, 5, chroms=[])) == 0
    with pytest.raises(KeyError):
        Loci.tile_genome(sizes, 5, chroms=["chr9"])
    with pytest.raises(KeyError):
        Loci.tile("chr9", 5, sizes)
    with pytest.raises(ValueError, match="chr1"):
        Loci.tile_genome(sizes, 5, chroms=["chr1", "chr2", "chr1"])


def test_tile_genome_reads_sizes_from_a_path_and_an_assembly(tmp_path):
    p = _write(tmp_path / "g.chrom.sizes", "chr1\t7\nchr2\t3\n")
    expected = [("chr1", 0, 5, "."), ("chr1", 5, 7, "."), ("chr2", 0, 3, ".")]
    assert Loci.tile_genome(p, 5).to_records() == expected
    assert Loci.tile_genome(Assembly.from_sizes({"chr1": 7, "chr2": 3}), 5).to_records() == expected


def test_tile_genome_and_the_given_assembly():
    a = Assembly(["chr5"])
    T = Loci.tile_genome({"chr1": 4}, 5, assembly=a)
    assert T.assembly is a and a.names == ["chr5", "chr1"]
    with pytest.raises(ValueError, match="rename_chroms"):
        Loci.tile_genome({"1": 4}, 5, assembly=a)
    with pytest.raises(ValueError, match="rename_chroms"):
        Loci.tile("1", 5, 10, assembly=a)
    assert a.names == ["chr5", "chr1"]


# ── Loci.save / Loci.load ────────────────────────────────────────────────────

def _rich():
    a = Assembly(["chr1", "chr2", "chrUnused"], sizes={"chr1": 1000})
    return Loci(np.array([1, 0, 0]), np.array([5, 30, 10]), np.array([15, 40, 20]), np.array([0, 2, 1]),
                assembly=a, cols={"f": np.array([1.5, np.nan, 3.0]),
                                "o": np.array(["a", "b", "c"], dtype=object),
                                "i": np.array([1, 2, 3], dtype=np.int64)})


def test_save_load_round_trip_in_file_order(tmp_path):
    pytest.importorskip("pyarrow")
    L = _rich()
    p = str(tmp_path / "x.parquet")
    assert L.save(p) is None
    M = Loci.load(p)
    assert M.to_records() == L.to_records()
    assert list(M.cols) == ["f", "o", "i"]
    assert M.equals(L, cols=True)
    assert M.cols["i"].dtype == np.int64 and M.cols["f"].dtype == np.float64
    assert M.filename == p
    assert M.assembly is not L.assembly


def test_save_stores_only_the_used_names_and_no_flag(tmp_path):
    pytest.importorskip("pyarrow")
    L = _rich().sort()
    assert _flag_shown(L)
    p = tmp_path / "s.parquet"
    L.save(str(p))
    M = Loci.load(p)                                     # a path object is a path too
    assert not _flag_shown(M)
    assert sorted(M.assembly.names) == ["chr1", "chr2"]
    assert M.assembly.size("chr1") is None
    assert M.filename is not None


def test_load_with_an_assembly_and_the_naming_check(tmp_path):
    pytest.importorskip("pyarrow")
    p = str(tmp_path / "x.parquet")
    _rich().save(p)
    a = Assembly(["chr9"])
    M = Loci.load(p, assembly=a)
    assert M.assembly is a and set(a.names) == {"chr9", "chr1", "chr2"}
    e = Assembly(["1", "2"])
    with pytest.raises(ValueError, match="rename_chroms"):
        Loci.load(p, assembly=e)
    assert e.names == ["1", "2"]


def test_load_duplicates(tmp_path):
    pa = pytest.importorskip("pyarrow")
    import pyarrow.parquet as pq
    p = str(tmp_path / "dups.parquet")
    pq.write_table(pa.table({"chrom": ["chr1", "chr1", "chr1"], "start": [1, 7, 1], "end": [5, 9, 5],
                             "strand": ["+", "+", "+"], "v": [1, 2, 3]}), p)
    with pytest.raises(ValueError, match="on_duplicate"):
        Loci.load(p)
    M = Loci.load(p, on_duplicate="first")
    assert M.uid.tolist() == ["chr1:1-5(+)", "chr1:7-9(+)"] and M.cols["v"].tolist() == [1, 2]


# ── Loci.take ────────────────────────────────────────────────────────────────

def _all_arrays(L):
    return [L.codes, L.starts, L.ends, L.strands] + [L.cols[k] for k in L.cols]


def test_take_slice_shares_read_only_views_and_keeps_the_flag():
    L = _table().sort()
    L.filename = "src.bed"
    S = L.take(slice(1, 3))
    assert S.to_records() == RECORDS[1:]
    for a, b in zip(_all_arrays(S), _all_arrays(L)):
        assert np.shares_memory(a, b) and not a.flags.writeable
    assert _flag_shown(S)
    assert S.assembly is L.assembly
    assert S.filename is None
    assert list(S.cols) == ["score", "name", "n"]


def test_take_mask_copies_and_keeps_the_flag():
    L = _table().sort()
    for idx in (np.array([True, False, True]), [True, False, True]):
        M = L.take(idx)
        assert M.to_records() == [RECORDS[0], RECORDS[2]]
        assert M.cols["name"].tolist() == ["a", "c"]
        for a, b in zip(_all_arrays(M), _all_arrays(L)):
            assert not np.shares_memory(a, b) and not a.flags.writeable
        assert _flag_shown(M) and M.assembly is L.assembly


def test_take_int_rows_copy_reorder_and_reset_the_flag():
    L = _table().sort()
    for idx in (np.array([2, 0]), [2, 0]):
        M = L.take(idx)
        assert M.to_records() == [RECORDS[2], RECORDS[0]]
        assert M.cols["score"].tolist() == [3.5, 1.5]
        for a, b in zip(_all_arrays(M), _all_arrays(L)):
            assert not np.shares_memory(a, b) and not a.flags.writeable
        assert not M.is_sorted
    assert not _flag_shown(L.take([0, 1]))               # reset to unknown, even when in order
    assert L.take([0, 1]).is_sorted


def test_take_refuses_repeated_and_out_of_range_rows():
    L = _table()
    with pytest.raises(ValueError):
        L.take([0, 1, 0])
    with pytest.raises(ValueError):
        L.take(np.array([2, 2]))
    with pytest.raises(IndexError):
        L.take([5])
    assert L.to_records() == RECORDS


# ── Loci.copy / head / tail ──────────────────────────────────────────────────

def test_copy_shares_arrays_under_a_new_cols():
    L = _table().sort()
    L.filename = "src.bed"
    C = L.copy()
    assert C is not L and isinstance(C, Loci)
    assert C.cols is not L.cols and isinstance(C.cols, Props)
    for a, b in zip(_all_arrays(C), _all_arrays(L)):
        assert np.shares_memory(a, b) and not a.flags.writeable
    assert C.assembly is L.assembly and C.filename == "src.bed" and _flag_shown(C)
    assert C.equals(L, cols=True)


def test_copy_columns_change_only_the_table_they_are_set_on():
    L = _table()
    C = L.copy()
    C["new"] = np.arange(3)
    C["score"] = np.zeros(3)
    assert "new" not in L.cols and L.cols["score"].tolist() == [1.5, 2.5, 3.5]
    L["other"] = 1
    assert "other" not in C.cols


def test_head_and_tail():
    rows = [("chr1", 10 * i, 10 * i + 5, ".") for i in range(8)]
    L = Loci.from_records(rows).sort()
    assert L.head().to_records() == rows[:5] and L.tail().to_records() == rows[3:]
    assert L.head(2).to_records() == rows[:2] and L.tail(2).to_records() == rows[6:]
    assert L.head(20).to_records() == rows and L.tail(20).to_records() == rows
    for part in (L.head(3), L.tail(3)):
        assert np.shares_memory(part.starts, L.starts) and not part.starts.flags.writeable
        assert _flag_shown(part) and part.assembly is L.assembly


# ── Loci.equals ──────────────────────────────────────────────────────────────

def test_equals_compares_rows_in_order():
    L = _table()
    assert L.equals(Loci.from_records(RECORDS))
    assert not L.equals(Loci.from_records(RECORDS[::-1]))
    assert not L.equals(Loci.from_records([("chr1", 10, 20, "-")] + RECORDS[1:]))
    assert not L.equals(Loci.from_records([("chr1", 10, 21, "+")] + RECORDS[1:]))


def test_equals_cols():
    L = _table()
    plain = Loci.from_records(RECORDS)
    assert L.equals(plain) and not L.equals(plain, cols=True)
    C = L.copy()
    assert L.equals(C, cols=True)
    C["score"] = np.array([1.5, 2.5, 9.0])
    assert L.equals(C) and not L.equals(C, cols=True)


def test_equals_nan_counts_as_equal():
    def build():
        return Loci.from_records(RECORDS[:2])
    a, b = build(), build()
    for T in (a, b):
        T["f"] = np.array([np.nan, 1.0])
        T["o"] = np.array([np.nan, "x"], dtype=object)
    assert a.equals(b, cols=True)


def test_equals_needs_a_loci():
    L = _table()
    with pytest.raises(TypeError):
        L.equals(RECORDS)
    with pytest.raises(TypeError):
        L.equals(L.to_pandas())


def test_equals_length_mismatch_adds_no_names():
    L = _table()
    other = Loci.from_records([("chr9", 1, 5)])
    assert not L.equals(other)
    assert "chr9" not in L.assembly


def test_equals_adds_the_other_names_when_lengths_match():
    L = _table()
    other = Loci.from_records([("chr1", 10, 20, "+"), ("chr1", 30, 40, "-"), ("chrX", 5, 15, ".")])
    assert not L.equals(other)
    assert "chrX" in L.assembly
    assert L.to_records() == RECORDS


def test_equals_naming_style_mismatch_raises():
    L = _table()
    other = Loci.from_records([("1", 10, 20, "+"), ("1", 30, 40, "-"), ("2", 5, 15, ".")])
    with pytest.raises(ValueError, match="rename_chroms"):
        L.equals(other)
    assert L.assembly.names == ["chr1", "chr2"]


# ── Loci.row ─────────────────────────────────────────────────────────────────

def test_row_is_exact():
    L = _unsorted()
    assert [L.row(u) for u in ("chr2:5-15(.)", "chr1:30-40(-)", "chr1:10-20(+)")] == [0, 1, 2]
    with pytest.raises(KeyError):
        L.row("chr1:10-20(-)")


# ── Loci.rename_chroms ───────────────────────────────────────────────────────

def test_rename_chroms_builds_a_new_assembly():
    a = Assembly(["1", "2", "MT"], sizes={"1": 100, "MT": 16}, name="GRCh38")
    L = Loci([0, 2, 1], [1, 2, 3], [5, 6, 7], assembly=a, cols={"v": np.array([1, 2, 3])})
    R = L.rename_chroms({"1": "chr1", "MT": "chrM", "17": "chr17"})     # "17" is not coded: ignored
    assert R.assembly is not a
    assert R.assembly.names == ["chr1", "2", "chrM"]
    assert R.assembly.sizes == {"chr1": 100, "chrM": 16} and R.assembly.name == "GRCh38"
    assert R.chroms.tolist() == ["chr1", "chrM", "2"] and R.starts.tolist() == [1, 2, 3]
    assert R.cols["v"].tolist() == [1, 2, 3]
    assert a.names == ["1", "2", "MT"] and a.sizes == {"1": 100, "MT": 16}       # self.assembly unchanged
    assert L.chroms.tolist() == ["1", "MT", "2"]


def test_rename_chroms_shares_arrays_drops_filename_and_flag():
    L = Loci.from_records([("1", 1, 5), ("2", 1, 5), ("10", 1, 5)]).sort()
    L["v"] = np.array([1, 2, 3])
    L.filename = "x.bed"
    R = L.rename_chroms({"1": "chr1"})
    for a, b in zip(_all_arrays(R), _all_arrays(L)):
        assert np.shares_memory(a, b)
    assert R.cols is not L.cols
    assert R.filename is None
    assert not _flag_shown(R)


def test_rename_chroms_fixes_a_naming_style_error():
    ucsc = Loci.from_records([("chr1", 1, 5), ("chrM", 2, 6)])
    ens = Loci.from_records([("1", 1, 5), ("MT", 2, 6)])
    with pytest.raises(ValueError, match="rename_chroms"):
        ucsc.equals(ens)
    fixed = ens.rename_chroms(ucsc.assembly.match_names(ens.assembly.names)[1])
    assert fixed.chroms.tolist() == ["chr1", "chrM"]
    assert ucsc.equals(fixed)


def test_rename_chroms_errors():
    L = Loci.from_records([("chr1", 1, 5), ("chr2", 1, 5)])
    with pytest.raises(ValueError, match="chr1"):
        L.rename_chroms({"chr1": "x", "chr2": "x"})
    with pytest.raises(ValueError, match="chr2"):
        L.rename_chroms({"chr1": "chr2"})                # onto a name that is kept
    with pytest.raises(TypeError):
        L.rename_chroms({1: "chr1"})
    with pytest.raises(TypeError):
        L.rename_chroms({"chr1": 1})
    assert L.assembly.names == ["chr1", "chr2"]


# ── Loci.to_pandas / to_arrow / to_records / to_numpy ────────────────────────

def _natural():
    """Rows on chr10, chr2, chr1 of an Assembly that also codes an unused chrX."""
    a = Assembly(["chr10", "chrX", "chr2", "chr1"])
    return Loci(np.array([0, 2, 3]), np.array([1, 2, 3]), np.array([5, 6, 7]), np.array([2, 0, 1]),
                assembly=a, cols={"v": np.array([0.5, 1.5, 2.5])})


def test_to_pandas_columns_types_and_categories():
    L = _natural()
    df = L.to_pandas()
    assert isinstance(df, pd.DataFrame) and len(df) == 3
    assert list(df.columns) == ["chrom", "start", "end", "strand", "v"]
    assert isinstance(df["chrom"].dtype, pd.CategoricalDtype)
    assert list(df["chrom"].cat.categories) == ["chr1", "chr2", "chr10"]
    assert df["chrom"].astype(str).tolist() == ["chr10", "chr2", "chr1"]
    assert df["start"].dtype == np.int64 and df["end"].dtype == np.int64
    assert df["start"].tolist() == [1, 2, 3] and df["end"].tolist() == [5, 6, 7]
    assert isinstance(df["strand"].dtype, pd.CategoricalDtype)
    assert list(df["strand"].cat.categories) == [".", "+", "-"]
    assert df["strand"].astype(str).tolist() == ["-", ".", "+"]
    assert df["v"].tolist() == [0.5, 1.5, 2.5]


def test_to_pandas_uid_column_and_copies():
    L = _natural()
    df = L.to_pandas(uid=True)
    assert list(df.columns)[-1] == "uid"
    assert df["uid"].tolist() == ["chr10:1-5(-)", "chr2:2-6(.)", "chr1:3-7(+)"]
    assert "uid" not in L.to_pandas().columns
    df.loc[0, "start"] = 999
    df.loc[0, "v"] = -1.0
    assert L.starts.tolist() == [1, 2, 3] and L.cols["v"].tolist() == [0.5, 1.5, 2.5]


def test_to_arrow_schema_and_values():
    pa = pytest.importorskip("pyarrow")
    L = _natural()
    t = L.to_arrow()
    assert isinstance(t, pa.Table) and t.num_rows == 3
    assert t.column_names == ["chrom", "start", "end", "strand", "v"]
    assert t.schema.field("chrom").type == pa.dictionary(pa.int32(), pa.string())
    assert t.schema.field("start").type == pa.int64() and t.schema.field("end").type == pa.int64()
    assert t.schema.field("strand").type == pa.dictionary(pa.int8(), pa.string())
    chrom = t.column("chrom").combine_chunks()
    assert chrom.dictionary.to_pylist() == ["chr1", "chr2", "chr10"]
    assert chrom.to_pylist() == ["chr10", "chr2", "chr1"]
    assert t.column("strand").to_pylist() == ["-", ".", "+"]
    assert t.column("v").to_pylist() == [0.5, 1.5, 2.5]


def test_to_arrow_shares_start_and_end_buffers():
    pytest.importorskip("pyarrow")
    L = _natural()
    t = L.to_arrow()
    start = t.column("start").chunk(0).to_numpy(zero_copy_only=True)
    end = t.column("end").chunk(0).to_numpy(zero_copy_only=True)
    assert np.shares_memory(start, L.starts) and np.shares_memory(end, L.ends)


def test_to_arrow_turns_missing_objects_into_nulls():
    pytest.importorskip("pyarrow")
    L = Loci.from_records(RECORDS)
    L["o"] = np.array(["a", None, np.nan], dtype=object)
    L["p"] = np.array([pd.NA, "b", "c"], dtype=object)
    t = L.to_arrow()
    assert t.column("o").to_pylist() == ["a", None, None]
    assert t.column("p").to_pylist() == [None, "b", "c"]


def test_to_records():
    L = _natural()
    assert L.to_records() == [("chr10", 1, 5, "-"), ("chr2", 2, 6, "."), ("chr1", 3, 7, "+")]
    assert all(isinstance(r, tuple) and len(r) == 4 for r in L.to_records())


def test_to_numpy_structured_array():
    L = _natural()
    L["n"] = np.array([7, 8, 9], dtype=np.int32)
    a = L.to_numpy()
    assert a.shape == (3,)
    assert a.dtype.names == ("chrom", "start", "end", "strand", "v", "n")
    assert a.dtype["chrom"] == object and a.dtype["strand"] == object
    assert a.dtype["start"] == np.int64 and a.dtype["end"] == np.int64
    assert a.dtype["v"] == np.float64 and a.dtype["n"] == np.int32
    assert a["chrom"].tolist() == ["chr10", "chr2", "chr1"] and a["strand"].tolist() == ["-", ".", "+"]
    assert a["start"].tolist() == [1, 2, 3] and a["n"].tolist() == [7, 8, 9]
    a["start"][0] = 99
    assert L.starts.tolist() == [1, 2, 3]
    b = np.asarray(L)
    assert b.dtype == a.dtype and b["end"].tolist() == [5, 6, 7]


# ── Loci.to_bed ──────────────────────────────────────────────────────────────

def test_to_bed_text_defaults_to_uid_and_zero():
    L = _table()
    assert L.to_bed() == ("chr1\t10\t20\tchr1:10-20(+)\t0\t+\n"
                          "chr1\t30\t40\tchr1:30-40(-)\t0\t-\n"
                          "chr2\t5\t15\tchr2:5-15(.)\t0\t.")


def test_to_bed_name_and_score_columns():
    L = _table()
    assert L.to_bed(name="name", score="n") == ("chr1\t10\t20\ta\t7\t+\n"
                                                "chr1\t30\t40\tb\t8\t-\n"
                                                "chr2\t5\t15\tc\t9\t.")
    with pytest.raises(KeyError):
        L.to_bed(name="nope")
    with pytest.raises(KeyError):
        L.to_bed(score="nope")


def test_to_bed_writes_overwrites_and_reads_back(tmp_path):
    L = _unsorted()
    p = tmp_path / "out.bed"
    p.write_text("old content\n" * 10)
    assert L.to_bed(str(p)) == str(p)
    assert p.read_text() == L.to_bed() + "\n"
    assert Loci.read(str(p), sort=False).equals(L)
    e = tmp_path / "empty.bed"
    Loci().to_bed(str(e))
    assert e.read_text() == ""
    assert Loci().to_bed() == ""


# ── Loci.describe ────────────────────────────────────────────────────────────

def test_describe_rows_and_values():
    a = Assembly(["chr1", "chr2"])
    # chr1 [0,10) and [5,25) merge to 25 bases; chr2 [0,4): 29 bases covered; lengths 10, 20, 4
    L = Loci([0, 0, 1], [0, 5, 0], [10, 25, 4], [1, 1, 2], assembly=a)
    D = L.describe()
    # rows, chromosomes, bases covered, six length rows, one strand row, genome-sorted
    assert isinstance(D, pd.DataFrame) and D.shape == (11, 1)
    assert {"rows", "chromosomes", "bases covered (merged)", "strand + / - / .", "genome-sorted"} <= set(D.index)
    col = D.iloc[:, 0]
    assert col["rows"] == 3
    assert col["chromosomes"] == 2
    assert col["bases covered (merged)"] == 29
    assert bool(col["genome-sorted"]) is True
    assert L.summary().equals(D)
    assert Loci([1, 0], [0, 0], [4, 10], assembly=a).describe().iloc[:, 0]["genome-sorted"] == False  # noqa: E712


# ── Loci container protocol ──────────────────────────────────────────────────

def test_len_bool_and_iteration():
    L = _table()
    assert len(L) == 3 and bool(L) and not bool(Loci())
    views = list(L)
    assert all(isinstance(v, LocusView) for v in views)
    assert [(v.chrom, v.start, v.end, v.strand) for v in views] == RECORDS
    assert [v.row for v in views] == [0, 1, 2]


def test_getitem_int():
    L = _table()
    assert isinstance(L[1], LocusView) and L[1].uid == "chr1:30-40(-)"
    assert L[-1].uid == "chr2:5-15(.)"
    assert L[True].row == 1
    with pytest.raises(IndexError):
        L[3]
    with pytest.raises(IndexError):
        L[-4]


def test_getitem_core_names():
    L = _table()
    assert L["chrom"].tolist() == ["chr1", "chr1", "chr2"]
    assert L["strand"].tolist() == ["+", "-", "."]
    s, e = L["start"], L["end"]
    assert np.shares_memory(s, L.starts) and np.shares_memory(e, L.ends)
    with pytest.raises(ValueError, match="read-only"):
        s[0] = 0
    c = L["chrom"]
    c[0] = "chrZ"                                        # a new array: the table keeps its rows
    assert L["chrom"].tolist() == ["chr1", "chr1", "chr2"]


def test_getitem_column_is_the_tables_own_read_only_array():
    L = _table()
    assert np.shares_memory(L["score"], L.cols["score"])
    with pytest.raises(ValueError, match="read-only"):
        L["score"][1] = 0.0


def test_getitem_uid_string():
    L = _table()
    v = L["chr1:30-40(-)"]
    assert isinstance(v, LocusView) and v.row == 1
    with pytest.raises(KeyError, match="No column or locus"):
        L["chr1:30-40(+)"]
    with pytest.raises(KeyError, match="No column or locus"):
        L["nothing"]


def test_getitem_list_of_uids():
    L = _table()
    for key in (["chr2:5-15(.)", "chr1:10-20(+)"], np.array(["chr2:5-15(.)", "chr1:10-20(+)"])):
        M = L[key]
        assert isinstance(M, Loci) and M.to_records() == [RECORDS[2], RECORDS[0]]
        assert M.cols["score"].tolist() == [3.5, 1.5]
        assert not np.shares_memory(M.starts, L.starts)
    with pytest.raises(KeyError):
        L[["chr1:10-20(+)", "chr9:1-2(.)"]]
    with pytest.raises(ValueError):
        L[["chr1:10-20(+)", "chr1:10-20(+)"]]


def test_getitem_tuple_of_uids_is_not_a_list():
    L = _table()
    # the page says only that L[tuple] goes to take and raises; it names no exception type
    with pytest.raises((TypeError, ValueError, IndexError, KeyError)):
        L[("chr2:5-15(.)", "chr1:10-20(+)")]


def test_getitem_slice_mask_and_int_array():
    L = _table()
    S = L[1:]
    assert S.to_records() == RECORDS[1:] and np.shares_memory(S.starts, L.starts)
    M = L[np.array([True, False, True])]
    assert M.to_records() == [RECORDS[0], RECORDS[2]] and not np.shares_memory(M.starts, L.starts)
    R = L[np.array([2, 1])]
    assert R.to_records() == [RECORDS[2], RECORDS[1]] and not np.shares_memory(R.starts, L.starts)
    with pytest.raises(ValueError):
        L[np.array([1, 1])]


def test_contains():
    L = _table()
    assert "chr1:10-20(+)" in L
    assert "chr1:10-20(-)" not in L
    assert Locus("chr2", 5, 15) in L
    assert Locus("chr2", 5, 15, "+") not in L
    assert L[0] in L


def test_repr_prints_sorted_only_when_the_flag_is_known():
    L = _table()                                         # in genome order, flag not yet computed
    assert repr(L).startswith("Loci(n=3")
    assert "score" in repr(L)
    assert not _flag_shown(L)
    assert L.is_sorted
    assert _flag_shown(L)
    assert not _flag_shown(_unsorted())


# ── LocusView ────────────────────────────────────────────────────────────────

def test_view_reads_its_row():
    L = _table()
    v = L[1]
    assert isinstance(v, Locus) and isinstance(v, LocusView)
    assert (v.chrom, v.start, v.end, v.strand, v.uid, v.row) == ("chr1", 30, 40, "-", "chr1:30-40(-)", 1)
    assert type(v.start) is int and type(v.end) is int
    assert v.score == 2.5 and type(v.score) is float
    assert v.n == 8 and type(v.n) is int
    assert v.name == "b"
    assert v.length == 10 and v.center == 35
    with pytest.raises(AttributeError):
        v.nope


def test_view_reads_the_owner_and_does_not_snapshot():
    L = _table()
    v = L[2]
    L["score"] = np.array([0.0, 0.0, 42.0])
    assert v.score == 42.0
    L["fresh"] = np.array([1, 2, 3])
    assert v.fresh == 3


@pytest.mark.parametrize("attr, value", [("chrom", "chr2"), ("start", 0), ("end", 99), ("strand", "+"),
                                         ("uid", "chr1:0-1(.)"), ("row", 0), ("score", 1.0),
                                         ("brand_new", 1)])
def test_view_refuses_every_write(attr, value):
    L = _table()
    v = L[1]
    with pytest.raises(AttributeError, match=r"slop|resize|Loci\("):
        setattr(v, attr, value)
    with pytest.raises(AttributeError):
        delattr(v, attr)
    assert L.to_records() == RECORDS and L.cols["score"].tolist() == [1.5, 2.5, 3.5]
    assert not hasattr(v, "brand_new")


def test_view_identity_ordering_and_hash():
    L = _table()
    v = L[0]
    plain = Locus("chr1", 10, 20, "+")
    assert v == plain and hash(v) == hash(plain)
    assert {v: 1}[plain] == 1
    assert v < L[1] and L[1] < L[2]                      # sort key: chr1 < chr2, then start
    assert v != Locus("chr1", 10, 20, "-")


def test_view_of_a_slice_reads_the_slice():
    L = _table()
    v = L.tail(2)[0]
    assert v.row == 0 and v.uid == "chr1:30-40(-)"


def test_view_copy_is_a_detached_plain_locus():
    L = _table()
    v = L[1]
    c = v.copy()
    assert type(c) is Locus
    assert (c.chrom, c.start, c.end, c.strand) == ("chr1", 30, 40, "-")
    c.start = 0
    c.chrom = "chr9"
    assert v.start == 30 and L.to_records() == RECORDS
    assert "chr9" not in L.assembly


def test_view_repr_and_no_container_protocol():
    L = _table()
    v = L[1]
    assert repr(v) == "Locus[1](chr1:30-40(-))"
    with pytest.raises(TypeError):
        len(v)
    with pytest.raises(TypeError):
        v[0]
    with pytest.raises(TypeError):
        iter(v)

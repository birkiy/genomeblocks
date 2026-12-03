"""Pairs: BEDPE as a table."""
import numpy as np
import pandas as pd
import polars as pl
import pytest

from genomeblocks import Loci, Pairs


def test_make_and_columns(pairs):
    assert len(pairs) == 4 and pairs.is_cis.tolist() == [True, True, False, True]
    assert pairs.cols["name"].tolist() == ["l1", "l2", "l3", "l4"] and pairs.cols["score"].tolist() == [5, 3, 1, 2]
    assert pairs.anchors.strand[pairs.a].tolist() == ["+", "+", "-", "+"]
    assert pairs.distance.tolist()[2] == np.inf
    assert pairs.columns == ["chrom1", "start1", "end1", "chrom2", "start2", "end2", "name", "score", "strand1", "strand2"]
    assert pairs.shape == (4, 10)


def test_header_lines(tmp_path):
    p = tmp_path / "h.bedpe"
    p.write_text("#c1\ts1\te1\tc2\ts2\te2\nchr1\t100\t200\tchr1\t1000\t1100\nchr1\t300\t400\tchr2\t500\t600\n")
    P = Pairs.make(str(p))
    assert len(P) == 2 and P.cols == {}
    with pytest.raises(ValueError, match="at least 6"):
        (tmp_path / "x.bedpe").write_text("chr1\t1\t2\n")
        Pairs.make(str(tmp_path / "x.bedpe"))


def test_from_frame_round_trips_and_validation(pairs, tmp_path):
    want = pairs.to_pandas()
    for df in (want, pairs.to_polars(), pairs.to_arrow()):
        back = Pairs.from_frame(df)
        assert back.to_pandas().equals(want) and back.cols["score"].tolist() == [5, 3, 1, 2]
    out = pairs.to_bedpe(str(tmp_path / "o.bedpe"))
    assert Pairs.make(out).to_pandas().equals(want)
    pairs.save(str(tmp_path / "p.parquet"))
    back = Pairs.load(str(tmp_path / "p.parquet"))
    assert back.to_pandas().equals(want) and back.anchors.uid.tolist() == pairs.anchors.uid.tolist()
    with pytest.raises(ValueError, match="BEDPE frame"):
        Pairs.from_frame(pd.DataFrame({"a": [1]}))


def test_filters_and_overlaps(pairs, cre):
    assert len(pairs.filter(min_score=3)) == 2
    assert len(pairs.filter(max_distance=5000)) == 2                        # trans (inf) dropped
    m1, m2 = pairs.anchors_overlap(Loci.from_records([("chr1", 900, 1100)]))
    assert m1.tolist() == [True, False, True, False] and not m2.any()
    assert pairs[0][0].uid == "chr1:900-1100(+)" and pairs["score"][0] == 5
    d = pairs.describe()["value"]
    assert len(pairs.head(2)) == 2 and d["trans"] == 1 and d["pairs"] == 4
    assert isinstance(d["pairs"], int) and isinstance(d["cis distance median"], float)    # no float upcast
    assert "<table" in pairs._repr_html_()
    assert pl.DataFrame(pairs).shape == (4, 10)

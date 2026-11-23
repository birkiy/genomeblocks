"""Independent tests of ``genomeblocks.bedpe`` (reference page 09, section
``genomeblocks.bedpe``) and of the forwarders ``Loci.count_pairs`` /
``Loci.count_pairs_2d`` (page 01), written from the pages only.

Expected values come from a brute-force counter written here in plain Python:
an end at position ``p`` on chromosome ``c`` lies in a window when the window is
on ``c`` and ``start <= p < end`` (0-based half-open, positions taken as
written). ``count_pairs``: each end inside a window counts once for that window,
under the other end's chromosome. ``count_pairs_2d``: both orientations of every
pair are counted, so a pair inside one window adds 2 to its diagonal cell.
"""
from __future__ import annotations

import gzip
import warnings

import numpy as np
import pandas as pd
import polars as pl
import pytest
import scipy.sparse

from genomeblocks import Genome, Loci, bedpe

# ── windows ──────────────────────────────────────────────────────────────────
# Table A: rows not in genome order; adjacent windows chr1 [1000,2000) and
# [2000,3000); the same coordinates on two chromosomes (chr1 / chr2 [2000,3000));
# a 1-bp window; a window nothing hits (chr1 [20000,21000): every drawn position
# is below 12100). No window on chr3, which the files hold.
A_RECORDS = [
    ("chr2", 4000, 7000),
    ("chr1", 2000, 3000),
    ("chr1", 20000, 21000),
    ("chr1", 1000, 2000),
    ("chr2", 500, 1500),
    ("chr1", 5000, 6000),
    ("chr2", 10000, 10001),
    ("chr2", 2000, 3000),
]
# Table B: on another Genome whose names come in another order (chr2 before chr1).
B_RECORDS = [
    ("chr1", 1500, 2500),
    ("chr2", 0, 1000),
    ("chr1", 5500, 8000),
    ("chr2", 6000, 9000),
    ("chr1", 30000, 31000),
    ("chr2", 10000, 10001),
]


def table_a(genome=None):
    return Loci.from_records(A_RECORDS, genome=genome)


def table_b():
    return Loci.from_records(B_RECORDS, genome=Genome(names=["chr2", "chr1"]))


# ── pairs ────────────────────────────────────────────────────────────────────
def _draw_pairs():
    """Several hundred pairs drawn with a fixed seed: (read id, chrom1, pos1, strand1, chrom2, pos2, strand2)."""
    rng = np.random.default_rng(20261122)
    chroms = ["chr1", "chr2", "chr3"]
    edges = sorted({p for _, s, e in A_RECORDS + B_RECORDS if s < 12000
                    for p in (s - 1, s, s + 1, e - 1, e, e + 1) if p >= 0})
    ends = []
    for _ in range(480):  # uniform ends, cis and trans
        ends.append((chroms[rng.choice(3, p=[0.45, 0.4, 0.15])], int(rng.integers(0, 12000)),
                     chroms[rng.choice(3, p=[0.45, 0.4, 0.15])], int(rng.integers(0, 12000))))
    for _ in range(140):  # ends on and next to window edges
        ends.append((chroms[rng.integers(0, 3)], int(rng.choice(edges)),
                     chroms[rng.integers(0, 3)], int(rng.choice(edges))))
    ends += [
        ("chr1", 5100, "chr1", 5200),    # both ends in one window
        ("chr2", 10000, "chr2", 10000),  # both ends in the 1-bp window
        ("chr1", 1000, "chr2", 4000),    # trans, both ends on window starts
        ("chr1", 3000, "chr2", 7000),    # both ends on window ends: nowhere
        ("chr1", 2000, "chr1", 2999),    # first base of the second adjacent window, last base of it
    ]
    order = rng.permutation(len(ends))
    strands = rng.choice(["+", "-"], size=(len(ends), 2))
    rows = []
    for k, i in enumerate(order):
        c1, p1, c2, p2 = ends[i]
        rid = "r#5" if k == 5 else f"r{k}"  # a read name holding '#' is read (only leading '#' marks a comment)
        rows.append((rid, c1, p1, str(strands[k, 0]), c2, p2, str(strands[k, 1])))
    return rows


ROWS = _draw_pairs()
PAIRS = [(c1, p1, c2, p2) for _, c1, p1, _, c2, p2, _ in ROWS]
N_PAIRS = len(PAIRS)


def write_allvalidpairs(path, rows=ROWS, opener=open, header=()):
    with opener(path, "wt") as fh:
        for line in header:
            fh.write(line + "\n")
        for rid, c1, p1, s1, c2, p2, s2 in rows:
            fh.write(f"{rid}\t{c1}\t{p1}\t{s1}\t{c2}\t{p2}\t{s2}\t250\tHIC_{c1}_{p1 // 500}\tHIC_{c2}_{p2 // 500}\t42\t42\n")
    return str(path)


PAIRS_HEADER = (
    "## pairs format v1.0",
    "#sorted: none",
    "#shape: whole matrix",
    "#chromsize: chr1 40000",
    "#chromsize: chr2 40000",
    "#chromsize: chr3 40000",
    "#columns: readID chr1 pos1 chr2 pos2 strand1 strand2",
)


def write_pairs(path, rows=ROWS, header=PAIRS_HEADER):
    """4DN / pairtools ``.pairs``: readID chr1 pos1 chr2 pos2 strand1 strand2, header lines first."""
    with open(path, "w") as fh:
        for line in header:
            fh.write(line + "\n")
        for rid, c1, p1, s1, c2, p2, s2 in rows:
            fh.write(f"{rid}\t{c1}\t{p1}\t{c2}\t{p2}\t{s1}\t{s2}\n")
    return str(path)


def write_juicer(path, rows=ROWS):
    """Juicer medium: readname str1 chr1 pos1 frag1 str2 chr2 pos2 frag2 mapq1 mapq2 (strands 0 / 16)."""
    js = {"+": 0, "-": 16}
    with open(path, "w") as fh:
        for rid, c1, p1, s1, c2, p2, s2 in rows:
            fh.write(f"{rid}\t{js[s1]}\t{c1}\t{p1}\t{p1 // 500}\t{js[s2]}\t{c2}\t{p2}\t{p2 // 500}\t40\t40\n")
    return str(path)


def write_custom(path, rows=ROWS):
    """A layout no format names: id pos1 chrom1 mapq pos2 chrom2, read with columns=(2, 1, 5, 4)."""
    with open(path, "w") as fh:
        for rid, c1, p1, s1, c2, p2, s2 in rows:
            fh.write(f"{rid}\t{p1}\t{c1}\t30\t{p2}\t{c2}\n")
    return str(path)


CUSTOM_COLUMNS = (2, 1, 5, 4)


@pytest.fixture(scope="module")
def files(tmp_path_factory):
    d = tmp_path_factory.mktemp("count_pairs")
    return {
        "allvalidpairs": write_allvalidpairs(d / "x.allValidPairs"),
        "gz": write_allvalidpairs(d / "x.allValidPairs.gz", opener=gzip.open,
                                  header=("# HiC-Pro valid pairs", "#another header line")),
        "pairs": write_pairs(d / "x.pairs"),
        "juicer": write_juicer(d / "x.medium.txt"),
        "custom": write_custom(d / "x.custom.txt"),
    }


FORMAT_FILES = [("allvalidpairs", "allvalidpairs"), ("gz", "allvalidpairs"), ("pairs", "pairs"), ("juicer", "juicer")]


# ── brute-force oracle ───────────────────────────────────────────────────────
def windows_of(L):
    return list(zip(L.chroms.tolist(), L.starts.tolist(), L.ends.tolist()))


def hits(windows, chrom, pos):
    return [i for i, (c, s, e) in enumerate(windows) if c == chrom and s <= pos < e]


def oracle_1d(L, pairs=PAIRS):
    """{partner chromosome: counts aligned to the rows of L}, partners with at least one counted end."""
    w = windows_of(L)
    counts = {}
    for c1, p1, c2, p2 in pairs:
        for c, p, other in ((c1, p1, c2), (c2, p2, c1)):
            for i in hits(w, c, p):
                counts.setdefault(other, [0] * len(w))[i] += 1
    return {k: counts[k] for k in sorted(counts)}


def oracle_2d(La, Lb, pairs=PAIRS):
    wa, wb = windows_of(La), windows_of(Lb)
    m = np.zeros((len(wa), len(wb)), dtype=np.int64)
    for c1, p1, c2, p2 in pairs:
        for (x, px), (y, py) in (((c1, p1), (c2, p2)), ((c2, p2), (c1, p1))):
            for i in hits(wa, x, px):
                for j in hits(wb, y, py):
                    m[i, j] += 1
    return m


def test_oracle_data_covers_the_cases():
    """Guards the drawn data: every partner chromosome is counted, edges and the empty window are present."""
    A = table_a()
    exp = oracle_1d(A)
    assert list(exp) == ["chr1", "chr2", "chr3"]
    empty = A_RECORDS.index(("chr1", 20000, 21000))
    assert all(exp[c][empty] == 0 for c in exp)
    assert all(sum(v[i] for v in exp.values()) > 0 for i in range(len(A)) if i != empty)
    pos = {p for _, p, _, _ in PAIRS} | {p for _, _, _, p in PAIRS}
    assert {1000, 2000, 3000, 6000, 7000, 10000, 10001} <= pos
    assert any(c1 != c2 for c1, _, c2, _ in PAIRS) and any(c1 == c2 for c1, _, c2, _ in PAIRS)


def check_count_frame(df, L, expected):
    """`df` against `expected` ({column: values}) for the rows of L, in the page's column order."""
    assert isinstance(df, pd.DataFrame)
    assert list(df.columns) == ["chrom", "start", "end", "uid", *expected]
    assert len(df) == len(L)
    assert df["chrom"].astype(str).tolist() == L.chroms.astype(str).tolist()
    np.testing.assert_array_equal(df["start"].to_numpy(), L.starts)
    np.testing.assert_array_equal(df["end"].to_numpy(), L.ends)
    assert df["uid"].astype(str).tolist() == L.uid.astype(str).tolist()
    for col, values in expected.items():
        np.testing.assert_array_equal(df[col].to_numpy(), np.asarray(values), err_msg=col)


# ── a hand-worked case (checks the reading of the rule, independently of the oracle) ──
def test_count_pairs_and_2d_hand_case(tmp_path):
    # W0 = chr1:[0,200), W1 = chr1:[250,400), W2 = chr2:[100,300)
    L = Loci.from_records([("chr1", 0, 200), ("chr1", 250, 400), ("chr2", 100, 300)])
    rows = [
        ("a", "chr1", 100, "+", "chr1", 300, "-"),  # W0 <-chr1, W1 <-chr1
        ("b", "chr1", 150, "+", "chr1", 199, "+"),  # both ends in W0: W0 gets chr1 twice
        ("c", "chr1", 200, "+", "chr2", 100, "-"),  # 200 is W0's end (outside); 100 is W2's start (inside)
        ("d", "chr1", 250, "-", "chr2", 299, "+"),  # W1 <-chr2, W2 <-chr1
        ("e", "chr2", 300, "+", "chr2", 50, "+"),   # 300 is W2's end, 50 before W2: nowhere
    ]
    path = write_pairs(tmp_path / "hand.pairs", rows=rows)
    df = bedpe.count_pairs(L, path, verbose=False)
    check_count_frame(df, L, {"chr1": [3, 1, 2], "chr2": [0, 1, 0]})
    M = bedpe.count_pairs_2d(L, path, verbose=False)
    np.testing.assert_array_equal(M.toarray(), [[2, 1, 0], [1, 0, 1], [0, 1, 0]])


# ── count_pairs ──────────────────────────────────────────────────────────────
def test_count_pairs_matches_brute_force(files):
    """Per-chromosome columns: names sorted, int64, aligned to the rows (not genome order); no warning."""
    A = table_a()
    with warnings.catch_warnings():
        warnings.simplefilter("error", UserWarning)
        df = bedpe.count_pairs(A, files["allvalidpairs"], verbose=False)
    expected = oracle_1d(A)
    check_count_frame(df, A, expected)
    for col in expected:
        assert df[col].dtype == np.int64


def test_count_pairs_other_genome_order(files):
    """A table whose Genome codes chr2 before chr1: columns still sorted by name, rows in table order."""
    B = table_b()
    df = bedpe.count_pairs(B, files["pairs"], verbose=False)
    check_count_frame(df, B, oracle_1d(B))


@pytest.mark.parametrize("target", ["chr1", "chr2", "chr3"])
def test_count_pairs_target_chrom_is_that_column(files, target):
    A = table_a()
    full = oracle_1d(A)
    df = bedpe.count_pairs(A, files["allvalidpairs"], target_chrom=target, verbose=False)
    check_count_frame(df, A, {"count": full[target]})


def test_count_pairs_target_chrom_without_contacts(files):
    """A partner chromosome with no pair: the rule leaves nothing to count."""
    A = table_a()
    df = bedpe.count_pairs(A, files["allvalidpairs"], target_chrom="chr7", verbose=False)
    check_count_frame(df, A, {"count": [0] * len(A)})


@pytest.mark.parametrize("chunksize", [1, 37, N_PAIRS - 1])
def test_count_pairs_chunksize_gives_one_batch_result(files, chunksize):
    A = table_a()
    df = bedpe.count_pairs(A, files["pairs"], chunksize=chunksize, verbose=False)
    check_count_frame(df, A, oracle_1d(A))
    one = bedpe.count_pairs(A, files["pairs"], chunksize=10 * N_PAIRS, verbose=False)
    pd.testing.assert_frame_equal(df, one)


@pytest.mark.parametrize("key,fmt", FORMAT_FILES)
def test_count_pairs_formats_auto_and_explicit(files, key, fmt):
    """Every format the page lists, gzip and header lines included, sniffed and named explicitly."""
    A = table_a()
    expected = oracle_1d(A)
    check_count_frame(bedpe.count_pairs(A, files[key], verbose=False), A, expected)
    check_count_frame(bedpe.count_pairs(A, files[key], format=fmt, verbose=False), A, expected)


def test_count_pairs_explicit_columns_override_format(files):
    A = table_a()
    expected = oracle_1d(A)
    check_count_frame(bedpe.count_pairs(A, files["custom"], columns=CUSTOM_COLUMNS, verbose=False), A, expected)
    check_count_frame(bedpe.count_pairs(A, files["custom"], columns=CUSTOM_COLUMNS, format="juicer",
                                        verbose=False), A, expected)
    # the column layout of a named format, given as columns, reads that format
    check_count_frame(bedpe.count_pairs(A, files["juicer"], columns=bedpe.PAIRS_FORMAT_COLUMNS["juicer"],
                                        format="pairs", verbose=False), A, expected)


def test_pairs_format_columns_constant():
    assert bedpe.PAIRS_FORMAT_COLUMNS == {"allvalidpairs": (1, 2, 4, 5), "pairs": (1, 2, 3, 4), "juicer": (2, 3, 6, 7)}


def test_count_pairs_progress_callable(files):
    """progress(done, total): pairs read so far, total None; the last call has every pair."""
    A = table_a()
    calls = []
    df = bedpe.count_pairs(A, files["pairs"], chunksize=100, verbose=False, progress=lambda d, t: calls.append((d, t)))
    check_count_frame(df, A, oracle_1d(A))
    assert calls
    assert all(t is None for _, t in calls)
    done = [d for d, _ in calls]
    assert done == sorted(done)
    assert done[-1] == N_PAIRS


def test_count_pairs_verbose_prints_one_line(files, capsys):
    A = table_a()
    bedpe.count_pairs(A, files["pairs"], chunksize=50)  # verbose=True is the default
    out = capsys.readouterr().out
    lines = [ln for ln in out.replace("\r", "\n").splitlines() if ln.strip()]
    assert len(lines) == 1
    assert str(N_PAIRS) in lines[0]


def test_count_pairs_quiet(files, capsys):
    bedpe.count_pairs(table_a(), files["pairs"], chunksize=50, verbose=False)
    captured = capsys.readouterr()
    assert captured.out == ""
    assert captured.err == ""


OVERLAPPING = [
    ("chr1", 1000, 2000),
    ("chr2", 500, 1500),
    ("chr1", 5000, 6000),
    ("chr2", 1400, 3000),  # overlaps chr2 [500,1500), two rows apart
]


def test_count_pairs_overlapping_windows_raise_before_reading(tmp_path):
    L = Loci.from_records(OVERLAPPING)
    with pytest.raises(ValueError, match="merge"):
        bedpe.count_pairs(L, str(tmp_path / "missing.pairs"), verbose=False)
    with pytest.raises(ValueError, match="merge"):
        L.count_pairs(str(tmp_path / "missing.pairs"), verbose=False)


def test_count_pairs_nested_window_raises(tmp_path):
    L = Loci.from_records([("chr1", 0, 10000), ("chr1", 20000, 30000), ("chr1", 100, 200)])
    with pytest.raises(ValueError, match="merge"):
        bedpe.count_pairs(L, str(tmp_path / "missing.pairs"), verbose=False)


def test_count_pairs_rejects_non_loci(files):
    frame = pd.DataFrame({"chrom": ["chr1", "chr2"], "start": [1000, 500], "end": [2000, 1500]})
    with pytest.raises(TypeError, match="Loci"):
        bedpe.count_pairs(frame, files["pairs"], verbose=False)
    with pytest.raises(TypeError, match="Loci"):
        bedpe.count_pairs([("chr1", 1000, 2000)], files["pairs"], verbose=False)


def test_count_pairs_naming_style_mismatch_raises(files):
    L = Loci.from_records([("1", 1000, 2000), ("2", 500, 1500)])
    with pytest.raises(ValueError, match="rename_chroms"):
        bedpe.count_pairs(L, files["allvalidpairs"], verbose=False)


def test_count_pairs_names_the_file_lacks_warn_once(files):
    """Two rows on chr9, which the file lacks: one UserWarning with the count; those rows count 0."""
    L = Loci.from_records(A_RECORDS + [("chr9", 0, 100), ("chr9", 200, 300)])
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        df = bedpe.count_pairs(L, files["allvalidpairs"], verbose=False)
    user = [w for w in caught if issubclass(w.category, UserWarning)]
    assert len(user) == 1
    assert "2" in str(user[0].message)
    check_count_frame(df, L, oracle_1d(L))


def test_count_pairs_read_errors_propagate(tmp_path):
    rows = list(ROWS[:3])
    path = tmp_path / "bad.pairs"
    write_pairs(path, rows=rows)
    text = path.read_text().replace(f"\t{rows[1][2]}\t", "\t12a\t", 1)
    path.write_text(text)
    with pytest.raises(ValueError):
        bedpe.count_pairs(table_a(), str(path), verbose=False)


def test_loci_count_pairs_forwarder(files):
    A = table_a()
    check_count_frame(A.count_pairs(files["juicer"], verbose=False), A, oracle_1d(A))
    full = oracle_1d(A)
    check_count_frame(A.count_pairs(files["juicer"], target_chrom="chr2", chunksize=64, verbose=False), A,
                      {"count": full["chr2"]})


# ── count_pairs_2d ───────────────────────────────────────────────────────────
def check_matrix(M, expected):
    assert scipy.sparse.issparse(M) and M.format == "csr"
    assert M.dtype == np.int64
    assert M.shape == expected.shape
    np.testing.assert_array_equal(M.toarray(), expected)


def test_count_pairs_2d_symmetric_matches_brute_force(files):
    """loci_b=None: both orientations, a pair inside one window adds 2 to the diagonal."""
    A = table_a()
    expected = oracle_2d(A, A)
    M = bedpe.count_pairs_2d(A, files["allvalidpairs"], verbose=False)
    check_matrix(M, expected)
    assert (M.toarray() == M.toarray().T).all()
    one_window = A_RECORDS.index(("chr2", 10000, 10001))
    assert expected[one_window, one_window] >= 2  # the 1-bp window holds both ends of a pair
    check_matrix(bedpe.count_pairs_2d(A, files["allvalidpairs"], loci_b=A, verbose=False), expected)


def test_count_pairs_2d_other_table_on_other_genome(files):
    A, B = table_a(), table_b()
    M = bedpe.count_pairs_2d(A, files["pairs"], loci_b=B, verbose=False)
    check_matrix(M, oracle_2d(A, B))
    MT = bedpe.count_pairs_2d(B, files["pairs"], loci_b=A, verbose=False)
    check_matrix(MT, oracle_2d(A, B).T)


def test_count_pairs_2d_adds_loci_b_names_to_loci_a_genome(files):
    A = table_a()
    B3 = Loci.from_records(B_RECORDS + [("chr3", 0, 6000)], genome=Genome(names=["chr3", "chr2", "chr1"]))
    assert "chr3" not in A.genome
    M = bedpe.count_pairs_2d(A, files["pairs"], loci_b=B3, verbose=False)
    check_matrix(M, oracle_2d(A, B3))
    assert "chr3" in A.genome


@pytest.mark.parametrize("chunksize", [1, 37])
def test_count_pairs_2d_chunksize(files, chunksize):
    A, B = table_a(), table_b()
    check_matrix(bedpe.count_pairs_2d(A, files["juicer"], loci_b=B, chunksize=chunksize, verbose=False),
                 oracle_2d(A, B))


@pytest.mark.parametrize("key,fmt", FORMAT_FILES)
def test_count_pairs_2d_formats(files, key, fmt):
    A = table_a()
    expected = oracle_2d(A, A)
    check_matrix(bedpe.count_pairs_2d(A, files[key], verbose=False), expected)
    check_matrix(bedpe.count_pairs_2d(A, files[key], format=fmt, verbose=False), expected)


def test_count_pairs_2d_explicit_columns(files):
    A, B = table_a(), table_b()
    check_matrix(bedpe.count_pairs_2d(A, files["custom"], loci_b=B, columns=CUSTOM_COLUMNS, format="pairs",
                                      verbose=False), oracle_2d(A, B))


def test_count_pairs_2d_progress_and_verbose(files, capsys):
    A = table_a()
    calls = []
    bedpe.count_pairs_2d(A, files["pairs"], chunksize=100, verbose=False, progress=lambda d, t: calls.append((d, t)))
    assert calls and all(t is None for _, t in calls)
    done = [d for d, _ in calls]
    assert done == sorted(done) and done[-1] == N_PAIRS
    assert capsys.readouterr().out == ""
    bedpe.count_pairs_2d(A, files["pairs"], chunksize=50)  # verbose=True is the default
    lines = [ln for ln in capsys.readouterr().out.replace("\r", "\n").splitlines() if ln.strip()]
    assert len(lines) == 1
    assert str(N_PAIRS) in lines[0]


def test_count_pairs_2d_overlapping_windows_raise_before_reading(tmp_path):
    bad = Loci.from_records(OVERLAPPING)
    missing = str(tmp_path / "missing.pairs")
    with pytest.raises(ValueError, match="merge"):
        bedpe.count_pairs_2d(bad, missing, verbose=False)
    with pytest.raises(ValueError, match="merge"):
        bedpe.count_pairs_2d(table_a(), missing, loci_b=bad, verbose=False)
    with pytest.raises(ValueError, match="merge"):
        table_a().count_pairs_2d(missing, loci_b=bad, verbose=False)


def test_count_pairs_2d_rejects_non_loci(files):
    frame = pd.DataFrame({"chrom": ["chr1", "chr2"], "start": [1000, 500], "end": [2000, 1500]})
    with pytest.raises(TypeError, match="Loci"):
        bedpe.count_pairs_2d(frame, files["pairs"], verbose=False)
    with pytest.raises(TypeError, match="Loci"):
        bedpe.count_pairs_2d(table_a(), files["pairs"], loci_b=frame, verbose=False)
    with pytest.raises(TypeError, match="Loci"):
        table_a().count_pairs_2d(files["pairs"], loci_b=[("chr1", 1000, 2000)], verbose=False)


def test_count_pairs_2d_naming_style_mismatch_raises(files):
    ens = Loci.from_records([("1", 1000, 2000), ("2", 500, 1500)])
    with pytest.raises(ValueError, match="rename_chroms"):
        bedpe.count_pairs_2d(ens, files["pairs"], verbose=False)
    A = table_a()
    with pytest.raises(ValueError, match="rename_chroms"):
        bedpe.count_pairs_2d(A, files["pairs"], loci_b=ens, verbose=False)
    assert "1" not in A.genome and "2" not in A.genome  # the style check raises before any name is added


def test_loci_count_pairs_2d_forwarder(files):
    A, B = table_a(), table_b()
    check_matrix(A.count_pairs_2d(files["gz"], verbose=False), oracle_2d(A, A))
    check_matrix(A.count_pairs_2d(files["gz"], loci_b=B, chunksize=64, verbose=False), oracle_2d(A, B))


# ── read_pairs_chunks ────────────────────────────────────────────────────────
def read_all(path, **kw):
    batches = list(bedpe.read_pairs_chunks(path, **kw))
    for b in batches:
        assert isinstance(b, pl.DataFrame)
        assert b.columns == ["chrom1", "pos1", "chrom2", "pos2"]
        assert b.dtypes == [pl.String, pl.Int64, pl.String, pl.Int64]
    return batches


def rows_of(batches):
    return [tuple(r) for b in batches for r in b.iter_rows()]


@pytest.mark.parametrize("key,fmt", FORMAT_FILES)
def test_read_pairs_chunks_formats(files, key, fmt):
    """Header lines skipped (the read name 'r#5' is kept), sniffed and explicit formats give the file's rows."""
    for kw in ({}, {"format": fmt}):
        batches = read_all(files[key], **kw)
        assert rows_of(batches) == PAIRS


@pytest.mark.parametrize("chunksize", [1, 50, N_PAIRS - 1])
def test_read_pairs_chunks_batches(files, chunksize):
    batches = read_all(files["pairs"], chunksize=chunksize)
    assert len(batches) > 1
    assert all(0 < b.height <= chunksize for b in batches)
    assert rows_of(batches) == PAIRS


def test_read_pairs_chunks_columns_override_format(files):
    assert rows_of(read_all(files["custom"], columns=CUSTOM_COLUMNS)) == PAIRS
    assert rows_of(read_all(files["custom"], columns=CUSTOM_COLUMNS, format="allvalidpairs")) == PAIRS


def test_read_pairs_chunks_unknown_format(files):
    with pytest.raises(ValueError):
        list(bedpe.read_pairs_chunks(files["pairs"], format="hicpro"))


def test_read_pairs_chunks_no_data_line(tmp_path):
    path = write_pairs(tmp_path / "empty.pairs", rows=[])
    with pytest.raises(ValueError):
        list(bedpe.read_pairs_chunks(path))


def test_read_pairs_chunks_non_integer_position(tmp_path):
    path = tmp_path / "bad.allValidPairs"
    path.write_text("r1\tchr1\t100\t+\tchr2\t200\t-\n"
                    "r2\tchr1\t1.5e3\t+\tchr2\t300\t-\n")
    with pytest.raises(ValueError):
        list(bedpe.read_pairs_chunks(str(path), format="allvalidpairs"))


def test_read_pairs_chunks_row_wider_than_first(tmp_path):
    path = tmp_path / "wide.pairs"
    path.write_text("r1\tchr1\t100\tchr2\t200\t+\t-\n"
                    "r2\tchr1\t150\tchr2\t250\t+\t-\textra1\textra2\n")
    with pytest.raises(ValueError):
        list(bedpe.read_pairs_chunks(str(path), format="pairs"))


# ── pair_2d_block ────────────────────────────────────────────────────────────
@pytest.mark.parametrize("ca,cb", [("chr1", "chr1"), ("chr1", "chr2"), ("chr2", "chr1"), ("chr2", "chr2")])
def test_pair_2d_block_against_oracle(files, ca, cb):
    A, B = table_a(), table_b()
    M = bedpe.count_pairs_2d(A, files["pairs"], loci_b=B, verbose=False)
    full = oracle_2d(A, B)
    block, ra, rb = bedpe.pair_2d_block(M, A, B, ca, cb)
    assert isinstance(block, np.ndarray) and block.dtype == np.int64
    assert isinstance(ra, Loci) and isinstance(rb, Loci)
    assert sorted(ra.uid.tolist()) == sorted(u for u, c in zip(A.uid.tolist(), A.chroms.tolist()) if c == ca)
    assert sorted(rb.uid.tolist()) == sorted(u for u, c in zip(B.uid.tolist(), B.chroms.tolist()) if c == cb)
    assert block.shape == (len(ra), len(rb))
    ia = [A.uids[u] for u in ra.uid.tolist()]
    ib = [B.uids[u] for u in rb.uid.tolist()]
    np.testing.assert_array_equal(block, full[np.ix_(ia, ib)])
    block[...] = -1  # a new array: writing it leaves the matrix alone
    check_matrix(M, full)


def test_pair_2d_block_symmetric(files):
    A = table_a()
    M = bedpe.count_pairs_2d(A, files["allvalidpairs"], verbose=False)
    full = oracle_2d(A, A)
    block, ra, rb = bedpe.pair_2d_block(M, A, A, "chr2", "chr1")
    ia = [A.uids[u] for u in ra.uid.tolist()]
    ib = [A.uids[u] for u in rb.uid.tolist()]
    assert sorted(ia) == [i for i, r in enumerate(A_RECORDS) if r[0] == "chr2"]
    assert sorted(ib) == [i for i, r in enumerate(A_RECORDS) if r[0] == "chr1"]
    np.testing.assert_array_equal(block, full[np.ix_(ia, ib)])


def test_pair_2d_block_chromosome_without_window_is_empty(files):
    A = table_a(genome=Genome(names=["chr1", "chr2", "chr3"]))
    M = bedpe.count_pairs_2d(A, files["pairs"], verbose=False)
    n1 = sum(r[0] == "chr1" for r in A_RECORDS)
    block, ra, rb = bedpe.pair_2d_block(M, A, A, "chr3", "chr1")
    assert block.shape == (0, n1) and block.dtype == np.int64
    assert len(ra) == 0 and len(rb) == n1


def test_pair_2d_block_errors(files):
    A, B = table_a(), table_b()
    M = bedpe.count_pairs_2d(A, files["pairs"], loci_b=B, verbose=False)
    with pytest.raises(ValueError):
        bedpe.pair_2d_block(M, A, B, "chrZ", "chr1")
    with pytest.raises(ValueError):
        bedpe.pair_2d_block(M, A, B, "chr1", "chrZ")
    with pytest.raises(ValueError):
        bedpe.pair_2d_block(M, A, A, "chr1", "chr1")  # M is len(A) x len(B)
    with pytest.raises(ValueError):
        bedpe.pair_2d_block(M[:, :-1], A, B, "chr1", "chr1")


# ── pair_2d_to_frame ─────────────────────────────────────────────────────────
def expected_frame(M, La, Lb):
    coo = M.tocoo()
    keep = coo.data != 0
    i, j, v = coo.row[keep], coo.col[keep], coo.data[keep]
    return {
        "chrom1": La.chroms[i].astype(str).tolist(), "start1": La.starts[i].tolist(), "end1": La.ends[i].tolist(),
        "chrom2": Lb.chroms[j].astype(str).tolist(), "start2": Lb.starts[j].tolist(), "end2": Lb.ends[j].tolist(),
        "count": v.tolist(),
    }


def check_long_frame(df, M, La, Lb, full):
    assert isinstance(df, pd.DataFrame)
    assert list(df.columns) == ["chrom1", "start1", "end1", "chrom2", "start2", "end2", "count"]
    exp = expected_frame(M, La, Lb)
    for col, values in exp.items():
        got = df[col].astype(str).tolist() if col.startswith("chrom") else df[col].tolist()
        assert got == values, col
    # the same cells as the brute force, by interval
    wa, wb = windows_of(La), windows_of(Lb)
    cells = {(wa[i], wb[j]): int(full[i, j]) for i, j in zip(*np.nonzero(full))}
    got = {((r.chrom1, r.start1, r.end1), (r.chrom2, r.start2, r.end2)): int(r.count) for r in df.itertuples()}
    assert got == cells


def test_pair_2d_to_frame_two_tables(files):
    A, B = table_a(), table_b()
    M = bedpe.count_pairs_2d(A, files["pairs"], loci_b=B, verbose=False)
    check_long_frame(bedpe.pair_2d_to_frame(M, A, B), M, A, B, oracle_2d(A, B))


def test_pair_2d_to_frame_symmetric(files):
    A = table_a()
    M = bedpe.count_pairs_2d(A, files["juicer"], verbose=False)
    check_long_frame(bedpe.pair_2d_to_frame(M, A, A), M, A, A, oracle_2d(A, A))


def test_pair_2d_to_frame_shape_mismatch(files):
    A, B = table_a(), table_b()
    M = bedpe.count_pairs_2d(A, files["pairs"], loci_b=B, verbose=False)
    with pytest.raises(ValueError):
        bedpe.pair_2d_to_frame(M, A, A)
    with pytest.raises(ValueError):
        bedpe.pair_2d_to_frame(M, B, B)

"""Independent tests of the motif engine objects, written from the specification.

Sources: ``reference/06-backend-objects.md`` (``Library``, ``Block``) and
``reference/10-functions-motifs.md`` (``backends.motifs.load_motifs``,
``backends.motifs.threshold_from_pvalue``). Oracles are brute force: hand
counts, the log-odds formula in float64, lightmotif's own scoring matrix (the
reference the page names for bit-exact log-odds), window-by-window scoring in
Python and enumeration of all ``4**W`` sequences for p-value cutoffs.
"""
from __future__ import annotations

import gzip
import itertools
import math
import re
import warnings

import numpy as np
import pandas as pd
import pytest

from genomeblocks.backends.motifs import Block, Library, load_motifs, threshold_from_pvalue

BASES = "ACGT"
IDX = {b: k for k, b in enumerate(BASES)}


# ── helpers ─────────────────────────────────────────────────────────────────

def user_warnings(fn, *args, **kw):
    """Call ``fn`` and return (result, list of UserWarning messages)."""
    with warnings.catch_warnings(record=True) as rec:
        warnings.simplefilter("always")
        out = fn(*args, **kw)
    return out, [str(w.message) for w in rec if issubclass(w.category, UserWarning)]


def lm_logodds(counts, pseudocount=0.1):
    """lightmotif's scoring matrix for integer ``counts`` (W, 4), as (W, 4) A C G T float64.

    lightmotif stores rows in A C T G N order; the reference the page names
    for "float32-exact and match lightmotif bit for bit".
    """
    import lightmotif
    c = np.asarray(counts)
    cm = lightmotif.CountMatrix({b: [int(v) for v in c[:, k]] for k, b in enumerate(BASES)})
    sm = cm.normalize(pseudocount).log_odds()
    return np.array([[r[0], r[1], r[3], r[2]] for r in sm], dtype=np.float64)


def formula_logodds(counts, p):
    """``log2((count + p) / (total + 4p) / 0.25)`` in float64, row-wise."""
    c = np.asarray(counts, np.float64)
    return np.log2((c + p) / (c.sum(axis=1, keepdims=True) + 4 * p) / 0.25)


def onehot(word, n=10):
    m = np.zeros((len(word), 4))
    for j, b in enumerate(word):
        m[j, IDX[b]] = n
    return m


def score(lo, word):
    return float(sum(lo[j, IDX[b]] for j, b in enumerate(word)))


def brute_hits(seqs, lo, thr, both=False):
    """Sorted (row, pos, strand) of every placement inside one kept window scoring >= thr."""
    W = len(lo)
    rc = lo[::-1, ::-1]                                 # reverse complement: reversed rows, A<->T, C<->G
    out = []
    for r, s in enumerate(seqs):
        s = s.upper()
        if not s or set(s) - set("ACGTN"):
            continue
        for p in range(len(s) - W + 1):
            w = s[p:p + W]
            if "N" in w:
                continue
            if score(lo, w) >= thr:
                out.append((r, p, 0))
            if both and score(rc, w) >= thr:
                out.append((r, p, 1))
    return sorted(out)


def safe_threshold(seqs, lo, q, both=True):
    """A threshold near quantile ``q`` of all window scores, at least 1e-3 away from every score
    (lightmotif sums in float32; the brute force sums in float64)."""
    W = len(lo)
    rc = lo[::-1, ::-1]
    sc = []
    for s in seqs:
        s = s.upper()
        if not s or set(s) - set("ACGTN"):
            continue
        for p in range(len(s) - W + 1):
            w = s[p:p + W]
            if "N" not in w:
                sc.append(score(lo, w))
                if both:
                    sc.append(score(rc, w))
    u = np.unique(sc)
    k = int(q * (len(u) - 1))
    while u[k + 1] - u[k] < 2e-3:
        k += 1
    return float((u[k] + u[k + 1]) / 2)


def sorted_hits(h):
    rows, pos, strand = h
    return sorted(zip(rows.tolist(), pos.tolist(), strand.tolist()))


def tail_bracket(units, pvalue):
    """Enumerate all 4**W sequences of an integer-unit score matrix.

    Returns (v_prev, v_m): v_m is the smallest attained score with
    P(S >= v_m) <= pvalue and v_prev the attained score just below it
    (-inf when none); (None, None) when even the maximum is too common.
    """
    units = np.asarray(units, np.int64)
    W = len(units)
    sums = np.array([sum(units[j, b] for j, b in enumerate(seq))
                     for seq in itertools.product(range(4), repeat=W)], np.int64)
    vals, cnt = np.unique(sums, return_counts=True)
    tail = np.cumsum(cnt[::-1])[::-1]                   # number of sequences with S >= vals[i]
    ok = np.nonzero(tail / 4 ** W <= pvalue)[0]         # exact: denominators are powers of 2
    if len(ok) == 0:
        return None, None
    m = ok[0]
    return (vals[m - 1] if m > 0 else -np.inf), vals[m]


@pytest.fixture
def lib3():
    """Three motifs of widths 3, 4 and 6."""
    counts = [
        np.array([[10, 0, 0, 0], [0, 10, 0, 0], [0, 0, 10, 0]], float),          # ACG
        np.array([[5, 5, 0, 0], [0, 3, 3, 0], [0, 0, 2, 2], [0, 0, 0, 9]], float),  # ties -> ACGT
        np.array([[1, 2, 3, 4], [4, 3, 2, 1], [0, 0, 7, 1], [2, 2, 2, 2], [9, 0, 0, 1], [0, 1, 0, 6]], float),
    ]
    return Library(["M1", "M2", "M3"], counts, ["TFA", "TFB", ""])


# ── Library.__init__ ───────────────────────────────────────────────────────

def test_init_stores_readonly_float64_and_copies_writable_input():
    a = np.array([[1.0, 2, 3, 4], [4, 3, 2, 1]])
    b = np.array([[1, 0, 0, 0]], np.int64)
    c = [[0, 1, 0, 0], [0, 0, 1, 0]]
    lib = Library(["a", "b", "c"], [a, b, c])
    for m in lib.counts:
        assert isinstance(m, np.ndarray) and m.dtype == np.float64
        assert not m.flags.writeable
    assert not np.shares_memory(lib.counts[0], a)       # a writable float64 array is copied
    a[0, 0] = 99.0                                      # the caller's array stays writable ...
    assert lib.counts[0][0, 0] == 1.0                   # ... and its edits do not reach the library
    np.testing.assert_array_equal(lib.counts[1], [[1, 0, 0, 0]])
    np.testing.assert_array_equal(lib.counts[2], [[0, 1, 0, 0], [0, 0, 1, 0]])
    with pytest.raises(ValueError):
        lib.counts[0][0, 0] = 5.0


def test_init_shares_readonly_float64_input():
    a = np.array([[1.0, 2, 3, 4]])
    a.flags.writeable = False
    lib = Library(["a"], [a])
    assert lib.counts[0] is a


def test_init_defaults_and_list_copies():
    names = ["a", "b"]
    descs = ["x", "y"]
    lib = Library(names, [np.ones((2, 4)), np.ones((3, 4))], descs)
    names.append("c")
    descs[0] = "changed"
    assert lib.names == ["a", "b"] and lib.descriptions == ["x", "y"]
    assert lib.pseudocount == 0.1
    lib2 = Library(["a", "b"], [np.ones((2, 4)), np.ones((3, 4))])
    assert lib2.descriptions == ["", ""]
    assert Library(["a"], [np.ones((1, 4))], pseudocount=0.5).pseudocount == 0.5


@pytest.mark.parametrize("names, counts, descs", [
    (["a", "b"], [np.ones((2, 4))], None),                                  # names vs counts
    (["a"], [np.ones((2, 4)), np.ones((2, 4))], None),                      # counts vs names
    (["a", "b"], [np.ones((2, 4)), np.ones((2, 4))], ["only one"]),         # descriptions
])
def test_init_unequal_lengths_raise(names, counts, descs):
    with pytest.raises(ValueError):
        Library(names, counts, descs)


@pytest.mark.parametrize("bad", [np.ones(4), np.ones((3, 3)), np.ones((4, 5)), np.ones((2, 4, 1))])
def test_init_matrix_not_w_by_4_raises(bad):
    with pytest.raises(ValueError):
        Library(["ok", "bad"], [np.ones((2, 4)), bad])


def test_state_properties(lib3):
    w = lib3.widths
    assert w.dtype == np.int64 and w.tolist() == [3, 4, 6]
    assert lib3.columns == ["name", "description", "width", "consensus"]
    assert lib3.shape == (3, 4)
    lib3.counts = lib3.counts[:2]                       # widths are recomputed on each access
    lib3.names = lib3.names[:2]
    lib3.descriptions = lib3.descriptions[:2]
    assert lib3.widths.tolist() == [3, 4]


# ── Container protocol ──────────────────────────────────────────────────────

def test_container_len_iter_contains(lib3):
    assert len(lib3) == 3
    assert list(lib3) == ["M1", "M2", "M3"]
    assert "M2" in lib3
    assert "m2" not in lib3                             # membership is exact-name
    assert "TFA" not in lib3                            # descriptions are not names


def test_getitem_positional_returns_held_readonly_array(lib3):
    assert lib3[0] is lib3.counts[0]
    assert lib3[-1] is lib3.counts[2]
    assert lib3[np.int64(1)] is lib3.counts[1]
    with pytest.raises(ValueError):
        lib3[0][0, 0] = 1.0
    with pytest.raises(IndexError):
        lib3[3]
    with pytest.raises(IndexError):
        lib3[-4]


def test_getitem_by_name():
    m = [np.ones((2, 4)) * k for k in range(1, 5)]
    lib = Library(["AB", "ABC", "AB", "Q"], m, ["", "ctcf", "", "MAX::MYC"])
    assert lib["AB"] is lib.counts[0]                   # exact name wins over substrings, first of duplicates
    assert lib["abc"] is lib.counts[1]                  # one case-insensitive substring match (name)
    assert lib["myc"] is lib.counts[3]                  # one case-insensitive substring match (description)
    with pytest.raises(KeyError):
        lib["a"]                                        # several substring matches
    with pytest.raises(KeyError):
        lib["zzz"]                                      # none
    with pytest.raises(TypeError):
        lib[0:2]
    with pytest.raises(TypeError):
        lib[[0, 1]]


# ── consensus / logodds / pfm ───────────────────────────────────────────────

def test_consensus_argmax_ties_go_to_acgt_order(lib3):
    assert lib3.consensus(0) == "ACG"
    lib = Library(["t"], [np.array([[5, 5, 0, 0], [0, 3, 3, 0], [0, 0, 2, 2], [1, 1, 1, 1], [0, 0, 0, 9]], float)])
    c = lib.consensus(0)
    assert isinstance(c, str) and c == "ACGAT"


@pytest.mark.parametrize("pseudocount", [0.1, 0.5])
def test_logodds_matches_lightmotif_bit_for_bit(pseudocount):
    counts = np.array([[37, 1, 0, 12], [3, 3, 3, 41], [0, 0, 0, 0], [10, 20, 30, 40], [7, 0, 50, 1]])
    lib = Library(["m"], [counts.astype(float)], pseudocount=pseudocount)
    lo = lib.logodds(0)
    assert lo.dtype == np.float64 and lo.shape == (5, 4)
    np.testing.assert_array_equal(lo, lm_logodds(counts, pseudocount))


def test_logodds_formula_default_pseudocount():
    counts = np.array([[2.5, 0, 0.25, 7], [1, 1, 1, 1], [0, 0, 0, 100], [0, 0, 0, 0]])
    lib = Library(["m"], [counts])
    lo = lib.logodds(0)
    np.testing.assert_allclose(lo, formula_logodds(counts, 0.1), rtol=0, atol=1e-5)
    np.testing.assert_array_equal(lo.astype(np.float32).astype(np.float64), lo)   # float32-exact


def test_logodds_cached_readonly_same_object(lib3):
    lo = lib3.logodds(1)
    assert lib3.logodds(1) is lo
    assert not lo.flags.writeable
    with pytest.raises(ValueError):
        lo[0, 0] = 0.0
    np.testing.assert_allclose(lo, formula_logodds(lib3.counts[1], 0.1), atol=1e-5)


def test_logodds_cache_not_invalidated_and_fixed_length(lib3):
    lo = lib3.logodds(0)
    before = lo.copy()
    lib3.pseudocount = 5.0                              # documented: the cache is never invalidated
    assert lib3.logodds(0) is lo
    np.testing.assert_array_equal(lib3.logodds(0), before)
    lib3.names.append("M4")
    lib3.counts.append(np.ones((2, 4)))
    lib3.descriptions.append("")
    with pytest.raises(IndexError):                     # cache length was fixed at first use
        lib3.logodds(3)


def test_pfm(lib3):
    for i in range(3):
        c = lib3.counts[i]
        P = lib3.pfm(i)
        assert P.shape == (4, len(c)) and P.dtype == np.float64
        expect = ((c + 0.01) / (c + 0.01).sum(axis=1, keepdims=True)).T
        np.testing.assert_allclose(P, expect, rtol=1e-12)
        np.testing.assert_allclose(P.sum(axis=0), 1.0)
        assert not np.shares_memory(P, c)
    c = lib3.counts[0]
    np.testing.assert_allclose(lib3.pfm(0, pseudo=1.0), ((c + 1) / (c + 1).sum(axis=1, keepdims=True)).T)
    lib3.pseudocount = 3.0                              # pfm ignores pseudocount
    np.testing.assert_allclose(lib3.pfm(0), ((c + 0.01) / (c + 0.01).sum(axis=1, keepdims=True)).T)


# ── indices / select / take ─────────────────────────────────────────────────

@pytest.fixture
def lib4():
    m = [np.ones((k + 2, 4)) * (k + 1) for k in range(4)]
    return Library(["CTCF_1", "MAX", "CTCF_1", "MYC"], m, ["ctcf", "MAX::MYC", "", "MYC"])


def test_indices_substring_and_exact(lib4):
    (out, w) = user_warnings(lib4.indices, "ctcf")
    assert out == [0, 2] and w == []
    assert lib4.indices(["MYC", "max"]) == [1, 3]       # ascending library order, each motif once
    assert lib4.indices("max::myc") == [1]              # description substring
    assert lib4.indices(None) == [0, 1, 2, 3]
    assert lib4.indices() == [0, 1, 2, 3]
    assert lib4.indices("CTCF_1", match="exact") == [0, 2]   # every exact duplicate
    assert lib4.indices(["MYC", "MAX"], match="exact") == [1, 3]


def test_indices_unmatched_warn_once(lib4):
    out, w = user_warnings(lib4.indices, ["nope1", "CTCF_1", "nope2"])
    assert out == [0, 2]
    assert len(w) == 1 and "nope1" in w[0] and "nope2" in w[0]
    out, w = user_warnings(lib4.indices, "ctcf_1", match="exact")
    assert out == [] and len(w) == 1 and "ctcf_1" in w[0]


def test_indices_bad_match_raises(lib4):
    with pytest.raises(ValueError):
        lib4.indices("MAX", match="regex")


def test_select(lib4):
    lib4.logodds(1)
    s, w = user_warnings(lib4.select, ["myc"])
    assert w == []
    assert isinstance(s, Library) and s is not lib4
    assert s.names == ["MAX", "MYC"] and s.descriptions == ["MAX::MYC", "MYC"]
    assert s.counts[0] is lib4.counts[1] and s.counts[1] is lib4.counts[3]
    assert s.logodds(0) is lib4.logodds(1)
    s2, w = user_warnings(lib4.select, ["MAX", "absent"], match="exact")
    assert s2.names == ["MAX"] and len(w) == 1 and "absent" in w[0]
    with pytest.raises(ValueError):
        lib4.select("MAX", match="glob")


def test_take(lib4):
    lib4.pseudocount = 0.3
    lo1 = lib4.logodds(1)
    t = lib4.take([1, -1, 1])
    assert t.names == ["MAX", "MYC", "MAX"]
    assert t.descriptions == ["MAX::MYC", "MYC", "MAX::MYC"]
    assert t.pseudocount == 0.3
    assert t.counts[0] is lib4.counts[1] and t.counts[1] is lib4.counts[3] and t.counts[2] is lib4.counts[1]
    assert t.logodds(0) is lo1                          # carried cache entry
    np.testing.assert_allclose(t.logodds(1), formula_logodds(lib4.counts[3], 0.3), atol=1e-5)
    t.names[0] = "renamed"
    t.descriptions[0] = "renamed"
    assert lib4.names == ["CTCF_1", "MAX", "CTCF_1", "MYC"]
    assert lib4.descriptions == ["ctcf", "MAX::MYC", "", "MYC"]
    with pytest.raises(ValueError):
        t.counts[0][0, 0] = 1.0                         # shared arrays are read-only
    with pytest.raises(IndexError):
        lib4.take([0, 4])
    with pytest.raises(IndexError):
        lib4.take([-5])


# ── factors ─────────────────────────────────────────────────────────────────

def test_factors_from_descriptions_split_heterodimers():
    lib = Library(["MA0139.1", "MA0058.1", "X", "MA9.1"], [np.ones((2, 4))] * 4, ["CTCF", "MAX::MYC", "", "Hnf4a"])
    f, w = user_warnings(lib.factors)
    assert isinstance(f, pd.DataFrame)
    assert list(f.columns) == ["row", "name", "factor"]
    assert f["row"].dtype == np.int64
    assert f["row"].tolist() == [0, 1, 1, 3]
    assert f["name"].tolist() == ["MA0139.1", "MA0058.1", "MA0058.1", "MA9.1"]
    assert f["factor"].tolist() == ["CTCF", "MAX", "MYC", "Hnf4a"]   # case kept
    assert len(w) == 1 and "1" in w[0]                  # one motif without a factor


def test_factors_none_found_raises():
    lib = Library(["a", "b"], [np.ones((2, 4))] * 2)
    with pytest.raises(ValueError):
        lib.factors()


def test_factors_from_hocomoco_annotation(tmp_path):
    p = tmp_path / "HOCOMOCOv11_core_annotation_HUMAN_mono.tsv"
    p.write_text("Model\tTranscription factor\tModel length\tQuality\n"
                 "HNF4A_MOUSE.H11MO.0.A\tHnf4a\t14\tA\n"
                 "CTCF_HUMAN.H11MO.0.A\tCTCF\t19\tA\n"
                 "OTHER_HUMAN.H11MO.0.B\tOTHER\t10\tB\n")
    lib = Library(["ZNF1_HUMAN.H11MO.0.C", "CTCF_HUMAN.H11MO.0.A", "HNF4A_MOUSE.H11MO.0.A"], [np.ones((2, 4))] * 3)
    for ann in (str(p), p):
        f, w = user_warnings(lib.factors, ann)
        assert list(f.columns) == ["row", "name", "factor"]
        assert f["row"].tolist() == [1, 2]              # library order, not file order
        assert f["name"].tolist() == ["CTCF_HUMAN.H11MO.0.A", "HNF4A_MOUSE.H11MO.0.A"]
        assert f["factor"].tolist() == ["CTCF", "Hnf4a"]
        assert len(w) == 1 and "1" in w[0]


def test_factors_annotation_errors(tmp_path):
    p = tmp_path / "ann.tsv"
    p.write_text("Model\tTranscription factor\nCTCF_HUMAN.H11MO.0.A\tCTCF\n")
    lib = Library(["nomatch"], [np.ones((2, 4))], ["CTCF"])
    with pytest.raises(ValueError):                     # no motif gets a factor from the table
        lib.factors(str(p))
    with pytest.raises(FileNotFoundError):
        lib.factors(str(tmp_path / "missing.tsv"))


# ── tables ─────────────────────────────────────────────────────────────────

def test_to_pandas(lib3):
    df = lib3.to_pandas()
    assert list(df.columns) == ["name", "description", "width", "consensus"]
    assert isinstance(df.index, pd.RangeIndex) and df.index.tolist() == [0, 1, 2]
    assert df["width"].dtype == np.int64
    assert all(pd.api.types.is_string_dtype(df[c]) for c in ("name", "description", "consensus"))   # object or str
    assert df["name"].tolist() == ["M1", "M2", "M3"]
    assert df["description"].tolist() == ["TFA", "TFB", ""]
    assert df["width"].tolist() == [3, 4, 6]
    assert df["consensus"].tolist() == ["ACG", "ACGT", "TAGAAT"]
    df.loc[0, "name"] = "x"                             # a new frame
    assert lib3.names[0] == "M1"


def test_to_arrow(lib3):
    import pyarrow as pa
    t = lib3.to_arrow()
    assert isinstance(t, pa.Table)
    assert t.column_names == ["name", "description", "width", "consensus"]
    assert t.equals(pa.Table.from_pandas(lib3.to_pandas(), preserve_index=False))


def test_head_tail(lib3):
    full = lib3.to_pandas()
    pd.testing.assert_frame_equal(lib3.head(2), full.head(2))
    pd.testing.assert_frame_equal(lib3.tail(2), full.tail(2))
    pd.testing.assert_frame_equal(lib3.head(), full)
    pd.testing.assert_frame_equal(lib3.tail(), full)


def test_describe(lib3):
    lib3.pseudocount = 0.25
    d = lib3.describe()
    assert list(d.columns) == ["value"]
    assert d.index.tolist() == ["motifs", "width min", "width median", "width max", "pseudocount", "log-odds"]
    v = d["value"]
    assert float(v["motifs"]) == 3
    assert float(v["width min"]) == 3 and float(v["width median"]) == 4 and float(v["width max"]) == 6
    assert float(v["pseudocount"]) == 0.25
    assert isinstance(v["log-odds"], str)
    pd.testing.assert_frame_equal(lib3.summary(), d)


def test_empty_library_tables():
    lib = Library([], [])
    assert len(lib) == 0 and lib.shape == (0, 4) and lib.widths.tolist() == []
    df = lib.to_pandas()
    assert len(df) == 0 and list(df.columns) == ["name", "description", "width", "consensus"]
    v = lib.describe()["value"]
    assert float(v["motifs"]) == 0
    assert float(v["width min"]) == 0 and float(v["width median"]) == 0 and float(v["width max"]) == 0


# ── to_meme / to_jaspar ─────────────────────────────────────────────────────

def test_to_meme_format_and_round_trip(tmp_path, lib3):
    p = tmp_path / "out.meme"
    p.write_text("old content that must go\n")
    assert lib3.to_meme(str(p)) is None
    text = p.read_text()
    assert "old content" not in text
    assert re.search(r"MEME version 4", text)
    assert re.search(r"ALPHABET=\s*ACGT", text)
    assert re.search(r"strands:\s*\+\s+-", text)
    lines = text.splitlines()
    k = next(i for i, ln in enumerate(lines) if ln.startswith("Background letter frequencies"))
    bg = dict(zip(lines[k + 1].split()[0::2], map(float, lines[k + 1].split()[1::2])))
    assert bg == {"A": 0.25, "C": 0.25, "G": 0.25, "T": 0.25}
    assert text.count("letter-probability matrix") == 3
    assert "TFA" not in text and "TFB" not in text      # descriptions are not written
    # every matrix value has 6 decimals
    for i, ln in enumerate(lines):
        if ln.startswith("letter-probability matrix"):
            w = int(re.search(r"w=\s*(\d+)", ln).group(1))
            for row in lines[i + 1:i + 1 + w]:
                toks = row.split()
                assert len(toks) == 4 and all(re.fullmatch(r"\d\.\d{6}", t) for t in toks)
    back = load_motifs(str(p), format="meme")
    assert back.names == ["M1", "M2", "M3"]
    for i in range(3):
        c = back.counts[i]
        np.testing.assert_allclose(c / c.sum(axis=1, keepdims=True), lib3.pfm(i).T, atol=1e-5)
    lib3.to_meme(str(p), pseudo=1.0)
    back = load_motifs(str(p), format="meme")
    c = back.counts[0]
    np.testing.assert_allclose(c / c.sum(axis=1, keepdims=True), lib3.pfm(0, pseudo=1.0).T, atol=1e-5)


def test_to_jaspar_format_and_round_trip(tmp_path):
    counts = [np.array([[10, 0, 2.5, 0], [0, 0.125, 0, 7]]), np.array([[1, 2, 3, 4], [5, 6, 7, 8], [0, 0, 0, 1]], float)]
    lib = Library(["MA1.1", "MA2.1"], counts, ["CTCF", "MAX::MYC"])
    p = tmp_path / "out.jaspar"
    p.write_text("stale\n")
    assert lib.to_jaspar(str(p)) is None
    lines = [ln for ln in p.read_text().splitlines() if ln.strip()]
    assert lines[0] == ">MA1.1 CTCF"
    assert re.fullmatch(r"A\s+\[\s*10\s+0\s*\]", lines[1])          # :g formatting, not 10.0
    assert re.fullmatch(r"C\s+\[\s*0\s+0\.125\s*\]", lines[2])
    assert re.fullmatch(r"G\s+\[\s*2\.5\s+0\s*\]", lines[3])
    assert re.fullmatch(r"T\s+\[\s*0\s+7\s*\]", lines[4])
    assert lines[5] == ">MA2.1 MAX::MYC"
    assert len(lines) == 10 and "stale" not in lines
    for fmt in ("jaspar", "jaspar16"):
        back = load_motifs(str(p), format=fmt)
        assert back.names == lib.names and back.descriptions == lib.descriptions
        for a, b in zip(back.counts, lib.counts):
            np.testing.assert_array_equal(a, b)


# ── Block ──────────────────────────────────────────────────────────────────

def test_block_init_drops_and_warns():
    seqs = ["ACGT", "", "ACRT", "acgtn", "AC-T", "ggg"]
    b, w = user_warnings(Block, seqs)
    assert len(w) == 1 and "2" in w[0]                  # two windows with other characters
    assert b.n == 6
    assert b.rows.dtype == np.int64 and b.offsets.dtype == np.int64
    assert b.rows.tolist() == [0, 3, 5]
    assert b.offsets.tolist() == [0, 4, 9, 12]
    assert b.text == "ACGTACGTNGGG"


def test_block_empty_windows_silent():
    b, w = user_warnings(Block, ["", "ACGT", ""])
    assert w == []
    assert b.n == 3 and b.rows.tolist() == [1] and b.text == "ACGT"


def test_block_rows_offsets_readonly_and_invariants():
    rng = np.random.default_rng(3)
    seqs = ["".join(rng.choice(list("ACGTNacgt"), rng.integers(0, 30))) for _ in range(25)]
    b = Block(seqs)
    assert np.all(np.diff(b.rows) > 0)
    assert len(b.offsets) == len(b.rows) + 1
    assert b.offsets[0] == 0 and b.offsets[-1] == len(b.text)
    for k, r in enumerate(b.rows):
        assert b.text[b.offsets[k]:b.offsets[k + 1]] == seqs[r].upper()
    assert set(b.rows.tolist()) == {i for i, s in enumerate(seqs) if s}
    with pytest.raises(ValueError):
        b.rows[0] = 1
    with pytest.raises(ValueError):
        b.offsets[0] = 1


def test_block_hits_brute_force_both_strands():
    rng = np.random.default_rng(7)
    seqs = ["".join(rng.choice(list("ACGTacgtN"), rng.integers(0, 60), p=[.2, .2, .2, .2, .04, .04, .04, .04, .04]))
            for _ in range(40)]
    seqs[5] = "ACGTRACGT"                               # dropped with a warning
    counts = np.array([[8, 1, 0, 1], [0, 2, 7, 1], [1, 1, 1, 7], [5, 0, 5, 0], [0, 9, 0, 1]])
    lo = lm_logodds(counts)
    thr = safe_threshold(seqs, lo, 0.8)
    b, _ = user_warnings(Block, seqs)
    for both in (False, True):
        h = b.hits(lo, thr, both=both)
        rows, pos, strand = h
        assert rows.dtype == np.int64 and pos.dtype == np.int64 and strand.dtype == np.int8
        assert len(rows) == len(pos) == len(strand)
        expect = brute_hits(seqs, lo, thr, both)
        assert len(expect) > 0
        assert sorted_hits(h) == expect
        s = strand.tolist()
        assert s == sorted(s)                           # all + hits first, then all - hits
        c = b.counts(lo, thr, both=both)
        assert c.dtype == np.int64 and len(c) == len(seqs)
        assert c.tolist() == [sum(1 for e in expect if e[0] == r) for r in range(len(seqs))]
        # counts equal scanning each window alone (windows shorter than the motif: see below)
        for r, s_ in enumerate(seqs):
            if len(s_) >= len(lo):
                bb, _ = user_warnings(Block, [s_])
                assert int(bb.counts(lo, thr, both=both)[0]) == c[r]


def test_block_windows_shorter_than_motif_count_zero():
    lo = lm_logodds(onehot("ACGTA"))
    b = Block(["AC", "", "AG"])                         # the whole text is shorter than the motif
    rows, pos, strand = b.hits(lo, 0.0, both=True)
    assert len(rows) == len(pos) == len(strand) == 0
    assert b.counts(lo, 0.0, both=True).tolist() == [0, 0, 0]
    b = Block(["ACGTA", "CGT", "ACG"])                  # short windows next to a fitting one
    assert b.counts(lo, 5.0, both=True).tolist() == [1, 0, 0]
    assert sorted_hits(b.hits(lo, 5.0)) == [(0, 0, 0)]


def test_block_straddling_hit_dropped():
    lo = lm_logodds(onehot("ACGT"))
    thr = 5.0                                           # perfect ACGT ~ 7.8, one mismatch ~ 1.2
    b = Block(["TTAC", "GTTT"])
    assert b.counts(lo, thr).tolist() == [0, 0]
    assert sorted_hits(b.hits(lo, thr)) == []
    assert Block(["TTACGTTT"]).counts(lo, thr).tolist() == [1]
    b = Block(["TTAC", "ACGT", "GTTT", "ACGT"])
    assert sorted_hits(b.hits(lo, thr)) == [(1, 0, 0), (3, 0, 0)]


def test_block_reverse_strand_position_is_leftmost_plus_base():
    lo = lm_logodds(onehot("AAGC"))                     # reverse complement GCTT
    thr = 5.0
    b = Block(["CCGCTTCC", "AAGCCCGCTT"])
    assert sorted_hits(b.hits(lo, thr, both=False)) == [(1, 0, 0)]
    h = b.hits(lo, thr, both=True)
    assert sorted_hits(h) == [(0, 2, 1), (1, 0, 0), (1, 6, 1)]
    assert h[2].tolist() == [0, 1, 1]
    assert b.counts(lo, thr, both=True).tolist() == [1, 2]


def test_block_n_never_hits():
    # the middle column scores 1 for every base, so a placement passes 4.0 exactly when its
    # outer bases match (A?G on +, C?T on -), whatever letter N might be mistaken for
    lo = np.array([[2.0, -5, -5, -5], [1, 1, 1, 1], [-5, -5, 2, -5]])
    seqs = ["ANG", "ATG", "anG", "CNT", "CAT", "ANGATGN", "NNNN", "ACG", "CnT"]
    b = Block(seqs)
    assert b.counts(lo, 4.0, both=True).tolist() == [0, 1, 0, 0, 1, 1, 0, 1, 0]
    assert sorted_hits(b.hits(lo, 4.0, both=True)) == [(1, 0, 0), (4, 0, 1), (5, 3, 0), (7, 0, 0)]
    assert sorted_hits(b.hits(lo, 4.0, both=True)) == brute_hits(seqs, lo, 4.0, both=True)


# integer scores are exact in float32, so a cutoff half a unit above the minimum is unambiguous
LO_INT = np.array([[2.0, -1, 0, -3], [0, 1, -2, 1], [-1, -1, 3, 0], [1, -2, 0, 2]])
LO_INT_MIN = -3 - 2 - 1 - 2                             # sum of the per-position minima


@pytest.mark.parametrize("cutoff", [LO_INT_MIN, LO_INT_MIN - 100.0, -np.inf])
def test_block_cutoff_at_or_below_minimum_raises(cutoff):
    b = Block(["ACGTACGTTTGA", "GGCATTAC"])
    for both in (False, True):
        with pytest.raises(ValueError):
            b.hits(LO_INT, cutoff, both=both)
        with pytest.raises(ValueError):
            b.counts(LO_INT, cutoff, both=both)


def test_block_cutoff_just_above_minimum_matches_brute_force():
    rng = np.random.default_rng(5)
    seqs = ["".join(rng.choice(list("ACGTN"), rng.integers(0, 45), p=[.24, .24, .24, .24, .04]))
            for _ in range(30)]
    seqs += ["TGACTGCCGTCA", "AC", "GTTA"]              # minimum-scoring placements; short windows
    cutoff = LO_INT_MIN + 0.5
    b = Block(seqs)
    for both in (False, True):
        expect = brute_hits(seqs, LO_INT, cutoff, both)
        assert sorted_hits(b.hits(LO_INT, cutoff, both=both)) == expect
        assert b.counts(LO_INT, cutoff, both=both).tolist() == [
            sum(1 for e in expect if e[0] == r) for r in range(len(seqs))]
    # TGAC and TGCC score the minimum on +, GTCA and GGCA on -: those placements are left out
    assert sorted_hits(Block(["TGAC", "TGCC"]).hits(LO_INT, cutoff)) == []
    assert sorted_hits(Block(["GTCA", "GGCA"]).hits(LO_INT, cutoff, both=True)) == [(0, 0, 0), (1, 0, 0)]


WORD10 = "ACGTTGCAAG"
WORD10_RC = "CTTGCAACGT"


@pytest.mark.parametrize("cutoff", [5.0, 10.0])        # scores are 19.6 - 6.7 k (k mismatches): far from both
@pytest.mark.parametrize("full_match", [False, True])
@pytest.mark.parametrize("n_windows", [1, 4])
@pytest.mark.parametrize("strand", ["+", "-"])
@pytest.mark.parametrize("length", [64, 128, 1024])
def test_block_text_filling_last_stripe_ending_in_near_match(length, strand, n_windows, full_match, cutoff):
    # joined text of a multiple of 32 bases that ends in the first W - 1 bases of the motif
    # (or of its reverse complement), so the full match would run off the end of the text
    lo = lm_logodds(onehot(WORD10))
    word = WORD10 if strand == "+" else WORD10_RC
    rng = np.random.default_rng(length + n_windows)
    text = "".join(rng.choice(list("ACGT"), length - 9)) + word[:9]
    if full_match:
        text = text[:length - 19] + word + word[:9]
    assert len(text) == length
    cuts = [0, length // 8, length // 4, length // 2, length] if n_windows == 4 else [0, length]
    seqs = [text[a:b] for a, b in zip(cuts[:-1], cuts[1:])]
    assert sum(map(len, seqs)) == length
    b = Block(seqs)
    for both in (False, True):
        expect = brute_hits(seqs, lo, cutoff, both)
        assert sorted_hits(b.hits(lo, cutoff, both=both)) == expect
        assert b.counts(lo, cutoff, both=both).tolist() == [
            sum(1 for e in expect if e[0] == r) for r in range(len(seqs))]
    if full_match:                                      # the planted match is found on its strand
        assert (len(seqs) - 1, len(seqs[-1]) - 19, 0 if strand == "+" else 1) in brute_hits(seqs, lo, cutoff, True)


def all_scores(seqs, lo):
    """Every placement score on both strands, N-free placements only."""
    rc = lo[::-1, ::-1]
    out = []
    for s in seqs:
        s = s.upper()
        for p in range(len(s) - len(lo) + 1):
            w = s[p:p + len(lo)]
            if "N" not in w:
                out += [score(lo, w), score(rc, w)]
    return np.array(out)


@pytest.mark.parametrize("fraction", [1000, 300])       # both below the 8-bit prefilter step (max - min) / 255
@pytest.mark.parametrize("which", ["integer", "lightmotif"])
def test_block_cutoff_in_prefilter_band_above_minimum(which, fraction):
    rng = np.random.default_rng(fraction)
    if which == "integer":
        lo = LO_INT
    else:
        lo = lm_logodds(np.array([[30, 1, 2, 0], [0, 4, 1, 25], [3, 3, 20, 1], [9, 0, 0, 9], [1, 18, 2, 2], [0, 0, 1, 40]]))
    lo_min, lo_max = lo.min(axis=1).sum(), lo.max(axis=1).sum()
    cutoff = float(lo_min + (lo_max - lo_min) / fraction)
    assert cutoff < lo_min + (lo_max - lo_min) / 255
    seqs = ["".join(rng.choice(list("ACGTN"), rng.integers(0, 70), p=[.245, .245, .245, .245, .02]))
            for _ in range(30)]
    # placements at the minimum on both strands, and a joined text that is a multiple of 32
    worst = "".join(BASES[int(np.argmin(r))] for r in lo)
    worst_rc = "".join(BASES[int(np.argmin(r))] for r in lo[::-1, ::-1])
    seqs += [worst + "A" + worst_rc, worst]
    seqs.append("".join(rng.choice(list("ACGT"), (-sum(map(len, seqs))) % 32 + 32)))
    assert sum(map(len, seqs)) % 32 == 0
    assert np.min(np.abs(all_scores(seqs, lo) - cutoff)) > 1e-3   # float32 sums cannot cross the cutoff
    b = Block(seqs)
    for both in (False, True):
        expect = brute_hits(seqs, lo, cutoff, both)
        assert sorted_hits(b.hits(lo, cutoff, both=both)) == expect
        assert b.counts(lo, cutoff, both=both).tolist() == [
            sum(1 for e in expect if e[0] == r) for r in range(len(seqs))]
    r = len(seqs) - 2                                   # the window holding only the minimum placement
    assert b.counts(lo, cutoff, both=False)[r] == 0


def test_block_inf_threshold_and_empty_text():
    lo = lm_logodds(onehot("AC"))
    b = Block(["ACACAC", "GGAC"])
    rows, pos, strand = b.hits(lo, np.inf, both=True)
    assert len(rows) == len(pos) == len(strand) == 0
    assert b.counts(lo, math.inf, both=True).tolist() == [0, 0]
    assert b.counts(lo, 3.0).tolist() == [3, 1]          # perfect AC ~ 3.9, one mismatch < 0
    for e in (Block([]), Block(["", ""])):
        rows, pos, strand = e.hits(lo, 0.0, both=True)
        assert len(rows) == len(pos) == len(strand) == 0
        assert e.counts(lo, 0.0).tolist() == [0] * e.n
    assert Block(["", ""]).n == 2 and Block([]).n == 0


def test_block_scans_library_logodds_of_jaspar_fixture(jaspar_path):
    lib = load_motifs(jaspar_path)
    seqs = ["TTACGTTT", "GGAAGGAA", "ttccttcc", "ACGTNGGAA"]
    b = Block(seqs)
    for i in range(len(lib)):
        lo = lib.logodds(i)
        thr = 5.0
        assert sorted_hits(b.hits(lo, thr, both=True)) == brute_hits(seqs, lo, thr, both=True)


# ── load_motifs ─────────────────────────────────────────────────────────────

def test_load_motifs_jaspar_fixture(jaspar_path):
    lib = load_motifs(jaspar_path)
    assert isinstance(lib, Library)
    assert lib.names == ["M1", "M2"] and lib.descriptions == ["TFA", "TFB"]
    np.testing.assert_array_equal(lib.counts[0], 10 * np.eye(4))
    np.testing.assert_array_equal(lib.counts[1], [[0, 0, 10, 0], [0, 0, 10, 0], [10, 0, 0, 0], [10, 0, 0, 0]])
    assert [lib.consensus(i) for i in range(2)] == ["ACGT", "GGAA"]
    for m in lib.counts:
        assert m.dtype == np.float64 and not m.flags.writeable
    assert load_motifs(lib) is lib


MEME = """\
MEME version 4

ALPHABET= ACGT

strands: + -

Background letter frequencies
A 0.25 C 0.25 G 0.25 T 0.25

MOTIF MA0001.1 AGL3
letter-probability matrix: alength= 4 w= 3 nsites= 20 E= 0
 0.500000 0.250000 0.250000 0.000000
 0.000000 1.000000 0.000000 0.000000
 0.100000 0.200000 0.300000 0.400000

MOTIF X2
letter-probability matrix: alength= 4 w= 2
 0.25 0.25 0.25 0.25
 0.0 0.0 0.0 1.0
"""


def _check_meme(lib):
    assert lib.names == ["MA0001.1", "X2"]
    np.testing.assert_allclose(lib.counts[0], 20 * np.array([[.5, .25, .25, 0], [0, 1, 0, 0], [.1, .2, .3, .4]]))
    np.testing.assert_allclose(lib.counts[1], 100 * np.array([[.25, .25, .25, .25], [0, 0, 0, 1]]))
    for m in lib.counts:
        assert m.dtype == np.float64 and not m.flags.writeable


def test_load_motifs_meme_plain_and_gz(tmp_path):
    p = tmp_path / "m.meme"
    p.write_text(MEME)
    _check_meme(load_motifs(str(p), format="meme"))
    _check_meme(load_motifs(p, format="meme"))          # PathLike
    g = tmp_path / "m.meme.gz"
    with gzip.open(g, "wt") as f:
        f.write(MEME)
    _check_meme(load_motifs(str(g), format="meme"))


def test_load_motifs_meme_without_motifs_raises(tmp_path):
    p = tmp_path / "empty.meme"
    p.write_text(MEME.split("MOTIF")[0])
    with pytest.raises(ValueError):
        load_motifs(str(p), format="meme")


BRACKETED = """\
>MA0004.1 Arnt
A  [ 4 19  0  0  0  0 ]
C  [16  0 20  0  0  0 ]
G  [ 0  1  0 20  0 20 ]
T  [ 0  0  0  0 20  0 ]
"""


def test_load_motifs_jaspar_gz_and_bracketed(tmp_path, jaspar_path):
    g = tmp_path / "motifs.jaspar.gz"
    with open(jaspar_path) as src, gzip.open(g, "wt") as dst:
        dst.write(src.read())
    lib = load_motifs(str(g))
    assert lib.names == ["M1", "M2"]
    np.testing.assert_array_equal(lib.counts[0], 10 * np.eye(4))
    p = tmp_path / "arnt.jaspar"
    p.write_text(BRACKETED)
    expect = np.array([[4, 16, 0, 0], [19, 0, 1, 0], [0, 20, 0, 0], [0, 0, 20, 0], [0, 0, 0, 20], [0, 0, 20, 0]])
    for fmt in ("jaspar", "jaspar16"):
        lib = load_motifs(str(p), format=fmt)
        assert lib.names == ["MA0004.1"] and lib.descriptions == ["Arnt"]
        np.testing.assert_array_equal(lib.counts[0], expect)


TRANSFAC = """\
AC  M00001
XX
ID  V$MYOD_01
XX
NA  MyoD
XX
DE  myoblast determining factor
XX
P0      A      C      G      T
01      1      2      2      0      S
02      2      1      2      0      R
03      3      0      1      1      A
XX
//
AC  M00002
XX
ID  V$E47_01
XX
PO      A      C      G      T
01      0.25   0.25   0.25   0.25   N
02      0.0    1.0    0.0    0.0    C
XX
//
"""


def test_load_motifs_transfac(tmp_path):
    p = tmp_path / "m.transfac"
    p.write_text(TRANSFAC)
    lib = load_motifs(str(p), format="transfac")
    assert lib.names == ["MyoD", "V$E47_01"]                 # NA, else ID
    assert lib.descriptions[0] == "myoblast determining factor"
    np.testing.assert_allclose(lib.counts[0], [[1, 2, 2, 0], [2, 1, 2, 0], [3, 0, 1, 1]])
    np.testing.assert_allclose(lib.counts[1], [[25, 25, 25, 25], [0, 100, 0, 0]])   # frequencies x 100


def test_load_motifs_transfac_name_falls_back_to_ac(tmp_path):
    p = tmp_path / "m.transfac"
    p.write_text("AC  M00009\nXX\nP0      A      C      G      T\n01  5 0 0 5  W\nXX\n//\n")
    assert load_motifs(str(p), format="transfac").names == ["M00009"]


def test_load_motifs_uniprobe(tmp_path):
    p = tmp_path / "m.uniprobe"
    p.write_text("FOXA2_primary\n"
                 "A:\t0.1\t0.7\t0.25\n"
                 "C:\t0.2\t0.1\t0.25\n"
                 "G:\t0.3\t0.1\t0.25\n"
                 "T:\t0.4\t0.1\t0.25\n")
    lib = load_motifs(str(p), format="uniprobe")
    assert lib.names == ["FOXA2_primary"]
    np.testing.assert_allclose(lib.counts[0], [[10, 20, 30, 40], [70, 10, 10, 10], [25, 25, 25, 25]])


def test_load_motifs_dicts_and_arrays():
    a = np.array([[5.0, 1, 0, 0], [0, 2, 2, 0], [1, 1, 1, 1], [0, 0, 0, 3]])     # 4 x 4: read as (W, 4)
    b = np.array([[0.5, 0.0, 0.1], [0.5, 0.0, 0.2], [0.0, 1.0, 0.3], [0.0, 0.0, 0.4]])  # (4, 3): transposed, probabilities
    c = np.array([[3.0, 0, 0, 1], [0, 0, 4, 0]])
    lib = load_motifs({"a": a, "b": b, 7: c})
    assert lib.names == ["a", "b", "7"] and lib.descriptions == ["", "", ""]
    np.testing.assert_array_equal(lib.counts[0], a)
    np.testing.assert_allclose(lib.counts[1], 100 * b.T)
    np.testing.assert_array_equal(lib.counts[2], c)
    assert not lib.counts[0].flags.writeable and not np.shares_memory(lib.counts[0], a)
    one = load_motifs(c)
    assert one.names == ["motif1"]
    np.testing.assert_array_equal(one.counts[0], c)
    for seq in ([c, b], (c, b)):
        two = load_motifs(seq)
        assert two.names == ["motif1", "motif2"]
        np.testing.assert_allclose(two.counts[1], 100 * b.T)


def test_load_motifs_biopython_objects():
    from Bio.motifs import jaspar
    m1 = jaspar.Motif(matrix_id="MA9.1", name="FOO", counts={"A": [3, 0], "C": [0, 1], "G": [1, 2], "T": [0, 1]})
    m2 = jaspar.Motif(matrix_id="MA8.1", name="BAR", counts={"A": [1], "C": [2], "G": [3], "T": [4]})
    lib = load_motifs([m1, m2])
    assert lib.names == ["MA9.1", "MA8.1"] and lib.descriptions == ["FOO", "BAR"]
    np.testing.assert_array_equal(lib.counts[0], [[3, 0, 1, 0], [0, 1, 2, 1]])
    np.testing.assert_array_equal(lib.counts[1], [[1, 2, 3, 4]])
    assert load_motifs(m1).names == ["MA9.1"]


def test_load_motifs_lightmotif_objects():
    import lightmotif
    m = lightmotif.create(["ACGT", "ACGA", "TCGA"], name="lm1")
    lib = load_motifs(m)
    assert lib.names == ["lm1"]
    np.testing.assert_array_equal(lib.counts[0], [[2, 0, 0, 1], [0, 3, 0, 0], [0, 0, 3, 0], [2, 0, 0, 1]])
    lib2 = load_motifs([m, lightmotif.create(["GG"], name="lm2")])
    assert lib2.names == ["lm1", "lm2"]
    np.testing.assert_array_equal(lib2.counts[1], [[0, 0, 1, 0], [0, 0, 1, 0]])
    # unnamed motifs are motif1, motif2, ... (1-based)
    assert load_motifs(lightmotif.create(["AC"])).names == ["motif1"]
    assert load_motifs([lightmotif.create(["AC"]), lightmotif.create(["GT"])]).names == ["motif1", "motif2"]


def test_load_motifs_errors(tmp_path, jaspar_path):
    with pytest.raises(FileNotFoundError):
        load_motifs(str(tmp_path / "missing.jaspar"))
    with pytest.raises(ValueError, match="transfac"):        # unknown format lists the five
        load_motifs(jaspar_path, format="bed")
    with pytest.raises(ValueError, match="format"):          # this format finds no motif in the file
        load_motifs(jaspar_path, format="transfac")
    bad = tmp_path / "bad.jaspar"
    bad.write_text(">M1 X\n10 0 0 0\n0 x 0 0\n0 0 10 0\n0 0 0 10\n")
    with pytest.raises(ValueError):                           # non-numeric value
        load_motifs(str(bad))
    short = tmp_path / "short.jaspar"
    short.write_text(">M1 X\n10 0 0 0\n0 10 0 0\n0 0 10 0\n")
    with pytest.raises(ValueError):                           # malformed JASPAR motif: three rows
        load_motifs(str(short))
    up = tmp_path / "bad.uniprobe"
    up.write_text("X\nA:\t0.1\t0.7\nC:\t0.2\t0.1\nG:\t0.7\t0.2\n")
    with pytest.raises(ValueError):                           # malformed UniPROBE motif: no T row
        load_motifs(str(up), format="uniprobe")


# ── threshold_from_pvalue ───────────────────────────────────────────────────

def test_threshold_exact_on_integer_grid():
    # every sum 0..9 is attained, so the grid cutoff is unambiguous
    units = np.tile([0, 1, 2, 3], (3, 1))
    lo = units.astype(np.float64)
    for p in (0.9, 0.5, 0.3, 0.1, 4 / 64, 0.05, 1 / 64):
        _, vm = tail_bracket(units, p)
        s = threshold_from_pvalue(lo, p, resolution=1.0)
        assert isinstance(s, float)
        assert s == pytest.approx(float(vm), abs=1e-9), p
    assert threshold_from_pvalue(lo, 0.5 / 64, resolution=1.0) == math.inf


def test_threshold_default_resolution_enumerated():
    k = np.array([[1532, -2210, -845, 377],
                  [-1999, 1204, 655, -3010],
                  [88, -470, 1777, -1260],
                  [-901, -45, -2333, 1418],
                  [1023, 990, -1500, -64]])
    lo = k / 1000 + 0.0002                                    # rounds to k / 1000 on the 1e-3 grid
    for p in (0.5, 0.2, 0.05, 0.01, 3 / 1024, 1 / 1024):
        prev, vm = tail_bracket(k, p)
        s = threshold_from_pvalue(lo, p)
        # the cutoff separates the scores that are rare enough from the one just below
        assert prev / 1000 + 1e-6 < s <= vm / 1000 + 1e-6, p
    assert threshold_from_pvalue(lo, 0.999 / 1024) == math.inf  # unique maximum: P(max) = 4**-5


def test_threshold_six_mer_below_4_pow_minus_6_is_inf():
    counts = np.array([[40, 3, 1, 0], [0, 25, 9, 2], [1, 2, 3, 30], [12, 0, 7, 2], [0, 0, 1, 44], [6, 17, 2, 0]])
    lib = Library(["six"], [counts.astype(float)])
    lo = lib.logodds(0)
    s = threshold_from_pvalue(lo, 0.5 * 4.0 ** -6)
    assert math.isinf(s) and s > 0
    best = Block(["".join(BASES[int(np.argmax(r))] for r in counts)])     # the best-scoring 6-mer
    assert best.counts(lo, s, both=True).tolist() == [0]      # an inf cutoff gives no hits
    units = np.rint(lo / 1e-3).astype(np.int64)
    prev, vm = tail_bracket(units, 4.0 ** -6)
    assert vm == units.max(axis=1).sum()
    s = threshold_from_pvalue(lo, 4.0 ** -6)
    assert prev / 1000 + 1e-6 < s <= vm / 1000 + 1e-6

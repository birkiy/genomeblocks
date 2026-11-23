"""genomeblocks.motifs and genomeblocks.motifs_draw (reference/10-functions-motifs.md).

Expected values come from oracles written here: a brute-force scanner over every
placement of a log-odds matrix, scipy on the same matrices, and two-motif
similarities, archetypes and logo heights worked out by hand. The motif containers
(`Library`, `Block`, `load_motifs`, `threshold_from_pvalue`) and the FASTA sources
are tested in test_library.py and test_fasta_sources.py.
"""
import gzip
import itertools
import warnings

import numpy as np
import pandas as pd
import pytest

import genomeblocks as gb
from genomeblocks import Loci, motifs as gm
from genomeblocks.backends.fasta import open_fasta
from genomeblocks.backends.motifs import Library, load_motifs, threshold_from_pvalue


# ── a brute-force scanner ─────────────────────────────────────────────────────

_IDX = {"A": 0, "C": 1, "G": 2, "T": 3}


def _scores(lo, window):
    """Scores of every placement of the (W, 4) log-odds matrix `lo` inside `window`, on the
    + strand and on the − strand (the reverse complement reverses both axes). A placement
    covering a letter other than A C G T (an `N`) has no score: it never hits."""
    W = lo.shape[0]
    rc = lo[::-1, ::-1]
    fwd, rev = [], []
    for pos in range(len(window) - W + 1):
        word = window[pos:pos + W]
        if any(b not in _IDX for b in word):
            continue
        fwd.append(sum(float(lo[k, _IDX[b]]) for k, b in enumerate(word)))
        rev.append(sum(float(rc[k, _IDX[b]]) for k, b in enumerate(word)))
    return fwd, rev


def _attained(lo):
    """Every score the motif can reach (all 4^W words)."""
    W = lo.shape[0]
    return np.array([sum(float(lo[k, b]) for k, b in enumerate(word))
                     for word in itertools.product(range(4), repeat=W)])


def _check_margin(lo, t):
    """The oracle sums in float64, lightmotif in float32: keep every reachable score
    clear of the cutoff so the two cannot disagree on a hit."""
    if np.isfinite(t):
        assert np.abs(_attained(lo) - t).min() > 1e-4, f"cutoff {t} too close to a reachable score"


def brute_counts(seqs, rows, r, lib, cutoffs, both):
    """(rows, motifs) int64 counts: window [c - r, c + r) around c = (start + end) // 2, scored
    0 when it is not exactly 2r bp inside its chromosome, when the chromosome is missing, or
    when it holds a letter other than A C G T N."""
    out = np.zeros((len(rows), len(lib)), np.int64)
    for i, t in enumerate(cutoffs):
        _check_margin(lib.logodds(i), t)
    for j, (chrom, start, end) in enumerate(rows):
        c = (start + end) // 2
        seq = seqs.get(chrom)
        if seq is None or c - r < 0 or c + r > len(seq):
            continue
        window = seq[c - r:c + r].upper()
        if set(window) - set("ACGTN"):
            continue
        for i, t in enumerate(cutoffs):
            fwd, rev = _scores(lib.logodds(i), window)
            out[j, i] = sum(s >= t for s in fwd) + (sum(s >= t for s in rev) if both else 0)
    return out


def _uids(rows):
    return [f"{c}:{s}-{e}(.)" for c, s, e in rows]


# ── the scanning fixture: a small genome with planted sites ──────────────────

def _scan_library():
    """M1 = ACGT (a palindrome), M2 = GGAA (reverse complement TTCC), S5 a soft 5-mer
    with consensus ACGTC; (W, 4) counts, columns A C G T."""
    return load_motifs({
        "M1": np.eye(4) * 10,
        "M2": np.array([[0, 0, 10, 0], [0, 0, 10, 0], [10, 0, 0, 0], [10, 0, 0, 0]], float),
        "S5": np.array([[6, 2, 1, 1], [1, 6, 2, 1], [1, 1, 7, 1], [2, 2, 2, 4], [0, 8, 1, 1]], float),
    })


def _plant(seq, pos, word):
    seq[pos:pos + len(word)] = list(word)


def _scan_genome():
    rng = np.random.default_rng(11)
    c1 = list(rng.choice(list("ACGT"), 400))
    c2 = list(rng.choice(list("ACGT"), 200))
    _plant(c1, 0, "ACGT")          # first base of the chromosome
    _plant(c1, 10, "TTCC")         # M2 on the − strand
    _plant(c1, 60, "acgtc")        # soft-masked: scanned upper-cased
    _plant(c1, 84, "GGAA")         # ends at the window end 90
    _plant(c1, 88, "ACGT")         # straddles the windows [50, 90) and [90, 130): no hit
    _plant(c1, 108, "ACGT")        # fills the 4 bp window [108, 112) that r = 2 gives the row at 110
    _plant(c1, 166, "ACGT")        # just before an N run
    _plant(c1, 170, "NNN")
    _plant(c1, 173, "GGAA")        # just after it
    _plant(c1, 177, "AcNTt")       # a placement over N never hits
    _plant(c1, 396, "GGAA")        # the last four bases of the chromosome
    _plant(c2, 35, "ACGTC")        # ends at the window end 40
    return {"chr1": "".join(c1), "chr2": "".join(c2)}


#: (chrom, start, end) with centre c = start for one-base rows; deliberately not sorted
_ROWS = [("chr2", 20, 21), ("chr1", 20, 21), ("chr1", 70, 71), ("chr1", 110, 111), ("chr1", 180, 181),
         ("chr1", 10, 11),            # [-10, 30): off the start
         ("chr1", 390, 391),          # [370, 410): off the end (400)
         ("chr1", 380, 381),          # [360, 400): exactly up to the end
         ("chr2", 195, 196)]          # off the end (200)
_N_OFF = 3
_CUTOFFS = [7.0, 7.0, 4.2]


def _loci(rows=_ROWS):
    return Loci.from_records(rows)


@pytest.fixture
def genome_seqs():
    return _scan_genome()


def _scan(loci, fasta, motifs, **kw):
    """A scan whose 'windows scored 0' warning is expected and not under test here."""
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", UserWarning)
        return gm.scan_motifs_matrix(loci, fasta, motifs, workers=1, **kw)


def test_oracle_sees_the_planted_sites(genome_seqs):
    """The brute-force scanner itself: the sites planted at chromosome ends, beside an N run
    and on the − strand are found, the straddling one is not."""
    lib = _scan_library()
    fwd = brute_counts(genome_seqs, _ROWS, 20, lib, _CUTOFFS, both=False)
    both = brute_counts(genome_seqs, _ROWS, 20, lib, _CUTOFFS, both=True)
    assert fwd[1, 0] >= 1 and both[1, 1] >= 1 and fwd[1, 1] < both[1, 1]   # ACGT at 0, TTCC at 10
    assert fwd[2, 2] >= 1 and fwd[2, 1] >= 1                                # acgtc at 60, GGAA at 84
    assert fwd[4, 0] >= 1 and fwd[4, 1] >= 1                                # around the N run
    assert fwd[7, 1] >= 1 and fwd[0, 2] >= 1                                # at chromosome / window ends
    assert not fwd[5:7].any() and not fwd[8].any()                          # off the ends
    short = brute_counts(genome_seqs, _ROWS, 2, lib, _CUTOFFS, both=False)
    assert short[3].tolist() == [1, 0, 0]                                   # 4 bp window: ACGT fits, S5 cannot


# ── scan_motifs_matrix ────────────────────────────────────────────────────────

@pytest.mark.parametrize("both", [False, True])
@pytest.mark.parametrize("r", [20, 2])
def test_scan_counts_equal_brute_force(genome_seqs, both, r):
    """Every window counted as scanning it alone: chromosome ends, N, soft-masking, both
    strands, windows shorter than a motif (r = 2: 4 bp windows, S5 is 5 wide)."""
    lib = _scan_library()
    M = _scan(_loci(), genome_seqs, lib, r=r, threshold=_CUTOFFS, norm=False, both_strands=both)
    want = brute_counts(genome_seqs, _ROWS, r, lib, _CUTOFFS, both)
    assert isinstance(M, pd.DataFrame) and M.shape == (len(_ROWS), 3)
    assert list(M.columns) == ["M1", "M2", "S5"]
    assert list(M.index) == _uids(_ROWS) and M.index.name == "uid"
    assert (M.dtypes == np.int64).all()
    np.testing.assert_array_equal(M.to_numpy(), want)


def test_scan_norm_divides_by_width(genome_seqs):
    lib = _scan_library()
    M = _scan(_loci(), genome_seqs, lib, r=20, threshold=_CUTOFFS, both_strands=True)
    want = brute_counts(genome_seqs, _ROWS, 20, lib, _CUTOFFS, True) / np.array([4.0, 4.0, 5.0])
    assert (M.dtypes == np.float64).all()
    np.testing.assert_allclose(M.to_numpy(), want, rtol=0, atol=1e-12)
    assert M.sum().to_dict() == pytest.approx(dict(zip(lib.names, want.sum(0))))   # totals are M.sum()


def test_scan_scalar_threshold_broadcasts(genome_seqs):
    lib = _scan_library().take([0, 1])
    M = _scan(_loci(), genome_seqs, lib, r=20, threshold=7.0, norm=False)
    np.testing.assert_array_equal(M.to_numpy(), brute_counts(genome_seqs, _ROWS, 20, lib, [7.0, 7.0], False))


@pytest.mark.parametrize("pvalue", [0.01, 1e-3])
def test_scan_pvalue_cutoffs_equal_brute_force(genome_seqs, pvalue):
    """Per-motif cutoffs from threshold_from_pvalue; at p = 1e-3 the 4-mers cannot be that
    rare (4^-4 > 1e-3): cutoff inf, no hits, while S5 still counts."""
    lib = _scan_library()
    cutoffs = [threshold_from_pvalue(lib.logodds(i), pvalue) for i in range(len(lib))]
    assert np.isinf(cutoffs[0]) == (pvalue == 1e-3)
    M = _scan(_loci(), genome_seqs, lib, r=20, pvalue=pvalue, threshold=99.0, norm=False, both_strands=True)
    want = brute_counts(genome_seqs, _ROWS, 20, lib, cutoffs, True)
    np.testing.assert_array_equal(M.to_numpy(), want)
    assert want[:, 2].any()
    if pvalue == 1e-3:
        assert not M[["M1", "M2"]].to_numpy().any()
    lib2 = _scan_library()                                   # a second scan of the same Library agrees
    first = _scan(_loci(), genome_seqs, lib2, r=20, pvalue=pvalue, norm=False)
    again = _scan(_loci(), genome_seqs, lib2, r=20, pvalue=pvalue, norm=False)
    np.testing.assert_array_equal(first.to_numpy(), again.to_numpy())


@pytest.mark.parametrize("kind", ["path", "gz", "dict", "source"])
def test_scan_fasta_kinds(genome_seqs, tmp_path, kind):
    """A FASTA path (indexed), a .gz path, a {chrom: str} dict and an open source give the
    same counts; a source passed in is left open."""
    text = "".join(f">{c}\n" + "".join(s[k:k + 50] + "\n" for k in range(0, len(s), 50))
                   for c, s in genome_seqs.items())
    if kind == "path":
        fasta = tmp_path / "g.fa"
        fasta.write_text(text)
        fasta = str(fasta)
    elif kind == "gz":
        fasta = str(tmp_path / "g.fa.gz")
        with gzip.open(fasta, "wt") as f:
            f.write(text)
    elif kind == "dict":
        fasta = dict(genome_seqs)
    else:
        (tmp_path / "g.fa").write_text(text)
        fasta = open_fasta(str(tmp_path / "g.fa"))
    lib = _scan_library()
    M = _scan(_loci(), fasta, lib, r=20, threshold=_CUTOFFS, norm=False, both_strands=True)
    np.testing.assert_array_equal(M.to_numpy(), brute_counts(genome_seqs, _ROWS, 20, lib, _CUTOFFS, True))
    if kind == "source":
        assert fasta.fetch("chr1", 0, 4) == "ACGT"
        fasta.close()
    if kind == "dict":
        assert fasta == genome_seqs


def test_scan_fixture_files(fasta_path, jaspar_path):
    """The shared fixtures: a motif file path (format jaspar) and a FASTA path; ACGT x3 is
    planted at chr1:1000 and GGAA x3 at chr1:5000."""
    seqs, name = {}, None
    for line in open(fasta_path):
        line = line.strip()
        if line.startswith(">"):
            name = line[1:]
            seqs[name] = []
        else:
            seqs[name].append(line)
    seqs = {k: "".join(v) for k, v in seqs.items()}
    rows = [("chr1", 950, 1050), ("chr1", 4950, 5050), ("chr1", 7000, 7100), ("chr2", 100, 200)]
    M = gm.scan_motifs_matrix(Loci.from_records(rows), fasta_path, jaspar_path, r=50, threshold=7.0,
                              norm=False, both_strands=True, workers=1)
    lib = load_motifs(jaspar_path)
    want = brute_counts(seqs, rows, 50, lib, [7.0, 7.0], True)
    assert list(M.columns) == ["M1", "M2"]
    np.testing.assert_array_equal(M.to_numpy(), want)
    assert M.iloc[0, 0] >= 6 and M.iloc[1, 1] >= 3          # palindrome ACGT counts on both strands


def test_scan_repeated_motif_names_give_repeated_columns(genome_seqs):
    lib = Library(["X", "X"], [np.eye(4) * 10, np.eye(4)[::-1] * 10])     # ACGT, TGCA
    M = _scan(_loci(), genome_seqs, lib, r=20, threshold=7.0, norm=False)
    assert list(M.columns) == ["X", "X"]
    np.testing.assert_array_equal(M.to_numpy(), brute_counts(genome_seqs, _ROWS, 20, lib, [7.0, 7.0], False))


def test_scan_warns_once_with_the_count_of_windows_off_the_ends(genome_seqs):
    lib = _scan_library()
    with warnings.catch_warnings(record=True) as rec:
        warnings.simplefilter("always")
        M = gm.scan_motifs_matrix(_loci(), genome_seqs, lib, r=20, threshold=_CUTOFFS, norm=False, workers=1)
    user = [w for w in rec if issubclass(w.category, UserWarning)]
    assert len(user) == 1 and str(_N_OFF) in str(user[0].message)
    assert not M.to_numpy()[[5, 6, 8]].any()


def test_scan_no_warning_when_every_window_is_read(genome_seqs):
    rows = [r for k, r in enumerate(_ROWS) if k not in (5, 6, 8)]
    with warnings.catch_warnings(record=True) as rec:
        warnings.simplefilter("always")
        gm.scan_motifs_matrix(_loci(rows), genome_seqs, _scan_library(), r=20, threshold=_CUTOFFS, workers=1)
    assert not [w for w in rec if issubclass(w.category, UserWarning)]


def test_scan_window_with_other_letters_scores_zero_and_warns(genome_seqs):
    seqs = dict(genome_seqs)
    seqs["chr1"] = seqs["chr1"][:62] + "R" + seqs["chr1"][63:]          # IUPAC code in [50, 90)
    rows = [r for k, r in enumerate(_ROWS) if k not in (5, 6, 8)]
    lib = _scan_library()
    with pytest.warns(UserWarning):
        M = gm.scan_motifs_matrix(_loci(rows), seqs, lib, r=20, threshold=_CUTOFFS, norm=False, workers=1)
    want = brute_counts(seqs, rows, 20, lib, _CUTOFFS, False)
    assert not want[2].any() and brute_counts(genome_seqs, rows, 20, lib, _CUTOFFS, False)[2].any()
    np.testing.assert_array_equal(M.to_numpy(), want)


def test_scan_rows_on_a_chromosome_the_fasta_lacks(genome_seqs):
    rows = [("chr1", 20, 21), ("chr3", 50, 51)]
    lib = _scan_library()
    with pytest.warns(UserWarning):
        M = gm.scan_motifs_matrix(_loci(rows), genome_seqs, lib, r=20, threshold=_CUTOFFS, norm=False, workers=1)
    np.testing.assert_array_equal(M.to_numpy(), brute_counts(genome_seqs, rows, 20, lib, _CUTOFFS, False))
    assert not M.to_numpy()[1].any()


def test_scan_other_naming_style_raises(genome_seqs):
    rows = [("1", 20, 21), ("2", 20, 21)]
    with pytest.raises(ValueError, match="rename_chroms"):
        gm.scan_motifs_matrix(_loci(rows), genome_seqs, _scan_library(), r=20, threshold=_CUTOFFS, workers=1)


@pytest.mark.parametrize("table", [
    [("chr1", 20, 21), ("chr1", 70, 71)],
    pd.DataFrame({"chrom": ["chr1", "chr1"], "start": [20, 70], "end": [21, 71]}),
    "chr1:20-21",
])
def test_scan_refuses_a_table_that_is_not_loci(genome_seqs, table):
    with pytest.raises(TypeError) as err:
        gm.scan_motifs_matrix(table, genome_seqs, _scan_library(), r=20, threshold=_CUTOFFS, workers=1)
    assert "Loci.make" in str(err.value) and "Loci.from_frame" in str(err.value)


def test_scan_threshold_rules(genome_seqs):
    lib = _scan_library()
    with pytest.raises(ValueError):                         # at or below the lowest reachable score
        _scan(_loci(), genome_seqs, lib, r=20, threshold=-100.0)
    with pytest.raises(ValueError):                         # neither 1 nor one per motif
        _scan(_loci(), genome_seqs, lib, r=20, threshold=[7.0, 7.0])
    M = _scan(_loci(), genome_seqs, lib, r=20, threshold=[np.inf, 7.0, 4.2], norm=False)
    assert not M["M1"].any()
    np.testing.assert_array_equal(M[["M2", "S5"]].to_numpy(),
                                  brute_counts(genome_seqs, _ROWS, 20, lib, _CUTOFFS, False)[:, 1:])


def test_scan_motif_file_errors_propagate(genome_seqs, tmp_path, jaspar_path):
    with pytest.raises(FileNotFoundError):
        gm.scan_motifs_matrix(_loci(), genome_seqs, str(tmp_path / "nope.jaspar"), r=20, workers=1)
    with pytest.raises(ValueError):
        gm.scan_motifs_matrix(_loci(), genome_seqs, jaspar_path, format="homer", r=20, workers=1)


def test_scan_progress_reaches_its_total(genome_seqs):
    calls = []
    _scan(_loci(), genome_seqs, _scan_library(), r=20, threshold=_CUTOFFS, progress=lambda d, t: calls.append((d, t)))
    assert calls and calls[-1][0] == calls[-1][1] > 0
    assert [d for d, _ in calls] == sorted(d for d, _ in calls)


def test_scan_workers_do_not_change_the_counts():
    """16 motifs over 200 windows: large enough to run in processes with workers=2."""
    rng = np.random.default_rng(5)
    chrom = "".join(rng.choice(list("ACGT"), 30_000))
    lib = load_motifs({f"R{k:02d}": rng.integers(0, 20, (6, 4)).astype(float) + 0.5 for k in range(16)})
    rows = [("chrA", c, c + 1) for c in range(100, 100 + 200 * 140, 140)]
    L = Loci.from_records(rows)
    kw = dict(r=50, pvalue=0.01, norm=False, both_strands=True)
    one = gm.scan_motifs_matrix(L, {"chrA": chrom}, lib, workers=1, **kw)
    two = gm.scan_motifs_matrix(L, {"chrA": chrom}, lib, workers=2, **kw)
    assert one.shape == (200, 16) and one.to_numpy().sum() > 0
    pd.testing.assert_frame_equal(one, two)


def test_removed_scan_functions_and_keywords_are_gone(genome_seqs):
    import genomeblocks.motifs_draw as gd
    for name in ("scan_motifs", "scan_motifs_matrix_masked", "scan_motifs_profile"):
        assert not hasattr(gm, name)
    assert not hasattr(gd, "plot_motif_heatmap") and not hasattr(gb, "plot_motif_heatmap")
    for kw in ({"verbose": False}, {"backend": "lightmotif"}, {"fasta_backend": "memory"}):
        with pytest.raises(TypeError):
            gm.scan_motifs_matrix(_loci(), genome_seqs, _scan_library(), r=20, workers=1, **kw)


def test_reexports_of_the_motif_engine():
    from genomeblocks.backends import motifs as bm
    assert gm.Library is bm.Library and gm.Block is bm.Block
    assert gm.load_motifs is bm.load_motifs and gm.write_meme is bm.write_meme


# ── compare_motifs ────────────────────────────────────────────────────────────

def _bh(p):
    """Benjamini–Hochberg step-up, by hand."""
    p = np.asarray(p, float)
    n = len(p)
    order = np.argsort(p, kind="stable")
    stepped = np.minimum.accumulate((p[order] * n / np.arange(1, n + 1))[::-1])[::-1]
    out = np.empty(n)
    out[order] = np.minimum(stepped, 1.0)
    return out


def _col(mat, m):
    return mat[m].to_numpy(float) if m in mat.columns else np.zeros(len(mat))


def _mwu(x, y, alternative):
    """scipy's Mann-Whitney U; a motif with no hit on either side is not tested."""
    from scipy.stats import mannwhitneyu
    if not x.any() and not y.any():
        return 0.0, 1.0
    res = mannwhitneyu(x, y, alternative=alternative)
    return float(res.statistic), float(res.pvalue)


def _two_matrices():
    rng = np.random.default_rng(3)
    a = pd.DataFrame({"M1": rng.poisson(2.0, 40), "M2": rng.poisson(0.5, 40), "M3": rng.poisson(1.0, 40),
                      "M5": np.zeros(40, int)})
    b = pd.DataFrame({"M2": rng.poisson(1.5, 30), "M3": rng.poisson(1.0, 30), "M4": rng.poisson(0.7, 30),
                      "M5": np.zeros(30, int)})
    return a, b


@pytest.mark.parametrize("alternative", ["two-sided", "greater", "less"])
def test_compare_motifs_equals_scipy(alternative):
    """Columns aligned by name over the union (missing = 0), U and p from scipy, p_adj by BH,
    sorted by LFC descending with a reset index."""
    a, b = _two_matrices()
    res = gm.compare_motifs(a, b, pseudo=0.2, alternative=alternative, verbose=False)
    assert list(res.columns) == ["Factor", "mean_A", "mean_B", "LFC", "U", "p", "p_adj"]
    assert sorted(res["Factor"]) == ["M1", "M2", "M3", "M4", "M5"]
    assert list(res.index) == list(range(5))
    assert (np.diff(res["LFC"].to_numpy()) <= 0).all()
    want = {}
    for m in ["M1", "M2", "M3", "M4", "M5"]:
        x, y = _col(a, m), _col(b, m)
        U, p = _mwu(x, y, alternative)
        want[m] = dict(mean_A=x.mean(), mean_B=y.mean(), LFC=np.log2((0.2 + x.mean()) / (0.2 + y.mean())), U=U, p=p)
    got = res.set_index("Factor")
    for m, w in want.items():
        for k, v in w.items():
            assert got.loc[m, k] == pytest.approx(v, rel=1e-12, abs=1e-15), (m, k)
    assert got.loc["M5", "U"] == 0 and got.loc["M5", "p"] == 1
    p = np.array([want[m]["p"] for m in want])
    np.testing.assert_allclose(got.loc[list(want), "p_adj"].to_numpy(), _bh(p), rtol=1e-12)


@pytest.mark.parametrize("ci", [0.95, 0.9])
def test_compare_motifs_weighted_presence_by_hand(ci):
    from scipy.stats import norm
    a = pd.DataFrame({"M1": [1, 0, 2, 0], "M2": [0, 0, 0, 3]})
    b = pd.DataFrame({"M1": [0, 1, 1], "M2": [1, 0, 2]})
    w = np.array([1.0, 2.0, 1.0])
    res = gm.compare_motifs(a, b, weights_b=w, ci=ci, verbose=False).set_index("Factor")
    assert list(res.columns) == ["mean_A", "mean_B", "LFC", "U", "p", "p_adj", "rate_a", "rate_b", "n_a", "n_b",
                                 "rate_ratio", "rate_ratio_low", "rate_ratio_high"]
    z = norm.ppf((1 + ci) / 2)
    n_b = w.sum() ** 2 / (w ** 2).sum()                                   # 16 / 6
    for m, ra, rb in (("M1", 0.5, 3 / 4), ("M2", 0.25, 2 / 4)):           # Σ w·[b > 0] / Σ w
        rr = ra / rb
        se = np.sqrt((1 - ra) / (ra * 4) + (1 - rb) / (rb * n_b))
        assert res.loc[m, "rate_a"] == pytest.approx(ra) and res.loc[m, "rate_b"] == pytest.approx(rb)
        assert res.loc[m, "n_a"] == 4 and res.loc[m, "n_b"] == pytest.approx(n_b)
        assert res.loc[m, "rate_ratio"] == pytest.approx(rr)
        assert res.loc[m, "rate_ratio_low"] == pytest.approx(np.exp(np.log(rr) - z * se))
        assert res.loc[m, "rate_ratio_high"] == pytest.approx(np.exp(np.log(rr) + z * se))
        assert res.loc[m, "mean_B"] == pytest.approx(b[m].mean())        # the other columns ignore the weights
    plain = gm.compare_motifs(a, b, verbose=False).set_index("Factor")
    for k in ("mean_A", "mean_B", "LFC", "U", "p", "p_adj"):
        np.testing.assert_allclose(res.loc[["M1", "M2"], k], plain.loc[["M1", "M2"], k])


def test_compare_motifs_errors():
    a, b = _two_matrices()
    with pytest.raises(ValueError):
        gm.compare_motifs(a, b, alternative="bogus", verbose=False)
    with pytest.raises(ValueError):
        gm.compare_motifs(a.iloc[:0], b, verbose=False)
    with pytest.raises(ValueError):
        gm.compare_motifs(a, b.iloc[:0], verbose=False)
    for w in (np.ones(len(b) - 1), np.r_[-1.0, np.ones(len(b) - 1)], np.r_[np.nan, np.ones(len(b) - 1)],
              np.zeros(len(b))):
        with pytest.raises(ValueError):
            gm.compare_motifs(a, b, weights_b=w, verbose=False)


def test_compare_motifs_prints_one_summary_line(capsys):
    a, b = _two_matrices()
    gm.compare_motifs(a, b, verbose=False)
    assert capsys.readouterr().out == ""
    gm.compare_motifs(a, b, verbose=True)
    assert len(capsys.readouterr().out.strip().splitlines()) == 1


# ── compare_motifs_to_ref ─────────────────────────────────────────────────────

def _groups_and_ref():
    rng = np.random.default_rng(4)
    ref = pd.DataFrame({"M1": rng.poisson(1.0, 50), "M2": rng.poisson(1.0, 50), "M3": rng.poisson(0.8, 50),
                        "M5": np.zeros(50, int)})
    g1 = pd.DataFrame({"M1": rng.poisson(3.0, 20), "M2": rng.poisson(0.6, 20), "M3": rng.poisson(0.8, 20),
                       "M5": np.zeros(20, int)})
    g2 = pd.DataFrame({"M3": rng.poisson(2.0, 25), "M2": rng.poisson(2.5, 25), "M1": rng.poisson(0.7, 25)})
    return {"g1": g1, "g2": g2}, ref


def _expected_to_ref(groups, ref, pseudo, alternative):
    names = ["M1", "M2", "M3", "M5"]
    out = pd.DataFrame({"Factor": names, "mean_ref": [_col(ref, m).mean() for m in names]})
    for g, mat in groups.items():
        means = np.array([_col(mat, m).mean() for m in names])
        tests = [_mwu(_col(mat, m), _col(ref, m), alternative) for m in names]
        out[f"mean_{g}"] = means
        out[f"LFC_{g}"] = np.log2((pseudo + means) / (pseudo + out["mean_ref"].to_numpy()))
        out[f"U_{g}"] = [t[0] for t in tests]
        out[f"p_{g}"] = [t[1] for t in tests]
        out[f"p_adj_{g}"] = _bh(out[f"p_{g}"])
    return out


@pytest.mark.parametrize("alternative", ["two-sided", "greater"])
def test_compare_motifs_to_ref_two_groups_equals_scipy(alternative):
    groups, ref = _groups_and_ref()
    res = gm.compare_motifs_to_ref(groups, ref, pseudo=0.3, alternative=alternative, verbose=False)
    want = _expected_to_ref(groups, ref, 0.3, alternative)
    want["LFC"] = want["LFC_g1"] - want["LFC_g2"]
    assert list(res.columns) == list(want.columns)
    assert list(res.index) == list(range(4)) and (np.diff(res["LFC"].to_numpy()) <= 0).all()
    got = res.set_index("Factor").loc[want["Factor"]]
    np.testing.assert_allclose(got.to_numpy(float), want.set_index("Factor").to_numpy(float), rtol=1e-12, atol=1e-15)
    assert got.loc["M5", "U_g1"] == 0 and got.loc["M5", "p_g2"] == 1


def test_compare_motifs_to_ref_one_matrix_and_three_groups():
    groups, ref = _groups_and_ref()
    res = gm.compare_motifs_to_ref(groups["g1"], ref, verbose=False)
    want = _expected_to_ref({"query": groups["g1"]}, ref, 0.1, "two-sided")
    assert list(res.columns) == list(want.columns)                         # no LFC with one group
    assert (np.diff(res["LFC_query"].to_numpy()) <= 0).all()
    got = res.set_index("Factor").loc[want["Factor"]]
    np.testing.assert_allclose(got.to_numpy(float), want.set_index("Factor").to_numpy(float), rtol=1e-12, atol=1e-15)
    three = gm.compare_motifs_to_ref({"z": groups["g2"], "y": groups["g1"], "x": groups["g2"]}, ref, verbose=False)
    assert "LFC" not in three.columns
    assert [c for c in three.columns if c.startswith("mean_")] == ["mean_ref", "mean_z", "mean_y", "mean_x"]
    assert (np.diff(three["LFC_z"].to_numpy()) <= 0).all()                 # sorted by the first group


def test_compare_motifs_to_ref_errors_and_summary_line(capsys):
    groups, ref = _groups_and_ref()
    for bad in (dict(query={}, ref=ref), dict(query=groups, ref=ref.iloc[:0]),
                dict(query={"g1": groups["g1"].iloc[:0]}, ref=ref),
                dict(query=groups, ref=ref, alternative="bogus")):
        with pytest.raises(ValueError):
            gm.compare_motifs_to_ref(verbose=False, **bad)
    gm.compare_motifs_to_ref(groups, ref, verbose=True)
    assert len(capsys.readouterr().out.strip().splitlines()) == 1          # one line for all groups


# ── bootstrap_enrichment ──────────────────────────────────────────────────────

def test_bootstrap_enrichment_recovers_a_planted_difference():
    rng = np.random.default_rng(0)
    # 'a' is rich in M1 and poor in M2, 'b' the other way round; the reference is the pool of both
    a = pd.DataFrame({"M1": rng.poisson(4.0, 200), "M2": rng.poisson(0.5, 200)})
    b = pd.DataFrame({"M1": rng.poisson(0.5, 200), "M2": rng.poisson(4.0, 200)})
    ref = pd.concat([a, b], ignore_index=True)
    res = gm.bootstrap_enrichment({"a": a, "b": b}, ref, boot=50, sample=100, seed=1)
    assert list(res.columns) == ["Factor", "mean_ref", "mean_a", "LFC_a", "mean_b", "LFC_b", "LFC"]
    res = res.set_index("Factor")
    assert list(res.index) == ["M1", "M2"]
    assert res.loc["M1", "mean_a"] == pytest.approx(a["M1"].mean(), rel=0.15)
    assert res.loc["M1", "mean_ref"] == pytest.approx(ref["M1"].mean(), rel=0.15)
    assert res.loc["M1", "LFC_a"] > 0.5 > -0.5 > res.loc["M1", "LFC_b"]       # M1 up in a, down in b
    assert res.loc["M2", "LFC_a"] < -0.5 < 0.5 < res.loc["M2", "LFC_b"]
    for g in ("a", "b"):
        np.testing.assert_allclose(res[f"LFC_{g}"], np.log2((0.1 + res[f"mean_{g}"]) / (0.1 + res["mean_ref"])))
    np.testing.assert_allclose(res["LFC"], res["LFC_a"] - res["LFC_b"])


def test_bootstrap_enrichment_is_reproducible_by_seed():
    rng = np.random.default_rng(2)
    ref = pd.DataFrame(rng.poisson(1.0, (300, 3)), columns=["M1", "M2", "M3"])
    grp = {"x": pd.DataFrame(rng.poisson(2.0, (120, 3)), columns=["M1", "M2", "M3"])}
    one = gm.bootstrap_enrichment(grp, ref, boot=20, sample=50)                 # the default seed is 0
    pd.testing.assert_frame_equal(one, gm.bootstrap_enrichment(grp, ref, boot=20, sample=50, seed=0))
    pd.testing.assert_frame_equal(gm.bootstrap_enrichment(grp, ref, boot=20, sample=50, seed=7),
                                  gm.bootstrap_enrichment(grp, ref, boot=20, sample=50, seed=7))
    other = gm.bootstrap_enrichment(grp, ref, boot=20, sample=50, seed=8)
    assert not np.allclose(one["mean_ref"], other["mean_ref"])


def test_bootstrap_enrichment_small_matrices_take_all_rows():
    """sample > rows: a warning naming the matrix and its row count, and every iteration takes
    every row, so the means are the plain column means; columns are the sorted union."""
    ref = pd.DataFrame({"M2": [0, 1, 2, 3, 4, 5], "M1": [1, 1, 0, 0, 2, 2]})
    grp = {"small": pd.DataFrame({"M1": [3, 1, 2], "M3": [1, 0, 0]})}
    with pytest.warns(UserWarning) as rec:
        res = gm.bootstrap_enrichment(grp, ref, boot=5, sample=10, pseudo=0.5, seed=3)
    text = " ".join(str(w.message) for w in rec)
    assert "small" in text and "3" in text and "6" in text
    assert list(res["Factor"]) == ["M1", "M2", "M3"]                          # by name, not by effect
    assert list(res.columns) == ["Factor", "mean_ref", "mean_small", "LFC_small"]
    np.testing.assert_allclose(res["mean_ref"], [1.0, 2.5, 0.0])
    np.testing.assert_allclose(res["mean_small"], [2.0, 0.0, 1 / 3])
    np.testing.assert_allclose(res["LFC_small"], np.log2((0.5 + np.array([2.0, 0.0, 1 / 3])) / (0.5 + np.array([1.0, 2.5, 0.0]))))


def test_bootstrap_enrichment_errors_and_progress():
    ref = pd.DataFrame({"M1": [1, 0, 2, 0]})
    with pytest.raises(ValueError):
        gm.bootstrap_enrichment({}, ref, boot=3, sample=2)
    with pytest.raises(ValueError, match="hollow"):
        gm.bootstrap_enrichment({"hollow": ref.iloc[:0]}, ref, boot=3, sample=2)
    with pytest.raises(ValueError):
        gm.bootstrap_enrichment({"g": ref}, ref.iloc[:0], boot=3, sample=2)
    with pytest.raises(TypeError):
        gm.bootstrap_enrichment({"g": ref}, ref, boot=3, sample=2, verbose=False)
    calls = []
    gm.bootstrap_enrichment({"g": ref, "h": ref}, ref, boot=4, sample=2, progress=lambda d, t: calls.append((d, t)))
    assert calls[-1] == (12, 12) and {t for _, t in calls} == {12}           # (1 + 2 groups) · boot


# ── pwm_distance_matrix, cluster_motifs ───────────────────────────────────────

_A, _C, _G, _T = np.eye(4)
#: three small motifs as (W, 4) probability rows (A C G T), loaded at 100 sites; with
#: pseudo=0 their (4, W) pwms are exactly these numbers
_M1 = np.array([_A, _C, _G])                                     # ACG
_M2 = np.array([_C, [0, 0, .5, .5], [.5, 0, 0, .5]])             # C, G|T, A|T
_M3 = np.array([_G, _G, _G])                                     # GGG
#: SW similarities with min_overlap=2, worked out by hand:
#: m1–m2: m2 one column to the right of m1, two columns C=C (2) and G vs G|T (2 − 0.5):
#:        s = 3.5 / 4 = 0.875 (the full reverse-complement overlap gives 5 / 6)
#: m1–m3: two columns, one identical: s = 2 / 4 = 0.5 on both strands
#: m2–m3: m2[0:2] against CC (reverse complement of GGG): (2 + 0.5) / 4 = 0.625
_D_HAND = np.array([[0, 0.125, 0.5], [0.125, 0, 0.375], [0.5, 0.375, 0]])


def _hand_library():
    return {"FOXA1": _M1, "FOXA2": _M2, "GATA3": _M3}


def test_pwm_distance_two_column_motifs_by_hand():
    """X = (A|C, A|T), Y = AG: forward s = (1.5 + 0.5) / 4 = 0.5; against the reverse
    complement CT: s = (1.5 + 1.5) / 4 = 0.75; D = 1 − 0.75."""
    X = np.array([[.5, .5, 0, 0], [.5, 0, 0, .5]])
    Y = np.array([_A, _G])
    D, names, pwms = gm.pwm_distance_matrix({"X": X, "Y": Y}, pseudo=0.0, min_overlap=2, workers=1)
    assert names == ["X", "Y"]
    np.testing.assert_allclose(D, [[0, 0.25], [0.25, 0]], atol=1e-12)
    np.testing.assert_allclose(pwms[0], X.T, atol=1e-12)


def test_pwm_distance_matrix_by_hand_with_offsets():
    D, names, pwms = gm.pwm_distance_matrix(_hand_library(), pseudo=0.0, min_overlap=2, workers=1)
    assert names == ["FOXA1", "FOXA2", "GATA3"]
    assert D.dtype == np.float64 and D.shape == (3, 3)
    np.testing.assert_allclose(D, _D_HAND, atol=1e-12)
    for got, want in zip(pwms, (_M1, _M2, _M3)):
        assert got.shape == (4, want.shape[0])
        np.testing.assert_allclose(got, want.T, atol=1e-12)
    assert D.flags.writeable and all(p.flags.writeable for p in pwms)            # returned arrays are yours


def test_pwm_distance_identical_and_library_input(jaspar_path):
    lib = load_motifs(jaspar_path)
    D = gm.pwm_distance_matrix({"x": lib.counts[0], "y": lib.counts[0]}, min_overlap=3, workers=1)[0]
    assert D[0, 1] == pytest.approx(0.0, abs=1e-12) and D[0, 0] == 0
    D2, names, pwms = gm.pwm_distance_matrix(jaspar_path, min_overlap=3, workers=1)
    assert names == ["M1", "M2"] and np.allclose(D2, D2.T) and (np.diag(D2) == 0).all()
    np.testing.assert_allclose(pwms[1], lib.pfm(1, 0.01))
    assert 0 < D2[0, 1] <= 1


def test_pwm_distance_narrow_motifs_warn_and_get_distance_two():
    rng = np.random.default_rng(6)
    mats = {"wide": rng.random((6, 4)) + 0.1, "narrow": rng.random((3, 4)) + 0.1}
    with pytest.warns(UserWarning, match="narrow"):
        D, _, _ = gm.pwm_distance_matrix(mats, min_overlap=5, workers=1)
    np.testing.assert_array_equal(D, [[0, 2], [2, 0]])
    with pytest.raises(TypeError):
        gm.pwm_distance_matrix(mats, min_overlap=5, workers=1, verbose=False)


def test_pwm_distance_workers_do_not_change_the_result():
    """48 motifs: 1,128 pairs, enough to run in processes with workers=2."""
    rng = np.random.default_rng(8)
    mats = {f"R{k:02d}": rng.random((int(rng.integers(5, 9)), 4)) for k in range(48)}
    one = gm.pwm_distance_matrix(mats, workers=1)
    two = gm.pwm_distance_matrix(mats, workers=2)
    np.testing.assert_array_equal(one[0], two[0])
    assert one[1] == two[1]
    np.testing.assert_allclose(one[0], one[0].T)
    assert (one[0][~np.eye(48, dtype=bool)] > 0).all() and (one[0] <= 1).all()


@pytest.mark.parametrize("method", ["average", "complete", "single"])
@pytest.mark.parametrize("cutoff", [0.1, 0.3, 0.45])
def test_cluster_motifs_equals_scipy(method, cutoff):
    from scipy.cluster.hierarchy import fcluster, linkage
    from scipy.spatial.distance import squareform
    rng = np.random.default_rng(9)
    X = rng.random((7, 3))
    D = np.sqrt(((X[:, None] - X[None]) ** 2).sum(-1)) / 2
    labels, Z = gm.cluster_motifs(D, cutoff=cutoff, linkage_method=method)
    Zw = linkage(squareform(D, checks=False), method=method)
    np.testing.assert_allclose(Z, Zw)
    np.testing.assert_array_equal(labels, fcluster(Zw, t=cutoff, criterion="distance"))


def test_cluster_motifs_hand_distances():
    labels, Z = gm.cluster_motifs(_D_HAND, cutoff=0.3)
    assert labels[0] == labels[1] != labels[2] and labels.min() == 1
    assert Z[0, 2] == pytest.approx(0.125) and Z[1, 2] == pytest.approx((0.5 + 0.375) / 2)   # average linkage
    assert len(set(gm.cluster_motifs(_D_HAND, cutoff=0.1)[0])) == 3
    assert len(set(gm.cluster_motifs(_D_HAND, cutoff=0.5)[0])) == 1
    with pytest.raises(ValueError):
        gm.cluster_motifs(np.zeros((1, 1)))


# ── archetype, archetype_from_names, build_archetypes ─────────────────────────

#: archetype of [m1, m2] (min_overlap=2): the medoid is m1 (a tie of two, first wins); m2
#: sits one column to the right; IC weights m1 = 2, m2 = (2 + 1 + 1) / 3 = 4/3, so the shared
#: G column is (2·G + 4/3·(G|T)) / (10/3) = (0, 0, 0.8, 0.2); m2's last column stands alone
_ARCH_12 = np.array([_A, _C, [0, 0, .8, .2], [.5, 0, 0, .5]]).T
_ARCH_12_FLAT = np.array([_A, _C, [0, 0, .75, .25], [.5, 0, 0, .5]]).T


def test_archetype_two_aligned_motifs_by_hand():
    got = gm.archetype([_M1.T, _M2.T], min_overlap=2)
    assert got.shape == (4, 4) and got.dtype == np.float64
    np.testing.assert_allclose(got, _ARCH_12, atol=1e-12)
    np.testing.assert_allclose(gm.archetype([_M2.T, _M1.T], min_overlap=2), _ARCH_12, atol=1e-12)
    np.testing.assert_allclose(gm.archetype([_M1.T, _M2.T], min_overlap=2, weight_by_ic=False), _ARCH_12_FLAT,
                               atol=1e-12)


def test_archetype_medoid_anchors_the_frame():
    """[m3, m1, m2]: summed distances 0.875, 0.625, 0.5, so m2 is the medoid. m1 sits one column
    left of m2 (forward); m3 goes on as CCC (reverse complement) over m2[0:2], one column left.
    Columns: A|C; C; (2·G + 4/3·(G|T) + 2·C) / (16/3); m2's A|T."""
    want = np.array([[.5, .5, 0, 0], _C, [0, .375, .5, .125], [.5, 0, 0, .5]]).T
    np.testing.assert_allclose(gm.archetype([_M3.T, _M1.T, _M2.T], min_overlap=2), want, atol=1e-12)


def test_archetype_edge_cases():
    one = gm.archetype([_M2.T], min_overlap=2)
    np.testing.assert_array_equal(one, _M2.T)
    src = _M2.T.copy()
    out = gm.archetype([src])
    out[0, 0] = 9.0
    assert src[0, 0] == 0.0                                                  # one member: a copy
    narrow = np.array([_T]).T                                                # 1 wide: no allowed alignment
    np.testing.assert_allclose(gm.archetype([_M1.T, narrow], min_overlap=2),
                               np.array([[.5, 0, 0, .5], _C, _G]).T, atol=1e-12)   # offset 0, forward
    with pytest.raises(ValueError):
        gm.archetype([])


def test_archetype_from_names(capsys):
    res = gm.archetype_from_names(_hand_library(), "fox", pseudo=0.0, min_overlap=2, verbose=False)
    assert set(res) == {"archetype", "members", "pwms"}
    assert res["members"] == ["FOXA1", "FOXA2"]
    np.testing.assert_allclose(res["archetype"], _ARCH_12, atol=1e-12)
    for got, want in zip(res["pwms"], (_M1, _M2)):
        np.testing.assert_allclose(got, want.T, atol=1e-12)
    exact = gm.archetype_from_names(_hand_library(), ["GATA3", "FOXA2"], match="exact", pseudo=0.0,
                                    min_overlap=2, verbose=False)
    assert exact["members"] == ["FOXA2", "GATA3"]                           # library order
    assert capsys.readouterr().out == ""
    gm.archetype_from_names(_hand_library(), "fox", pseudo=0.0, min_overlap=2, verbose=True)
    assert len(capsys.readouterr().out.strip().splitlines()) == 1
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", UserWarning)
        with pytest.raises(ValueError) as err:
            gm.archetype_from_names(_hand_library(), ["fox"], match="exact", verbose=False)
    assert "fox" in str(err.value) and "substring" in str(err.value)
    with pytest.raises(ValueError):
        gm.archetype_from_names(_hand_library(), "fox", match="regex", verbose=False)


def test_build_archetypes_by_hand(capsys):
    from scipy.cluster.hierarchy import fcluster, linkage
    from scipy.spatial.distance import squareform
    res = gm.build_archetypes(_hand_library(), cutoff=0.3, min_overlap=2, pseudo=0.0, workers=1, verbose=False)
    assert set(res) == {"D", "names", "pwms", "labels", "Z", "archetypes", "members"}
    np.testing.assert_allclose(res["D"], _D_HAND, atol=1e-12)
    assert res["names"] == ["FOXA1", "FOXA2", "GATA3"]
    Zw = linkage(squareform(_D_HAND, checks=False), method="average")
    np.testing.assert_allclose(res["Z"], Zw, atol=1e-12)
    labels = fcluster(Zw, t=0.3, criterion="distance")
    np.testing.assert_array_equal(res["labels"], labels)
    keys = [f"ARCH_{cid:02d}" for cid in sorted(set(labels))]
    assert list(res["archetypes"]) == keys and list(res["members"]) == keys
    pair, single = f"ARCH_{labels[0]:02d}", f"ARCH_{labels[2]:02d}"
    assert res["members"][pair] == ["FOXA1", "FOXA2"] and res["members"][single] == ["GATA3"]
    np.testing.assert_allclose(res["archetypes"][pair], _ARCH_12, atol=1e-12)
    np.testing.assert_allclose(res["archetypes"][single], _M3.T, atol=1e-12)
    assert capsys.readouterr().out == ""
    gm.build_archetypes(_hand_library(), cutoff=0.3, min_overlap=2, pseudo=0.0, workers=1, verbose=True)
    assert len(capsys.readouterr().out.strip().splitlines()) == 1


def test_build_archetypes_keys_widen_with_the_cluster_count():
    rng = np.random.default_rng(10)
    mats = {f"R{k:03d}": rng.random((5, 4)) for k in range(100)}
    res = gm.build_archetypes(mats, cutoff=1e-6, name_prefix="X", workers=1, verbose=False)
    assert list(res["archetypes"]) == [f"X_{k:03d}" for k in range(1, 101)]       # w = digits of 100
    members = [m for ms in res["members"].values() for m in ms]
    assert sorted(members) == sorted(mats)                                  # each motif in exactly one cluster
    with pytest.raises(ValueError):
        gm.build_archetypes({"only": rng.random((5, 4))}, workers=1, verbose=False)


# ── write_meme ────────────────────────────────────────────────────────────────

def test_write_meme_reads_back_with_load_motifs(tmp_path):
    pfms = {"ARCH_01": _ARCH_12, "ARCH_02": _M3.T, "half": _M1.T * 0.5}      # 'half' is not renormalised
    path = tmp_path / "a.meme"
    path.write_text("old content\n")
    gm.write_meme(pfms, path)                                                # a PathLike, overwritten
    text = path.read_text()
    assert "old content" not in text
    assert "ALPHABET= ACGT" in text and "strands: + -" in text and "0.2500" in text
    for name, m in pfms.items():
        assert f"MOTIF {name}" in text and f"letter-probability matrix: alength= 4 w= {m.shape[1]}" in text
    assert "0.800000" in text and "0.200000" in text
    lib = load_motifs(str(path), format="meme")
    assert lib.names == list(pfms)
    for i, m in enumerate(pfms.values()):
        np.testing.assert_allclose(lib.counts[i] / 100, m.T, atol=1e-6)    # 100 sites without nsites=
    gm.write_meme({"bg": _M1.T}, str(path), bg=(0.3, 0.2, 0.2, 0.3))
    text = path.read_text()
    assert "MOTIF ARCH_01" not in text and "0.3000" in text and "0.2000" in text


# ── logo_heights ──────────────────────────────────────────────────────────────

def _heights_by_hand(pfm):
    p = pfm / pfm.sum(0)
    with np.errstate(divide="ignore", invalid="ignore"):
        plogp = np.where(p > 0, p * np.log2(p), 0.0)
    ic = 2 + plogp.sum(0)
    return (p * ic).T


_LOGO = np.array([[0.7, 0.1, 0.1, 0.1], [0.0, 0.5, 0.5, 0.0], [0.25, 0.25, 0.25, 0.25],
                  [0.3, 0.6, 0.9, 1.2], [0.05, 0.05, 0.05, 0.85]]).T        # (4, 5); column 3 sums to 3


def test_logo_heights_information_content():
    H = gm.logo_heights(_LOGO)
    assert isinstance(H, pd.DataFrame) and H.shape == (5, 4)
    assert list(H.columns) == ["A", "C", "G", "T"] and isinstance(H.index, pd.RangeIndex) and H.index[0] == 0
    assert (H.dtypes == np.float64).all()
    np.testing.assert_allclose(H.to_numpy(), _heights_by_hand(_LOGO), atol=1e-12)
    np.testing.assert_allclose(H.iloc[1].to_numpy(), [0, 0.5, 0.5, 0])        # IC = 1 bit, split evenly
    np.testing.assert_allclose(H.iloc[2].to_numpy(), 0, atol=1e-12)           # uniform: no information
    assert ((H.sum(1) >= -1e-12) & (H.sum(1) <= 2 + 1e-12)).all()
    assert list(gm.logo_heights(_LOGO, alphabet="ACGU").columns) == ["A", "C", "G", "U"]
    H.iloc[0, 0] = 5.0                                                        # a new, writable frame


def test_logo_heights_equal_logomaker():
    logomaker = pytest.importorskip("logomaker")
    want = logomaker.transform_matrix(pd.DataFrame(_LOGO.T, columns=list("ACGT")), from_type="probability",
                                      to_type="information")
    np.testing.assert_allclose(gm.logo_heights(_LOGO).to_numpy(), want.to_numpy(), atol=1e-12)


@pytest.mark.parametrize("bad", [
    np.ones((3, 5)),                                      # not len(alphabet) rows
    np.ones(4),                                           # not 2-D
    np.array([[0.5, -0.1], [0.2, 0.4], [0.2, 0.4], [0.2, 0.3]]),
    np.array([[0.5, np.nan], [0.2, 0.4], [0.2, 0.4], [0.1, 0.2]]),
    np.array([[0.5, np.inf], [0.2, 0.4], [0.2, 0.4], [0.1, 0.2]]),
    np.array([[0.5, 0.0], [0.2, 0.0], [0.2, 0.0], [0.1, 0.0]]),   # a column summing to 0
])
def test_logo_heights_rejects_bad_matrices(bad):
    with pytest.raises(ValueError):
        gm.logo_heights(bad)


# ── motifs_draw ───────────────────────────────────────────────────────────────

_COLORS = {"A": "red", "C": "blue", "G": "orange", "T": "green"}
_LOGO4 = _LOGO[:, [0, 1, 3, 4]]                     # no uniform column: every column draws a glyph


@pytest.fixture
def plt():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    yield plt
    plt.close("all")


def _drawn_heights(ax, W):
    """(W, 4) letter heights read back from the glyph patches of a logo drawn with
    colors=_COLORS: the letter from the face colour, the column from the x centre."""
    from matplotlib.colors import to_rgba
    letter = {tuple(round(v, 4) for v in to_rgba(c)): k for k, c in _COLORS.items()}
    glyphs = []
    for p in ax.patches:
        ext = p.get_path().get_extents(p.get_transform() - ax.transData)
        glyphs.append((round((ext.x0 + ext.x1) / 2, 6), letter[tuple(round(v, 4) for v in p.get_facecolor())],
                       ext.height))
    xs = sorted({x for x, _, _ in glyphs})
    assert len(xs) == W
    H = np.zeros((W, 4))
    for x, k, h in glyphs:
        H[xs.index(x), "ACGT".index(k)] += h
    return H


def test_plot_archetype_draws_the_logo_heights(plt):
    import genomeblocks.motifs_draw as gd
    from matplotlib.axes import Axes
    fig, ax = plt.subplots()
    got = gd.plot_archetype(_LOGO4, ax=ax, title="FOX", colors=_COLORS)
    assert got is ax and len(fig.axes) == 1
    np.testing.assert_allclose(_drawn_heights(ax, 4), gm.logo_heights(_LOGO4).to_numpy(), atol=1e-6)
    assert ax.get_ylim() == pytest.approx((0, 2)) and ax.get_ylabel() == "bits" and ax.get_title() == "FOX"
    assert [t.get_text() for t in ax.get_xticklabels()] == ["1", "2", "3", "4"]
    own = gd.plot_archetype(_ARCH_12, colors=_COLORS, ylim=(0, 3))
    assert isinstance(own, Axes) and own.figure is not fig
    assert tuple(own.figure.get_size_inches()) == pytest.approx((2.5, 1.4))   # max(2.5, 0.35 · 4)
    assert own.get_ylim() == pytest.approx((0, 3))
    np.testing.assert_allclose(_drawn_heights(own, 4), gm.logo_heights(_ARCH_12).to_numpy(), atol=1e-6)
    wide = gd.plot_archetype(np.tile(_LOGO4, 3))
    assert tuple(wide.figure.get_size_inches()) == pytest.approx((0.35 * 12, 1.4))


def test_plot_archetypes(plt):
    import genomeblocks.motifs_draw as gd
    arch = {"ARCH_01": _M1.T, "ARCH_02": _ARCH_12, "ARCH_03": _LOGO4}
    members = {"ARCH_01": ["a"], "ARCH_02": ["a", "b", "c"], "ARCH_03": ["d", "e", "f"]}
    axes = gd.plot_archetypes(arch, members=members, ncols=2, colors=_COLORS)
    assert isinstance(axes, list) and len(axes) == 3
    order = ["ARCH_02", "ARCH_03", "ARCH_01"]                              # largest first, stable
    for ax, key in zip(axes, order):
        assert key in ax.get_title() and f"(n={len(members[key])})" in ax.get_title()
        W = arch[key].shape[1]
        np.testing.assert_allclose(_drawn_heights(ax, W), gm.logo_heights(arch[key]).to_numpy(), atol=1e-6)
    fig = axes[0].figure
    assert len(fig.axes) == 4 and all(a.figure is fig for a in axes)
    assert [a.axison for a in fig.axes if a not in axes] == [False]       # the spare panel is off
    plain = gd.plot_archetypes(arch, members=members, sort_by_size=False, colors=_COLORS)
    assert [next(k for k in arch if k in a.get_title()) for a in plain] == list(arch)
    fig2, given = plt.subplots(1, 3)
    out = gd.plot_archetypes(arch, ax=list(given), colors=_COLORS)
    assert len(out) == 3 and all(a is b for a, b in zip(out, given)) and len(fig2.axes) == 3
    for ax, key in zip(out, arch):                                         # no members: dict order
        np.testing.assert_allclose(_drawn_heights(ax, arch[key].shape[1]), gm.logo_heights(arch[key]).to_numpy(),
                                   atol=1e-6)
    with pytest.raises(ValueError):
        gd.plot_archetypes(arch, ax=list(given)[:2])


def test_plot_cluster_members(plt):
    import genomeblocks.motifs_draw as gd
    pwms = [_M1.T, _LOGO4, _M3.T]
    axes = gd.plot_cluster_members(_ARCH_12, pwms, ["m1", "logo"], archetype_title="FOX", colors=_COLORS)
    assert isinstance(axes, list) and len(axes) == 3                       # zip cuts the longer input
    assert [a.get_title() for a in axes] == ["FOX", "m1", "logo"]
    for ax, pfm in zip(axes, [_ARCH_12, _M1.T, _LOGO4]):
        np.testing.assert_allclose(_drawn_heights(ax, pfm.shape[1]), gm.logo_heights(pfm).to_numpy(), atol=1e-6)
    fig, given = plt.subplots(1, 4)
    out = gd.plot_cluster_members(_ARCH_12, pwms, ["m1", "logo", "m3"], ax=list(given), colors=_COLORS)
    assert len(out) == 4 and all(a is b for a, b in zip(out, given)) and out[0].get_title() == "ARCHETYPE"
    with pytest.raises(ValueError):
        gd.plot_cluster_members(_ARCH_12, pwms, ["m1", "logo", "m3"], ax=list(given)[:3])


def test_plot_dendrogram(plt):
    import genomeblocks.motifs_draw as gd
    from matplotlib.axes import Axes
    from matplotlib.colors import to_rgba
    from scipy.cluster.hierarchy import dendrogram
    rng = np.random.default_rng(12)
    X = rng.random((6, 3))
    D = np.sqrt(((X[:, None] - X[None]) ** 2).sum(-1)) / 2
    _, Z = gm.cluster_motifs(D)
    names = [f"motif{k}" for k in range(6)]
    fig, ax = plt.subplots()
    got = gd.plot_dendrogram(Z, names, cutoff=0.2, ax=ax, cutoff_color="purple")
    assert got is ax and len(fig.axes) == 1 and ax.get_ylabel() == "SW distance"
    leaves = dendrogram(Z, no_plot=True)["leaves"]
    assert [t.get_text() for t in ax.get_xticklabels()] == [names[i] for i in leaves]
    cut = [ln for ln in ax.get_lines() if np.allclose(ln.get_ydata(), 0.2)]
    assert len(cut) == 1 and cut[0].get_linestyle() == "--" and to_rgba(cut[0].get_color()) == to_rgba("purple")
    legend = ax.get_legend()
    assert legend is not None and any(t.get_text().startswith("cutoff=") and "0.2" in t.get_text()
                                      for t in legend.get_texts())
    own = gd.plot_dendrogram(Z, color_threshold=0, above_threshold_color="black")
    assert isinstance(own, Axes) and own.figure is not fig
    assert tuple(own.figure.get_size_inches()) == pytest.approx((14, 4))
    colours = {tuple(c) for coll in own.collections for c in coll.get_colors()}
    assert colours == {to_rgba("black")}                                    # every link above the threshold

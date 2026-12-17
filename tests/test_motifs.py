"""Motifs: reading MEME / JASPAR libraries, scanning rows with MOODS, per-motif tables."""
import numpy as np
import pytest

import genomeblocks as gb
from genomeblocks import motifs as M

MOTIF_A = "GATTACACGT"          # 10 bases, not its own reverse complement
MOTIF_B = "TTGCGCAAGG"
MOTIF_C = "CAGGTA"              # narrower than MOODS' lookahead window of 7


def revcomp(s):
    return s.translate(str.maketrans("ACGTacgt", "TGCAtgca"))[::-1]


def counts(consensus, n=100):
    m = np.zeros((len(consensus), 4))
    m[np.arange(len(consensus)), ["ACGT".index(b) for b in consensus]] = n
    return m


LIB = M.Motifs(["A", "B", "C"], [counts(MOTIF_A), counts(MOTIF_B), counts(MOTIF_C)])

# planted instances: (chrom, start, text); a '-' site is the reverse complement written on '+'
PLANTS = [
    ("chr1", 150, MOTIF_A),                 # row 0, '+'
    ("chr1", 290, MOTIF_A),                 # row 0, ends at the row's end: inside
    ("chr1", 600, revcomp(MOTIF_A)),        # row 1, '-'
    ("chr1", 695, MOTIF_A),                 # runs past row 1's end at 700: outside
    ("chr1", 800, MOTIF_A),                 # in no row
    ("chr1", 1250, MOTIF_B),                # outside row 3 (1000-1200), inside its centre +- 200
    ("chr2", 250, MOTIF_B),                 # row 2, '+'
    ("chr2", 330, revcomp(MOTIF_C)),        # row 2, '-', right before a run of N
    ("chr2", 336, "NNNN"),
    ("chr2", 370, MOTIF_C.lower()),         # row 2, '+', soft-masked
]
ROWS = [("chr1", 100, 300), ("chr1", 500, 700), ("chr2", 200, 400), ("chr1", 1000, 1200)]


@pytest.fixture(scope="module")
def fasta(tmp_path_factory):
    pytest.importorskip("MOODS")
    rng = np.random.default_rng(7)
    genome = {"chr1": list(rng.choice(list("ACGT"), 2000)), "chr2": list(rng.choice(list("ACGT"), 1500))}
    for chrom, start, text in PLANTS:
        genome[chrom][start:start + len(text)] = list(text)
    path = tmp_path_factory.mktemp("motifs") / "toy.fa"
    with open(path, "w") as f:
        for chrom, seq in genome.items():
            f.write(f">{chrom}\n")
            s = "".join(seq)
            for k in range(0, len(s), 60):
                f.write(s[k:k + 60] + "\n")
    return str(path), {k: "".join(v) for k, v in genome.items()}


def loci(rows=ROWS):
    import pandas as pd
    return gb.Loci.from_frame(pd.DataFrame(rows, columns=["chrom", "start", "end"]))


def brute(L, genome, r=None, names=("A", "B", "C"), strands="+-", p=1e-3):
    """Every window position whose score (summed column by column here) reaches MOODS' cutoff."""
    import MOODS.tools
    out = set()
    code = np.full(256, -1)
    code[np.frombuffer(b"ACGT", np.uint8)] = np.arange(4)
    for name in names:
        lo = np.array(MOODS.tools.log_odds(LIB[name].T.tolist(), [0.25] * 4, M.PSEUDOCOUNT, 2))   # (4, W)
        cut = MOODS.tools.threshold_from_p(lo.tolist(), [0.25] * 4, p)
        width = lo.shape[1]
        for strand, mat in (("+", lo), ("-", lo[::-1, ::-1])):
            if strand not in strands:
                continue
            for i, (chrom, s, e) in enumerate(zip(L.chroms, L.starts, L.ends)):
                if r is not None:
                    c = (s + e) // 2
                    s, e = max(c - r, 0), min(c + r, len(genome[chrom]))
                x = code[np.frombuffer(genome[chrom][s:e].upper().encode(), np.uint8)]
                for k in range(len(x) - width + 1):
                    b = x[k:k + width]
                    if (b >= 0).all() and mat[b, np.arange(width)].sum() >= cut:
                        out.add((i, name, chrom, int(s + k), int(s + k + width), strand))
    return out


def found(hits):
    sites, d = hits.at, hits.data
    return {(int(r), str(m), sites.chroms[s], int(sites.starts[s]), int(sites.ends[s]), sites.strand[s])
            for r, m, s in zip(d["row"], d["motif"], d["site"])}


def test_planted_sites_are_found_at_their_coordinates_and_strand_and_nowhere_else(fasta):
    path, genome = fasta
    L = loci()
    hits = M.scan(L, LIB, fasta=path, p=1e-3)
    got = found(hits)
    assert got == brute(L, genome)
    planted = {(0, "A", "chr1", 150, 160, "+"), (0, "A", "chr1", 290, 300, "+"), (1, "A", "chr1", 600, 610, "-"),
               (2, "B", "chr2", 250, 260, "+"), (2, "C", "chr2", 330, 336, "-"), (2, "C", "chr2", 370, 376, "+")}
    assert planted <= got
    assert not any(s in (695, 800, 1250) for _, _, _, s, _, _ in got)     # past a row's end, in no row
    assert isinstance(hits, M.Hits) and isinstance(hits, gb.Block) and hits.rows == "site"
    assert hits.at.assembly is L.assembly and hits.at.is_sorted
    assert len(set(zip(hits.at.starts.tolist(), hits.at.ends.tolist(), hits.at.strand.tolist()))) == len(hits.at)
    d = hits.data
    exact = [k for k, (r, m, s) in enumerate(zip(d["row"], d["motif"], d["site"]))
             if m == "A" and (int(r), hits.at.starts[s]) in ((0, 150), (0, 290), (1, 600))]
    assert len(exact) == 3 and np.allclose(np.asarray(d["score"])[exact], MOODS_max(LIB["A"]))


def MOODS_max(m):
    import MOODS.tools
    return MOODS.tools.max_score(MOODS.tools.log_odds(m.T.tolist(), [0.25] * 4, M.PSEUDOCOUNT, 2))


def test_a_window_around_the_centre_is_scanned_with_r(fasta):
    path, genome = fasta
    L = loci()
    got = found(M.scan(L, LIB, fasta=path, p=1e-3, r=200))
    assert got == brute(L, genome, r=200)
    assert (3, "B", "chr1", 1250, 1260, "+") in got


def test_names_and_strand_restrict_the_scan(fasta):
    path, genome = fasta
    L = loci()
    assert found(M.scan(L, LIB, fasta=path, p=1e-3, names=["A"])) == brute(L, genome, names=["A"])
    assert found(M.scan(L, LIB, fasta=path, p=1e-3, names="C", strand="-")) == brute(L, genome, names=["C"],
                                                                                       strands="-")
    with pytest.raises(KeyError, match="not in the library"):
        M.scan(L, LIB, fasta=path, names=["Z"])


def test_a_site_in_two_overlapping_windows_is_one_site_with_a_record_per_row(fasta):
    path, _ = fasta
    hits = M.scan(loci([("chr1", 100, 300), ("chr1", 140, 340)]), LIB, fasta=path, p=1e-3, names=["A"])
    d = hits.data
    at150 = np.flatnonzero(hits.at.starts == 150)
    assert len(at150) == 1
    assert sorted(np.asarray(d["row"])[np.asarray(d["site"]) == at150[0]].tolist()) == [0, 1]


def test_workers_give_the_same_hits(fasta):
    path, _ = fasta
    L = loci()
    one, two = M.scan(L, LIB, fasta=path, p=1e-3, workers=1), M.scan(L, LIB, fasta=path, p=1e-3, workers=2)
    assert found(one) == found(two)


def test_hits_are_records_that_meet_the_scanned_rows(fasta):
    path, _ = fasta
    L = loci()
    hits = M.scan(L, LIB, fasta=path, p=1e-5, names=["A", "B"])     # exact matches only
    assert np.flatnonzero(L.overlap_any(hits.at)).tolist() == [0, 1, 2]
    assert [r.uid for r in (L & hits)] == [L[i].uid for i in (0, 1, 2)]
    assert [r.uid for r in (L & hits.where(motif="B"))] == [L[2].uid]
    sub = hits.where(motif="A")
    assert type(sub) is M.Hits and set(sub["motif"]) == {"A"}
    assert np.array_equal((L @ hits).count(), np.bincount(hits["row"], minlength=len(L)))


MEME = """MEME version 4

ALPHABET= ACGT

strands: + -

Background letter frequencies
A 0.25 C 0.25 G 0.25 T 0.25

MOTIF M1.H14 extra words
letter-probability matrix: alength= 4 w= 2 nsites= 10
0.5 0.5 0.0 0.0
0.0 0.0 0.1 0.9
URL https://example.org/M1

MOTIF M2
letter-probability matrix: alength= 4 w= 1
0.25 0.25 0.25 0.25
"""

JASPAR = """>MA0001.1 AGL3
A  [ 0  3 ]
C  [ 94 75 ]
G  [ 1  4 ]
T  [ 2  15 ]
>MA0002.1\tRUNX1
1 2
3 4
5 6
7 8
"""


def test_meme_and_jaspar_files_are_read(tmp_path):
    (tmp_path / "a.meme").write_text(MEME)
    (tmp_path / "a.jaspar").write_text(JASPAR)
    lib = M.read_motifs(tmp_path / "a.meme")
    assert lib.names == ("M1.H14", "M2") and lib.lengths.tolist() == [2, 1]
    assert np.allclose(lib["M1.H14"], [[5, 5, 0, 0], [0, 0, 1, 9]])
    assert np.allclose(lib[1], [[25, 25, 25, 25]])                        # no nsites=: 100 sites
    jas = M.read_motifs(tmp_path / "a.jaspar")
    assert jas.names == ("MA0001.1", "MA0002.1")
    assert np.allclose(jas["MA0001.1"], [[0, 94, 1, 2], [3, 75, 4, 15]])
    assert np.allclose(jas["MA0002.1"], [[1, 3, 5, 7], [2, 4, 6, 8]])
    assert jas[["MA0002.1"]].names == ("MA0002.1",)
    with pytest.raises(ValueError, match="neither MEME"):
        (tmp_path / "x.txt").write_text("hello\n")
        M.read_motifs(tmp_path / "x.txt")


def test_summary_counts_rows_with_a_hit_and_their_best_scores():
    hits = {"motif": np.array(["A", "A", "A", "B"]), "row": np.array([0, 0, 2, 1]), "score": np.array([5.0, 7.0, 6.0, 3.0])}
    s = M.summary(hits, 4)
    assert s["motif"].tolist() == ["A", "B"]
    assert s["rows"].tolist() == [2, 1]
    assert s["share"].tolist() == [0.5, 0.25]
    assert s["best_score"].tolist() == [6.5, 3.0]                         # (7 + 6) / 2: the best of each row
    with pytest.raises(ValueError, match="n_rows"):
        M.summary(hits, 2)


def test_compare_ranks_motifs_by_signed_fisher_significance():
    a = {"motif": np.array(["A", "A", "A", "B"]), "row": np.array([0, 0, 2, 1]), "score": np.ones(4)}
    b = {"motif": np.array(["A", "C"]), "row": np.array([0, 1]), "score": np.ones(2)}
    c = M.compare(a, 4, b, 10).set_index("motif")
    assert c.loc["A", ["rows_a", "rows_b"]].tolist() == [2, 1]
    assert c.loc["A", "log2_ratio"] == pytest.approx(np.log2(5))
    # hypergeometric over 14 rows, 3 with a hit, 4 in a: pmf 120, 180, 60, 4 (/364); two-sided at 2: (60 + 4) / 364
    assert c.loc["A", "p"] == pytest.approx(64 / 364)
    assert c.loc["B", "log2_ratio"] == np.inf and c.loc["B", "p"] == pytest.approx(4 / 14)
    assert c.loc["C", "log2_ratio"] == -np.inf and c.loc["C", "p"] == pytest.approx(1.0)
    assert c["rank"].to_dict() == {"A": 1, "B": 2, "C": 3}

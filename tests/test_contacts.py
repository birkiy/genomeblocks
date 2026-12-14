"""Contacts in a Genome: the cooler reader, measure on relations, edge filters and the anchor window.

Every expected value is worked out from a dense numpy matrix of the same pixels."""
import warnings

import numpy as np
import pytest

import genomeblocks as gb
from genomeblocks.backends.cooler import is_cooler, open_cooler, write_cool
from genomeblocks.contacts import observed_over_expected, rank_cutoff

from conftest import requires

RES = 5000
SIZES = {"chr1": 103_000, "chr2": 52_500}                   # 21 and 11 bins
NB = 32


@pytest.fixture(scope="module")
def pixels():
    rng = np.random.default_rng(1)
    b1, b2, c = rng.integers(0, NB, 500), rng.integers(0, NB, 500), rng.integers(1, 50, 500)
    w = rng.uniform(0.5, 1.5, NB)
    w[3] = np.nan                                            # one bin without a balancing weight
    dense = np.zeros((NB, NB))
    np.add.at(dense, (np.minimum(b1, b2), np.maximum(b1, b2)), c)
    dense = dense + np.triu(dense, 1).T
    return b1, b2, c, w, dense


@pytest.fixture(scope="module")
def cool(tmp_path_factory, pixels):
    b1, b2, c, w, _ = pixels
    d = tmp_path_factory.mktemp("cool")
    write_cool(d / "t.cool", SIZES, RES, b1, b2, c, weight=w)
    write_cool(f"{d / 't.mcool'}::resolutions/{RES}", SIZES, RES, b1, b2, c, weight=w)
    write_cool(f"{d / 't.mcool'}::resolutions/{2 * RES}", SIZES, 2 * RES, b1 // 2, b2 // 2, c)
    return d


def _bin(chrom, mid):
    return (0 if chrom == "chr1" else 21) + min(mid // RES, 20 if chrom == "chr1" else 10)


# ── the reader ───────────────────────────────────────────────────────────

def test_pixels_are_the_stored_counts_in_either_order(cool, pixels):
    dense, w = pixels[4], pixels[3]
    i, j = (x.ravel() for x in np.meshgrid(np.arange(NB), np.arange(NB)))
    with open_cooler(cool / "t.cool") as h:
        assert h.resolution == RES and h.resolutions == [RES] and h.chroms() == SIZES and h.n_bins == NB
        assert h.columns == ["weight"]
        assert np.array_equal(h.pixels(i, j), dense[i, j])
        assert np.allclose(h.pixels(i, j, balance=True), dense[i, j] * w[i] * w[j], equal_nan=True)
        assert np.isnan(h.pixels([3], [5], balance="weight")).all()
        assert np.isnan(h.pixels([-1, 2], [4, -1])).all() and len(h.pixels([], [])) == 0
        with pytest.raises(ValueError, match="no bin-table column 'KR'"):
            h.pixels([0], [1], balance="KR")
        with pytest.raises(ValueError, match="past the last one"):
            h.pixels([0], [NB])


@requires("cooler")
def test_the_writer_and_the_reader_agree_with_cooler(cool, pixels):
    import cooler
    clr = cooler.Cooler(str(cool / "t.cool"))
    assert np.array_equal(clr.matrix(balance=False)[:], pixels[4])
    assert clr.chromsizes.to_dict() == SIZES and clr.binsize == RES
    assert cooler.fileops.list_coolers(str(cool / "t.mcool")) == [f"/resolutions/{RES}", f"/resolutions/{2 * RES}"]
    wide = cooler.Cooler(f"{cool / 't.mcool'}::resolutions/{2 * RES}").matrix(balance=False)[:]
    i, j = (x.ravel() for x in np.meshgrid(np.arange(len(wide)), np.arange(len(wide))))
    with open_cooler(cool / "t.mcool", 2 * RES) as h:
        assert np.array_equal(h.pixels(i, j), wide[i, j])


def test_resolutions_and_what_is_not_a_cooler(cool, tmp_path):
    with pytest.raises(ValueError, match="several resolutions: pass resolution= one of 5000, 10000"):
        open_cooler(cool / "t.mcool")
    with pytest.raises(ValueError, match="no resolution 1000; the file holds 5000, 10000"):
        open_cooler(cool / "t.mcool", 1000)
    with pytest.raises(ValueError, match="a matrix at 5000 bp; resolution=10000"):
        open_cooler(cool / "t.cool", 10000)
    with open_cooler(f"{cool / 't.mcool'}::resolutions/10000") as h:
        assert h.resolution == 10000 and h.resolutions == [5000, 10000] and h.n_bins == 17
    (tmp_path / "x.cool").write_text("not hdf5")
    with pytest.raises(ValueError, match="not a .cool / .mcool file"):
        open_cooler(tmp_path / "x.cool")
    with pytest.raises(FileNotFoundError):
        open_cooler(tmp_path / "none.cool")
    assert is_cooler("a.mcool") and is_cooler("a.MCOOL::resolutions/5") and not is_cooler("a.bw") and not is_cooler(3)
    with pytest.raises(ValueError, match="holds a matrix already"):
        write_cool(f"{cool / 't.mcool'}::resolutions/{RES}", SIZES, RES, [0], [1], [1])


# ── a genome with contacts ─────────────────────────────────────────────────

@pytest.fixture
def genome(cool):
    rng = np.random.default_rng(7)
    starts = np.sort(rng.choice(np.arange(0, 100_000, 100), 60, replace=False))
    cre = gb.Loci.from_records([("chr1", int(s), int(s) + 60) for s in starts[:45]]
                               + [("chr2", int(s) // 2, int(s) // 2 + 60) for s in starts[45:]]).sort()
    mid, chrom = cre.centers, cre.chroms
    rows = set()
    for i, j in np.sort(rng.integers(0, len(cre), (150, 2)), axis=1):    # a loop has no direction: one order
        if i != j:
            rows.add((chrom[i], int(mid[i]) // 1000 * 1000, int(mid[i]) // 1000 * 1000 + 1000,
                      chrom[j], int(mid[j]) // 1000 * 1000, int(mid[j]) // 1000 * 1000 + 1000))
    import pandas as pd
    frame = pd.DataFrame(sorted(rows), columns=["chrom1", "start1", "end1", "chrom2", "start2", "end2"])
    frame = frame[(frame.chrom1 != frame.chrom2) | (frame.start1 != frame.start2)].reset_index(drop=True)
    frame["score"] = np.arange(len(frame), dtype=float) + 1
    c = gb.Genome("toy")
    c["cre"] = cre
    c["loops"] = gb.Pairs.from_frame(frame)
    c["hic"] = str(cool / "t.mcool")
    c.relate("cre", "cre", by="loops")
    return c


def _edges(genome):
    e = genome.edges("cre", "cre", "loops")
    cre = genome.data("cre")
    b = np.array([_bin(c, int(m)) for c, m in zip(cre.chroms, cre.centers)])
    return e, cre, b[e["cre"].to_numpy()], b[e["cre_2"].to_numpy()]


def test_a_cooler_path_is_a_contacts_block(genome, cool):
    assert genome.blocks == {"cre": "loci", "loops": "pairs", "hic": "handle"}
    assert "handle     contacts (matrix), t.mcool" in repr(genome)
    with pytest.raises(TypeError, match="'hic' is a contacts handle: it has no rows"):
        len(genome["hic"])
    with pytest.raises(ValueError, match="key"):
        gb.Genome("x").add("hic", str(cool / "t.cool"), key="chrom")


def test_measure_on_a_relation_is_the_pixel_of_the_two_midpoints(genome, pixels):
    dense, w = pixels[4], pixels[3]
    values = genome.measure(("cre", "cre", "loops"), "hic", resolution=RES, name="contact")
    e, cre, b1, b2 = _edges(genome)
    assert np.array_equal(values, e["contact"]) and values.flags.writeable            # the values kept, returned
    assert len(e) > 50 and (e["cre"] < e["cre_2"]).all()
    assert np.array_equal(e["contact"].to_numpy(), dense[b1, b2])
    assert (b1 == b2).any() and np.isinf(e["d"]).any()                       # same-bin and trans edges are read too
    genome.measure(("cre", "cre", "loops"), "hic", resolution=RES, balance=True, name="balanced")
    assert np.allclose(genome.edges("cre", "cre", "loops")["balanced"], dense[b1, b2] * w[b1] * w[b2], equal_nan=True)
    genome.measure(("cre", "cre", "loops"), "hic", resolution=2 * RES, name="wide")
    assert not np.array_equal(genome.edges("cre", "cre", "loops")["wide"], e["contact"])
    # the edge column is summed and listed like any other
    cc = genome.cre @ genome.loops @ genome.cre
    strength = cc.sum("loops.contact").to_pandas()["loops_contact"].to_numpy()
    by_hand = np.bincount(e["cre"], e["contact"], len(cre)) + np.bincount(e["cre_2"], e["contact"], len(cre))
    assert np.allclose(strength, by_hand)
    assert "loops.contact" in cc.collect().columns and "loops.contact" in cc.columns
    # two names are the blocks' own relation: a block meets itself only through a pairs block
    with pytest.raises(ValueError, match=r"'cre' meets itself only through a pairs block \('loops'\)"):
        genome.measure(("cre", "cre"), "hic", resolution=RES, name="own")


def test_share_hands_each_pixel_out_once(genome, pixels):
    dense = pixels[4]
    genome.measure(("cre", "cre", "loops"), "hic", resolution=RES, share=True, name="hic_shared")
    e, _, b1, b2 = _edges(genome)
    key = np.minimum(b1, b2) * NB + np.maximum(b1, b2)
    n = np.bincount(key, minlength=NB * NB)[key]
    assert (n > 1).any()
    expected = np.where(b1 == b2, 0.0, dense[b1, b2] / n)
    assert np.allclose(e["hic_shared"], expected)
    apart = b1 != b2
    lo, hi = np.unique(key[apart]) // NB, np.unique(key[apart]) % NB
    assert np.isclose(e["hic_shared"].sum(), dense[lo, hi].sum())            # every pixel once


def test_measure_on_a_pairs_block_is_a_column_of_the_pairs(genome, pixels):
    dense = pixels[4]
    genome.measure("loops", "hic", resolution=RES, name="pixel")
    loops = genome.data("loops")
    anchors = loops.anchors
    b = np.array([_bin(c, int(m)) for c, m in zip(anchors.chroms, anchors.centers)])
    got = genome.loops.to_pandas()
    assert np.array_equal(got["pixel"].to_numpy(), dense[b[loops.a], b[loops.b]])
    assert len(genome.loops.where("pixel >= 20")) == int((dense[b[loops.a], b[loops.b]] >= 20).sum())


def test_rows_off_the_file_and_other_naming_styles(cool):
    c = gb.Genome("off")
    c["cre"] = gb.Loci.from_records([("chr1", 100, 200), ("chr1", 50_000, 50_100), ("chrX", 5, 50)])
    c["loops"] = gb.Pairs.from_frame({"chrom1": ["chr1", "chr1"], "start1": [0, 0], "end1": [1000, 1000],
                                      "chrom2": ["chr1", "chrX"], "start2": [50_000, 0], "end2": [51_000, 1000]})
    c["hic"] = str(cool / "t.cool")
    c.relate("cre", "cre", by="loops")
    with pytest.warns(UserWarning, match=r"1 edges of the relation 'loops' of 'cre' and 'cre' have an end on "
                                         r"chromosomes .*t\.cool lacks \(chrX\): they get NaN"):
        c.measure(("cre", "cre", "loops"), "hic", name="contact")
    assert np.isnan(c.edges("cre", "cre", "loops")["contact"]).tolist() == [False, True]
    assert (c.cre @ c.loops @ c.cre).sum("loops.contact").to_pandas()["loops_contact"].notna().all()  # NaN adds 0
    bare = gb.Genome("bare")
    bare["cre"] = gb.Loci.from_records([("1", 100, 200), ("1", 50_000, 50_100)])
    bare["loops"] = gb.Pairs.from_frame({"chrom1": ["1"], "start1": [0], "end1": [1000],
                                         "chrom2": ["1"], "start2": [50_000], "end2": [51_000]})
    bare["hic"] = str(cool / "t.cool")
    bare.relate("cre", "cre", by="loops")
    with pytest.raises(ValueError, match="another naming style"):
        bare.measure(("cre", "cre", "loops"), "hic")


def test_measuring_twice_under_one_name_is_explicit(genome, pixels):
    dense = pixels[4]
    genome["promoters"] = gb.Loci.from_records([(c, int(s) + 20, int(s) + 90) for c, s in
                                              zip(genome.data("cre").chroms[::3], genome.data("cre").starts[::3])])
    # a name of the genome is kept once: another relation takes another name
    genome.measure(("cre", "cre", "loops"), "hic", resolution=RES, name="contact")
    for overwrite in (False, True):
        with pytest.raises(ValueError, match=r"name 'contact' is kept on cre -- cre by loops; a name of the genome is "
                                             r"kept once"):
            genome.measure(("cre", "promoters", "loops"), "hic", resolution=RES, name="contact", overwrite=overwrite)
    assert "contact" not in genome.edges("cre", "promoters", "loops").columns
    genome.measure(("cre", "promoters", "loops"), "hic", resolution=RES, name="contact_cp")
    e, _, b1, b2 = _edges(genome)
    assert np.array_equal(e["contact"].to_numpy(), dense[b1, b2])
    old = (genome.cre @ genome.loops @ genome.cre).where("loops.contact >= 20")
    rows = old.rows().tolist()
    # the same relation again is a replacement: refused without the flag, before the file is opened
    for again in (dict(resolution=2 * RES), dict(resolution=RES, share=True)):
        with pytest.raises(ValueError, match=r"column 'contact' of the relation 'loops' of 'cre' and 'cre' exists; "
                                             r"pass overwrite=True"):
            genome.measure(("cre", "cre", "loops"), "hic", **again, name="contact")
    with pytest.raises(ValueError, match=r"column 'd' of the relation 'loops' of 'cre' and 'cre' exists"):
        genome.measure(("cre", "cre", "loops"), "hic", resolution=RES, name="d")
    with pytest.raises(ValueError, match="column 'contact' of the relation"):
        genome.measure(("cre", "cre", "loops"), "hic", name="contact")              # not "several resolutions"
    assert np.array_equal(genome.edges("cre", "cre", "loops")["contact"].to_numpy(), dense[b1, b2])
    genome.measure(("cre", "cre", "loops"), "hic", resolution=2 * RES, overwrite=True, name="contact")
    assert not np.array_equal(genome.edges("cre", "cre", "loops")["contact"].to_numpy(), dense[b1, b2])
    assert old.rows().tolist() == rows                                       # the old chain keeps its rows
    # a pairs block: a name its relations hold means that column, so the pairs block takes another
    with pytest.raises(ValueError, match=r"the relation 'loops' of 'cre' and 'cre' holds a column 'contact'.* A name "
                                         r"means one thing per pairs block"):
        genome.measure("loops", "hic", resolution=RES, name="contact")
    genome.measure("loops", "hic", resolution=RES, name="pixel")
    with pytest.raises(ValueError, match="column 'pixel' of block 'loops' exists; pass overwrite=True"):
        genome.measure("loops", "hic", resolution=2 * RES, name="pixel")
    with pytest.raises(ValueError, match="column 'score' of block 'loops' exists"):
        genome.measure("loops", "hic", resolution=RES, name="score")
    first = genome.loops.to_pandas()["pixel"].to_numpy()
    genome.measure("loops", "hic", resolution=2 * RES, overwrite=True, name="pixel")
    assert not np.array_equal(genome.loops.to_pandas()["pixel"].to_numpy(), first)


def test_measure_names_what_it_cannot_do(genome, bw_path):
    genome["k27"] = bw_path
    with pytest.raises(TypeError, match="stat= is an option of a signal handle"):
        genome.measure(("cre", "cre", "loops"), "hic", stat="max")
    with pytest.raises(TypeError, match="resolution= is an option of a contacts handle; 'k27' is a signal handle"):
        genome.measure("cre", "k27", resolution=RES)
    with pytest.raises(TypeError, match="flank=, min_distance= are options of a contacts handle; 'k27' is a signal"):
        genome.measure("cre", "k27", flank=0, min_distance=0)
    with pytest.raises(TypeError, match="a relation is measured with a contacts handle"):
        genome.measure(("cre", "cre", "loops"), "k27")
    with pytest.raises(TypeError, match=r"a relation \(a, b\) or a pairs block, got 'cre' \(loci\); name a relation"):
        genome.measure("cre", "hic")
    with pytest.raises(ValueError, match="several resolutions"):
        genome.measure(("cre", "cre", "loops"), "hic")
    with pytest.raises(TypeError, match="'cre' is loci, not a pairs block"):
        genome.measure(("cre", "cre", "cre"), "hic", resolution=RES)             # the third name is a pairs block
    with pytest.raises(TypeError, match=r"named \(a, b\) or \(a, b, via\)"):
        genome.measure(("cre",), "hic", resolution=RES)
    genome["genes"] = {"name": np.array(["A", "B"], object), "site": np.array([0, 1])}
    genome.relate("genes", "cre", rows="site")
    with pytest.raises(TypeError, match="between rows with positions; 'genes'"):
        genome.measure(("genes", "cre"), "hic", resolution=RES)


def _promoters(genome):
    cre = genome.data("cre")
    return gb.Loci.from_records([(c, int(s) + 20, int(s) + 90) for c, s in zip(cre.chroms[::3], cre.starts[::3])])


def _joining(genome, a, b, values):
    """{(row of a, row of b): the sum of values over the loops that join the two rows, each loop once}, by hand:
    one end of a loop overlaps the row of a and the other the row of b; a block with itself, lower row first."""
    loops, la, lb = genome.data("loops"), genome.data(a), genome.data(b)
    anchors = loops.anchors

    def meet(rows, e):
        return np.flatnonzero((rows.chroms == anchors.chroms[e]) & (rows.starts < anchors.ends[e])
                              & (anchors.starts[e] < rows.ends))
    out = {}
    for k, (e1, e2) in enumerate(zip(np.asarray(loops.a), np.asarray(loops.b))):
        pairs = {(i, j) for x, y in ((e1, e2), (e2, e1)) for i in meet(la, x) for j in meet(lb, y)}
        if a == b:
            pairs = {(min(i, j), max(i, j)) for i, j in pairs if i != j}
        for p in pairs:
            out[p] = out.get(p, 0.0) + float(values[k])
    return out


def _got(genome, a, b, column):
    e = genome.edges(a, b, "loops")
    return dict(zip(zip(e[a].tolist(), e[b if b != a else f"{b}_2"].tolist()), e[column].tolist()))


def test_a_column_kept_on_the_pairs_block_is_summed_in_every_relation_through_it(genome):
    genome["promoters"] = _promoters(genome)
    early = genome.cre @ genome.loops @ genome.promoters                     # a relation built before the measure
    v = genome.measure(genome.loops, genome.hic(resolution=RES), name="pixel")
    for a, b in (("cre", "cre"), ("cre", "promoters")):
        assert _got(genome, a, b, "pixel") == pytest.approx(_joining(genome, a, b, v))
    np.testing.assert_array_equal(early.sum("loops.pixel").column("loops_pixel"),
                                  (genome.cre @ genome.loops @ genome.promoters).sum("loops.pixel").column("loops_pixel"))
    cc = genome.cre @ genome.loops @ genome.cre
    weighted = genome.cre @ genome.loops.pixel @ genome.cre
    np.testing.assert_array_equal(weighted.sum().column("loops_pixel"), cc.sum("loops.pixel").column("loops_pixel"))
    np.testing.assert_array_equal(weighted.matrix().toarray(), cc.matrix("loops.pixel").toarray())
    e = genome.edges("cre", "cre", "loops")
    strong = e[e["pixel"] >= 20]
    assert cc.where("loops.pixel >= 20").rows().tolist() == sorted(set(strong["cre"]) | set(strong["cre_2"]))
    assert "loops.pixel" in cc.collect().columns
    again = genome.measure("loops", "hic", resolution=2 * RES, name="pixel", overwrite=True)    # replaced: new sums
    assert not np.array_equal(again, v)
    for a, b in (("cre", "cre"), ("cre", "promoters")):
        assert _got(genome, a, b, "pixel") == pytest.approx(_joining(genome, a, b, again))
    for overwrite in (False, True):                                           # one name, one meaning
        with pytest.raises(ValueError, match=r"'loops' has a column 'pixel'.* A name means one thing per pairs block"):
            genome.measure(("cre", "promoters", "loops"), "hic", resolution=RES, name="pixel", overwrite=overwrite)


def test_a_column_kept_on_a_relation_is_read_between_its_two_blocks(genome):
    genome["promoters"] = _promoters(genome)
    genome.measure(genome.cre @ genome.loops @ genome.cre, genome.hic(resolution=RES), name="hic_cc")
    cc = genome.cre @ genome.loops @ genome.cre
    weighted = genome.cre @ genome.loops.hic_cc @ genome.cre
    np.testing.assert_array_equal(weighted.matrix().toarray(), cc.matrix("loops.hic_cc").toarray())
    np.testing.assert_array_equal(weighted.sum().column("loops_hic_cc"), cc.sum("loops.hic_cc").column("loops_hic_cc"))
    elsewhere = (r"loops\.hic_cc is a column of the pairs of rows of 'cre' and 'cre' joined through 'loops', not of "
                 r"those of 'cre' and 'promoters'\. Measure it between the blocks of this join under a name of its own: "
                 r"genome\.measure\(\('cre', 'promoters', 'loops'\), 'hic', resolution=5000, name=\.\.\.\)")
    cp = genome.cre @ genome.loops @ genome.promoters
    for ask in (lambda: genome.cre @ genome.loops.hic_cc @ genome.promoters, lambda: cp.sum("loops.hic_cc"),
                lambda: cp.matrix("loops.hic_cc"), lambda: cp.where("loops.hic_cc > 1")):
        with pytest.raises(ValueError, match=elsewhere):
            ask()
    with pytest.raises(ValueError, match=r"the relation 'loops' of 'cre' and 'cre' holds a column 'hic_cc'"):
        genome.measure("loops", "hic", resolution=RES, name="hic_cc", overwrite=True)
    genome.measure(cp, genome.hic(resolution=RES), name="hic_cp")             # measured between them
    np.testing.assert_array_equal((genome.cre @ genome.loops.hic_cp @ genome.promoters).matrix().toarray(),
                                  cp.matrix("loops.hic_cp").toarray())


def test_a_kept_measurement_is_a_name_of_the_genome(genome, cool):
    genome["promoters"] = _promoters(genome)
    assert genome.measure(genome.loops, genome.hic(resolution=RES)).shape == (len(genome.data("loops")),)
    assert "pixel" not in genome and genome.measured.empty                   # without a name nothing is kept
    genome.measure(genome.loops, genome.hic(resolution=RES), name="pixel")
    genome.measure(genome.cre @ genome.loops @ genome.cre, genome.hic(resolution=RES), name="hic_cf")
    genome.measure(genome.cre @ genome.promoters, genome.hic(resolution=RES), name="near")    # their own: overlap
    assert all(n in genome for n in ("pixel", "hic_cf", "near"))
    assert list(genome.blocks) == ["cre", "loops", "hic", "promoters"]
    np.testing.assert_array_equal(genome.pixel.to_pandas()["pixel"], genome.loops.pixel.to_pandas()["pixel"])
    for kept, by_hand, weight in ((genome.hic_cf, genome.cre @ genome.loops.hic_cf @ genome.cre, "loops.hic_cf"),
                                  (genome["hic_cf"], genome.cre @ genome.loops @ genome.cre, "loops.hic_cf"),
                                  (genome.near, genome.cre @ genome.promoters, "overlap.near")):
        np.testing.assert_array_equal(kept.sum(1), np.asarray(by_hand.matrix(weight).sum(axis=1)).ravel())
        np.testing.assert_array_equal(kept.matrix().toarray(), by_hand.matrix(weight).toarray())
    assert len(genome.hic_cf.where("loops.hic_cf >= 20")) == len(
        (genome.cre @ genome.loops @ genome.cre).where("loops.hic_cf >= 20"))
    import pickle
    back = pickle.loads(pickle.dumps(genome))
    np.testing.assert_array_equal(back.hic_cf.matrix().toarray(), genome.hic_cf.matrix().toarray())
    # every clash raises before a file is read: the handle points at no file
    genome.add("gone", gb.Contacts.read(str(cool / "gone.mcool"), resolution=RES))
    for target, name, says in (("loops", "cre", "is a block of the genome"), ("loops", "hic", "is a block"),
                               (("cre", "promoters"), "hic_cf", "is kept on cre -- cre by loops"),
                               (("cre", "promoters", "loops"), "pixel", "has a column 'pixel'"),
                               ("loops", "score", "column 'score' of block 'loops' exists"),
                               ("loops", "measure", "not a name Genome uses itself"),
                               ("loops", "a.b", "a name without '.'")):
        with pytest.raises(ValueError, match=says):
            genome.measure(target, "gone", name=name)
    with pytest.raises(ValueError, match="name 'pixel' is kept on loops; .* overwrite=True replaces it on that target"):
        genome.measure(genome.cre @ genome.promoters, "gone", name="pixel", overwrite=True)
    with pytest.raises(ValueError, match=r"'near' exists: it is the measurement kept on cre -- promoters by overlap"):
        genome.add("near", _promoters(genome))
    with pytest.raises(ValueError, match=r"column 'pixel' of loops is the measurement kept as 'pixel'"):
        genome.column("loops", "pixel", np.zeros(len(genome.data("loops"))), overwrite=True)
    genome.column("cre", "by_hand", np.zeros(len(genome.data("cre"))))
    genome.column("promoters", "by_hand", np.zeros(len(genome.data("promoters"))))   # set by hand: not a name
    assert "by_hand" not in genome
    genome.add("nothing", str(cool / "gone.bw"))
    with pytest.raises(ValueError, match=r"column 'by_hand' of block 'cre' was set by hand"):
        genome.measure("cre", "nothing", name="by_hand", overwrite=True)
    assert len(genome.measured) == 5 and genome.cre.columns.count("by_hand") == 1
    with pytest.raises(TypeError, match=r"overwrite=True\) replaces a kept measurement; give its name="):
        genome.measure("loops", "hic", resolution=RES, overwrite=True)


def test_measure_takes_the_blocks_and_joins_themselves(genome):
    import pandas as pd
    genome["promoters"] = _promoters(genome)
    hic = genome.hic(resolution=RES)
    for chain, named in ((genome.loops, "loops"), (genome.cre @ genome.loops @ genome.cre, ("cre", "cre", "loops")),
                         (genome.cre @ genome.promoters, ("cre", "promoters")),
                         (genome.promoters @ genome.loops @ genome.cre, ("promoters", "cre", "loops"))):
        np.testing.assert_array_equal(genome.measure(chain, hic), genome.measure(named, "hic", resolution=RES))
    some = genome.loops.where("score > 20")                                    # some rows of one block
    np.testing.assert_array_equal(genome.measure(some, hic, share=True),
                                  genome.measure("loops", hic, share=True)[some.rows()])
    with pytest.raises(ValueError, match=r"the chain holds some rows of its block, and a kept measurement has one "
                                         r"value per row of the block\. Measure the whole block"):
        genome.measure(some, hic, name="strong")
    fix = r"a target is a block \(genome\.cre, or 'cre'\), a join of two blocks"
    for chain, why in (((genome.cre @ genome.loops @ genome.cre).where("loops.d < 5e4"), "a filtered join: measure "
                        r"the whole relation, then filter it with where\(\)"),
                       (genome.cre.where("start > 0") @ genome.loops @ genome.cre, "a filtered join"),
                       (genome.cre @ genome.loops, "a join left open after 'loops'"),
                       (genome.cre @ genome.loops @ genome.cre @ genome.promoters, "a route through 3 blocks"),
                       (genome.cre @ genome.loops.score @ genome.cre, "a join with the weight loops.score"),
                       ((genome.cre @ genome.promoters).count(), "computed")):
        with pytest.raises(ValueError, match=fix + ".*" + why):
            genome.measure(chain, hic)
    other = gb.Genome("other")
    other["cre"] = genome.data("cre")
    with pytest.raises(ValueError, match="the chain is on genome 'other'"):
        genome.measure(other.cre, hic)


def test_measured_states_the_options_read_with_their_defaults(genome, cool):
    genome["one"] = str(cool / "t.cool")
    genome.measure(("cre", "cre", "loops"), "one", name="contact")           # the file has one resolution
    genome.measure("loops", "hic", resolution=RES, share=True, name="pixel")
    m = genome.measured
    assert m[["on", "column", "handle", "kind", "resolution", "balance", "share"]].values.tolist() == [
        ["cre -- cre by loops", "contact", "one", "contacts (matrix)", RES, False, False],
        ["loops", "pixel", "hic", "contacts (matrix)", RES, False, True]]
    assert m["says"].tolist() == ["pixel of one at 5,000 between the two rows, raw",
                                  "pixel of hic at 5,000 between the two ends of each pair, each pixel shared among the "
                                  "pairs of rows in it, raw"]
    lines = repr(genome).splitlines()
    assert lines[-2:] == ["  cre -- cre  by loops", "    contact  pixel of one at 5,000 between the two rows, raw"]
    genome.measure(("cre", "cre", "loops"), "one", balance=True, overwrite=True, name="contact")
    assert genome.measured["says"].tolist()[0] == "pixel of one at 5,000 between the two rows, balanced"
    assert "    contact  pixel of one at 5,000 between the two rows, balanced" in repr(genome).splitlines()
    genome.column(("cre", "cre", "loops"), "w", np.zeros(len(genome.edges("cre", "cre", "loops"))))
    assert genome.measured["kind"].tolist() == ["contacts (matrix)", "contacts (matrix)", "set by hand"]


def test_a_contacts_handle_states_its_rule_and_the_call_wins(genome, cool, pixels):
    path, rel, w = str(cool / "t.mcool"), ("cre", "cre", "loops"), pixels[3]
    genome.add("hic5", gb.Contacts.read(path, resolution=RES))
    genome.add("hic10", gb.Contacts.read(path, resolution=2 * RES))
    genome.add("balanced", gb.Contacts.read(path, resolution=RES, balance=True))   # the same file, another rule
    raw = genome.measure(rel, "hic", resolution=RES)
    np.testing.assert_array_equal(genome.measure(rel, "hic5"), raw)                # the rule of the handle
    np.testing.assert_array_equal(genome.measure(rel, "hic5", resolution=2 * RES), genome.measure(rel, "hic10"))
    np.testing.assert_array_equal(genome.measure(rel, "balanced", balance=False), raw)     # the call wins
    genome.measure(rel, "hic5", name="raw")
    genome.measure(rel, "balanced", name="weighted")
    e, _, b1, b2 = _edges(genome)
    assert not np.array_equal(e["raw"], e["weighted"], equal_nan=True)             # two rules, two columns
    assert np.allclose(e["weighted"], e["raw"] * w[b1] * w[b2], equal_nan=True)
    lines = repr(genome).splitlines()
    assert "  hic5           handle     contacts (matrix), t.mcool, resolution 5,000" in lines
    assert "  balanced       handle     contacts (matrix), t.mcool, resolution 5,000, balance" in lines
    with pytest.raises(ValueError, match="several resolutions"):
        genome.measure(rel, "hic")                                                 # stated nowhere: the file decides
    given = gb.Contacts.read(path, resolution=RES)
    np.testing.assert_array_equal(genome.measure(rel, given), raw)
    genome.measure(rel, given, name="given")
    assert genome.measured["handle"].tolist()[-1] == "t.mcool"
    with pytest.raises(TypeError, match=r"flank= is an option of read pairs; t\.mcool is a contact matrix \(its options "
                                        r"are resolution=, balance= and share=\)"):
        gb.Contacts.read(path, flank=100)
    with pytest.raises(TypeError, match=r"resolution= is an option of a contact matrix; x\.pairs is read pairs"):
        gb.Contacts.read("x.pairs", resolution=RES)
    with pytest.raises(ValueError, match=r"gb\.Contacts\.read takes a contact matrix .* gb\.Signal\.read\(path\)"):
        gb.Contacts.read("x.bw")
    with pytest.raises(AttributeError, match="cannot be changed"):
        given.path = "other.mcool"


def test_a_handle_is_reached_from_the_genome_and_called_with_options(genome, bw_path):
    rel, h = ("cre", "cre", "loops"), genome.hic
    assert isinstance(h, gb.Contacts) and h.name == "hic" and h.rule == {}
    assert repr(h) == "<handle 'hic': contacts (matrix), t.mcool>"
    five = genome.hic(resolution=RES)
    assert five == genome["hic"](resolution=RES) and five != h and five.rule == {"resolution": RES}
    assert repr(five) == "<handle 'hic': contacts (matrix), t.mcool, resolution 5,000>"
    assert genome.hic.rule == {} and "t.mcool, resolution" not in repr(genome)     # the block keeps its own rule
    np.testing.assert_array_equal(genome.measure(rel, five), genome.measure(rel, "hic", resolution=RES))
    np.testing.assert_array_equal(genome.measure(rel, five, resolution=2 * RES),      # the call wins
                                  genome.measure(rel, "hic", resolution=2 * RES))
    genome.measure(rel, genome.hic(resolution=2 * RES), name="wide")
    row = genome.measured.iloc[-1]
    assert (row.column, row.handle, row.resolution) == ("wide", "hic", 2 * RES)
    with pytest.raises(TypeError, match=r"flank= is an option of read pairs; t\.mcool is a contact matrix"):
        genome.hic(flank=100)
    with pytest.raises(TypeError, match=r"stat= is an option of a signal handle; 'hic' is a contacts handle"):
        genome.hic(stat="max")
    with pytest.raises(TypeError, match=r"'hic' takes the options resolution=.* got 'bins'"):
        genome.hic(bins=3)
    genome["k27"] = bw_path
    np.testing.assert_array_equal(genome.profile("cre", genome.k27(r=500, stat="sum"), bins=2),
                                  genome.profile("cre", "k27", bins=2, r=500, stat="sum"))
    with pytest.raises(TypeError, match=r"resolution= is an option of a contacts handle; 'k27' is a signal handle"):
        genome.k27(resolution=RES)
    rowless = r"'hic' is a contacts handle: it has no rows; read it onto the rows of a block with genome\.measure"
    for ask in (lambda: len(genome.hic), lambda: genome.cre & genome.hic, lambda: genome.hic & genome.cre,
                lambda: genome.cre - genome.hic, lambda: genome.hic - genome.cre, lambda: genome.cre @ genome.hic,
                lambda: genome.hic @ genome.cre, lambda: genome.hic.where("x > 1"), lambda: genome.hic[0],
                lambda: list(genome.hic), lambda: genome.cre | genome.hic):
        with pytest.raises(TypeError, match=rowless):
            ask()


def test_gene_records_in_a_contacts_relation_are_read_at_their_promoters(genome):
    import pandas as pd
    cre, e = genome.data("cre"), genome.edges("cre", "cre", "loops")
    rows = list(dict.fromkeys(e["cre"].tolist()))[:3]                        # rows that a loop joins
    records = []
    for k, r in enumerate(rows):
        s, chrom = int(cre.starts[r]), cre.chroms[r]
        records += [(chrom, "gene", s + 1, s + 500, "+", f"G{k}", None, f"N{k}"),
                    (chrom, "transcript", s + 1, s + 500, "+", f"G{k}", f"T{k}", f"N{k}")]
    genome.add("genes", gb.Genes.from_frame(pd.DataFrame(records, columns=[
        "chrom", "feature", "start", "end", "strand", "gene_id", "transcript_id", "gene_name"])))
    hic = genome.hic(resolution=RES)
    v = genome.measure(("genes", "cre", "loops"), hic, name="hic_gc")
    np.testing.assert_array_equal(v, genome.measure(("promoters", "cre", "loops"), hic))
    np.testing.assert_array_equal(v, genome.measure(genome.genes @ genome.loops @ genome.cre, hic))
    np.testing.assert_array_equal(genome.edges("promoters", "cre", "loops")["hic_gc"], v)
    assert genome.measured["on"].tolist() == ["promoters -- cre by loops"]
    per_gene = (genome.genes @ genome.loops.hic_gc @ genome.cre).sum().column("loops_hic_gc")
    np.testing.assert_array_equal(per_gene,
                                  (genome.genes @ genome.loops @ genome.cre).sum("loops.hic_gc").column("loops_hic_gc"))
    at = genome.edges("genes", "promoters").sort_values("genes")["promoters"].to_numpy()
    per_promoter = (genome.promoters @ genome.loops @ genome.cre).sum("loops.hic_gc").column("loops_hic_gc")
    np.testing.assert_array_equal(per_gene, per_promoter[at])
    assert per_gene.sum() > 0


# ── edge columns and edge filters ────────────────────────────────────────

def test_a_pairs_relation_carries_the_distance_of_its_two_rows(genome):
    e, cre, _, _ = _edges(genome)
    i, j = e["cre"].to_numpy(), e["cre_2"].to_numpy()
    cis = cre.chroms[i] == cre.chroms[j]
    assert np.array_equal(e["d"].to_numpy(), np.where(cis, np.abs(cre.centers[i] - cre.centers[j]), np.inf))
    assert list(e.columns) == ["cre", "cre_2", "score", "n", "d"]


def test_where_filters_the_joined_pairs_on_their_columns(genome):
    genome.measure(("cre", "cre", "loops"), "hic", resolution=RES, name="contact")
    e, cre, _, _ = _edges(genome)
    keep = e[(e["d"] < 40_000) & (e["contact"] >= 10)]
    assert 0 < len(keep) < len(e)
    cc = genome.cre @ genome.loops @ genome.cre
    q = cc.where("loops.d < 40000 and loops.contact >= 10")
    assert sorted(q.rows()) == sorted(set(keep["cre"]) | set(keep["cre_2"]))
    assert len(q) == 2 * len(keep)                                           # each kept pair in both directions
    assert "@ loops[d < 40000 and contact >= 10] @" in repr(q).splitlines()[0]
    # one row and its filtered partners, both directions of the edge
    row = int(keep["cre"].iloc[0])
    partners = set(keep.loc[keep["cre"] == row, "cre_2"]) | set(keep.loc[keep["cre_2"] == row, "cre"])
    start = genome.cre.where(f"start == {int(cre.starts[row])}")
    assert set((start @ genome.loops @ genome.cre).where("loops.d < 40000 and loops.contact >= 10").rows()) == partners
    assert set(start.join(genome.loops, genome.cre).where("loops.d < 40000").where("loops.contact >= 10").rows()) \
        == partners
    # aggregates and routes see the kept pairs only
    n = q.count().to_pandas()["count"].to_numpy()
    assert np.array_equal(n, np.bincount(np.r_[keep["cre"], keep["cre_2"]], minlength=len(cre)))
    total = q.sum("loops.contact").to_pandas()["loops_contact"]
    assert np.allclose(total, np.bincount(np.r_[keep["cre"], keep["cre_2"]], np.r_[keep["contact"], keep["contact"]],
                                          len(cre)))
    routes = q.collect()
    assert len(routes) == 2 * len(keep) and (routes["loops.d"] < 40_000).all() and (routes["loops.contact"] >= 10).all()
    assert q.to_pandas()["loops.contact"].min() >= 10
    # trans edges are the edges at an infinite distance
    assert len(cc.where("loops.d == inf").collect()) == 2 * int(np.isinf(e["d"]).sum())
    # & and - see the kept pairs only: on the right the rows the join ends on, on the left the rows it starts from
    linked = set(keep["cre"]) | set(keep["cre_2"])
    assert set((genome.cre & q).rows()) == set((q & genome.cre).rows()) == set(q.rows("cre")) == linked
    assert set((genome.cre - q).rows()) == set((q - genome.cre).rows()) == set(range(len(cre))) - linked


def test_a_pair_filter_names_what_it_cannot_do(genome):
    cc = genome.cre @ genome.loops @ genome.cre
    with pytest.raises(ValueError, match=r"the relation 'loops' of 'cre' and 'cre' has no column 'hic'; it has "
                                         r"'score', 'n', 'd'"):
        cc.where("loops.hic > 1")
    with pytest.raises(ValueError, match="one True / False per pair"):
        cc.where("loops.d + 1")
    with pytest.raises(SyntaxError):
        cc.where("loops.d <")
    with pytest.raises(TypeError, match=r"where\(\) takes an expression string, not int"):
        cc.where(3)
    with pytest.raises(ValueError, match="names columns of the joined pairs"):
        cc.where("loops.d < 1e5 and start > 0")


# ── the anchor window ────────────────────────────────────────────────────

def test_r_meets_rows_within_a_window_of_the_end_midpoints():
    cre = gb.Loci.from_records([("chr1", 100, 200), ("chr1", 3000, 3100), ("chr1", 9000, 9100), ("chr1", 9400, 9500),
                                ("chr1", 20000, 20100), ("chr2", 100, 200)])
    #   ends: [0, 1000) mid 500;  [8000, 10000) mid 9000;  [8900, 9100) mid 9000;  [19000, 21000) mid 20000
    frame = {"chrom1": ["chr1", "chr1", "chr1"], "start1": [0, 0, 8900], "end1": [1000, 1000, 9100],
             "chrom2": ["chr1", "chr1", "chr1"], "start2": [8000, 8900, 19000], "end2": [10000, 9100, 21000],
             "score": [1.0, 2.0, 4.0]}

    def edges(r):
        c = gb.Genome("w")
        c["cre"], c["loops"] = cre, gb.Pairs.from_frame(frame)
        c.relate("cre", "cre", by="loops", r=r)
        e = c.edges("cre", "cre", "loops")
        return {(i, j): (s, n) for i, j, s, n in zip(e["cre"], e["cre_2"], e["score"], e["n"])}

    # by interval overlap: row 0 meets [0, 1000); rows 2 and 3 meet [8000, 10000), row 2 meets [8900, 9100)
    assert edges(None) == {(0, 2): (3.0, 2), (0, 3): (1.0, 1), (2, 4): (4.0, 1)}
    # r = 150: windows [350, 650), [8850, 9150), [19850, 20150); row 0 [100, 200) is outside the first
    assert edges(150) == {(2, 4): (4.0, 1)}
    # r = 400: windows [100, 900), [8600, 9400), [19600, 20400); row 3 starts at 9400 and stays outside
    assert edges(400) == {(0, 2): (3.0, 2), (2, 4): (4.0, 1)}
    # r = 3000: windows [0, 3500), [6000, 12000), [17000, 23000); rows 0 and 1 meet the first, 2 and 3 the second
    assert edges(3000) == {(0, 2): (3.0, 2), (0, 3): (3.0, 2), (1, 2): (3.0, 2), (1, 3): (3.0, 2), (2, 4): (4.0, 1),
                           (3, 4): (4.0, 1)}
    c = gb.Genome("w")
    c["cre"], c["loops"] = cre, gb.Pairs.from_frame(frame)
    for bad in (0, -5, 2.5, True):
        with pytest.raises(ValueError, match="positive number of bases"):
            c.relate("cre", "cre", by="loops", r=bad)
    with pytest.raises(ValueError, match="r= is the window around the ends of a pairs block"):
        c.relate("cre", "cre", by="overlap", r=100)


# ── relations as tables and matrices ─────────────────────────────────────

def test_a_relation_is_an_edge_table_and_a_matrix(genome):
    e = genome.edges("cre", "cre", "loops")
    n = len(genome.data("cre"))
    m = genome.matrix("cre", "cre", "loops")
    assert m.shape == (n, n) and m.nnz == 2 * len(e) and (m != m.T).nnz == 0 and m.max() == 1
    w = genome.matrix("cre", "cre", "loops", weight="score").toarray()
    assert np.array_equal(w[e["cre"], e["cre_2"]], e["score"]) and np.array_equal(w, w.T)
    with pytest.raises(ValueError, match="no edge column 'nope'"):
        genome.matrix("cre", "cre", "loops", weight="nope")
    for op in (lambda: genome.edges("cre", "cre"), lambda: genome.matrix("cre", "cre")):
        with pytest.raises(ValueError, match="meets itself only through a pairs block"):
            op()
    # a column set from outside is one value per edge, in the order of edges()
    assert genome.column(("cre", "cre", "loops"), "half", e["score"] / 2) is genome
    assert np.array_equal(genome.edges("cre", "cre", via="loops")["half"], e["score"] / 2)
    cc = genome.cre @ genome.loops @ genome.cre
    assert len(cc.where("loops.half > 20").collect()) == 2 * int((e["score"] / 2 > 20).sum())
    genome.column(("cre", "cre", "loops"), "half", np.zeros(len(e)), overwrite=True)  # replacing it refreshes the filter
    assert len(cc.where("loops.half > 20").collect()) == 0
    with pytest.raises(ValueError, match="one value per edge"):
        genome.column(("cre", "cre", "loops"), "half", [1.0])
    with pytest.raises(ValueError, match="without '.' or '`', so that where"):
        genome.column(("cre", "cre", "loops"), "a.b", np.zeros(len(e)))
    # two blocks: the columns follow the order asked for, the rows stay in edge order; overlap needs no declaration
    genome["points"] = gb.Loci.from_records([("chr1", int(s), int(s) + 1) for s in genome.data("cre").starts[:5]])
    ab, ba = genome.edges("points", "cre"), genome.edges("cre", "points")
    assert list(ab.columns) == ["points", "cre"] and list(ba.columns) == ["cre", "points"]
    assert ab["cre"].tolist() == ba["cre"].tolist() and len(ab) == 5
    assert genome.matrix("cre", "points").shape == (n, 5) and genome.matrix("points", "cre").shape == (5, n)
    genome["edges"] = genome.data("cre")                     # a name Genome uses: reached as genome["edges"]
    assert len(genome["edges"]) == n and callable(genome.edges)


# ── functions on contact columns ─────────────────────────────────────────

def test_observed_over_expected_divides_by_the_fit_on_distance():
    rng = np.random.default_rng(3)
    d = rng.integers(5_000, 2_000_000, 400).astype(float)
    value = 3e6 * d ** -0.9
    ratio, found = observed_over_expected(value, d, fit=True)
    assert np.allclose(ratio, 1.0, rtol=1e-4) and abs(found["alpha"] - 0.9) < 1e-4
    both = observed_over_expected(np.r_[2 * value, 4.0, 8.0, np.nan], np.r_[d, np.inf, np.inf, np.inf])
    assert np.allclose(both[:400], 1.0, rtol=1e-4) and both[400:].tolist() == [4 / 6, 8 / 6, 0.0]
    with pytest.warns(UserWarning, match="the power-law fit on distance failed: 2 cis edges"):
        assert observed_over_expected([1.0, 2.0, 3.0], [10.0, 20.0, np.inf]).tolist() == [0.0, 0.0, 1.0]
    with pytest.raises(ValueError, match="two 1-D arrays of one length"):
        observed_over_expected([1.0], [1.0, 2.0])


def test_rank_cutoff_keeps_the_values_beyond_the_bend():
    # 20 points, so no smoothing. Scaled to [0, 1] the slope first reaches 1 at the value 10:
    # (20 - 2) / 159 over two steps of 1 / 19 is 1.08, and one point earlier (10 - 1.93) / 159 gives 0.48.
    values = np.r_[np.linspace(1, 2, 15), [10, 20, 40, 80, 160]]
    shuffled = np.random.default_rng(0).permutation(len(values))
    cutoff, order = rank_cutoff(values[shuffled])
    assert cutoff == 5 and sorted(values[shuffled][order[:cutoff]]) == [10, 20, 40, 80, 160]
    assert values[shuffled][order].tolist() == sorted(values, reverse=True)
    assert rank_cutoff(np.r_[values, 0, -3])[0] == 5                        # only positive values are ranked
    # a steeper slope is reached later: (80 - 20) / 159 over two steps is 3.6 at 40, (160 - 80) / 159 over one 9.6 at 160
    assert rank_cutoff(values, slope=2.0)[0] == 3 and rank_cutoff(values, slope=8.0)[0] == 1
    with pytest.warns(UserWarning, match="no cut-off: 2 positive values"):
        assert rank_cutoff([0, 3, 1])[0] == 2
    with pytest.warns(UserWarning, match="the curve is flat"):
        assert rank_cutoff([2, 2, 2, 2])[0] == 0
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        assert rank_cutoff([2, 2, 2, 2], verbose=False)[0] == 0
    with pytest.raises(ValueError, match="ties must be 'split', 'keep' or 'drop'"):
        rank_cutoff(values, ties="first")
    with pytest.raises(ValueError, match="slope must be a positive number"):
        rank_cutoff(values, slope=0)


def test_ties_say_what_happens_to_equal_values_at_the_cut():
    # three 8s straddle the cut: the slope is 1 or more first at the 8 next to 40, (40 - 8) / 159 over two steps of
    # 1 / 20 is 2.0, and 0 or 0.38 at the other two
    values = np.r_[np.linspace(1, 2, 15), [8, 8, 8], [40, 80, 160]]
    shuffled = values[np.random.default_rng(1).permutation(len(values))]
    eights = np.flatnonzero(shuffled == 8)
    cutoff, order = rank_cutoff(shuffled)                                  # the default keeps the group whole
    assert cutoff == 6 and sorted(order[:cutoff]) == np.flatnonzero(shuffled >= 8).tolist()
    split, order_s = rank_cutoff(shuffled, ties="split")
    drop, order_d = rank_cutoff(shuffled, ties="drop")
    assert order_s.tolist() == order_d.tolist() == order.tolist()
    assert split == 4 and order_s[:split].tolist()[-1] == eights[0]       # split: the first 8 by row order
    assert sorted(order_d[:drop]) == np.flatnonzero(shuffled > 8).tolist()    # no 8: a threshold
    assert rank_cutoff(values)[0] == rank_cutoff(values, ties="keep")[0] == 6


def test_declaring_a_relation_does_not_drop_what_was_set_on_it():
    import pandas as pd
    c = gb.Genome("toy")
    c.add("a", gb.Loci.from_records([("chr1", 100, 200), ("chr1", 900, 1000)]))
    c.add("b", gb.Loci.from_records([("chr1", 5000, 5100), ("chr1", 150, 250)]))
    c.add("loops", gb.Pairs.from_frame(pd.DataFrame(
        [("chr1", 100, 200, "chr1", 5000, 5100)], columns=["chrom1", "start1", "end1", "chrom2", "start2", "end2"])))
    c.column(("a", "b", "loops"), "hic", [7.0])             # the relation was read from the blocks, then given a column
    with pytest.raises(ValueError, match="already holds 'hic', set or measured on it; declare a relation before"):
        c.relate("a", "b", by="loops", r=1000)
    assert c.edges("a", "b", "loops")["hic"].tolist() == [7.0]
    c.column(("a", "b"), "w", [1.0])                        # the same for the relation of their own (overlap)
    with pytest.raises(ValueError, match="already holds 'w'"):
        c.relate("a", "b", by="overlap")

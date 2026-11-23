"""Independent tests of ``View`` (reference page 05, section ``View``) and
``view.view_html`` (page 10), written from the pages only.

The data embedded in the page is a private format between ``view.py`` and its
viewer script: it is never decoded here. What the page documents is observed
through the returned objects, the documented attributes, the ``parts`` sizes,
the page text where the page fixes it (title, standalone form) and the
equality of pages built from inputs that the page says encode the same way.
"""
from __future__ import annotations

import html
import inspect
import shutil
import warnings

import numpy as np
import pandas as pd
import pytest

from genomeblocks import Architecture, Genes, Genome, Loci, Locus
from genomeblocks.view import View, view_html

CHROM_SIZES = {"chr1": 20_000, "chr2": 8_000}      # the sizes the conftest bigWigs carry
TRACK_PARTS = ("cre_values", "signal", "intervals", "points")


def _track_keys(parts):
    return [k for k in parts if k.startswith("track: ")]


def _page(v, standalone=True):
    return v.to_html(standalone)[0]


def _raw_arch(cre, pairs, w=None):
    """An Architecture over ``cre`` that was never normalised: ``ep`` holds ``w`` and ``d``."""
    A = Architecture.make(cre, pairs, r=100, verbose=False)
    A.ep["w"] = np.arange(1, A.n_links + 1, dtype=float) if w is None else np.asarray(w, float)
    return A


def _with_strength(A):
    """Set `vp["strength"]` by brute force (sum of `w` over incident edges), as `Architecture.strength` would."""
    s = np.zeros(len(A.loci))
    w = np.asarray(A.ep["w"], float)
    for k in range(A.n_links):
        s[A.src[k]] += w[k]
        s[A.tgt[k]] += w[k]
    A.vp["strength"] = s
    return A


# ── View.__init__ ─────────────────────────────────────────────────────────────

def test_init_on_architecture_aliases_its_loci_and_sets_documented_defaults(arch):
    """Catches a view that copies the loci, keeps no Architecture, or changes a default of the signature."""
    v = View(arch)
    assert v.A is arch
    assert v.L is arch.loci
    assert v.G is None
    assert list(v.samples) == []
    assert v.title == "genomeblocks view" and v.subtitle == ""
    assert v.anchor_r == 5000 and v.anchor_mode == "center" and v.gene_half == 500_000
    assert v.chrom_sizes == {}


def test_init_on_loci_has_no_architecture(cre):
    """Catches a view on bare CREs that copies them or invents an Architecture."""
    v = View(cre=cre)
    assert v.A is None
    assert v.L is cre


def test_architecture_wins_over_cre(arch):
    """Catches `cre` overriding the Architecture's vertices."""
    other = Loci.from_records([("chr1", 0, 10), ("chr2", 0, 10)])
    v = View(arch, cre=other)
    assert v.L is arch.loci and v.A is arch


def test_init_stores_genes_by_reference(cre, genes):
    """Catches a copy of the gene models (page: stored by reference)."""
    assert View(cre=cre, genes=genes).G is genes


def test_samples_dict_keeps_colours_and_names_cycle_six_colours(cre):
    """Catches a lost colour, a reordered dict, or a colour cycle of the wrong length."""
    v = View(cre=cre, samples={"a": "#111111", "b": "#222222"})
    assert [tuple(s) for s in v.samples] == [("a", "#111111"), ("b", "#222222")]
    names = [f"s{i}" for i in range(7)]
    v = View(cre=cre, samples=names)
    assert [s[0] for s in v.samples] == names
    colours = [s[1] for s in v.samples]
    assert all(isinstance(c, str) and c for c in colours)
    assert len(set(colours[:6])) == 6                 # six distinct colours
    assert colours[6] == colours[0]                   # then the cycle starts again


def test_chrom_sizes_read_from_dict_path_and_genome(cre, sizes_path):
    """Catches a `chrom_sizes` that is not read through read_sizes (path, Genome) or is mangled."""
    assert View(cre=cre, chrom_sizes=dict(CHROM_SIZES)).chrom_sizes == CHROM_SIZES
    assert View(cre=cre, chrom_sizes=sizes_path).chrom_sizes == CHROM_SIZES
    assert View(cre=cre, chrom_sizes=Genome.from_sizes(CHROM_SIZES)).chrom_sizes == CHROM_SIZES


def test_init_errors(cre):
    """Catches a view built on nothing, on a frame, or on rows that are not genome-sorted."""
    with pytest.raises(ValueError):
        View()
    with pytest.raises(TypeError, match=r"Loci\.make") as e:
        View(cre=cre.to_pandas())
    assert "Loci.from_frame" in str(e.value)
    with pytest.raises(TypeError, match=r"Loci\.make"):
        View(cre=[("chr1", 0, 10)])
    with pytest.raises(ValueError, match="sort"):
        View(cre=Loci.from_records([("chr1", 500, 600), ("chr1", 100, 200)]))
    with pytest.raises(ValueError, match="sort"):          # natural order: chr2 before chr10
        View(cre=Loci.from_records([("chr10", 0, 10), ("chr2", 0, 10)]))
    v = View(cre=Loci.from_records([("chr2", 0, 10), ("chr10", 0, 10)]))
    assert len(v.L) == 2


# ── track methods: chaining, what each adds, call-time errors ────────────────

def _points_frame():
    return pd.DataFrame({"chromosome": ["chr1", "chr1", "chr2", "chr1"],
                         "start": [100, 3000, 500, 9000], "end": [300, 3200, 700, 9400],
                         "log2": [0.5, -1.0, 2.0, 0.25]})


def test_every_track_method_returns_the_same_view(cre, pairs, genes, bw_path):
    """Catches a builder method that returns a copy or None instead of `self`."""
    A = _raw_arch(cre, pairs)
    v = View(A, genes=genes)
    vals = np.arange(len(cre), dtype=float)
    assert v.anchor_profile() is v
    assert v.cre_values("vals", vals) is v
    assert v.signal("sig", bw_path) is v
    assert v.intervals("iv", cre) is v
    assert v.points("pt", _points_frame()) is v
    assert v.cres() is v
    assert v.loops() is v
    assert v.genes() is v
    assert v.region("r", "chr1:1,000-2,000") is v
    assert v.mark("m", "chr1", 1500) is v
    assert v.hubs(vals) is v


def test_each_track_method_counts_as_a_track_for_the_default_figure(cre, pairs, genes, bw_path):
    """Catches a track method that adds nothing, so to_html appends the default figure on top of it."""
    A = _with_strength(_raw_arch(cre, pairs))
    assert "track: node strength" in View(A).to_html()[1]          # the default figure, as a baseline
    vals = np.ones(len(cre))
    for add in (lambda v: v.anchor_profile(), lambda v: v.cre_values("x", vals),
                lambda v: v.signal("x", bw_path), lambda v: v.intervals("x", cre),
                lambda v: v.points("x", _points_frame()), lambda v: v.cres(),
                lambda v: v.loops(), lambda v: v.genes()):
        v = add(View(A, genes=genes))
        assert "track: node strength" not in v.to_html()[1]


def test_anchor_profile_needs_an_architecture(cre):
    """Catches anchor_profile silently drawing nothing on a view of bare CREs (Part 4.4)."""
    with pytest.raises(ValueError):
        View(cre=cre).anchor_profile()


def test_cre_values_length_must_match_rows(cre):
    """Catches a value array of the wrong length accepted at call time (request 1.5)."""
    v = View(cre=cre)
    with pytest.raises(ValueError, match="acc") as e:
        v.cre_values("acc", np.ones(len(cre) + 1))
    assert str(len(cre)) in str(e.value) and str(len(cre) + 1) in str(e.value)
    with pytest.raises(ValueError, match="S2") as e:
        v.cre_values("acc", {"S1": np.ones(len(cre)), "S2": np.ones(3)})
    assert "acc" in str(e.value) and "3" in str(e.value) and str(len(cre)) in str(e.value)


def test_cre_values_dict_appends_unknown_samples(cre):
    """Catches unknown sample keys not added to `samples`, or known ones added twice."""
    v = View(cre=cre, samples=["S1"]).cre_values("x", {"S1": np.ones(len(cre)), "S9": np.zeros(len(cre))})
    assert [s[0] for s in v.samples] == ["S1", "S9"]


def test_cre_values_are_captured_at_call_time(cre):
    """Catches a caller array aliased by the view: its later edits must not reach the page."""
    vals = np.linspace(0.0, 3.0, len(cre))
    held = vals.copy()
    v = View(cre=cre).cre_values("x", held)
    held[:] = 99.0
    assert _page(v) == _page(View(cre=cre).cre_values("x", vals))


def test_cre_values_are_encoded_as_float32(cre):
    """Catches values encoded at another precision: values equal as float32 give the same page."""
    vals = np.linspace(1.0, 7.0, len(cre))
    nudged = vals * (1 + 1e-12)
    assert np.array_equal(vals.astype(np.float32), nudged.astype(np.float32))
    assert _page(View(cre=cre).cre_values("x", vals)) == _page(View(cre=cre).cre_values("x", nudged))
    assert _page(View(cre=cre).cre_values("x", vals)) != _page(View(cre=cre).cre_values("x", vals + 1))


def test_signal_dict_appends_unknown_samples(cre, bw_path, bw2_path):
    """Catches bigWig sample keys not added to `samples`."""
    v = View(cre=cre, samples=["S1"]).signal("sig", {"S1": bw_path, "S2": bw2_path})
    assert [s[0] for s in v.samples] == ["S1", "S2"]


def test_signal_reads_nothing_before_encoding(tmp_path, cre, bw_path):
    """Catches a bigWig opened at `signal(...)`: the file only has to exist at to_html."""
    path = tmp_path / "later.bw"
    v = View(cre=cre).signal("sig", str(path))          # no file yet: no error here
    with pytest.raises(Exception):
        v.to_html()
    shutil.copy(bw_path, path)
    parts = v.to_html()[1]
    assert "track: sig" in parts and parts["track: sig"] > 0


def test_signal_takes_a_path_a_pathlike_a_handle_and_a_pybigtools_reader(cre, bw_path):
    """Catches a bigWig source form refused, read differently, or a caller's reader closed by the view."""
    import pathlib
    import pybigtools
    from genomeblocks.backends.bigwig import PyBigToolsHandle
    want = _page(View(cre=cre).signal("sig", bw_path))
    assert _page(View(cre=cre).signal("sig", pathlib.Path(bw_path))) == want
    assert _page(View(cre=cre).signal("sig", PyBigToolsHandle(bw_path))) == want
    reader = pybigtools.open(bw_path, "r")
    try:
        assert _page(View(cre=cre).signal("sig", reader)) == want
        assert len(list(reader.records("chr1"))) == 199       # left open: still readable
    finally:
        reader.close()


def test_signal_path_is_reopened_on_every_encode(cre, bw_path):
    """Catches a path opened once and closed by the first to_html."""
    v = View(cre=cre).signal("sig", bw_path)
    first = v.to_html()
    assert v.to_html() == first


def test_signal_naming_style_mismatch_raises_at_encode(bw_path):
    """Catches bigWig chromosomes in another naming style read as empty instead of raising (request 1.1)."""
    L = Loci.from_records([("1", 900, 1100), ("1", 4900, 5100)])
    v = View(cre=L).signal("sig", bw_path)                     # nothing read yet
    with pytest.raises(ValueError, match="rename_chroms"):
        v.to_html()


def test_signal_warns_once_per_bigwig_for_missing_chromosomes(bw_path, bw2_path):
    """Catches view chromosomes absent from a bigWig skipped silently, or warned per chromosome."""
    L = Loci.from_records([("chr1", 900, 1100), ("chr3", 0, 100), ("chr4", 0, 100)])
    v = View(cre=L).signal("sig", {"A": bw_path, "B": bw2_path})
    with warnings.catch_warnings(record=True) as rec:
        warnings.simplefilter("always")
        parts = v.to_html()[1]
    user = [w for w in rec if issubclass(w.category, UserWarning)]
    assert len(user) == 2
    assert all("2" in str(w.message) for w in user)            # chr3 and chr4: the count
    assert parts["track: sig"] > 0


def test_signal_fine_bins_only_inside_regions(cre, bw_path):
    """Catches fine bins embedded without regions, or regions not widening the signal track."""
    def size(v):
        return v.to_html()[1]["track: sig"]
    plain = size(View(cre=cre, chrom_sizes=CHROM_SIZES).signal("sig", bw_path))
    one = size(View(cre=cre, chrom_sizes=CHROM_SIZES).signal("sig", bw_path).region("a", "chr1:5000-6000"))
    twice = size(View(cre=cre, chrom_sizes=CHROM_SIZES).signal("sig", bw_path)
                 .region("a", "chr1:5000-6000").region("b", "chr1:5000-6000"))
    assert one > plain
    assert twice == one                                        # union of regions, deduplicated


def test_signal_bin_sizes_move_the_track_size(cre, bw_path):
    """Catches `bin_size` / `genome_bin` ignored."""
    def size(**kw):
        v = View(cre=cre, chrom_sizes=CHROM_SIZES).signal("sig", bw_path, **kw).region("a", "chr1:5000-6000")
        return v.to_html()[1]["track: sig"]
    assert size(bin_size=10) > size(bin_size=50) > size(bin_size=1000)
    assert size(genome_bin=100) > size(genome_bin=20_000)


def test_chrom_sizes_extents_and_their_fallback_order(cre, sizes_path):
    """Catches explicit sizes ignored, read differently per input form, or `L.genome` sizes skipped."""
    explicit = View(cre=cre, chrom_sizes=CHROM_SIZES).to_html()
    assert View(cre=cre, chrom_sizes=sizes_path).to_html() == explicit
    assert View(cre=cre, chrom_sizes=Genome.from_sizes(CHROM_SIZES)).to_html() == explicit
    assert View(cre=cre).to_html()[0] != explicit[0]            # cre's Genome holds no sizes: max end + 250 kb
    sized = Loci.from_records([(c, int(s), int(e)) for c, s, e in zip(cre.chroms, cre.starts, cre.ends)],
                              genome=Genome.from_sizes(CHROM_SIZES))
    assert View(cre=sized).to_html() == explicit                # second fallback: L.genome.size(c)


def test_intervals_accept_only_loci_or_bool_masks(cre):
    """Catches frames, lists or integer arrays taken as interval rows (no `as_loci` any more)."""
    v = View(cre=cre)
    for bad in (cre.to_pandas(), [True] * len(cre), np.ones(len(cre), dtype=int), "peaks.bed",
                {"S1": cre.to_pandas()}):
        with pytest.raises(TypeError, match=r"Loci\.make"):
            v.intervals("iv", bad)
    mask = np.zeros(len(cre), dtype=bool)
    mask[[0, 3]] = True
    assert v.intervals("m", mask) is v and v.intervals("l", cre) is v
    assert _track_keys(v.to_html()[1]) == ["track: m", "track: l"]


def test_intervals_key_handling_for_samples(cre):
    """Catches the four documented key rules of `intervals` mixed up."""
    mask = np.ones(len(cre), dtype=bool)
    v = View(cre=cre, samples=["S1"])
    v.intervals("plain", cre)                                   # no dict: no sample
    assert [s[0] for s in v.samples] == ["S1"]
    v.intervals("known", {"S1": mask})                          # known key: that sample
    assert [s[0] for s in v.samples] == ["S1"]
    v.intervals("new", {"S7": mask})                            # unknown key, no colour: new sample
    assert [s[0] for s in v.samples] == ["S1", "S7"]
    v.intervals("label", {"row label": cre}, color="#ff0000")   # unknown key with colour: plain label
    assert [s[0] for s in v.samples] == ["S1", "S7"]


def test_intervals_drop_outside_chromosomes_resort_and_widen_empty_rows(cre):
    """Catches rows off the view kept, series left unsorted, or zero-length rows drawn with length 0."""
    base = [("chr1", 100, 400), ("chr1", 3000, 3001), ("chr2", 50, 90)]
    want = _page(View(cre=cre).intervals("iv", Loci.from_records(base)))
    off_view = Loci.from_records(base + [("chr9", 0, 100), ("chrX", 5, 50)])
    assert _page(View(cre=cre).intervals("iv", off_view)) == want
    unsorted = Loci.from_records(base[::-1])
    assert _page(View(cre=cre).intervals("iv", unsorted)) == want
    empty = Loci.from_records([("chr1", 100, 400), ("chr1", 3000, 3000), ("chr2", 50, 90)])
    assert _page(View(cre=cre).intervals("iv", empty)) == want


def test_points_missing_column_raises_at_call(cre):
    """Catches a missing column found only at encode time."""
    v = View(cre=cre)
    with pytest.raises(KeyError):
        v.points("pt", _points_frame(), value="nope")
    with pytest.raises(KeyError):
        v.points("pt", _points_frame().rename(columns={"chromosome": "chr"}))


def test_points_read_paths_immediately_and_equal_to_the_frame(tmp_path, cre):
    """Catches a TSV path refused (pathlib.Path included), read lazily, or read with other values."""
    df = _points_frame()
    path = tmp_path / "cn.tsv"
    df.to_csv(path, sep="\t", index=False)
    want = _page(View(cre=cre).points("pt", df))
    v_str = View(cre=cre).points("pt", str(path))
    v_path = View(cre=cre).points("pt", path)
    path.unlink()                                               # read at the call: the file may go
    assert _page(v_str) == want
    assert _page(v_path) == want


def test_points_position_finite_values_and_order(cre):
    """Catches the position not `(start + end) // 2`, non-finite rows kept, or series left unsorted."""
    df = _points_frame()
    want = _page(View(cre=cre).points("pt", df))
    mid = pd.DataFrame({"chromosome": df.chromosome, "start": (df.start + df.end) // 2, "log2": df.log2})
    assert _page(View(cre=cre).points("pt", mid)) == want      # no `end` column: position = start
    extra = pd.concat([df, pd.DataFrame({"chromosome": ["chr1", "chr2"], "start": [50, 60],
                                         "end": [70, 80], "log2": [np.nan, np.inf]})], ignore_index=True)
    assert _page(View(cre=cre).points("pt", extra)) == want
    assert _page(View(cre=cre).points("pt", df.iloc[::-1].reset_index(drop=True))) == want


def test_points_are_captured_at_call_time(cre):
    """Catches a frame read at encode time: edits after the call must not reach the page."""
    df = _points_frame()
    want = _page(View(cre=cre).points("pt", df.copy()))
    held = df.copy()
    v = View(cre=cre).points("pt", held)
    held["log2"] = 100.0
    assert _page(v) == want


def test_points_dict_appends_unknown_samples_and_custom_columns(cre):
    """Catches unknown sample keys not added, or the column-name arguments ignored."""
    df = _points_frame()
    v = View(cre=cre, samples=["S1"]).points("pt", {"S1": df, "S3": df})
    assert [s[0] for s in v.samples] == ["S1", "S3"]
    renamed = df.rename(columns={"chromosome": "c", "start": "s", "end": "e", "log2": "y"})
    assert (_page(View(cre=cre).points("pt", renamed, chrom="c", start="s", end="e", value="y"))
            == _page(View(cre=cre).points("pt", df)))


def test_points_chromosomes_extend_the_view(cre):
    """Catches point chromosomes not counted towards the 256-chromosome limit of the uint8 codes."""
    L = Loci.from_records([(f"chr{i}", 0, 10) for i in range(1, 251)])
    df = pd.DataFrame({"chromosome": [f"chrP{i}" for i in range(10)], "start": np.arange(10) * 100,
                       "end": np.arange(10) * 100 + 50, "log2": np.ones(10)})
    View(cre=L).points("pt", df.head(6)).to_html()             # 256 chromosomes: fine
    with pytest.raises(ValueError):
        View(cre=L).points("pt", df).to_html()                 # 260 chromosomes


def test_more_than_256_view_chromosomes_raise_at_encode():
    """Catches chromosome codes wrapping silently in uint8 (Part 4.4)."""
    View(cre=Loci.from_records([(f"chr{i}", 0, 10) for i in range(1, 257)])).to_html()
    v = View(cre=Loci.from_records([(f"chr{i}", 0, 10) for i in range(1, 258)]))    # built fine
    with pytest.raises(ValueError):
        v.to_html()


def test_loops_needs_an_architecture_and_an_existing_column(cre, pairs):
    """Catches loops accepted without edges, or a missing edge column found late."""
    with pytest.raises(ValueError):
        View(cre=cre).loops()
    with pytest.raises(KeyError):
        View(_raw_arch(cre, pairs)).loops("n")                 # never normalised: no `n`
    with pytest.raises(KeyError):
        View(_raw_arch(cre, pairs)).loops({"S1": "w", "S2": "nope"})


def test_loops_default_score_is_the_raw_contact_column(cre, pairs):
    """Catches `loops()` drawing `n` (2.0.1's default) instead of the raw contacts `w`."""
    A = _raw_arch(cre, pairs).normalize(verbose=False)
    w, n = np.array(A.ep["w"]), np.array(A.ep["n"])
    want = _page(View(A).loops())
    assert want == _page(View(A).loops("w"))
    A.ep["n"] = n * 7 + 1                                       # another `n`: the default page does not move
    assert _page(View(A).loops()) == want
    A.ep["n"] = n
    A.ep["w"] = w * 3 + 1                                       # another `w`: it does
    assert _page(View(A).loops()) != want


def test_edges_without_loops_call_use_w(cre, pairs):
    """Catches edges embedded with `ep["n"]` when present (2.0.1) rather than `ep["w"]`."""
    A = _raw_arch(cre, pairs).normalize(verbose=False)
    w, n = np.array(A.ep["w"]), np.array(A.ep["n"])
    want = View(A).cres().to_html()
    A.ep["n"] = n * 7 + 1
    assert View(A).cres().to_html() == want
    A.ep["w"] = w * 3 + 1
    assert View(A).cres().to_html()[0] != want[0]


def test_default_figure_on_a_graph_that_was_never_normalised(cre, pairs):
    """Catches the default figure reading `ep["n"]` and raising KeyError without `normalize`."""
    A = _raw_arch(cre, pairs)
    assert "n" not in A.ep
    page, parts = View(A).to_html()
    assert set(parts) == {"CREs", "edges", "viewer (js + css)", "total"}


def test_loops_scores_are_captured_and_the_last_call_wins(cre, pairs):
    """Catches scores read at encode time, or a second `loops` call not replacing the view-wide set."""
    A = _raw_arch(cre, pairs).normalize(verbose=False)
    w = np.array(A.ep["w"])
    want = _page(View(A).loops("w"))
    v = View(A).loops("w")
    A.ep["w"] = w + 5
    assert _page(v) == want                                     # captured at the call
    A.ep["w"] = w
    assert _page(View(A).loops("n").loops("w")) == _page(View(A).loops("w").loops("w"))
    assert _page(View(A).loops("n").loops("w")) != _page(View(A).loops("n").loops("n"))


def test_loops_dict_appends_unknown_samples(cre, pairs):
    """Catches per-sample score keys not added to `samples`."""
    A = _raw_arch(cre, pairs)
    A.ep["w2"] = np.array(A.ep["w"]) * 2
    v = View(A, samples=["S1"]).loops({"S1": "w", "S2": "w2"})
    assert [s[0] for s in v.samples] == ["S1", "S2"]


def test_genes_track_needs_genes(cre, genes):
    """Catches a genes track accepted on a view built without gene models."""
    with pytest.raises(ValueError):
        View(cre=cre).genes()
    assert "genes" in View(cre=cre, genes=genes).genes().to_html()[1]


# ── region, mark, hubs ────────────────────────────────────────────────────────

GTF_TSS = """\
chr1\tx\tgene\t1001\t9000\t.\t+\t.\tgene_id "GX"; gene_name "GX"; gene_type "protein_coding";
chr1\tx\ttranscript\t3001\t9000\t.\t+\t.\tgene_id "GX"; transcript_id "TX"; gene_name "GX";
chr1\tx\texon\t3001\t9000\t.\t+\t.\tgene_id "GX"; transcript_id "TX"; exon_number "1";
chr1\tx\tgene\t12001\t19000\t.\t-\t.\tgene_id "GY"; gene_name "GY"; gene_type "lncRNA";
chr1\tx\ttranscript\t12001\t17000\t.\t-\t.\tgene_id "GY"; transcript_id "TY"; gene_name "GY";
chr1\tx\texon\t12001\t17000\t.\t-\t.\tgene_id "GY"; transcript_id "TY"; exon_number "1";
"""


@pytest.fixture
def tss_genes(tmp_path):
    """Two genes whose only transcript starts away from the gene record's start."""
    p = tmp_path / "tss.gtf"
    p.write_text(GTF_TSS)
    return Genes.make(str(p))


def test_region_locus_forms_encode_alike(cre):
    """Catches a Locus, a LocusView, kb units or thousands separators parsed differently from the plain string."""
    want = _page(View(cre=cre).region("r", "chr1:1000-5000"))
    for locus in ("chr1:1,000-5,000", "chr1:1-5 kb", Locus("chr1", 1000, 5000)):
        assert _page(View(cre=cre).region("r", locus)) == want
    view_row = Loci.from_records([("chr1", 1000, 5000)])[0]        # a LocusView is a Locus
    assert _page(View(cre=cre).region("r", view_row)) == want
    label_only = _page(View(cre=cre).region("chr1:1000-5000"))    # the label is the locus
    assert label_only == _page(View(cre=cre).region("chr1:1000-5000", "chr1:1000-5000"))
    assert label_only != _page(View(cre=cre).region("chr1:1000-5000", "chr1:1000-6000"))


def test_region_two_loci_as_string_or_list(cre):
    """Catches the two-locus string and the list of two encoded differently (split view)."""
    want = _page(View(cre=cre).region("split", "chr1:0-5 kb chr2:1-6 kb"))
    assert _page(View(cre=cre).region("split", ["chr1:0-5000", "chr2:1000-6000"])) == want
    assert _page(View(cre=cre).region("split", [Locus("chr1", 0, 5000), "chr2:1-6 kb"])) == want
    assert _page(View(cre=cre).region("split", "chr1:0-5000")) != want


def test_region_rejects_tuples_and_other_types_at_call(cre):
    """Catches the 2.0.1 tuple form still accepted, or a bad type found only at encode time."""
    v = View(cre=cre)
    for bad in (("chr1", 0, 5000), 5000, {"chrom": "chr1"}):
        with pytest.raises(TypeError):
            v.region("r", bad)


def test_region_parsing_is_deferred_to_encode(tmp_path, cre):
    """Catches an unparseable locus raising at the call, or not raising at to_html / save."""
    v = View(cre=cre).region("MYC")                                # no genes: the label is the locus
    with pytest.raises(ValueError, match="cannot parse region"):
        v.to_html()
    with pytest.raises(ValueError, match="cannot parse region"):
        v.save(str(tmp_path / "v.html"))


def test_region_unknown_gene_raises_at_call(cre, genes):
    """Catches an unknown gene found only at encode time."""
    with pytest.raises(KeyError):
        View(cre=cre, genes=genes).region("x", gene="NO_SUCH_GENE")


def test_region_gene_window_is_representative_tss_plus_minus_gene_half(cre, tss_genes):
    """Catches the window centred on the gene record's start (2.0.1) instead of the transcript's TSS."""
    def page(*args, **kw):
        return _page(View(cre=cre, genes=tss_genes, gene_half=500).region("g", *args, **kw))
    # GX: + strand, transcript starts at 3000 (0-based); the gene record at 1000
    assert page(gene="GX") == page("chr1:2500-3500", gene="GX")
    assert page(gene="GX") != page("chr1:500-1500", gene="GX")
    # GY: - strand, transcript [12000, 17000): TSS = end - 1 = 16999; the gene record's would be 18999
    assert page(gene="GY") == page("chr1:16499-17499", gene="GY")


def test_region_gene_window_start_clipped_at_zero(cre, tss_genes):
    """Catches a negative window start for a gene near the chromosome start."""
    v = View(cre=cre, genes=tss_genes, gene_half=5_000)
    want = _page(View(cre=cre, genes=tss_genes, gene_half=5_000).region("g", "chr1:0-8000", gene="GX"))
    assert _page(v.region("g", gene="GX")) == want


def test_mark_position_is_an_int_and_chrom_is_not_validated(cre):
    """Catches a float position embedded as given, or a mark on an unknown chromosome refused."""
    assert _page(View(cre=cre).mark("m", "chr1", 1500.9)) == _page(View(cre=cre).mark("m", "chr1", 1500))
    assert _page(View(cre=cre).mark("m", "chr1", 1500)) != _page(View(cre=cre).mark("m", "chr1", 1600))
    v = View(cre=cre).mark("m", "chrNotInView", 10)
    assert _page(v) != _page(View(cre=cre))


def test_hubs_length_must_match_rows(cre):
    """Catches a hub value array of the wrong length accepted (Part 4.4)."""
    with pytest.raises(ValueError):
        View(cre=cre).hubs(np.ones(len(cre) + 2))
    with pytest.raises(ValueError):
        View(cre=cre).hubs(np.ones(len(cre) - 1))


HUB_VALUES = np.array([5.04, 1.0, 2.0, 3.0, 4.0, 0.5, 0.2])        # one per `cre` row


def test_hubs_list_is_computed_at_call_and_replaced_by_the_next_call(cre):
    """Catches hub values read at encode time, or a second `hubs` call appending instead of replacing."""
    want = _page(View(cre=cre).cres().hubs(HUB_VALUES, n=3, label="h"))
    held = HUB_VALUES.copy()
    v = View(cre=cre).cres().hubs(held, n=3, label="h")
    held[:] = held[::-1]
    assert _page(v) == want
    assert _page(View(cre=cre).cres().hubs(HUB_VALUES[::-1], n=5, label="other")
                 .hubs(HUB_VALUES, n=3, label="h")) == want


def test_hubs_keeps_the_top_n_with_one_decimal_and_nan_last(cre):
    """Catches the wrong rows listed, the note not rounded to `:.1f`, or NaN sorted first."""
    def page(values, **kw):
        return _page(View(cre=cre).cres().hubs(np.asarray(values, float), **kw))
    want = page(HUB_VALUES, n=2)
    lower_changed = HUB_VALUES.copy()
    lower_changed[[1, 2, 5]] = [0.1, 0.3, 0.0]                      # rows outside the top two
    assert page(lower_changed, n=2) == want
    assert page(HUB_VALUES, n=3) != want
    rounded = HUB_VALUES.copy()
    rounded[0] = 5.01                                               # same `:.1f`
    assert page(rounded, n=2) == want
    with_nan = HUB_VALUES.copy()
    with_nan[6] = np.nan
    lowest = HUB_VALUES.copy()
    lowest[6] = -1e9
    assert page(with_nan, n=6) == page(lowest, n=6)                 # NaN sorts last: never in the top six
    assert page(HUB_VALUES) == page(HUB_VALUES, label="value")      # default label


def test_default_hubs_from_strength_only_when_hubs_never_called(cre, pairs):
    """Catches the strength hub list missing, or overwriting a list the caller set."""
    A = _with_strength(_raw_arch(cre, pairs))
    strength = np.array(A.vp["strength"])
    default = _page(View(A).cres())
    assert default == _page(View(A).cres().hubs(strength, label="strength"))
    assert _page(View(A).cres().hubs(HUB_VALUES, label="mine")) != default
    assert _page(View(_raw_arch(cre, pairs)).cres()) != default     # no strength: no hub list


# ── to_html ───────────────────────────────────────────────────────────────────

def test_to_html_standalone_page_and_fragment(cre):
    """Catches the standalone wrapper missing, or the fragment wrapped as a page."""
    page, parts = View(cre=cre).to_html()
    assert isinstance(page, str)
    assert page.startswith("<!doctype html>") and page.rstrip().endswith("</html>")
    frag, fparts = View(cre=cre).to_html(standalone=False)
    assert "<!doctype" not in frag.lower() and "<html" not in frag.lower()
    for tag in ("<title>", "<style", "<script"):
        assert tag in frag
    assert parts["total"] == len(page) and fparts["total"] == len(frag)
    assert len(frag) < len(page)


def test_parts_keys_for_each_kind_of_view(cre, pairs, genes):
    """Catches a part missing or present for the wrong inputs (edges, genes, default strength track)."""
    fixed = {"CREs", "viewer (js + css)", "total"}
    assert set(View(cre=cre).to_html()[1]) == fixed
    assert set(View(cre=cre, genes=genes).to_html()[1]) == fixed | {"genes"}
    assert set(View(_raw_arch(cre, pairs)).to_html()[1]) == fixed | {"edges"}
    A = _with_strength(_raw_arch(cre, pairs))
    page, parts = View(A, genes=genes).to_html()
    assert set(parts) == fixed | {"edges", "genes", "track: node strength"}
    assert all(isinstance(v, int) and v > 0 for v in parts.values())
    assert parts["total"] == len(page)


def test_parts_track_keys_in_call_order(cre, bw_path):
    """Catches track parts missing, merged or reordered; non-data tracks given a part."""
    v = (View(cre=cre).cre_values("v1", np.ones(len(cre))).cres().intervals("iv", cre)
         .points("pt", _points_frame()).signal("sig", bw_path).mark("m", "chr1", 5))
    page, parts = v.to_html()
    assert _track_keys(parts) == ["track: v1", "track: iv", "track: pt", "track: sig"]
    assert set(parts) == {"CREs", "viewer (js + css)", "total", "track: v1", "track: iv", "track: pt",
                          "track: sig"}
    assert parts["total"] == len(page)


def test_parts_sizes_follow_the_inputs(cre):
    """Catches sizes that do not measure the encoded data: more rows grow `CREs`, a new track only adds."""
    rng = np.random.default_rng(1)
    starts = np.sort(rng.choice(np.arange(0, 19_000, 10), 300, replace=False))
    big = Loci.from_records([("chr1", int(s), int(s) + 7) for s in starts])
    assert View(cre=big).to_html()[1]["CREs"] > View(cre=cre).to_html()[1]["CREs"]
    one = View(cre=cre).cre_values("a", np.arange(len(cre), dtype=float)).to_html()[1]
    two = (View(cre=cre).cre_values("a", np.arange(len(cre), dtype=float))
           .cre_values("b", np.linspace(-1, 1, len(cre))).to_html()[1])
    assert set(two) == set(one) | {"track: b"}
    assert all(two[k] == one[k] for k in one if k != "total")
    assert two["total"] > one["total"]


def test_to_html_twice_gives_the_same_page(cre, pairs, genes, bw_path):
    """Catches an encode that is not repeatable (default figure added twice, state consumed)."""
    A = _with_strength(_raw_arch(cre, pairs))
    v = View(A, genes=genes).signal("sig", bw_path).region("r", "chr1:1000-6000").mark("m", "chr1", 7)
    assert v.to_html() == v.to_html()
    w = View(A, genes=genes)
    assert w.to_html() == w.to_html()


def test_default_figure_is_appended_once_and_kept(cre, pairs, genes):
    """Catches the default figure not kept on the view, or appended again on the next call."""
    A = _with_strength(_raw_arch(cre, pairs))
    v = View(A, genes=genes)
    assert _track_keys(v.to_html()[1]) == ["track: node strength"]
    v.cre_values("extra", np.ones(len(cre)))
    assert _track_keys(v.to_html()[1]) == ["track: node strength", "track: extra"]
    w = View(A, genes=genes).cre_values("extra", np.ones(len(cre)))
    assert _track_keys(w.to_html()[1]) == ["track: extra"]


def test_default_figure_is_the_documented_sequence(cre, pairs, genes):
    """Catches a default figure that differs from anchor_profile, strength values, cres, loops, genes."""
    A = _with_strength(_raw_arch(cre, pairs))
    want = View(A, genes=genes).to_html()
    built = (View(A, genes=genes).anchor_profile().cre_values("node strength", A.vp["strength"])
             .cres().loops().genes())
    assert built.to_html() == want
    assert View(cre=cre, genes=genes).to_html() == View(cre=cre, genes=genes).cres().genes().to_html()


def test_title_and_subtitle_are_html_escaped(cre):
    """Catches a title that can close the <title> element or inject markup."""
    title = "T&C </title><script>alert(1)</script>"
    subtitle = "sub <b>bold</b> & more"
    page = _page(View(cre=cre, title=title, subtitle=subtitle))
    assert html.escape(title) in page
    assert html.escape(subtitle) in page
    assert "</title><script>alert(1)" not in page
    assert "<b>bold</b>" not in page


def test_text_in_the_data_cannot_close_a_script(cre):
    """Catches `</` left unescaped in the embedded data, which would end the <script> early."""
    page = _page(View(cre=cre).mark("x</script>y", "chr1", 10).region("r", "chr1:0-500", note="n</script>m"))
    assert "x</script>y" not in page and "n</script>m" not in page


# ── save and the notebook display ─────────────────────────────────────────────

def test_save_writes_the_page_of_to_html_and_returns_parts(tmp_path, cre, pairs, genes):
    """Catches `save` writing other text than to_html, not overwriting, or returning something else."""
    A = _with_strength(_raw_arch(cre, pairs))
    path = tmp_path / "view.html"
    path.write_text("old content")
    v = View(A, genes=genes)
    parts = v.save(str(path))
    page, parts2 = v.to_html()
    assert path.read_text() == page
    assert parts == parts2 and parts["total"] == len(page)
    assert _track_keys(parts) == ["track: node strength"]          # save appended the default figure
    frag_path = tmp_path / "frag.html"
    fparts = v.save(str(frag_path), standalone=False)
    assert frag_path.read_text() == v.to_html(standalone=False)[0]
    assert fparts == v.to_html(standalone=False)[1]


def test_notebook_display_is_an_iframe_of_the_page(cre, bw_path):
    """Catches a display that is not the 880 px iframe or that changes a view that has tracks."""
    v = View(cre=cre, samples=["S1"]).signal("sig", {"S1": bw_path}).cres()
    before = v.to_html()
    out = v._repr_html_()
    assert isinstance(out, str)
    assert out.lstrip().startswith("<iframe") and "srcdoc" in out and "880" in out
    assert v._repr_html_() == out
    assert v.to_html() == before
    assert [s[0] for s in v.samples] == ["S1"]


def test_notebook_display_appends_the_default_figure_like_to_html(cre, pairs):
    """Catches the display skipping the side effects the page gives it (same as to_html)."""
    A = _with_strength(_raw_arch(cre, pairs))
    v = View(A)
    v._repr_html_()
    v.cre_values("extra", np.ones(len(cre)))
    assert _track_keys(v.to_html()[1]) == ["track: node strength", "track: extra"]


# ── view.view_html ────────────────────────────────────────────────────────────

def test_view_html_builds_the_documented_view(tmp_path, cre, pairs, genes, bw_path, bw2_path):
    """Catches a step missing or out of order, a region not passed as (str, str, note), or `loops("n")`."""
    A = _with_strength(_raw_arch(cre, pairs))                     # never normalised: no `n`
    regions = ["chr1:1,000-6,000", "chr2:0-4 kb"]                 # str(r) of a Locus is not a region string
    notes = {"chr1:1,000-6,000": "first"}
    path = tmp_path / "vh.html"
    parts = view_html(str(path), architecture=A, genes=genes, signal={"ATAC": bw_path, "H3K27ac": bw2_path},
                      regions=regions, notes=notes, title="T", subtitle="S", samples=["S1"], gene_half=1000,
                      chrom_sizes=CHROM_SIZES)
    v = View(A, genes=genes, title="T", subtitle="S", samples=["S1"], gene_half=1000, chrom_sizes=CHROM_SIZES)
    for r in regions:
        v.region(str(r), str(r), note=notes.get(str(r), ""))
    v.anchor_profile().cre_values("node strength", A.vp["strength"])
    v.signal("ATAC", bw_path).signal("H3K27ac", bw2_path)
    v.cres().loops().genes()
    want_path = tmp_path / "manual.html"
    want = v.save(str(want_path))
    assert path.read_text() == want_path.read_text()
    assert parts == want
    assert _track_keys(parts) == ["track: node strength", "track: ATAC", "track: H3K27ac"]


def test_view_html_on_cres_and_fragment(tmp_path, cre, bw_path):
    """Catches `cre` or `standalone` not passed through, or Architecture-only steps run on bare CREs."""
    path = tmp_path / "c.html"
    parts = view_html(str(path), cre=cre, signal={"sig": bw_path}, standalone=False)
    want = View(cre=cre).signal("sig", bw_path).cres().to_html(standalone=False)
    assert path.read_text() == want[0]
    assert parts == want[1]
    assert set(parts) == {"CREs", "track: sig", "viewer (js + css)", "total"}


def test_view_html_errors(tmp_path, cre):
    """Catches a frame accepted as `cre`, or an unparseable region written anyway."""
    with pytest.raises(TypeError, match=r"Loci\.make"):
        view_html(str(tmp_path / "a.html"), cre=cre.to_pandas())
    with pytest.raises(ValueError, match="cannot parse region"):
        view_html(str(tmp_path / "b.html"), cre=cre, regions=["MYC"])


# ── documented defaults ───────────────────────────────────────────────────────

def _defaults(fn):
    return {k: p.default for k, p in inspect.signature(fn).parameters.items()
            if p.default is not inspect.Parameter.empty}


def test_signatures_carry_the_documented_defaults():
    """Catches a default that drifted from the page (e.g. `loops(score="n")`, `exact=` left on signal)."""
    assert _defaults(View.__init__) == {
        "architecture": None, "cre": None, "genes": None, "samples": None, "title": "genomeblocks view",
        "subtitle": "", "anchor_r": 5000, "anchor_mode": "center", "gene_half": 500_000, "chrom_sizes": None}
    assert _defaults(View.anchor_profile) == {"name": "contacts of the anchor (O/E)", "smooth": 1.5,
                                              "height": None}
    assert _defaults(View.cre_values) == {"smooth": 1.0, "height": None}
    assert _defaults(View.signal) == {"bin_size": 50, "flank": 250_000, "genome_bin": 20_000, "height": None}
    assert _defaults(View.intervals) == {"color": None, "height": None}
    assert _defaults(View.points) == {"chrom": "chromosome", "start": "start", "end": "end", "value": "log2",
                                      "segments": None, "seg_cols": ("chrom", "start", "end", "label"),
                                      "ylim": None, "height": None}
    assert _defaults(View.cres) == {"name": "CREs", "height": None}
    assert _defaults(View.loops) == {"score": "w", "name": "loops", "height": None}
    assert _defaults(View.genes) == {"name": "genes", "height": None}
    assert _defaults(View.region) == {"locus": None, "gene": None, "note": "", "anchor": None}
    assert _defaults(View.hubs) == {"n": 12, "label": None}
    assert _defaults(View.to_html) == {"standalone": True}
    assert _defaults(View.save) == {"standalone": True}
    assert _defaults(view_html) == {"architecture": None, "cre": None, "genes": None, "signal": None,
                                    "regions": (), "notes": None, "title": "genomeblocks view",
                                    "subtitle": "", "standalone": True}

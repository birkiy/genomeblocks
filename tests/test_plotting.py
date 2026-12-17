"""seaborn and matplotlib on genomeblocks tables, with no conversion by hand.

Every plot is read back from the axes: the drawn values must be the table's columns, and the
artists must equal those of the same call on ``to_pandas()``.
"""
import numpy as np
import pandas as pd
import pytest

import genomeblocks as gb

mpl = pytest.importorskip("matplotlib")
mpl.use("Agg")
plt = pytest.importorskip("matplotlib.pyplot")
sns = pytest.importorskip("seaborn")

N = 12
KLASS = np.array(["x", "y", "z"] * (N // 3), object)
T = ["0m", "30m", "4h"]                       # a time series held as three columns


@pytest.fixture
def loci():
    rng = np.random.default_rng(1)
    L = gb.Loci.from_records([("chr1", 100 * i, 100 * i + 50) for i in range(N)])
    L["a"], L["b"], L["klass"] = rng.normal(size=N), rng.normal(size=N), KLASS.copy()
    for c in T:
        L[c] = rng.normal(size=N)
    return L


@pytest.fixture
def pairs():
    rng = np.random.default_rng(2)
    anchors = gb.Loci.from_records([("chr1", 1000 * i, 1000 * i + 50) for i in range(N + 1)])
    cols = {"a": rng.normal(size=N), "b": rng.normal(size=N), "klass": KLASS.copy()}
    cols.update({c: rng.normal(size=N) for c in T})
    return gb.Pairs(anchors, np.arange(N), np.arange(1, N + 1), cols)


@pytest.fixture
def genome(loci, pairs):
    g = gb.Genome("toy", assembly="hg19")
    g["cre"], g["loops"] = loci, pairs
    g.relate("cre", "cre", by="loops")
    return g


@pytest.fixture
def tables(loci, pairs, genes, genome):
    """(table, numeric column, numeric column, category column) for each kind of table."""
    return {"Loci": (loci, "a", "b", "klass"), "Pairs": (pairs, "a", "b", "klass"),
            "Genes": (genes, "start", "end", "gene_type"), "Chain": (genome["cre"], "a", "b", "klass")}


@pytest.fixture(autouse=True)
def _close():
    plt.close("all")                                        # a figure another test file left open
    yield
    plt.close("all")


def _drawn(ax):
    """Everything drawn on the axes, as numbers."""
    out = [np.asarray(c.get_offsets(), float) for c in ax.collections]
    out += [np.asarray(c.get_paths()[0].vertices, float) for c in ax.collections if len(c.get_paths())]
    out += [np.asarray(ln.get_xydata(), float) for ln in ax.lines]
    out += [np.asarray(p.get_path().transformed(p.get_patch_transform()).vertices, float) for p in ax.patches]
    out += [t.get_text() for t in ax.get_xticklabels()]
    return out


def _same_as_pandas(call, table):
    ours = _drawn(call(table))
    plt.close("all")
    theirs = _drawn(call(table.to_pandas()))
    assert len(ours) == len(theirs)
    for a, b in zip(ours, theirs):
        if isinstance(a, str):
            assert a == b
        else:
            np.testing.assert_array_equal(a, b)


def _col(table, name):
    return np.asarray(table.to_pandas()[name])


@pytest.mark.parametrize("kind", ["Loci", "Pairs", "Genes", "Chain"])
def test_scatterplot_draws_the_columns_with_hue(tables, kind):
    t, a, b, k = tables[kind]
    ax = sns.scatterplot(data=t, x=a, y=b, hue=k)
    np.testing.assert_array_equal(ax.collections[0].get_offsets(), np.c_[_col(t, a), _col(t, b)])
    assert [x.get_text() for x in ax.get_legend().get_texts()] == list(dict.fromkeys(_col(t, k)))
    plt.close("all")
    _same_as_pandas(lambda d: sns.scatterplot(data=d, x=a, y=b, hue=k), t)


@pytest.mark.parametrize("kind", ["Loci", "Pairs", "Genes", "Chain"])
def test_histplot_counts_the_column(tables, kind):
    t, a, _, _ = tables[kind]
    ax = sns.histplot(data=t, x=a)
    edges = [p.get_x() for p in ax.patches] + [ax.patches[-1].get_x() + ax.patches[-1].get_width()]
    heights = [p.get_height() for p in ax.patches]
    np.testing.assert_array_equal(heights, np.histogram(_col(t, a), bins=edges)[0])
    plt.close("all")
    _same_as_pandas(lambda d: sns.histplot(data=d, x=a), t)


@pytest.mark.parametrize("kind", ["Loci", "Pairs", "Genes", "Chain"])
def test_boxplot_has_one_box_per_category_at_its_median(tables, kind):
    t, a, _, k = tables[kind]
    ax = sns.boxplot(data=t, x=k, y=a)
    groups = pd.Series(_col(t, a)).groupby(_col(t, k), sort=False)
    assert [x.get_text() for x in ax.get_xticklabels()] == list(groups.groups)
    medians = [ln.get_ydata()[0] for ln in ax.lines if len(ln.get_ydata()) == 2
               and ln.get_ydata()[0] == ln.get_ydata()[1] and ln.get_xdata()[0] != ln.get_xdata()[1]]
    assert all(np.isclose(medians, m, rtol=1e-12, atol=0).any() for m in groups.median())
    plt.close("all")
    _same_as_pandas(lambda d: sns.boxplot(data=d, x=k, y=a), t)


@pytest.mark.parametrize("kind", ["Loci", "Pairs", "Genes", "Chain"])
def test_kdeplot_of_a_column(tables, kind):
    t, a, _, _ = tables[kind]
    ours = sns.kdeplot(data=t, x=a).lines[0].get_xydata()
    plt.close("all")
    np.testing.assert_array_equal(ours, sns.kdeplot(_col(t, a)).lines[0].get_xydata())


@pytest.mark.skipif(not hasattr(gb.Loci, "__matmul__"), reason="bare joins (loci @ pairs) not in this build")
def test_kdeplot_of_a_bare_count(loci, pairs):
    counted = (loci @ pairs).count()
    ours = sns.kdeplot(counted).lines[0].get_xydata()
    plt.close("all")
    np.testing.assert_array_equal(ours, sns.kdeplot(np.asarray(counted, float)).lines[0].get_xydata())


def test_kdeplot_of_counts_per_row(genome):
    counted = (genome.cre @ genome.loops @ genome.cre).count()
    ours = sns.kdeplot(data=counted, x="count").lines[0].get_xydata()
    plt.close("all")
    np.testing.assert_array_equal(ours, sns.kdeplot(counted.to_pandas()["count"].to_numpy()).lines[0].get_xydata())


@pytest.mark.parametrize("kind", ["Loci", "Pairs"])
def test_matplotlib_takes_the_columns(tables, kind):
    t, a, b, _ = tables[kind]
    sc = plt.scatter(t[a], t[b])
    np.testing.assert_array_equal(sc.get_offsets(), np.c_[_col(t, a), _col(t, b)])
    (line,) = plt.plot(t[a])
    np.testing.assert_array_equal(line.get_xydata(), np.c_[np.arange(N), _col(t, a)])
    sc = plt.scatter(a, b, data=t)
    np.testing.assert_array_equal(sc.get_offsets(), np.c_[_col(t, a), _col(t, b)])


@pytest.mark.parametrize("kind", ["Loci", "Pairs", "Chain"])
def test_melt_is_the_pandas_melt(loci, pairs, genome, kind):
    t = {"Loci": loci, "Pairs": pairs, "Chain": genome["cre"]}[kind]
    long = t.melt(T, id="klass")
    pd.testing.assert_frame_equal(long, t.to_pandas().melt(id_vars=["klass"], value_vars=T))
    pd.testing.assert_frame_equal(t.melt(T[0], variable="time", value="signal"),
                                  t.to_pandas().melt(value_vars=[T[0]], var_name="time", value_name="signal"))


def test_melt_of_genes_and_several_ids(genes):
    pd.testing.assert_frame_equal(genes.melt(["start", "end"], id=["gene_name", "gene_type"]),
                                  genes.to_pandas().melt(id_vars=["gene_name", "gene_type"],
                                                         value_vars=["start", "end"]))
    with pytest.raises(KeyError, match="melt: no column 'tpm'"):
        genes.melt(["start", "tpm"])


def test_lineplot_of_a_time_series_held_as_columns(loci):
    pro = loci
    ax = sns.lineplot(data=pro.melt(T, id="klass"), x="variable", y="value", hue="klass", errorbar=None)
    mean = pro.to_pandas().groupby("klass")[T].mean()
    assert [x.get_text() for x in ax.get_xticklabels()] == T
    for line, klass in zip(ax.lines, ["x", "y", "z"]):
        np.testing.assert_allclose(line.get_ydata(), mean.loc[klass].to_numpy(), rtol=1e-12)

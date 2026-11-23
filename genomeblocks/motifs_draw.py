"""Sequence logos (logomaker) and dendrograms (scipy) for motifs and archetypes.

Split out of ``motifs.py`` so motif scanning and clustering stay free of
plotting dependencies: matplotlib, logomaker and scipy are imported inside each
function, so importing this module is cheap. Each function draws into the
caller's axes when ``ax`` is given, creates a pyplot figure otherwise, and
returns the axes it drew on. Numeric twins: :func:`~genomeblocks.motifs.logo_heights`
for the logos, :func:`~genomeblocks.motifs.cluster_motifs` for the dendrogram.
"""
from __future__ import annotations


def plot_archetype(pfm, ax=None, *, title=None, alphabet: str = "ACGT", colors=None,
                   show_xticks: bool = True, ylim=(0, 2)):
    """Plot a (4, W) probability matrix as an information-content logo (bits):
    the letter heights of :func:`~genomeblocks.motifs.logo_heights`. ``colors``
    is logomaker's ``color_scheme`` (a scheme name or ``{letter: colour}``)."""
    import logomaker
    import matplotlib.pyplot as plt

    from .motifs import logo_heights

    heights = logo_heights(pfm, alphabet=alphabet)
    w = heights.shape[0]
    if ax is None:
        _, ax = plt.subplots(figsize=(max(2.5, w * 0.35), 1.4))
    kw = {} if colors is None else {"color_scheme": colors}
    logo = logomaker.Logo(heights, ax=ax, show_spines=False, **kw)
    logo.style_spines(spines=["left", "bottom"], visible=True)
    ax.set_ylabel("bits", fontsize=8)
    ax.set_ylim(*ylim)
    if show_xticks:
        ax.set_xticks(range(w))
        ax.set_xticklabels(range(1, w + 1), fontsize=7)
    if title:
        ax.set_title(title, fontsize=9)
    return ax


def _panels(n_draw: int, n_grid: int, ncols: int, figsize_per, ax, what: str):
    """Axes for ``n_draw`` logos: the caller's ``ax`` (checked, not re-laid out)
    or a new ``ncols``-wide grid of ``n_grid`` panels. Returns (axes, created)."""
    if ax is not None:
        axes = list(ax)
        if len(axes) < n_draw:
            raise ValueError(f"ax holds {len(axes)} axes, fewer than the {n_draw} {what} to draw")
        return axes, False
    import math

    import matplotlib.pyplot as plt
    nrows = max(1, math.ceil(n_grid / ncols))
    _, grid = plt.subplots(nrows, ncols, figsize=(figsize_per[0] * ncols, figsize_per[1] * nrows),
                           squeeze=False)
    return list(grid.flatten()), True


def _finish(axes, n_used: int):
    """Turn the spare panels of a created grid off and lay it out."""
    for a in axes[n_used:]:
        a.axis("off")
    axes[0].figure.tight_layout()


def plot_archetypes(archetypes, *, members=None, sort_by_size: bool = True, ncols: int = 4,
                    figsize_per=(2.8, 1.3), ax=None, colors=None):
    """One logo per archetype; ``members`` adds ``(n=<members>)`` to each title
    and, with ``sort_by_size``, draws the largest clusters first. Returns the
    axes drawn on, in drawing order (the figure is ``axes[0].figure``)."""
    items = list(archetypes.items())
    if sort_by_size and members is not None:
        items.sort(key=lambda kv: -len(members.get(kv[0], [])))
    n = len(items)
    axes, created = _panels(n, n, ncols, figsize_per, ax, "archetypes")
    for a, (name, pfm) in zip(axes, items):
        title = f"{name}  (n={len(members[name])})" if members is not None and name in members else name
        plot_archetype(pfm, ax=a, title=title, colors=colors)
    if created:
        _finish(axes, n)
    return axes[:n]


def plot_cluster_members(archetype_pfm, member_pwms, member_names, *, archetype_title: str = "ARCHETYPE",
                         ncols: int = 3, figsize_per=(2.8, 1.3), ax=None, colors=None):
    """The archetype first, then each member titled by its name (members and
    names zipped, the longer cut), for QC. Returns the axes drawn on, archetype
    first."""
    members = list(zip(member_pwms, member_names))
    n_draw = 1 + len(members)
    n_grid = 1 + len(member_pwms)
    axes, created = _panels(n_draw, n_grid, ncols, figsize_per, ax, "logos")
    plot_archetype(archetype_pfm, ax=axes[0], title=archetype_title, colors=colors)
    for a, (pfm, name) in zip(axes[1:], members):
        plot_archetype(pfm, ax=a, title=name, colors=colors)
    if created:
        _finish(axes, n_grid)
    return axes[:n_draw]


def plot_dendrogram(Z, names=None, *, cutoff=None, ax=None, color_threshold=None, cutoff_color: str = "red",
                    above_threshold_color: str = "C0", leaf_font_size: int = 6, no_labels: bool = False):
    """Dendrogram of a linkage matrix ``Z`` (``cluster_motifs(...)[1]``), with a
    dashed line at ``cutoff`` (also the default ``color_threshold``)."""
    import matplotlib.pyplot as plt
    from scipy.cluster.hierarchy import dendrogram
    if ax is None:
        _, ax = plt.subplots(figsize=(14, 4))
    color_threshold = color_threshold if color_threshold is not None else cutoff
    dendrogram(Z, labels=names, ax=ax, color_threshold=color_threshold,
               above_threshold_color=above_threshold_color, leaf_font_size=leaf_font_size,
               leaf_rotation=90, no_labels=no_labels)
    if cutoff is not None:
        ax.axhline(cutoff, color=cutoff_color, ls="--", lw=0.8, alpha=0.6, label=f"cutoff={cutoff}")
        ax.legend(loc="upper right", fontsize=7)
    ax.set_ylabel("SW distance", fontsize=9)
    return ax

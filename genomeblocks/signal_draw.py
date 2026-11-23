"""Heatmaps and average profiles of a signal cube.

Kept apart from ``signal.py`` so extraction stays matplotlib-free (matplotlib
is imported on call). Groups of rows are a plain ``{name: rows}`` dict, where
``rows`` is a Loci (matched to the plotted rows by coordinates), a boolean
mask, or row numbers. Each figure draws the numbers of its numeric twin in
:mod:`genomeblocks.signal`: the heatmap rows are ``order_rows``, the curves
``profiles``::

    S = signal(cre, bigwigs)
    axes = plot_heatmap(cre, S, groups={"up": up, "down": cre["lfc"] < 0})
"""
from __future__ import annotations

from collections.abc import Sequence as SequenceABC

import numpy as np


def _bcast(x, n, name, unit="track", units="tracks"):
    """Scalar / str -> [x] * n; a sequence of length n passes through."""
    if isinstance(x, str) or not isinstance(x, SequenceABC):
        return [x] * n
    if len(x) != n:
        raise ValueError(f"{name} must have one entry per {unit}, got {len(x)} for {n} {units}")
    return list(x)


def _flank_ticklabels(height) -> list:
    """x tick labels at the left edge, the centre and the right edge, in kb."""
    kb = round(height / 1000, 1)
    return [f"-{kb}kb", "center", f"+{kb}kb"]


def _axes_grid(ax, shape, what):
    axes = np.asarray(ax, dtype=object)
    if axes.shape != shape:
        raise ValueError(f"ax must be an array of Axes of shape {shape} ({what}), got shape {axes.shape}")
    return axes


def group_mask(loci, rows) -> np.ndarray:
    """Boolean mask over ``loci`` for one group: a boolean mask (returned as is), row numbers,
    or a ``Loci`` matched by chromosome, start and end (strand ignored)."""
    from .loci import Loci
    from .signal import _need_loci
    _need_loci(loci)
    n = len(loci)
    if isinstance(rows, Loci):
        import pandas as pd
        G = loci._check(rows)
        have = pd.MultiIndex.from_arrays([G.codes.astype(np.int64), G.starts, G.ends])
        return pd.MultiIndex.from_arrays([loci.codes.astype(np.int64), loci.starts, loci.ends]).isin(have)
    if isinstance(rows, (np.ndarray, list, tuple, range)):
        a = np.asarray(rows)
        if a.dtype == bool:
            if len(a) != n:
                raise ValueError(f"a group mask has {len(a)} values for {n} rows")
            return rows if isinstance(rows, np.ndarray) else a
        if a.size == 0:
            return np.zeros(n, bool)
        if a.dtype.kind in "iu":
            m = np.zeros(n, bool)
            m[a] = True
            return m
    raise TypeError(f"a group is a boolean mask, row numbers or a Loci, not {type(rows).__name__}")


def plot_heatmap(loci, S: np.ndarray, *, groups: dict | None = None, sets: list[str] | None = None,
                 samples: list[str] | None = None, colors: dict | None = None, ymax=10, ymin=0, height: int = 3000,
                 cmap="Blues", vmax=None, profile: bool = True, sort: str | None = "group", dpi: int = 100,
                 ylabel: str = "CPM signal", ax=None) -> np.ndarray:
    """deepTools-style heatmap of a (rows x tracks x bins) cube, one column per track.

    Args:
        loci: the ``Loci`` the cube was read for.
        S: the cube.
        groups: ``{name: rows}`` blocks of rows (Loci / mask / row numbers); None = one block.
        sets: block order (default: the keys of ``groups``).
        samples: column titles.
        ymax, ymin, cmap, vmax: scalar or one per track. ``vmax=None``: each track's 98th
            percentile over the rows drawn (1 when that is 0).
        height: bp from the centre to the edge (x tick labels).
        profile: draw the mean profile of each block above the heatmaps.
        sort: 'group' (by row mean within each block), 'global' (the same order), or None.
        ax: a 2-D array of Axes of shape (profile + blocks, tracks); None = a new figure.
    Returns:
        the 2-D object array of Axes drawn on (row 0 the profiles when ``profile``).
    """
    from .signal import _sample_labels, order_rows, profiles
    order = order_rows(loci, S, groups=groups, sets=sets, sort=sort)
    S = np.asarray(S)
    n, nb = S.shape[1], S.shape[2]
    sets = list(order)
    samples = _sample_labels(samples, n)
    cmaps, ys, yl = _bcast(cmap, n, "cmap"), _bcast(ymax, n, "ymax"), _bcast(ymin, n, "ymin")
    if vmax is None:
        drawn = np.concatenate([np.zeros(0, np.int64), *(order[k] for k in sets)])
        vms = []
        for t in range(n):
            v = float(np.nanpercentile(S[drawn, t, :], 98)) if len(drawn) and np.isfinite(S[drawn, t, :]).any() \
                else 0.0
            vms.append(1.0 if v == 0 else v)
    else:
        vms = _bcast(vmax, n, "vmax")
    means = profiles(loci, S, groups=groups, sets=sets)["mean"].to_numpy().reshape(len(sets), n, nb) \
        if profile else None
    shape = (int(profile) + len(sets), n)
    import matplotlib.pyplot as plt
    if ax is None:
        from matplotlib import gridspec
        heights = ([max(sum(len(order[k]) for k in sets) // 4, 1)] if profile else []) + \
            [max(len(order[k]), 1) for k in sets]
        fig = plt.figure(figsize=(3 * n, 10), dpi=dpi)
        gs = gridspec.GridSpec(len(heights), n, height_ratios=heights)
        fig.subplots_adjust(hspace=0.05, wspace=0.3)
        axes = np.empty(shape, dtype=object)
        for r in range(shape[0]):
            for c in range(n):
                axes[r, c] = fig.add_subplot(gs[r, c])
    else:
        axes = _axes_grid(ax, shape, "profile row + blocks, tracks")
    if colors is None:
        colors = {k: plt.get_cmap("tab10")(i % 10) for i, k in enumerate(sets)}
    for i, s in enumerate(samples):
        if profile:
            a = axes[0, i]
            for j, k in enumerate(sets):
                if len(order[k]):
                    a.plot(means[j, i], color=colors[k], lw=2, label=k)
            a.set_ylim(yl[i], ys[i])
            a.set_xticks([])
            if i == 0:
                a.set_ylabel(ylabel)
            if i == n - 1 and any(len(order[k]) for k in sets):
                a.legend(fontsize=7, frameon=False)
            a.set_title(s)
        for j, k in enumerate(sets):
            a = axes[j + int(profile), i]
            if len(order[k]):
                a.imshow(S[order[k], i, :], aspect="auto", cmap=cmaps[i], vmin=0, vmax=vms[i])
            a.set_xticks([])
            a.set_yticks([])
            if i == 0:
                a.set_ylabel(k, rotation=0, ha="right", va="center")
            if j == len(sets) - 1:
                a.set_xticks([0, nb // 2, nb])
                a.set_xticklabels(_flank_ticklabels(height))
    return axes


def plot_profiles(loci, S: np.ndarray, *, groups: dict | None = None, sets: list[str] | None = None,
                  colors: dict | None = None, ylim: float | None = None, dpi: int = 100, height: int = 3000,
                  track: int = 0, ax=None) -> np.ndarray:
    """Mean profile of one track (``track``) per block of rows, side by side: the ``profiles``
    rows of that track. ``ylim=None``: each panel's 99th percentile of its curve (1 for an
    all-zero curve). An empty block draws nothing. Returns the 1-D array of Axes, one per block."""
    from .signal import profiles
    P = profiles(loci, S, groups=groups, sets=sets)
    S = np.asarray(S)
    nt, nb = S.shape[1], S.shape[2]
    if not -nt <= track < nt:
        raise IndexError(f"track {track} is out of range for {nt} tracks")
    track %= nt
    sets = list(dict.fromkeys(P["group"].tolist()))
    means = P["mean"].to_numpy().reshape(len(sets), nt, nb)[:, track]
    n_rows = P["n_rows"].to_numpy()[::nt * nb]
    import matplotlib.pyplot as plt
    if ax is None:
        fig, grid = plt.subplots(1, len(sets), figsize=(len(sets) * 3, 3), dpi=dpi, squeeze=False)
        axes = np.asarray(grid[0], dtype=object)
    else:
        axes = np.asarray(ax, dtype=object)
        if axes.shape != (len(sets),):
            raise ValueError(f"ax must be a 1-D array of {len(sets)} Axes (one per block), got shape {axes.shape}")
    if colors is None:
        colors = {k: plt.get_cmap("tab10")(i % 10) for i, k in enumerate(sets)}
    for a, m, k, nr in zip(axes, means, sets, n_rows):
        if nr:
            a.plot(m, color=colors[k], lw=2)
        a.set_title(k)
        a.set_xticks([0, nb // 2, nb])
        a.set_xticklabels(_flank_ticklabels(height))
        top = ylim if ylim is not None else (float(np.percentile(m, 99)) if nr and m.any() else 1.0)
        a.set_ylim(0, top)
        a.set_yticks([])
    axes[0].set_ylabel("signal")
    return axes


def compare_heatmap(a, b, bigwigs, *, a_name: str = "A", b_name: str = "B", common_name: str = "common",
                    sets: list[str] | None = None, samples=None, n_bins: int = 200, flank: int = 3_000,
                    agg: str = "mean", normalize: bool = True, cmap="Blues", vmax=None, ymax=10, ymin=0,
                    profile: bool = True, sort: str | None = "group", colors=None, dpi: int = 100,
                    S: np.ndarray | None = None, signal_kw: dict | None = None, ax=None) -> tuple:
    """Two interval sets as one heatmap grid: a-only, shared, b-only.

    The cube is read for ``union = (a - b) + (a & b) + (b - a)`` (unless ``S`` is given),
    TMM-normalised when ``normalize``, and ``samples`` may be a ``{column: [track indices]}``
    dict to average replicate tracks into one column.

    Returns:
        ``(axes, union, S, groups)``: the Axes array of ``plot_heatmap``, the union ``Loci``, the
        cube plotted, and ``{block name: boolean mask over union}``.
    """
    from .signal import _need_loci, signal, tmm
    _need_loci(a, "a")
    b = a._check(_need_loci(b, "b"))
    a_only, b_only, common = a - b, b - a, a & b
    union = a_only + common + b_only
    n1, n2 = len(a_only), len(a_only) + len(common)
    rows = np.arange(len(union))
    groups = {a_name: rows < n1, common_name: (rows >= n1) & (rows < n2), b_name: rows >= n2}
    if S is None:
        kw = dict(n_bins=n_bins, flank=flank, agg=agg)
        kw.update(signal_kw or {})
        S = np.nan_to_num(signal(union, bigwigs, **kw))
        if normalize:
            S = np.nan_to_num(tmm(S))
    else:
        S = np.asarray(S)
        if S.ndim != 3 or S.shape[0] != len(union):
            raise ValueError(f"S must be (rows, tracks, bins) with {len(union)} rows (one per row of the union), "
                             f"got shape {S.shape}")
    if isinstance(samples, dict):
        S = np.stack([S[:, idx, :].mean(axis=1) for idx in samples.values()], axis=1)
        labels = list(samples)
        per = dict(unit="plotted column (merged sample)", units="columns")
        cmap, ymax, ymin = (_bcast(cmap, len(labels), "cmap", **per), _bcast(ymax, len(labels), "ymax", **per),
                            _bcast(ymin, len(labels), "ymin", **per))
        if vmax is not None:
            vmax = _bcast(vmax, len(labels), "vmax", **per)
    else:
        labels = samples
    axes = plot_heatmap(union, S, groups=groups, sets=sets or [a_name, common_name, b_name], samples=labels,
                        colors=colors, ymax=ymax, ymin=ymin, height=flank, cmap=cmap, vmax=vmax, profile=profile,
                        sort=sort, dpi=dpi, ax=ax)
    return axes, union, S, groups

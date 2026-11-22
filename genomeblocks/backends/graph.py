"""Graph algorithms on the Architecture, run by graph-tool.

The Architecture is two tables (vertices = Loci rows, edges = src/tgt + edge
columns); a graph-tool graph is built from them when an algorithm needs one.
Every function here returns plain numpy arrays aligned to the Loci rows:

    native(A)                  graph-tool Graph (vertex i = Loci row i),
                               edge columns as edge properties
    components(A)              connected component per row (-1 for rows without links),
                               numbered by their first row
    pagerank(A, ...)           PageRank per row
    degree / strength          plain numpy (no graph needed)
    layout(A, kind)            2-D positions for drawing

``to_scipy``, ``to_igraph`` and ``to_networkx`` export the graph to those
libraries.
"""
from __future__ import annotations

import numpy as np


def _weights(A, weight):
    if weight is None:
        return None
    if isinstance(weight, str):
        return np.asarray(A.ep[weight], np.float64)
    return np.asarray(weight, np.float64)


def to_scipy(A, weight="w", *, n=None):
    """Symmetric CSR adjacency (n x n over Loci rows); ``weight=None`` gives 1 per edge.
    Parallel edges are summed."""
    from scipy.sparse import coo_matrix
    n = len(A.loci) if n is None else n
    if weight is None:
        w = np.ones(A.n_links)
    elif isinstance(weight, str):
        if weight not in A.ep:
            raise ValueError(f"edge column {weight!r} not found; have: {', '.join(A.ep) or 'none'}")
        w = np.asarray(A.ep[weight], np.float64)
    else:
        w = np.asarray(weight, np.float64)
    r = np.concatenate([A.src, A.tgt])
    c = np.concatenate([A.tgt, A.src])
    return coo_matrix((np.concatenate([w, w]), (r, c)), shape=(n, n)).tocsr()


def _vertex_cols(A, vprops, loci_cols):
    vcols = {k: np.asarray(A.vp[k]) for k in vprops}
    if loci_cols:
        vcols.update(chrom=A.loci.chroms, start=A.loci.starts, end=A.loci.ends)
    return vcols


def native(A, *, vprops=(), loci_cols: bool = False):
    """The Architecture as a graph-tool Graph (vertex i = Loci row i).

    Edge columns become edge properties; ``vprops`` names vertex columns to
    copy too (numeric and string). ``loci_cols=True`` also adds the
    chromosome / start / end of every vertex.
    """
    import graph_tool.all as gt
    g = gt.Graph(directed=False)
    g.add_vertex(len(A.loci))
    g.add_edge_list(np.column_stack([A.src, A.tgt]))
    for k, v in A.ep.items():
        g.ep[k] = g.new_ep("double", vals=np.asarray(v, np.float64))
    for k, v in _vertex_cols(A, vprops, loci_cols).items():
        if v.dtype.kind in "biuf":
            g.vp[k] = g.new_vp("double", vals=v.astype(np.float64))
        else:
            p = g.new_vp("string")
            for vert, s in zip(g.vertices(), v.astype(str).tolist()):
                p[vert] = s
            g.vp[k] = p
    return g


def to_igraph(A, *, vprops=(), loci_cols: bool = False):
    """The Architecture as an igraph Graph (vertex i = Loci row i), edge
    columns and ``vprops`` as attributes."""
    import igraph as ig
    g = ig.Graph(n=len(A.loci), edges=np.column_stack([A.src, A.tgt]).tolist(), directed=False)
    for k, v in A.ep.items():
        g.es[k] = np.asarray(v, np.float64).tolist()
    for k, v in _vertex_cols(A, vprops, loci_cols).items():
        g.vs[k] = v.tolist()
    return g


def to_networkx(A, *, vprops=(), loci_cols: bool = False):
    """The Architecture as a networkx Graph (node i = Loci row i), edge
    columns and ``vprops`` as attributes."""
    import networkx as nx
    g = nx.Graph()
    g.add_nodes_from(range(len(A.loci)))
    # nx.Graph holds one edge per pair: parallel edges are merged and their
    # numeric columns summed, the same sum to_scipy() puts in the adjacency
    s, t, inv = _merged_pairs(A)
    keys = list(A.ep)
    cols = [np.bincount(inv, weights=np.asarray(A.ep[k], np.float64), minlength=len(s)).tolist()
            for k in keys]
    g.add_edges_from((a, b, dict(zip(keys, vals))) for a, b, *vals in zip(s.tolist(), t.tolist(), *cols))
    for k, v in _vertex_cols(A, vprops, loci_cols).items():
        nx.set_node_attributes(g, dict(enumerate(v.tolist())), k)
    return g


def _merged_pairs(A):
    """Unique undirected (src, tgt) pairs and, per edge, the index of its pair."""
    lo, hi = np.minimum(A.src, A.tgt), np.maximum(A.src, A.tgt)
    n = len(A.loci)
    key, inv = np.unique(lo.astype(np.int64) * max(n, 1) + hi, return_inverse=True)
    return key // max(n, 1), key % max(n, 1), inv.ravel()


def _canonical(labels, active):
    """Renumber component labels by their first row; inactive rows get -1."""
    labels = np.asarray(labels, np.int64)
    out = np.full(len(labels), -1, np.int64)
    if not active.any():
        return out
    lab = labels[active]
    _, first = np.unique(lab, return_index=True)
    order = np.argsort(first)                        # components by their first row
    rank = np.empty(len(order), np.int64)
    rank[order] = np.arange(len(order))
    uniq = np.unique(lab)
    out[active] = rank[np.searchsorted(uniq, lab)]
    return out


def components(A) -> np.ndarray:
    """Connected component per Loci row (-1 for rows without links)."""
    import graph_tool.all as gt
    comp, _ = gt.label_components(A.graph())
    return _canonical(np.asarray(comp.a, np.int64).copy(), A.degree > 0)


def pagerank(A, weight=None, *, damping: float = 0.85, tol: float = 1e-10) -> np.ndarray:
    """PageRank per Loci row (rows without links included)."""
    import graph_tool.all as gt
    w = _weights(A, weight)
    g = A.graph()
    ep = g.new_ep("double", vals=w) if w is not None else None
    pr = gt.pagerank(g, damping=damping, weight=ep, epsilon=tol)
    return np.array(pr.a, np.float64)                     # copy while the property map is alive


def layout(A, rows, *, kind: str = "spring", seed: int = 0) -> np.ndarray:
    """2-D positions (len(rows) x 2) for the subgraph induced by ``rows``.

    ``kind``: 'spring' (graph-tool's force-directed layout), 'circular' or
    'genomic' (x = genomic position, y = 0: a linear browser-like layout).
    """
    rows = np.asarray(rows, np.int64)
    m = len(rows)
    if m == 0:
        return np.zeros((0, 2))
    pos_of = np.full(len(A.loci), -1, np.int64)
    pos_of[rows] = np.arange(m)
    keep = (pos_of[A.src] >= 0) & (pos_of[A.tgt] >= 0)
    return layout_edges(m, pos_of[A.src[keep]], pos_of[A.tgt[keep]], kind=kind, seed=seed,
                        x=A.loci.centers[rows].astype(float))


def layout_edges(m: int, s, t, *, kind: str = "spring", seed: int = 0, x=None) -> np.ndarray:
    """2-D positions for ``m`` vertices joined by the edges ``(s[k], t[k])``.

    'spring' uses graph-tool's force-directed layout (``sfdp_layout``),
    'circular' puts the vertices on a circle, 'genomic' puts them at ``x``
    (e.g. genomic centres) on a line.
    """
    s, t = np.asarray(s, np.int64), np.asarray(t, np.int64)
    if m == 0:
        return np.zeros((0, 2))
    if kind == "circular":
        th = np.linspace(0, 2 * np.pi, m, endpoint=False)
        return np.column_stack([np.cos(th), np.sin(th)])
    if kind == "genomic":
        if x is None:
            raise ValueError("the 'genomic' layout needs x= positions")
        return np.column_stack([np.asarray(x, float), np.zeros(m)])
    if kind != "spring":
        raise ValueError(f"kind must be 'spring', 'circular' or 'genomic', got {kind!r}")
    import graph_tool.all as gt
    gt.seed_rng(seed)
    np.random.seed(seed)
    g = gt.Graph(directed=False)
    g.add_vertex(m)
    g.add_edge_list(np.column_stack([s, t]))
    return np.asarray(gt.sfdp_layout(g).get_2d_array([0, 1]).T, np.float64)

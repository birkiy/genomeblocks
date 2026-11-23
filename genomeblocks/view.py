"""genomeblocks view: our own interactive browser for genomeblocks tables.

One HTML file, no install, no server, works offline. Data travels as the
same columns genomeblocks keeps in memory (gzipped typed arrays); a small
canvas viewer (``_view.js`` + ``_view.css``) draws them. Because the viewer
knows the tables it can do what a generic browser cannot: search a gene and
its anchor CREs (TSS ± r) light up, the anchor's contact profile is drawn
per sample, partners are listed with their edge score, and a trans partner
opens side by side.

Build it like a figure, one track per call (tracks appear in call order)::

    v = View(A, genes=genes, samples={"LNCaP": "#46a8e4", "LuCaP35CR": "#ffa600"})
    v.anchor_profile("contacts of the anchor")
    v.cre_values("node strength", {s: A.vp[f"strength_{s}"] for s in CELLS})
    v.signal("ATAC", ATBW)                       # {sample: bigWig}
    v.intervals("SE", SE); v.intervals("prime", PRIME)   # {sample: Loci or CRE mask}
    v.points("copy number", CNR, segments=SV)    # {sample: DataFrame or TSV path}
    v.cres(); v.loops({s: f"w_{s}" for s in CELLS}); v.genes()
    v.region("MYC", "chr8:124.8-129.2 Mb", gene="MYC"); v.mark("E-MYC", "chr8", 125_234_800)
    v.save("myc.html")        # or just display `v` in a notebook

For BAM/VCF review or huge remote files, export to IGV instead
(:func:`genomeblocks.igv_html`).
"""
from __future__ import annotations

import base64
import gzip
import html as _html
import json
import os
import re
import warnings
from pathlib import Path

import numpy as np

from ._props import freeze
from .genome import _check_names, _sort_key, read_sizes
from .loci import Loci
from .locus import Locus

_HERE = Path(__file__).resolve().parent
_AUTO = ["#46a8e4", "#ffa600", "#2a9d8f", "#d1495b", "#6a4c93", "#577590"]
_MAX_CHROMS = 256                                       # chromosome codes travel as uint8
_PAD = 250_000                                          # extent past the last CRE / gene without a size
_BUILD_LOCI = "build one with Loci.make(path) or Loci.from_frame(df)"
_TWO_LOCI = re.compile(r"\s+(?=[^\s:]+:)")              # whitespace before the next 'chrom:'


def _pack(a, dtype) -> dict:
    a = np.ascontiguousarray(a, dtype=dtype)
    return {"t": np.dtype(dtype).name, "n": int(a.size),
            "b": base64.b64encode(gzip.compress(a.tobytes(), 6, mtime=0)).decode()}   # same data, same page


def _delta(x) -> np.ndarray:
    x = np.asarray(x, np.int64)
    return np.diff(x, prepend=0) if len(x) else x


def _ranges(lo, hi) -> np.ndarray:
    """The ranges ``[lo[i], hi[i])`` concatenated into one index array."""
    n = hi - lo
    total = int(n.sum())
    if not total:
        return np.zeros(0, np.int64)
    return np.repeat(lo - (np.cumsum(n) - n), n) + np.arange(total)


def _codes_of(names, cidx) -> np.ndarray:
    """View chromosome index per name (-1 outside the view), one lookup per distinct name."""
    u, inv = np.unique(np.asarray(names).astype(str), return_inverse=True)
    return np.array([cidx.get(c, -1) for c in u.tolist()], np.int64)[inv]


def _locus_arg(locus):
    """``locus`` of :meth:`View.region` as stored: a string, a Locus, or a list of two of them."""
    def one(x):
        return isinstance(x, (str, Locus))
    if one(locus):
        return locus
    if isinstance(locus, list) and len(locus) == 2 and all(one(x) for x in locus):
        return list(locus)
    raise TypeError(f"a region locus is a region string, a Locus or a list of two of them, not "
                    f"{type(locus).__name__}; build Locus(chrom, start, end) for coordinates")


def _region_loci(locus) -> list:
    """[[chrom, start, end], ...]: the one or two loci of a stored region."""
    if isinstance(locus, list):
        items = locus
    elif isinstance(locus, Locus):
        items = [locus]
    else:
        items = _TWO_LOCI.split(locus.strip())
        if len(items) > 2:
            raise ValueError(f"cannot parse region {locus!r}: a region holds one or two loci")
    out = []
    for x in items:
        lc = Locus.parse(x)
        out.append([lc.chrom, lc.start, lc.end])
    return out


class View:
    """An interactive genome view of genomeblocks tables, saved as one HTML file."""

    def __init__(self, architecture=None, *, cre=None, genes=None, samples=None, title="genomeblocks view",
                 subtitle="", anchor_r=5000, anchor_mode="center", gene_half=500_000, chrom_sizes=None):
        from .architecture import Architecture
        from .genes import Genes
        if architecture is not None:
            if not isinstance(architecture, Architecture):
                raise TypeError(f"architecture must be an Architecture, not {type(architecture).__name__}; "
                                f"build one with Architecture.make(cre, pairs)")
            L = architecture.loci
        elif cre is not None:
            if not isinstance(cre, Loci):
                raise TypeError(f"cre must be a Loci, not {type(cre).__name__}; {_BUILD_LOCI}")
            L = cre
        else:
            raise ValueError("pass an Architecture or cre= (a Loci)")
        if not L.is_sorted:
            raise ValueError("the CRE rows are not genome-sorted; use L.sort() first")
        if genes is not None and not isinstance(genes, Genes):
            raise TypeError(f"genes must be a Genes, not {type(genes).__name__}; build one with Genes.make(gtf)")
        self.A, self.L, self.G = architecture, L, genes
        if samples is None:
            samples = {}
        if not isinstance(samples, dict):
            samples = {s: _AUTO[i % len(_AUTO)] for i, s in enumerate(samples)}
        self.samples = list(samples.items())
        self.title, self.subtitle = title, subtitle
        self.anchor_r, self.anchor_mode, self.gene_half = anchor_r, anchor_mode, gene_half
        self.chrom_sizes = read_sizes(chrom_sizes) if chrom_sizes is not None else {}
        self._tracks, self._regions, self._marks, self._hubs = [], [], [], None
        self._scores, self._score_name = None, "score"

    # ── helpers ───────────────────────────────────────────────────────────
    def _sample(self, key):
        names = [s for s, _ in self.samples]
        if key in names:
            return names.index(key)
        if key is None:
            return None
        self.samples.append((key, _AUTO[len(self.samples) % len(_AUTO)]))
        return len(self.samples) - 1

    def _per_sample(self, x):
        return list(x.items()) if isinstance(x, dict) else [(None, x)]

    def _need_architecture(self, what):
        if self.A is None:
            raise ValueError(f"{what} needs an Architecture; this view was built from cre= only")

    # ── tracks (drawn in the order they are added) ────────────────────────
    def anchor_profile(self, name="contacts of the anchor (O/E)", smooth=1.5, height=None):
        """Per-sample sum of edge weight from the selected gene / CRE to every partner."""
        self._need_architecture("anchor_profile")
        self._tracks.append({"type": "anchor", "name": name, "smooth": smooth, "height": height})
        return self

    def cre_values(self, name, values, smooth=1.0, height=None):
        """Per-CRE numbers (aligned to the CRE rows), drawn as a profile; {sample: array} overlays.
        Values are captured now, read-only."""
        n = len(self.L)
        got = []
        for k, v in self._per_sample(values):
            v = freeze(v, np.float64)
            if v.shape != (n,):
                who = f", sample {k!r}" if k is not None else ""
                raise ValueError(f"cre_values {name!r}{who}: {v.size} values for {n} CRE rows")
            got.append((k, v))
        self._tracks.append({"type": "creval", "name": name, "smooth": smooth, "height": height,
                             "raw": [(self._sample(k), v) for k, v in got]})
        return self

    def signal(self, name, bigwigs, *, bin_size=50, flank=250_000, genome_bin=20_000, height=None):
        """bigWig signal, fine bins around the listed regions and coarse bins genome-wide.
        Sources (paths, ``PyBigToolsHandle``s, open pybigtools readers) are read at encode time."""
        self._tracks.append({"type": "signal", "name": name, "height": height, "bin": bin_size,
                             "flank": flank, "gbin": genome_bin,
                             "raw": [(self._sample(k), v) for k, v in self._per_sample(bigwigs)]})
        return self

    def intervals(self, name, sets, color=None, height=None):
        """Interval rows: {sample or label: a Loci / a boolean mask over the CRE rows}."""
        items = self._per_sample(sets)
        for _, v in items:
            if not (isinstance(v, Loci) or (isinstance(v, np.ndarray) and v.dtype == bool)):
                raise TypeError(f"intervals {name!r}: a set is a Loci or a boolean mask over the CRE rows, "
                                f"not {type(v).__name__}; {_BUILD_LOCI}")
        raw = []
        for k, v in items:
            si = self._sample(k) if (k is None or k in dict(self.samples) or color is None) else None
            raw.append((si, None if si is not None or k is None else str(k), v if isinstance(v, Loci) else freeze(v)))
        self._tracks.append({"type": "intervals", "name": name, "color": color, "height": height, "raw": raw})
        return self

    def points(self, name, tables, *, chrom="chromosome", start="start", end="end", value="log2",
               segments=None, seg_cols=("chrom", "start", "end", "label"), ylim=None, height=None):
        """Scatter of values along the genome (e.g. CNVkit .cnr: chromosome/start/end/log2),
        with optional segments drawn as labelled bars (e.g. SV calls). Columns are read now."""
        got = []
        for k, df in self._per_sample(tables):
            if isinstance(df, (str, os.PathLike)):
                import polars as pl
                df = pl.read_csv(df, separator="\t", infer_schema_length=None)
            cols = list(df.columns)
            missing = [c for c in (chrom, start, value) if c not in cols]
            if missing:
                raise KeyError(f"points {name!r}: no column {', '.join(map(repr, missing))} (columns: {cols})")
            s = np.asarray(df[start].to_numpy())
            pos = (s + np.asarray(df[end].to_numpy())) // 2 if end in cols else s
            got.append((k, freeze(np.asarray(df[chrom].to_numpy()).astype(str)), freeze(pos),
                        freeze(df[value].to_numpy(), np.float64)))
        c, a, b, lab = seg_cols
        segs = []
        for k, df in self._per_sample({} if segments is None else segments):
            cols = list(df.columns)
            missing = [x for x in (c, a, b) if x not in cols]
            if missing:
                raise KeyError(f"points {name!r} segments: no column {', '.join(map(repr, missing))} "
                               f"(columns: {cols})")
            labels = (np.asarray(df[lab].to_numpy()).astype(str) if lab and lab in cols
                      else np.full(len(df), "", dtype=object))
            segs.append((k, freeze(np.asarray(df[c].to_numpy()).astype(str)),
                         freeze(df[a].to_numpy(), np.int64), freeze(df[b].to_numpy(), np.int64), freeze(labels)))
        self._tracks.append({"type": "points", "name": name, "height": height, "ylim": ylim,
                             "raw": [(self._sample(k), ch, p, v) for k, ch, p, v in got],
                             "segs": [(self._sample(k), *rest) for k, *rest in segs]})
        return self

    def cres(self, name="CREs", height=None):
        """The CRE rows (promoters darker); the anchor and its partners are highlighted."""
        self._tracks.append({"type": "cre", "name": name, "height": height})
        return self

    def loops(self, score="w", name="loops", height=None):
        """Edges as arcs (trans edges as labelled stubs); score: an edge column or {sample: column}.
        The default is the raw-contact column ``w``; pass ``"n"`` after ``Architecture.normalize``.
        Replaces the view-wide edge score set."""
        self._need_architecture("loops")
        items = self._per_sample(score)
        cols = [freeze(self.A.ep[col], np.float64) for _, col in items]
        self._scores = [(self._sample(k), v) for (k, _), v in zip(items, cols)]
        self._score_name = "O/E" if all(str(col).startswith("n") for _, col in items) else "score"
        self._tracks.append({"type": "loops", "name": name, "height": height})
        return self

    def genes(self, name="genes", height=None):
        """Gene models: each gene's representative transcript with its exons."""
        if self.G is None:
            raise ValueError("genes needs gene models; build the View with genes=")
        self._tracks.append({"type": "genes", "name": name, "height": height})
        return self

    # ── navigation ────────────────────────────────────────────────────────
    def region(self, label, locus=None, *, gene=None, note="", anchor=None):
        """A one-click button. ``locus`` may hold two loci ('chrA:… chrB:…', or a list of two) for a
        split view; ``gene`` anchors that gene, ``anchor`` a CRE row. Loci are parsed at encode time."""
        if gene is not None and self.G is not None:
            g = self.G[gene]                                   # KeyError for an unknown gene
            if locus is None:                                  # the TSS the genes track draws for it
                k = int(self.G.representative()[g.row])
                tss = int(self.G.tss.starts[self.G.transcripts["tss"][k]]) if k >= 0 else g.tss.start
                locus = Locus(g.chrom, max(0, tss - self.gene_half), tss + self.gene_half)
        self._regions.append({"label": label, "note": note, "locus": _locus_arg(label if locus is None else locus),
                              "gene": gene, "anchorRow": None if anchor is None else int(anchor)})
        return self

    def mark(self, label, chrom, pos):
        self._marks.append({"label": label, "chrom": chrom, "pos": int(pos)})
        return self

    def hubs(self, values, n=12, label=None):
        """'Top hubs' list: the n CRE rows with the largest ``values`` (NaN last), computed now."""
        v = np.asarray(values, float)
        if v.shape != (len(self.L),):
            raise ValueError(f"hubs: {v.size} values for {len(self.L)} CRE rows")
        top = np.argsort(-v, kind="stable")[:n]
        self._hubs = [{"row": int(i), "label": self._uid(i),
                       "note": f"{label or 'value'} {v[i]:.1f}" + self._cre_note(i)} for i in top]
        return self

    def _uid(self, i):
        L = self.L
        return f"{L.genome.names[L.codes[i]]}:{int(L.starts[i]):,}-{int(L.ends[i]):,}"

    def _cre_note(self, i):
        A = self.A
        if A is None:
            return ""
        out = ""
        if "annot" in A.vp:
            out += f" · {A.vp['annot'][i]}"
        for k in A.vp:
            if k.startswith("gene") and A.vp[k][i]:
                out += f" · {A.vp[k][i]}"
                break
        return out

    # ── encoding ──────────────────────────────────────────────────────────
    def _payload(self) -> dict:
        from .genes import LABELS
        L, A, G = self.L, self.A, self.G
        g = L.genome
        names = {g.names[c] for c in np.unique(L.codes).tolist()}
        if G is not None:
            S = G.spans
            names |= {S.genome.names[c] for c in np.unique(S.codes).tolist()}
        for t in self._tracks:
            if t["type"] == "points":
                for _, ch, _, _ in t["raw"]:
                    names |= set(np.unique(ch).tolist())
        chroms = sorted(names, key=_sort_key)
        if len(chroms) > _MAX_CHROMS:
            raise ValueError(f"{len(chroms)} chromosomes in the view; at most {_MAX_CHROMS} fit its uint8 "
                             f"chromosome codes: keep fewer chromosomes in the CRE rows, genes and point tables")
        cidx = {c: i for i, c in enumerate(chroms)}

        def remap(genome):                                     # Genome code -> view chromosome, -1 outside
            return np.array([cidx.get(n, -1) for n in genome.names], np.int64)

        lmap = remap(g)
        gmap = remap(S.genome) if G is not None else None     # Genes may have their own Genome
        sizes = np.array([self.chrom_sizes.get(c) or g.size(c) or 0 for c in chroms], np.int64)
        if (sizes == 0).any():                                 # fallback: last CRE / gene end + 250 kb
            ext = np.zeros(len(chroms), np.int64)
            np.maximum.at(ext, lmap[L.codes], L.ends)
            if G is not None:
                np.maximum.at(ext, gmap[S.codes], S.ends)
            sizes = np.where(sizes == 0, ext + _PAD, sizes)
        D = {"title": self.title, "chroms": chroms, "sizes": sizes.tolist(), "labels": list(LABELS),
             "samples": [{"name": s, "color": c} for s, c in self.samples],
             "anchorR": self.anchor_r, "anchorMode": self.anchor_mode, "geneHalf": self.gene_half,
             "marks": self._marks}
        parts = {}

        def iv(codes, starts, ends):                           # sorted interval set on view chromosomes
            ok = codes >= 0
            codes, starts, ends = codes[ok], starts[ok], ends[ok]
            o = np.lexsort((starts, codes))
            return {"chrom": _pack(codes[o], np.uint8), "start": _pack(_delta(starts[o]), np.int32),
                    "len": _pack(np.maximum(ends[o] - starts[o], 1), np.uint32)}

        # CRE rows (genome-sorted, checked at construction; natural order = the view's chromosome order)
        cre = {"chrom": _pack(lmap[L.codes], np.uint8), "start": _pack(_delta(L.starts), np.int32),
               "len": _pack(L.ends - L.starts, np.uint32)}
        gene_names = []
        if A is not None:
            if "annot" in A.vp:
                u, inv = np.unique(np.asarray(A.vp["annot"], dtype=object).astype(str), return_inverse=True)
                lab = {v: i for i, v in enumerate(LABELS)}
                cre["label"] = _pack(np.array([lab.get(x, 0) for x in u.tolist()], np.uint8)[inv], np.uint8)
            gk = next((k for k in A.vp if k.startswith("gene")), None)
            if gk:
                gene_names, inv = np.unique(np.asarray(A.vp[gk], dtype=object).astype(str), return_inverse=True)
                gene_names = gene_names.tolist()
                gidx = inv.astype(np.int32)
                if "" in gene_names:
                    gidx[gidx == gene_names.index("")] = -1
                cre["gene"] = _pack(gidx, np.int32)
        D["cre"], D["creGeneNames"] = cre, gene_names
        parts["CREs"] = sum(len(v["b"]) for v in cre.values())

        # edges with per-sample scores (the raw-contact column w without a loops call)
        if A is not None:
            if self._scores is not None:
                scores, score_name = self._scores, self._score_name
            else:
                scores = [(None, A.ep["w"] if "w" in A.ep else np.zeros(A.n_links))]
                score_name = "score"
            D["edges"] = {"src": _pack(_delta(A.src), np.int32),
                          "dt": _pack(np.asarray(A.tgt, np.int64) - A.src, np.int32),
                          "scores": [{"sample": s, "v": _pack(np.nan_to_num(v), np.float32)} for s, v in scores],
                          "scoreName": score_name}
            parts["edges"] = len(D["edges"]["src"]["b"]) + len(D["edges"]["dt"]["b"]) + \
                sum(len(x["v"]["b"]) for x in D["edges"]["scores"])

        # genes: each gene's representative transcript (canonical when selected, else the longest),
        # its exons (the features linked to it), its TSS row of G.tss
        if G is not None:
            T, Lk, F = G.transcripts, G.links, G.features
            tx = G.representative()
            tx = tx[tx >= 0]                                   # genes without transcripts are skipped
            sp = np.asarray(T["span"])[tx]
            o = np.lexsort((S.starts[sp], gmap[S.codes[sp]]))
            tx, sp = tx[o], sp[o]
            ex = np.asarray(Lk["kind"]) == 0
            f_tx, f_row = np.asarray(Lk["transcript"])[ex], np.asarray(Lk["feature"])[ex]
            f_s, f_e = F.starts[f_row], F.ends[f_row]
            o = np.lexsort((f_s, f_tx))
            f_tx, f_s, f_e = f_tx[o], f_s[o], f_e[o]
            lo, hi = np.searchsorted(f_tx, tx), np.searchsorted(f_tx, tx, side="right")
            ex_idx = _ranges(lo, hi)
            gstart = S.starts[sp]
            D["genes"] = {"chrom": _pack(gmap[S.codes[sp]], np.uint8), "start": _pack(_delta(gstart), np.int32),
                          "len": _pack(S.ends[sp] - gstart, np.uint32), "strand": _pack(S.strands[sp], np.uint8),
                          "nex": _pack(hi - lo, np.uint16),
                          "exStart": _pack(f_s[ex_idx] - np.repeat(gstart, hi - lo), np.int32),
                          "exLen": _pack(f_e[ex_idx] - f_s[ex_idx], np.uint32),
                          "tss": _pack(G.tss.starts[np.asarray(T["tss"])[tx]], np.int32),
                          "names": np.asarray(G.genes["gene_name"])[np.asarray(T["gene"])[tx]].astype(str).tolist()}
            parts["genes"] = sum(len(v["b"]) for v in D["genes"].values() if isinstance(v, dict)) + \
                len(json.dumps(D["genes"]["names"]))

        # regions → loci
        regions = [{"label": r["label"], "note": r["note"], "loci": _region_loci(r["locus"]), "gene": r["gene"],
                    "anchorRow": r["anchorRow"]} for r in self._regions]
        D["regions"] = regions
        if self._hubs is not None:
            D["hubs"] = self._hubs
        elif A is not None and "strength" in A.vp:
            self.hubs(A.vp["strength"], label="strength")
            D["hubs"] = self._hubs

        # tracks
        creCols, tracks = [], []
        windows = sorted({(c, max(0, a), b) for r in regions for c, a, b in r["loci"]})
        for t in self._tracks:
            o = {"type": t["type"], "name": t["name"]}
            if t.get("height"):
                o["height"] = t["height"]
            if t["type"] == "anchor":
                o["smooth"] = t["smooth"]
            elif t["type"] == "creval":
                o["smooth"], o["series"] = t["smooth"], []
                for s, v in t["raw"]:
                    creCols.append({"name": t["name"], "sample": s, "v": _pack(v, np.float32)})
                    o["series"].append({"sample": s, "col": len(creCols) - 1})
                parts[f"track: {t['name']}"] = sum(len(c["v"]["b"]) for c in creCols[-len(t["raw"]):])
            elif t["type"] == "signal":
                o["series"] = []
                parts[f"track: {t['name']}"] = self._signal(t, chroms, cidx, windows, o["series"])
            elif t["type"] == "intervals":
                o["series"], size = [], 0
                if t["color"]:
                    o["color"] = t["color"]
                for s, label, v in t["raw"]:
                    if isinstance(v, Loci):
                        enc = iv(remap(v.genome)[v.codes], v.starts, v.ends)
                    else:
                        enc = iv(lmap[L.codes[v]], L.starts[v], L.ends[v])
                    o["series"].append({"sample": s, "label": label, **enc})
                    size += sum(len(x["b"]) for x in enc.values())
                parts[f"track: {t['name']}"] = size
            elif t["type"] == "points":
                o["series"], size = [], 0
                for s, ch, pos, val in t["raw"]:
                    codes = _codes_of(ch, cidx)
                    ok = (codes >= 0) & np.isfinite(val)
                    oo = np.lexsort((pos[ok], codes[ok]))
                    enc = {"chrom": _pack(codes[ok][oo], np.uint8), "pos": _pack(_delta(pos[ok][oo]), np.int32),
                           "v": _pack(val[ok][oo], np.float32)}
                    o["series"].append({"sample": s, **enc})
                    size += sum(len(x["b"]) for x in enc.values())
                o["segments"] = [{"sample": s, "chrom": cidx[c], "start": a, "end": b, "label": lab}
                                 for s, ch, sa, sb, sl in t["segs"]
                                 for c, a, b, lab in zip(ch.tolist(), sa.tolist(), sb.tolist(), sl.tolist())
                                 if c in cidx]
                if t["ylim"]:
                    o["ylim"] = list(t["ylim"])
                parts[f"track: {t['name']}"] = size
            tracks.append(o)
        D["tracks"], D["creCols"] = tracks, creCols
        return D, parts

    @staticmethod
    def _signal(t, chroms, cidx, windows, series) -> int:
        """Encode one signal track into ``series``: coarse maxima genome-wide, fine means around the
        regions. Every window's length is a multiple of its bin, so bins are base-exact."""
        from .backends.bigwig import open_bigwig
        size = 0
        for s, src in t["raw"]:
            coarse, fine = [], []
            h = open_bigwig(src)                               # a path, a PyBigToolsHandle or a pybigtools reader
            try:
                csz = h.chroms()
                missing = set(_check_names(chroms, csz))       # ValueError on another naming style
                if missing:
                    what = src if isinstance(src, (str, os.PathLike)) else type(src).__name__
                    warnings.warn(f"signal {t['name']!r}: {len(missing)} of {len(chroms)} view chromosomes are "
                                  f"not in the bigWig {what}; skipped", UserWarning, stacklevel=4)
                for c in chroms:
                    if c in missing:
                        continue
                    n = max(1, csz[c] // t["gbin"])
                    v = h.stats_array(c, 0, n * t["gbin"], n_bins=n, stat="max", missing=0.0)
                    coarse.append({"chrom": cidx[c], "bin": t["gbin"], "v": _pack(np.nan_to_num(v), np.float32)})
                for c, a, b in windows:
                    if c not in csz or c not in cidx:
                        continue
                    a, b = max(0, a - t["flank"]), min(csz[c], b + t["flank"])
                    n = max(1, (b - a) // t["bin"])
                    v = h.stats_array(c, a, a + n * t["bin"], n_bins=n, stat="mean", missing=0.0)
                    fine.append({"chrom": cidx[c], "start": a, "bin": t["bin"],
                                 "v": _pack(np.nan_to_num(v), np.float32)})
            finally:
                h.close()
            series.append({"sample": s, "coarse": coarse, "fine": fine})
            size += sum(len(w["v"]["b"]) for w in coarse + fine)
        return size

    def to_html(self, standalone: bool = True):
        """``(page, parts)``: the HTML page and the encoded size of each part. With no track added,
        adds the default figure first; with no ``hubs`` call, lists the top hubs by strength."""
        if not self._tracks:                                  # a sensible default figure
            if self.A is not None:
                self.anchor_profile()
                if "strength" in self.A.vp:
                    self.cre_values("node strength", self.A.vp["strength"])
            self.cres()
            if self.A is not None:
                self.loops()
            if self.G is not None:
                self.genes()
        D, parts = self._payload()
        js = (_HERE / "_view.js").read_text()
        css = (_HERE / "_view.css").read_text()
        body = _BODY.format(title=_html.escape(self.title), sub=_html.escape(self.subtitle))
        blob = json.dumps(D, separators=(",", ":")).replace("</", "<\\/")
        page = (f"<title>{_html.escape(self.title)}</title>\n<style>{css}</style>\n{body}\n"
                f'<script type="application/json" id="gb-data">{blob}</script>\n<script>{js}</script>\n')
        if standalone:
            page = ('<!doctype html>\n<html lang="en"><head><meta charset="utf-8">\n'
                    '<meta name="viewport" content="width=device-width, initial-scale=1, viewport-fit=cover">\n'
                    + page.replace("</style>\n", "</style>\n</head><body>\n", 1) + "</body></html>\n")
        parts["viewer (js + css)"] = len(js) + len(css)
        parts["total"] = len(page)
        return page, parts

    def save(self, path: str, standalone: bool = True) -> dict:
        """Write the page; returns the encoded size of each part."""
        page, parts = self.to_html(standalone)
        with open(path, "w") as f:
            f.write(page)
        return parts

    def _repr_html_(self):
        page, _ = self.to_html(True)
        return (f'<iframe srcdoc="{_html.escape(page, quote=True)}" style="width:100%;height:880px;border:0" '
                f'title="{_html.escape(self.title)}"></iframe>')


def view_html(path, *, architecture=None, cre=None, genes=None, signal=None, regions=(), notes=None,
              title: str = "genomeblocks view", subtitle: str = "", standalone: bool = True, **kw) -> dict:
    """One-call version with the default figure (anchor profile, strength, signal, CREs, loops, genes)."""
    v = View(architecture, cre=cre, genes=genes, title=title, subtitle=subtitle, **kw)
    notes = notes or {}
    for r in regions:
        v.region(str(r), str(r), note=notes.get(str(r), ""))
    if architecture is not None:
        v.anchor_profile()
        if "strength" in architecture.vp:
            v.cre_values("node strength", architecture.vp["strength"])
    for name, bw in (signal or {}).items():
        v.signal(name, bw)
    v.cres()
    if architecture is not None:
        v.loops()
    if genes is not None:
        v.genes()
    return v.save(path, standalone)


_BODY = """<div class="gbv">
<header><h1>{title}</h1><p class="sub">{sub}</p></header>
<div class="bar">
  <label class="vh" for="gbv-locus">Locus or gene</label>
  <input id="gbv-locus" type="text" spellcheck="false" autocomplete="off" placeholder="a gene name, or chr8:127,700,000-128,100,000">
  <button type="button" id="gbv-go">Go</button>
  <button type="button" id="gbv-out" aria-label="Zoom out">−</button>
  <button type="button" id="gbv-in" aria-label="Zoom in">+</button>
  <div id="gbv-samples" class="chips" aria-label="Samples (click to hide or show)"></div>
  <span class="hint">drag to pan · wheel or double-click to zoom · click a CRE or gene</span>
</div>
<div class="main">
  <aside class="side">
    <section><h2>Regions</h2><div id="gbv-regions" class="list"></div></section>
    <section><h2>Top hubs</h2><div id="gbv-hubs" class="list"></div></section>
  </aside>
  <div class="stage"><div id="gbv-panels" class="panels"></div>
    <section id="gbv-inspect" class="inspect" hidden></section></div>
</div>
<div id="gbv-tip" class="tip" hidden></div>
<p class="foot">Made with genomeblocks · all data is inside this file</p>
</div>"""

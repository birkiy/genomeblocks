#!/usr/bin/env python3
"""Build the Benchmarks page of the docs site from results/*.json.

    python benchmarks/build_site.py      # writes docs/benchmarks/index.md

Charts are inline SVG styled by the site's tokens (``.gbc`` rules in
docs/_sass/custom/custom.scss). Form: timings span orders of magnitude, so
engine comparisons are dot plots on a log axis, with genomeblocks in the
module's colour and every other engine in grey (emphasis, not a categorical
palette). Every chart has a native hover title per mark and a table twin.
"""
from __future__ import annotations

import json
import math
from html import escape
from pathlib import Path

HERE = Path(__file__).resolve().parent
RES = HERE / "results"
OUT = HERE.parent / "docs" / "benchmarks" / "index.md"


# ── formatting ───────────────────────────────────────────────────────────────

def ftime(s: float) -> str:
    if s is None or not math.isfinite(s):
        return "–"
    if s < 1e-3:
        return f"{s * 1e6:.1f} µs" if s < 1e-5 else f"{s * 1e6:.0f} µs"
    if s < 1:
        return f"{s * 1e3:.1f} ms" if s < 0.01 else f"{s * 1e3:.0f} ms"
    if s < 120:
        return f"{s:.1f} s" if s < 10 else f"{s:.0f} s"
    return f"{s / 60:.1f} min"


def ftick(s: float) -> str:
    """Axis ticks at decades: 1 µs, 10 ms, 1 s, 1,000 s."""
    if s < 1e-3:
        return f"{s * 1e6:g} µs"
    if s < 1:
        return f"{s * 1e3:g} ms"
    return f"{s:,g} s"


def fnum(x: float) -> str:
    for d, u in ((1e9, "G"), (1e6, "M"), (1e3, "k")):
        if x >= d:
            v = x / d
            t = f"{v:.0f}" if v >= 10 else f"{v:.1f}"
            return (t[:-2] if t.endswith(".0") else t) + u
    t = f"{x:.0f}" if x >= 10 else f"{x:.1f}"
    return t[:-2] if t.endswith(".0") else t


def fx(r: float) -> str:
    return f"{r:,.0f}×" if r >= 10 else f"{r:.1f}×"


def _current(r) -> bool:
    """False for a row that times a genomeblocks engine or call that is gone (the engine choices of
    2.0: cgranges / ncls / pandas / MOODS / pure-Python readers, the other graph engines, the
    removed calls): results files of earlier releases still hold such rows."""
    e, s = str(r.get("engine") or ""), str(r.get("step") or "")
    if e.startswith("genomeblocks") and any(k in e for k in ("cgranges", "ncls", "pure-Python", "zoom",
                                                            "(MOODS)", "(pandas)")):
        return False
    if e in ("igraph", "networkx", "scipy"):
        return False
    if s.startswith("annotations (") and s != "annotations (genomeblocks)":
        return False
    return not (s.endswith("parser)") or s == "nearest_genes" or s.startswith("support"))


def load(name):
    p = RES / f"{name}.json"
    if not p.exists():
        return None
    d = json.loads(p.read_text())
    d["rows"] = [r for r in d["rows"] if _current(r)]
    return d


def version(d) -> str:
    return d.get("env", {}).get("versions", {}).get("genomeblocks") or "?"


SECTION_VERSION = [None]      # the genomeblocks version of the section being written (for its tiles)


def heading(md, d, title, attrs):
    """The section heading and the line that says which genomeblocks version the numbers come from."""
    SECTION_VERSION[0] = version(d)
    md.append(f"## {title}\n{{: {attrs} }}\n")
    md.append(f"Measured with genomeblocks {SECTION_VERSION[0]}.\n")


# ── charts ───────────────────────────────────────────────────────────────────

def _log_ticks(lo, hi):
    a, b = math.floor(math.log10(lo)), math.ceil(math.log10(hi))
    return [10.0 ** k for k in range(a, b + 1)]


def dotplot(rows, *, kind="green", unit="s", label="", width=880, left=300):
    """rows: (label, value, is_genomeblocks, hover_note). Log x axis."""
    rows = [r for r in rows if r[1] and r[1] > 0]
    rows.sort(key=lambda r: -r[1] if unit == "rate" else r[1])     # best first
    rh, top = 28, 8
    h = top + rh * len(rows) + 34
    vals = [r[1] for r in rows]
    ticks = _log_ticks(min(vals) / 1.6, max(vals) * 1.6)
    lo, hi = math.log10(ticks[0]), math.log10(ticks[-1])
    x0, x1 = left, width - 96
    X = lambda v: x0 + (math.log10(v) - lo) / (hi - lo) * (x1 - x0)
    fmt = ftime if unit == "s" else fnum
    tfmt = ftick if unit == "s" else fnum
    out = [f'<svg class="gbc" viewBox="0 0 {width} {h}" role="img" aria-label="{escape(label)}" '
           f'xmlns="http://www.w3.org/2000/svg">']
    for t in ticks:
        out.append(f'<line class="grid" x1="{X(t):.1f}" y1="{top}" x2="{X(t):.1f}" y2="{h - 26}"/>')
        out.append(f'<text class="tick" x="{X(t):.1f}" y="{h - 10}" text-anchor="middle">{tfmt(t)}</text>')
    for i, (lab, v, gb, note) in enumerate(rows):
        y = top + rh * i + rh / 2
        out.append(f'<g class="row{" gb " + kind if gb else ""}"><title>{escape(lab)}: {fmt(v)}'
                   f'{" · " + escape(note) if note else ""}</title>')
        out.append(f'<rect class="hit" x="0" y="{y - rh / 2:.1f}" width="{width}" height="{rh}"/>')
        out.append(f'<line class="rowline" x1="{x0}" y1="{y:.1f}" x2="{x1}" y2="{y:.1f}"/>')
        out.append(f'<text class="lab" x="{left - 14}" y="{y + 4:.1f}" text-anchor="end">{escape(lab)}</text>')
        out.append(f'<circle class="dot" cx="{X(v):.1f}" cy="{y:.1f}" r="5.5"/>')
        out.append(f'<text class="val" x="{X(v) + 11:.1f}" y="{y + 4:.1f}">{fmt(v)}</text>')
        out.append("</g>")
    out.append("</svg>")
    return "\n".join(out)


def linechart(series, *, kind="green", xlab="", ylab="", label="", width=880, h=300, xfmt=fnum, yfmt=fnum,
              ylog=True, ytick=None):
    """series: (name, [(x, y), ...], is_genomeblocks). Log x (and y) axes, end labels."""
    left, right, top, bottom = 64, 230, 14, 44
    xs = [x for _, pts, _ in series for x, _ in pts]
    ys = [y for _, pts, _ in series for _, y in pts if y > 0]
    xt = _log_ticks(min(xs), max(xs))
    yt = _log_ticks(min(ys) / 1.3, max(ys) * 1.3) if ylog else None
    lx0, lx1 = math.log10(xt[0]), math.log10(xt[-1])
    if ylog:
        ly0, ly1 = math.log10(yt[0]), math.log10(yt[-1])
    X = lambda v: left + (math.log10(v) - lx0) / (lx1 - lx0) * (width - left - right)
    Y = lambda v: (h - bottom) - (math.log10(v) - ly0) / (ly1 - ly0) * (h - bottom - top)
    out = [f'<svg class="gbc" viewBox="0 0 {width} {h}" role="img" aria-label="{escape(label)}" '
           f'xmlns="http://www.w3.org/2000/svg">']
    for t in yt:
        out.append(f'<line class="grid" x1="{left}" y1="{Y(t):.1f}" x2="{width - right}" y2="{Y(t):.1f}"/>')
        out.append(f'<text class="tick" x="{left - 8}" y="{Y(t) + 4:.1f}" text-anchor="end">{(ytick or yfmt)(t)}</text>')
    for t in xt:
        out.append(f'<text class="tick" x="{X(t):.1f}" y="{h - bottom + 18}" text-anchor="middle">{xfmt(t)}</text>')
    out.append(f'<line class="axis" x1="{left}" y1="{h - bottom}" x2="{width - right}" y2="{h - bottom}"/>')
    out.append(f'<text class="axl" x="{(left + width - right) / 2}" y="{h - 6}" text-anchor="middle">{escape(xlab)}</text>')
    ends = []
    order = sorted(series, key=lambda s: s[2])          # grey first, emphasis on top
    for name, pts, gb in order:
        pts = sorted(pts)
        d = " ".join(f"{X(x):.1f},{Y(y):.1f}" for x, y in pts)
        cls = f"line gb {kind}" if gb else "line"
        out.append(f'<g class="{cls}"><title>{escape(name)}</title><polyline points="{d}"/>')
        for x, y in pts:
            out.append(f'<circle cx="{X(x):.1f}" cy="{Y(y):.1f}" r="4"><title>{escape(name)} · '
                       f'{xfmt(x)}: {yfmt(y)}</title></circle>')
        out.append("</g>")
        ends.append([Y(pts[-1][1]), X(pts[-1][0]), name, gb])
    ends.sort()
    for i in range(1, len(ends)):                     # keep end labels 14 px apart
        ends[i][0] = max(ends[i][0], ends[i - 1][0] + 14)
    for y, x, name, gb in ends:
        out.append(f'<text class="lab{" gbl" if gb else ""}" x="{width - right + 10}" y="{y + 4:.1f}">{escape(name)}</text>')
        out.append(f'<line class="leader" x1="{x + 6:.1f}" y1="{y:.1f}" x2="{width - right + 6}" y2="{y:.1f}"/>')
    out.append("</svg>")
    return "\n".join(out)


def figure(svg, caption, table=None):
    t = ""
    if table:
        head, rows = table
        th = "".join(f"<th>{escape(h)}</th>" for h in head)
        tr = "".join("<tr>" + "".join(f"<td>{c}</td>" for c in r) + "</tr>" for r in rows)
        t = f'<details class="gb-table"><summary>Table</summary><table><thead><tr>{th}</tr></thead><tbody>{tr}</tbody></table></details>'
    return (f'<figure class="gb-fig gb-chart"><div class="gb-fig-body">\n{svg}\n</div>'
            f'<figcaption>{caption}</figcaption>{t}</figure>\n')


def tiles(items):
    out = ['<div class="gb-tiles">']
    for label, value, context, kind in items:
        out.append(f'<div class="gb-tile {kind}"><span class="tile-label">{escape(label)}</span>'
                   f'<span class="tile-value">{escape(value)}</span><span class="tile-ctx">{context}</span></div>')
    out.append("</div>")
    return "\n".join(out)


def rows_where(d, **kw):
    return [r for r in d["rows"] if all(r.get(k) == v for k, v in kw.items())]


def pick(d, **kw):
    r = rows_where(d, **kw)
    return r[0] if r else None


SHORT = {
    "pandas chunked parse only (I/O floor)": "parse only (I/O floor)",
    "polars chunked parse only (I/O floor)": "parse only (I/O floor)",
    "genomeblocks count_pairs (50 kb x partner chrom)": "count_pairs · 50 kb × partner",
    "genomeblocks count_pairs (target_chrom=chr1)": "count_pairs · one partner",
    "genomeblocks count_pairs_2d (500 kb)": "count_pairs_2d · 500 kb",
    "cooler cload pairs (500 kb, CLI)": "cooler cload · 500 kb (CLI)",
    "naive per-pair loop (cgranges lookup)": "per-pair Python loop",
    "naive per-pair loop (overlap_rows per end)": "per-pair Python loop",
    "genomeblocks scan_motifs_matrix (lightmotif)": "genomeblocks",
    "genomeblocks scan_motifs_matrix": "genomeblocks",
    "MOODS (C++, all motifs per pass)": "MOODS (C++)",
    "MEME FIMO --text (CLI)": "MEME FIMO (CLI)",
    "Atlas.giggle (incl. Fisher + DataFrame)": "Atlas.giggle (with Fisher + table)",
    "make (50k loops -> graph)": "make (50k loops → graph)",
    "genomeblocks (numpy point index)": "genomeblocks",
    "genomeblocks · pybigtools (exact)": "genomeblocks",
}


def short(name: str) -> str:
    return SHORT.get(name, name)


def is_gb(name: str) -> bool:
    return name.lower().startswith("genomeblocks") or name.startswith("Atlas")


# ── sections ─────────────────────────────────────────────────────────────────

def sec_loci(md, tl):
    d = load("loci")
    if not d:
        return
    rows = d["rows"]
    lat = {short(r["engine"]): r["seconds"] for r in rows if r["op"] == "latency"}
    gbl = next((v for k, v in lat.items() if is_gb(k)), None)
    heading(md, d, "Loci", ".sec-green #loci")
    if gbl and "pyranges" in lat and "bioframe" in lat:
        tl.append(("One overlap lookup", ftime(gbl),
                   f"on 100k peaks: {fx(lat['pyranges'] / gbl)} faster than pyranges, "
                   f"{fx(lat['bioframe'] / gbl)} than bioframe", "green"))
        md.append(f"A single overlap query against a table that keeps its lookup structure is the cost of every "
                  f"interactive question (\"what overlaps this peak?\"): **{ftime(gbl)}** per lookup with "
                  f"genomeblocks, against {ftime(lat['pyranges'])} for pyranges, which has to slice a dataframe "
                  f"per call.\n")
        md.append(figure(dotplot([(k, v, is_gb(k), "per query, 100k peaks") for k, v in lat.items()],
                                 kind="green", label="Single overlap query latency"),
                         "<strong>One overlap lookup</strong> against 100,000 peaks (median per query; log scale)."))
    big = max(r["n"] for r in rows if r["op"] == "intersect")
    for op, title, cap in (("intersect", "A & B", "rows of A overlapping B"), ("merge", "merge", "sort + merge of A ∪ B")):
        sel = [r for r in rows if r["op"] == op and r["n"] == big]
        if not sel:
            continue
        t = {r["engine"]: r["seconds"] for r in sel}
        md.append(figure(dotplot([(k, v, is_gb(k), f"n = {big:,}") for k, v in t.items()], kind="green",
                                 label=f"{title} at {big:,} intervals"),
                         f"<strong>{escape(title)}</strong> on {fnum(big)} intervals per set ({cap}); every engine "
                         f"returns the same rows."))
    # verdict on bulk ops
    t_i = {r["engine"]: r["seconds"] for r in rows if r["op"] == "intersect" and r["n"] == big}
    t_m = {r["engine"]: r["seconds"] for r in rows if r["op"] == "merge" and r["n"] == big}
    if "genomeblocks" in t_i and "pyranges" in t_i and "genomeblocks" in t_m and "pyranges" in t_m:
        md.append(f"On whole-set operations at {fnum(big)} intervals genomeblocks does `A & B` in "
                  f"{ftime(t_i['genomeblocks'])} and `merge` in {ftime(t_m['genomeblocks'])}, against "
                  f"{ftime(t_i['pyranges'])} and {ftime(t_m['pyranges'])} for pyranges.\n")
    sizes = sorted({r["n"] for r in rows if r["op"] == "intersect"})
    engines = []
    for r in rows:
        if r["op"] in ("intersect", "merge", "make") and r["engine"] not in engines:
            engines.append(r["engine"])
    trows = []
    for op in ("intersect", "merge", "make"):
        for e in engines:
            vals = {r["n"]: r["seconds"] for r in rows if r["op"] == op and r["engine"] == e}
            if vals:
                trows.append([op, escape(e)] + [ftime(vals.get(n)) if n in vals else "–" for n in sizes])
    md.append('<details class="gb-table"><summary>All Loci timings</summary><table><thead><tr><th>op</th><th>engine</th>'
              + "".join(f"<th>n = {fnum(n)}</th>" for n in sizes) + "</tr></thead><tbody>"
              + "".join("<tr>" + "".join(f"<td>{c}</td>" for c in r) + "</tr>" for r in trows)
              + "</tbody></table></details>\n")


def sec_signal(md, tl):
    d = load("signal")
    if not d:
        return
    heading(md, d, "Signal", ".sec-green #signal")
    eng = rows_where(d, part="engines")
    if eng:
        gb = next((r for r in eng if is_gb(r["engine"])), None)
        dt = next((r for r in eng if r["engine"].startswith("deepTools")), None)
        pw = next((r for r in eng if r["engine"].startswith("pyBigWig stats") and "exact" in r["engine"]), None)
        if gb and dt:
            tl.append(("bigWig → heatmap matrix", fx(gb["rate"] / dt["rate"]),
                       f"faster than deepTools computeMatrix on one core ({fnum(gb['rate'])} vs "
                       f"{fnum(dt['rate'])} regions/s)", "green"))
            md.append(f"Filling a heatmap matrix (200 bins, ±3 kb) is one native call per region and track: "
                      f"**{fnum(gb['rate'])} regions/s** on one core, {fx(gb['rate'] / dt['rate'])} deepTools "
                      f"`computeMatrix`" + (f" and {fx(gb['rate'] / pw['rate'])} pyBigWig's binned `stats()`" if pw else "")
                      + ". Every engine returns the same matrix (deepTools differs only at bin edges, r ≥ 0.99).\n")
        md.append(figure(dotplot([(short(r["engine"]), r["rate"], is_gb(r["engine"]), f"{r['n_loci']:,} regions")
                                  for r in eng], kind="green", unit="rate", label="Regions per second, one core"),
                         "<strong>Regions per second</strong> into a 200-bin matrix from one bigWig, one core "
                         "(higher is better; log scale)."))
    sc = rows_where(d, part="scaling")
    if sc:
        names = []
        for r in sc:
            if r["engine"] not in names:
                names.append(r["engine"])
        nice = {"pyBigWig values() + numpy binning": "pyBigWig values()"}
        series = [(nice.get(n, short(n)), [(r["n_loci"], r["rate"]) for r in sc if r["engine"] == n],
                   is_gb(n)) for n in names]
        md.append(figure(linechart(series, kind="green", xlab="regions", label="Throughput vs number of regions"),
                         "<strong>Throughput vs number of regions</strong> (regions/s, log–log). The native path speeds "
                         "up with batch size as fixed costs amortise; per-base readers stay flat."))
    par = rows_where(d, part="parallel")
    if par:
        pr = [(f"{r['engine']} · {r['workers']} worker{'s' if r['workers'] > 1 else ''}", r["seconds"],
               is_gb(r["engine"]), f"{r['n_tracks']} tracks × {r['n_loci']:,} regions") for r in par]
        p1 = next((r for r in par if is_gb(r["engine"]) and r["workers"] == 1), None)
        pm = max((r for r in par if is_gb(r["engine"])), key=lambda r: r["workers"], default=None)
        if p1 and pm:
            md.append(f"Many tracks scale with processes: 16 bigWigs × 5,000 regions take {ftime(p1['seconds'])} "
                      f"sequentially and {ftime(pm['seconds'])} with `workers={pm['workers']}`. Threads do not help "
                      f"(pybigtools serialises Python threads), which is why `signal()` uses processes.\n")
        md.append(figure(dotplot(pr, kind="green", label="16 tracks, parallel"),
                         "<strong>16 bigWigs × 5,000 regions</strong>: worker processes vs threads vs deepTools "
                         "<code>-p</code> (wall time; log scale)."))


def sec_atlas(md, tl):
    d = load("atlas")
    if not d or any("bin_size" in r for r in d["rows"]):     # the 1-kb bin index of 2.0 is gone: nothing to show
        return
    heading(md, d, "Atlas", ".sec-navy #atlas")
    q = rows_where(d, part="query")
    if q:
        nt = max(r["n_tracks"] for r in q)
        sel = [r for r in q if r["n_tracks"] == nt]
        s = next((r for r in sel if r["engine"].startswith("Atlas.giggle")), None)
        loop = next((r for r in sel if "overlap_any loop" in r["engine"]), None)
        if s:
            tl.append(("Enrichment vs " + f"{nt} peak files", ftime(s["seconds"]),
                       "per 20k-peak query including Fisher tests" +
                       (f": {fx(loop['seconds'] / s['seconds'])} faster than looping over the tracks" if loop else ""),
                       "navy"))
            md.append(f"Testing a 20,000-peak query against {nt} peak files is one count over the layered "
                      f"interval index plus a vectorised Fisher test: **{ftime(s['seconds'])}** per query, "
                      f"including building the result table"
                      + (f", {fx(loop['seconds'] / s['seconds'])} faster than a per-track loop over one "
                         f"`Loci` per track" if loop else "") + ".\n")
        md.append(figure(dotplot([(short(r["engine"]), r["seconds"], is_gb(r["engine"]), f"{nt} tracks") for r in sel],
                                 kind="navy", label=f"Query against {nt} tracks"),
                         f"<strong>One query against {nt} peak files</strong> (wall time; log scale)."
                         + ("" if any("GIGGLE" in r["engine"] for r in sel) else
                            " GIGGLE was not run (it is built from source; set <code>GIGGLE=</code> to include it).")))
    b = rows_where(d, part="build")
    if b:
        md.append('<details class="gb-table"><summary>Index build, load, enrich</summary><table><thead><tr>'
                  '<th>step</th><th>workers</th><th>time</th><th>index size</th></tr></thead><tbody>'
                  + "".join(f"<tr><td>build</td><td>{r['workers']}</td>"
                            f"<td>{ftime(r['seconds'])}</td><td>{r.get('index_bytes', 0) / 1e6:.0f} MB</td></tr>"
                            for r in b)
                  + "".join(f"<tr><td>load ({escape(str(r.get('kind', '')))})</td><td></td>"
                            f"<td>{ftime(r['seconds'])}</td><td></td></tr>" for r in rows_where(d, part="load"))
                  + "".join(f"<tr><td>enrich ({r['n_iter']} shuffles)</td><td></td>"
                            f"<td>{ftime(r['per_iter'])} per shuffle</td><td></td></tr>"
                            for r in rows_where(d, part="enrich"))
                  + "</tbody></table></details>\n")


def agree_sentence(eng):
    """Which engines return exactly the reference hit count, and by how much the others differ."""
    ref = next((r["ref_hits"] for r in eng if r.get("ref_hits")), None)
    if ref is None:
        return ""
    def short(e):
        for k, v in (("FIMO", "FIMO"), ("MOODS", "MOODS"), ("Biopython", "Biopython"), ("numpy", "numpy"),
                     ("re-striped", "lightmotif per window")):
            if k in e:
                return v
        return e
    same = [short(r["engine"]) for r in eng if r.get("total_hits") == ref and not is_gb(r["engine"])]
    diff = [(short(r["engine"]), r["total_hits"]) for r in eng
            if r.get("total_hits") is not None and r["total_hits"] != ref]
    out = f"The {ref:,} hits are identical to those of {', '.join(same[:-1])} and {same[-1]}"
    if diff:
        out += "; " + "; ".join(f"{n} reports {h:,}" for n, h in diff)
    return out + "."


def moods_vs_gb(lib):
    """Sentence comparing genomeblocks and MOODS at each window count."""
    parts = []
    for n in sorted({r["n_seqs"] for r in lib}):
        g = next((r["seconds"] for r in lib if r["n_seqs"] == n and is_gb(r["engine"])), None)
        m = next((r["seconds"] for r in lib if r["n_seqs"] == n and "MOODS" in r["engine"]
                  and not is_gb(r["engine"])), None)
        if g and m:
            faster = "genomeblocks" if g < m else "MOODS"
            parts.append(f"{faster} is {fx(max(g, m) / min(g, m))} faster at {n:,} windows")
    return ("Against MOODS: " + ", ".join(parts) + ".") if parts else ""


def sec_motifs(md, tl):
    d = load("motifs")
    if not d:
        return
    heading(md, d, "Motifs", ".sec-navy #motifs")
    eng = rows_where(d, part="engines")
    if eng:
        gb = next((r for r in eng if is_gb(r["engine"])), None)
        fimo = next((r for r in eng if "FIMO" in r["engine"]), None)
        bio = next((r for r in eng if "Biopython" in r["engine"]), None)
        if gb and fimo:
            tl.append(("Motif scanning", fx(fimo["seconds"] / gb["seconds"]),
                       "faster than MEME FIMO" + (f", {fx(bio['seconds'] / gb['seconds'])} faster than Biopython"
                                                  if bio else ""), "navy"))
            md.append(f"Counting hits of {gb['n_motifs']} JASPAR motifs in {gb['n_seqs']:,} windows of 500 bp: "
                      f"**{ftime(gb['seconds'])}** with genomeblocks, "
                      f"{fx(fimo['seconds'] / gb['seconds'])} faster than FIMO. "
                      + agree_sentence(eng) + "\n")
        md.append(figure(dotplot([(short(r["engine"]), r["seconds"], is_gb(r["engine"]), f"{r['n_seqs']:,} windows × "
                                  f"{r['n_motifs']} motifs") for r in eng], kind="navy", label="Motif scanning engines"),
                         "<strong>Motif scanning engines</strong> on identical PSSMs and windows (wall time; log scale)."))
    lib = rows_where(d, part="library")
    if lib:
        md.append(figure(dotplot([(f"{short(r['engine'])} · {fnum(r['n_seqs'])} windows", r["seconds"],
                                   is_gb(r["engine"]), f"{r['n_seqs']:,} windows × {r['n_motifs']} motifs")
                                  for r in lib], kind="navy", label="Whole library"),
                         f"<strong>The whole JASPAR library</strong> ({lib[0]['n_motifs']:,} motifs) on one core "
                         f"(wall time; log scale). " + moods_vs_gb(lib) + " FIMO was timed at 1,000 windows only."))
    w = rows_where(d, part="workers")
    if w:
        md.append('<details class="gb-table"><summary>Worker processes</summary><table><thead><tr><th>workers</th>'
                  '<th>time</th><th>speed-up</th></tr></thead><tbody>'
                  + "".join(f"<tr><td>{r['workers']}</td><td>{ftime(r['seconds'])}</td>"
                            f"<td>{fx(w[0]['seconds'] / r['seconds'])}</td></tr>" for r in w)
                  + "</tbody></table></details>\n")


def sec_pairs(md, tl):
    d = load("pairs")
    if not d:
        return
    heading(md, d, "Hi-C pairs", ".sec-purple #pairs")
    rows = d["rows"]
    cp = next((r for r in rows if r["engine"].startswith("genomeblocks count_pairs (50")), None)
    cl = next((r for r in rows if r["engine"].startswith("cooler")), None)
    if cp and cl:
        tl.append(("Hi-C pair counting", f"{fnum(cp['rate'])}/s",
                   f"read pairs into 50 kb windows: {fx(cp['rate'] / cl['rate'])} the rate of cooler cload", "purple"))
        md.append(f"Streaming {fnum(cp['n_pairs'])} read pairs into 50 kb windows × partner chromosome runs at "
                  f"**{fnum(cp['rate'])} pairs/s**, close to the speed of just parsing the file, and "
                  f"{fx(cp['rate'] / cl['rate'])} the rate of `cooler cload`.\n")
    md.append(figure(dotplot([(short(r["engine"]), r["rate"], is_gb(r["engine"]), f"{r['n_pairs']:,} pairs") for r in rows],
                             kind="purple", unit="rate", label="Pairs per second"),
                     "<strong>Read pairs per second</strong> (higher is better; log scale). The naive loop was timed on "
                     "the first 200k pairs."))


def sec_genes(md, tl):
    d = load("genes")
    if not d:
        return
    heading(md, d, "Genes", ".sec-navy #genes")
    m = d.get("meta", {})
    md.append(f"A GENCODE-shaped GTF with {m.get('genes', 0):,} genes, {m.get('transcripts', 0):,} transcripts and "
              f"{m.get('gtf_lines', 0):,} lines.\n")
    rows = [(f"{r['step']}" + (f" · {r['n']:,}" if "annotations" in r["step"] or "nearest" in r["step"] else ""),
             r["seconds"], True, "") for r in d["rows"]]
    md.append(figure(dotplot(rows, kind="navy", label="Gene-model steps"),
                     "<strong>Gene-model steps</strong> (wall time; log scale). Labelling uses the cached annotation "
                     "index; the counts are CREs labelled."))


def _fdiff(x):
    if x is None:
        return "—"
    if x == 0:
        return "identical"
    return f"{x:.1e}".replace("e-0", "e-").replace("e+0", "e+")


def sec_expression(md, tl):
    d = load("expression")
    if not d:
        return
    heading(md, d, "Expression", ".sec-navy #expression")
    rows = [r for r in d["rows"] if r.get("step") != "skipped"]
    sizes = []
    for r in rows:
        k = (r["n_genes"], r["n_transcripts"], r["n_samples"])
        if k not in sizes:
            sizes.append(k)
    sizes.sort(key=lambda k: k[1] * k[2])
    rv = d.get("meta", {}).get("r_versions", {})
    rtxt = ", ".join(f"{k} {v}" for k, v in rv.items() if k != "R" and v)
    size_txt = ", ".join(f"{g:,} genes / {t:,} transcripts × {m} samples" for g, t, m in sizes)
    md.append(f"salmon-style `quant.sf` files over GENCODE-shaped GTFs at three sizes ({size_txt}), read and "
              "summarised to genes as tximport does; the summed gene counts normalised as "
              "edgeR and DESeq2 do. Every genomeblocks number is checked against R"
              + (f" ({escape(rtxt)})" if rtxt else "") + "; the last table gives the largest absolute difference "
              "over every entry of each matrix, at every size. Wall time, log scales, genomeblocks in colour.\n")
    big = sizes[-1]
    key = lambda r: (r["n_genes"], r["n_transcripts"], r["n_samples"])        # noqa: E731
    col = lambda k: f"{k[0] // 1000}k × {k[2]}"                                # noqa: E731

    def series_for(part, step=None, x="tx", rename=None):
        out = []
        for r in rows:
            if r["part"] != part or (step and r["step"] != step):
                continue
            name = (rename or {}).get(r["engine"], r["engine"])
            if step is None and part == "to_genes":
                name = f"{r['step']} · {name}"
            k = key(r)
            xv = k[1] * k[2] if x == "tx" else k[0] * k[2]
            for s in out:
                if s[0] == name:
                    s[1].append((xv, r["seconds"]))
                    break
            else:
                out.append([name, [(xv, r["seconds"])], is_gb(r["engine"])])
        return [tuple(s) for s in out if len(s[1]) > 1]

    # read quant.sf: three engines, three sizes
    ser = series_for("read", "read quant.sf files")
    if ser:
        md.append(figure(linechart(ser, kind="green", xlab="transcripts × samples", ylab="s",
                                   label="expression: read quant.sf files", yfmt=ftime, ytick=ftick),
                         "<strong>Reading the quant.sf files</strong> — genomeblocks and tximport's readr "
                         "path, which give the same numbers. x: transcript rows × samples in the run."))
    # transcripts -> genes: the default mode and the end-to-end call, genomeblocks vs R
    rn = {"genomeblocks": "genomeblocks", "R tximport::summarizeToGene": "R summarizeToGene", "R tximport": "R tximport"}
    ser = [s for s in series_for("to_genes", x="tx", rename=rn)
           if s[0].startswith("to_genes (length_scaled_tpm)") or s[0].startswith("read + align + to_genes")]
    ser = [(n.replace("to_genes (length_scaled_tpm)", "to_genes").replace("read + align + to_genes (length_scaled_tpm)",
                                                                           "end to end"), p, g)
           for n, p, g in ser]
    if ser:
        md.append(figure(linechart(ser, kind="navy", xlab="transcripts × samples", ylab="s",
                                   label="expression: transcripts to genes", yfmt=ftime, ytick=ftick),
                         "<strong>Transcripts → genes</strong> (<code>length_scaled_tpm</code>, the default): the "
                         "summarising step alone against <code>summarizeToGene</code>, and end to end — files to a "
                         "gene table — against <code>tximport()</code>."))
    # normalisation: one table, steps x sizes, genomeblocks / R
    norm_steps = []
    for r in rows:
        if r["part"] == "normalise" and r["step"] not in norm_steps:
            norm_steps.append(r["step"])
    if norm_steps:
        md.append("| normalise | " + " | ".join(col(k) for k in sizes) + " |")
        md.append("|---|" + "---|" * len(sizes))
        for st in norm_steps:
            cells = []
            for k in sizes:
                g = next((r for r in rows if r["part"] == "normalise" and r["step"] == st and key(r) == k
                          and is_gb(r["engine"])), None)
                R = next((r for r in rows if r["part"] == "normalise" and r["step"] == st and key(r) == k
                          and r["engine"].startswith("R ")), None)
                cells.append((f"**{ftime(g['seconds'])}**" if g else "—") + " / " + (ftime(R["seconds"]) if R else "—"))
            rname = next((r["engine"][2:] for r in rows if r["part"] == "normalise" and r["step"] == st
                          and r["engine"].startswith("R ")), "R")
            md.append(f"| `{st}` vs {escape(rname)} | " + " | ".join(cells) + " |")
        md.append("\n**Normalisation**: genomeblocks (bold) / R, wall time per call on the summed gene counts; "
                  "columns are genes × samples. `log_cpm` takes TMM factors computed once, as R's `cpm()` takes them "
                  "from the DGEList.\n")
    # featureCounts read: four engines
    ser = series_for("featurecounts", "read featureCounts matrix", x="genes")
    if ser:
        md.append(figure(linechart(ser, kind="green", xlab="genes × samples", ylab="s",
                                   label="expression: read a featureCounts matrix", yfmt=ftime, ytick=ftick),
                         "<strong>Reading a featureCounts matrix</strong> — genomeblocks against R's "
                         "<code>read.delim</code> and <code>data.table::fread</code>."))
    # exactness: steps x sizes
    ex_steps = []
    order = {"read": 0, "to_genes": 1, "normalise": 2}
    for r in sorted(rows, key=lambda r: order.get(r["part"], 9)):
        if r["engine"].startswith("R ") and (r.get("max_abs_diff") is not None or "disagreements" in r):
            kk = (r["step"], r["engine"])
            if kk not in ex_steps:
                ex_steps.append(kk)
    if ex_steps:
        md.append("| genomeblocks vs R, max \\|Δ\\| | " + " | ".join(col(k) for k in sizes) + " |")
        md.append("|---|" + "---|" * len(sizes))
        for st, eng in ex_steps:
            cells = []
            for k in sizes:
                r = next((r for r in rows if r["step"] == st and r["engine"] == eng and key(r) == k), None)
                if r is None:
                    cells.append("—")
                elif "disagreements" in r and r.get("max_abs_diff") is None:
                    cells.append("identical" if r["disagreements"] == 0 else f"{r['disagreements']} differ")
                else:
                    cells.append(_fdiff(r.get("max_abs_diff")))
            md.append(f"| `{st}` vs {escape(eng[2:])} | " + " | ".join(cells) + " |")
        md.append("\n**Exactness**: the largest absolute difference between the genomeblocks and R matrices "
                  "(counts are of order 10³, factors of order 1; `identical` = every entry equal).\n")
    n_genes, n_tx, n_samples = big
    gbt = pick(d, part="to_genes", step="to_genes (length_scaled_tpm)", engine="genomeblocks", n_samples=n_samples)
    rt = pick(d, part="to_genes", step="to_genes (length_scaled_tpm)", engine="R tximport::summarizeToGene",
              n_samples=n_samples)
    if gbt and rt:
        tl.append(("to_genes vs tximport", f"max |Δ| {_fdiff(rt.get('max_abs_diff'))}",
                   f"same gene counts as summarizeToGene at {n_tx:,} transcripts × {n_samples} samples; "
                   f"{ftime(gbt['seconds'])} against {ftime(rt['seconds'])} in R", "navy"))
    gbr = next((r for r in rows_where(d, part="read", n_samples=n_samples) if is_gb(r["engine"])), None)
    rr = pick(d, part="read", engine="R tximport (txOut)", n_samples=n_samples)
    if gbr and rr:
        tl.append(("Reading quant.sf", fx(rr["seconds"] / gbr["seconds"]),
                   f"faster than tximport's readr path for {n_samples} files, same numbers", "green"))
    gbm = pick(d, part="normalise", step="tmm", engine="genomeblocks", n_samples=n_samples)
    rm = pick(d, part="normalise", step="tmm", engine="R edgeR calcNormFactors", n_samples=n_samples)
    if gbm and rm:
        tl.append(("TMM factors", f"max |Δ| {_fdiff(rm.get('max_abs_diff'))}",
                   f"against edgeR at {n_genes:,} genes × {n_samples} samples", "navy"))
    skipped_ = [r for r in d["rows"] if r.get("step") == "skipped"]
    if skipped_:
        md.append("Skipped (no R with the package on the benchmark machine): "
                  + ", ".join(sorted({r["engine"] for r in skipped_})) + ".\n")


def sec_architecture(md, tl):
    d = load("architecture")
    if not d:
        return
    heading(md, d, "Architecture", ".sec-purple #architecture")
    rows = [(short(r["step"]) + (f" · {r['engine']}" if r.get("engine") else ""), r["seconds"], True, "")
            for r in d["rows"]]
    mk = next((r for r in d["rows"] if r["step"].startswith("make")), None)
    if mk:
        md.append(f"The pipeline on 100k CREs and 50k loops ({mk.get('n_edges', 0):,} edges), step by step, then "
                  f"the graph algorithms on graph-tool and the parquet round trip:\n")
    md.append(figure(dotplot(rows, kind="purple", label="Architecture steps"),
                     "<strong>Architecture pipeline steps</strong> (wall time; log scale)."))


def sec_shortrange(md, tl):
    d = load("shortrange")
    if not d:
        return
    heading(md, d, "HiChIP short-range track", ".sec-purple #shortrange")
    tot = {r["impl"]: r for r in rows_where(d, part="total")}
    if len(tot) == 2:
        sh = next(v for k, v in tot.items() if k != "genomeblocks")
        gb = tot.get("genomeblocks")
        if gb:
            md.append(f"From allValidPairs to a coverage bigWig: **{ftime(gb['seconds'])}** and "
                      f"{gb['peak_mb'] / 1e3:.1f} GB peak memory with `genomeblocks.hichip`, against "
                      f"{ftime(sh['seconds'])} and {sh['peak_mb'] / 1e3:.1f} GB for the `awk | sort | bedtools` recipe, "
                      f"with the same ends and a byte-identical bedGraph.\n")
    st = rows_where(d, part="steps")
    if st:
        md.append('<details class="gb-table"><summary>Steps</summary><table><thead><tr><th>implementation</th>'
                  '<th>step</th><th>time</th><th>peak memory</th></tr></thead><tbody>'
                  + "".join(f"<tr><td>{escape(r['impl'])}</td><td>{escape(r['step'])}</td><td>{ftime(r['seconds'])}</td>"
                            + (f"<td>{r['peak_mb']:,.0f} MB</td></tr>" if r.get('peak_mb') else '<td>–</td></tr>')
                            for r in st)
                  + "</tbody></table></details>\n")


def _agrees(r):
    """'identical' when gb and FitHiChIP have the same loops and merged loops (and tested pairs, when known)."""
    same = (r.get("loops_ref") == r.get("loops_gb") == r.get("loops_shared")
            and r.get("merged_ref") == r.get("merged_gb") == r.get("merged_shared"))
    if "tested_ref" in r:
        same = same and r["tested_ref"] == r["tested_gb"] == r["tested_shared"] and r.get("counts_equal", False)
    return same


def _igv_text(r):
    """How FitHiChIP's two IGV files compare with genomeblocks'."""
    if r["igv_identical"] and r["merged_igv_identical"]:
        return "byte-identical"
    n = r.get("igv_lines_differing", 0) + r.get("merged_igv_lines_differing", 0)
    tot = r.get("igv_lines", 0) + r.get("merged_igv_lines", 0)
    return (f"identical but for {n:,} of {tot:,} lines (last digit of −log10 q)" if tot else "differ")


def sec_loops(md, tl):
    d = load("loops")
    if not d:
        return
    heading(md, d, "HiChIP loops (FitHiChIP)", ".sec-purple #loops")
    md.append("`genomeblocks.fithichip` fits FitHiChIP's peak-to-all model (equal-occupancy distance spline, "
              "coverage-bias regression, binomial test, BH, merging of adjacent loops) on the pixels of a cooler, "
              "and is compared with FitHiChIP 11.0 run on the same cooler and peaks.\n")
    gb = pick(d, part="synthetic", impl="genomeblocks")
    fh = pick(d, part="synthetic", impl="FitHiChIP")
    ag = pick(d, part="synthetic", impl="agreement")
    if gb and fh and ag:
        md.append(f"On the synthetic HiChIP cooler: **{ftime(gb['seconds'])}** and {gb['peak_mb'] / 1e3:.1f} GB "
                  f"against {ftime(fh['seconds'])} for FitHiChIP; {ag['tested_gb']:,} tested pairs, "
                  f"{ag['loops_gb']:,} loops and {ag['merged_gb']:,} merged loops, "
                  f"{'the same as' if _agrees(ag) else 'differing from'} FitHiChIP's; IGV files {_igv_text(ag)}"
                  + (f"; P and q within {max(ag['max_rel_P'], ag['max_rel_Q']):.0e} (relative)" if "max_rel_P" in ag
                     else "") + ".\n")
        tl.append(("HiChIP loops vs FitHiChIP", fx(fh["seconds"] / gb["seconds"]),
                   f"synthetic cooler: {ftime(gb['seconds'])} vs {ftime(fh['seconds'])}"
                   + (", same loops" if _agrees(ag) else ""), "purple"))
    elif gb:
        md.append(f"On the synthetic HiChIP cooler: **{ftime(gb['seconds'])}** (FitHiChIP not run).\n")
    real = rows_where(d, part="real")
    if real:
        md.append('<details class="gb-table" open><summary>HiChIP samples</summary><table><thead><tr>'
                  "<th>sample</th><th>tested pairs</th><th>loops</th><th>merged</th><th>FitHiChIP</th>"
                  "<th>genomeblocks</th><th>speed-up</th><th>same result</th><th>IGV files</th><th>FitHiChIP run</th>"
                  "</tr></thead><tbody>"
                  + "".join(f"<tr><td>{escape(r['sample'])}</td><td>{r['tested_gb']:,}</td><td>{r['loops_gb']:,}</td>"
                            f"<td>{r['merged_gb']:,}</td><td>{ftime(r['fithichip_seconds'])}</td>"
                            f"<td>{ftime(r['seconds'])}</td><td>{fx(r['fithichip_seconds'] / r['seconds'])}</td>"
                            f"<td>{'yes' if _agrees(r) else 'no'}"
                            + (f" (P, q within {max(r['max_rel_P'], r['max_rel_Q']):.0e})" if "max_rel_P" in r else "")
                            + f"</td><td>{_igv_text(r)}</td><td>{escape(r.get('note', ''))}</td></tr>" for r in real)
                  + "</tbody></table></details>\n")
        md.append("FitHiChIP times are the wall times of the original runs (nf-core / Nextflow traces, one core); "
                  "the loop sets are compared with those runs' output files. Where FitHiChIP kept its table of "
                  "tested pairs, P and q are compared pair by pair.\n")


def _maps_agrees(r):
    """Same tested bin pairs, counts and reported loops as MAPS."""
    return (r.get("tested_ref") == r.get("tested_gb") == r.get("tested_shared") and r.get("counts_equal", False)
            and r.get("loops_ref") == r.get("loops_gb") == r.get("loops_shared"))


def sec_maps(md, tl):
    d = load("maps")
    if not d:
        return
    heading(md, d, "HiChIP loops (MAPS)", ".sec-purple #maps")
    md.append("`genomeblocks.maps` reproduces MAPS (feather's short / long split, AND / XOR bin pairs, "
              "zero-truncated Poisson regression per chromosome as VGAM fits it, two-pass refit, BH, 15 kb "
              "clusters) from a pairs file, and is compared with MAPS run on the same pairs and peaks.\n")
    gb = pick(d, part="synthetic", impl="genomeblocks")
    mp = pick(d, part="synthetic", impl="MAPS")
    sp = pick(d, part="synthetic", impl="split (feather files for MAPS)")
    ag = pick(d, part="synthetic", impl="agreement")
    if gb and mp and ag:
        md.append(f"On the synthetic HiChIP pairs: **{ftime(gb['seconds'])}** and {gb['peak_mb'] / 1e3:.1f} GB "
                  f"against {ftime(mp['seconds'])} for MAPS"
                  + (f" (after {ftime(sp['seconds'])} writing its per-chromosome input files)" if sp else "")
                  + f"; {ag['tested_gb']:,} tested bin pairs and {ag['loops_gb']:,} reported loops, "
                  f"{'the same as' if _maps_agrees(ag) else 'differing from'} MAPS's; expected within "
                  f"{ag['max_rel_expected']:.0e}, P and fdr within {max(ag['max_rel_P'], ag['max_rel_fdr']):.0e} "
                  "(relative).\n")
        tl.append(("HiChIP loops vs MAPS", fx(mp["seconds"] / gb["seconds"]),
                   f"synthetic pairs: {ftime(gb['seconds'])} vs {ftime(mp['seconds'])}"
                   + (", same loops" if _maps_agrees(ag) else ""), "purple"))
    elif gb:
        md.append(f"On the synthetic HiChIP pairs: **{ftime(gb['seconds'])}** (MAPS not run).\n")
    real = rows_where(d, part="real")
    if real:
        md.append('<details class="gb-table" open><summary>HiChIP samples</summary><table><thead><tr>'
                  "<th>sample</th><th>tested bin pairs</th><th>loops</th><th>MAPS</th><th>genomeblocks</th>"
                  "<th>speed-up</th><th>same result</th><th>MAPS run</th></tr></thead><tbody>"
                  + "".join(f"<tr><td>{escape(r['sample'])}</td><td>{r['tested_gb']:,}</td><td>{r['loops_gb']:,}</td>"
                            f"<td>{ftime(r['maps_seconds'])}</td><td>{ftime(r['seconds'])}</td>"
                            f"<td>{fx(r['maps_seconds'] / r['seconds'])}</td>"
                            f"<td>{'yes' if _maps_agrees(r) else 'no'} (P, fdr within "
                            f"{max(r['max_rel_P'], r['max_rel_fdr']):.0e})</td>"
                            f"<td>{escape(r.get('note', ''))}</td></tr>" for r in real)
                  + "</tbody></table></details>\n")
        md.append("MAPS times are MAPS.py + regression + formatting on the per-chromosome files feather would "
                  "write from the same pairs; genomeblocks' include reading the pairs file.\n")


def _hiccups_files(r):
    """'byte-identical' / counts of Juicer's output files reproduced exactly by genomeblocks."""
    keys = [k[:-len("_identical")] for k in r if k.endswith("_identical")]
    same = [k for k in keys if r[f"{k}_identical"] or r.get(f"{k}_identical_as_sets")]
    if len(same) == len(keys):
        return "all byte-identical"
    cols = {c for k in keys for c in (r.get(f"{k}_columns_differing") or [])}
    if cols and all(c.startswith("fdr") for c in cols):
        return f"same rows; only {', '.join(sorted(cols))} differ"
    return f"{len(same)} of {len(keys)} identical"


def sec_hiccups(md, tl):
    d = load("hiccups")
    if not d:
        return
    heading(md, d, "Hi-C loops (HiCCUPS)", ".sec-purple #hiccups")
    md.append("`genomeblocks.hiccups` reproduces Juicer's HiCCUPS (`juicer_tools 2.13.06 hiccups --cpu`, the ENCODE "
              "pipeline's version) on an .mcool: expected by distance, the four local backgrounds, lambda-chunk "
              "Poisson FDR thresholds, clustering and the 5 / 10 / 25 kb merge. Fed Juicer's SCALE vectors and "
              "expected, it is compared with Juicer file by file.\n")
    gbw = pick(d, part="synthetic", impl="genomeblocks (cooler weights)")
    gbj = pick(d, part="synthetic", impl="genomeblocks (Juicer's SCALE + expected)")
    jt = pick(d, part="synthetic", impl="juicer_tools 2.13.06 hiccups --cpu")
    ag = pick(d, part="synthetic", impl="agreement")
    if gbj and jt and ag:
        md.append(f"On the synthetic Hi-C map ({jt['threads']} threads / workers): **{ftime(gbj['seconds'])}** against "
                  f"{ftime(jt['seconds'])} for Juicer; {ag.get('merged_loops_gb', 0):,} merged loops, Juicer's "
                  f"output files {_hiccups_files(ag)}"
                  + (f"; with the cooler's own balancing weights {ftime(gbw['seconds'])}" if gbw else "") + ".\n")
        tl.append(("Hi-C loops vs HiCCUPS", fx(jt["seconds"] / gbj["seconds"]),
                   f"synthetic map: {ftime(gbj['seconds'])} vs {ftime(jt['seconds'])}, {_hiccups_files(ag)}",
                   "purple"))
    elif gbw:
        md.append(f"On the synthetic Hi-C map: **{ftime(gbw['seconds'])}** (Juicer not run).\n")
    real = rows_where(d, part="real")
    if real:
        md.append('<details class="gb-table" open><summary>Samples</summary><table><thead><tr>'
                  "<th>sample</th><th>merged loops</th><th>Juicer</th><th>genomeblocks</th><th>speed-up</th>"
                  "<th>output files</th><th>note</th></tr></thead><tbody>"
                  + "".join(f"<tr><td>{escape(r['sample'])}</td><td>{r.get('merged_loops_gb', 0):,}</td>"
                            f"<td>{ftime(r['juicer_seconds'])} ({r['juicer_threads']} threads)</td>"
                            f"<td>{ftime(r['seconds'])} ({r['threads']} workers)</td>"
                            f"<td>{fx(r['juicer_seconds'] / r['seconds'])}</td><td>{_hiccups_files(r)}</td>"
                            f"<td>{escape(r.get('note', ''))}</td></tr>" for r in real)
                  + "</tbody></table></details>\n")
        if any(r["juicer_threads"] > 1 for r in real):
            md.append("Juicer ran with several threads here. Its CPU path updates the shared FDR histograms without a "
                      "lock (`GPUOutputContainer.updateHistograms` is synchronized per tile), so the q-value columns "
                      "(`fdrBL/Donut/H/V`) of a multi-threaded run lose counts and change from run to run; every "
                      "other column, the pixel and loop sets and the thresholds match. genomeblocks reproduces the "
                      "single-thread run byte for byte (synthetic map).\n")


def _mustache_same(r):
    """True when genomeblocks and Mustache call the same loops."""
    return r.get("loops_ref") == r.get("loops_gb") == r.get("loops_shared")


def sec_mustache(md, tl):
    d = load("mustache")
    if not d:
        return
    heading(md, d, "Hi-C / HiChIP loops (Mustache)", ".sec-purple #mustache")
    md.append("`genomeblocks` runs Mustache's multi-scale loop caller (diagonal-wise local z-scores, "
              "difference-of-Gaussian scale space in overlapping blocks, exponential P, BH, sparsity and "
              "diagonal-enrichment filters) on the pixels of a balanced cooler, and is compared with Mustache "
              "1.3.3 on the same cooler, both with 4 cores.\n")
    gb = pick(d, part="synthetic", impl="genomeblocks")
    mu = pick(d, part="synthetic", impl="Mustache")
    ag = pick(d, part="synthetic", impl="agreement")
    if gb and mu and ag:
        md.append(f"On a synthetic 5 kb cooler (chr21 + chr22, {ag['planted']:,} planted loops): "
                  f"**{ftime(gb['seconds'])}** and {gb['peak_mb'] / 1e3:.1f} GB against {ftime(mu['seconds'])} "
                  f"for Mustache; {ag['loops_gb']:,} loops, "
                  f"{'the same as' if _mustache_same(ag) else 'differing from'} Mustache's, FDR within "
                  f"{ag['max_rel_FDR']:.0e} (relative; {ag['FDR_identical']:,} identical to the bit).\n")
        tl.append(("Hi-C loops vs Mustache", fx(mu["seconds"] / gb["seconds"]),
                   f"synthetic cooler: {ftime(gb['seconds'])} vs {ftime(mu['seconds'])}"
                   + (", same loops" if _mustache_same(ag) else ""), "purple"))
    elif gb:
        md.append(f"On the synthetic cooler: **{ftime(gb['seconds'])}** (Mustache not run).\n")
    real = rows_where(d, part="real")
    if real:
        md.append('<details class="gb-table" open><summary>HiChIP samples</summary><table><thead><tr>'
                  "<th>sample</th><th>loops</th><th>Mustache</th><th>genomeblocks</th><th>speed-up</th>"
                  "<th>same loops</th><th>FDR (max rel. diff.)</th><th>Mustache run</th></tr></thead><tbody>"
                  + "".join(f"<tr><td>{escape(r['sample'])}</td><td>{r['loops_gb']:,}</td>"
                            f"<td>{ftime(r['mustache_seconds'])}</td><td>{ftime(r['seconds'])}</td>"
                            f"<td>{fx(r['mustache_seconds'] / r['seconds'])}</td>"
                            f"<td>{'yes' if _mustache_same(r) else 'no'}</td><td>{r['max_rel_FDR']:.0e}</td>"
                            f"<td>{escape(r.get('note', ''))}</td></tr>" for r in real)
                  + "</tbody></table></details>\n")
        md.append("Mustache times are the wall times of `mustache -p 4` on the same balanced coolers; the loop "
                  "sets and FDRs are compared with those runs' output files.\n")


def sec_import(md, tl):
    d = load("import")
    if not d:
        return
    heading(md, d, "Import cost", ".sec-navy #import")
    base = next((r["seconds"] for r in d["rows"] if r["stmt"] == "python -c pass"), 0)
    rows = [(r["stmt"], r["seconds"], True, "") for r in d["rows"]
            if r["stmt"] != "python -c pass" and not r["stmt"].startswith("breakdown")]
    loci = next((r["seconds"] for r in d["rows"] if r["stmt"].startswith("+ Loci")), None)
    if loci:
        md.append(f"`import genomeblocks` is lazy, and `from genomeblocks import Loci` costs **{ftime(loci)}** on top "
                  f"of starting Python ({ftime(base)}): matplotlib, pandas, scipy and graph-tool load only when a "
                  f"function needs them.\n")
    md.append(figure(dotplot(rows, kind="navy", label="Import cost"),
                     "<strong>Import cost</strong> above <code>python -c pass</code>, fresh process each "
                     "(cumulative statements; log scale)."))


def _v3_rows():
    """(block, operation, data, time, script) rows of the version 3 measurements, from the results
    files of the version 3 scripts."""
    out = []
    d = load("intervals")
    if d:
        for case in ("1M x 1M benchmark peaks", "1M x 1M rows of 1 kb - 2.4 Mb", "10M x 10M short peaks"):
            r = pick(d, part="pairs", case=case)
            if r:
                out.append(("interval kernels", "overlap pairs", f"{case.replace(' x ', ' × ')}: {r['pairs']:,} pairs",
                            f"{ftime(r['seconds'])} (forms kept: {ftime(r['kept'])})", "bench_intervals.py"))
        for r in rows_where(d, part="windows"):
            out.append(("interval kernels", "one window lookup", r["case"].replace("window ", "") + " (median)",
                        ftime(r["median_us"] * 1e-6), "bench_intervals.py"))
    d = load("loci_api")
    if d:
        r = pick(d, part="build", case="Loci(...) in genome order")
        if r:
            out.append(("Loci", "constructor, rows in genome order", f"{r['rows']:,} rows", ftime(r["seconds"]),
                        "bench_loci_api.py"))
        for case, method in (("peaksA x peaksB", "overlap_pairs"), ("peaksA x peaksB", "nearest"),
                             ("peaksA x fragments", "overlap_pairs")):
            r = pick(d, part="pairs", case=case, genomes="one Genome", method=method)
            if r:
                out.append(("Loci", method, f"{r['n']:,} × {r['m']:,} rows",
                            f"{ftime(r['seconds'])} (first call: {ftime(r['first_call'])})", "bench_loci_api.py"))
        r = pick(d, part="windows", case="5,000 bp window as a Locus")
        if r:
            out.append(("Loci", "overlap_rows, 5 kb window as a Locus", f"{r['rows']:,} rows",
                        f"{ftime(r['microseconds_per_query'] * 1e-6)} per query", "bench_loci_api.py"))
    d = load("atlas_index")
    if d:
        r = pick(d, part="build")
        if r:
            out.append(("Atlas", "index build from the columns", f"{r['tracks']} tracks, {r['intervals']:,} intervals",
                        ftime(r["seconds"]), "bench_atlas_index.py"))
        for case in ("Atlas.giggle", "pair counts (layer kernel)"):
            r = pick(d, part="query", case=case)
            if r:
                out.append(("Atlas", case, f"{r['rows']:,}-interval query, {r['pairs']:,} pairs",
                            ftime(r["seconds"]), "bench_atlas_index.py"))
    d = load("signal_cube")
    if d:
        for r in d["rows"]:
            out.append(("signal", f"signal(), {r['n_bins']} bins ({r['path']} path)",
                        f"{r['n_regions']:,} regions × {r['window_bp']:,} bp, one bigWig",
                        f"{ftime(r['seconds'])} ({ftime(r['us_per_region'] * 1e-6)} per region)", "bench_signal_cube.py"))
    d = load("genes_api")
    if d:
        m = d.get("meta", {})
        for r in d["rows"]:
            if r["step"] == "Genes.make":
                data = (f"{m.get('annotation', 'GTF')}: {r['genes']:,} genes, {r['transcripts']:,} transcripts, "
                        f"{r['links']:,} feature records")
            else:
                data = f"{r['n']:,} rows" if "n" in r else ""
            out.append(("Genes", r["step"], data, ftime(r["seconds"]), "bench_genes_api.py"))
    return out


def sec_v3(md, tl):
    rows = _v3_rows()
    if not rows:
        return
    md.append("## Version 3\n{: .sec-green #version-3 }\n")
    md.append("These numbers were measured on the version 3 code with the scripts named in the last column, "
              "on the machine above, in one process. The interval tables are the benchmark peaks, MboI "
              "fragments of hg38 and a GENCODE annotation; the times are medians of 3–5 runs after a warm-up.\n")
    md.append("| block | operation | data | time | script |")
    md.append("|---|---|---|---|---|")
    md.extend(f"| {b} | {escape(op)} | {escape(data)} | {t} | `{s}` |" for b, op, data, t, s in rows)
    md.append("")


def build():
    md, tl = [], []
    secs = [sec_loci, sec_signal, sec_atlas, sec_motifs, sec_pairs, sec_genes, sec_architecture,
            sec_expression, sec_shortrange, sec_loops, sec_maps, sec_mustache, sec_hiccups, sec_import]
    sec_v3(md, tl)
    versions = []
    for s in secs:
        n, SECTION_VERSION[0] = len(tl), None
        s(md, tl)
        if SECTION_VERSION[0] and SECTION_VERSION[0] not in versions:
            versions.append(SECTION_VERSION[0])
        tl[n:] = [(a, b, f"{c} (genomeblocks {SECTION_VERSION[0]})", k) for a, b, c, k in tl[n:]]
    env = next((load(n)["env"] for n in ("loci", "signal", "motifs") if load(n)), {})
    v = env.get("versions", {})
    gbv = v.get("genomeblocks", "")
    vtxt = ", ".join(f"{k} {val}" for k, val in v.items())
    versions.sort()
    others = ", ".join(versions[:-1]) + (" and " if len(versions) > 1 else "") + (versions[-1] if versions else "")
    head = f"""---
title: Benchmarks
layout: default
nav_order: 9
has_children: true
permalink: /benchmarks/
---

# Benchmarks
{{: .no_toc }}

How fast each building block is against the tools people would otherwise use.
Each section says which genomeblocks version it was measured with: the first
section holds the measurements made on version 3, the others were measured on
{others}. Every comparison first checks that the tools return the same
answer; timings are medians of 3–5 runs after a warm-up.
{{: .fs-5 .fw-300 }}

<p class="gb-env">{escape(env.get('cpu', ''))} · {env.get('cores', '?')} cores · {env.get('mem_gb', 0):.0f} GB RAM ·
Python {escape(env.get('python', ''))} · synthetic hg38-shaped data (seeded) · benchmarks ran one at a time and use at
most 8 worker processes</p>

{tiles(tl)}

{{: .note }}
> **How does genomeblocks compare with the field?** The [Landscape]({{{{ '/benchmarks/landscape/' | relative_url }}}}) page lists every tool that does each building block's job — bedtools, GenomicRanges, pyranges, deepTools, HOMER, ChIPseeker, MEME, GIGGLE, LOLA, cooler, DESeq2, edgeR and some two hundred and seventy more — and scores the ones that run here on accuracy, scalability, stability and usability.

1. TOC
{{:toc}}

"""
    tail = f"""
## Reproduce
{{: .sec-navy #reproduce }}

```bash
cd benchmarks
python make_data.py            # synthetic hg38-shaped data, ~1.5 GB
PY=python ./run_all.sh         # every bench, one at a time
python build_site.py           # this page: docs/benchmarks/index.md
```

External baselines are found on `PATH` (bedtools, deepTools `computeMatrix`,
cooler) or via `FIMO=`. The data are synthetic and seeded, laid out on real hg38
chromosome sizes; motifs are the JASPAR CORE vertebrate collection.

<p class="gb-env">Package versions of the genomeblocks {escape(gbv)} runs: {escape(vtxt)}</p>
"""
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(head + "\n".join(md) + tail)
    print(f"[site] {OUT}")


if __name__ == "__main__":
    build()

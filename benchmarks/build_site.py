#!/usr/bin/env python3
"""Build the Benchmarks page of the docs site from results/*.json.

    python benchmarks/build_site.py      # writes docs/benchmarks/index.md

Charts are inline SVG styled by the site's tokens (``.gbc`` rules in
docs/_sass/custom/custom.scss). Form: timings span orders of magnitude, so
engine comparisons are dot plots on a log axis, with genomeblocks in the
module's colour and every other engine in grey (emphasis, not a categorical
palette). Every chart has a native hover title per mark and a table twin.

The first section, "Compared with the original programs on real data", is built
from the real-data rows of loops / maps / mustache / hiccups.json, giggle.json
and expression.json (``sec_real``). Every section names the genomeblocks version
of the rows it shows: a row's own ``genomeblocks`` stamp, else the file's
(``row_version``, ``UNSTAMPED``).
"""
from __future__ import annotations

import json
import math
import re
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


# Rows that carry no version of their own. The four loop benches stamp each real row with the version
# it ran on (`genomeblocks`); their synthetic rows were written before that, were measured on 2.0.1 and
# were kept when the real rows were re-run on 3.0.0, while the file's env names the 3.0.0 run. When a
# synthetic part is run again, stamp its rows and drop its entry here.
UNSTAMPED = {"loops": "2.0.1", "maps": "2.0.1", "mustache": "2.0.1", "hiccups": "2.0.1"}


def row_version(d, r) -> str:
    """The genomeblocks version a row was measured with: its own stamp, else the file's."""
    v = r.get("genomeblocks")          # in expression.json this field names the call, not a version
    if isinstance(v, str) and re.fullmatch(r"\d+\.\d+\.\d+\S*", v):
        return v
    return UNSTAMPED.get(d.get("bench"), version(d))


def _vkey(v: str):
    return tuple(int(x) for x in re.findall(r"\d+", v))


def versions_of(d, rows) -> str:
    """'3.0.0', or '2.0.1 and 3.0.0' when the rows were measured with several versions."""
    vs = sorted({row_version(d, r) for r in rows}, key=_vkey)
    return " and ".join(vs) if vs else version(d)


SECTION_VERSION = [None]      # the genomeblocks version of the section being written (for its tiles)


def heading(md, d, title, attrs, rows=None):
    """The section heading and the line that says which genomeblocks version the numbers come from;
    `rows`: the rows the section shows (default: all of the file's)."""
    SECTION_VERSION[0] = versions_of(d, d["rows"] if rows is None else rows)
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
    rows = [r for r in d["rows"] if r.get("step") != "skipped" and r["part"] != "real"]
    heading(md, d, "Expression", ".sec-navy #expression", rows)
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
    _real_pointer(md, d, "comparisons on real count tables and transcript quantifications", "real-expression")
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
    heading(md, d, "HiChIP loops (FitHiChIP)", ".sec-purple #loops", rows_where(d, part="synthetic"))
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
    _real_pointer(md, d, "HiChIP samples", "real-fithichip")


def _maps_agrees(r):
    """Same tested bin pairs, counts and reported loops as MAPS."""
    return (r.get("tested_ref") == r.get("tested_gb") == r.get("tested_shared") and r.get("counts_equal", False)
            and r.get("loops_ref") == r.get("loops_gb") == r.get("loops_shared"))


def sec_maps(md, tl):
    d = load("maps")
    if not d:
        return
    heading(md, d, "HiChIP loops (MAPS)", ".sec-purple #maps", rows_where(d, part="synthetic"))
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
    _real_pointer(md, d, "HiChIP samples", "real-maps")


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
    heading(md, d, "Hi-C loops (HiCCUPS)", ".sec-purple #hiccups", rows_where(d, part="synthetic"))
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
    _real_pointer(md, d, "runs on a HiChIP sample", "real-hiccups")


def _mustache_same(r):
    """True when genomeblocks and Mustache call the same loops."""
    return r.get("loops_ref") == r.get("loops_gb") == r.get("loops_shared")


def sec_mustache(md, tl):
    d = load("mustache")
    if not d:
        return
    heading(md, d, "Hi-C / HiChIP loops (Mustache)", ".sec-purple #mustache", rows_where(d, part="synthetic"))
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
    _real_pointer(md, d, "HiChIP samples", "real-mustache")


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


# ── compared with the original programs on real data ─────────────────────────

# The first word of a HiChIP sample name in the loop records → (the cells in public terms, short form, the
# SRA runs the sample was re-processed from, a remark). Every sample is public H3K27ac HiChIP.
HICHIP_CELLS = {
    "K5K19": ("K5+/K19+ mammary progenitor cells", "mammary progenitors", ("SRR22486293", "SRR22486294"),
              "GEO GSE219164; a small test subset of these runs"),
    "CM": ("iPSC-derived cardiomyocytes", "cardiomyocytes", ("SRR13506162",), ""),
    "mESC": ("mouse ES cells", "mouse ES cells", ("SRR5831479", "SRR5831480", "SRR5831481", "SRR5831482"), ""),
    "GM12878": ("GM12878 lymphoblastoid cells", "GM12878", ("SRR5831489", "SRR5831490"), ""),
    "K562": ("K562 cells", "K562", ("SRR5831491", "SRR5831492", "SRR5831493"), ""),
}


def _esc(s):
    """Text for Markdown: &, < and > escaped, quotes kept, | escaped (it would start a table) and -- kept as
    two hyphens (kramdown would print a dash)."""
    return escape(s, quote=False).replace("|", "\\|").replace("--", "\\-\\-")


def _cells(sample, short=False):
    """The cells of a HiChIP sample; the long form names its SRA runs, linked."""
    k = sample.split()[0]
    if k not in HICHIP_CELLS:
        return _esc(k)
    full, brief, runs, remark = HICHIP_CELLS[k]
    if short:
        return _esc(brief)
    acc = ", ".join(f"[{r}](https://www.ncbi.nlm.nih.gov/sra/{r})" for r in runs)
    return f"{_esc(full)} ({_esc(k)}; SRA {acc}" + (f"; {_esc(remark)}" if remark else "") + ")"


def _res(sample):
    m = re.search(r"(\d+) kb", sample)
    return f"{m.group(1)} kb" if m else "–"


def _rel(x):
    if x is None:
        return "–"
    return "0" if x == 0 else f"{x:.1e}".replace("e-0", "e-").replace("e+0", "e+")


def _rho(x):
    """A Spearman correlation as '1' or '1 − 1.1e-15'."""
    if x is None:
        return "–"
    return "1" if x >= 1 else f"1 − {_rel(1 - x)}"


def _dur(s):
    """A wall time; 0 is a time below the timer's resolution (R's `system.time` counts milliseconds)."""
    if s == 0:
        return "< 1 ms"
    return f"{s / 3600:.1f} h" if s >= 7200 else ftime(s)


def _span(vals):
    vals = [v for v in vals if v is not None]
    lo, hi = _dur(min(vals)), _dur(max(vals))
    return lo if lo == hi else f"{lo} – {hi}"


def _trio(rows, a, b, c):
    """original / genomeblocks / shared, summed over the rows."""
    return " / ".join(f"{sum(r[k] for r in rows):,}" for k in (a, b, c))


def _mdtable(head, rows):
    out = ["| " + " | ".join(head) + " |", "|" + "---|" * len(head)]
    out += ["| " + " | ".join(str(c) for c in r) + " |" for r in rows]
    return "\n".join(out) + "\n"


def _subsection(body, title, anchor, intro, table, causes):
    body.append(f"### {title}\n{{: #{anchor} }}\n")
    body.append(intro + "\n")
    body.append(table)
    if causes:
        body.append("What differs, and why:\n")
        body.append("\n".join(f"- {c}" for c in causes) + "\n")


def _real_pointer(md, d, what, anchor):
    """The line of a benchmark section that sends its real samples to the real-data section."""
    real = rows_where(d, part="real")
    if real:
        md.append(f"The {what}, measured with genomeblocks {versions_of(d, real)}, are in "
                  f"[Compared with the original programs on real data](#{anchor}).\n")


def _real_fithichip(summary, body):
    d = load("loops")
    real = rows_where(d, part="real") if d else []
    if not real:
        return
    worst = lambda r: max(r["loops_max_rel_P"], r["loops_max_rel_Q"])        # noqa: E731
    summary.append(("[FitHiChIP](#real-fithichip)", "FitHiChIP 11.0 (nf-core/hic)",
                    f"H3K27ac HiChIP, {len(real)} samples: " + ", ".join(_cells(r["sample"], True) for r in real),
                    f"loops {_trio(real, 'loops_ref', 'loops_gb', 'loops_shared')}; merged loops "
                    f"{_trio(real, 'merged_ref', 'merged_gb', 'merged_shared')}",
                    f"P and q: {_rel(max(map(worst, real)))}",
                    f"{_span(r['fithichip_seconds'] for r in real)} / {_span(r['seconds'] for r in real)}",
                    versions_of(d, real)))
    lines = lambda n, t: "none" if n == 0 else f"{n:,} of {t:,}"           # noqa: E731
    rows = [(_cells(r["sample"]),
             (_trio([r], "tested_ref", "tested_gb", "tested_shared")
              + ("" if r.get("counts_equal") else ", counts differ")) if "tested_ref" in r
             else f"{r['tested_gb']:,} (no FitHiChIP table)",
             _trio([r], "loops_ref", "loops_gb", "loops_shared"), _trio([r], "merged_ref", "merged_gb", "merged_shared"),
             _rel(worst(r)), _rho(r.get("loops_spearman_Q")),
             lines(r["igv_lines_differing"], r["igv_lines"]),
             lines(r["merged_igv_lines_differing"], r["merged_igv_lines"]),
             _dur(r["fithichip_seconds"]), _dur(r["seconds"]), _esc(r.get("note", ""))) for r in real]
    kept = ", ".join(escape(r["sample"].split()[0]) for r in real if "tested_ref" in r)
    _subsection(
        body, "FitHiChIP", "real-fithichip",
        "`gb.fithichip` against FitHiChIP 11.0 run through nf-core/hic (peak-to-all at 5 kb, q < 0.01, coverage "
        "bias, merging of nearby loops) on the same contact matrix and peaks. The FitHiChIP side is the output of "
        "the original runs, and its time their wall time on one core. FitHiChIP kept its table of every tested pair "
        f"only in the {kept} run; on the other samples the P and q of the loops are compared. The last column is "
        "the run's `IntType` setting: 3 writes the peak-to-all loops, 5 all four interaction types, of which the "
        "peak-to-all loops are compared. Counts are FitHiChIP / genomeblocks / shared.",
        _mdtable(["cells (sample)", "tested pairs", "loops", "merged loops", "P and q: largest relative difference",
                  "Spearman, q", "IGV file: lines differing", "merged IGV file: lines differing", "FitHiChIP",
                  "genomeblocks", "FitHiChIP run"], rows),
        ["**The last digit of −log10 q.** Most differing lines print −log10 q one unit apart in its last digit. "
         "The distance spline and the bias regression give expected counts that differ by floating-point rounding; "
         "far out in the binomial tail this becomes the difference in P and q shown above, and a printed value "
         "that sits on a rounding boundary moves by one digit. Neither side is wrong.",
         "**The cut last bin of a chromosome.** The other differing IGV lines are loops on the last bin of chrM, "
         "which the chromosome end cuts to an odd width, so its midpoint ends in .5. FitHiChIP writes that "
         "midpoint (`15783.5 15785.5`); version 3 writes the integer centre `(start + end) // 2` (`15783 15785`), "
         "so that every coordinate it writes is an integer. This is the design of version 3, not a defect; the "
         "loops are the same."])


def _real_maps(summary, body):
    d = load("maps")
    real = rows_where(d, part="real") if d else []
    if not real:
        return
    worst = lambda r: max(r["max_rel_expected"], r["max_rel_P"], r["max_rel_fdr"])        # noqa: E731
    summary.append(("[MAPS](#real-maps)", "MAPS (ijuric/MAPS 21222de)",
                    f"H3K27ac HiChIP, {len(real)} samples: " + ", ".join(_cells(r["sample"], True) for r in real),
                    f"tested bin pairs {_trio(real, 'tested_ref', 'tested_gb', 'tested_shared')}; loops "
                    f"{_trio(real, 'loops_ref', 'loops_gb', 'loops_shared')}",
                    f"expected, P and fdr: {_rel(max(map(worst, real)))}",
                    f"{_span(r['maps_seconds'] for r in real)} / {_span(r['seconds'] for r in real)}",
                    versions_of(d, real)))

    def bedpe(r):
        if r["bedpe_identical"]:
            return "none"
        return (f"{r['bedpe_lines_differing']:,} of {r['loops_gb']:,}; "
                f"{r['bedpe_lines_differing_beyond_fdr_digits']:,} beyond the fdr digits")
    rows = [(_cells(r["sample"]), _trio([r], "tested_ref", "tested_gb", "tested_shared"),
             "yes" if r.get("same_row_order") and r.get("counts_equal") else "no",
             _trio([r], "calls_ref", "calls_gb", "calls_shared"), _trio([r], "loops_ref", "loops_gb", "loops_shared"),
             f"{_rel(r['max_rel_expected'])} / {_rel(r['max_rel_P'])} / {_rel(r['max_rel_fdr'])}",
             _rho(r.get("spearman_P")), bedpe(r), _dur(r["maps_seconds"]), _dur(r["seconds"]),
             _esc(r.get("note", ""))) for r in real]
    _subsection(
        body, "MAPS", "real-maps",
        "`gb.maps` against MAPS (github.com/ijuric/MAPS at commit 21222de, with the VGAM version in the last "
        "column for the regression) on the same pairs and peaks. MAPS's time is MAPS.py, the regression and the "
        "formatting on the per-chromosome files feather writes from the same pairs; genomeblocks' time includes "
        "reading the pairs file. Counts are MAPS / genomeblocks / shared.",
        _mdtable(["cells (sample)", "tested bin pairs", "same row order and counts", "calls", "loops",
                  "expected / P / fdr: largest relative difference", "Spearman, P", "BEDPE lines differing", "MAPS",
                  "genomeblocks", "MAPS run"], rows),
        ["**The last digits of fdr.** genomeblocks takes the Poisson tail from scipy's `pdtrc`, MAPS from R's "
         "`pgamma`; the two differ in the last digits, so the differing BEDPE lines print `fdr` differently.",
         "**The 15th digit of `expected`.** The lines that differ beyond the fdr digits change only the 15th "
         "significant digit of `expected`: rounding in the regression fit. Both are floating point."])


def _real_mustache(summary, body):
    d = load("mustache")
    real = rows_where(d, part="real") if d else []
    if not real:
        return
    meta = d.get("meta", {})
    prog = f"Mustache {meta.get('mustache', '1.3.3')}"
    summary.append(("[Mustache](#real-mustache)", escape(prog),
                    f"H3K27ac HiChIP, {len(real)} runs: "
                    + ", ".join(f"{_cells(r['sample'], True)} {_res(r['sample'])}" for r in real),
                    f"loops {_trio(real, 'loops_ref', 'loops_gb', 'loops_shared')}; detection scales "
                    + ("equal" if all(r["scales_equal"] for r in real) else "differ"),
                    f"FDR: {_rel(max(r['max_rel_FDR'] for r in real))}",
                    f"{_span(r['mustache_seconds'] for r in real)} / {_span(r['seconds'] for r in real)}",
                    versions_of(d, real)))
    rows = [(_cells(r["sample"]), _res(r["sample"]), _trio([r], "loops_ref", "loops_gb", "loops_shared"),
             "equal" if r["scales_equal"] else "differ", _rel(r["max_rel_FDR"]) if r["loops_gb"] else "–",
             f"{r['FDR_identical']:,} of {r['loops_gb']:,}" if r["loops_gb"] else "–",
             "none" if r["lines_identical"] else f"{r['lines_differing']:,} of {r['loops_gb']:,}",
             _dur(r["mustache_seconds"]), _dur(r["seconds"])) for r in real]
    th = meta.get("threads", 4)
    causes = ["**Benjamini–Hochberg in the last bit.** genomeblocks has one BH implementation for every caller, "
              "`stats.bh`, which computes R's `n / i · p`; Mustache uses statsmodels' `fdr_bh`, which computes "
              "`p / (i / n)`. The two round differently, so about a third of the FDR values differ in the last bit. "
              "This is by design. The differing lines of the output file differ in printed digits; every loop and "
              "every detection scale is the same.",
              "**The rest of the FDR difference** (the largest relative difference above) comes from numpy 2 "
              "against the numpy 1.26 Mustache ran on, and from the order in which the 2 Mb window sums are added."]
    causes += [f"**No loops on the {_cells(r['sample'], True)} run.** Neither program calls a loop there "
               f"({_esc(r.get('note', '').split(';')[0])})." for r in real if r["loops_ref"] == r["loops_gb"] == 0]
    _subsection(
        body, "Mustache", "real-mustache",
        f"`gb.mustache` against {escape(prog)} on the same coolers, balanced by `cooler balance` (ICE), both with "
        f"{th} processes (`mustache -p {th}`); Mustache ran on numpy 1.26. The Mustache side is the output and "
        "wall time of saved runs. Counts are Mustache / genomeblocks / shared.",
        _mdtable(["cells (sample)", "resolution", "loops", "detection scales", "FDR: largest relative difference",
                  "FDR values identical to the bit", "output lines differing", "Mustache", "genomeblocks"], rows),
        causes)


def _hiccups_label(k):
    if k == "merged_loops":
        return "merged loops"
    kind, _, res = k.rpartition("_")
    return f"{kind.split('_')[0]} {int(res) // 1000} kb"


def _real_hiccups(summary, body):
    d = load("hiccups")
    real = rows_where(d, part="real") if d else []
    if not real:
        return
    keys = lambda r: [k[:-len("_juicer")] for k in r if k.endswith("_juicer")]        # noqa: E731

    def differing(r):
        """(columns, largest relative difference, file of it, files with a difference)"""
        ks = [k for k in keys(r) if r.get(f"{k}_columns_differing")]
        if not ks:
            return None
        top = max(ks, key=lambda k: r[f"{k}_max_rel_diff"])
        cols = sorted({c for k in ks for c in r[f"{k}_columns_differing"]})
        return cols, r[f"{top}_max_rel_diff"], _hiccups_label(top), len(ks)

    def diff_text(r):
        x = differing(r)
        if x is None:
            return "none"
        cols, mx, where, n = x
        return f"{', '.join(f'`{c}`' for c in cols)} in {n} of {len(keys(r))} files; up to {_rel(mx)} ({where})"

    def same_text(r):
        same = [_hiccups_label(k) for k in keys(r) if r[f"{k}_identical"]]
        th = [k for k in r if k.startswith("fdr_thresholds_") and k.endswith("_identical")]
        return (f"{len(same)} of {len(keys(r))} result files" + (f" ({', '.join(same)})" if same else "")
                + f"; {sum(r[k] for k in th)} of {len(th)} threshold files")

    def counts(r):
        res = sorted({int(k.rpartition("_")[2]) for k in keys(r) if k != "merged_loops"})
        shared = all(r[f"{k}_juicer"] == r[f"{k}_gb"] == r[f"{k}_shared"] for k in keys(r))
        px = lambda kind: " / ".join(f"{r[f'{kind}_pixels_{s}_gb']:,}" for s in res)        # noqa: E731
        return (f"merged loops {_trio([r], 'merged_loops_juicer', 'merged_loops_gb', 'merged_loops_shared')}; "
                f"postprocessed pixels {px('postprocessed')}, enriched pixels {px('enriched')} at "
                + " / ".join(f"{s // 1000}" for s in res) + " kb" + (", all shared" if shared else ""))
    thr = lambda r: f"{r['juicer_threads']} thread" + ("s" if r["juicer_threads"] > 1 else "")      # noqa: E731
    summary.append(("[HiCCUPS](#real-hiccups)", "juicer_tools 2.13.06 `hiccups --cpu`",
                    f"H3K27ac HiChIP, {_cells(real[0]['sample'], True)}, 5 / 10 / 25 kb",
                    f"merged loops {_trio(real[:1], 'merged_loops_juicer', 'merged_loops_gb', 'merged_loops_shared')}"
                    + ("; every pixel shared" if all(r[f"{k}_juicer"] == r[f"{k}_shared"] for r in real for k in keys(r))
                       else ""),
                    "; ".join(f"against {thr(r)}: " + ("none" if differing(r) is None else
                                                       f"{', '.join(differing(r)[0])} up to {_rel(differing(r)[1])}")
                              for r in real),
                    ", ".join(f"{_dur(r['juicer_seconds'])} ({thr(r)})" for r in real)
                    + f" / {_span(r['seconds'] for r in real)}",
                    versions_of(d, real)))
    rows = [(f"Juicer, {thr(r)}", counts(r), diff_text(r), same_text(r), _dur(r["juicer_seconds"]),
             f"{_dur(r['seconds'])} ({r['threads']} workers)") for r in real]
    causes = []
    if any(r["juicer_threads"] > 1 for r in real):
        causes.append("**Juicer with several threads.** Juicer's CPU path updates its shared FDR histograms from "
                      "several threads without a lock (`GPUOutputContainer.updateHistograms` is synchronized per "
                      "tile), so the `fdrBL`, `fdrDonut`, `fdrH` and `fdrV` columns of a multi-threaded run lose "
                      "counts and change from run to run. Every other column, every pixel and loop, and the "
                      "threshold files match.")
    if any(r["juicer_threads"] == 1 and differing(r) for r in real):
        causes.append("**Printed values at 25 kb.** Against the single-thread run, the 25 kb files differ only where "
                      "Juicer prints `fdrH` as `2.9E-44` and genomeblocks as `3.0E-44`: the same float32, 21 times "
                      "the smallest subnormal. genomeblocks prints the shortest decimal that reads back as the same "
                      "float32, the rule of Java's `Float.toString` from Java 19 on; Java 11, which Juicer ran on, "
                      "prints a longer form for some subnormal values. The value is the same; only its text differs.")
    _subsection(
        body, "HiCCUPS", "real-hiccups",
        "`gb.hiccups` against `juicer_tools 2.13.06 hiccups --cpu` on OpenJDK 11, on one map ("
        + _cells(real[0]["sample"]) + ": " + _esc(real[0].get("note", "").split(";")[0])
        + ") at 5, 10 and 25 kb. genomeblocks is given Juicer's "
        f"SCALE vectors and expected values and runs {real[0]['threads']} worker processes; Juicer ran with "
        + " and with ".join(thr(r) for r in real) + ", and each run is compared with genomeblocks file by file. "
        "Counts are Juicer / genomeblocks / shared.",
        _mdtable(["Juicer run", "results", "columns that differ: largest relative difference", "identical files",
                  "Juicer", "genomeblocks"], rows),
        causes)


def _real_giggle(summary, body):
    d = load("giggle")
    real = rows_where(d, part="real") if d else []
    cmp_ = [r for r in real if r.get("kind") == "compare"]
    if not cmp_:
        return
    meta = d.get("meta", {})
    commit = meta.get("giggle_commit", "").split()
    prog = f"GIGGLE {meta.get('giggle', '')}" + (f" ({commit[0][:7]})" if commit else "")
    split = lambda r: r["sample"].split(", ", 1)        # noqa: E731
    files = lambda r: "main chromosomes" if "main" in split(r)[1] else "as published"      # noqa: E731
    main = [r for r in cmp_ if files(r) == "main chromosomes"]
    pub = [r for r in cmp_ if files(r) == "as published"]
    builds = {("main chromosomes" if "main" in r["tracks"] else "as published"): r
              for r in real if r.get("kind") == "build"}
    n = cmp_[0]["n_tracks"]

    def same_table(r, what):
        x = r.get(f"{what}_identical_tables_above_floor" if what != "odds_ratio" else "odds_ratio_identical_tables")
        if r["tables_identical"] and x and x.get("n"):
            return x["max_rel"], False
        own = r.get(f"own_table_{what}" if what == "odds_ratio" else f"own_table_{what}_above_floor")
        return own["max_rel"], True

    def diffs(r):
        cells = [same_table(r, w) for w in ("odds_ratio", "p_two", "p_left", "p_right", "score")]
        txt = (f"{_rel(cells[0][0])} / {_rel(cells[1][0])} / {_rel(max(cells[2][0], cells[3][0]))} / "
               f"{_rel(cells[4][0])}")
        return txt + (" (GIGGLE's table)" if cells[1][1] else "")
    unexplained = lambda r: (r["overlaps_different"] - r["different_explained_by_touching_or_outside"]      # noqa: E731
                             - r["different_explained_by_phantom_interval"])
    rows = [(escape(split(r)[0]), files(r), f"{r['query_rows']:,} / {r['query_rows_genome']:,}",
             f"{r['overlaps_identical']:,} of {r['n_tracks']:,}",
             f"{r['overlaps_different']:,}: {r['tracks_with_touching_pairs']:,} touching, "
             f"{r['tracks_with_pairs_outside_genome']:,} outside the genome, "
             f"{r['different_explained_by_phantom_interval']:,} empty file, {unexplained(r):,} unexplained",
             f"{r['tables_identical']:,}", f"{r['tracks_at_giggle_floor']:,}", diffs(r),
             f"{r['spearman_score']:.5f} / {r['spearman_score_above_floor']:.5f}",
             f"{ftime(r['giggle_search_seconds'])} / {ftime(r['genomeblocks_giggle_seconds'])}") for r in cmp_]
    worst = max(same_table(r, "p_two")[0] for r in main) if main else None
    summary.append(("[GIGGLE](#real-giggle)", f"{escape(prog)} `search -s`",
                    f"{n:,} ChIP-Atlas hg38 peak files; the AR+F and AR−F peak sets of LNCaP cells",
                    "tracks with the same overlap count: "
                    + " and ".join(f"{r['overlaps_identical']:,}" for r in main) + f" of {n:,} (main chromosomes)",
                    f"same table: odds ratio {_rel(max(same_table(r, 'odds_ratio')[0] for r in main))}, "
                    f"p {_rel(worst)}" if main else "–",
                    f"one search: {_span(r['giggle_search_seconds'] for r in cmp_)} / "
                    f"{_span(r['genomeblocks_giggle_seconds'] for r in cmp_)}",
                    version(d)))
    ex = main[0] if main else cmp_[0]
    causes = []
    t = ex.get("touching_example")
    if t:
        closed, half = ex["overlaps_giggle_equals_closed_rule_all_chroms"], ex["overlaps_genomeblocks_equals_half_open_rule_genome"]
        causes.append("**Intervals that touch.** GIGGLE indexes an interval as `[start, end + 1)` "
                      "(`src/giggle_index.c`), so it reads the BED end as inclusive and counts a query interval and "
                      f"a track interval that touch without sharing a base: for example the query `{t['query']}` and "
                      f"`{t['track_interval']}` in {escape(t['track'])}. genomeblocks follows the BED definition "
                      "(half-open), as its specification states. GIGGLE's counts equal an independent count by the "
                      f"closed rule on {closed:,} of {n:,} tracks, and genomeblocks' a half-open count on {half:,}"
                      + ("; the track left is the empty file below." if n - closed == ex[
                          "different_explained_by_phantom_interval"] else "."))
    if pub and "as published" in builds:
        p = pub[0]
        causes.append("**Chromosomes outside the genome.** genomeblocks drops rows on chromosomes missing from "
                      "`chrom_sizes`, with a warning; GIGGLE indexes and counts every row (and strips a leading "
                      "`chr`, where genomeblocks raises a `ValueError` naming both styles). In the files as published "
                      f"{builds['as published']['rows_outside_genome']:,} track rows in "
                      f"{builds['as published']['tracks_with_rows_outside_genome']:,} tracks, and "
                      f"{p['query_rows'] - p['query_rows_genome']:,} rows of the {escape(split(p)[0])} query, lie on "
                      "unplaced or alternative contigs. They change the counts, the track sizes and the query's mean "
                      f"length ({p['query_mean_len_giggle']:.2f} against {p['query_mean_len_genomeblocks']:.2f} bp), "
                      "so no 2 × 2 table is the same; there, GIGGLE's own tables were put through genomeblocks' "
                      "statistics. On the main chromosomes these differences vanish.")
    f = ex.get("floor_example")
    if f:
        causes.append("**GIGGLE's floor.** GIGGLE stops the probability of the observed table at 1e-200 "
                      "(`src/kfunc.c`), so the p-value of a strongly enriched track stays near 1e-202 and its score "
                      f"saturates (at most {ex['giggle_score_max']:,.0f} here); among such tracks its order follows the "
                      f"odds ratio. For example {escape(f['track'])} has a point probability of "
                      f"10^{f['log10_point_probability']:,.0f}: GIGGLE prints p = {_rel(f['giggle_p_two'])} and score "
                      f"{f['giggle_score']:,.0f}, genomeblocks gives log10 p = {f['genomeblocks_log10_p']:,.0f} and "
                      f"score {f['genomeblocks_score']:,.0f}. genomeblocks keeps the published definition, log2 odds "
                      "ratio × −log10 p, computed in log space. This is why the rank correlation of the scores is "
                      "lower over all tracks than below the floor, and why the top 20 differ.")
    empty = ex.get("giggle_file_size_not_row_count") or []
    hit = [e for e in empty if e.get("giggle_overlaps")]
    if empty:
        causes.append("**A GIGGLE defect: empty files.** In a sorted bulk index (`giggle index -s`) the return value "
                      "of the first read of a file is ignored (`giggle_bulk_insert_prime_pqs`), so an empty file gets "
                      f"the first interval of the file before it: GIGGLE gives all {len(empty)} empty files a size of 1"
                      + (f", and {escape(hit[0]['track'])} an overlap with {escape(split(ex)[0])}" if hit else "")
                      + ". genomeblocks gives 0 intervals and 0 overlaps.")
    w = ex.get("p_two_identical_tables_above_floor") or {}
    causes.append("**Floating point.** On the same table the p-values and scores differ in about the 11th digit. "
                  "GIGGLE prints 17 significant digits; its long-double sums are what limit the agreement"
                  + (f": for the largest difference ({escape(w['at'])}), an exact computation at 60 digits puts "
                     "genomeblocks closer to the exact p-value than GIGGLE." if w.get("at") else "."))
    bt = "; ".join(f"{k}: GIGGLE {ftime(b['giggle_index_seconds'])} (`giggle index -s`, one thread), `Atlas.make` "
                   f"{ftime(b['atlas_make_seconds'])} ({b['n_intervals']:,} intervals)" for k, b in builds.items())
    _subsection(
        body, "GIGGLE", "real-giggle",
        f"`Atlas.giggle` against {escape(prog)} `search -s`, both reading the same files, sorted and compressed by "
        f"GIGGLE's own `sort_bed` recipe. The tracks are {n:,} ChIP-Atlas hg38 peak-call files at q < 1e-20 (the "
        "`bed20` files): every 16th file of the collection in name order, plus the accessions named in the "
        "[enrichment example]({{ '/walkthrough/enrichment/' | relative_url }}). The queries are the AR+F and AR−F "
        "peak sets of the [AR & FOXA1 example]({{ '/walkthrough/peaks-and-sets/' | relative_url }}"
        "#defining-arf-and-arf), built from the LNCaP ChIP-Atlas files. Each pair was compared twice: with the files "
        "as published, and with tracks and queries cut to the chromosomes of the genome file genomeblocks uses, so "
        f"that both programs see the same intervals. GIGGLE ran with the same genome size ({ex['genome_size']:,} bp); "
        "genomeblocks ran two-sided, and one-sided for GIGGLE's two tails. Query intervals are GIGGLE's (every row) / "
        "genomeblocks' (on the genome's chromosomes); differences are relative, on tracks below GIGGLE's floor whose "
        "2 × 2 table is the same on both sides.",
        _mdtable(["query", "files", "query intervals", "same overlap count", "tracks that differ",
                  "same 2 × 2 table", "tracks at GIGGLE's 1e-200 floor",
                  "odds ratio / p / one-sided p / score: largest relative difference",
                  "Spearman of scores: all / below the floor", "one search: GIGGLE / Atlas.giggle"], rows)
        + f"\nIndex build, {bt}. GIGGLE's search time includes reading its index from disk; `Atlas.giggle` runs on "
        "an index in memory.\n",
        causes)


def _real_expression(summary, body):
    d = load("expression")
    real = rows_where(d, part="real") if d else []
    if not real:
        return
    meta = d.get("meta", {})
    rv = meta.get("r_versions", {})
    rver = (re.search(r"\d+\.\d+\.\d+", rv.get("R", "")) or [""])[0]
    sets = meta.get("real", {}).get("datasets", [])
    gsets = [s for s in sets if s["data"] == "gene counts"]
    tsets = [s for s in sets if s["data"] == "transcript quantifications"]
    of = lambda name: [r for r in real if r["dataset"] == name]        # noqa: E731

    def mx(rows, pre, key="max_abs_diff"):
        vals = [r[key] for r in rows if r["step"].startswith(pre) and r.get(key) is not None]
        return max(vals) if vals else None
    v = version(d)
    allg = [r for s in gsets for r in of(s["name"])]
    flt = [r for r in allg if r["step"].startswith("filter_by_expr")]
    tmm0 = [r for r in allg if r["step"] == "tmm"]
    sf = [r for r in allg if r["step"].startswith("size_factors")]
    gnames = ", ".join(escape(s["name"]) for s in gsets)
    summary.append(("[edgeR](#real-expression)", f"edgeR {rv.get('edgeR', '')}, limma {rv.get('limma', '')} (R {rver})",
                    f"{len(gsets)} gene count tables: {gnames}",
                    f"kept genes {_trio(flt, 'n_kept_r', 'n_kept_gb', 'n_shared')} over {len(flt)} filters",
                    f"TMM {_rel(mx(allg, 'tmm'))}, log-CPM {_rel(mx(allg, 'log_cpm'))} (absolute); CPM "
                    f"{_rel(mx(allg, 'cpm', 'max_rel_diff'))}",
                    f"TMM: {_span(r['seconds_r'] for r in tmm0)} / {_span(r['seconds_gb'] for r in tmm0)}", v))
    summary.append(("[DESeq2](#real-expression)", f"DESeq2 {rv.get('DESeq2', '')} (R {rver})",
                    f"the same {len(gsets)} tables",
                    f"{sum(r['n_values'] for r in sf if r['step'] == 'size_factors'):,} size factors",
                    f"{_rel(mx(allg, 'size_factors'))} (absolute)",
                    f"{_span(r['seconds_r'] for r in sf if r['step'] == 'size_factors')} / "
                    f"{_span(r['seconds_gb'] for r in sf if r['step'] == 'size_factors')}", v))
    allt = [r for s in tsets for r in of(s["name"])]
    reads = [r for r in allt if r["step"] == "read (transcript level)"]
    lts = [r for r in allt if r["step"] == "to_genes (length_scaled_tpm)"]
    tg = [r for r in allt if r["step"].startswith("to_genes")]
    summary.append(("[tximport](#real-expression)", f"tximport {rv.get('tximport', '')} (R {rver})",
                    f"{len(tsets)} transcript sets: " + ", ".join(escape(s["name"]) for s in tsets),
                    f"transcripts {_trio(reads, 'n_rows_r', 'n_rows_gb', 'n_shared')}; genes "
                    f"{_trio(lts, 'n_genes_r', 'n_genes_gb', 'n_shared')}",
                    f"gene counts {_rel(max(r['counts_cmp']['max_rel_diff'] for r in tg))}"
                    + ("; RSEM lengths below 1 differ by tximport's rule"
                       if any(not r["length_cmp"]["agrees"] for r in tg) else ""),
                    f"to_genes: {_span(r['seconds_r'] for r in lts)} / {_span(r['seconds_gb'] for r in lts)}", v))
    grows = []
    for s in gsets:
        rs = of(s["name"])
        fl = [r for r in rs if r["step"].startswith("filter_by_expr")]
        t = next((r for r in rs if r["step"] == "tmm"), None)
        kept = (("identical" if all(r["identical"] for r in fl) else
                 f"{sum(r['identical'] for r in fl)} of {len(fl)} identical")
                + " (" + " / ".join(f"{r['n_kept_gb']:,}" for r in fl) + " genes)")
        grows.append((escape(s["name"]), f"{s['n_genes']:,} × {s['n_samples']}",
                      f"{_rel(mx(rs, 'tmm'))} ({sum(r['step'].startswith('tmm') for r in rs)} variants)",
                      _rel(mx(rs, "size_factors")), _rel(mx(rs, "cpm", "max_rel_diff")), _rel(mx(rs, "log_cpm")), kept,
                      f"{_dur(t['seconds_r'])} / {_dur(t['seconds_gb'])}" if t else "–"))

    def length(rows):
        bad = [r for r in rows if not r["length_cmp"]["agrees"]]
        if not bad:
            return _rel(max(r["length_cmp"]["max_rel_diff"] for r in rows))
        fix = max(r["length_cmp"]["rsem_lengths_below_1_set_to_1"]["max_rel_diff"] for r in bad)
        return f"{bad[0]['length_cmp']['zero_mismatch']:,} cells by tximport's rule; {_rel(fix)} with it"
    trows = []
    for s in tsets:
        rs = of(s["name"])
        rd = next(r for r in rs if r["step"] == "read (transcript level)")
        g = [r for r in rs if r["step"].startswith("to_genes")]
        lt = next(r for r in g if r["step"] == "to_genes (length_scaled_tpm)")
        trows.append((escape(s["name"]), _trio([rd], "n_rows_r", "n_rows_gb", "n_shared"),
                      f"{_rel(rd['counts_cmp']['max_rel_diff'])} / {_rel(rd['tpm_cmp']['max_rel_diff'])}",
                      _trio([lt], "n_genes_r", "n_genes_gb", "n_shared"),
                      _rel(max(r["counts_cmp"]["max_rel_diff"] for r in g)),
                      _rel(max(r["tpm_cmp"]["max_rel_diff"] for r in g)), length(g),
                      f"{_dur(lt['seconds_r'])} / {_dur(lt['seconds_gb'])}"))
    causes = []
    for s in tsets:
        rs = of(s["name"])
        rd = next(r for r in rs if r["step"] == "read (transcript level)")
        g = [r for r in rs if r["step"].startswith("to_genes") and not r["length_cmp"]["agrees"]]
        if g:
            causes.append(f"**RSEM effective lengths below 1** ({escape(s['name'])}). tximport raises them to 1 for "
                          "`type=\"rsem\"`, a rule of its importer; genomeblocks keeps the file's 0, as its "
                          f"specification says. {rd['length_cmp']['zero_mismatch']:,} transcript cells and "
                          f"{g[0]['length_cmp']['zero_mismatch']:,} gene-length cells differ by this; counts and "
                          "abundances do not. With tximport's rule applied on the genomeblocks side, every "
                          "difference is rounding.")
    for r in allg:
        if r["step"] == "read counts table" and not r.get("agrees", True):
            causes.append(f"**Reading {_esc(r['dataset'])}.** R's `read.delim` misrounds 3 of the "
                          f"{r['n_genes'] * r['n_samples']:,} decimals of this non-integer table by one unit in the "
                          "last place, where genomeblocks reads the correctly rounded values; the comparisons on this "
                          "table use R's matrix.")
        elif r["step"] == "read counts table" and "featureCounts" in r["dataset"]:
            same = all(x.get("agrees", True) and x.get("identical", True) for x in of(r["dataset"]))
            causes.append(f"**{_esc(r['dataset'])}.** A featureCounts table cut to its ids and counts, with "
                          "featureCounts' `# Program:` line kept, is the layout the two fixes of 2026-11-23 made "
                          f"readable: genomeblocks now reads it as a matrix of {r['n_samples_gb']} samples, the same "
                          "matrix R reads" + (", and every result on it agrees with R as on the other tables."
                                              if same else "."))
    nodds = [s["name"] for s in gsets if not any(r["step"] == "size_factors (DESeqDataSet)" for r in of(s["name"]))]
    causes.append("**Not compared.** edgeR's other normalisation methods (TMMwsp, RLE, upperquartile) have no "
                  "counterpart in genomeblocks"
                  + (f"; `estimateSizeFactors` on a `DESeqDataSet` needs integer counts and was skipped for "
                     f"{', '.join(escape(x) for x in nodds)}" if nodds else "") + ".")
    same_make = all(r.get("make_equals_to_genes", True) for r in tg)
    _subsection(
        body, "Expression: edgeR, DESeq2, tximport", "real-expression",
        f"`Expression` against R {rver} with edgeR {rv.get('edgeR', '')}, limma {rv.get('limma', '')}, DESeq2 "
        f"{rv.get('DESeq2', '')} and tximport {rv.get('tximport', '')}, both sides reading the same files. TMM was "
        "compared with its default, every `ref=`, the trims (0.2, 0.1) and (0.4, 0), and `lib_size=`; DESeq2 size "
        "factors with `estimateSizeFactorsForMatrix`, and with `estimateSizeFactors` on a `DESeqDataSet` for integer "
        "counts; CPM and log-CPM raw and TMM-normalised with priors 0.5, 2 and 5; `filter_by_expr` with and without "
        "`group`, with normalised library sizes and with other cut-offs. Transcript sets were read against "
        "`tximport(txOut=TRUE)`, and `to_genes` compared with `summarizeToGene` under each `countsFromAbundance` rule"
        + ("; `Expression.make(files, genes=G, how=...)` gives the same arrays as `to_genes`" if same_make else "")
        + ". The numbers were measured after two fixes in 3.0.0: library sizes are summed as R's `colSums` sums "
        "them, and a featureCounts table is recognised by its header. The data:\n\n"
        + "\n".join(f"- **{_esc(s['name'])}**: {_esc(s['source'])}" for s in sets) + "\n",
        _mdtable(["gene counts", "genes × samples", "TMM: largest absolute difference",
                  "size factors: largest absolute", "CPM: largest relative", "log-CPM: largest absolute",
                  "kept-gene sets", "TMM: R / genomeblocks"], grows)
        + "\n" + _mdtable(["transcript set", "transcripts", "transcript counts / abundance: largest relative",
                           "genes", "gene counts, three rules: largest relative", "gene abundance",
                           "gene length", "to_genes: R / genomeblocks"], trows),
        causes)


def _pct(x):
    return f"{x * 100:.0f} %" if x >= 0.1 else f"{x * 100:.2g} %"


def _real_rose(summary, body):
    d = load("rose")
    real = rows_where(d, part="real") if d else []
    if not real:
        return
    meta = d.get("meta", {})
    rose, reads, bw = meta.get("rose", {}), meta.get("reads", {}), meta.get("bigwig", {})
    rver = (re.search(r"\d+\.\d+\.\d+", rose.get("Rscript", "")) or [""])[0]
    prog = f"ROSE ({rose.get('source', 'github.com/stjude/ROSE').replace('github.com/', '')} {rose.get('commit', '')})"
    ctl = lambda r: "-c" in r["rose_args"]        # noqa: E731
    tss = lambda r: "-t 0" not in r["rose_args"]        # noqa: E731
    main = [r for r in real if not ctl(r)]
    label = lambda r: ("ROSE's control (`-c`)" if ctl(r) else "TSS exclusion 2,500 bp" if tss(r)      # noqa: E731
                       else "no TSS exclusion")
    trio = lambda x, a, b, c: f"{x[a]:,} / {x[b]:,} / {x[c]:,}"        # noqa: E731
    cond = lambda r: ("in the control run" if ctl(r) else "with TSS exclusion of 2,500 bp" if tss(r)      # noqa: E731
                      else "without TSS exclusion")
    summary.append(("[ROSE](#real-rose)", _esc(prog), "H3K27ac ChIP-seq of C4-2B cells (ENCODE ENCSR279KIX); "
                    f"{len(real)} runs",
                    "; ".join(f"{label(r)}: stitched regions "
                              f"{trio(r['regions'], 'rose_gff', 'genomeblocks', 'shared_gff')}, super-enhancers "
                              f"{trio(r['se'], 'rose', 'genomeblocks', 'shared')}" for r in main),
                    f"signal: {_pct(max(r['signal']['max_rel_diff'] for r in main))}, median ratio "
                    + " and ".join(f"{r['signal']['ratio_rose_over_gb_quantiles']['0.5']:.4f}" for r in main),
                    f"{_span(r['rose_se_table_seconds'] for r in real)} / {_span(r['seconds'] for r in real)}"
                    + (f" + {_dur(bw['seconds'])} for the bigWig" if bw.get("seconds") else ""),
                    versions_of(d, real)))
    rows = []
    for r in real:
        s, q, c, e = r["signal"], r["signal"]["ratio_rose_over_gb_quantiles"], r["cutoff"], r["se"]
        rows.append((f"{label(r)}: `{r['rose_args']}`", trio(r["regions"], "rose_gff", "genomeblocks", "shared_gff"),
                     f"{s['pearson']:.7f}; {s['spearman']:.7f}", f"{q['0']:.4f} / {q['0.5']:.4f} / {q['1']:.4f}",
                     f"{_pct(s['max_rel_diff'])} / {s['max_abs_diff']:,.0f}",
                     f"{r['ranks']['max_abs_rank_diff']:,}; {r['ranks']['top100_shared']}",
                     f"{c['rose_cutoff']:,.1f} / {c['gb_lowest_se_score']:,.1f}", trio(e, "rose", "genomeblocks", "shared"),
                     f"{e['jaccard']:.3f} / {e['bp_jaccard']:.3f}",
                     f"{_dur(r['rose_se_table_seconds'])} / {_dur(r['seconds'])}"))
    causes = []
    t = next((r for r in main if tss(r)), None)
    n0 = next((r for r in main if not tss(r)), None)
    if t:
        rg, rp = t["regions"], t["regions"].get("replay", {})
        steps = [("counting every gene at a shared TSS", "genes_at_shared_tss_all_count"),
                 ("also every row of a repeated transcript ID", "every_transcript_row"),
                 ("also 0-based half-open windows", "zero_based_half_open_windows")]
        replay = "; ".join(f"{txt}: {rp[k]['differ_from_rose']:,} regions differ from ROSE's and "
                           f"{rp[k]['differ_from_gb']:,} from genomeblocks'" for txt, k in steps if k in rp)
        causes.append(
            "**TSS exclusion: how ROSE stores TSS windows.** The stitching rule is the same (a gap of at most 12,500 bp "
            "joins two peaks)" + (f", so without TSS exclusion both sides give the same {n0['regions']['shared_gff']:,} "
                                  "regions" if n0 and n0["regions"]["rose_only_gff"] == n0["regions"]["gb_only_gff"] == 0
                                  else "")
            + f". With it, {rg['rose_only_gff'] + rg['gb_only_gff']:,} regions differ ({rg['rose_only_gff']:,} only in "
            f"ROSE's output, {rg['gb_only_gff']:,} only in genomeblocks'), all from the way ROSE stores TSS windows: "
            "it keeps one window per position and strand, under the first gene it meets, so genes that share a TSS "
            "count once (HOXC4, HOXC5 and HOXC6 start at chr12:54,016,887); it keeps only the first row of a "
            "repeated transcript ID (NR_004400, the RNU1 genes, sits at 9 places, and ROSE uses only the copy at "
            "chr1:16,514,121); and it compares a 0-based `txStart` with peak coordinates read as closed intervals, so "
            "a peak that ends exactly 2,500 bases after a TSS stays in. genomeblocks counts distinct genes, as ROSE's "
            "own comment describes. A numpy replay of ROSE's rules gives ROSE's "
            f"{rp.get('rose_rules', {}).get('regions', rg['rose_gff']):,} regions exactly; switching one habit at a "
            f"time to the genomeblocks rule: {replay}.")
    tr = (t or real[0]).get("signal_trace") or {}
    st = tr.get("steps", {})
    if st:
        g = lambda k, f="max": st[k][f]        # noqa: E731
        causes.append(
            f"**Signal.** A recount of {tr['regions']} regions base by base from the BAM reproduces ROSE's numbers "
            f"within {_rel(tr['S0_vs_rose']['max'])} and genomeblocks' within {_rel(tr['S6_vs_genomeblocks']['max'])} "
            "(the bigWig stores float32). Switching from ROSE's rules to genomeblocks' one at a time: the extra base "
            f"ROSE gives each extended read, median ratio {g('S4_reads_without_extra_base', 'ratio_median'):.4f} (the "
            "offset of the median ratio in the table); dropping the bases covered by only one read, up to "
            f"{_pct(g('S2_no_floor'))} in weak regions (the largest difference and the rank shifts); counting the bases "
            f"[start, end) instead of start < x < end, median ratio {g('S3_bases_start_end', 'ratio_median'):.4f}, up "
            f"to {_pct(g('S3_bases_start_end'))}; the read model (aligned span instead of read length, spliced and "
            f"filtered reads), up to {_pct(g('S5_gb_reads'))}; ROSE's rounding of the density to 4 decimals, up to "
            f"{_pct(g('S1_no_rounding'))}; and its rounded reads-per-million figure, ratio "
            f"{g('S6_per_million_counted', 'ratio_median'):.6f}.")

    def ranks(xs):
        k = sorted(x for x in xs if x > 0)
        return f"{k[0]:,}–{k[-1]:,}" if k else ""
    knee = []
    for r in main:
        c, e = r["cutoff"], r["se"]
        extra = e["gb_only_rose_rank"]
        ranked, absent = [x for x in extra if x > 0], [x for x in extra if x < 0]
        knee.append(
            f"{cond(r)}, ROSE's rule on genomeblocks' scores gives {c['rose_rule_on_gb_scores']['n_se']:,} "
            f"SEs (ROSE itself {c['rose_n_se']:,}) and genomeblocks' knee on ROSE's signal gives "
            f"{c['gb_knee_on_rose_signal_n_se']:,}; of genomeblocks' {len(extra):,} extra SEs, {len(ranked):,} are "
            f"ROSE's ranks {ranks(ranked)}" + (f" and {len(absent):,} are regions ROSE does not have" if absent else "")
            + (f", and the {len(e['rose_only_gb_rank']):,} SEs only ROSE calls are all regions genomeblocks splits "
               "under the TSS rules" if e["rose_only_gb_rank"] and all(x < 0 for x in e["rose_only_gb_rank"]) else ""))
    more = [r["cutoff"]["gb_knee_on_rose_signal_n_se"] / r["cutoff"]["rose_exact_min"]["n_se"] - 1 for r in main]
    offs = [r for r in real if r["cutoff"]["rose_exact_min"]["n_se"] != r["cutoff"]["rose_n_se"]]
    causes.append(
        "**The knee.** Both sides use the published rule, the point where a line of slope 1 touches the ranked "
        "curve. ROSE finds it with R's `optimize` on the raw curve; genomeblocks takes the first point where the "
        "smoothed slope reaches 1. Each rule was also run on the other side's scores: " + "; ".join(knee)
        + f". On this sample genomeblocks' knee calls {_pct(min(more))} to {_pct(max(more))} more super-enhancers "
        "than the exact tangent on the same signal."
        + (" `optimize` itself can stop slightly off the exact minimum: "
           + ", ".join(f"{r['cutoff']['rose_n_se']:,} SEs instead of {r['cutoff']['rose_exact_min']['n_se']:,} "
                       f"({cond(r)})" for r in offs) + "." if offs else ""))
    for r in real:
        if ctl(r):
            s = r["signal"]
            causes.append(
                "**ROSE's control.** With `-c`, ROSE subtracts the control's signal from each region; genomeblocks has "
                "no control subtraction, so this run measures ROSE's `-c` option, not a difference in method. ROSE's "
                f"signal is {s['ratio_rose_over_gb_quantiles']['0.5']:.2f} of genomeblocks' at the median, "
                f"{s['rose_zero']:,} regions reach 0, the ranks move by up to {r['ranks']['max_abs_rank_diff']:,} "
                f"places, and {r['ranks']['top100_shared']} of the top 100 regions are shared.")
    causes.append("**Not compared.** ROSE's gene assignment (`ROSE_geneMapper.py`), which runs after the ranked table: "
                  "the ROSE runs were stopped once every super-enhancer output was written, so ROSE's time here is to "
                  "its ranked table. That time includes mapping every constituent peak, which ROSE does not use, and "
                  "its 5-minute polling, and the three runs shared one node with 4 CPUs each.")
    _subsection(
        body, "ROSE", "real-rose",
        f"`se.call_se` against {_esc(prog)}, run unmodified with {_esc(rose.get('python3', ''))}, "
        f"{_esc(rose.get('samtools', ''))} and R {rver}, on one public sample: {_esc(meta.get('sample', ''))}. ROSE "
        f"read the BAM files ({reads.get('reads_counted', 0):,} {'paired-end ' if reads.get('paired') else ''}"
        f"{reads.get('read_length', '')} bp reads in the ChIP) and the UCSC hg38 refGene table "
        f"({meta.get('annotation', {}).get('transcript_rows', 0):,} transcripts); genomeblocks read the same table "
        "with `Genes.make_ucsc(keep_alt_contigs=True)` and a bigWig made from the same BAM with "
        f"`{bw.get('call', 'bam_to_bigwig')}` (ROSE extends each read by 200 bp past its length). Both stitched the "
        f"{meta.get('peaks', {}).get('distinct', 0):,} peaks at 12.5 kb. ROSE's signal of a region is the per-base "
        "count of extended reads, without the bases covered by only one read, summed over the bases strictly inside "
        "the region and divided by the mapped reads in millions; genomeblocks' score is the sum of the CPM bigWig "
        "over the region. Both are reads per million × bases, so their ratio is near 1 rather than a fixed scale. "
        "Counts are ROSE / genomeblocks / shared; the cutoff is ROSE's and the lowest super-enhancer score of "
        "genomeblocks; times are ROSE to its ranked table and `call_se` on the bigWig.",
        _mdtable(["run", "stitched regions", "signal: Pearson; Spearman", "ROSE ÷ genomeblocks: min / median / max",
                  "largest relative / absolute difference", "largest rank shift; top 100 shared",
                  "cutoff: ROSE / genomeblocks", "super-enhancers", "Jaccard: regions / base pairs",
                  "time: ROSE / genomeblocks"], rows),
        causes)


REAL = [_real_fithichip, _real_maps, _real_mustache, _real_hiccups, _real_giggle, _real_expression, _real_rose]


def sec_real(md):
    """The comparisons with the original programs on real data; returns the genomeblocks versions measured."""
    summary, body = [], []
    for f in REAL:
        f(summary, body)
    if not summary:
        return []
    md.append("## Compared with the original programs on real data\n{: .sec-purple #real-data }\n")
    md.append("genomeblocks reimplements several published methods. Each was compared with its original program "
              "on real, public data and the same input: the loop callers with the saved output of the original runs, "
              "GIGGLE, ROSE and the R packages run on the same files as genomeblocks. The HiChIP samples are public "
              "H3K27ac HiChIP, re-processed from the reads of the SRA runs their tables name. The table has one row "
              "per method; the subsections below give each sample, and every difference with its cause.\n")
    md.append(_mdtable(["method", "original program", "data", "results: original / genomeblocks / shared",
                        "largest difference on shared results (relative unless marked)", "time: original / genomeblocks",
                        "genomeblocks"], summary))
    md.append("Counts are summed over the samples. The loop callers' original times are those of the saved runs "
              "(FitHiChIP and MAPS on one core, Mustache with 4 processes, Juicer as its subsection says) and ROSE's "
              "those of runs on a shared node, so their ratio to genomeblocks' is a rough guide; GIGGLE and R ran in "
              "the same job as genomeblocks.\n")
    md.extend(body)
    return sorted({v for row in summary for v in row[-1].split(" and ")}, key=_vkey)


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
    versions = sec_real(md)
    sec_v3(md, tl)
    for s in secs:
        n, SECTION_VERSION[0] = len(tl), None
        s(md, tl)
        if SECTION_VERSION[0]:
            versions += [x for x in SECTION_VERSION[0].split(" and ") if x not in versions]
        tl[n:] = [(a, b, f"{c} (genomeblocks {SECTION_VERSION[0]})", k) for a, b, c, k in tl[n:]]
    env = next((load(n)["env"] for n in ("loci", "signal", "motifs") if load(n)), {})
    v = env.get("versions", {})
    gbv = v.get("genomeblocks", "")
    vtxt = ", ".join(f"{k} {val}" for k, val in v.items())
    versions = sorted(set(versions), key=_vkey)
    vlist = ", ".join(versions[:-1]) + (" and " if len(versions) > 1 else "") + (versions[-1] if versions else "")
    head = f"""---
title: Benchmarks
layout: default
nav_order: 9
has_children: true
permalink: /benchmarks/
---

# Benchmarks
{{: .no_toc }}

How fast each building block is against the tools people would otherwise use,
and how close the methods genomeblocks reproduces come to their original
programs. Each section says which genomeblocks version its numbers were
measured with ({vlist}). The first section compares the reproduced methods
with their original programs on real data; the second holds the other
measurements made on version 3. Every speed comparison first checks that the
tools return the same answer; timings are medians of 3–5 runs after a warm-up
unless a section says otherwise.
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

#!/usr/bin/env python3
"""Build the Benchmarks page of the docs site from results/*.json.

    python benchmarks/build_site.py      # writes docs/benchmarks/index.md

Charts are inline SVG styled by the site's tokens (``.gbc`` rules in
docs/_sass/custom/custom.scss). Form: timings span orders of magnitude, so
engine comparisons are dot plots on a log axis, with genomeblocks in the
module's colour and every other engine in grey (emphasis, not a categorical
palette). Every chart has a native hover title per mark and a table twin.

The first section is the table of version 3 measurements (``sec_v3``), built
from intervals.json, loci_api.json and genes_api.json. The sections after it
are built from loci.json, genes.json and import.json, and each names the
genomeblocks version its file was measured with.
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

# The packages named on the last line of the page (the ones common.env_info records).
PACKAGES = ("genomeblocks", "numpy", "scipy", "pandas", "polars", "pyarrow", "narwhals", "pybigtools",
            "pyranges", "bioframe", "intervaltree", "bedtools")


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
    """False for a row that times a genomeblocks engine or call that is gone. Results files of 2.0
    still hold such rows: the cgranges / ncls engines, the parser choices of Genes.read, the
    annotation engines and Genes.nearest_genes."""
    e, s = str(r.get("engine") or ""), str(r.get("step") or "")
    if e.startswith("genomeblocks") and any(k in e for k in ("cgranges", "ncls")):
        return False
    if s.startswith("annotations (") and s != "annotations (genomeblocks)":
        return False
    return not (s.endswith("parser)") or s == "nearest_genes")


def load(name):
    p = RES / f"{name}.json"
    if not p.exists():
        return None
    d = json.loads(p.read_text())
    d["rows"] = [r for r in d["rows"] if _current(r)]
    return d


def version(d) -> str:
    return d.get("env", {}).get("versions", {}).get("genomeblocks") or "?"


def _vkey(v: str):
    return tuple(int(x) for x in re.findall(r"\d+", v))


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
    "genomeblocks (numpy point index)": "genomeblocks",
}


def short(name: str) -> str:
    return SHORT.get(name, name)


def is_gb(name: str) -> bool:
    return name.lower().startswith("genomeblocks")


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
        if r["op"] in ("intersect", "merge", "read") and r["engine"] not in engines:
            engines.append(r["engine"])
    trows = []
    for op in ("intersect", "merge", "read"):
        for e in engines:
            vals = {r["n"]: r["seconds"] for r in rows if r["op"] == op and r["engine"] == e}
            if vals:
                trows.append([op, escape(e)] + [ftime(vals.get(n)) if n in vals else "–" for n in sizes])
    md.append('<details class="gb-table"><summary>All Loci timings</summary><table><thead><tr><th>op</th><th>engine</th>'
              + "".join(f"<th>n = {fnum(n)}</th>" for n in sizes) + "</tr></thead><tbody>"
              + "".join("<tr>" + "".join(f"<td>{c}</td>" for c in r) + "</tr>" for r in trows)
              + "</tbody></table></details>\n")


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


# The statements of bench_import.STMTS that time a current public name. Older files label a statement
# with what it pulled in, as in "+ Loci (...)": the part in brackets is dropped.
IMPORT_ROWS = ("import genomeblocks", "+ Locus", "+ Loci", "+ Genes", "+ Pairs", "+ Chain", "+ every public name")


def sec_import(md, tl):
    d = load("import")
    if not d:
        return
    heading(md, d, "Import cost", ".sec-navy #import")
    base = next((r["seconds"] for r in d["rows"] if r["stmt"] == "python -c pass"), 0)
    rows = [(r["stmt"].split(" (")[0], r["seconds"], True, "") for r in d["rows"]]
    rows = [r for r in rows if r[0] in IMPORT_ROWS]
    loci = next((s for k, s, _, _ in rows if k == "+ Loci"), None)
    if loci:
        md.append(f"`import genomeblocks` is lazy. `from genomeblocks import Loci` costs **{ftime(loci)}** on top "
                  f"of starting Python ({ftime(base)})."
                  + (f" In {version(d)} that import also loaded the analysis modules of 2.x, which version 3 does not ship."
                     if _vkey(version(d)) < (3,) else "") + "\n")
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
            r = pick(d, part="pairs", case=case, assemblies="one Assembly", method=method)
            if r:
                out.append(("Loci", method, f"{r['n']:,} × {r['m']:,} rows",
                            f"{ftime(r['seconds'])} (first call: {ftime(r['first_call'])})", "bench_loci_api.py"))
        r = pick(d, part="windows", case="5,000 bp window as a Locus")
        if r:
            out.append(("Loci", "overlap_rows, 5 kb window as a Locus", f"{r['rows']:,} rows",
                        f"{ftime(r['microseconds_per_query'] * 1e-6)} per query", "bench_loci_api.py"))
    d = load("genes_api")
    if d:
        m = d.get("meta", {})
        for r in d["rows"]:
            if r["step"] == "Genes.read":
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
    md.append("| part | operation | data | time | script |")
    md.append("|---|---|---|---|---|")
    md.extend(f"| {b} | {escape(op)} | {escape(data)} | {t} | `{s}` |" for b, op, data, t, s in rows)
    md.append("")


def build():
    md, tl, versions = [], [], []
    sec_v3(md, tl)
    for s in (sec_loci, sec_genes, sec_import):
        n, SECTION_VERSION[0] = len(tl), None
        s(md, tl)
        v = SECTION_VERSION[0]
        if v and v not in versions:
            versions.append(v)
        tl[n:] = [(a, b, f"{c} (genomeblocks {v})", k) for a, b, c, k in tl[n:]]
    env = next((load(n)["env"] for n in ("loci", "genes", "import") if load(n)), {})
    v = env.get("versions", {})
    gbv = v.get("genomeblocks", "")
    vtxt = ", ".join(f"{k} {v[k]}" for k in PACKAGES if v.get(k))
    versions = sorted(versions, key=_vkey)
    vlist = ", ".join(versions[:-1]) + (" and " if len(versions) > 1 else "") + (versions[-1] if versions else "")
    older = (f"\nThe sections after it are older and were measured with genomeblocks {vlist}." if versions else "")
    head = f"""---
title: Benchmarks
layout: default
nav_order: 9
permalink: /benchmarks/
---

# Benchmarks
{{: .no_toc }}

How fast the building blocks of genomeblocks are, next to the tools people
would otherwise use. Each section says which genomeblocks version its numbers
were measured with. The first section holds the measurements made on the
version 3 code.{older}
Every speed comparison first checks that the tools return the same answer.
Timings are medians of 3–5 runs after a warm-up unless a section says otherwise.
{{: .fs-5 .fw-300 }}

<p class="gb-env">{escape(env.get('cpu', ''))} · {env.get('cores', '?')} cores · {env.get('mem_gb', 0):.0f} GB RAM ·
Python {escape(env.get('python', ''))} · benchmarks ran one at a time</p>

{tiles(tl)}

1. TOC
{{:toc}}

"""
    tail = f"""
## Reproduce
{{: .sec-navy #reproduce }}

```bash
cd benchmarks
python make_data.py            # synthetic hg38-shaped peak sets, seeded
PY=python ./run_all.sh         # bench_import and bench_loci, then this page
python build_site.py           # this page alone, docs/benchmarks/index.md
```

`bench_loci.py` and `bench_import.py` write the Loci and Import cost sections.
They run on the synthetic peaks of `make_data.py`, which are laid out on the
real hg38 chromosome sizes. `bench_loci.py` finds bedtools on `PATH` and times
intervaltree when it is installed.

`bench_intervals.py`, `bench_loci_api.py` and `bench_genes_api.py` make the
Version 3 table. They are run by name, as in `./run_all.sh intervals`.
`GB_BENCH_REAL` names a folder of real interval tables and `GB_BENCH_GTF` a
gene annotation. Version 3 replaced the script of the Genes section with
`bench_genes_api.py`.

<p class="gb-env">The genomeblocks {escape(gbv)} runs used {escape(vtxt)}.</p>
"""
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(head + "\n".join(md) + tail)
    print(f"[site] {OUT}")


if __name__ == "__main__":
    build()

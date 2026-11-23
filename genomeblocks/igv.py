"""Shareable genome browser: one self-contained HTML file (igv.js + embedded data).

The reader only needs a web browser: no install, no server, no data files.
Every track is embedded in the page as a gzipped data URI, and igv.js
(the JavaScript IGV) draws it. The page opens on a list of regions to look
at, each a one-click button; users can still type any locus or gene name.

    >>> from genomeblocks import igv_html
    >>> igv_html("share.html", regions=["chr8:127.7-128.0 Mb", ...],
    ...          loci={"CREs": cre}, genes=genes, signal={"ATAC": "atac.bw"},
    ...          architecture=A, title="MYC enhancer hubs")

Size is the only limit: signal and loops are embedded for the listed
regions only (± ``flank``), interval tracks and genes for the whole genome.
The returned dict gives the size of every track.
"""
from __future__ import annotations

import base64
import gzip
import html
import json
import os
import re
import warnings

import numpy as np

from .genes import Genes
from .genome import _check_names
from .loci import STRANDS, Loci
from .locus import Locus

IGV_VERSION = "3.8.9"
IGV_CDN = f"https://cdn.jsdelivr.net/npm/igv@{IGV_VERSION}/dist/igv.min.js"
_PALETTE = ["#1f6f8b", "#d1495b", "#2a9d8f", "#e9a03b", "#6a4c93", "#577590"]
_NEXT_LOCUS = re.compile(r"\s+(?=[^\s:]+:)")          # whitespace before the next 'chrom:'


def _uri(text: str) -> str:
    return "data:application/gzip;base64," + base64.b64encode(gzip.compress(text.encode(), 9)).decode()


def _loci_of(region) -> list:
    """The loci of one region: a Locus, or a string holding one or two (``'chr1:… chr7:…'``)."""
    if isinstance(region, Locus):
        return [Locus.parse(region)]
    if isinstance(region, str):
        return [Locus.parse(part) for part in _NEXT_LOCUS.split(region.strip())]
    raise TypeError(f"a region is a string ('chr1:1,000-2,000', two loci for a split view) or a Locus, "
                    f"not {type(region).__name__}; build Locus(chrom, start, end)")


def _locus_text(loci) -> str:
    """igv.js locus string, 1-based: ``chr1:1001-2000`` (two loci joined by a space)."""
    return " ".join(f"{x.chrom}:{x.start + 1}-{x.end}" for x in loci)


def _used_names(L: Loci) -> list:
    names = L.genome.names
    used = np.flatnonzero(np.bincount(L.codes, minlength=len(names))) if len(L) else []
    return [names[c] for c in used]


def _bed_loci(L: Loci) -> str:
    """BED6, name = uid, score 0."""
    return "\n".join(f"{c}\t{s}\t{e}\t{n}\t0\t{d}" for c, s, e, n, d in
                     zip(L.chroms, L.starts.tolist(), L.ends.tolist(), L.uid, STRANDS[L.strands]))


def _bedgraph(label, bw, windows, bin_size, names) -> str:
    """Mean signal in ``bin_size`` bins over the windows (clipped to the chromosome), as
    bedGraph text without the zero bins. ``names`` (the regions' and the interval tracks'
    chromosomes) are checked against the file: another naming style raises; windows on a
    chromosome the file lacks are left out with one warning."""
    from .backends.bigwig import open_bigwig
    out = []
    h = open_bigwig(bw)
    try:
        sizes = h.chroms()
        _check_names(names, sizes)
        lacking = list(dict.fromkeys(c for c, _, _ in windows if c not in sizes))
        if lacking:
            warnings.warn(f"signal track {label!r}: the bigWig lacks {', '.join(lacking[:3])}"
                          f"{', ...' if len(lacking) > 3 else ''}; those windows are left out",
                          UserWarning, stacklevel=3)
        for c, a, b in windows:
            if c not in sizes:
                continue
            b = min(b, sizes[c])
            n = max(1, (b - a) // bin_size)
            v = h.stats_array(c, a, a + n * bin_size, n_bins=n, stat="mean", missing=0.0)
            edges = a + np.arange(n + 1) * bin_size
            out += [f"{c}\t{s}\t{e}\t{x:.3g}" for s, e, x in zip(edges[:-1].tolist(), edges[1:].tolist(), v.tolist())
                    if x > 0]
    finally:
        if h is not bw:
            h.close()
    return "\n".join(out)


def _bigwig_sizes(signal) -> dict:
    """Chromosome sizes declared by the bigWig tracks (the union; the largest wins)."""
    from .backends.bigwig import open_bigwig
    sizes = {}
    for sig in signal.values():
        h = open_bigwig(sig)
        try:
            for c, n in h.chroms().items():
                sizes[c] = max(sizes.get(c, 0), int(n))
        finally:
            if h is not sig:
                h.close()
    return sizes


def _extent_sizes(tables, windows, flank) -> dict:
    """Chromosome sizes guessed from the interval tables (last end + flank) and the windows."""
    sizes = {}
    for L in tables:
        if not len(L):
            continue
        names = L.genome.names
        last = np.full(len(names), -1, np.int64)
        np.maximum.at(last, L.codes, L.ends)
        for c in np.flatnonzero(last >= 0).tolist():
            sizes[names[c]] = max(sizes.get(names[c], 0), int(last[c]) + flank)
    for c, _, b in windows:
        sizes[c] = max(sizes.get(c, 0), int(b))
    return sizes


def _interact(A, windows, score) -> str:
    """Edges with at least one end in a window, as BEDPE (score = ``A.ep[score]``)."""
    L = A.loci
    keep = np.zeros(A.n_links, bool)
    for c, a, b in windows:
        code = L.genome.code.get(c)
        if code is None:
            continue
        inw = (L.codes == code) & (L.ends > a) & (L.starts < b)
        keep |= inw[A.src] | inw[A.tgt]
    s, t = A.src[keep], A.tgt[keep]
    w = np.asarray(A.ep[score])[keep]
    ch, st, en = L.chroms, L.starts, L.ends
    return "\n".join(
        f"{ch[i]}\t{st[i]}\t{en[i]}\t{ch[j]}\t{st[j]}\t{en[j]}\t.\t{x:.3g}"
        for i, j, x in zip(s.tolist(), t.tolist(), w.tolist()))


def igv_html(path, *, regions, loci=None, genes=None, signal=None, architecture=None, score: str = "w",
             chrom_sizes=None, genome_id: str | None = None, flank: int = 250_000, bin_size: int = 50,
             title: str = "Genome browser", subtitle: str | None = None, notes=None, igv_js: str = "cdn",
             standalone: bool = True) -> dict:
    """Write a single HTML file that opens an IGV browser on ``regions``.

    Args:
        regions: region strings or Locus objects, one button each; the page opens on the
            first. A string holding two regions ('chr1:… chr7:…') opens them side by side
            (a trans loop). Tuples are not regions.
        loci: {track name: Loci}, embedded genome-wide as BED (name = uid).
        genes: a Genes, one BED12 line per gene (``Genes.to_bed12``), searchable.
        signal: {track name: bigWig path, handle or pybigtools reader}, mean per
            ``bin_size`` bin around ``regions`` (± ``flank``) only.
        architecture: an Architecture; edges touching ``regions`` (± ``flank``) as arcs.
        score: edge column drawn as arc height (the raw-contact ``w``; ``n`` after
            ``Architecture.normalize``).
        chrom_sizes: {chrom: length}; default: the extent of the interval tables
            (last end + ``flank``) and of the regions, overridden by the sizes the
            bigWigs declare.
        genome_id: e.g. 'hg38' to use igv.js's hosted genome (sequence, ideogram)
            instead of embedded chromosome sizes. Needs internet.
        notes: {str(region): one-line note} shown on the region's button.
        igv_js: 'cdn' (igv.js from jsDelivr), the path of a local igv.min.js to embed
            (~1.5 MB; the file then works offline), or any other script URL.
        standalone: a full HTML document (False: page content only, for hosts that add
            their own <html>/<head>).
    Returns:
        {track name: data-URI length in characters, "total": page length}.
    """
    from .architecture import Architecture
    loci = dict(loci or {})
    for name, L in loci.items():
        if not isinstance(L, Loci):
            raise TypeError(f"loci[{name!r}] is a {type(L).__name__}, not a Loci; build one with "
                            f"Loci.make(path) or Loci.from_frame(df)")
    if genes is not None and not isinstance(genes, Genes):
        raise TypeError(f"genes is a {type(genes).__name__}, not a Genes; build one with Genes.make(path)")
    if architecture is not None:
        if not isinstance(architecture, Architecture):
            raise TypeError(f"architecture is a {type(architecture).__name__}, not an Architecture; "
                            f"build one with Architecture.make(loci, pairs)")
        if score not in architecture.ep:
            raise KeyError(f"score {score!r} is not an edge column of the architecture; its edge columns: "
                           f"{', '.join(map(str, architecture.ep)) or 'none'}")
    signal = dict(signal or {})
    regions = list(regions)
    region_loci = [_loci_of(r) for r in regions]
    windows = [(x.chrom, max(0, x.start - flank), x.end + flank) for rl in region_loci for x in rl]
    names = list(dict.fromkeys([c for c, _, _ in windows] + [n for L in loci.values() for n in _used_names(L)]))
    tracks, sizes = [], {}

    def add(name, text, cfg):
        uri = _uri(text)
        sizes[name] = len(uri)
        tracks.append({"name": name, "url": uri, **cfg})

    k = 0
    for name, sig in signal.items():
        add(name, _bedgraph(name, sig, windows, bin_size, names),
            {"type": "wig", "format": "bedgraph", "color": _PALETTE[k % len(_PALETTE)], "height": 60,
             "autoscale": True})
        k += 1
    for name, L in loci.items():
        add(name, _bed_loci(L), {"type": "annotation", "format": "bed", "displayMode": "SQUISHED",
                                 "color": _PALETTE[k % len(_PALETTE)], "height": 30})
        k += 1
    if architecture is not None:
        add(f"loops ({score})", _interact(architecture, windows, score),
            {"type": "interact", "format": "bedpe", "color": "#d1495b", "arcType": "nested",
             "height": 120, "showBlocks": True})
    if genes is not None:
        add("genes", genes.to_bed12(), {"type": "annotation", "format": "bed", "displayMode": "EXPANDED",
                                        "searchable": True, "color": "#333333", "height": 120})

    cfg = {"locus": _locus_text(region_loci[0]) if region_loci else None,
           "tracks": tracks, "showSampleNames": False, "showChromosomeWidget": True}
    if genome_id:
        cfg["genome"] = genome_id
        cs = None
    else:
        if chrom_sizes is None:
            tables = list(loci.values()) + ([architecture.loci] if architecture is not None else [])
            chrom_sizes = {**_extent_sizes(tables, windows, flank), **_bigwig_sizes(signal)}
        cs = "\n".join(f"{c}\t{int(n)}" for c, n in chrom_sizes.items())
        # chromosome sizes only (no sequence). igv.js 3.8.9 mishandles a data URI
        # here, so the page hands them over as an in-memory File instead.
        cfg["reference"] = {"id": "custom", "name": title, "format": "chromsizes"}

    notes = notes or {}
    buttons = "".join(
        f'<button type="button" class="go" data-locus="{html.escape(_locus_text(rl))}">'
        f'<span class="lbl">{html.escape(str(r))}</span>'
        f'{"<span class=note>" + html.escape(notes[str(r)]) + "</span>" if str(r) in notes else ""}</button>'
        for r, rl in zip(regions, region_loci))
    if igv_js != "cdn" and os.path.isfile(igv_js):
        with open(igv_js) as f:
            script = f"<script>{f.read()}</script>"
    else:
        script = f'<script src="{IGV_CDN if igv_js == "cdn" else igv_js}"></script>'

    page = _PAGE.format(title=html.escape(title), buttons=buttons, script=script,
                        config=json.dumps(cfg), n_regions=len(regions), sizes=json.dumps(cs),
                        sub=html.escape(subtitle) if subtitle else "",
                        tracks=", ".join(t["name"] for t in tracks))
    if not standalone:
        page = re.sub(r"<!doctype html>\s*<html[^>]*>\s*<head>|</head>\s*<body>|</body>\s*</html>\s*$", "", page)
        page = re.sub(r'<meta [^>]*>\s*', "", page)
    with open(path, "w") as f:
        f.write(page)
    sizes["total"] = len(page)
    return sizes


_PAGE = """<!doctype html>
<html lang="en"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1, viewport-fit=cover">
<title>{title}</title>
<style>
:root {{ --bg:#f6f4e8; --surface:#fbfaf4; --ink:#1e1e1e; --ink2:#52514b; --rule:#e1dcc5; --brand:#003552; --hl:#e8eff4; }}
@media (prefers-color-scheme: dark) {{ :root:not([data-theme="light"]) {{ --bg:#1b1b1a; --surface:#232220; --ink:#f2f0e6; --ink2:#c7c3b1; --rule:#3a3935; --brand:#8cc3e8; --hl:#1d2a33; color-scheme:dark; }} }}
:root[data-theme="dark"] {{ --bg:#1b1b1a; --surface:#232220; --ink:#f2f0e6; --ink2:#c7c3b1; --rule:#3a3935; --brand:#8cc3e8; --hl:#1d2a33; color-scheme:dark; }}
* {{ box-sizing:border-box; }}
body {{ margin:0; background:var(--bg); color:var(--ink); font:15px/1.5 system-ui, -apple-system, "Segoe UI", sans-serif; }}
.wrap {{ max-width:1280px; margin:0 auto; padding-inline:16px; padding-block:18px 40px; display:grid; gap:14px; }}
h1 {{ font-size:22px; margin:0; color:var(--brand); text-wrap:balance; }}
.sub {{ color:var(--ink2); font-size:14px; margin:0; }}
.layout {{ display:grid; grid-template-columns:260px minmax(0,1fr); gap:14px; align-items:start; }}
@media (max-width:820px) {{ .layout {{ grid-template-columns:1fr; }} }}
.regions {{ display:grid; gap:6px; align-content:start; }}
.regions h2 {{ font-size:12px; letter-spacing:.06em; text-transform:uppercase; color:var(--ink2); margin:0 0 2px; }}
button.go {{ text-align:left; display:grid; gap:2px; background:var(--surface); color:var(--ink); border:1px solid var(--rule);
  border-radius:8px; padding:8px 10px; cursor:pointer; font:inherit; font-size:13.5px; }}
button.go .note {{ font-size:12px; color:var(--ink2); }}
button.go:hover, button.go:focus-visible {{ border-color:var(--brand); outline:none; }}
button.go[aria-pressed="true"] {{ background:var(--hl); border-color:var(--brand); }}
#igv {{ background:#fff; border:1px solid var(--rule); border-radius:8px; padding:6px; min-height:420px; min-width:0; overflow-x:auto; }}
.help {{ font-size:13px; color:var(--ink2); }}
</style></head>
<body><div class="wrap">
<h1>{title}</h1>
<p class="sub">{sub} Click a region on the left, or type a locus or gene name in the search box. Drag to pan, double-click to zoom. Tracks: {tracks}.</p>
<div class="layout">
  <nav class="regions" aria-label="Regions"><h2>Regions to look at ({n_regions})</h2>{buttons}
    <p class="help">All data is inside this one file: nothing to install, nothing to upload.</p></nav>
  <div id="igv"></div>
</div></div>
{script}
<script>
const CONFIG = {config};
const SIZES = {sizes};
if (SIZES) CONFIG.reference.fastaURL = new File([SIZES], "genome.chrom.sizes");
igv.createBrowser(document.getElementById("igv"), CONFIG).then(b => {{
  window.browser = b;
  const btns = document.querySelectorAll("button.go");
  btns.forEach((x, i) => {{
    if (i === 0) x.setAttribute("aria-pressed", "true");
    x.addEventListener("click", () => {{
      btns.forEach(y => y.setAttribute("aria-pressed", "false"));
      x.setAttribute("aria-pressed", "true");
      b.search(x.dataset.locus);
    }});
  }});
  document.body.dataset.ready = "1";
}}).catch(e => {{ document.getElementById("igv").textContent = "Could not start the viewer: " + e; document.body.dataset.ready = "error"; }});
</script>
</body></html>
"""

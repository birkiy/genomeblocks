"""Genes: three record tables pointing by row into three tables of distinct intervals.

    genes        one record per gene_id    (gene_id, gene_name, gene_type, strand; span, tss)
    transcripts  one record per transcript (transcript_id; gene, span, tss)
    links        one record per exon / CDS / UTR of one transcript (kind, exon_number; transcript, feature)

    spans        Loci: distinct gene and transcript bodies
    tss          Loci: distinct 1-bp starts of gene records and transcripts
    features     Loci: distinct exon / CDS / UTR intervals

The records are :class:`~genomeblocks._props.Props` of read-only numpy
columns; the intervals are :class:`~genomeblocks.Loci` on one Assembly, in the
same 0-based half-open coordinates as every other table (a GTF's 1-based
start becomes ``start - 1``). Records point to intervals and to each other
by row number (``G.spans[G.genes.span[g]]`` is a gene's body,
``G.transcripts.gene[k]`` the gene row of transcript ``k``), so isoforms
that share an exon share one ``features`` row and every interval computation
runs once per distinct interval. A ``Genes`` is immutable:
``select_isoforms``, ``take`` and ``overlaps`` return new objects.
"""
from __future__ import annotations

import re
import warnings
from typing import Optional

import numpy as np

from ._props import Props, freeze
from ._table import FrameTable
from .assembly import Assembly
from .loci import STRANDS, Loci
from .locus import Locus

KINDS = ("exon", "CDS", "5UTR", "3UTR", "UTR")
_FEATURE = {"exon": 0, "CDS": 1, "five_prime_UTR": 2, "three_prime_UTR": 3, "UTR": 4,
            "five_prime_utr": 2, "three_prime_utr": 3, "utr": 4}      # GENCODE and Ensembl spellings
_GTF_KIND = np.array(["exon", "CDS", "five_prime_UTR", "three_prime_UTR", "UTR"], dtype=object)
LABELS = np.array(["Intergenic", "Intronic", "Exonic", "3UTR", "5UTR", "Promoter-TSS"], dtype=object)

# record tables: required columns, index columns (frozen keys) and column dtypes
_NEED = {"genes": ("gene_id", "gene_name", "gene_type", "strand", "span", "tss"),
         "transcripts": ("transcript_id", "gene", "span", "tss"),
         "links": ("transcript", "feature", "kind", "exon_number")}
_INDEX = {"genes": ("span", "tss"), "transcripts": ("gene", "span", "tss"), "links": ("transcript", "feature")}
_DTYPE = {"gene_id": object, "gene_name": object, "gene_type": object, "transcript_id": object,
          "strand": np.int8, "kind": np.int8, "exon_number": np.int32, "canonical": np.int64,
          "span": np.int64, "tss": np.int64, "gene": np.int64, "transcript": np.int64, "feature": np.int64,
          "tss_score": np.float64, "tss_support": bool}
_FORMAT = "genomeblocks.Genes/3"
# the gene_id version rule: a trailing .N goes, a following _PAR_Y stays, any case
_VERSION = re.compile(r"\.\d+(_PAR_Y)?$", re.IGNORECASE)
_NOT_LOCI = "build one with Loci.read / Loci.from_frame"


def tss_base(starts, ends, strands) -> np.ndarray:
    """0-based TSS position: start on '+' (and unstranded), end - 1 on '-'."""
    return np.where(np.asarray(strands) == 2, np.asarray(ends) - 1, np.asarray(starts))


def _unversion(x: str) -> str:
    return _VERSION.sub(r"\1", x)


# ── GTF / GFF3 parsing (polars) ─────────────────────────────────────────────

def _gff_columns(path):
    """Columns 1, 3, 4, 5, 7, 9 of a GTF / GFF3 as strings: chrom, feature, start, end, strand, attr.

    Selected by position and named afterwards: polars names headerless columns
    differently across versions (``column_1`` before 2.0, ``column_0`` from 2.0)
    and 2.0 wants ``new_columns`` to cover every column of the file."""
    import polars as pl
    df = pl.read_csv(path, separator="\t", comment_prefix="#", has_header=False,
                     columns=[0, 2, 3, 4, 6, 8], quote_char=None, infer_schema_length=0)
    df.columns = ["chrom", "feature", "start", "end", "strand", "attr"]
    return df


def _gtf_frame(path, keys):
    """GTF -> polars frame: chrom, feature, start, end, strand + one column per attribute."""
    import polars as pl
    pats = {k: rf'(?:^|;\s*){k} "?([^";]*)"?' for k in keys}
    df = _gff_columns(path)
    return df.with_columns([pl.col("start").cast(pl.Int64), pl.col("end").cast(pl.Int64)]
                           + [pl.col("attr").str.extract(p, 1).alias(k) for k, p in pats.items()]
                           ).drop("attr").with_row_index("line")


def _is_gff3(path) -> bool:
    """GFF3 by extension, else by sniffing the attribute column (key=value vs key "value")."""
    name = str(path).lower().removesuffix(".gz")
    if name.endswith((".gff3", ".gff")):
        return True
    if name.endswith(".gtf"):
        return False
    import gzip
    op = gzip.open if str(path).endswith(".gz") else open
    with op(path, "rt") as f:
        for line in f:
            if line.startswith("#") or not line.strip():
                continue
            attr = line.rstrip("\n").split("\t")[-1]
            return "=" in attr and '"' not in attr
    return False


def _gff3_frame(path, name_k, type_k):
    """GFF3 -> the same frame _gtf_frame returns. Links follow ID/Parent; gene_id,
    transcript_id, gene_name and gene_type attributes are used when present
    (GENCODE), otherwise ID / Name / biotype (Ensembl, RefSeq)."""
    import inspect

    import polars as pl

    def attr(k):
        return pl.col("attr").str.extract(rf"(?:^|;){k}=([^;]*)", 1)

    def strip(c):
        return c.str.replace(r"^(gene|transcript):", "")
    df = _gff_columns(path)
    df = df.with_columns(pl.col("start").cast(pl.Int64), pl.col("end").cast(pl.Int64),
                         attr("ID").alias("ID"), attr("Parent").alias("Parent"),
                         attr("gene_id").alias("a_gene_id"), attr("transcript_id").alias("a_tx_id"),
                         pl.coalesce(attr("exon_number"), attr("rank")).alias("exon_number"),
                         pl.coalesce(attr(name_k), attr("Name")).alias("a_name"),
                         pl.coalesce(attr(type_k), attr("biotype"), attr("gene_biotype")).alias("a_type")
                         ).with_row_index("line")
    feats = list(_FEATURE)
    genes = (df.filter(pl.col("Parent").is_null() & pl.col("ID").is_not_null()
                       & ~pl.col("feature").is_in(feats + ["chromosome", "region", "scaffold"]))
             .with_columns(pl.coalesce("a_gene_id", strip(pl.col("ID"))).alias("gene_id")))
    gid = genes.select(pl.col("ID").alias("Parent"), "gene_id", pl.col("a_name").alias("g_name"),
                       pl.col("a_type").alias("g_type"))
    tx = (df.filter(pl.col("Parent").is_not_null() & ~pl.col("feature").is_in(feats))
          .join(gid, on="Parent", how="inner", maintain_order="left")
          .with_columns(pl.coalesce("a_tx_id", strip(pl.col("ID"))).alias("transcript_id")))
    txid = tx.select(pl.col("ID").alias("Parent"), pl.col("transcript_id").alias("t_id"),
                     pl.col("gene_id").alias("t_gene"), "g_name", "g_type")
    ft = df.filter(pl.col("feature").is_in(feats)).with_columns(pl.col("Parent").str.split(","))
    kw = {"empty_as_null": True} if "empty_as_null" in inspect.signature(ft.explode).parameters else {}
    ft = ft.explode("Parent", **kw).join(txid, on="Parent", how="inner", maintain_order="left")
    out = [
        genes.select("line", "chrom", pl.lit("gene").alias("feature"), "start", "end", "strand", "gene_id",
                     pl.lit(None, pl.Utf8).alias("transcript_id"), pl.col("a_name").alias(name_k),
                     pl.col("a_type").alias(type_k), "exon_number"),
        tx.select("line", "chrom", pl.lit("transcript").alias("feature"), "start", "end", "strand", "gene_id",
                  "transcript_id", pl.col("g_name").alias(name_k), pl.col("g_type").alias(type_k), "exon_number"),
        ft.select("line", "chrom", "feature", "start", "end", "strand", pl.col("t_gene").alias("gene_id"),
                  pl.col("t_id").alias("transcript_id"), pl.col("g_name").alias(name_k),
                  pl.col("g_type").alias(type_k), "exon_number"),
    ]
    return pl.concat(out).sort("line")


# ── records -> six tables ───────────────────────────────────────────────────

def _distinct(codes, starts, ends, strands, assembly):
    """Distinct intervals as a Loci (rows in order of first use) + the row of every input interval.

    One lexsort over (code, start, end, strand); lexsort is stable, so the
    first row of each run is the interval's first use in input order."""
    n = len(starts)
    if n == 0:
        return Loci(assembly=assembly), np.zeros(0, np.int64)
    o = np.lexsort((strands, ends, starts, codes))
    c, s, e, t = codes[o], starts[o], ends[o], strands[o]
    new = np.empty(n, bool)
    new[0] = True
    new[1:] = (c[1:] != c[:-1]) | (s[1:] != s[:-1]) | (e[1:] != e[:-1]) | (t[1:] != t[:-1])
    group = np.cumsum(new) - 1
    first = o[new]                                      # input row of each interval's first use
    by_use = np.argsort(first)
    rank = np.empty(len(first), np.int64)
    rank[by_use] = np.arange(len(first))
    row = np.empty(n, np.int64)
    row[o] = rank[group]
    keep = first[by_use]
    return Loci(codes[keep], starts[keep], ends[keep], strands[keep], assembly=assembly), row


def _resolve_generic_utr(kind, ltx, fs, fe, ft, n_tx):
    """Ensembl-style 'UTR' links (kind 4): 5' if before the transcript's first CDS base,
    5' as well when the transcript has no CDS. ``kind`` is updated in place (still unfrozen)."""
    generic = np.flatnonzero(kind == 4)
    if not len(generic):
        return
    is_cds = kind == 1
    big = np.iinfo(np.int64).max
    cds_start = np.full(n_tx, big)
    np.minimum.at(cds_start, ltx[is_cds], fs[is_cds])
    cs = cds_start[ltx[generic]]
    plus = ft[generic] != 2
    before = fe[generic] <= cs
    kind[generic] = np.where(cs == big, 2, np.where(plus, np.where(before, 2, 3), np.where(before, 3, 2)))


def _assemble(assembly, g, t, f):
    """The six tables from per-record arrays.

    ``g`` / ``t`` / ``f`` hold ``code, start, end, strand`` per gene / transcript /
    link plus their record columns (``f['transcript']`` = transcript row). Bodies,
    starts and feature intervals are made distinct; each record keeps its row."""
    ng = len(g["start"])
    codes = np.concatenate([g["code"], t["code"]]).astype(np.int32, copy=False)
    strands = np.concatenate([g["strand"], t["strand"]]).astype(np.int8, copy=False)
    spans, span = _distinct(codes, np.concatenate([g["start"], t["start"]]).astype(np.int64, copy=False),
                            np.concatenate([g["end"], t["end"]]).astype(np.int64, copy=False), strands, assembly)
    pos = np.concatenate([tss_base(g["start"], g["end"], g["strand"]),
                          tss_base(t["start"], t["end"], t["strand"])]).astype(np.int64, copy=False)
    tss, tss_row = _distinct(codes, pos, pos + 1, strands, assembly)
    kind = np.asarray(f["kind"], np.int8).copy()
    fs, fe = np.asarray(f["start"], np.int64), np.asarray(f["end"], np.int64)
    fst = np.asarray(f["strand"], np.int8)
    ltx = np.asarray(f["transcript"], np.int64)
    _resolve_generic_utr(kind, ltx, fs, fe, fst, len(t["start"]))
    features, feature = _distinct(np.asarray(f["code"], np.int32), fs, fe, fst, assembly)
    genes = {"gene_id": g["gene_id"], "gene_name": g["gene_name"], "gene_type": g["gene_type"],
             "strand": g["strand"], "span": span[:ng], "tss": tss_row[:ng]}
    transcripts = {"transcript_id": t["transcript_id"], "gene": t["gene"], "span": span[ng:],
                   "tss": tss_row[ng:]}
    links = {"transcript": ltx, "feature": feature, "kind": kind, "exon_number": f["exon_number"]}
    return genes, transcripts, links, spans, tss, features


def _from_records(df, assembly):
    """Six tables from a polars frame of GTF records (columns line, chrom, feature,
    start (0-based), end, strand, gene_id, transcript_id, gene_name, gene_type,
    exon_number), the builder shared by ``read`` and ``from_frame``."""
    import polars as pl
    chroms = df["chrom"].unique(maintain_order=True).to_list()
    codes = assembly.encode(chroms).tolist()
    df = df.with_columns(
        pl.col("chrom").replace_strict(chroms, codes, return_dtype=pl.Int32).alias("code"),
        pl.col("strand").fill_null(".").replace_strict([".", "+", "-"], [0, 1, 2], default=0,
                                                       return_dtype=pl.Int8).alias("s"),
        pl.col("feature").replace_strict(list(_FEATURE), list(_FEATURE.values()), default=-1,
                                         return_dtype=pl.Int8).alias("kind"))
    has_id = pl.col("gene_id").is_not_null()
    genes = (df.filter((pl.col("feature") == "gene") & has_id).unique("gene_id", keep="first", maintain_order=True)
             .with_columns(pl.col("gene_name").fill_null(pl.col("gene_id")), pl.col("gene_type").fill_null("")))
    tx = df.filter((pl.col("feature") == "transcript") & has_id)
    orphan = (tx.join(genes.select("gene_id"), on="gene_id", how="anti", maintain_order="left")
              .unique("gene_id", keep="first", maintain_order=True)
              .with_columns(pl.col("gene_id").alias("gene_name"), pl.lit("").alias("gene_type")))
    genes = pl.concat([genes, orphan.select(genes.columns)]).with_row_index("gene_row")
    tx = (tx.join(genes.select("gene_id", "gene_row"), on="gene_id", how="left", maintain_order="left")
          .with_row_index("tx_row"))
    ft = (df.filter(pl.col("kind") >= 0)
          .join(tx.select("gene_id", "transcript_id", "tx_row"), on=["gene_id", "transcript_id"],
                how="inner", maintain_order="left")
          .with_columns(pl.col("exon_number").cast(pl.Int32, strict=False).fill_null(0)))

    def num(f, c, dt):
        return f[c].to_numpy().astype(dt, copy=False)

    def obj(f, c):
        return f[c].to_numpy().astype(object, copy=False)

    g = {"code": num(genes, "code", np.int32), "start": num(genes, "start", np.int64),
         "end": num(genes, "end", np.int64), "strand": num(genes, "s", np.int8),
         "gene_id": obj(genes, "gene_id"), "gene_name": obj(genes, "gene_name"), "gene_type": obj(genes, "gene_type")}
    t = {"code": num(tx, "code", np.int32), "start": num(tx, "start", np.int64), "end": num(tx, "end", np.int64),
         "strand": num(tx, "s", np.int8), "transcript_id": obj(tx, "transcript_id"),
         "gene": num(tx, "gene_row", np.int64)}
    f = {"code": num(ft, "code", np.int32), "start": num(ft, "start", np.int64), "end": num(ft, "end", np.int64),
         "strand": num(ft, "s", np.int8), "transcript": num(ft, "tx_row", np.int64),
         "kind": num(ft, "kind", np.int8), "exon_number": num(ft, "exon_number", np.int32)}
    return _assemble(assembly, g, t, f)


def _tables_gff(path, assembly, name_k, type_k, chr_map):
    import polars as pl
    if _is_gff3(path):
        df = _gff3_frame(path, name_k, type_k)
    else:
        df = _gtf_frame(path, ("gene_id", "transcript_id", name_k, type_k, "exon_number"))
    df = df.rename({name_k: "gene_name", type_k: "gene_type"})
    if chr_map:
        df = df.with_columns(pl.col("chrom").replace(chr_map))
    df = df.with_columns(pl.col("start") - 1)                  # GTF is 1-based, closed
    return _from_records(df, assembly)


# ── UCSC genePred tables (refGene / ncbiRefSeq / knownGene) ────────────────

def _tables_ucsc(path, assembly, chr_map, keep_alt_contigs):
    import polars as pl
    layout = ("a UCSC genePred table: [bin] name chrom strand txStart txEnd cdsStart cdsEnd exonCount "
              "exonStarts exonEnds [...] (refGene, ncbiRefSeq, knownGene, genePredExt) or refFlat "
              "(geneName name chrom strand ...); for GTF / GFF3 use Genes.read()")
    try:          # every column as text, quotes not interpreted; only lines starting with '#' are skipped
        raw = pl.read_csv(path, separator="\t", has_header=False, comment_prefix="#", quote_char=None,
                          infer_schema_length=0)
    except pl.exceptions.PolarsError as e:
        raise ValueError(f"{path}: expected {layout}; {e}") from None
    raw.columns = [str(i) for i in range(raw.width)]
    ncol = raw.width

    def col(i):
        return raw[str(i)]

    # the strand column fixes the layout: it is column 2 (name chrom strand ...), 3 with a
    # leading bin column (bin name chrom strand ...) or 3 for refFlat (geneName name chrom strand ...)
    sc = next((i for i in range(min(4, ncol)) if col(i).is_in(["+", "-", "."]).fill_null(False).all()), None)
    if sc is None or sc < 2 or ncol < sc + 8:
        raise ValueError(f"{path}: expected {layout}")

    def ints(i):
        c = col(i)
        v = c.cast(pl.Int64, strict=False)
        if v.null_count():
            bad = c.filter(v.is_null()).head(1).to_list()
            raise ValueError(f"{path}: expected {layout}; column {i + 1} holds {bad[0]!r}, not an integer")
        return v.to_numpy()

    tx_s, tx_e = ints(sc + 1), ints(sc + 2)
    cds_s, cds_e = ints(sc + 3), ints(sc + 4)
    ints(sc + 5)                                                # exonCount: integer, else not a genePred
    with_bin = sc == 3 and bool(col(0).str.contains(r"^\d+$").fill_null(False).all())
    name = col(sc - 2).to_numpy().astype(object)
    chrom = col(sc - 1).to_numpy().astype(object)
    if chr_map:
        chrom = np.array([chr_map.get(c, c) for c in chrom], dtype=object)
    strand = col(sc).to_numpy().astype(object)
    ex_s = col(sc + 6).to_numpy().astype(object)
    ex_e = col(sc + 7).to_numpy().astype(object)
    if sc == 3 and not with_bin:                           # refFlat: the symbol comes first
        sym = col(0).fill_null("").to_numpy().astype(object)
    elif ncol >= sc + 13:                                   # genePredExt: score name2 cdsStartStat ...
        sym = col(sc + 9).fill_null("").to_numpy().astype(object)
    else:                                                   # knownGene and plain genePred: no symbol
        sym = name.copy()
    sym = np.where(sym == "", name, sym)
    # one gene per (symbol, chromosome); the first chromosome seen is the primary one
    first_chrom = {}
    gene_key = []
    keep = np.ones(len(raw), bool)
    for i, (s, c) in enumerate(zip(sym.tolist(), chrom.tolist())):
        p = first_chrom.setdefault(s, c)
        if c == p:
            gene_key.append(s)
        elif keep_alt_contigs:
            gene_key.append(f"{s}__{c}")
        else:
            gene_key.append(None)
            keep[i] = False
    gene_key = np.array(gene_key, dtype=object)
    rows = np.flatnonzero(keep)
    gk = gene_key[rows]
    uniq, inv = np.unique(gk.astype(str), return_inverse=True)
    inv = inv.ravel()
    first_row = np.full(len(uniq), len(rows))
    np.minimum.at(first_row, inv, np.arange(len(rows)))
    order = np.argsort(first_row)                        # genes in file order
    rank = np.empty(len(order), np.int64)
    rank[order] = np.arange(len(order))
    gene_of_tx = rank[inv]
    ng = len(uniq)
    gs = np.full(ng, np.iinfo(np.int64).max)
    ge = np.full(ng, np.iinfo(np.int64).min)
    np.minimum.at(gs, gene_of_tx, tx_s[rows])
    np.maximum.at(ge, gene_of_tx, tx_e[rows])
    grow = rows[first_row[order]]
    scode = np.where(strand == "+", 1, np.where(strand == "-", 2, 0)).astype(np.int8)
    tcode = assembly.encode(chrom[rows]) if len(rows) else np.zeros(0, np.int32)
    g = {"code": tcode[first_row[order]], "start": gs, "end": ge, "strand": scode[grow],
         "gene_id": uniq[order].astype(object), "gene_name": uniq[order].astype(object),
         "gene_type": np.full(ng, "", dtype=object)}
    # transcript ids: disambiguate repeats within a gene with __2, __3, ...
    tids = []
    seen = {}
    for k, t in zip(gene_of_tx.tolist(), name[rows].tolist()):
        key = (k, t)
        n = seen.get(key, 0) + 1
        seen[key] = n
        tids.append(t if n == 1 else f"{t}__{n}")
    t = {"code": tcode, "start": tx_s[rows], "end": tx_e[rows], "strand": scode[rows],
         "transcript_id": np.array(tids, dtype=object), "gene": gene_of_tx}
    # exons, then CDS / UTR pieces cut from them
    fs, fe, ft, fk, fn = [], [], [], [], []
    for k, i in enumerate(rows.tolist()):
        es = np.array([int(x) for x in str(ex_s[i]).rstrip(",").split(",") if x], np.int64)
        ee = np.array([int(x) for x in str(ex_e[i]).rstrip(",").split(",") if x], np.int64)
        m = len(es)
        num = np.arange(1, m + 1) if strand[i] != "-" else np.arange(m, 0, -1)
        fs.append(es); fe.append(ee); ft.append(np.full(m, k)); fk.append(np.zeros(m, np.int8)); fn.append(num)
        cs, ce = cds_s[i], cds_e[i]
        if ce <= cs:
            continue
        a, b = np.maximum(es, cs), np.minimum(ee, ce)
        ok = a < b
        fs.append(a[ok]); fe.append(b[ok]); ft.append(np.full(ok.sum(), k)); fk.append(np.ones(ok.sum(), np.int8))
        fn.append(num[ok])
        left = es < cs
        right = ee > ce
        lk, rk = (2, 3) if strand[i] != "-" else (3, 2)
        fs.append(es[left]); fe.append(np.minimum(ee[left], cs)); ft.append(np.full(left.sum(), k))
        fk.append(np.full(left.sum(), lk, np.int8)); fn.append(num[left])
        fs.append(np.maximum(es[right], ce)); fe.append(ee[right]); ft.append(np.full(right.sum(), k))
        fk.append(np.full(right.sum(), rk, np.int8)); fn.append(num[right])
    ftx = np.concatenate(ft).astype(np.int64) if ft else np.zeros(0, np.int64)
    f = {"code": tcode[ftx], "start": np.concatenate(fs) if fs else np.zeros(0, np.int64),
         "end": np.concatenate(fe) if fe else np.zeros(0, np.int64), "strand": t["strand"][ftx],
         "transcript": ftx, "kind": np.concatenate(fk) if fk else np.zeros(0, np.int8),
         "exon_number": np.concatenate(fn).astype(np.int32) if fn else np.zeros(0, np.int32)}
    return _assemble(assembly, g, t, f)


def _tracks(bw) -> list:
    """bigWig argument -> list of tracks: one path / PathLike / open pybigtools handle,
    a list of them, or a ``{name: path}`` dict (its values, in order)."""
    import os
    if bw is None:
        return []
    if isinstance(bw, (str, os.PathLike)) or not hasattr(bw, "__iter__"):
        out = [bw]
    elif isinstance(bw, dict):
        out = list(bw.values())
    else:
        out = list(bw)
    return [str(b) if isinstance(b, os.PathLike) else b for b in out]


# ── a gene as one object ───────────────────────────────────────────────────

class GeneView(Locus):
    """One gene record as a Locus (its body), with its TSS, transcripts and exons one attribute away."""

    def __init__(self, genes: "Genes", i: int):
        self.__dict__.update(_G=genes, _i=i)

    _span = property(lambda s: int(s._G.genes["span"][s._i]))
    chrom = property(lambda s: s._G.spans.assembly.names[s._G.spans.codes[s._span]])
    start = property(lambda s: int(s._G.spans.starts[s._span]))
    end = property(lambda s: int(s._G.spans.ends[s._span]))
    strand = property(lambda s: STRANDS[s._G.spans.strands[s._span]])
    gene_id = property(lambda s: s._G.genes["gene_id"][s._i])
    gene_name = property(lambda s: s._G.genes["gene_name"][s._i])
    gene_type = property(lambda s: s._G.genes["gene_type"][s._i])

    @property
    def row(self) -> int:
        return self.__dict__["_i"]

    @property
    def tss(self) -> Locus:
        """The 1-bp start of the gene record (after select_isoforms: of its winner), strand kept."""
        T = self._G.tss
        k = int(self._G.genes["tss"][self._i])
        return Locus(T.assembly.names[T.codes[k]], int(T.starts[k]), int(T.ends[k]), STRANDS[T.strands[k]])

    @property
    def transcripts(self) -> np.ndarray:
        """Transcript rows of this gene, ascending (a new int64 array)."""
        order, bounds = self._G._tx_groups()
        return order[bounds[self._i]:bounds[self._i + 1]].copy()

    @property
    def canonical(self) -> Optional[str]:
        """transcript_id chosen by :meth:`Genes.select_isoforms` (None if not run, or no transcript)."""
        G = self._G.genes
        if "canonical" not in G or G["canonical"][self._i] < 0:
            return None
        return self._G.transcripts["transcript_id"][G["canonical"][self._i]]

    @property
    def exons(self) -> Loci:
        """The gene's distinct exons (shared isoform exons once), in ``features`` row order."""
        Lk = self._G.links
        m = (Lk["kind"] == 0) & np.isin(Lk["transcript"], self.transcripts)
        return self._G.features.take(np.unique(Lk["feature"][m]))

    def _genes(self) -> "Genes":
        """This gene as an operator takes it: the Genes of this one gene, as ``where`` gives it."""
        return self._G.take([self._i])

    def __and__(self, x) -> "Genes":
        """``genes["KLK3"] & x``: as ``genes.where(gene_name="KLK3") & x``, a Genes."""
        return self._genes() & x

    def __sub__(self, x) -> "Genes":
        """``genes["KLK3"] - x``: as ``genes.where(gene_name="KLK3") - x``, a Genes."""
        return self._genes() - x

    def __matmul__(self, other):
        """``genes["KLK3"] @ x``: the join of this gene, at its promoter, as ``Genes @ x``."""
        return self._genes() @ other

    def __repr__(self):
        return f"Gene({self.gene_name}, {self.chrom}:{self.start:,}-{self.end:,}({self.strand}), {self.gene_type})"


class Genes(FrameTable):
    """A gene annotation: record tables ``genes`` / ``transcripts`` / ``links``
    pointing by row into the distinct-interval tables ``spans`` / ``tss`` /
    ``features``.

    The object itself behaves like its genes frame: ``len``, ``shape``,
    ``columns``, ``head()``, ``describe()`` and the Arrow / dataframe
    protocols read ``to_pandas('genes')``. No promoter window is stored:
    every call that uses one takes ``r``."""

    def __init__(self, genes, transcripts, links, spans: Loci, tss: Loci, features: Loci, *,
                 filename: Optional[str] = None):
        for what, L in (("spans", spans), ("tss", tss), ("features", features)):
            if not isinstance(L, Loci):
                raise TypeError(f"Genes: {what} must be a Loci, got {type(L).__name__}")
        if not (spans.assembly is tss.assembly is features.assembly):
            raise ValueError("Genes: spans, tss and features must share one Assembly object")
        G = _record_table("genes", genes)
        T = _record_table("transcripts", transcripts)
        Lk = _record_table("links", links)
        ng, nt = len(G["gene_id"]), len(T["transcript_id"])
        _in_range("genes", "span", G["span"], len(spans))
        _in_range("genes", "tss", G["tss"], len(tss))
        _in_range("transcripts", "gene", T["gene"], ng)
        _in_range("transcripts", "span", T["span"], len(spans))
        _in_range("transcripts", "tss", T["tss"], len(tss))
        _in_range("links", "transcript", Lk["transcript"], nt)
        _in_range("links", "feature", Lk["feature"], len(features))
        if "canonical" in G:
            _in_range("genes", "canonical", G["canonical"], nt, lo=-1)
        self._genes, self._transcripts, self._links = G, T, Lk
        self._spans, self._tss, self._features = spans, tss, features
        self.filename = filename
        self._annot = None
        self._by_key = None
        self._by_gene = None
        self._chroms = None
        self._windows = None                           # the promoter each gene record stands at (_ops)

    genes = property(lambda s: s._genes, doc="Gene records (Props; index keys span, tss frozen).")
    transcripts = property(lambda s: s._transcripts,
                           doc="Transcript records (Props; index keys gene, span, tss frozen).")
    links = property(lambda s: s._links, doc="Exon / CDS / UTR records (Props; index keys transcript, feature frozen).")
    spans = property(lambda s: s._spans, doc="Distinct gene and transcript bodies (Loci).")
    tss = property(lambda s: s._tss, doc="Distinct 1-bp starts of gene records and transcripts (Loci).")
    features = property(lambda s: s._features, doc="Distinct exon / CDS / UTR intervals (Loci).")

    # ── construction ──────────────────────────────────────────────────────
    @classmethod
    def read(cls, filename: str, *, gene_name_key: str = "gene_name", gene_type_key: str = "gene_type",
             assembly: Optional[Assembly] = None, chr_map: Optional[dict] = None,
             cre=None, bw=None, r: int = 1000, kw=None) -> "Genes":
        """Parse a GTF or GFF3 (GENCODE / Ensembl / RefSeq style, ``.gz`` too) with polars.

        ``chr_map`` renames chromosomes while parsing (``{'1': 'chr1'}``).
        ``cre`` / ``bw`` / ``r`` / ``kw`` return :meth:`select_isoforms` of the
        parsed annotation."""
        a = assembly if assembly is not None else Assembly()
        out = cls(*_tables_gff(filename, a, gene_name_key, gene_type_key, chr_map), filename=str(filename))
        if cre is not None or bw is not None:
            return out.select_isoforms(cre, bw, r=r, **(kw or {}))
        return out

    @classmethod
    def read_ucsc(cls, filename: str, *, assembly: Optional[Assembly] = None,
                  chr_map: Optional[dict] = None, keep_alt_contigs: bool = False,
                  cre=None, bw=None, r: int = 1000, kw=None) -> "Genes":
        """Parse a UCSC genePred table (refGene, ncbiRefSeq, knownGene, genePredExt;
        with or without the leading ``bin`` column) or refFlat. One gene per symbol
        and chromosome; copies on other chromosomes (alt haplotypes) are skipped
        unless ``keep_alt_contigs`` (then keyed ``SYMBOL__chrom``)."""
        a = assembly if assembly is not None else Assembly()
        out = cls(*_tables_ucsc(filename, a, chr_map, keep_alt_contigs), filename=str(filename))
        if cre is not None or bw is not None:
            return out.select_isoforms(cre, bw, r=r, **(kw or {}))
        return out

    @classmethod
    def from_frame(cls, df, *, one_based: Optional[bool] = None,
                   assembly: Optional[Assembly] = None) -> "Genes":
        """From a GTF-like table — one row per gene / transcript / exon / CDS / UTR
        record — e.g. ``pyranges.read_gtf(...)``, gtfparse, or a polars frame.

        Columns are found by name, ignoring case (Chromosome / seqname / chrom,
        Feature / type, Start, End, Strand, gene_id, transcript_id, gene_name,
        gene_type or gene_biotype, exon_number). ``one_based`` says whether
        starts are GTF-style 1-based; by default PyRanges objects (and a column
        named exactly ``Start``) are taken as 0-based and anything else as 1-based."""
        import polars as pl

        from .interop import _find, frame
        is_pr = (type(df).__module__ or "").startswith("pyranges")
        nf = frame(df)
        if nf is None:
            raise TypeError(f"Genes.from_frame needs a table (pandas, polars, pyarrow, PyRanges, ...), "
                            f"got {type(df).__name__}")
        pf = nf.to_polars()
        cols = list(pf.columns)
        c = _find(cols, ("chromosome", "chrom", "seqname", "seqnames", "seqid", "chr"), None)
        f = _find(cols, ("feature", "type", "feature_type"), None)
        s = _find(cols, ("start",), None)
        e = _find(cols, ("end",), None)
        d = _find(cols, ("strand",), None)
        missing = [w for w, k in (("chrom / seqname / Chromosome", c), ("feature / type", f),
                                  ("start", s), ("end", e)) if k is None]
        if missing:
            raise ValueError(f"Genes.from_frame needs the columns {', '.join(missing)} (one GTF record "
                             f"per row); got columns {cols}")
        for req in ("gene_id", "transcript_id"):
            k = _find(cols, (req,), None)
            if k is None or _all_missing(pf[k]):
                raise ValueError(f"Genes.from_frame needs a {req!r} column (gene / transcript records "
                                 f"are linked by it); got columns {cols}")
        if one_based is None:
            one_based = not (is_pr or s == "Start")

        def text(name, *alts):
            k = next((x for x in (_find(cols, (n,), None) for n in (name, *alts)) if x is not None), None)
            return (pl.col(k).cast(pl.Utf8) if k is not None else pl.lit(None, pl.Utf8)).alias(name)
        en = _find(cols, ("exon_number",), None)
        rec = pf.select(
            pl.col(c).cast(pl.Utf8).alias("chrom"), pl.col(f).cast(pl.Utf8).alias("feature"),
            (pl.col(s).cast(pl.Int64) - (1 if one_based else 0)).alias("start"),
            pl.col(e).cast(pl.Int64).alias("end"),
            (pl.col(d).cast(pl.Utf8) if d is not None else pl.lit(".")).alias("strand"),
            text("gene_id"), text("transcript_id"), text("gene_name"), text("gene_type", "gene_biotype"),
            (pl.col(en) if en is not None else pl.lit(None, pl.Int32)).alias("exon_number"),
        ).with_row_index("line")
        a = assembly if assembly is not None else Assembly()
        return cls(*_from_records(rec, a))

    # ── isoform selection ─────────────────────────────────────────────────
    def select_isoforms(self, cre=None, bw=None, *, r: int = 1000, agg="max", min_signal=0.0, min_frac=0.5,
                        rank="longest", collapse=True, workers=None, verbose=True) -> "Genes":
        """A new Genes whose genes point at the isoform their cells use.

        A transcript is *supported* when its start window (``promoters(r)``)
        overlaps a peak in ``cre`` and, with ``bw``, its window score is
        > ``min_signal`` and >= ``min_frac`` x the best candidate score of its
        gene (max over the bigWigs). Per gene the winner is the longest supported
        isoform (``rank='longest'``) or the strongest (``'signal'``), the other
        breaking ties, then the transcript id; genes with no supported isoform
        fall back to all of theirs. The result re-points ``genes.tss`` (and, with
        ``collapse``, ``genes.span``) to the winner's rows and adds
        ``genes['canonical']``, ``transcripts['tss_score']`` / ``['tss_support']``;
        ``self`` is unchanged. ``workers`` reads the bigWigs in that many processes, chosen as in
        ``Loci.measure`` by default; the result does not depend on it."""
        if rank not in ("longest", "signal"):
            raise ValueError(f"rank must be 'longest' or 'signal', got {rank!r}")
        peaks = self._peaks(cre)
        bigwigs = _tracks(bw)
        if peaks is None and not bigwigs:
            raise ValueError("select_isoforms() needs `cre` (peaks) and/or `bw` (bigWig).")
        G, T = self.genes, self.transcripts
        gene, t_tss = T["gene"], T["tss"]
        n, ng = len(gene), len(self)
        if peaks is not None:
            rows = np.unique(t_tss)
            cand = self.tss.take(rows).slop(r).overlap_any(peaks)[np.searchsorted(rows, t_tss)]
        else:
            cand = np.ones(n, bool)
        score = np.full(n, np.nan)
        if bigwigs and cand.any():
            rows = np.unique(t_tss[cand])
            best_track = self._window_values(rows, bigwigs, r, agg, workers).max(axis=1)
            score[cand] = best_track[np.searchsorted(rows, t_tss[cand])]
        support = cand.copy()
        if bigwigs:
            sc = np.where(support, score, -np.inf)
            best = np.full(ng, -np.inf)
            np.maximum.at(best, gene[support], sc[support])
            best[~np.isfinite(best)] = 0.0
            with np.errstate(invalid="ignore"):
                support &= (score > min_signal) & (score >= min_frac * best[gene])
        has_sup = np.bincount(gene[support], minlength=ng) > 0
        pool = support | ~has_sup[gene]
        length = (self.spans.ends - self.spans.starts)[T["span"]]
        s0 = np.nan_to_num(score, nan=0.0)
        tid_rank = np.unique(T["transcript_id"].astype(str), return_inverse=True)[1].ravel()
        first_key, second_key = (length, s0) if rank == "longest" else (s0, length)
        cand_rows = np.flatnonzero(pool)
        o = np.lexsort((tid_rank[cand_rows], -second_key[cand_rows], -first_key[cand_rows], gene[cand_rows]))
        ranked = cand_rows[o]
        g_sorted = gene[ranked]
        winners = ranked[np.r_[True, g_sorted[1:] != g_sorted[:-1]]] if len(ranked) else ranked
        canonical = np.full(ng, -1, np.int64)
        canonical[gene[winners]] = winners
        has = canonical >= 0
        win = np.maximum(canonical, 0)
        genes = dict(G)
        genes["canonical"] = canonical
        genes["tss"] = np.where(has, t_tss[win] if n else 0, G["tss"])
        if collapse:
            genes["span"] = np.where(has, T["span"][win] if n else 0, G["span"])
        transcripts = dict(T)
        transcripts["tss_score"], transcripts["tss_support"] = score, support
        out = Genes(genes, transcripts, self.links, self.spans, self.tss, self.features, filename=self.filename)
        out._links = self._links                       # the same links object: nothing in it changed
        n_genes = int((np.bincount(gene, minlength=ng) > 0).sum())
        n_sup = int(has_sup.sum())
        if verbose:
            print(f"[INFO] Isoform support: {n_sup}/{n_genes} genes with an open TSS "
                  f"({int(support.sum())}/{n} isoforms), {n_genes - n_sup} fell back to the longest isoform.")
        if n_sup == 0:
            warnings.warn("select_isoforms: no isoform of any gene was supported; every gene fell back to "
                          "its top isoform by rank", UserWarning, stacklevel=2)
        return out

    def _peaks(self, cre):
        """``cre`` met on this annotation: None, a Loci, or a list / tuple of Loci merged into one."""
        if cre is None:
            return None
        if isinstance(cre, Loci):
            return self._meet(cre, "cre")
        if isinstance(cre, (list, tuple)) and cre and all(isinstance(p, Loci) for p in cre):
            parts = [self._meet(p, "cre") for p in cre]
            out = parts[0]
            for p in parts[1:]:
                out = out + p
            return out.merge()
        raise TypeError(f"cre must be a Loci or a list / tuple of Loci, got {type(cre).__name__}; "
                        f"{_NOT_LOCI}")

    def _window_values(self, rows, bigwigs, r, agg, workers=None) -> np.ndarray:
        """(len(rows), n_tracks) values of the start windows ``promoters(r)`` rows ``rows``: one
        base-exact read per window and track (``PyBigToolsHandle.stats_windows``, in ``workers``
        processes), kept at float32 precision. A window without data reads 0, and so does a window
        on a chromosome a bigWig lacks (one warning with the count)."""
        from .backends.bigwig import open_bigwig
        from .assembly import _check_names
        out = np.zeros((len(rows), len(bigwigs)))
        if not len(rows):
            return out
        W = self.tss.take(rows).slop(r)
        chroms = W.chroms
        on = {}
        for c in chroms.tolist():
            on[c] = on.get(c, 0) + 1
        lacking = []
        for t, src in enumerate(bigwigs):
            h = open_bigwig(src)
            try:
                miss = _check_names(list(on), h.chroms())
                if miss:
                    lacking.append(f"{sum(on[m] for m in miss)} on track {t} "
                                   f"({', '.join(miss[:3])}{', ...' if len(miss) > 3 else ''})")
                out[:, t] = h.stats_windows(chroms, W.starts, np.maximum(W.ends, W.starts), stat=agg, missing=0.0,
                                            workers=workers)[:, 0].astype(np.float32)    # an empty window: 0
            finally:
                if h is not src:
                    h.close()
        if lacking:
            warnings.warn("rows on chromosomes a bigWig lacks stay 0: " + "; ".join(lacking),
                          UserWarning, stacklevel=3)
        return out

    def _meet(self, L, what: str = "L") -> Loci:
        """A Loci argument on this annotation: type check, the naming check against the
        chromosomes the annotation uses (style mismatch raises, rows on chromosomes it
        lacks warn with the count), then re-coded onto the shared Assembly."""
        if not isinstance(L, Loci):
            raise TypeError(f"{what} must be a Loci, got {type(L).__name__}; {_NOT_LOCI}")
        from .assembly import _check_names
        if self._chroms is None:
            codes = np.unique(self.spans.codes)
            self._chroms = [self.spans.assembly.names[c] for c in codes.tolist()]
        used = np.unique(L.codes)
        names = [L.assembly.names[c] for c in used.tolist()]
        lack = set(_check_names(names, self._chroms))
        if lack:
            bad = used[[n in lack for n in names]]
            n_rows = int(np.isin(L.codes, bad).sum())
            warnings.warn(f"{n_rows:,} rows of {what} lie on chromosomes the annotation lacks "
                          f"({', '.join(sorted(lack)[:3])}{', ...' if len(lack) > 3 else ''})",
                          UserWarning, stacklevel=3)
        with warnings.catch_warnings():                  # the check above has warned: once per call
            warnings.simplefilter("ignore", UserWarning)
            return self.spans._check(L)

    # ── subsets ───────────────────────────────────────────────────────────
    def take(self, rows) -> "Genes":
        """A new Genes of the gene rows ``rows`` (int array / list in that order, or a bool
        mask in record order) with their transcripts, links and only the intervals they use."""
        ng = len(self)
        if isinstance(rows, list) and rows and all(isinstance(x, (bool, np.bool_)) for x in rows):
            rows = np.asarray(rows, bool)
        rows = np.asarray(rows)
        if rows.dtype == bool:
            if rows.shape != (ng,):
                raise ValueError(f"take: a mask of {len(rows)} values for {ng} genes")
            sel = np.flatnonzero(rows)
        else:
            sel = rows.astype(np.int64, copy=False).ravel() if rows.size else np.zeros(0, np.int64)
            bad = (sel < -ng) | (sel >= ng)
            if bad.any():
                raise IndexError(f"take: gene row {int(sel[bad][0])} out of range for {ng} genes")
            sel = np.where(sel < 0, sel + ng, sel)
            first_use = np.zeros(len(sel), bool)
            first_use[np.unique(sel, return_index=True)[1]] = True
            if not first_use.all():
                raise ValueError(f"take: gene row {int(sel[np.argmin(first_use)])} is repeated; a Genes holds "
                                 f"each gene once (to repeat values, index the arrays)")
        G, T, Lk = self.genes, self.transcripts, self.links
        keep_g = np.zeros(ng, bool)
        keep_g[sel] = True
        tx = np.flatnonzero(keep_g[T["gene"]])
        keep_t = np.zeros(len(T["gene"]), bool)
        keep_t[tx] = True
        lk = np.flatnonzero(keep_t[Lk["transcript"]])

        def renumber(n, used):
            inv = np.full(n + 1, -1, np.int64)                # inv[-1] keeps -1
            inv[used] = np.arange(len(used))
            return inv

        g_inv = renumber(ng, sel)
        t_inv = renumber(len(T["gene"]), tx)
        s_used = np.unique(np.concatenate([G["span"][sel], T["span"][tx]]))
        p_used = np.unique(np.concatenate([G["tss"][sel], T["tss"][tx]]))
        f_used = np.unique(Lk["feature"][lk])
        s_inv, p_inv, f_inv = (renumber(len(self.spans), s_used), renumber(len(self.tss), p_used),
                               renumber(len(self.features), f_used))
        genes = {k: v[sel] for k, v in G.items()}
        genes["span"], genes["tss"] = s_inv[G["span"][sel]], p_inv[G["tss"][sel]]
        if "canonical" in G:
            genes["canonical"] = t_inv[G["canonical"][sel]]
        transcripts = {k: v[tx] for k, v in T.items()}
        transcripts["gene"] = g_inv[T["gene"][tx]]
        transcripts["span"], transcripts["tss"] = s_inv[T["span"][tx]], p_inv[T["tss"][tx]]
        links = {k: v[lk] for k, v in Lk.items()}
        links["transcript"], links["feature"] = t_inv[Lk["transcript"][lk]], f_inv[Lk["feature"][lk]]
        return Genes(genes, transcripts, links, self.spans.take(s_used), self.tss.take(p_used),
                     self.features.take(f_used), filename=self.filename)

    def overlaps(self, region) -> "Genes":
        """The genes whose body overlaps ``region`` (region string, Locus or Loci), as ``take`` builds them."""
        if isinstance(region, (str, Locus)):
            hit = np.zeros(len(self.spans), bool)
            hit[self.spans.overlap_rows(region)] = True
        else:
            hit = self.spans.overlap_any(region)
        return self.take(hit[self.genes["span"]])

    # ── lookups ───────────────────────────────────────────────────────────
    def __len__(self):
        return len(self.genes["gene_id"])

    def __iter__(self):
        for i in range(len(self)):
            yield GeneView(self, i)

    def _keys(self):
        """The lookup index: exact gene_id -> row; case-folded gene_name -> rows;
        case-folded gene_id without version -> rows; case-folded key -> spelling shown."""
        if self._by_key is None:
            ids = [str(x) for x in self.genes["gene_id"].tolist()]
            names = [str(x) for x in self.genes["gene_name"].tolist()]
            exact = {x: i for i, x in reversed(list(enumerate(ids)))}
            by_name, by_id, shown = {}, {}, {}
            for i, x in enumerate(names):
                k = x.casefold()
                by_name.setdefault(k, []).append(i)
                shown.setdefault(k, x)
            for i, x in enumerate(ids):
                u = _unversion(x)
                k = u.casefold()
                by_id.setdefault(k, []).append(i)
                shown.setdefault(k, u)
            self._by_key = (exact, by_name, by_id, shown)
        return self._by_key

    def _candidates(self, key: str) -> list:
        exact, by_name, by_id, _ = self._keys()
        i = exact.get(key)
        if i is not None:
            return [i]
        return sorted(set(by_name.get(key.casefold(), ())) | set(by_id.get(_unversion(key).casefold(), ())))

    def _ambiguous(self, key, rows) -> KeyError:
        G, uid = self.genes, self.spans.uid
        listed = "; ".join(f"{G['gene_id'][i]} ({G['gene_name'][i]}, {uid[G['span'][i]]})" for i in rows)
        return KeyError(f"{key!r} names {len(rows)} genes: {listed}; use the gene_id")

    def _unknown(self, key) -> KeyError:
        import difflib
        shown = self._keys()[3]
        close = difflib.get_close_matches(str(key).casefold(), list(shown), n=3, cutoff=0.6)
        hint = f"; close matches: {', '.join(shown[c] for c in close)}" if close else ""
        return KeyError(f"no gene named {key!r} (gene_name or gene_id){hint}")

    def _row_of(self, key, missing=None) -> int:
        rows = self._candidates(key) if isinstance(key, str) else []
        if len(rows) == 1:
            return rows[0]
        if len(rows) > 1:
            raise self._ambiguous(key, rows)
        if missing is None:
            raise self._unknown(key)
        return missing

    def __getitem__(self, key) -> GeneView:
        """``genes['TP53']``, ``genes['ENSG00000141510']`` (any case, any version) or ``genes[row]``."""
        if isinstance(key, (int, np.integer)):
            n = len(self)
            if not -n <= key < n:
                raise IndexError(f"gene row {int(key)} out of range for {n} genes")
            return GeneView(self, int(key) % n)
        if isinstance(key, str):
            return GeneView(self, self._row_of(key))
        raise TypeError(f"Genes[key]: key must be a gene row (int) or a gene_name / gene_id, "
                        f"got {type(key).__name__}")

    def __contains__(self, key):
        return isinstance(key, str) and len(self._candidates(key)) > 0

    def find(self, pattern: str) -> list:
        """Genes whose name contains ``pattern`` (case-insensitive)."""
        names = self.genes["gene_name"].astype(str)
        hit = np.char.find(np.char.lower(names), pattern.lower()) >= 0
        return [GeneView(self, int(i)) for i in np.flatnonzero(hit)]

    def rows(self, names, *, missing: Optional[int] = None) -> np.ndarray:
        """Gene rows for gene names / ids, matched as ``G[key]``. A key with no
        candidate raises KeyError (with close matches), or becomes ``missing``
        (e.g. ``-1``) when that is given; an ambiguous key always raises."""
        keys = [names] if isinstance(names, str) else list(names)
        return np.fromiter((self._row_of(k, missing) for k in keys), np.int64, len(keys))

    def _tx_groups(self):
        """(transcript rows grouped by gene, ascending within a gene; group bounds per gene row)."""
        if self._by_gene is None:
            gene = self.transcripts["gene"]
            order = np.argsort(gene, kind="stable")
            bounds = np.searchsorted(gene[order], np.arange(len(self) + 1))
            self._by_gene = (order, bounds)
        return self._by_gene

    # ── promoters and the annotation index ───────────────────────────────
    def promoters(self, r: int = 1000, by: Optional[str] = None) -> Loci:
        """Start windows ``tss ± r`` (``[t - r, t + r + 1)``, clipped at the chromosome
        ends), aligned to ``G.tss`` rows: a gene's is row ``G.genes.tss[g]``. Each window carries
        the gene columns of the gene that starts there and the ``transcript_id`` it stands on
        (the gene's canonical, else longest, transcript when that one starts there, else its
        lowest transcript row that does; None for a gene record without a transcript there). Two
        genes that start at one base and strand share a window, which carries the lower gene row.

        ``by`` names a number column of the transcripts (``"tpm"``, added with :meth:`attach`):
        then each gene gives one window, at the start of its transcript with the highest value
        (ties: the longer transcript, then the lower row), and the windows carry the gene columns,
        ``transcript_id`` and the ``by`` value. A gene with no value on any transcript stands at
        the start of its canonical, else its longest, transcript with NaN, and a gene without a
        transcript at its own start. Two genes whose windows fall on one interval and strand give
        one row, that of the higher value. The rows are in genome order."""
        if by is None:
            return self._start_windows(r)
        G, T = self.genes, self.transcripts
        if by not in T:
            also = "; it is a gene column, and by= picks a transcript per gene" if by in G else ""
            raise ValueError(f"promoters(by={by!r}): the transcripts have no column {by!r}; they have "
                             f"{', '.join(map(repr, T))}{also}")
        v = np.asarray(T[by])
        if v.dtype.kind not in "biuf":
            raise TypeError(f"promoters(by={by!r}): by is a number column, and {by!r} holds {v.dtype}")
        v = v.astype(float)
        gene, nt = T["gene"], len(T["gene"])
        tlen = (self.spans.ends - self.spans.starts)[T["span"]]
        rows = np.flatnonzero(~np.isnan(v))
        ranked = rows[np.lexsort((rows, -tlen[rows], -v[rows], gene[rows]))]
        g = gene[ranked]
        best = ranked[np.r_[True, g[1:] != g[:-1]]] if len(ranked) else ranked
        pick = self.representative()
        pick[gene[best]] = best
        has = pick >= 0
        at = np.where(has, T["tss"][np.maximum(pick, 0)] if nt else 0, G["tss"])
        value = np.full(len(self), np.nan)
        value[has] = v[pick[has]]
        order = np.lexsort((np.arange(len(self)), np.where(np.isnan(value), np.inf, -value)))
        tid = np.full(len(self), None, object)
        tid[has] = T["transcript_id"][pick[has]]
        cols = {k: c[order] for k, c in G.items() if k not in ("span", "tss", "canonical", "strand")}
        cols["transcript_id"], cols[by] = tid[order], value[order]
        S, at = self.tss, at[order]
        starts = Loci(S.codes[at], S.starts[at], S.ends[at], S.strands[at], assembly=S.assembly, cols=cols,
                      on_duplicate="first")
        return starts.slop(r).sort()

    def _start_windows(self, r: int) -> Loci:
        """``promoters(r)``: one window per row of ``tss``, with the columns of the gene and the
        transcript that start there."""
        G, T = self.genes, self.transcripts
        n, nt = len(self.tss), len(T["gene"])
        gene, tx = np.full(n, len(self), np.int64), np.full(n, -1, np.int64)
        down = np.arange(len(self))[::-1]
        gene[G["tss"][down]] = down                    # the lowest gene row whose record starts there
        if nt:                                  # per start: the lowest gene row, its representative first
            t = np.arange(nt)
            order = np.lexsort((t, self.representative()[T["gene"]] != t, T["gene"], T["tss"]))
            at = T["tss"][order]
            first = order[np.r_[True, at[1:] != at[:-1]]]
            k, g = T["tss"][first], T["gene"][first]
            low = g <= gene[k]
            tx[k[low]], gene[k[low]] = first[low], g[low]
        used = gene < len(self)
        windows = self.tss.slop(r)
        for name, v in self.cols.items():
            windows[name] = v[gene] if used.all() else np.where(used, v[np.minimum(gene, len(self) - 1)], None)
        windows["transcript_id"] = np.where(tx >= 0, T["transcript_id"][np.maximum(tx, 0)] if nt else None, None)
        return windows

    # ── columns, set algebra, joins ───────────────────────────────────────
    @property
    def cols(self) -> Props:
        """The gene columns, one value per gene: a ``Props`` of read-only arrays in insertion order,
        ``gene_id``, ``gene_name``, ``gene_type`` and every column set with ``G["tpm"] = values``
        (``G.cols["tpm"]``, ``G.cols.tpm``). The strand and the rows the records point to are not
        among them. Its columns are not rebound through it: set one with ``G["tpm"] = values``."""
        cols = {k: v for k, v in self.genes.items() if k not in ("span", "tss", "canonical", "strand")}
        return Props(cols, frozen=cols)

    def __setitem__(self, key: str, values):
        """``G["tpm"] = values`` adds or replaces a column of the gene records (one value per gene).
        Reading a gene, ``G["KLK3"]``, is unchanged; the column is ``G.cols["tpm"]``."""
        if not isinstance(key, str):
            raise TypeError("only gene columns can be set: G['name'] = values")
        if key in _NEED["genes"] or key == "canonical":
            raise KeyError(f"{key!r} is a column the annotation is built on; build a new Genes instead")
        v = values if isinstance(values, np.ndarray) else np.asarray(values)
        if v.ndim == 0:
            v = np.full(len(self), v.item())
        if len(v) != len(self):
            raise ValueError(f"{len(v)} values for {len(self)} genes")
        self._genes[key] = v

    def _column_of(self, name: str) -> np.ndarray:
        G = self.genes
        if name == "strand":
            return STRANDS[G["strand"]]
        if name in ("chrom", "start", "end"):
            return self.spans[name][G["span"]]
        return G[name]

    def where(self, expr=None, **equals) -> "Genes":
        """The genes for which ``expr`` holds, as :meth:`take` builds them: an expression over the
        gene columns (``gene_id``, ``gene_name``, ``gene_type``, ``strand``, the ``chrom``,
        ``start`` and ``end`` of the gene body, and any column added), or a boolean mask of one
        value per gene. ``column=value`` keywords test equality (a list or array value: "is in")."""
        from ._ops import where_mask
        names = ["chrom", "start", "end"] + [c for c in self.genes if c not in ("span", "tss", "canonical")]
        return self.take(where_mask("the genes", len(self), names, self._column_of, expr, equals))

    def _named(self, name: str) -> np.ndarray:
        names = ["chrom", "start", "end", "strand"] + [c for c in self.genes if c not in ("span", "tss", "canonical")]
        if name not in names:
            raise ValueError(f"the genes have no column {name!r}; they have {', '.join(map(repr, names))}")
        return self._column_of(name)

    def top(self, n: int, by) -> "Genes":
        """The ``n`` genes with the highest ``by``, highest first, as :meth:`take` builds them: a
        number column of the genes (``"tpm"``) or an array of one number per gene. NaN is never on
        top; ties keep gene order."""
        from ._ops import top_rows
        return self.take(top_rows(n, self._named(by) if isinstance(by, str) else by, len(self)))

    def indicator(self, column: str, levels=None):
        """``(M, levels)``: the genes grouped by the values of a gene column, as
        :meth:`Loci.indicator` (``G.indicator("gene_type")``)."""
        from ._ops import indicator
        return indicator(self._named(column), column, levels)

    def measure(self, handle, **options) -> np.ndarray:
        """The signal at the promoter of every gene, one value per gene, where a join places gene
        records: 1,000 bases on each side of the start of the canonical (else the longest)
        transcript. Options as :meth:`Loci.measure`; nothing is kept. For other windows, measure
        :meth:`promoters`."""
        from ._ops import gene_windows
        from .handles import read_signal
        windows, row = gene_windows(self)
        return read_signal(windows, handle, what="genes", **options)[row]

    def attach(self, table, on: str) -> "Genes":
        """A new Genes with the columns of ``table`` (a DataFrame, a ``gb.Table`` or a dict of
        arrays) matched on ``on``: a transcript column (``transcript_id``) adds transcript
        columns, which :meth:`promoters` picks by, and a gene column (``gene_name``,
        ``gene_id``) adds gene columns. Unmatched records get NaN; a key the table holds twice
        raises (:meth:`Loci.attach`)."""
        from ._ops import attach_columns
        G, T = self.genes, self.transcripts
        records = T if on in T and on not in G else G if on in G else None
        if records is None:
            raise ValueError(f"attach(on={on!r}): neither the genes nor the transcripts have a column {on!r}")
        new = attach_columns(records[on], table, on, list(records))
        genes, transcripts = (dict(G), {**T, **new}) if records is T else ({**G, **new}, dict(T))
        out = Genes(genes, transcripts, self.links, self.spans, self.tss, self.features, filename=self.filename)
        out._links = self._links
        return out

    def __and__(self, x) -> "Genes":
        """``G & x``: the genes whose promoter (where :meth:`measure` reads) meets ``x``; ``x`` takes
        the kinds ``Loci & x`` takes."""
        return self.take(self._meets(x))

    def __sub__(self, x) -> "Genes":
        """``G - x``: the genes whose promoter meets nothing of ``x``."""
        return self.take(~self._meets(x))

    def _meets(self, x) -> np.ndarray:
        from ._ops import gene_windows, meets
        windows, row = gene_windows(self)
        return meets(windows, x)[row]

    def __matmul__(self, other):
        """``G @ x``: the join of the genes, standing at their promoters, with ``x``, as ``Loci @ x``;
        ``(G @ loops @ cre).count()`` is the elements each promoter loops to."""
        from ._ops import join
        return join(self, other)

    def promoter_signal(self, bigwigs, *, r: int = 1000, agg: str = "mean", pick: str = "max", workers=None):
        """Per gene and track the value of one start window and the transcript row it
        belongs to (``-1`` = the gene record's own start): ``(values, transcript)``,
        both ``(len(G), n_tracks)``. ``pick='max'`` takes the gene's transcript whose
        window is highest (ties: lowest row); ``'gene'`` reads ``G.genes.tss``. ``workers``
        reads the bigWigs in that many processes, chosen as in ``Loci.measure`` by default; the
        result does not depend on it."""
        if pick not in ("max", "gene"):
            raise ValueError(f"pick must be 'max' or 'gene', got {pick!r}")
        tracks = _tracks(bigwigs)
        G, T = self.genes, self.transcripts
        ng, nt = len(self), len(T["gene"])
        if pick == "gene":
            need = np.unique(G["tss"])
            v = self._window_values(need, tracks, r, agg, workers)
            values = v[np.searchsorted(need, G["tss"])]
            tr = G["canonical"] if "canonical" in G else np.full(ng, -1, np.int64)
            return values, np.repeat(tr[:, None], values.shape[1], axis=1)
        own = np.flatnonzero(np.bincount(T["gene"], minlength=ng) == 0)
        need = np.unique(np.concatenate([T["tss"], G["tss"][own]]))
        v = self._window_values(need, tracks, r, agg, workers)
        k = v.shape[1]
        values = np.full((ng, k), np.nan)
        transcript = np.full((ng, k), -1, np.int64)
        values[own] = v[np.searchsorted(need, G["tss"][own])]
        if nt:
            tv = v[np.searchsorted(need, T["tss"])]
            row = np.arange(nt)
            for j in range(k):
                key = np.where(np.isnan(tv[:, j]), np.inf, -tv[:, j])
                o = np.lexsort((row, key, T["gene"]))
                gs = T["gene"][o]
                first = o[np.r_[True, gs[1:] != gs[:-1]]]
                values[T["gene"][first], j] = tv[first, j]
                transcript[T["gene"][first], j] = first
        return values, transcript

    @property
    def annot(self) -> dict:
        """The annotation index: body (distinct gene bodies), exon, utr5, utr3 (merged)."""
        if self._annot is None:
            Lk, F = self.links, self.features

            def merged(k):
                return F.take(np.unique(Lk["feature"][Lk["kind"] == k])).merge()
            self._annot = {"body": self.spans.take(np.unique(self.genes["span"])),
                           "exon": merged(0), "utr5": merged(2), "utr3": merged(3)}
        return self._annot

    def labels(self, L, *, r: int = 1000) -> np.ndarray:
        """Region label code per row of ``L`` (index into ``LABELS``); the
        highest-priority class wins: Promoter-TSS (gene starts ± ``r``) > 5UTR >
        3UTR > Exonic > Intronic > Intergenic."""
        L = self._meet(L)
        a = self.annot
        out = np.zeros(len(L), np.int8)
        for code, key in ((1, "body"), (2, "exon"), (3, "utr3"), (4, "utr5")):
            out[L.overlap_any(a[key])] = code
        prom = self.tss.take(np.unique(self.genes["tss"])).slop(r).merge()
        out[L.overlap_any(prom)] = 5
        return out

    def annotations(self, L, *, r: int = 1000):
        """Region label per row of ``L`` as a DataFrame (uid, annotation)."""
        import pandas as pd
        lab = self.labels(L, r=r)
        return pd.DataFrame({"uid": L.uid, "annotation": LABELS[lab]})

    def nearest(self, L, *, max_distance: Optional[int] = None):
        """The nearest gene start per row of ``L``: DataFrame(gene, gene_name, distance),
        distance signed by the gene's strand (negative upstream); ``(-1, None, NaN)``
        where there is none (or it is farther than ``max_distance``)."""
        import pandas as pd
        L = self._meet(L)
        G = self.genes
        starts = np.unique(G["tss"])
        S = self.tss.take(starts)
        j, d = L.nearest(S)
        ng = len(self)
        lowest = np.full(len(starts), ng, np.int64)                   # lowest gene row per start
        np.minimum.at(lowest, np.searchsorted(starts, G["tss"]), np.arange(ng))
        ok = j >= 0
        if max_distance is not None:
            ok &= d <= max_distance
        jj = np.maximum(j, 0)
        gene = np.where(ok, lowest[jj] if len(starts) else -1, -1)
        gg = np.maximum(gene, 0)
        below = L.ends <= (S.starts[jj] if len(starts) else 0)       # the row lies below the start
        minus = G["strand"][gg] == 2 if ng else np.zeros(len(L), bool)
        sign = np.where(below != minus, -1.0, 1.0)
        dist = np.where(ok, sign * d, np.nan)
        dist[ok & (d == 0)] = 0.0
        names = np.where(ok, G["gene_name"][gg] if ng else None, None).astype(object)
        return pd.DataFrame({"gene": gene.astype(np.int64), "gene_name": names, "distance": dist.astype(np.float64)})

    # ── export ────────────────────────────────────────────────────────────
    @staticmethod
    def _coords(L, rows) -> dict:
        """chrom / start / end / strand of rows ``rows`` of ``L`` (categoricals as ``Loci.to_pandas``)."""
        import pandas as pd
        a = L.assembly
        codes = L.codes[rows]
        used = np.unique(codes)
        used = used[np.argsort(a.rank[used])] if len(used) else used
        pos = np.full(len(a.names), -1, np.int64)
        pos[used] = np.arange(len(used))
        return {"chrom": pd.Categorical.from_codes(pos[codes], [a.names[c] for c in used]),
                "start": L.starts[rows], "end": L.ends[rows],
                "strand": pd.Categorical.from_codes(L.strands[rows], [".", "+", "-"])}

    def to_pandas(self, table: str = "genes"):
        """One record table as a DataFrame with the coordinates of its interval and its
        links spelled out: 'genes', 'transcripts' or 'links'."""
        import pandas as pd
        G, T, Lk = self.genes, self.transcripts, self.links
        tid = T["transcript_id"]
        if table == "genes":
            d = self._coords(self.spans, G["span"])
            d["tss_start"] = self.tss.starts[G["tss"]]
            for k in ("gene_id", "gene_name", "gene_type", "span", "tss"):
                d[k] = G[k]
            if "canonical" in G:
                c = G["canonical"]
                d["canonical"] = np.where(c >= 0, tid[np.maximum(c, 0)] if len(tid) else None, None)
            skip = set(_NEED["genes"]) | {"canonical"}
            d.update({k: v for k, v in G.items() if k not in skip})
        elif table == "transcripts":
            d = self._coords(self.spans, T["span"])
            d["tss_start"] = self.tss.starts[T["tss"]]
            d["transcript_id"], d["gene"] = tid, T["gene"]
            d["gene_id"], d["gene_name"] = G["gene_id"][T["gene"]], G["gene_name"][T["gene"]]
            d["span"], d["tss"] = T["span"], T["tss"]
            skip = set(_NEED["transcripts"])
            d.update({k: v for k, v in T.items() if k not in skip})
        elif table == "links":
            tr = Lk["transcript"]
            d = self._coords(self.features, Lk["feature"])
            d["kind"] = _GTF_KIND[Lk["kind"]]
            d["exon_number"], d["transcript"] = Lk["exon_number"], tr
            d["transcript_id"] = tid[tr]
            d["gene_id"] = G["gene_id"][T["gene"][tr]]
            d["feature"] = Lk["feature"]
            skip = set(_NEED["links"])
            d.update({k: v for k, v in Lk.items() if k not in skip})
        elif table == "features":
            raise ValueError("table 'features' is now 'links' (the records); the distinct intervals are "
                             "G.features.to_pandas()")
        else:
            raise ValueError(f"table must be 'genes', 'transcripts' or 'links', got {table!r}")
        return pd.DataFrame(d)

    def to_polars(self, table: str = "genes"):
        import polars as pl
        return pl.from_pandas(self.to_pandas(table))

    def to_arrow(self, table: str = "genes"):
        import pyarrow as pa
        return pa.Table.from_pandas(self.to_pandas(table), preserve_index=False)

    def to_gtf(self, path: str) -> str:
        """Write the records back as a GTF (1-based): genes, then transcripts, then links, in record order."""
        G, T, Lk = self.genes, self.transcripts, self.links
        S, F = self.spans, self.features
        names = S.assembly.names
        gid, gname, gtype = G["gene_id"], G["gene_name"], G["gene_type"]
        tid, tgene = T["transcript_id"], T["gene"]
        with open(path, "w") as f:
            for i, s in enumerate(G["span"].tolist()):
                f.write(f"{names[S.codes[s]]}\tgenomeblocks\tgene\t{S.starts[s] + 1}\t{S.ends[s]}\t.\t"
                        f"{STRANDS[S.strands[s]]}\t.\tgene_id \"{gid[i]}\"; gene_name \"{gname[i]}\"; "
                        f"gene_type \"{gtype[i]}\";\n")
            for k, s in enumerate(T["span"].tolist()):
                gi = tgene[k]
                f.write(f"{names[S.codes[s]]}\tgenomeblocks\ttranscript\t{S.starts[s] + 1}\t{S.ends[s]}\t.\t"
                        f"{STRANDS[S.strands[s]]}\t.\tgene_id \"{gid[gi]}\"; transcript_id \"{tid[k]}\"; "
                        f"gene_name \"{gname[gi]}\"; gene_type \"{gtype[gi]}\";\n")
            ltr, lkind, lnum = Lk["transcript"], Lk["kind"], Lk["exon_number"]
            for j, x in enumerate(Lk["feature"].tolist()):
                k = ltr[j]
                gi = tgene[k]
                f.write(f"{names[F.codes[x]]}\tgenomeblocks\t{_GTF_KIND[lkind[j]]}\t{F.starts[x] + 1}\t"
                        f"{F.ends[x]}\t.\t{STRANDS[F.strands[x]]}\t.\tgene_id \"{gid[gi]}\"; "
                        f"transcript_id \"{tid[k]}\"; gene_name \"{gname[gi]}\"; exon_number \"{lnum[j]}\";\n")
        return path

    def to_bed12(self, path: Optional[str] = None, *, canonical: bool = True):
        """One BED12 line per gene with a transcript — its canonical isoform when
        selected, else its longest — with exons as blocks (what IGV / UCSC draw)."""
        T, Lk, F, S = self.transcripts, self.links, self.features, self.spans
        rep = self.representative(canonical=canonical)
        tx = rep[rep >= 0]
        ex = Lk["kind"] == 0
        f_tx = Lk["transcript"][ex]
        f_s, f_e = F.starts[Lk["feature"][ex]], F.ends[Lk["feature"][ex]]
        o = np.lexsort((f_s, f_tx))
        f_tx, f_s, f_e = f_tx[o], f_s[o], f_e[o]
        lo, hi = np.searchsorted(f_tx, tx), np.searchsorted(f_tx, tx, side="right")
        # thickStart / thickEnd: the CDS span of the transcript (thickStart == thickEnd when non-coding)
        nt = len(T["gene"])
        cds = Lk["kind"] == 1
        cs = np.full(nt, np.iinfo(np.int64).max)
        ce = np.full(nt, -1, np.int64)
        if cds.any():
            np.minimum.at(cs, Lk["transcript"][cds], F.starts[Lk["feature"][cds]])
            np.maximum.at(ce, Lk["transcript"][cds], F.ends[Lk["feature"][cds]])
        names, tgene, tspan = self.genes["gene_name"], T["gene"], T["span"]
        lines = []
        for t, a, b in zip(tx.tolist(), lo.tolist(), hi.tolist()):
            sp = tspan[t]
            s, e = int(S.starts[sp]), int(S.ends[sp])
            bs, be = (f_s[a:b], f_e[a:b]) if b > a else (np.array([s]), np.array([e]))
            ts, te = (int(cs[t]), int(ce[t])) if ce[t] > cs[t] else (e, e)
            lines.append(f"{S.assembly.names[S.codes[sp]]}\t{s}\t{e}\t{names[tgene[t]]}\t0\t"
                         f"{STRANDS[S.strands[sp]]}\t{ts}\t{te}\t0\t{len(bs)}\t"
                         f"{','.join(str(int(x)) for x in be - bs)}\t{','.join(str(int(x)) for x in bs - s)}")
        text = "\n".join(lines)
        if path is None:
            return text
        with open(path, "w") as f:
            f.write(text + "\n")
        return path

    def representative(self, *, canonical: bool = True) -> np.ndarray:
        """One transcript row per gene record (-1 = no transcript): the canonical one
        (when selected), else the longest body, ties to the lowest row."""
        T = self.transcripts
        out = np.full(len(self), -1, np.int64)
        if len(T["gene"]):
            tlen = (self.spans.ends - self.spans.starts)[T["span"]]
            order = np.lexsort((-tlen, T["gene"]))
            g_sorted = T["gene"][order]
            tx = order[np.r_[True, g_sorted[1:] != g_sorted[:-1]]]
            out[T["gene"][tx]] = tx
        if canonical and "canonical" in self.genes:
            c = self.genes["canonical"]
            out = np.where(c >= 0, c, out)
        return out

    def save(self, path: str):
        """``path/`` gets the six tables as parquet (records and intervals) + meta.json."""
        import json
        import os

        import pyarrow as pa
        import pyarrow.parquet as pq
        os.makedirs(path, exist_ok=True)
        for name in ("genes", "transcripts", "links"):
            t = getattr(self, name)
            pq.write_table(pa.table({k: pa.array(v) for k, v in t.items()}), os.path.join(path, f"{name}.parquet"))
        for name in ("spans", "tss", "features"):
            getattr(self, name).save(os.path.join(path, f"{name}.parquet"))
        with open(os.path.join(path, "meta.json"), "w") as f:
            json.dump({"filename": self.filename, "format": _FORMAT, "coordinates": "0-based half-open"}, f)

    @classmethod
    def load(cls, path: str, *, assembly: Optional[Assembly] = None) -> "Genes":
        """A Genes written by :meth:`save` (format ``genomeblocks.Genes/3``)."""
        import json
        import os

        import pyarrow.parquet as pq
        with open(os.path.join(path, "meta.json")) as f:
            meta = json.load(f)
        if meta.get("format") != _FORMAT:
            raise ValueError(f"{path}: format {meta.get('format')!r}, not {_FORMAT!r}; older Genes folders are "
                             f"not read: rebuild with Genes.read(...) and save it again")
        a = assembly if assembly is not None else Assembly()
        loci = [Loci.load(os.path.join(path, f"{n}.parquet"), assembly=a) for n in ("spans", "tss", "features")]
        recs = []
        for n in ("genes", "transcripts", "links"):
            t = pq.read_table(os.path.join(path, f"{n}.parquet"))
            recs.append({c: t.column(c).to_numpy() for c in t.column_names})
        return cls(*recs, *loci, filename=meta.get("filename"))

    # ── like a DataFrame (the genes frame) ────────────────────────────────
    @property
    def columns(self) -> list:
        return list(self.take(np.zeros(0, np.int64)).to_pandas("genes").columns)

    def describe(self):
        """One-table summary of the six tables."""
        import pandas as pd
        c = self.counts()
        G = self.genes
        rows = [("genes", c["genes"]), ("transcripts", c["transcripts"]), ("exons", c["exons"]),
                ("CDS", c["CDS"]), ("UTR", c["UTR"]), ("spans", len(self.spans)), ("tss", len(self.tss)),
                ("features", len(self.features)),
                ("chromosomes", int(len(np.unique(self.spans.codes[G["span"]])))),
                ("gene types", int(len(np.unique(G["gene_type"].astype(str))))),
                ("canonical isoforms", "selected" if "canonical" in G else "not selected"),
                ("coordinates", "0-based, half-open")]
        return pd.DataFrame(rows, columns=["", "value"]).set_index("").rename_axis(None)

    summary = describe

    # ── display ───────────────────────────────────────────────────────────
    def counts(self) -> dict:
        k = self.links["kind"]
        return {"genes": len(self), "transcripts": len(self.transcripts["gene"]),
                "exons": int((k == 0).sum()), "CDS": int((k == 1).sum()), "UTR": int((k >= 2).sum())}

    def __repr__(self):
        c = self.counts()
        return f"Genes({c['genes']:,} genes, {c['transcripts']:,} transcripts, {c['exons']:,} exons)"

    def _repr_html_(self):
        from ._display import kv_html
        c = self.counts()
        mb = (sum(a.nbytes for L in (self.spans, self.tss, self.features)
                  for a in (L.codes, L.starts, L.ends, L.strands))
              + sum(v.nbytes for t in (self.genes, self.transcripts, self.links) for v in t.values())) / 1e6
        return kv_html("Genes · 3 record tables → 3 interval tables", [
            ("genes", f"{c['genes']:,} records  (gene_id, gene_name, gene_type; span, tss → rows)"),
            ("transcripts", f"{c['transcripts']:,} records  (transcript_id; gene, span, tss → rows)"),
            ("links", f"{c['exons']:,} exon · {c['CDS']:,} CDS · {c['UTR']:,} UTR  (transcript, feature → rows)"),
            ("intervals", f"{len(self.spans):,} spans · {len(self.tss):,} tss · {len(self.features):,} features "
                          f"(each distinct)"),
            ("coordinates", f"0-based half-open · {mb:.1f} MB of arrays"),
            ("annotation index", "built" if self._annot is not None else "built on first use"),
        ])


class _Records(Props):
    """The ``Props`` of a ``Genes`` record table: a refused change of a frozen index
    key adds the owner's fix to the ``Props`` message."""

    __slots__ = ()

    def _refused(self, call, *args):
        try:
            return call(*args)
        except ValueError as e:
            if "frozen key" not in str(e):
                raise
            raise ValueError(f"{e}: build a new Genes (select_isoforms, take, or the Genes constructor)") from None

    def __setitem__(self, k, v):
        self._refused(super().__setitem__, k, v)

    def __delitem__(self, k):
        self._refused(super().__delitem__, k)

    def pop(self, k, *default):
        return self._refused(super().pop, k, *default)

    def popitem(self):
        return self._refused(super().popitem)

    def clear(self):
        self._refused(super().clear)

    def update(self, *args, **kwargs):
        self._refused(lambda: super(_Records, self).update(*args, **kwargs))


def _record_table(what: str, t) -> Props:
    """A record table as a Props with frozen index keys: required columns present,
    every column read-only in its dtype (a read-only array of that dtype is shared),
    all columns of one length."""
    if not isinstance(t, dict):
        raise TypeError(f"Genes: {what} must be a dict or Props of columns, got {type(t).__name__}")
    missing = [k for k in _NEED[what] if k not in t]
    if missing:
        raise ValueError(f"Genes: the {what} table lacks the column(s) {missing}; "
                         f"build with Genes.read / read_ucsc / from_frame")
    cols = {k: freeze(v, _DTYPE.get(k)) for k, v in t.items()}
    n = len(cols[_NEED[what][0]])
    for k, v in cols.items():
        if v.ndim != 1 or len(v) != n:
            raise ValueError(f"Genes: column {k!r} of the {what} table has {len(v)} values for {n} records")
    return _Records(cols, frozen=_INDEX[what])


def _in_range(what: str, col: str, v: np.ndarray, hi: int, lo: int = 0):
    """ValueError naming the table, the column and the first record pointing outside [lo, hi)."""
    if len(v) and (v.min() < lo or v.max() >= hi):
        i = int(np.flatnonzero((v < lo) | (v >= hi))[0])
        raise ValueError(f"Genes: {what}.{col}[{i}] = {int(v[i])} is out of range [{lo}, {hi})")


def _all_missing(s) -> bool:
    """True when a polars column holds only nulls (and NaN, for a float column)."""
    miss = s.is_null()
    if s.dtype.is_float():
        miss = miss | s.is_nan()
    return bool(miss.all())

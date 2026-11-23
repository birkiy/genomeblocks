"""Expression: a features x samples matrix whose rows are the records of a
:class:`~genomeblocks.Genes` table (or the rows of a :class:`~genomeblocks.Loci`).

    import genomeblocks as gb
    G = gb.Genes.make("gencode.gtf")
    E = gb.Expression.make("salmon/*/quant.sf", genes=G)       # tximport -> aligned to G.genes
    E.counts[i], E.tpm[i]                                       # gene record i, one value per sample
    E.samples["condition"] = ["WT", "WT", "KO", "KO"]
    tpm_at_tss = E.tpm.mean(axis=1)                             # no join: the row is the key

Layers (``counts``; ``tpm``, ``length`` when the quantifier gives them) are
read-only float64 arrays of shape (n features, m samples), held in a
:class:`~genomeblocks._props.Props`. With ``genes=`` the rows are exactly the
records of ``G.genes`` (``level="gene"``) or ``G.transcripts``
(``level="transcript"``): an input feature that matches no record is dropped
and counted (``E.unmatched``), a record the input did not quantify is NaN in
every layer (``E.missing``). With ``loci=`` the rows are the rows of that
``Loci``. Without either, rows are the input's features in file order and
:meth:`Expression.align` lines them up later.

Inputs: salmon ``quant.sf`` / ``quant.genes.sf``, kallisto ``abundance.tsv``,
RSEM ``.genes.results`` / ``.isoforms.results``, featureCounts, STAR
``ReadsPerGene.out.tab``, HTSeq-count, nf-core/rnaseq matrices, any id +
samples matrix (tab-, comma- or whitespace-separated text, parquet), the
Human Protein Atlas long table, any of these gzipped or alone in a ``.zip``;
any frame (:meth:`Expression.from_frame`) and an AnnData
(:meth:`Expression.from_anndata`). Formats are sniffed from the header; polars
parses.

Transcript-level inputs are summarised to genes over ``transcripts.gene``
exactly as ``tximport::summarizeToGene`` (:meth:`Expression.to_genes`).
Normalisation (:meth:`Expression.cpm`, :meth:`Expression.tmm`,
:meth:`Expression.size_factors`, :meth:`Expression.filter_by_expr`) is pure
numpy from :mod:`genomeblocks._norm`.
"""
from __future__ import annotations

import glob as _glob
import gzip
import io
import os
import re
import warnings
from typing import Dict, List, Optional

import numpy as np

from ._props import Props, freeze
from ._table import TableMixin

LEVELS = ("gene", "transcript", "loci")
HOW = ("counts", "scaled_tpm", "length_scaled_tpm")

_SALMON = ["Name", "Length", "EffectiveLength", "TPM", "NumReads"]
_KALLISTO = ["target_id", "length", "eff_length", "est_counts", "tpm"]
_RSEM_GENE = ["gene_id", "transcript_id(s)", "length", "effective_length", "expected_count", "TPM", "FPKM"]
_RSEM_TX = ["transcript_id", "gene_id", "length", "effective_length", "expected_count", "TPM", "FPKM", "IsoPct"]
_STAR_ROWS = ("N_unmapped", "N_multimapping", "N_noFeature", "N_ambiguous")
_PER_SAMPLE_FILES = {"quant.sf": "parent", "quant.genes.sf": "parent", "abundance.tsv": "parent"}
_NAME_COLUMNS = ("gene_name", "gene_symbol", "symbol", "genesymbol", "gene_names", "external_gene_name")
_LENGTH_COLUMNS = ("length", "gene_length", "eff_length", "effectivelength", "effective_length")
_DROP_COLUMNS = ("chr", "start", "end", "strand", "gene_type", "gene_biotype", "biotype", "transcript_type",
                 "gene_id", "transcript_id", "tx", "transcript")
_HPA_VALUES = (("nTPM", "ntpm"), ("nCPM", "ncpm"))
_REGION_RE = re.compile(r"^(\S+?)[:_\-](\d+)[\-_:](\d+)(?:\([+\-.]\))?$")
_BAM_RE = re.compile(r"(\.(bam|sam|cram))$", re.IGNORECASE)
_BAM_TAILS = (".sorted", ".markdup", ".mkdup", ".dedup", ".filtered", ".rmdup", ".mLb.clN", ".mLb.mkD",
              ".Lb.clN", "Aligned.sortedByCoord.out", "Aligned.out", ".sortedByCoord.out")
_FILE_TAILS = (".gz", ".txt", ".tsv", ".csv", ".tab", ".counts", ".count", ".genes.results", ".isoforms.results",
               ".htseq", ".featureCounts", ".parquet")
_GZIP = (".gz", ".bgz")
_OTHER_COMPRESSION = (".bz2", ".xz", ".zst", ".zstd", ".lz4", ".lzma", ".7z")
_IGNORED = "ignored non-numeric column(s)"


def _own(a: np.ndarray) -> np.ndarray:
    """Mark an array this module just created read-only, so the constructor
    shares it instead of copying it a second time."""
    a.flags.writeable = False
    return a


# ── input files ─────────────────────────────────────────────────────────────

class _Source:
    """One input file: the name the naming rules see (a ``.zip`` member stands
    for its archive), whether it is gzip or Parquet, and its bytes when it
    came out of a ``.zip`` or a gzip file (decompressed once, when polars
    reads it; the first lines are streamed)."""

    def __init__(self, path):
        p = str(path)
        self.path = p
        self.data = None
        name = p
        if p.lower().endswith(".zip"):
            import zipfile
            with zipfile.ZipFile(p) as z:
                members = [i for i in z.infolist() if not i.is_dir()]
                if len(members) != 1:
                    raise ValueError(f"{p}: a .zip must hold exactly one file; it holds {len(members)}: "
                                     f"{[m.filename for m in members]}")
                self.data = z.read(members[0])
            name = os.path.join(os.path.dirname(p), members[0].filename)
        low = name.lower()
        bad = next((s for s in _OTHER_COMPRESSION + (".zip",) if low.endswith(s)), None)
        if bad is not None:
            raise ValueError(f"{name}: {bad} files are not read; compress with gzip or zip one file")
        self.name = name
        self.gz = low.endswith(_GZIP)
        if self.gz and self.data is not None:
            self.data = gzip.decompress(self.data)
            self.gz = False
        self.parquet = self._head_bytes(4) == b"PAR1"

    def _head_bytes(self, n: int) -> bytes:
        if self.data is not None:
            return self.data[:n]
        with (gzip.open(self.path, "rb") if self.gz else open(self.path, "rb")) as f:
            return f.read(n)

    @property
    def base(self) -> str:
        """The file name without a gzip suffix."""
        b = os.path.basename(self.name)
        for s in _GZIP:
            if b.lower().endswith(s):
                return b[: -len(s)]
        return b

    def handle(self):
        """What polars reads: the path of a plain file, else a fresh buffer over the bytes."""
        if self.gz and self.data is None:
            with gzip.open(self.path, "rb") as f:          # gzip and block-gzip alike
                self.data = f.read()
        return self.path if self.data is None else io.BytesIO(self.data)

    def text(self):
        if self.data is not None:
            return io.TextIOWrapper(io.BytesIO(self.data), encoding="utf-8", errors="replace")
        if self.gz:
            return gzip.open(self.path, "rt", encoding="utf-8", errors="replace")
        return open(self.path, encoding="utf-8", errors="replace")

    def head_lines(self, n: int = 8) -> List[str]:
        out = []
        with self.text() as f:
            for line in f:
                out.append(line.rstrip("\r\n"))
                if len(out) >= n:
                    break
        return out


def _sep_of(src: _Source, line: str) -> str:
    if src.base.lower().endswith(".csv"):
        return ","
    if "\t" in line:
        return "\t"
    return "," if "," in line else " "


def _split(line: str, sep: str) -> List[str]:
    return line.split() if sep == " " else [f.strip() for f in line.split(sep)]


_BLOCK = "\0block"                      # _read_delim's key for the trailing numeric columns as one matrix


def _read_delim(src: _Source, *, header: bool, skip: int = 0, sep: Optional[str] = "\t", numeric=(),
                numeric_after=None):
    """A table as ``(column names, {name: numpy array})``: ``numeric``
    columns (by name), and every column from position ``numeric_after`` on,
    as float64 (a value that is not a number is NaN); the rest as they are
    (text as object strings). Delimited text, whitespace-separated text and
    Parquet all go through polars."""
    import polars as pl
    numeric = set(numeric)
    try:
        if src.parquet:
            df = pl.read_parquet(src.handle())
            names = list(df.columns)
        elif sep == " ":
            df, names = _read_whitespace(src, header=header, skip=skip)
        else:
            opts = dict(separator=sep, has_header=header, skip_rows=skip, quote_char=None,
                        truncate_ragged_lines=True)
            # the header first, so the numeric columns are parsed as numbers while reading (in parallel)
            # instead of read as text and cast column by column afterwards
            head = pl.read_csv(src.handle(), infer_schema_length=0, n_rows=0, **opts)
            names = [f"c{i}" for i in range(head.width)] if not header else list(head.columns)
            num = numeric | (set(names[numeric_after:]) if numeric_after is not None else set())
            cols = list(head.columns)
            df = pl.read_csv(src.handle(), infer_schema_length=0, ignore_errors=True,
                             schema_overrides={cols[i]: pl.Float64 for i, n in enumerate(names) if n in num}, **opts)
            df.columns = names
    except Exception as e:                           # noqa: BLE001 — polars has many error classes
        raise ValueError(f"{src.name}: cannot read as a delimited table: {e}") from None
    num = numeric | (set(names[numeric_after:]) if numeric_after is not None else set())
    if src.parquet or sep == " ":
        df = pl.DataFrame([df[c].cast(pl.Float64, strict=False) if c in num else df[c] for c in names])
    out = {}
    if numeric_after is not None and len(names) > numeric_after:
        # the trailing numeric block (a count matrix) as one 2-D array; its columns are views of it
        block = pl.DataFrame(df.get_columns()[numeric_after:]).to_numpy()   # no select(): it goes through the lazy engine
        out[_BLOCK] = block
        for j, c in enumerate(names[numeric_after:]):
            out[c] = block[:, j]
    for c in names:
        if c not in out:
            s_ = df[c]
            out[c] = s_.to_numpy() if c in num else s_.to_numpy().astype(object)
    return names, out


def _read_whitespace(src: _Source, *, header: bool, skip: int):
    """Whitespace-separated text: a run of spaces and tabs is one separator
    (polars takes a one-byte separator only, so lines are split here); rows
    longer than the header are cut, shorter ones padded with nulls."""
    import polars as pl
    with src.text() as f:
        rows = [line.split() for k, line in enumerate(f) if k >= skip and line.strip()]
    if not rows:
        raise ValueError("no data lines")
    if header:
        names, rows = rows[0], rows[1:]
    else:
        names = [f"c{i}" for i in range(len(rows[0]))]
    w = len(names)
    cols = [[r[j] if j < len(r) else None for r in rows] for j in range(w)]
    return pl.DataFrame({n: pl.Series(n, c, dtype=pl.String) for n, c in zip(names, cols)}), names


def _is_number(s) -> bool:
    try:
        float(s)
        return True
    except (TypeError, ValueError):
        return str(s).strip().upper() in ("NA", "NAN", "")


# ── the formats ─────────────────────────────────────────────────────────────

class _Table:
    """What one input file holds: ids, optional names, layers (n x k), k sample names."""

    def __init__(self, ids, layers, samples, *, names=None, level=None, fmt="", notes=(), dropped=()):
        self.ids = np.asarray(ids, dtype=object)
        self.names = None if names is None else np.asarray(names, dtype=object)
        self.layers = {k: np.asarray(v, dtype=np.float64) for k, v in layers.items()}
        self.samples = [str(s) for s in samples]
        self.level = level
        self.fmt = fmt
        self.notes = list(notes)
        self.dropped = list(dropped)            # columns dropped for being mostly non-numeric (warned by make)
        n, k = len(self.ids), len(self.samples)
        for name, v in self.layers.items():
            if v.shape != (n, k):
                raise ValueError(f"{fmt}: layer {name!r} has shape {v.shape}, expected {(n, k)}")


def sniff_format(path) -> dict:
    """What a quantification file is: ``{'format', 'header', 'skip', 'sep', 'level'}``.

    Recognised by the header line (Parquet: its column names): salmon,
    kallisto, RSEM, featureCounts, STAR ``ReadsPerGene``, HTSeq-count (two
    columns), the Human Protein Atlas long table (``hpa``), nf-core / generic
    matrices (an id column, then samples).
    """
    return _sniff(_Source(path))


def _sniff(src: _Source) -> dict:
    base = src.base
    if src.parquet:
        import polars as pl
        fields = list(pl.read_parquet_schema(src.handle()))
        lines, skip, sep = [], 0, None
    else:
        lines = src.head_lines()
        if not lines:
            raise ValueError(f"{src.name}: empty file")
        skip = 0
        if lines[0].startswith("# Program:featureCounts"):
            skip = 1
        while skip < len(lines) and (not lines[skip].strip() or (lines[skip].startswith("#") and skip > 0)):
            skip += 1
        if skip >= len(lines):
            raise ValueError(f"{src.name}: no data lines")
        first = lines[skip]
        sep = _sep_of(src, first)
        fields = _split(first, sep)
    if not fields:
        raise ValueError(f"{src.name}: no columns")
    low = [f.lower() for f in fields]
    info = {"format": "matrix", "header": True, "skip": skip, "sep": sep, "level": None}
    if fields[:5] == _SALMON:
        info.update(format="salmon", level="gene" if base == "quant.genes.sf" else "transcript")
    elif fields[:5] == _KALLISTO:
        info.update(format="kallisto", level="transcript")
    elif fields[:7] == _RSEM_GENE:
        info.update(format="rsem", level="gene")
    elif fields[:5] == _RSEM_TX[:5]:
        info.update(format="rsem", level="transcript")
    elif low[:6] == ["geneid", "chr", "start", "end", "strand", "length"]:
        # the '# Program:featureCounts' line alone is not enough: a table cut down to the id and the
        # count columns keeps that line and is a plain matrix
        info.update(format="featurecounts", level=None)
    elif fields[:2] == ["Gene", "Gene name"] and len(fields) >= 4 and \
            any(v in fields[3:] for v, _ in _HPA_VALUES):
        info.update(format="hpa", level="gene")
    elif not src.parquet and fields[0] in _STAR_ROWS:
        info.update(format="star", header=False)
    elif not src.parquet and len(fields) == 2 and _is_number(fields[1]) and not _is_number(fields[0]):
        info.update(format="htseq", header=False)
    else:
        if len(fields) < 2:
            raise ValueError(f"{src.name}: expected an id column followed by sample columns, got one column")
        # a header-less matrix: every field but the first is a number
        if not src.parquet and all(_is_number(f) for f in fields[1:]) and not _is_number(fields[0]) \
                and len(lines) > skip + 1:
            info["header"] = False
        if low[0] in ("tx", "transcript_id", "transcript", "target_id"):
            info["level"] = "transcript"
        elif low[0] in ("gene_id", "geneid", "gene", "ensembl_gene_id", "gene_name"):
            info["level"] = "gene"
    return info


def _layer_name_from_path(path) -> str:
    low = os.path.basename(str(path)).lower()
    if "tpm" in low:
        return "tpm"
    if "fpkm" in low:
        return "fpkm"
    if "length_scaled" in low:
        return "counts_length_scaled"
    if "counts_scaled" in low or "scaled" in low:
        return "counts_scaled"
    return "counts"


def _bam_stem(name: str) -> str:
    s = os.path.basename(str(name))
    s = _BAM_RE.sub("", s)
    changed = True
    while changed:
        changed = False
        for t in _BAM_TAILS:
            if s.endswith(t) and len(s) > len(t):
                s = s[: -len(t)]
                changed = True
    return s.rstrip("._")


def sample_name(path) -> str:
    """The sample a per-sample file belongs to: the directory for salmon /
    kallisto layouts, else the file name without its format suffix."""
    p = str(path)
    base = os.path.basename(p)
    if base in _PER_SAMPLE_FILES or base.removesuffix(".gz") in _PER_SAMPLE_FILES:
        return os.path.basename(os.path.dirname(os.path.abspath(p))) or base
    if base.endswith("ReadsPerGene.out.tab"):
        return base[: -len("ReadsPerGene.out.tab")].rstrip("._") or base
    s = base
    changed = True
    while changed:
        changed = False
        for t in _FILE_TAILS:
            if s.lower().endswith(t) and len(s) > len(t):
                s = s[: -len(t)]
                changed = True
    return s


def read_table(path, *, strand: str = "auto", sample: str | None = None) -> _Table:
    """One quantification file as a :class:`_Table` (internal; :meth:`Expression.make` is the API).
    Never prints or warns: format notes are kept in ``notes``."""
    src = _Source(path)
    info = _sniff(src)
    fmt, sep, skip = info["format"], info["sep"], info["skip"]
    name = sample if sample is not None else sample_name(src.name)
    if fmt == "salmon":
        names, d = _read_delim(src, header=True, skip=skip, sep=sep, numeric=_SALMON[1:])
        return _Table(d["Name"], {"counts": d["NumReads"][:, None], "tpm": d["TPM"][:, None],
                                  "length": d["EffectiveLength"][:, None]}, [name], level=info["level"], fmt=fmt)
    if fmt == "kallisto":
        names, d = _read_delim(src, header=True, skip=skip, sep=sep, numeric=_KALLISTO[1:])
        return _Table(d["target_id"], {"counts": d["est_counts"][:, None], "tpm": d["tpm"][:, None],
                                       "length": d["eff_length"][:, None]}, [name], level="transcript", fmt=fmt)
    if fmt == "rsem":
        numeric = ["length", "effective_length", "expected_count", "TPM", "FPKM"]
        names, d = _read_delim(src, header=True, skip=skip, sep=sep, numeric=numeric)
        idc = "gene_id" if info["level"] == "gene" else "transcript_id"
        return _Table(d[idc], {"counts": d["expected_count"][:, None], "tpm": d["TPM"][:, None],
                               "length": d["effective_length"][:, None]}, [name], level=info["level"], fmt=fmt)
    if fmt == "featurecounts":
        names, d = _read_delim(src, header=True, skip=skip, sep=sep, numeric_after=5)
        samples = names[6:]
        if not samples:
            counts = np.zeros((len(d[names[0]]), 0))
        elif _BLOCK in d and list(names[-len(samples):]) == list(samples):
            counts = d[_BLOCK][:, -len(samples):]                         # the samples close the numeric block
        else:
            counts = np.column_stack([d[c] for c in samples])
        length = d[names[5]]
        return _Table(d[names[0]], {"counts": counts, "length": np.repeat(length[:, None], len(samples), axis=1)},
                      [_bam_stem(c) for c in samples], level=None, fmt=fmt)
    if fmt == "hpa":
        return _hpa_table(src, info)
    if fmt == "star":
        names, d = _read_delim(src, header=False, skip=skip, sep=sep, numeric=["c1", "c2", "c3"])
        ids = d["c0"]
        body = ~np.isin(ids.astype(str), _STAR_ROWS)
        tot = {k: np.nansum(d[k][body]) for k in ("c1", "c2", "c3")}
        notes = []
        pick = {"none": "c1", "unstranded": "c1", "forward": "c2", "yes": "c2", "reverse": "c3"}.get(str(strand).lower())
        if pick is None:
            if strand != "auto":
                raise ValueError(f"strand must be 'auto', 'none', 'forward' or 'reverse', got {strand!r}")
            hi, lo = max(tot["c2"], tot["c3"]), min(tot["c2"], tot["c3"])
            if hi > 2 * max(lo, 1):
                pick = "c2" if tot["c2"] >= tot["c3"] else "c3"
                notes.append(f"STAR strand=auto: {'forward' if pick == 'c2' else 'reverse'}-stranded counts "
                             f"(column {3 if pick == 'c2' else 4}; the other strand has far fewer reads)")
            else:
                pick = "c1"
                notes.append("STAR strand=auto: the two stranded columns are alike; using the unstranded counts "
                             "(column 2)")
        return _Table(ids[body], {"counts": d[pick][body][:, None]}, [name], level=None, fmt=fmt, notes=notes)
    if fmt == "htseq":
        names, d = _read_delim(src, header=False, skip=skip, sep=sep, numeric=["c1"])
        ids = d["c0"]
        special = np.char.startswith(ids.astype(str), "__")
        notes = [f"dropped the {int(special.sum())} HTSeq summary rows (__no_feature, __ambiguous, ...)"] \
            if special.any() else []
        return _Table(ids[~special], {"counts": d["c1"][~special][:, None]}, [name], level=None, fmt=fmt, notes=notes)
    # a matrix: id column, optional name column, numeric sample columns
    names, d = _read_delim(src, header=info["header"], skip=skip, sep=sep)
    t = _matrix_table(names, d, path=src.name, level=info["level"], header=info["header"],
                      layer=_layer_name_from_path(src.name))
    if not info["header"] and sample is not None and len(t.samples) == 1:
        t.samples = [name]
    return t


def _first_seen(values: np.ndarray):
    """(distinct values in order of first appearance, code of each value)."""
    u, first, inv = np.unique(values.astype(str), return_index=True, return_inverse=True)
    order = np.argsort(first, kind="stable")
    rank = np.empty(len(u), np.int64)
    rank[order] = np.arange(len(u))
    return first[order], rank[inv.ravel()]


def _hpa_table(src: _Source, info: dict) -> _Table:
    """The Human Protein Atlas long table (``Gene``, ``Gene name``, a sample
    column, ..., ``nTPM`` / ``nCPM``) pivoted to genes x samples, both in
    order of first appearance."""
    names, d = _read_delim(src, header=True, skip=info["skip"], sep=info["sep"],
                           numeric=[v for v, _ in _HPA_VALUES])
    value, layer = next((v, k) for v, k in _HPA_VALUES if v in names[3:])
    gene, sample = d[names[0]], d[names[2]]
    first_g, g = _first_seen(gene)
    first_s, s = _first_seen(sample)
    key = g * len(first_s) + s
    _, first_k = np.unique(key, return_index=True)
    repeat = np.ones(len(key), bool)
    repeat[first_k] = False
    if repeat.any():
        r = int(np.flatnonzero(repeat)[0])
        raise ValueError(f"{src.name}: {int(repeat.sum())} repeated (gene, sample) pair(s) in the HPA table; "
                         f"the first: ({gene[r]}, {sample[r]})")
    X = np.full((len(first_g), len(first_s)), np.nan)
    X[g, s] = d[value]
    return _Table(gene[first_g], {layer: X}, [str(x) for x in sample[first_s]], names=d[names[1]][first_g],
                  level="gene", fmt="hpa")


def _to_float(a) -> np.ndarray:
    if np.asarray(a).dtype.kind in "fiub":
        return np.asarray(a, np.float64)
    import pandas as pd
    return pd.to_numeric(pd.Series(np.asarray(a, dtype=object)), errors="coerce").to_numpy(np.float64)


def _matrix_table(names, d, *, path="", level=None, header=True, ids=None, name_col=None, layer=None) -> _Table:
    """A generic id + samples matrix (from a text file, a Parquet file or a frame)."""
    cols = list(names)
    if ids is None:
        ids = cols[0]
    elif ids not in cols:
        raise KeyError(f"{path}: id column {ids!r} not found; columns are {cols}")
    rest = [c for c in cols if c != ids]
    low = {c: str(c).lower() for c in cols}
    if name_col is None:
        name_col = next((c for c in rest if low[c] in _NAME_COLUMNS), None)
    elif name_col not in cols:
        raise KeyError(f"{path}: name column {name_col!r} not found; columns are {cols}")
    rest = [c for c in rest if c != name_col]
    numeric, known, dropped, length = [], [], [], None
    for c in rest:
        v = d[c]
        if low[c] in _LENGTH_COLUMNS:
            length = _to_float(v)
            continue
        if low[c] in _DROP_COLUMNS:
            known.append(c)
            continue
        f = _to_float(v)
        fin = np.isfinite(f)
        # a sample column: every value a number, or at least half of them (NA / blanks allowed)
        if fin.all() or (len(f) and fin.sum() >= 0.5 * len(f)):
            numeric.append(c)
            d[c] = f
        else:
            dropped.append(c)
    if not numeric:
        raise ValueError(f"{path}: no numeric sample columns after the id column {ids!r}; columns are {cols}")
    counts = np.column_stack([d[c] for c in numeric])
    layers = {layer or "counts": counts}
    if length is not None:
        layers["length"] = np.repeat(length[:, None], len(numeric), axis=1)
    notes = [f"{_IGNORED} {known + dropped}"] if known or dropped else []
    samples = [_bam_stem(c) if _BAM_RE.search(str(c)) else str(c) for c in numeric] if header else \
        [f"sample{i + 1}" for i in range(len(numeric))]
    return _Table(d[ids], layers, samples, names=None if name_col is None else d[name_col], level=level,
                  fmt="matrix", notes=notes, dropped=dropped)


def _warn_dropped(where: str, dropped: list, stacklevel: int):
    if dropped:
        warnings.warn(f"{where}: dropped {len(dropped)} column(s) with fewer than half their values numeric: "
                      f"{dropped}", UserWarning, stacklevel=stacklevel)


# ── combining files ─────────────────────────────────────────────────────────

def _combine(tables: List[_Table], paths: List[str]) -> _Table:
    """Per-sample files side by side (ids identical, else the union with NaN
    and a warning); multi-sample matrices stacked as layers."""
    per_sample = [t for t in tables if len(t.samples) == 1 and t.fmt not in ("matrix", "hpa")]
    matrices = [t for t in tables if t not in per_sample]
    seen: Dict[str, int] = {}
    for t in tables:
        for n in t.notes:
            seen[n] = seen.get(n, 0) + 1
    notes = [n if c == 1 else f"{n} — {c} files" for n, c in seen.items()]
    if per_sample and matrices:
        raise ValueError("cannot mix per-sample quantification files with multi-sample matrices in one call")
    if per_sample:
        first = per_sample[0]
        same = all(len(t.ids) == len(first.ids) and np.array_equal(t.ids, first.ids) for t in per_sample[1:])
        layer_names = [k for k in first.layers if all(k in t.layers for t in per_sample)]
        if same:
            ids = first.ids
            layers = {k: np.concatenate([t.layers[k] for t in per_sample], axis=1) for k in layer_names}
        else:
            known, ids = set(), []
            for t in per_sample:
                for x in t.ids.tolist():
                    if x not in known:
                        known.add(x)
                        ids.append(x)
            ids = np.asarray(ids, dtype=object)
            pos = {x: i for i, x in enumerate(ids.tolist())}
            layers = {k: np.full((len(ids), len(per_sample)), np.nan) for k in layer_names}
            lacking = 0
            for j, t in enumerate(per_sample):
                rows = np.fromiter((pos[x] for x in t.ids.tolist()), np.int64, len(t.ids))
                lacking += len(np.unique(rows)) < len(ids)
                for k in layer_names:
                    layers[k][rows, j] = t.layers[k][:, 0]
            warnings.warn(f"the {len(per_sample)} files do not list the same features: {len(ids):,} in the union, "
                          f"{lacking} file(s) lack some of them (NaN there)", UserWarning, stacklevel=3)
        fmt = first.fmt if len({t.fmt for t in per_sample}) == 1 else "mixed"
        return _Table(ids, layers, [t.samples[0] for t in per_sample], level=first.level, fmt=fmt, notes=notes)
    first = matrices[0]
    layers = dict(first.layers)
    for t, p in zip(matrices[1:], paths[1:]):
        if not np.array_equal(t.ids, first.ids):
            raise ValueError(f"{p}: its features differ from {paths[0]}; matrices passed together must list "
                             f"the same features in the same order")
        order = [t.samples.index(s) for s in first.samples] if set(t.samples) == set(first.samples) else None
        if order is None:
            raise ValueError(f"{p}: samples {t.samples[:3]}... differ from {paths[0]}")
        for k, v in t.layers.items():
            key = k if k not in layers else f"{k}_{len(layers)}"
            layers[key] = v[:, order]
    return _Table(first.ids, layers, first.samples, names=first.names, level=first.level, fmt="matrix", notes=notes)


# ── alignment to a Genes / Loci table ───────────────────────────────────────

def _strip_version(a) -> np.ndarray:
    from .genes import _unversion                  # one version rule with the Genes lookup
    return np.asarray([_unversion(str(x)) for x in a], dtype=object)


def _pipe_cut(a) -> np.ndarray:
    return np.asarray([str(x).split("|", 1)[0] for x in a], dtype=object)


def _region_key(a) -> np.ndarray:
    out = []
    for x in a:
        m = _REGION_RE.match(str(x))
        out.append(f"{m.group(1)}:{m.group(2)}-{m.group(3)}" if m else str(x))
    return np.asarray(out, dtype=object)


def _first_index(keys) -> dict:
    ix = {}
    for i, k in enumerate(keys.tolist()):
        ix.setdefault(k, i)
    return ix


def _candidates(rows, level, key: str):
    """(rule name, table keys, transform of the input ids) to try, in order."""
    from .genes import Genes
    if isinstance(rows, Genes):
        if level == "transcript":
            tid = rows.transcripts["transcript_id"]
            base = [("transcript_id", tid, None), ("transcript_id, pipe header cut", tid, _pipe_cut),
                    ("transcript_id, version stripped", _strip_version(tid), _strip_version),
                    ("transcript_id, pipe header cut + version stripped", _strip_version(tid),
                     lambda a: _strip_version(_pipe_cut(a)))]
            by_name = []
        else:
            gid = rows.genes["gene_id"]
            base = [("gene_id", gid, None), ("gene_id, pipe header cut", gid, _pipe_cut),
                    ("gene_id, version stripped", _strip_version(gid), _strip_version),
                    ("gene_id, pipe header cut + version stripped", _strip_version(gid),
                     lambda a: _strip_version(_pipe_cut(a)))]
            by_name = [("gene_name", rows.genes["gene_name"], None)]
        if key == "auto":
            return base + by_name
        if key in ("gene_id", "transcript_id", "id"):
            return base
        if key == "gene_name":
            if level == "transcript":
                raise ValueError("key='gene_name' matches gene rows; use level='gene'")
            return by_name
        raise ValueError(f"key must be 'auto', 'gene_id', 'transcript_id' or 'gene_name' for a Genes table, got {key!r}")
    L = rows
    cands = []
    if "name" in L.cols:
        cands.append(("name", L.cols["name"], None))
    cands += [("uid", L.uid, None), ("region (chrom:start-end)", _region_key(L.uid), _region_key)]
    if key == "auto":
        return cands
    if key in ("name", "uid", "region"):
        pick = {"name": "name", "uid": "uid", "region": "region (chrom:start-end)"}[key]
        sel = [c for c in cands if c[0] == pick]
        if not sel:
            raise KeyError(f"the Loci has no {key!r} column")
        return sel
    raise ValueError(f"key must be 'auto', 'name', 'uid' or 'region' for a Loci, got {key!r}")


def _match(ids, rows, level, key: str):
    """(row index per input id, -1 = none; rule used). Every rule is tried and
    the one matching most ids wins (the first on a tie), so a file mixing
    versioned and pipe-headed ids still lands on one rule."""
    best = None
    for rule, table_keys, transform in _candidates(rows, level, key):
        q = ids if transform is None else transform(ids)
        ix = _first_index(np.asarray(table_keys, dtype=object))
        get = ix.get
        idx = np.fromiter((get(x, -1) for x in q.tolist()), np.int64, len(q))
        n_hit = int((idx >= 0).sum())
        if best is None or n_hit > best[2]:
            best = (idx, rule, n_hit)
        if n_hit == len(ids):
            break
    return best[0], best[1], best[2]


def _summarise(layers: Dict[str, np.ndarray], target: np.ndarray, n_targets: int, *, how: str = "counts",
               fill: str = "plain"):
    """Collapse feature rows onto ``target`` rows (``-1`` = drop): counts and
    TPM sum; the length is the abundance-weighted mean of the members'
    lengths, as ``tximport::summarizeToGene``. Where a target has no
    abundance in a sample, ``fill="plain"`` (aligning input rows to table
    rows) takes the plain mean of the members' lengths in that sample — for
    a one-to-one match, the member's own length — and ``fill="tximport"``
    (transcripts to genes) applies tximport's rule: the geometric mean of the
    target's lengths in the samples that have abundance, or, with none
    anywhere, the plain mean over members and samples. ``how`` rescales the
    counts from TPM (``scaled_tpm`` / ``length_scaled_tpm``) with NaN-skipping
    per-sample totals. A target no quantified feature points at is NaN."""
    from scipy.sparse import csr_matrix
    ok = target >= 0
    t = target[ok]
    main = "counts" if "counts" in layers else next(iter(layers))
    present = {k: ~np.isnan(v[ok]) for k, v in layers.items()}
    # one sparse (targets x members) matrix sums any (members x samples) block in one product,
    # far faster than np.add.at on a wide matrix
    S = csr_matrix((np.ones(len(t)), (t, np.arange(len(t)))), shape=(n_targets, len(t)))

    def total(v):
        return np.asarray(S @ v)

    hit = total(present[main].astype(float))
    out = {}
    for k in layers:
        if k != "length":
            out[k] = total(np.where(present[k], layers[k][ok], 0.0))
    if "length" in layers:
        ln = np.where(present["length"], layers["length"][ok], 0.0)
        n_len = total(present["length"].astype(float))
        with np.errstate(invalid="ignore", divide="ignore"):
            plain = total(ln) / n_len                               # plain mean of the members' lengths, per sample
        if "tpm" in layers:
            w = np.where(present["tpm"] & present["length"], layers["tpm"][ok], 0.0)
            num = total(w * ln)
            den = total(w)
            with np.errstate(invalid="ignore", divide="ignore"):
                length = num / den                                 # NaN where the target has no abundance
                gap = ~(den > 0) & (hit > 0)
                if gap.any() and fill == "plain":
                    length = np.where(gap, plain, length)
                elif gap.any():
                    # tximport's replaceMissingLength: a target with abundance in other samples gets the
                    # geometric mean of its lengths there; one with none anywhere gets the plain mean of its
                    # members' lengths (each averaged over the samples first)
                    has = (den > 0).any(axis=1)
                    geo = np.full(n_targets, np.nan)
                    if has.any():
                        lg = np.where(den[has] > 0, np.log(length[has]), 0.0)
                        geo[has] = np.exp(lg.sum(axis=1) / (den[has] > 0).sum(axis=1))
                    n_pl = (~np.isnan(plain)).sum(axis=1)
                    pl_mean = np.where(n_pl > 0, np.nan_to_num(plain).sum(axis=1) / np.maximum(n_pl, 1), np.nan)
                    filler = np.where(has, geo, pl_mean)[:, None]
                    length = np.where(gap, filler, length)
        else:
            length = plain
        out["length"] = length
    none = hit == 0
    if how != "counts":
        if "tpm" not in out or "counts" not in out:
            raise ValueError(f"how={how!r} needs counts and a tpm layer (salmon / kallisto / RSEM input)")
        # per-sample totals skip the targets nothing quantified (request 1.5): their NaN length must not
        # turn a whole sample's scale into 0
        lib = np.nansum(out["counts"], axis=0)
        new = out["tpm"]
        if how == "length_scaled_tpm":
            if "length" not in out:
                raise ValueError("how='length_scaled_tpm' needs a length layer")
            ln = np.where(hit > 0, out["length"], np.nan)
            n_ln = (~np.isnan(ln)).sum(axis=1)
            with np.errstate(invalid="ignore", divide="ignore"):
                # the gene's mean length over the samples where it is quantified (NaN where nowhere)
                new = new * (np.nansum(ln, axis=1) / np.where(n_ln > 0, n_ln, np.nan))[:, None]
        tot = np.nansum(new, axis=0)
        with np.errstate(invalid="ignore", divide="ignore"):
            scale = np.where(tot > 0, lib / tot, 0.0)
        out["counts"] = new * scale
    for k in out:
        out[k] = _own(np.where(none, np.nan, out[k]))
    return out


def _is_genes(rows) -> bool:
    if rows is None:
        return False
    from .genes import Genes
    return isinstance(rows, Genes)


def _table_of(rows, level):
    if _is_genes(rows):
        return rows.transcripts if level == "transcript" else rows.genes
    return rows


def _record_count(rows, level) -> int:
    """Records of the table the rows align to (``len()`` of a ``Props`` counts its columns)."""
    if _is_genes(rows):
        return len(rows.transcripts["transcript_id"]) if level == "transcript" else len(rows.genes["gene_id"])
    return len(rows)


def _row_ids(rows, level):
    if _is_genes(rows):
        return rows.transcripts["transcript_id"] if level == "transcript" else rows.genes["gene_id"]
    return rows.cols["name"] if "name" in rows.cols else rows.uid


def _row_names(rows, level):
    if _is_genes(rows):
        if level == "transcript":
            return _own(rows.genes["gene_name"][rows.transcripts["gene"]])
        return rows.genes["gene_name"]
    return None


def _rows_label(rows, level=None) -> str:
    if _is_genes(rows):
        return "genes.transcripts" if level == "transcript" else "genes.genes"
    return f"Loci(n={len(rows):,})"


# ── the layers ──────────────────────────────────────────────────────────────

class _Layers(Props):
    """``Props`` whose values are read-only float64 arrays: a read-only
    float64 array is shared, anything else converted (copied) once and frozen."""

    __slots__ = ()

    def __init__(self, mapping, *, frozen=()):
        super().__init__({k: freeze(v, np.float64) for k, v in dict(mapping).items()}, frozen=frozen)

    def __setitem__(self, k, v):
        super().__setitem__(k, freeze(v, np.float64))

    def update(self, *args, **kwargs):
        super().update({k: freeze(v, np.float64) for k, v in dict(*args, **kwargs).items()})


def _object_array(v) -> np.ndarray:
    """``v`` as a read-only 1-D object array (a read-only object array is shared, anything else copied once)."""
    if isinstance(v, np.ndarray):
        return freeze(v, object)
    return _own(_list_to_object(list(v)))


def _list_to_object(v: list) -> np.ndarray:
    a = np.empty(len(v), dtype=object)
    a[:] = v
    return a


# ── the table ───────────────────────────────────────────────────────────────

class Expression(TableMixin):
    """A features x samples matrix aligned to the records of a Genes or the rows of a Loci.

    ``E.counts``, ``E.tpm``, ``E.length`` and ``E.layers[name]`` are
    read-only float64 arrays of shape ``(len(E), E.n_samples)``;
    ``E.samples`` is a pandas DataFrame indexed by sample name; ``E.rows`` is
    the ``Genes`` or ``Loci`` the rows line up with (``None`` before
    :meth:`align`) and ``E.table`` its record table. As a table it is the
    wide frame of the default layer (id, ``gene_name``, one column per sample).
    """

    def __init__(self, layers: Dict[str, np.ndarray], samples, *, ids, names=None, rows=None,
                 level: Optional[str] = None, filename: Optional[str] = None, meta: Optional[dict] = None,
                 unmatched=None):
        import pandas as pd
        if not layers:
            raise ValueError("Expression: at least one layer (normally 'counts') is required")
        self._layers = _Layers(layers)
        self._default = "counts" if "counts" in self._layers else next(iter(self._layers))
        main = self._layers[self._default]
        if main.ndim != 2:
            raise ValueError(f"Expression: layers are 2-D (features x samples), got shape {main.shape}")
        n, m = main.shape
        for k, v in self._layers.items():
            if v.shape != (n, m):
                raise ValueError(f"Expression: layer {k!r} has shape {v.shape}, {self._default} has {(n, m)}")
        self.ids = ids
        if len(self._ids) != n:
            raise ValueError(f"Expression: {len(self._ids)} ids for {n} rows")
        self.names = names
        if self._names is not None and len(self._names) != n:
            raise ValueError(f"Expression: {len(self._names)} names for {n} rows")
        if isinstance(samples, pd.DataFrame):
            s = samples.copy()
        else:
            s = pd.DataFrame(index=pd.Index([str(x) for x in samples], dtype=object))
        s.index = pd.Index([str(x) for x in s.index], dtype=object, name="sample")
        if len(s) != m:
            raise ValueError(f"Expression: {len(s)} samples for {m} columns")
        if s.index.has_duplicates:
            dup = s.index[s.index.duplicated()].tolist()[:3]
            raise ValueError(f"Expression: duplicated sample names {dup}; pass sample_names= to rename")
        self._samples = s
        if level is not None and level not in LEVELS:
            raise ValueError(f"level must be one of {LEVELS}, got {level!r}")
        self.level = level
        self.rows = rows
        if rows is not None and _record_count(rows, level) != n:
            raise ValueError(f"Expression: {n} rows for a {level} table of {_record_count(rows, level)} records; "
                             f"build with Expression.make(..., genes=) or .align()")
        self.filename = filename
        self.meta = dict(meta or {})
        self.unmatched = np.zeros(0, dtype=object) if unmatched is None else unmatched
        self._by_id = None

    # ── held arrays: read-only, replaced never edited ─────────────────────
    @property
    def layers(self) -> Props:
        """Every layer, a ``Props`` of read-only ``(n, m)`` float64 arrays."""
        return self._layers

    @layers.setter
    def layers(self, mapping):
        self._layers = _Layers(mapping)

    @property
    def ids(self) -> np.ndarray:
        """Row ids (read-only object array)."""
        return self._ids

    @ids.setter
    def ids(self, values):
        self._ids = _object_array(values)

    @property
    def names(self):
        """Gene name per row (read-only object array) or ``None``."""
        return self._names

    @names.setter
    def names(self, values):
        self._names = None if values is None else _object_array(values)

    @property
    def unmatched(self) -> np.ndarray:
        """Input ids that matched no row in the last ``align`` (read-only object array)."""
        return self._unmatched

    @unmatched.setter
    def unmatched(self, values):
        self._unmatched = _object_array(values)

    # ── construction ──────────────────────────────────────────────────────
    @classmethod
    def make(cls, source, *, genes=None, loci=None, level: Optional[str] = None, how: str = "length_scaled_tpm",
             samples=None, key: str = "auto", sample_names=None, strand: str = "auto", strict: bool = False,
             verbose: bool = True) -> "Expression":
        """Read quantifications and (with ``genes=`` or ``loci=``) align them.

        ``source``: a glob or list of per-sample files (salmon / kallisto /
        RSEM / STAR / HTSeq; the sample is the directory or file name), a
        ``{sample: path}`` dict, or one or more multi-sample matrices
        (featureCounts, nf-core/rnaseq, any id + samples table, the Human
        Protein Atlas long table; several files of one run fill several
        layers). ``level`` is the level of the result: a transcript-level
        input with ``genes=`` is summarised to ``"gene"`` by default
        (``how``, see :meth:`to_genes`); ``level="transcript"`` keeps it
        aligned to ``genes.transcripts``. ``samples`` is a DataFrame or
        TSV/CSV of sample metadata (first column = sample name). ``key``
        picks the matching rule (``"auto"``, ``"gene_id"``,
        ``"transcript_id"``, ``"gene_name"``; ``"name"`` / ``"uid"`` /
        ``"region"`` for a Loci). ``strand`` is for STAR tables.
        """
        paths, names = _paths(source)
        if sample_names is not None:
            if len(sample_names) != len(paths) and len(paths) != 1:
                raise ValueError(f"{len(sample_names)} sample_names for {len(paths)} files")
            if len(paths) == len(sample_names):
                names = [str(s) for s in sample_names]
        tables = [read_table(p, strand=strand, sample=s) for p, s in zip(paths, names)]
        for t, p in zip(tables, paths):
            _warn_dropped(p, t.dropped, stacklevel=3)
        t = _combine(tables, paths) if len(tables) > 1 else tables[0]
        if sample_names is not None and len(paths) == 1:
            if len(sample_names) != len(t.samples):
                raise ValueError(f"{len(sample_names)} sample_names for {len(t.samples)} samples")
            t.samples = [str(s) for s in sample_names]
        # every array of t was made by the reader: marked read-only in place, the constructor shares them
        E = cls({k: _own(v) for k, v in t.layers.items()}, t.samples, ids=_own(t.ids),
                names=None if t.names is None else _own(t.names),
                level=t.level,
                filename=paths[0] if len(paths) == 1 else os.path.commonpath([os.path.abspath(p) for p in paths]),
                meta={"format": t.fmt, "sources": len(paths)})
        if verbose:
            what = f"{t.fmt} ({os.path.basename(paths[0])})" if len(paths) == 1 else f"{len(paths)} {t.fmt} files"
            notes = [n for n in t.notes if not n.startswith(_IGNORED)]
            print(f"[INFO] Expression: {len(E):,} {t.level or 'feature'}s × {E.n_samples} samples from {what}; "
                  f"layers {', '.join(E.layers)}" + "".join(f"; {n}" for n in notes))
        if samples is not None:
            E.samples = _samples_frame(samples, E.samples.index)
        if genes is not None or loci is not None:
            E = E.align(genes=genes, loci=loci, level=level, how=how, key=key, strict=strict, verbose=verbose)
        elif level is not None:
            if level not in LEVELS:
                raise ValueError(f"level must be one of {LEVELS}, got {level!r}")
            if E.level is not None and E.level != level and not (E.level == "transcript" and level == "gene"):
                raise ValueError(f"the input is {E.level}-level; level={level!r} needs genes= to summarise")
            if level == "gene" and E.level == "transcript":
                raise ValueError("summarising transcripts to genes needs genes=")
            E.level = level
        return E

    @classmethod
    def from_frame(cls, df, *, ids=None, names=None, layer: str = "counts", genes=None, loci=None,
                   level: Optional[str] = None, how: str = "length_scaled_tpm", samples=None, key: str = "auto",
                   strict: bool = False, verbose: bool = True) -> "Expression":
        """From any table (pandas, polars, pyarrow, dict of columns, ...):
        ``ids`` names the feature-id column (default: the first), ``names`` a
        gene-name column (found by name otherwise), the numeric columns are
        the samples. ``layer`` names what the numbers are."""
        from .interop import frame
        f = frame(df)
        if f is None:
            raise TypeError(f"expected a table (pandas, polars, pyarrow, ...), got {type(df).__name__}")
        pdf = f.to_pandas()
        cols = [str(c) for c in pdf.columns]
        pdf.columns = cols
        d = {c: pdf[c].to_numpy() for c in cols}
        for c in cols:
            if d[c].dtype.kind not in "fiub":
                d[c] = d[c].astype(object)
        t = _matrix_table(cols, d, path="frame", level=level, ids=None if ids is None else str(ids),
                          name_col=None if names is None else str(names), layer=layer)
        _warn_dropped("Expression.from_frame", t.dropped, stacklevel=3)
        E = cls(t.layers, t.samples, ids=t.ids, names=t.names, level=level, meta={"format": "frame"})
        if verbose:
            print(f"[INFO] Expression: {len(E):,} {level or 'feature'}s × {E.n_samples} samples from a frame; "
                  f"layers {', '.join(E.layers)}")
        if samples is not None:
            E.samples = _samples_frame(samples, E.samples.index)
        if genes is not None or loci is not None:
            E = E.align(genes=genes, loci=loci, level=level, how=how, key=key, strict=strict, verbose=verbose)
        return E

    @classmethod
    def from_anndata(cls, adata, *, layer: Optional[str] = None, genes=None, loci=None, level: Optional[str] = None,
                     how: str = "length_scaled_tpm", key: str = "auto", strict: bool = False,
                     verbose: bool = True) -> "Expression":
        """From an AnnData of samples (obs) x features (var): ``X`` becomes
        the main layer, named ``layer`` when that ``adata.layers`` entry is
        taken instead of ``X``, else ``uns['genomeblocks']['X']``, else
        ``counts`` (``X`` when a ``counts`` layer also exists); every other
        layer comes along, ``obs`` becomes ``samples``, the first name
        column of ``var`` the names."""
        X = adata.layers[layer] if layer else adata.X
        info = dict(adata.uns.get("genomeblocks", {})) if hasattr(adata, "uns") else {}
        others = [k for k in adata.layers.keys() if k is not None and k != layer]
        x_name = layer or info.get("X") or ("counts" if "counts" not in others else "X")
        layers = {x_name: _dense_t(X)}
        for k in others:
            layers[k] = _dense_t(adata.layers[k])
        if "counts" in layers and x_name != "counts":          # counts first: the default layer
            layers = {"counts": layers.pop("counts"), **layers}
        level = level or (info.get("level") or None)
        names = None
        for c in _NAME_COLUMNS:
            if c in adata.var.columns:
                names = adata.var[c].to_numpy(object)
                break
        E = cls(layers, adata.obs, ids=adata.var_names.to_numpy(object), names=names, level=level,
                meta={"format": "anndata"})
        if verbose:
            print(f"[INFO] Expression: {len(E):,} {level or 'feature'}s × {E.n_samples} samples from an AnnData; "
                  f"layers {', '.join(E.layers)}")
        if genes is not None or loci is not None:
            E = E.align(genes=genes, loci=loci, level=level, how=how, key=key, strict=strict, verbose=verbose)
        return E

    # ── alignment ─────────────────────────────────────────────────────────
    def align(self, genes=None, loci=None, *, level: Optional[str] = None, how: str = "length_scaled_tpm",
              key: str = "auto", strict: bool = False, verbose: bool = True) -> "Expression":
        """The same numbers on the records of ``genes`` (``genes.genes`` or
        ``genes.transcripts``) or the rows of ``loci``. Input features
        matching no row are dropped (``unmatched``), rows without input are
        NaN (``missing``); several inputs on one row are summed (lengths
        abundance-averaged). A transcript-level input aligned at
        ``level="gene"`` is summarised with :meth:`to_genes` (``how``)."""
        from .genes import Genes
        from .loci import Loci
        if (genes is None) == (loci is None):
            raise ValueError("pass exactly one of genes= or loci=")
        if genes is not None and not isinstance(genes, Genes):
            raise TypeError(f"genes= must be a Genes (Genes.make / Genes.from_frame), got {type(genes).__name__}")
        if loci is not None and not isinstance(loci, Loci):
            raise TypeError(f"loci= must be a Loci; build one with Loci.make (a path) or Loci.from_frame "
                            f"(a table), got {type(loci).__name__}")
        rows = genes if genes is not None else loci
        want = level
        if loci is not None:
            if want not in (None, "loci"):
                raise ValueError("level= must be 'loci' (or None) with loci=")
            match_level = want = "loci"
        else:
            own = self.level
            if want is None:
                want = "gene" if own in (None, "gene", "transcript") else own
            if want not in ("gene", "transcript"):
                raise ValueError(f"level must be 'gene' or 'transcript' with genes=, got {want!r}")
            if own == "gene" and want == "transcript":
                raise ValueError("a gene-level table cannot be aligned to transcripts")
            match_level = "transcript" if own == "transcript" else want
        idx, rule, n_hit = _match(self._ids, rows, match_level, key)
        if n_hit == 0:
            raise ValueError(f"none of the {len(self._ids)} input ids matches the {match_level} table (tried {rule!r}); "
                             f"first ids: {self._ids[:3].tolist()} — pass key= to name the id kind")
        n_rows = _record_count(rows, match_level)
        unmatched = _own(self._ids[idx < 0])
        if strict and len(unmatched):
            raise ValueError(f"{len(unmatched)} of {len(self._ids)} input ids match no {match_level} row "
                             f"(first: {unmatched[:3].tolist()}); strict=False keeps going")
        n_dup = int(n_hit - len(np.unique(idx[idx >= 0])))
        layers = _summarise(self._layers, idx, n_rows, how="counts")
        label = _rows_label(rows, match_level)
        E = Expression(layers, self._samples, ids=_row_ids(rows, match_level), names=_row_names(rows, match_level),
                       rows=rows, level=match_level, filename=self.filename,
                       meta={**self.meta, "key_rule": rule, "rows": label}, unmatched=unmatched)
        if verbose:
            miss = int(E.missing.sum())
            print(f"[INFO] Aligned to {label} by {rule}: {n_hit:,}/{len(self._ids):,} input ids matched"
                  + (f" ({len(unmatched):,} dropped)" if len(unmatched) else "")
                  + (f", {n_dup:,} shared a row and were summed" if n_dup else "")
                  + f"; {miss:,} of {n_rows:,} rows not quantified")
        if match_level == "transcript" and want == "gene":
            E = E.to_genes(how=how, verbose=verbose)
        return E

    def to_genes(self, how: str = "length_scaled_tpm", *, verbose: bool = True) -> "Expression":
        """Transcripts to genes over ``transcripts.gene``, as
        ``tximport::summarizeToGene``: counts and TPM sum per gene; the gene
        length is the TPM-weighted mean of its transcripts' effective
        lengths. ``how="counts"`` keeps the summed counts (use length offsets
        in a model); ``"scaled_tpm"`` rescales gene TPM to the library size;
        ``"length_scaled_tpm"`` (default) also multiplies by the gene's mean
        length first — the counts tximport recommends for DESeq2 / edgeR
        without offsets. Per-sample totals skip unquantified genes."""
        if how not in HOW:
            raise ValueError(f"how must be one of {HOW}, got {how!r}")
        if not _is_genes(self.rows) or self.level != "transcript":
            raise ValueError("to_genes needs a transcript-level table aligned to a Genes (Expression.make(..., "
                             "genes=genes, level='transcript'))")
        G = self.rows
        layers = _summarise(self._layers, G.transcripts["gene"], len(G.genes["gene_id"]), how=how, fill="tximport")
        E = Expression(layers, self._samples, ids=G.genes["gene_id"], names=G.genes["gene_name"],
                       rows=G, level="gene", filename=self.filename,
                       meta={**self.meta, "counts_from": how, "rows": "genes.genes"}, unmatched=self._unmatched)
        if verbose:
            print(f"[INFO] Summarised {int((~self.missing).sum()):,} transcripts to {int((~E.missing).sum()):,} "
                  f"genes ({how})")
        return E

    # ── samples ───────────────────────────────────────────────────────────
    @property
    def samples(self):
        """Sample metadata: a DataFrame indexed by sample name, in column order."""
        return self._samples

    @samples.setter
    def samples(self, df):
        import pandas as pd
        if not isinstance(df, pd.DataFrame):
            raise TypeError("samples must be a pandas DataFrame indexed by sample name")
        if len(df) != self.n_samples:
            raise ValueError(f"{len(df)} rows for {self.n_samples} samples")
        df = df.copy()
        df.index = pd.Index([str(x) for x in df.index], dtype=object, name="sample")
        if set(df.index) == set(self._samples.index) and not df.index.equals(self._samples.index):
            df = df.loc[self._samples.index]
        self._samples = df

    @property
    def n_samples(self) -> int:
        return self._layers[self._default].shape[1]

    @property
    def sample_names(self) -> list:
        return self._samples.index.tolist()

    # ── layers ────────────────────────────────────────────────────────────
    @property
    def default_layer(self) -> str:
        """``'counts'`` when the table has counts, else its first layer."""
        return self._default

    @property
    def X(self) -> np.ndarray:
        """The default layer (the held, read-only array)."""
        return self._layers[self._default]

    @property
    def counts(self) -> np.ndarray:
        if "counts" not in self._layers:
            raise AttributeError(f"this table has no counts layer (it holds {', '.join(self._layers)}); counts are "
                                 f"needed for library sizes, normalisation and differential expression")
        return self._layers["counts"]

    @property
    def length(self) -> np.ndarray:
        if "length" not in self._layers:
            raise AttributeError("this table has no length layer (featureCounts / salmon / kallisto / RSEM give one)")
        return self._layers["length"]

    @property
    def tpm(self) -> np.ndarray:
        """The stored TPM layer, or a new array of TPM computed from counts and effective lengths."""
        if "tpm" in self._layers:
            return self._layers["tpm"]
        if "length" not in self._layers:
            raise AttributeError("no tpm layer and no length layer to compute it from")
        with np.errstate(invalid="ignore", divide="ignore"):
            rate = self._layers["counts"] / self._layers["length"]
            return rate / np.nansum(rate, axis=0) * 1e6

    def layer(self, name: Optional[str] = None) -> np.ndarray:
        """A layer by name (``None``: the default layer); the held, read-only array."""
        if name is None:
            return self._layers[self._default]
        if name == "counts":
            return self.counts
        if name not in self._layers:
            raise KeyError(f"no layer {name!r}; layers are {list(self._layers)}")
        return self._layers[name]

    @property
    def missing(self) -> np.ndarray:
        """Rows NaN in every sample of the default layer (the input did not quantify them)."""
        return np.isnan(self.X).all(axis=1) if self.n_samples else np.zeros(len(self), bool)

    @property
    def table(self):
        """The record table the rows align to: ``rows.genes`` / ``rows.transcripts`` (Props) or the Loci."""
        return None if self.rows is None else _table_of(self.rows, self.level)

    @property
    def lib_size(self) -> np.ndarray:
        """Total counts per sample over the quantified rows."""
        from ._norm import lib_sizes
        return lib_sizes(self.counts)

    # ── normalisation ─────────────────────────────────────────────────────
    def cpm(self, *, log: bool = False, prior: float = 2.0, norm: Optional[str] = None,
            factors=None) -> np.ndarray:
        """Counts per million (edgeR's ``cpm``); ``norm="tmm"`` / ``"size"``
        scales the library sizes by :meth:`tmm` / :meth:`size_factors`, or
        pass ``factors`` you computed once; ``log=True`` gives log2 with a
        library-scaled prior count."""
        from ._norm import cpm
        f = None if factors is None else np.asarray(factors, float)
        if f is not None and norm not in (None, "none"):
            raise ValueError("pass either norm= or factors=, not both")
        if norm == "tmm":
            f = self.tmm()
        elif norm in ("size", "size_factors", "deseq2"):
            f = self.size_factors()
        elif norm not in (None, "none"):
            raise ValueError(f"norm must be None, 'tmm' or 'size', got {norm!r}")
        return cpm(self.counts, factors=f, log=log, prior=prior)

    def log_cpm(self, *, prior: float = 2.0, norm: Optional[str] = None, factors=None) -> np.ndarray:
        """``cpm(log=True)``: edgeR's log2 CPM with a library-scaled prior count."""
        return self.cpm(log=True, prior=prior, norm=norm, factors=factors)

    def tmm(self, **kw) -> np.ndarray:
        """edgeR's TMM factors, one per sample (geometric mean 1)."""
        from ._norm import tmm_factors
        return tmm_factors(self.counts, **kw)

    def size_factors(self) -> np.ndarray:
        """DESeq2's median-of-ratios size factors, one per sample."""
        from ._norm import size_factors
        return size_factors(self.counts)

    def filter_by_expr(self, group=None, **kw) -> np.ndarray:
        """edgeR's ``filterByExpr`` mask over the rows; ``group`` is a column
        of ``samples`` (by name) or an array."""
        from ._norm import filter_by_expr
        if isinstance(group, str):
            group = self._samples[group].to_numpy()
        return filter_by_expr(self.counts, group=group, **kw)

    # ── rows ──────────────────────────────────────────────────────────────
    def _gene_rows(self):
        """The Genes when the rows are its gene records (the Genes lookup rules apply), else None."""
        return self.rows if self.level == "gene" and _is_genes(self.rows) else None

    def _key_index(self):
        if self._by_id is None:
            ix = _first_index(self._ids)
            if self._names is not None:
                for i, n in enumerate(self._names.tolist()):
                    if n not in (None, "") and n not in ix:
                        ix[n] = i
            self._by_id = ix
        return self._by_id

    def row(self, key) -> int:
        """The row of a gene / transcript id, a gene name, a Loci uid or an input id.
        On gene records the ``Genes`` lookup comes first (any case, any
        version; a key naming two genes raises)."""
        G = self._gene_rows()
        if G is not None:
            r = int(G.rows([key], missing=-1)[0])
            if r >= 0:
                return r
        elif self.rows is not None and self.level == "loci":
            try:
                return int(self.rows.row(key))
            except KeyError:
                pass
        r = self._key_index().get(key)
        if r is not None:
            return int(r)
        if G is not None:
            raise _genes_error(G, key)
        raise KeyError(f"no row {key!r} (ids and gene names are keys)")

    def get(self, key, layer: Optional[str] = None):
        """One feature's values over the samples as a pandas Series (on a copy of the row)."""
        import pandas as pd
        i = self.row(key)
        return pd.Series(self.layer(layer)[i].copy(), index=self._samples.index, name=str(key))

    def lookup(self, keys, values=None, *, layer: Optional[str] = None, agg: str = "mean", missing=np.nan) -> np.ndarray:
        """``values`` (one per row; default the ``agg`` of ``layer`` over the
        samples) picked for each of ``keys`` (gene names / ids / uids); an
        unknown or empty key gives ``missing``. For ``A.vp[...] =
        E.lookup(A.vp.gene, res.log2fc)``-style joins."""
        if values is None:
            red = {"mean": np.nanmean, "median": np.nanmedian, "sum": np.nansum, "max": np.nanmax}[agg]
            with np.errstate(invalid="ignore"):
                values = red(self.layer(layer), axis=1)
        v = np.asarray(values.to_numpy() if hasattr(values, "to_numpy") else values)
        if len(v) != len(self):
            raise ValueError(f"{len(v)} values for {len(self)} rows")
        keys = [keys] if isinstance(keys, str) else list(np.asarray(keys, dtype=object).tolist())
        valid = np.fromiter((k is not None and k != "" for k in keys), bool, len(keys))
        rows = np.full(len(keys), -1, np.int64)
        G = self._gene_rows()
        if G is not None and valid.any():
            rows[valid] = G.rows([k for k, ok in zip(keys, valid) if ok], missing=-1)
        get = self._key_index().get
        for i in np.flatnonzero(valid & (rows < 0)):
            rows[i] = get(keys[i], -1)
        if v.dtype.kind == "f":
            return np.where(rows >= 0, v[np.maximum(rows, 0)], missing)
        return np.array([v[r] if r >= 0 else missing for r in rows], dtype=object)

    def take(self, idx) -> "Expression":
        """Rows ``idx``: the alignment is dropped (the result no longer lines
        up with the whole gene table); ids and names stay."""
        if isinstance(idx, list):
            idx = np.asarray(idx)
        return Expression({k: _frozen_part(v[idx]) for k, v in self._layers.items()}, self._samples,
                          ids=_frozen_part(self._ids[idx]),
                          names=None if self._names is None else _frozen_part(self._names[idx]),
                          level=self.level, filename=self.filename, meta={**self.meta, "rows": None})

    def take_samples(self, idx) -> "Expression":
        """Samples ``idx`` (names, mask, positions or slice); the row alignment is kept."""
        import pandas as pd
        if isinstance(idx, str):
            idx = [idx]
        if isinstance(idx, pd.Series):
            idx = idx.to_numpy()
        if isinstance(idx, (list, np.ndarray, pd.Index)) and len(idx) and isinstance(np.asarray(idx).ravel()[0], str):
            pos = {s: i for i, s in enumerate(self.sample_names)}
            missing = [s for s in idx if s not in pos]
            if missing:
                raise KeyError(f"no sample {missing[0]!r}; samples are {self.sample_names}")
            idx = np.array([pos[s] for s in idx], np.int64)
        elif isinstance(idx, list):
            idx = np.asarray(idx)
        return Expression({k: _frozen_part(v[:, idx]) for k, v in self._layers.items()}, self._samples.iloc[idx],
                          ids=self._ids, names=self._names, rows=self.rows, level=self.level, filename=self.filename,
                          meta=dict(self.meta), unmatched=self._unmatched)

    def __getitem__(self, key):
        """``E['TP53']`` a Series over samples; ``E[['TP53', 'MYC']]`` a frame;
        ``E[i]`` row ``i``; ``E[mask]`` / ``E[rows]`` a row subset (alignment
        dropped); ``E[:, samples]`` a sample subset."""
        import pandas as pd
        if isinstance(key, tuple):
            if len(key) != 2:
                raise IndexError("use E[rows, samples]")
            r, s = key
            out = self if (isinstance(r, slice) and r == slice(None)) else self.take(r)
            return out if (isinstance(s, slice) and s == slice(None)) else out.take_samples(s)
        if isinstance(key, (int, np.integer)):
            n = len(self)
            if not -n <= key < n:
                raise IndexError(key)
            i = int(key) % n
            return pd.Series(self.X[i].copy(), index=self._samples.index, name=str(self._ids[i]))
        if isinstance(key, str):
            return self.get(key)
        if isinstance(key, (list, np.ndarray)) and len(key) and isinstance(np.asarray(key).ravel()[0], str):
            rows = [self.row(k) for k in key]
            return pd.DataFrame(self.X[rows], index=pd.Index(list(key), dtype=object), columns=self._samples.index)
        return self.take(key)

    def __contains__(self, key) -> bool:
        G = self._gene_rows()
        if G is not None and key in G:              # one candidate, or several (E[key] then raises)
            return True
        try:
            self.row(key)
            return True
        except KeyError:
            return False

    def __len__(self):
        return len(self._ids)

    def __iter__(self):
        return iter(self._ids.tolist())

    # ── like a DataFrame ─────────────────────────────────────────────────
    @property
    def shape(self):
        """(features, samples) — the matrix shape."""
        return self.X.shape

    @property
    def columns(self) -> list:
        """The sample names (the columns of the matrix)."""
        return self.sample_names

    def head(self, n: int = 5):
        return self.to_pandas().head(n)

    def tail(self, n: int = 5):
        return self.to_pandas().tail(n)

    def describe(self, *, min_value: Optional[float] = None):
        """A one-column summary; with ``min_value``, the rows of the default
        layer at or above it per sample (min / median / max over samples)."""
        import pandas as pd
        lib = self.lib_size if "counts" in self._layers else np.zeros(0)
        q = (np.nanmin(lib), np.nanmedian(lib), np.nanmax(lib)) if len(lib) else (0, 0, 0)
        missing = self.missing
        rows = [("rows", len(self)), ("level", self.level or "unknown"), ("samples", self.n_samples),
                ("layers", ", ".join(self._layers)), ("aligned to", self.meta.get("rows") or "nothing"),
                ("quantified rows", int((~missing).sum())), ("rows not quantified", int(missing.sum())),
                ("input ids dropped", len(self._unmatched)), ("id rule", self.meta.get("key_rule", "")),
                ("counts from", self.meta.get("counts_from", self.meta.get("format", ""))),
                ("library size min / median / max", f"{q[0]:,.0f} / {q[1]:,.0f} / {q[2]:,.0f}")]
        if min_value is not None:
            det = (self.X >= min_value).sum(axis=0)          # NaN compares False: never counts
            d = (int(det.min()), float(np.median(det)), int(det.max())) if len(det) else (0, 0.0, 0)
            rows.append((f"rows >= {min_value:g} per sample min / median / max", f"{d[0]:,} / {d[1]:,g} / {d[2]:,}"))
        return pd.DataFrame(rows, columns=["", "value"]).set_index("").rename_axis(None)

    summary = describe

    # ── exits ─────────────────────────────────────────────────────────────
    def _id_column(self) -> str:
        return {"gene": "gene_id", "transcript": "transcript_id", "loci": "uid"}.get(self.level, "id") \
            if self.rows is not None else "id"

    def to_arrow(self, layer: Optional[str] = None):
        """Wide Arrow table: id column, ``gene_name`` (with names), one float64 column per sample."""
        import pyarrow as pa
        arrs = {self._id_column(): pa.array(self._ids.tolist(), pa.string())}
        if self._names is not None:
            arrs["gene_name"] = pa.array([None if x is None else str(x) for x in self._names.tolist()], pa.string())
        X = self.layer(layer)
        for j, s in enumerate(self.sample_names):
            arrs[s] = pa.array(X[:, j])
        return pa.table(arrs)

    def to_pandas(self, layer: Optional[str] = None, *, long: bool = False):
        """The wide table (id, gene_name, one column per sample) of ``layer``
        (default: the default layer); ``long=True`` gives one row per
        (feature, sample) with the sample metadata joined on, for seaborn
        and friends."""
        import pandas as pd
        layer = layer or self._default
        X = self.layer(layer)
        d = {self._id_column(): self._ids}
        if self._names is not None:
            d["gene_name"] = self._names
        if not long:
            for j, s in enumerate(self.sample_names):
                d[s] = X[:, j]
            return pd.DataFrame(d)
        n, m = X.shape
        out = pd.DataFrame({k: np.repeat(v, m) for k, v in d.items()})
        out["sample"] = np.tile(np.asarray(self.sample_names, dtype=object), n)
        out[layer] = X.ravel()
        if self._samples.shape[1]:
            out = out.join(self._samples, on="sample")
        return out

    def to_polars(self, layer: Optional[str] = None):
        """``to_arrow(layer)`` as a polars DataFrame."""
        import polars as pl
        return pl.from_arrow(self.to_arrow(layer))

    def save(self, path: str):
        """``path/``: ``samples.parquet``, ``features.parquet`` (id, gene_name,
        missing), one ``<layer>.parquet`` per layer, ``meta.json``. The
        ``Genes`` / ``Loci`` is not saved: re-align on :meth:`load`."""
        import json
        import pyarrow as pa
        import pyarrow.parquet as pq
        path = str(path)
        os.makedirs(path, exist_ok=True)
        s = self._samples.reset_index()
        pq.write_table(pa.Table.from_pandas(s, preserve_index=False), os.path.join(path, "samples.parquet"))
        feats = {"id": pa.array(self._ids.tolist(), pa.string())}
        if self._names is not None:
            feats["gene_name"] = pa.array([None if x is None else str(x) for x in self._names.tolist()], pa.string())
        feats["missing"] = pa.array(self.missing)
        pq.write_table(pa.table(feats), os.path.join(path, "features.parquet"))
        for k, v in self._layers.items():
            pq.write_table(pa.table({s: pa.array(v[:, j]) for j, s in enumerate(self.sample_names)}),
                           os.path.join(path, f"{k}.parquet"))
        meta = {**self.meta, "level": self.level, "layers": list(self._layers), "filename": self.filename,
                "unmatched": self._unmatched.tolist()[:10_000], "format_version": "genomeblocks.Expression/1"}
        with open(os.path.join(path, "meta.json"), "w") as f:
            json.dump(meta, f)

    @classmethod
    def load(cls, path: str, *, genes=None, loci=None, key: str = "auto", verbose: bool = False) -> "Expression":
        """Read a directory written by :meth:`save`; ``genes=`` / ``loci=``
        re-align the rows (by id) to the table you pass."""
        import json
        import pyarrow.parquet as pq
        path = str(path)
        with open(os.path.join(path, "meta.json")) as f:
            meta = json.load(f)
        s = pq.read_table(os.path.join(path, "samples.parquet")).to_pandas().set_index("sample")
        feats = pq.read_table(os.path.join(path, "features.parquet"))
        ids = _own(_list_to_object(feats.column("id").to_pylist()))
        names = (_own(_list_to_object(feats.column("gene_name").to_pylist()))
                 if "gene_name" in feats.schema.names else None)
        layers = {}
        for k in meta["layers"]:
            t = pq.read_table(os.path.join(path, f"{k}.parquet"))
            layers[k] = _own(np.column_stack([t.column(c).to_numpy(zero_copy_only=False) for c in s.index.tolist()])
                             .astype(np.float64, copy=False)) if len(s) else np.zeros((len(ids), 0))
        level = meta.get("level")
        E = cls(layers, s, ids=ids, names=names, level=level, filename=meta.get("filename"),
                meta={k: v for k, v in meta.items() if k not in ("layers", "level", "filename", "unmatched",
                                                                  "format_version", "rows")},
                unmatched=meta.get("unmatched"))
        if genes is not None or loci is not None:
            E = E.align(genes=genes, loci=loci, level=level if level != "loci" else None, key=key, verbose=verbose)
        return E

    # ── display ───────────────────────────────────────────────────────────
    @property
    def _what(self) -> str:
        return {"gene": "genes", "transcript": "transcripts", "loci": "loci"}.get(self.level, "features")

    def __repr__(self):
        return (f"Expression({len(self):,} {self._what} × {self.n_samples} samples, "
                f"layers=[{', '.join(self._layers)}]"
                + (f", aligned to {self.meta.get('rows')}" if self.rows is not None else "") + ")")

    def _repr_html_(self):
        from ._display import kv_html
        mb = sum(v.nbytes for v in self._layers.values()) / 1e6
        missing = self.missing
        return kv_html(f"Expression · {len(self):,} {self._what} × {self.n_samples} samples", [
            ("layers", ", ".join(f"{k} ({v.shape[0]:,} × {v.shape[1]})" for k, v in self._layers.items())),
            ("aligned to", f"{self.meta.get('rows')} by {self.meta.get('key_rule', '?')}" if self.rows is not None
             else "nothing (call .align(genes=...))"),
            ("quantified rows", f"{int((~missing).sum()):,} of {len(self):,}"
             + (f" · {len(self._unmatched):,} input ids dropped" if len(self._unmatched) else "")),
            ("samples", ", ".join(self.sample_names[:6]) + (" ..." if self.n_samples > 6 else "")),
            ("sample columns", ", ".join(map(str, self._samples.columns)) or "none"),
            ("memory", f"{mb:.1f} MB"),
        ])


# ── helpers ─────────────────────────────────────────────────────────────────

def _frozen_part(part: np.ndarray) -> np.ndarray:
    """A subset of a held array: a view of it is read-only already; a copy
    (mask, index array) is new and is marked read-only in place."""
    return part if not isinstance(part, np.ndarray) or not part.flags.writeable else _own(part)


def _dense_t(m) -> np.ndarray:
    """A (samples x features) AnnData matrix, dense or sparse, as a new (features x samples) float64 array."""
    m = m.toarray() if hasattr(m, "toarray") else np.asarray(m)
    return _own(np.array(m.T, dtype=np.float64))


def _genes_error(G, key) -> KeyError:
    """The ``Genes`` lookup's KeyError for a key it does not know (with close matches)."""
    try:
        G.rows([key])
    except KeyError as e:
        return e
    return KeyError(f"no row {key!r}")


def _paths(source):
    """(paths, sample names or None per path) for the forms ``make`` takes."""
    if isinstance(source, dict):
        paths = [str(p) for p in source.values()]
        return paths, [str(k) for k in source.keys()]
    if isinstance(source, (str, os.PathLike)):
        s = str(source)
        if any(ch in s for ch in "*?[") and not os.path.exists(s):
            paths = sorted(_glob.glob(s))
            if not paths:
                raise FileNotFoundError(f"no file matches {s}")
        else:
            if not os.path.exists(s):
                raise FileNotFoundError(s)
            paths = [s]
        return paths, [None] * len(paths)
    paths = [str(p) for p in source]
    if not paths:
        raise ValueError("no files given")
    return paths, [None] * len(paths)


def _samples_frame(samples, index):
    """A sample sheet (DataFrame, or a TSV / CSV path read with polars,
    types inferred over the whole file) in the order of ``index``."""
    import pandas as pd
    if isinstance(samples, (str, os.PathLike)):
        import polars as pl
        p = str(samples)
        if p.lower().endswith(".zip"):
            raise ValueError(f"{p}: .zip files are not read as a sample sheet; compress with gzip")
        src = _Source(p)                               # gzip read in memory; other compressions refused
        try:
            df = pl.read_csv(src.handle(), separator="," if src.base.lower().endswith(".csv") else "\t",
                             infer_schema_length=None)
        except Exception as e:                       # noqa: BLE001 — polars has many error classes
            raise ValueError(f"{p}: cannot read as a delimited table: {e}") from None
        pdf = df.to_pandas()                          # an integer column with nulls comes out float64 with NaN
        samples = pdf.set_index(pdf.columns[0])
    if not isinstance(samples, pd.DataFrame):
        raise TypeError("samples must be a DataFrame or a TSV/CSV path (first column = sample name)")
    samples = samples.copy()
    samples.index = samples.index.astype(str)
    missing = [s for s in index if s not in samples.index]
    if missing:
        raise KeyError(f"samples table lacks {missing[:5]}; its index is {samples.index.tolist()[:5]}...")
    return samples.loc[list(index)]

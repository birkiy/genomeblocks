"""Parsing tab-separated text (BED, BEDPE, narrowPeak, bedGraph, VCF, ...) with polars.

The result is a dict of numpy columns, positions as int64 and everything
else as strings (object arrays), so callers never touch the frame library.
Leading ``#`` / ``track`` / ``browser`` lines are skipped and ``.gz`` files
are read directly.
"""
from __future__ import annotations

import gzip
import os
import re
from concurrent.futures import ThreadPoolExecutor
from typing import Dict, NamedTuple, Sequence

import numpy as np


_HEADER = ("#", "track", "browser")


def _open_text(path, mode: str = "rt", *, suffixes=(".gz", ".bgz"), any_case: bool = True):
    """A text file, plain or gzip: gzip when the name ends with one of ``suffixes`` (compared in
    lower case with ``any_case``)."""
    name = str(path).lower() if any_case else str(path)
    return gzip.open(path, mode) if name.endswith(suffixes) else open(path, mode)


def _first_data_line(path, max_lines: int | None = 50, *, header=_HEADER, is_header=None, eol: str = "\n",
                     opener=_open_text):
    """(header lines before it, tab-separated fields of the first data line; [] when none).

    Header lines: blank lines, lines starting with one of ``header``, and lines whose fields
    ``is_header`` holds for. More than ``max_lines`` of them (None: no limit) count as no data line.
    Fields are the line without the trailing ``eol`` characters, split at tabs."""
    skip = 0
    with opener(path) as f:
        for line in f:
            fields = line.rstrip(eol).split("\t")
            if not line.strip() or line.startswith(header) or (is_header is not None and is_header(fields)):
                skip += 1
                if max_lines is not None and skip > max_lines:
                    break
                continue
            return skip, fields
    return skip, []


def sniff(path, max_lines: int = 50):
    """(header lines to skip, number of columns of the first data line)."""
    skip, fields = _first_data_line(path, max_lines)
    return skip, len(fields)


def first_fields(path, max_lines: int = 50) -> list:
    """The tab-separated fields of the first data line ([] when there is none)."""
    return _first_data_line(path, max_lines)[1]


def _parse_error(path, exc, column=None) -> ValueError:
    where = f" (column {column + 1})" if column is not None else ""
    return ValueError(
        f"{path}: cannot read as a tab-separated BED-like table{where}: {exc}. Header lines must start "
        f"with '#', 'track' or 'browser'; a file with a column-name header is read as a frame: "
        f"Loci.from_frame(polars.read_csv(path, separator='\\t'))")


def read_text(path, columns: Sequence[int], skip: int, *, error=_parse_error):
    """Columns ``columns`` (0-based) of a headerless TSV after ``skip`` header lines, as a polars
    frame of strings named ``c<column>`` in file order. Rows longer than needed are cut, missing
    fields are null, a ``#`` inside a data field is data (as for bedtools / UCSC). A file polars
    cannot read raises ``error(path, exception)`` (a ``ValueError``)."""
    import polars as pl
    order = sorted(set(columns))                     # polars returns columns in file order
    try:
        df = pl.read_csv(path, separator="\t", has_header=False, skip_rows=skip, columns=order,
                         infer_schema_length=0, quote_char=None, truncate_ragged_lines=True)
        df.columns = [f"c{c}" for c in order]        # by position: polars' default names differ by version
    except Exception as e:                           # noqa: BLE001 — polars has many error classes
        raise error(path, e) from None
    return df


def read_columns(path, columns: Sequence[int], *, ints: Sequence[int] = (),
                 floats: Sequence[int] = (), arrow: Sequence[int] = ()) -> Dict[int, np.ndarray]:
    """Columns ``columns`` (0-based) of a headerless TSV as numpy arrays.

    Columns in ``ints`` become int64, in ``floats`` float64, the rest strings.
    Columns in ``arrow`` stay pyarrow arrays of text: chromosome names and strand
    symbols, which the caller numbers without a Python string per row.
    The header lines counted by :func:`sniff` are skipped; a ``#`` inside a
    data field is data (as for bedtools / UCSC).
    """
    skip, ncol = sniff(path)
    columns = [c for c in columns if c < max(ncol, 1)]
    if ncol == 0 or not columns:
        return {c: np.zeros(0, np.int64 if c in ints else (np.float64 if c in floats else object))
                for c in columns}
    import polars as pl
    df = read_text(path, columns, skip)
    out = {}
    for c in columns:
        s = df[f"c{c}"]
        if c in ints:
            try:
                out[c] = s.cast(pl.Int64).to_numpy()
            except Exception as e:                   # noqa: BLE001
                raise _parse_error(path, e, column=c) from None
        elif c in floats:
            out[c] = s.cast(pl.Float64, strict=False).to_numpy()
        elif c in arrow:
            out[c] = s.to_arrow()
        else:
            out[c] = s.to_numpy().astype(object)
    return out


# ── keep= ────────────────────────────────────────────────────────────────────

def keep_names(keep, where: str = "", fixed: Sequence[str] = ()):
    """``keep=`` of a reader as ``(names, new)``.

    ``names`` is True (every column) or the list of the columns to keep: a string is the one column
    of that name. ``new`` maps a kept column to the name it gets: the mapping given as ``keep``,
    and empty for True, False, a string or a list. A new name must be a non-empty string, must not
    be one of ``fixed`` (the columns the reader always produces) and is given to one column only;
    anything else raises ``ValueError`` naming the column. ``where`` starts the message
    (``"peaks.bed: "``)."""
    from collections.abc import Mapping
    if keep is True:
        return True, {}
    if keep is None or keep is False:
        return [], {}
    if isinstance(keep, str):
        return [keep], {}
    if not isinstance(keep, Mapping):
        return list(keep), {}
    new, owner = {}, {}
    for k, v in keep.items():
        if not isinstance(v, str) or not v:
            raise ValueError(f"{where}keep= renames {k!r} to {v!r}; a new name is a non-empty string")
        if v in fixed:
            raise ValueError(f"{where}keep= renames {k!r} to {v!r}, the name of a column every table has "
                             f"({', '.join(fixed)}); choose another name")
        if v in owner:
            raise ValueError(f"{where}keep= renames {owner[v]!r} and {k!r} to {v!r}; each kept column needs "
                             f"its own name")
        owner[v] = k
        new[k] = v
    return list(new), new


# ── text in pieces ───────────────────────────────────────────────────────────

def _pieces(path, head: int, size: int, suffixes=(".gz",)):
    """The text after the first ``head`` bytes in pieces of about ``size`` bytes, each ending at a
    line end; a file whose name ends with one of ``suffixes`` (in lower case) is read through gzip."""
    import pyarrow as pa
    path = os.fspath(path)
    with pa.input_stream(path, compression="gzip" if path.lower().endswith(suffixes) else None) as f:
        f.read(head)
        rest = b""
        while piece := f.read(size):
            cut = piece.rfind(b"\n") + 1
            if cut:
                yield b"".join((rest, memoryview(piece)[:cut])) if rest or cut < len(piece) else piece
                rest = piece[cut:]
            else:                                           # a line longer than the piece
                rest += piece
        if rest:
            yield rest


def _ahead(items):
    """The items of an iterator, the next one made on a thread while the caller works on this one."""
    with ThreadPoolExecutor(1) as pool:
        coming = pool.submit(next, items, None)
        while (item := coming.result()) is not None:
            coming = pool.submit(next, items, None)
            yield item


def _gather(buf: np.ndarray, start: np.ndarray, end: np.ndarray):
    """``(data, off)``: the bytes ``buf[start[k]:end[k]]`` of every ``k`` one after another, the
    ``k``-th from ``off[k]`` to ``off[k + 1]``."""
    size = end - start
    off = np.zeros(len(size) + 1, np.int64)
    np.cumsum(size, out=off[1:])
    return buf[np.repeat(start - off[:-1], size) + np.arange(off[-1])], off


def _strings(buf: np.ndarray, start: np.ndarray, end: np.ndarray):
    """``buf[start[k]:end[k]]`` of every ``k`` as one arrow string array; only those bytes are copied."""
    import pyarrow as pa
    data, off = _gather(buf, start, end)
    return pa.LargeStringArray.from_buffers(len(off) - 1, pa.py_buffer(off), pa.py_buffer(data))


# ── VCF ──────────────────────────────────────────────────────────────────────

VCF_FIXED = {"id": 2, "ref": 3, "alt": 4, "qual": 5, "filter": 6}      # name -> column (0-based)
_INFO = 7
_DECL = re.compile(r"##(INFO|FORMAT)=<ID=([^,>]+),Number=([^,>]+),Type=([^,>]+)")
_VCF_GZIP = (".gz", ".bgz")
_RECORD = {"alt": ("sample", "chrom", "start", "end", "pos", "ref", "alt", "type", "dosage", "phased"),
           "missing": ("sample", "chrom", "start", "end", "pos", "ref")}    # the columns of a record, by genotypes=
_TYPES = ("snv", "deletion", "insertion", "mnv", "delins", "symbolic")
_NO_RECORD = ["*", "<NON_REF>"]                 # alternate alleles that are no variant of their own
_GT_END = np.zeros(256, bool)
_GT_END[[9, 10, 13, 58]] = True                 # a tab, a line end or ':' ends a genotype
_NON_REF = np.zeros(256, bool)
_NON_REF[49:58] = True                          # a genotype with a digit 1-9 holds an alternate allele
_GT_REF = np.zeros(256, bool)
_GT_REF[[46, 48]] = True                        # the alleles '.' and '0'
_GT_SEP = np.zeros(256, bool)
_GT_SEP[[47, 124]] = True                       # '/' and '|' join the alleles of a genotype
_GT_NONE = _GT_SEP.copy()
_GT_NONE[46] = True                             # '.', '/' and '|': the bytes of a genotype with no called allele
_BASES = np.zeros(256, bool)
_BASES[list(b"ACGTNacgtn")] = True
_UPPER = np.arange(256, dtype=np.uint8)
_UPPER[97:123] -= 32
_FAR = 1 << 30                                  # the place of a FORMAT key a FORMAT lacks: past every list


def _gt_tables():
    """Two tables over two bytes of a genotype read as a little-endian uint16. The first, for its
    first two bytes: 0 when they are an allele ``0`` or ``.`` that ends the genotype, 1 when they
    are such an allele and a separator, 2 otherwise. The second, for the next two: whether they are
    an allele ``0`` or ``.`` that ends the genotype."""
    first, second = np.arange(1 << 16) & 255, np.arange(1 << 16) >> 8
    whole = _GT_REF[first] & _GT_END[second]
    return np.where(whole, 0, np.where(_GT_REF[first] & _GT_SEP[second], 1, 2)).astype(np.uint8), whole


_GT_HEAD, _GT_TAIL = _gt_tables()


class _VcfHeader(NamedTuple):
    skip: int           # header lines
    head: int           # header bytes
    first: list         # the fields of the first record, [] when there is none
    columns: list       # the fields of the #CHROM line, [] when there is none
    info: dict          # {INFO key: (Number, Type)} in header order
    format: dict        # {FORMAT key: (Number, Type)} in header order


def _vcf_header(path) -> _VcfHeader:
    """The header of a VCF: the ``#`` lines and blank lines before the first record."""
    skip = head = 0
    columns, declared = [], {"INFO": {}, "FORMAT": {}}
    with _open_text(path, "rb", suffixes=_VCF_GZIP) as f:
        for raw in f:
            line = raw.decode()
            if not line.startswith("#") and line.strip():
                return _VcfHeader(skip, head, line.rstrip("\r\n").split("\t"), columns, *declared.values())
            m = _DECL.match(line)
            if m:
                declared[m.group(1)][m.group(2)] = (m.group(3), m.group(4))
            elif line.startswith("#CHROM"):
                columns = line.rstrip("\r\n").split("\t")
            skip += 1
            head += len(raw)
    return _VcfHeader(skip, head, [], columns, *declared.values())


def _vcf_error(path, exc) -> ValueError:
    return ValueError(f"{path}: cannot read as VCF (tab-separated CHROM POS ID REF ALT QUAL FILTER INFO after "
                      f"the '#' header lines): {exc}")


def _text(s) -> np.ndarray:
    """A column of strings as text: ``.`` and null are None."""
    return s.replace(".", None).to_numpy().astype(object, copy=False)


def _one(value, kind) -> np.ndarray:
    """The values of a key with one value, by its ``Type``: ``Integer`` is int64 (float64 when a
    value is missing or not an integer), ``Float`` float64 and anything else text."""
    import polars as pl
    if kind == "Integer":
        v = value.cast(pl.Int64, strict=False)
        if v.null_count() == 0:
            return v.to_numpy()
    if kind in ("Integer", "Float"):
        return value.cast(pl.Float64, strict=False).to_numpy()
    return _text(value)


def _guess(value) -> np.ndarray:
    """The values of an undeclared key: float64 when every value given is a number, else text."""
    import polars as pl
    num = value.cast(pl.Float64, strict=False)
    return num.to_numpy() if not (value.is_not_null() & (value != ".") & num.is_null()).any() else _text(value)


def _info_value(s, k: str):
    """The value of INFO key ``k`` in each INFO field ``s`` (null where it is absent)."""
    return s.str.extract(rf"(?:^|;){re.escape(k)}=([^;]*)", 1)


def _info_keys(s) -> list:
    """The INFO keys the fields ``s`` use, in the order met."""
    found = dict.fromkeys(item.split("=", 1)[0] for v in s.unique(maintain_order=True).drop_nulls().to_list()
                          for item in v.split(";"))
    return [k for k in found if k not in ("", ".")]


def _info(s, k: str, declared: dict, path) -> np.ndarray:
    """INFO key ``k`` of each INFO field ``s``, typed as :func:`read_vcf` says."""
    key = re.escape(k)
    number, kind = declared.get(k, (None, None))
    if kind == "Flag":
        return s.str.contains(rf"(?:^|;){key}(?:;|=|$)").fill_null(False).to_numpy()
    value = _info_value(s, k)
    if kind is not None:
        return _one(value, kind) if number == "1" else _text(value)
    if not (value.is_not_null() & (value != ".")).any():
        flag = s.str.contains(rf"(?:^|;){key}(?:;|$)").fill_null(False)
        if len(s) and not flag.any():
            known = ", ".join(declared) or "none"
            raise ValueError(f"{path}: no record has the INFO key {k!r}; the header declares: {known}")
        return flag.to_numpy()
    return _guess(value)


def _per_allele(value, number: str, kind, allele, name: str) -> list:
    """``[(column, values)]`` of a key with one value per alternate allele (``Number=A``: the value
    of each record's allele) or per allele (``Number=R``: ``<name>_ref`` and ``<name>_alt``)."""
    lists = value.str.split(",")
    if number == "A":
        return [(name, _one(lists.list.get(allele - 1, null_on_oob=True), kind))]
    return [(f"{name}_ref", _one(lists.list.get(0, null_on_oob=True), kind)),
            (f"{name}_alt", _one(lists.list.get(allele, null_on_oob=True), kind))]


def read_vcf(path, keep=False):
    """The records of a VCF (``.gz`` / ``.bgz`` too) as ``(chrom, pos, cols)``: chromosome names
    (object), 1-based POS (int64) and the kept columns as a dict of numpy arrays.

    ``keep=False`` reads positions only; a list names what to keep (a string names one column):
    ``id``, ``ref``, ``alt``, ``qual``, ``filter`` (the fixed columns, lower case) and INFO keys
    spelled as in the file;
    ``keep=True`` keeps the five fixed columns and every INFO key the header declares (the keys of
    the records when it declares none). A mapping keeps its keys and names each column by its
    value (``keep={"id": "rsid", "P": "pvalue"}``).

    Types: ``qual`` is float64; an INFO key declared ``Number=1`` is int64 (``Type=Integer``;
    float64 when a record lacks it), float64 (``Float``) or text; a ``Flag`` is bool; a key with
    another ``Number`` stays text (``"0.1,0.9"``); an undeclared key is float64 when every value
    it has is a number, bool when it only occurs as a flag, text otherwise. A ``.`` field and a
    key a record lacks are missing: NaN in a number column, None in a text column, False for a
    flag. FORMAT and the sample columns are not read."""
    import polars as pl
    keep, new = keep_names(keep, f"{path}: ")
    h = _vcf_header(path)
    skip, first, declared = h.skip, h.first, h.info
    empty = np.zeros(0, object), np.zeros(0, np.int64)
    names = list(VCF_FIXED) + list(declared) if keep is True else list(dict.fromkeys(keep))
    if not first:
        return *empty, {new.get(k, k): np.zeros(0, np.float64 if k == "qual" else object) for k in names}
    if len(first) < 2:
        raise _vcf_error(path, f"the first record has {len(first)} column")
    info = [k for k in names if k not in VCF_FIXED]
    want_info = bool(info) or (keep is True and not declared)
    use = [0, 1] + [VCF_FIXED[k] for k in names if k in VCF_FIXED] + ([_INFO] if want_info else [])
    short = [c for c in use if c >= len(first)]
    if short:
        what = "INFO" if short[0] == _INFO else next(k.upper() for k, c in VCF_FIXED.items() if c == short[0])
        raise _vcf_error(path, f"the records have {len(first)} columns, so there is no {what} column to keep")
    df = read_text(path, use, skip, error=_vcf_error)
    try:
        pos = df["c1"].cast(pl.Int64).to_numpy()
    except Exception as e:                           # noqa: BLE001
        raise _vcf_error(path, f"POS is not an integer: {e}") from None
    if df["c1"].null_count():
        raise _vcf_error(path, "a record has no POS")
    cols = {}
    for k in names:
        if k == "qual":
            cols[k] = df[f"c{VCF_FIXED[k]}"].cast(pl.Float64, strict=False).to_numpy()
        elif k in VCF_FIXED:
            cols[k] = _text(df[f"c{VCF_FIXED[k]}"])
    if want_info:
        s = df[f"c{_INFO}"]
        for k in _info_keys(s) if keep is True and not declared else info:
            cols[k] = _info(s, k, declared, path)
    return df["c0"].to_numpy().astype(object), pos, {new.get(k, k): v for k, v in cols.items()}


def vcf_samples(path) -> list:
    """The names of the sample columns of a VCF (``.gz`` / ``.bgz`` too), as its ``#CHROM`` line
    gives them, in file order; ``[]`` for a file without sample columns. A sample that carries no
    allele has no record, so the samples of a file are read here."""
    return _vcf_header(path).columns[9:]


def read_vcf_records(path, *, name=None, samples=None, genotypes="alt", keep=False, fields=None, within=None,
                     block_size: int = 1 << 24) -> dict:
    """The alleles of a VCF (``.gz`` / ``.bgz`` too) as records, a dict of numpy columns: one
    record per alternate allele that a sample carries, or with ``genotypes="missing"`` one record
    per missing genotype.

    ``sample`` (object) is the name of the sample column, or ``name`` for every record. ``pos``
    (int64) is POS, ``ref`` (object) is REF and ``alt`` (object) one alternate allele, as the file
    writes them: a line with several alternate alleles is split, so the genotype ``1/2`` gives two
    records. ``dosage`` (int8) is the number of copies of the allele in the genotype, and
    ``phased`` (bool) says that the genotype is written with ``|`` only. A genotype that holds no
    alternate allele (``0/0``, ``./.``, ``.``) gives no record, and neither do the alleles ``*``
    and ``<NON_REF>``. Records come in file order, and within a line by sample column, then by
    allele.

    ``chrom`` (object), ``start`` and ``end`` (int64, 0-based, end excluded) are the reference
    bases the allele changes, and ``type`` (object) says how. REF and ALT are first cut to their
    shortest form, dropping equal last bases and then equal first bases while both are longer
    than one base (upper and lower case alike); with ``r`` and ``a`` the cut alleles at 0-based
    position ``q``, an ``snv`` (``A>T``) is the base ``q``, a ``deletion`` (``a`` one base that
    starts ``r``) is the deleted bases after it, an ``insertion`` (``r`` one base that starts
    ``a``) is the base before the inserted ones, and an ``mnv`` (two alleles of one length) or a
    ``delins`` (any other pair) is the bases of ``r``. An allele that is not plain bases
    (``<DEL>``, a breakend) is ``symbolic``: from POS to the INFO key ``END`` when it is in angle
    brackets and ``END`` is an integer greater than POS, else the base at POS. Nothing is
    left-aligned against a reference sequence and no ``mnv`` is split into ``snv``: that is
    ``bcftools norm``, run before.

    A file without sample columns (sites only) gives one record per alternate allele of every line,
    without ``dosage`` or ``phased``, and is read with a ``name`` only. With ``name`` the file gives
    at most one sample column after ``samples=``.

    ``samples=`` names the sample columns to read (a name or a list; all by default). ``keep=`` is
    that of :func:`read_vcf` (``ref`` and ``alt`` are always kept, and a mapping renames them
    too), and ``fields=`` names FORMAT keys the same way (``True``: every key the header
    declares). A key with one value per alternate allele (``Number=A``) gives the value of the
    record's allele, typed by ``Type``, and a key with one value per allele (``Number=R``) gives
    ``<name>_ref`` and ``<name>_alt``; other INFO keys are typed as :func:`read_vcf` types them,
    other FORMAT keys the same way, an undeclared one being float64 when every value is a number
    and text otherwise. ``within=`` is a ``Loci``: only records whose bases overlap one of its rows
    are kept, and chromosome names in another style than its raise.

    ``genotypes="missing"`` reads the genotypes that hold no called allele instead (every allele is
    ``.``: ``.``, ``./.``, ``.|.``, ``./././.``; ``./1`` and ``./0`` are called), one record per
    line and sample, in file order and then by sample column. A missing genotype is not an allele,
    so the record stands at the reference bases the line describes, ``start = POS - 1`` and
    ``end = POS - 1 + len(REF)``, and its columns are ``sample``, ``chrom``, ``start``, ``end``,
    ``pos`` and ``ref``. ``keep=`` may also name ``alt``, the whole ALT field as text, and every key
    is typed as :func:`read_vcf` types a line, so a ``Number=A`` or ``Number=R`` key, INFO or
    FORMAT, stays text (``"4,6"``). The file needs sample columns.

    The file is read once, in pieces of about ``block_size`` bytes, and only the lines with a
    record are kept as text, so memory follows the records. Every line has the columns of the
    ``#CHROM`` line and, with sample columns, a FORMAT that starts with GT, or the reading raises."""
    import polars as pl
    if genotypes not in _RECORD:
        raise ValueError(f"genotypes= is 'alt' (the alleles a sample carries) or 'missing' (the genotypes with no "
                         f"called allele), not {genotypes!r}")
    alleles = genotypes == "alt"
    h = _vcf_header(path)
    width = len(h.columns) or len(h.first) or 8
    names = h.columns[9:]
    if width < 8 or (width > 9 and not names):
        raise _vcf_error(path, f"the records have {width} columns" if width < 8 else
                         "no #CHROM line names the sample columns")
    want = names if samples is None else [samples] if isinstance(samples, str) else list(samples)
    has = set(names)
    unknown = [s for s in want if s not in has]
    if unknown:
        raise ValueError(f"{path}: samples= names {', '.join(map(repr, unknown))}; the sample columns of the file "
                         f"are {', '.join(names) or 'none'}")
    want = set(want)
    sel = np.array([k for k, s in enumerate(names) if s in want], np.int64)
    if name is not None and len(sel) > 1:
        raise ValueError(f"{path}: {len(sel)} sample columns ({', '.join(names[k] for k in sel)}), and a mapping "
                         f"{{sample: path}} names one sample per file; choose one with samples=")
    if not names and not alleles:
        raise ValueError(f"{path}: no sample columns, so no genotype to be missing; genotypes='missing' reads a file "
                         f"with sample columns")
    if name is None and not names:
        raise ValueError(f"{path}: no sample columns, so no sample carries an allele: its sites are read with "
                         f"Loci.read(path), or a file of one sample is named with a mapping, Variants.read({{sample: path}})")
    keep, knew = keep_names(keep, f"{path}: ", _RECORD[genotypes])
    fields, fnew = keep_names(fields, f"{path}: ", _RECORD[genotypes])
    if fields and not names:
        raise ValueError(f"{path}: fields= names FORMAT keys, and the file has no sample columns")
    fields = list(h.format) if fields is True else fields
    every = keep is True and not h.info                 # keep=True without declarations: the keys the records use
    keep = list(VCF_FIXED) + list(h.info) if keep is True else list(dict.fromkeys(keep))
    fixed = [k for k in keep if k in ("id", "qual", "filter") or (k == "alt" and not alleles)]
    info = [k for k in keep if k not in VCF_FIXED]
    if within is not None:
        from ..assembly import _check_names
        from ..loci import Loci
        if not isinstance(within, Loci):
            raise TypeError(f"within= is a Loci, not {type(within).__name__}")
        windex = {n: k for k, n in enumerate(within.assembly.names)}
        lim = np.zeros(len(windex) + 1, np.int64)       # past the last end on each chromosome; the last: none
        np.maximum.at(lim, within.codes, within.ends)
        woff = np.r_[0, np.cumsum(lim + 1)][:-1]        # the chromosomes one after another on one axis
        flat = woff[within.codes] + within.starts
        order = np.argsort(flat, kind="stable")
        ws = np.r_[-1, flat[order]]                     # starts in order, and the furthest end so far
        we = np.r_[-1, np.maximum.accumulate((woff[within.codes] + within.ends)[order])]
        used, seen = within._used_names(), set()
    n_sel, fmt_keys, made = max(len(sel), 1), set(), 0

    def piece(raw: bytes):
        nonlocal made
        raw += b"\n\n\n"                                # ends the last line; a genotype is read 4 bytes at a time
        buf = np.frombuffer(raw, np.uint8)
        cut = np.flatnonzero(buf < 11)                  # tabs and line ends, found in one pass
        nl, tab = cut[buf[cut] == 10], cut[buf[cut] == 9]
        begin, stop = np.r_[0, nl[:-1] + 1], nl - (buf[nl - 1] == 13)
        full = stop > begin                             # blank lines are skipped
        begin, stop = begin[full], stop[full]
        count = np.searchsorted(tab, stop) - np.searchsorted(tab, begin)
        if (count != width - 1).any():
            k = int(np.argmax(count != width - 1))
            raise _vcf_error(path, f"a record has {count[k] + 1} columns and the header names {width}: "
                                   f"{bytes(buf[begin[k]:stop[k]][:200]).decode()}")
        tab = tab.reshape(len(begin), width - 1)

        def span(j, rows):                              # where field j of each line in rows starts and ends
            return (begin[rows] if j == 0 else tab[rows, j - 1] + 1), (tab[rows, j] if j < width - 1 else stop[rows])

        def text(j, rows):
            return pl.from_arrow(_strings(buf, *span(j, rows)))

        def site(k):
            return f"{text(0, [k])[0]}:{text(1, [k])[0]}"

        if names:
            f = tab[:, 7] + 1
            gt = (buf[f] == 71) & (buf[f + 1] == 84) & _GT_END[buf[f + 2]]
            if not gt.all():
                k = int(np.argmin(gt))
                raise ValueError(f"{path}: the record at {site(k)} has the FORMAT {text(8, [k])[0]!r}, which does "
                                 f"not start with GT; the alleles a sample carries are read from its genotype")
            cells = (tab[:, 8 + sel] + 1).ravel()      # where the genotype of each line and sample starts
            w = np.ndarray((len(buf) - 3,), "<u4", raw, 0, (1,))[cells]
        if not alleles:
            cell = _missing(buf, cells, w)
            line, sample = np.divmod(cell, n_sel)
            sample = sel[sample]
            rows, at = np.unique(line, return_inverse=True)
        elif names:
            head = _GT_HEAD[w & 0xFFFF]                 # 0/0, ./., 0 and . are told by their first 4 bytes
            live = np.flatnonzero((head == 2) | ((head == 1) & ~_GT_TAIL[w >> 16]))
            carrier = np.zeros(len(cells), bool)
            at = cells[live]
            while len(live):                            # one byte of every other genotype at a time
                b = buf[at]
                carrier[live[_NON_REF[b]]] = True
                go = ~_GT_END[b]
                live, at = live[go], at[go] + 1
            cell = np.flatnonzero(carrier)
            end = cells[cell]
            live = np.arange(len(cell))
            while len(live):
                live = live[~_GT_END[buf[end[live]]]]
                end[live] += 1
            g, allele, dosage, phased = _genotypes(buf, cells[cell], end, path)
            cell = cell[g]
            line, sample = np.divmod(cell, n_sel)
            sample = sel[sample]
            rows, at = np.unique(line, return_inverse=True)
            ab, off, sep, first, n_alt = _alt_fields(buf, *span(4, rows))
            over = allele > n_alt[at]
            if over.any():
                k = int(np.argmax(over))
                raise ValueError(f"{path}: the genotype of {names[sample[k]]} at {site(line[k])} holds allele "
                                 f"{allele[k]}, and ALT ({text(4, [line[k]])[0]}) has {n_alt[at[k]]}")
        else:
            rows = np.arange(len(begin))
            ab, off, sep, first, n_alt = _alt_fields(buf, *span(4, rows))
            at = np.repeat(rows, n_alt)
            allele = np.arange(len(at)) - np.repeat(np.cumsum(n_alt) - n_alt, n_alt) + 1
            line = rows[at]
        try:
            pos = text(1, rows).cast(pl.Int64).to_numpy()
        except Exception as e:                          # noqa: BLE001
            raise _vcf_error(path, f"POS is not an integer: {e}") from None
        p = pos[at] - 1
        if alleles:
            j = first[at] + allele - 1                  # the end of each allele in sep
            a_start, a_end = np.where(allele == 1, off[at], sep[j - 1] + 1), sep[j]
            alt = pl.from_arrow(_strings(ab, a_start, a_end))
            ok = ~alt.is_in(_NO_RECORD).to_numpy()
            start, end, kind = _change(buf, *span(3, line), ab, a_start, a_end, p)
            angle = np.flatnonzero((kind == 5) & (ab[np.minimum(a_start, len(ab) - 1)] == 60))
            if len(angle):                              # <DEL>, <DUP>, ...: from POS to END
                u, inv = np.unique(line[angle], return_inverse=True)
                stop_at = (text(_INFO, u).str.extract(r"(?:^|;)END=([^;]*)", 1).cast(pl.Int64, strict=False)
                           .to_numpy()[inv])
                to = stop_at > p[angle] + 1
                start[angle[to]], end[angle[to]] = p[angle[to]] + 1, stop_at[to]
        else:                                           # the reference bases of the line
            rs, re_ = span(3, rows)
            start, end, ok = p, p + (re_ - rs)[at], np.ones(len(p), bool)
        chrom = text(0, rows)
        if within is not None:
            got = chrom.unique().to_list()
            if not seen.issuperset(got):
                seen.update(got)
                _check_names(used, seen)                # another naming style raises
            c = chrom.replace_strict(windex, default=-1, return_dtype=pl.Int64).to_numpy()[at]
            lo, hi = woff[c] + np.minimum(start, lim[c]), woff[c] + np.minimum(end, lim[c])
            ok &= (c >= 0) & (we[np.searchsorted(ws, hi) - 1] > lo)
        r = np.flatnonzero(ok)
        kept, at = np.unique(at[r], return_inverse=True)
        lines = {"chrom": chrom.gather(kept), "pos": pos[kept], "ref": text(3, rows[kept]),
                 **{k: text(VCF_FIXED[k], rows[kept]) for k in fixed}}
        if info or every:
            lines["info"] = text(_INFO, rows[kept])
        recs = {"line": made + at, "start": start[r], "end": end[r]}
        made += len(kept)
        if alleles:
            recs.update(allele=allele[r], alt=alt.gather(r), type=kind[r])
        if names:
            recs["sample"] = sample[r]
        if names and alleles:
            recs.update(dosage=dosage[r].astype(np.int8), phased=phased[r])
        if fields:
            fmt = _strings(buf, *span(8, rows[kept])).dictionary_encode()
            keys = [s.split(":") for s in fmt.dictionary.to_pylist()]
            fmt_keys.update(*keys)
            place = np.array([[ks.index(k) if k in ks else _FAR for k in fields] for ks in keys], np.int64)
            place = place.reshape(len(keys), len(fields))[fmt.indices.to_numpy()[at]]
            j, lr = 9 + sample[r], line[r]              # the column of each record's genotype
            ce = np.where(j < width - 1, tab[lr, np.minimum(j, width - 2)], stop[lr])
            split = pl.from_arrow(_strings(buf, cells[cell[r]], ce)).str.split(":")
            for i in range(len(fields)):
                recs[f"f{i}"] = split.list.get(pl.Series(place[:, i]), null_on_oob=True)
        return pl.DataFrame(lines), pl.DataFrame(recs)

    parts = [piece(t) for t in _ahead(_pieces(path, h.head, int(block_size), _VCF_GZIP))] or [piece(b"")]
    lines, recs = pl.concat([x[0] for x in parts]), pl.concat([x[1] for x in parts])
    line = recs["line"].to_numpy()
    out = [("sample", np.full(len(recs), name, object) if name is not None
            else np.asarray(names, object)[recs["sample"].to_numpy()]),
           ("chrom", lines["chrom"].to_numpy()[line]), ("start", recs["start"].to_numpy()),
           ("end", recs["end"].to_numpy()), ("pos", lines["pos"].to_numpy()[line]),
           (knew.get("ref", "ref"), lines["ref"].to_numpy()[line])]
    if alleles:
        allele = recs["allele"]
        out += [(knew.get("alt", "alt"), recs["alt"].to_numpy()),
                ("type", np.asarray(_TYPES, object)[recs["type"].to_numpy()])]
    if names and alleles:
        out += [("dosage", recs["dosage"].to_numpy()), ("phased", recs["phased"].to_numpy())]
    for k in fixed:
        v = lines[k].cast(pl.Float64, strict=False).to_numpy() if k == "qual" else _text(lines[k])
        out.append((knew.get(k, k), v[line]))
    if info or every:
        s = lines["info"]
        for k in _info_keys(s) if every else info:
            number, kind = h.info.get(k, (None, None))
            if alleles and number in ("A", "R"):
                out += _per_allele(_info_value(s, k).gather(line), number, kind, allele, knew.get(k, k))
            else:
                out.append((knew.get(k, k), _info(s, k, h.info, path)[line]))
    for i, k in enumerate(fields):
        v, (number, kind) = recs[f"f{i}"], h.format.get(k, (None, None))
        if kind is None and len(recs) and k not in fmt_keys:
            raise ValueError(f"{path}: no record has the FORMAT key {k!r}; the header declares: "
                             f"{', '.join(h.format) or 'none'}")
        if alleles and number in ("A", "R"):
            out += _per_allele(v, number, kind, allele, fnew.get(k, k))
        else:
            out.append((fnew.get(k, k), _guess(v) if kind is None else _one(v, kind) if number == "1" else _text(v)))
    taken = [k for k, _ in out]
    twice = sorted({k for k in taken if taken.count(k) > 1})
    if twice:
        raise ValueError(f"{path}: two columns are named {', '.join(map(repr, twice))}; give one another name with a "
                         f"mapping in keep= or fields=")
    return dict(out)


def _missing(buf: np.ndarray, cells: np.ndarray, w: np.ndarray) -> np.ndarray:
    """The places, among the genotypes that start at ``buf[cells]``, of those with no called allele:
    every allele is ``.``. ``w`` holds the first 4 bytes of each as a little-endian uint32, which
    settle ``.`` and ``./.`` (and every genotype that does not start with ``.``); the others that
    start with ``./`` are read on, one byte of each at a time."""
    dot = np.flatnonzero((w & 255) == 46)               # a missing genotype starts with '.'
    v = w[dot]
    b1, b2, b3 = (v >> 8) & 255, (v >> 16) & 255, v >> 24
    sep = _GT_SEP[b1]
    short = _GT_END[b1] | (sep & (b2 == 46) & _GT_END[b3])
    miss = np.zeros(len(cells), bool)
    miss[dot[short]] = True
    live = dot[sep & ~short]
    at = cells[live] + 2
    while len(live):
        b = buf[at]
        miss[live[_GT_END[b]]] = True                   # the end, reached through '.', '/' and '|' only
        go = _GT_NONE[b]
        live, at = live[go], at[go] + 1
    return np.flatnonzero(miss)


def _alt_fields(buf: np.ndarray, start: np.ndarray, end: np.ndarray):
    """ALT fields cut into alleles: ``(text, off, sep, first, count)``. ``text`` holds the fields
    one after another, field ``k`` from ``off[k]`` to ``off[k + 1]``; ``sep`` is where each allele
    ends in ``text``, sorted; ``first[k]`` is the place in ``sep`` of the end of the first allele of
    field ``k``, and ``count[k]`` the number of its alleles (0 for ``.``)."""
    ab, off = _gather(buf, start, end)
    sep = np.sort(np.r_[np.flatnonzero(ab == 44), off[1:]])
    first = np.searchsorted(sep, off[:-1], "right")
    count = np.searchsorted(sep, off[1:], "right") - first
    one = np.flatnonzero(np.diff(off) == 1)
    count[one[ab[off[one]] == 46]] = 0
    return ab, off, sep, first, count


def _genotypes(buf: np.ndarray, start: np.ndarray, end: np.ndarray, path):
    """The alternate alleles of the genotypes ``buf[start[k]:end[k]]``: ``(k, allele, copies,
    phased)``, one entry per allele that genotype ``k`` holds at least once, by genotype and then
    allele. A genotype is alleles (a number, or ``.`` for missing) joined by ``/`` or ``|``; it is
    phased when it has a separator and every separator is ``|``."""
    b, off = _gather(buf, start, end)
    gt = np.repeat(np.arange(len(start)), np.diff(off))
    sep = _GT_SEP[b]
    bad = ~(sep | ((b >= 48) & (b <= 57)) | (b == 46))
    if bad.any():
        k = gt[np.argmax(bad)]
        raise ValueError(f"{path}: the genotype {bytes(buf[start[k]:end[k]]).decode()!r} is not alleles joined by "
                         f"/ or |")
    head = np.ones(len(b), bool)                        # the first byte of an allele
    head[1:] = sep[:-1] | (gt[1:] != gt[:-1])
    token = np.cumsum(head) - 1
    n = int(head.sum())
    q = np.flatnonzero(~sep)
    tq = token[q]
    last = np.ones(len(q), bool)
    last[:-1] = tq[1:] != tq[:-1]
    tail = np.zeros(n, np.int64)
    tail[tq[last]] = q[last]
    digit = b[q].astype(np.int64) - 48
    value = np.bincount(tq, digit * 10.0 ** (tail[tq] - q), n).astype(np.int64)
    missing = np.bincount(tq, digit == -2, n) + (np.bincount(tq, minlength=n) == 0) > 0
    ok = ~missing & (value > 0)
    size = int(value.max(initial=0)) + 1
    key, copies = np.unique(gt[head][ok] * size + value[ok], return_counts=True)
    k = key // size
    phased = np.bincount(gt[sep], minlength=len(start))
    phased = (phased > 0) & (np.bincount(gt[b == 124], minlength=len(start)) == phased)
    return k, key % size, copies, phased[k]


def _only(buf: np.ndarray, start: np.ndarray, end: np.ndarray, allowed: np.ndarray) -> np.ndarray:
    """Whether every byte of ``buf[start[k]:end[k]]`` is one that ``allowed`` (256 bools) holds."""
    data, off = _gather(buf, start, end)
    bad = np.zeros(len(data) + 1, np.int64)
    np.cumsum(~allowed[data], out=bad[1:])
    return bad[off[1:]] == bad[off[:-1]]


def _change(rb, rs, re_, ab, as_, ae, p):
    """``(start, end, type)`` of alleles ``ab[as_:ae]`` of references ``rb[rs:re_]`` at 0-based
    ``p``: the reference bases each changes, as :func:`read_vcf_records` says, with a ``symbolic``
    allele at the base ``p`` (type: the place in ``_TYPES``)."""
    rl, al = re_ - rs, ae - as_
    plain = _only(rb, rs, re_, _BASES) & _only(ab, as_, ae, _BASES) & (rl > 0) & (al > 0)
    cut = np.zeros(len(p), np.int64)                    # equal last bases dropped
    live = np.flatnonzero(plain & (np.minimum(rl, al) > 1))
    while len(live):
        c = cut[live]
        live = live[_UPPER[rb[re_[live] - 1 - c]] == _UPPER[ab[ae[live] - 1 - c]]]
        cut[live] += 1
        live = live[np.minimum(rl[live], al[live]) - cut[live] > 1]
    rl, al = rl - cut, al - cut
    lead = np.zeros(len(p), np.int64)                   # then equal first bases
    live = np.flatnonzero(plain & (np.minimum(rl, al) > 1))
    while len(live):
        c = lead[live]
        live = live[_UPPER[rb[rs[live] + c]] == _UPPER[ab[as_[live] + c]]]
        lead[live] += 1
        live = live[np.minimum(rl[live], al[live]) - lead[live] > 1]
    rl, al, q = rl - lead, al - lead, p + lead
    x = np.flatnonzero(plain)
    same = np.zeros(len(p), bool)                       # the cut alleles start with the same base
    same[x] = _UPPER[rb[rs[x] + lead[x]]] == _UPPER[ab[as_[x] + lead[x]]]
    kind = np.select([~plain, (rl == 1) & (al == 1), (al == 1) & same, (rl == 1) & same, rl == al],
                     [5, 0, 1, 2, 3], 4).astype(np.int8)
    return q + (kind == 1), np.where(plain, q + rl, p + 1), kind

"""Parsing tab-separated text (BED, BEDPE, narrowPeak, bedGraph, VCF, ...) with polars.

The result is a dict of numpy columns, positions as int64 and everything
else as strings (object arrays), so callers never touch the frame library.
Leading ``#`` / ``track`` / ``browser`` lines are skipped and ``.gz`` files
are read directly.
"""
from __future__ import annotations

import gzip
import re
from typing import Dict, Sequence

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
                 floats: Sequence[int] = ()) -> Dict[int, np.ndarray]:
    """Columns ``columns`` (0-based) of a headerless TSV as numpy arrays.

    Columns in ``ints`` become int64, in ``floats`` float64, the rest strings.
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


# ── VCF ──────────────────────────────────────────────────────────────────────

VCF_FIXED = {"id": 2, "ref": 3, "alt": 4, "qual": 5, "filter": 6}      # name -> column (0-based)
_INFO = 7
_INFO_DECL = re.compile(r"##INFO=<ID=([^,>]+),Number=([^,>]+),Type=([^,>]+)")
_VCF_GZIP = (".gz", ".bgz")


def _vcf_header(path):
    """(header lines, fields of the first record or [], {INFO key: (Number, Type)} in header order)."""
    skip, declared = 0, {}
    with _open_text(path, suffixes=_VCF_GZIP, any_case=True) as f:
        for line in f:
            if line.startswith("#") or not line.strip():
                m = _INFO_DECL.match(line)
                if m:
                    declared[m.group(1)] = (m.group(2), m.group(3))
                skip += 1
                continue
            return skip, line.rstrip("\r\n").split("\t"), declared
    return skip, [], declared


def _vcf_error(path, exc) -> ValueError:
    return ValueError(f"{path}: cannot read as VCF (tab-separated CHROM POS ID REF ALT QUAL FILTER INFO after "
                      f"the '#' header lines): {exc}")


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
    skip, first, declared = _vcf_header(path)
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

    def text(s):
        return s.replace(".", None).to_numpy().astype(object)

    cols = {}
    for k in names:
        if k == "qual":
            cols[k] = df[f"c{VCF_FIXED[k]}"].cast(pl.Float64, strict=False).to_numpy()
        elif k in VCF_FIXED:
            cols[k] = text(df[f"c{VCF_FIXED[k]}"])
    if want_info:
        s = df[f"c{_INFO}"]
        if keep is True and not declared:            # no declarations: the keys the records use
            found = dict.fromkeys(item.split("=", 1)[0] for v in s.unique(maintain_order=True).drop_nulls().to_list()
                                  for item in v.split(";"))
            info = [k for k in found if k not in ("", ".")]
        for k in info:
            key = re.escape(k)
            value = s.str.extract(rf"(?:^|;){key}=([^;]*)", 1)
            number, kind = declared.get(k, (None, None))
            if kind == "Flag":
                cols[k] = s.str.contains(rf"(?:^|;){key}(?:;|=|$)").fill_null(False).to_numpy()
            elif number == "1" and kind == "Integer":
                v = value.cast(pl.Int64, strict=False)
                cols[k] = v.to_numpy() if v.null_count() == 0 else value.cast(pl.Float64, strict=False).to_numpy()
            elif number == "1" and kind == "Float":
                cols[k] = value.cast(pl.Float64, strict=False).to_numpy()
            elif kind is not None:
                cols[k] = text(value)
            else:                                    # undeclared
                given = value.is_not_null() & (value != ".")
                if not given.any():
                    flag = s.str.contains(rf"(?:^|;){key}(?:;|$)").fill_null(False)
                    if not flag.any():
                        known = ", ".join(declared) or "none"
                        raise ValueError(f"{path}: no record has the INFO key {k!r}; the header declares: {known}")
                    cols[k] = flag.to_numpy()
                    continue
                num = value.cast(pl.Float64, strict=False)
                cols[k] = num.to_numpy() if not (given & num.is_null()).any() else text(value)
    return df["c0"].to_numpy().astype(object), pos, {new.get(k, k): v for k, v in cols.items()}

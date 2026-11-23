"""Parsing tab-separated text (BED, BEDPE, narrowPeak, ...) with polars.

The result is a dict of numpy columns, positions as int64 and everything
else as strings (object arrays), so callers never touch the frame library.
Leading ``#`` / ``track`` / ``browser`` lines are skipped and ``.gz`` files
are read directly.
"""
from __future__ import annotations

import gzip
from typing import Dict, Sequence

import numpy as np


_HEADER = ("#", "track", "browser")


def _open_text(path, mode: str = "rt", *, suffixes=(".gz",), any_case: bool = False):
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

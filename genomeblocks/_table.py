"""What every genomeblocks table offers the rest of the ecosystem.

A class that can build an Arrow table of itself (``to_arrow``) gets, from
this mixin, the protocols other libraries look for — so polars, pandas,
DuckDB, seaborn, plotly, altair, narwhals and friends take the object as is:

    __arrow_c_stream__   Arrow PyCapsule stream (polars, pyarrow, duckdb, pandas >= 2.2)
    __dataframe__        dataframe interchange protocol (seaborn, pandas)
    __narwhals_dataframe__  a full narwhals frame backed by our Arrow table, which
                         narwhals-based tools (altair, plotly, marimo, ...) prefer
                         over the interchange protocol
    to_polars()          via Arrow (zero-copy for the numeric columns)
    shape / columns      like a DataFrame
    melt()               several columns as one long table (a pandas DataFrame), for seaborn

seaborn takes a table as ``data=`` with columns named by ``x=`` / ``y=`` / ``hue=`` (it reads
the table through ``__dataframe__``). Called on a table alone, without ``x`` or ``y``, seaborn
builds ``pandas.DataFrame(table)``, which has no protocol hook; pass ``data=table, x=...``.
"""
from __future__ import annotations


class TableMixin:
    """Protocols and conversions derived from ``to_arrow()``."""

    __slots__ = ()

    def __arrow_c_stream__(self, requested_schema=None):
        return self.to_arrow().__arrow_c_stream__(requested_schema)

    def __dataframe__(self, nan_as_null: bool = False, allow_copy: bool = True):
        return self.to_arrow().__dataframe__(nan_as_null=nan_as_null, allow_copy=allow_copy)

    def __narwhals_dataframe__(self):
        import narwhals as nw
        return nw.from_native(self.to_arrow(), eager_only=True)._compliant_frame

    def to_polars(self):
        """polars DataFrame (through Arrow: numeric columns are not copied)."""
        import polars as pl
        return pl.from_arrow(self.to_arrow())

    @property
    def shape(self):
        return (len(self), len(self.columns))

    def melt(self, columns, id=None, variable: str = "variable", value: str = "value"):
        """Several columns as one long table: one row per row and column, the column's name in
        ``variable`` and its value in ``value``, the ``id`` column(s) repeated alongside. This is
        what seaborn draws one line or box per group from::

            sns.lineplot(data=pro.melt(["0m", "30m", "4h"], id="klass"),
                         x="variable", y="value", hue="klass")

        Returns a pandas DataFrame, as ``to_pandas().melt(id_vars=id, value_vars=columns,
        var_name=variable, value_name=value)``: its rows are no longer rows of this table, so it
        is a plain frame. Only the columns named are converted."""
        cols = [columns] if isinstance(columns, str) else list(columns)
        ids = [] if id is None else [id] if isinstance(id, str) else list(id)
        have = self.columns
        missing = [c for c in ids + cols if c not in have]
        if missing:
            raise KeyError(f"melt: no column {', '.join(map(repr, missing))} (columns: {have})")
        return self._frame(list(dict.fromkeys(ids + cols))).melt(
            id_vars=ids, value_vars=cols, var_name=variable, value_name=value)

    def _frame(self, columns: list):
        """These columns as a pandas DataFrame."""
        return self.to_arrow().select(columns).to_pandas()


class FrameTable(TableMixin):
    """A table whose rows are its ``to_pandas()`` frame: ``to_arrow``, ``head`` and ``tail`` come
    from that frame."""

    __slots__ = ()

    def to_arrow(self):
        import pyarrow as pa
        return pa.Table.from_pandas(self.to_pandas(), preserve_index=False)

    def head(self, n: int = 5):
        return self.to_pandas().head(n)

    def tail(self, n: int = 5):
        return self.to_pandas().tail(n)

    def _frame(self, columns: list):
        return self.to_pandas()[columns]

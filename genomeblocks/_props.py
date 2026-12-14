"""Read-only arrays: ``freeze`` and ``Props``, the record/column type of version 3.

Every array a genomeblocks object holds is read-only (``writeable=False``):
columns are replaced, never edited, so sharing them is always safe.
"""
import numpy as np


def freeze(values, dtype=None):
    """Return ``values`` as a read-only numpy array.

    A read-only ndarray of the requested dtype (any dtype when ``dtype`` is
    None) is returned as is; anything else (a writable array, another dtype,
    a list, a scalar) is copied once into a new array that is then frozen, so
    the caller's array stays writable and unchanged.
    """
    if (isinstance(values, np.ndarray) and not values.flags.writeable
            and (dtype is None or values.dtype == np.dtype(dtype))):
        return values
    out = np.array(values, dtype=dtype)
    out.flags.writeable = False
    return out


def own(a, *more):
    """``a`` (and ``more``), arrays the caller just built and nobody else holds, marked read-only
    in place (no copy), so ``freeze`` and the owners share them instead of copying; None entries
    are skipped. Returns ``a``."""
    for x in (a, *more):
        if x is not None:
            x.flags.writeable = False
    return a


def _frozen_error(keys):
    names = ", ".join(repr(k) for k in sorted(keys, key=str))
    return ValueError(f"{names}: frozen key of this Props; it cannot be rebound or "
                      "removed, build a new owner object instead")


def held_error(held, keys=()):
    """The refusal of a table that is a block of a genome: its columns are replaced through the genome."""
    block, genome = held
    names = ", ".join(repr(k) for k in sorted(keys, key=str))
    what = f"column{'s' if len(keys) > 1 else ''} {names} belong{'' if len(keys) > 1 else 's'}" if keys \
        else "these columns belong"
    name = repr(next(iter(keys))) if len(keys) == 1 else "name"
    return ValueError(f"{what} to block {block!r} of genome {genome!r}: a column of a block is not replaced or "
                      f"removed in place. Replace it with genome.column({block!r}, {name}, values, overwrite=True); "
                      f"chains written before keep their rows, which were chosen on the old values. A copy of "
                      f"the table is free of the genome")


def _rebuild(cls, mapping, frozen):
    """Unpickle a ``Props`` (or subclass) through its constructor."""
    return cls(mapping, frozen=frozen)


class Props(dict):
    """dict of read-only numpy arrays with attribute access (``A.ep.w`` is ``A.ep['w']``).

    Every stored value goes through ``freeze``; keys named in ``frozen`` cannot
    be rebound or removed (``ValueError``). A refused operation changes nothing.

    The columns of a table that is a block of a :class:`~genomeblocks.Genome` are held:
    a key can be added, and a key that exists cannot be rebound or removed.
    """

    __slots__ = ("_frozen", "_held")

    def __init__(self, mapping, *, frozen=()):
        items = dict(mapping)
        frozen = frozenset(frozen)
        missing = frozen.difference(items)
        if missing:
            names = ", ".join(repr(k) for k in sorted(missing, key=str))
            raise ValueError(f"frozen= names {names}, not a key of the mapping")
        items = {k: freeze(v) for k, v in items.items()}
        object.__setattr__(self, "_frozen", frozen)
        object.__setattr__(self, "_held", None)
        super().__init__(items)

    @property
    def frozen(self):
        """Keys that cannot be rebound or removed (a ``frozenset``)."""
        return self._frozen

    def to_pandas(self):
        """The columns as a pandas DataFrame, in their order (a table block: ``genome.data("eqtl")``)."""
        import pandas as pd
        return pd.DataFrame(dict(self))

    def __getattr__(self, k):
        try:
            return self[k]
        except KeyError:
            raise AttributeError(k) from None

    def __setattr__(self, k, v):
        self[k] = v

    def _hold(self, block: str, genome: str) -> None:
        """Mark the mapping as the columns of ``block`` of ``genome``: its keys stay as they are."""
        object.__setattr__(self, "_held", (block, genome))

    def _free(self, keys) -> None:
        """Raise when one of ``keys`` cannot be rebound or removed."""
        hit = self._frozen.intersection(keys)
        if hit:
            raise _frozen_error(hit)
        if self._held is not None:
            hit = [k for k in keys if k in self]
            if hit:
                raise held_error(self._held, hit)

    def __setitem__(self, k, v):
        self._free([k])
        super().__setitem__(k, freeze(v))

    def __delitem__(self, k):
        self._free([k])
        super().__delitem__(k)

    def pop(self, k, *default):
        self._free([k])
        return super().pop(k, *default)

    def popitem(self):
        if self:
            self._free([next(reversed(self))])
        return super().popitem()

    def clear(self):
        if self._frozen:
            raise _frozen_error(self._frozen)
        self._free(list(self))
        super().clear()

    def update(self, *args, **kwargs):
        new = dict(*args, **kwargs)
        self._free(list(new))
        super().update({k: freeze(v) for k, v in new.items()})

    def __ior__(self, other):
        self.update(other)
        return self

    def setdefault(self, k, v=None):
        if k not in self:
            self[k] = v
        return self[k]

    def __reduce__(self):
        return _rebuild, (type(self), dict(self), self._frozen)

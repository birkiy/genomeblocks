"""How a long call runs: the CPUs this process may use (what ``workers=None`` is taken from) and
its ``progress`` reporting."""
from __future__ import annotations

import os


def cores() -> int:
    """CPUs this process may run on.

    Where the platform reports an affinity mask (Linux), its size: a cluster job given 8 CPUs
    of a 64-core node reads 8. Elsewhere the machine's CPU count.
    """
    try:
        return len(os.sched_getaffinity(0)) or 1
    except AttributeError:                       # macOS, Windows
        return os.cpu_count() or 1


def half_cores() -> int:
    """``workers=None``: half of :func:`cores`, at least 1."""
    return max(1, cores() // 2)


class Progress:
    """``progress=None | False | True | callable(done, total)`` of a long call over ``total`` units
    (None when unknown): ``update(k)`` after ``k`` more units. ``True`` draws a tqdm bar (``desc``),
    a callable is called as ``progress(done, total)`` after each update, None / False report
    nothing; anything else raises ``TypeError``. ``close()`` ends the bar; as a context manager it
    gives ``update`` and closes on exit."""

    __slots__ = ("_bar", "_fn", "done", "total")

    def __init__(self, progress, total, desc: str | None = None):
        if not (progress is None or progress is False or progress is True or callable(progress)):
            raise TypeError(f"progress must be None, True or a callable(done, total), "
                            f"not {type(progress).__name__}")
        self.done, self.total = 0, None if total is None else int(total)
        self._bar = self._fn = None
        if progress is True:
            from tqdm.auto import tqdm
            self._bar = tqdm(total=self.total, desc=desc, dynamic_ncols=True)
        elif progress is not None and progress is not False:
            self._fn = progress

    def update(self, k: int = 1) -> None:
        k = int(k)
        self.done += k
        if self._bar is not None:
            self._bar.update(k)
        elif self._fn is not None:
            self._fn(self.done, self.total)

    def close(self) -> None:
        if self._bar is not None:
            self._bar.close()

    def __enter__(self):
        return self.update

    def __exit__(self, *exc) -> None:
        self.close()

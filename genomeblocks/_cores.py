"""The CPUs this process may use (what ``workers=None`` is taken from)."""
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

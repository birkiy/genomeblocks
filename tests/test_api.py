"""The public surface: lazy exports, import cost."""
import subprocess
import sys

import pytest

import genomeblocks as gb


def test_every_export_resolves():
    for name in gb.__all__:
        assert getattr(gb, name) is not None, name
    assert sorted(gb.__all__) == gb.__all__


def test_removed_names_stay_gone():
    for name in ("set_backend", "make_genome", "Pair", "read_bedpe", "columnar", "to_legacy"):
        assert not hasattr(gb, name), name
    with pytest.raises(ImportError):
        __import__("genomeblocks.columnar")


def test_import_is_light():
    code = ("import sys, time; t = time.perf_counter(); import genomeblocks; from genomeblocks import Loci; "
            "dt = time.perf_counter() - t; heavy = [m for m in ('pandas', 'scipy', 'matplotlib', 'polars', "
            "'pyarrow', 'narwhals', 'cooler', 'pybigtools') if m in sys.modules]; print(dt, heavy)")
    out = subprocess.run([sys.executable, "-c", code], capture_output=True, text=True, check=True).stdout.split()
    assert float(out[0]) < 1.0
    assert out[1:] == ["[]"], out

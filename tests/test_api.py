"""The public surface: lazy exports, import cost."""
import subprocess
import sys

import pytest

import genomeblocks as gb


def test_every_export_resolves():
    for name in gb.__all__:
        assert getattr(gb, name) is not None, name
    assert sorted(gb.__all__) == gb.__all__
    assert {"Block", "Variants", "Table", "Signal", "Contacts"} <= set(gb.__all__)


def test_removed_names_stay_gone():
    for name in ("set_backend", "make_genome", "Pair", "read_bedpe", "columnar", "to_legacy",
                 "Architecture", "Atlas", "Expression", "View", "browser", "igv_html", "load_motifs",
                 "fithichip", "maps", "mustache", "hiccups", "Genome"):
        assert not hasattr(gb, name), name
    for module in ("signal", "stats", "se", "hichip", "bam", "loops", "architecture", "atlas", "genome"):
        with pytest.raises(ImportError):
            __import__(f"genomeblocks.{module}")
    import genomeblocks.contacts as contacts                 # functions on contact columns, no Contacts class
    assert contacts.__all__ == ["observed_over_expected", "rank_cutoff"]
    with pytest.raises(ImportError):
        __import__("genomeblocks.columnar")


def test_import_is_light():
    code = ("import sys, time; t = time.perf_counter(); import genomeblocks; from genomeblocks import Loci; "
            "dt = time.perf_counter() - t; heavy = [m for m in ('pandas', 'scipy', 'polars', "
            "'pyarrow', 'narwhals', 'pybigtools') if m in sys.modules]; print(dt, heavy)")
    out = subprocess.run([sys.executable, "-c", code], capture_output=True, text=True, check=True).stdout.split()
    assert float(out[0]) < 1.0
    assert out[1:] == ["[]"], out

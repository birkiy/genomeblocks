"""Signal cubes handed to other libraries (the table conversions are tested with Loci)."""
import numpy as np
import pytest


def test_cube_converters(cre):
    S = np.random.default_rng(0).random((len(cre), 2, 5))
    from genomeblocks import interop
    pytest.importorskip("xarray")
    da = interop.cube_to_xarray(S, cre, ["a", "b"], flank=250)
    assert da.dims == ("region", "track", "bin") and da.coords["bin"].values[0] == -200
    df = interop.cube_to_pandas(S, cre, ["a", "b"])
    assert df.shape[0] == len(cre)
    pytest.importorskip("anndata")
    ad = interop.cube_to_anndata(S, cre, ["a", "b"])
    assert ad.shape == (2, len(cre))
    assert list(ad.obs_names) == ["a", "b"] and list(ad.var_names) == list(cre.names)

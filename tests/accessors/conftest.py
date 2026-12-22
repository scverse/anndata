from __future__ import annotations

from string import ascii_lowercase

import numpy as np
import pandas as pd
import pytest
import scipy.sparse as sp

from anndata import AnnData


@pytest.fixture
def adata() -> AnnData:
    gen = np.random.default_rng()
    x = gen.random((100, 50), dtype=np.float32)
    layers = dict(
        a=sp.random_array((100, 50), format="csr", rng=np.random.default_rng())
    )
    obs = pd.DataFrame(
        dict(type=gen.integers(0, 3, size=100)),
        index="cell-" + np.arange(100).astype(str),
    )
    var_grp = pd.Categorical.from_codes(
        gen.integers(0, 6, size=50), categories=pd.Index(list(ascii_lowercase[:6]))
    )
    var = pd.DataFrame(
        dict(grp=var_grp),
        index="gene-" + np.arange(50).astype(str),
    )
    obsm = dict(umap=gen.random((100, 2)))
    varm = dict(df=pd.DataFrame(gen.random((50, 2)), var.index, ["a", "b"]))
    varp = dict(
        cons=sp.csr_array(sp.random_array((50, 50), rng=np.random.default_rng()))
    )
    return AnnData(x, obs, var, layers=layers, obsm=obsm, varm=varm, obsp={}, varp=varp)

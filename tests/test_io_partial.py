from __future__ import annotations

import warnings
from importlib.util import find_spec
from typing import TYPE_CHECKING

import h5py
import numpy as np
import pandas as pd
import pytest
import zarr
from scipy.sparse import csr_matrix

from anndata import AnnData, settings
from anndata._io.specs.registry import read_elem_partial
from anndata.io import read_elem, write_elem, write_h5ad, write_zarr
from anndata.tests.helpers import assert_equal, open_store

if TYPE_CHECKING:
    from collections.abc import Callable
    from pathlib import Path
    from typing import Literal

    from pandas._libs.missing import NAType
    from zarr.storage import MemoryStore

    from anndata.typing import AlignedArray

X = np.array([[1.0, 0.0, 3.0], [4.0, 0.0, 6.0], [0.0, 8.0, 0.0]], dtype="float32")
X_check = np.array([[4.0, 0.0], [0.0, 8.0]], dtype="float32")

WRITER = dict(h5ad=write_h5ad, zarr=write_zarr)


@pytest.mark.parametrize("typ", [np.asarray, csr_matrix])
def test_read_partial_X(
    diskfmt_store: Path | MemoryStore,
    typ: Callable[[object], AlignedArray],
    diskfmt: Literal["h5ad", "zarr"],
) -> None:
    adata = AnnData(X=typ(X))

    WRITER[diskfmt](diskfmt_store, adata)

    store = open_store(diskfmt_store, "r")
    if diskfmt == "zarr":
        X_part = read_elem_partial(store["X"], indices=([1, 2], [0, 1]))
    else:
        # h5py doesn't allow fancy indexing across multiple dimensions
        X_part = read_elem_partial(store["X"], indices=([1, 2],))
        X_part = X_part[:, [0, 1]]

    assert np.all(X_check == X_part)


@pytest.mark.skipif(not find_spec("scanpy"), reason="Scanpy is not installed")
@pytest.mark.parametrize(
    "allow_write_nullable_strings",
    [False, True],
    ids=["non_nullable", "nullable"],
)
def test_read_partial_adata(
    diskfmt_store: Path | MemoryStore,
    diskfmt: Literal["h5ad", "zarr"],
    *,
    allow_write_nullable_strings: bool,
) -> None:
    import scanpy as sc

    with warnings.catch_warnings():
        warnings.filterwarnings(
            "ignore", r"Moving element.*uns.*to.*obsp", FutureWarning
        )
        adata = sc.datasets.pbmc68k_reduced()

    with settings.override(allow_write_nullable_strings=allow_write_nullable_strings):
        WRITER[diskfmt](diskfmt_store, adata)

    storage = open_store(diskfmt_store, "r")

    obs_idx = [1, 2]
    var_idx = [0, 3]
    adata_sbs = adata[obs_idx, var_idx]

    if diskfmt == "zarr":
        part = read_elem_partial(storage["X"], indices=(obs_idx, var_idx))
    else:
        # h5py doesn't allow fancy indexing across multiple dimensions
        part = read_elem_partial(storage["X"], indices=(obs_idx,))
        part = part[:, var_idx]
    assert np.all(part == adata_sbs.X)

    part = read_elem_partial(storage["obs"], indices=(obs_idx,))
    assert np.all(part.keys() == adata_sbs.obs.keys())
    assert np.all(part.index == adata_sbs.obs.index)

    part = read_elem_partial(storage["var"], indices=(var_idx,))
    assert np.all(part.keys() == adata_sbs.var.keys())
    assert np.all(part.index == adata_sbs.var.index)

    assert isinstance(storage["obsm"], zarr.Group | h5py.Group)
    for key in storage["obsm"]:
        part = read_elem_partial(storage["obsm"][key], indices=(obs_idx,))
        assert np.all(part == adata_sbs.obsm[key])

    assert isinstance(storage["varm"], zarr.Group | h5py.Group)
    for key in storage["varm"]:
        part = read_elem_partial(storage["varm"][key], indices=(var_idx,))
        np.testing.assert_equal(part, adata_sbs.varm[key])

    assert isinstance(storage["obsp"], zarr.Group | h5py.Group)
    for key in storage["obsp"]:
        part = read_elem_partial(storage["obsp"][key], indices=(obs_idx, obs_idx))
        part = part.toarray()
        assert np.all(part == adata_sbs.obsp[key])

    # check uns just in case
    assert isinstance(storage["uns"], zarr.Group | h5py.Group)
    assert isinstance(uns := read_elem(storage["uns"]), dict)
    np.testing.assert_equal(uns.keys(), adata.uns.keys())


@pytest.mark.parametrize(
    "na_value",
    [pd.NA, np.nan],
    ids=["NA", "NaN"],
)
@pytest.mark.parametrize(
    ("indices", "expected_slice"),
    [
        pytest.param(slice(1, 4), slice(1, 4), id="slice"),
        pytest.param([1, 3], [1, 3], id="list"),
        pytest.param(([1, 3],), [1, 3], id="tuple_list"),
        pytest.param(
            np.array([False, True, False, True, False]),
            np.array([False, True, False, True, False]),
            id="bool_mask",
        ),
        pytest.param(slice(0, 0), slice(0, 0), id="empty_slice"),
    ],
)
def test_read_partial_nullable_string_array(
    diskfmt_store: Path | MemoryStore,
    na_value: NAType | float,
    indices: slice | list[int] | tuple[list[int]] | np.ndarray,
    expected_slice: slice | list[int] | np.ndarray,
) -> None:
    dtype = pd.StringDtype(na_value=na_value)
    arr = pd.array(["a", pd.NA, "c", pd.NA, "e"], dtype=dtype)

    store = open_store(diskfmt_store, "a")
    with settings.override(allow_write_nullable_strings=True):
        write_elem(store, "nullable_str", arr)

    assert store["nullable_str"].attrs["encoding-type"] == "nullable-string-array"

    part = read_elem_partial(store["nullable_str"], indices=indices)
    expected = arr[expected_slice]
    assert part.dtype == expected.dtype
    assert_equal(part, expected)


def test_read_partial_dataframe_nullable_string(
    diskfmt_store: Path | MemoryStore,
) -> None:
    df = pd.DataFrame(
        {
            "str_na": pd.array(
                ["x", pd.NA, "z", "w"], dtype=pd.StringDtype(na_value=pd.NA)
            ),
            "str_nan": pd.array(
                ["p", "q", pd.NA, "s"], dtype=pd.StringDtype(na_value=np.nan)
            ),
            "num": np.array([10, 20, 30, 40]),
        },
        index=pd.Index(["r0", "r1", "r2", "r3"], dtype=pd.StringDtype()),
    )

    store = open_store(diskfmt_store, "a")
    with settings.override(allow_write_nullable_strings=True):
        write_elem(store, "df", df)

    assert isinstance(df_group := store["df"], zarr.Group | h5py.Group)
    for key in ("str_na", "str_nan", "_index"):
        assert isinstance(elem := df_group[key], zarr.Group | h5py.Group)
        assert elem.attrs["encoding-type"] == "nullable-string-array"

    row_idx = [1, 3]
    part = read_elem_partial(
        df_group, items=["str_na", "str_nan"], indices=(row_idx, slice(None))
    )
    expected = df.loc[df.index[row_idx], ["str_na", "str_nan"]]
    assert_equal(part, expected)

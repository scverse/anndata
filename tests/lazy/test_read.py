from __future__ import annotations

from importlib.util import find_spec
from typing import TYPE_CHECKING

import numpy as np
import pandas as pd
import pytest
import zarr
from zarr.storage import MemoryStore

from anndata import AnnData
from anndata._core.xarray import Dataset2D
from anndata.compat import DaskArray, XDataset
from anndata.experimental import read_elem_lazy, read_lazy
from anndata.experimental.backed._io import ANNDATA_ELEMS
from anndata.io import read_zarr, write_elem, write_zarr
from anndata.tests.helpers import (
    GEN_ADATA_NO_XARRAY_ARGS,
    AccessTrackingStore,
    assert_equal,
    gen_adata,
    gen_typed_df,
)

if TYPE_CHECKING:
    from collections.abc import Callable
    from pathlib import Path
    from typing import Literal

    from anndata._types import AnnDataElem


pytestmark = pytest.mark.skipif(not find_spec("xarray"), reason="xarray not installed")


@pytest.mark.parametrize(
    ("elem_key", "sub_key"),
    [
        ("raw", "X"),
        ("obs", "cat"),
        ("obs", "int64"),
        *((elem_name, None) for elem_name in ANNDATA_ELEMS),
    ],
)
def test_access_count_elem_access(
    remote_store_tall_skinny: AccessTrackingStore,
    adata_remote_tall_skinny: AnnData,
    elem_key: AnnDataElem,
    sub_key: str,
    simple_subset_func: Callable[[AnnData], AnnData],
):
    full_path = f"{elem_key}/{sub_key}" if sub_key is not None else elem_key
    remote_store_tall_skinny.initialize_key_trackers({full_path, "X"})
    # a series of methods that should __not__ read in any data
    elem = getattr(simple_subset_func(adata_remote_tall_skinny), elem_key)
    if sub_key is not None:
        if elem_key in {"obs", "var"}:
            elem[sub_key]
        else:
            getattr(elem, sub_key)
    remote_store_tall_skinny.assert_access_count(full_path, 0)
    remote_store_tall_skinny.assert_access_count("X", 0)


def test_access_count_subset(
    remote_store_tall_skinny: AccessTrackingStore,
    adata_remote_tall_skinny: AnnData,
):
    non_obs_elem_names = filter(lambda e: e != "obs", ANNDATA_ELEMS)
    remote_store_tall_skinny.initialize_key_trackers([
        "obs/cat/codes",
        *non_obs_elem_names,
    ])
    adata_remote_tall_skinny[adata_remote_tall_skinny.obs["cat"] == "a", :]
    # all codes read in for subset (from 4 chunks as set in the fixture)
    remote_store_tall_skinny.assert_access_count("obs/cat/codes", 4)
    for elem_name in non_obs_elem_names:
        remote_store_tall_skinny.assert_access_count(elem_name, 0)


def test_access_count_subset_column_compute(
    remote_store_tall_skinny: AccessTrackingStore,
    adata_remote_tall_skinny: AnnData,
):
    remote_store_tall_skinny.initialize_key_trackers(["obs/int64"])
    adata_remote_tall_skinny[adata_remote_tall_skinny.shape[0] // 2, :].obs[
        "int64"
    ].compute()
    # two chunks needed for 0:10 subset
    remote_store_tall_skinny.assert_access_count("obs/int64", 1)


def test_access_count_index(
    remote_store_tall_skinny: AccessTrackingStore,
    adata_remote_tall_skinny_orig_store: MemoryStore,
) -> None:
    adata_orig = read_zarr(adata_remote_tall_skinny_orig_store)

    remote_store_tall_skinny.initialize_key_trackers(["obs/obs_names"])
    read_lazy(remote_store_tall_skinny, load_annotation_index=False)
    remote_store_tall_skinny.assert_access_count("obs/obs_names", 0)

    read_lazy(remote_store_tall_skinny)
    n_chunks = 4
    count_expected = (  # *2 when mask exists
        n_chunks * 2 if adata_orig.obs.index.dtype == "string" else n_chunks
    )
    remote_store_tall_skinny.assert_access_count("obs/obs_names", count_expected)


def test_access_count_dtype(
    remote_store_tall_skinny: AccessTrackingStore,
    adata_remote_tall_skinny: AnnData,
    adata_remote_tall_skinny_orig_store: MemoryStore,
) -> None:

    remote_store_tall_skinny.initialize_key_trackers(["obs/cat/categories"])
    remote_store_tall_skinny.assert_access_count("obs/cat/categories", 0)

    # This should only cause categories to be read in once (and their mask if applicable)
    adata_remote_tall_skinny.obs["cat"].dtype  # noqa: B018
    remote_store_tall_skinny.assert_access_count("obs/cat/categories", 1)
    adata_remote_tall_skinny.obs["cat"].dtype  # noqa: B018
    adata_remote_tall_skinny.obs["cat"].dtype  # noqa: B018
    remote_store_tall_skinny.assert_access_count("obs/cat/categories", 1)


def test_uns_uses_dask(adata_remote: AnnData):
    assert isinstance(adata_remote.uns["nested"]["nested_further"]["array"], DaskArray)


def test_read_lazy_empty_uns_array(tmp_path: Path):
    # Regression test for #2469: an empty array in ``uns`` is stored unchunked,
    # so the lazy chunk layout used to be an empty tuple, which dask rejects
    # ("Empty tuples are not allowed in chunks"). It must read lazily instead.
    path = tmp_path / "empty_uns.h5ad"
    adata = AnnData()
    adata.uns["uns_name"] = {"key_name": []}
    adata.write_h5ad(path)

    remote = read_lazy(path)
    arr = remote.uns["uns_name"]["key_name"]
    assert isinstance(arr, DaskArray)
    assert arr.shape == (0,)
    assert np.asarray(arr).shape == (0,)


def test_to_memory(adata_remote: AnnData, adata_orig: AnnData):
    remote_to_memory = adata_remote.to_memory()
    assert_equal(remote_to_memory, adata_orig)


def test_access_counts_obsm_df() -> None:
    adata = AnnData(
        X=np.array(np.random.rand(100, 20)),
    )
    adata.obsm["df"] = pd.DataFrame(
        {"col1": np.random.rand(100), "col2": np.random.rand(100)},
        index=adata.obs_names,
    )
    adata.write_zarr(orig_store := MemoryStore())
    store = AccessTrackingStore(orig_store)
    store.initialize_key_trackers(["obsm/df"])
    read_lazy(store, load_annotation_index=False)
    store.assert_access_count("obsm/df", 0)


def test_view_to_memory(adata_remote: AnnData, adata_orig: AnnData):
    obs_cats = adata_orig.obs["obs_cat"].cat.categories
    subset_obs = adata_orig.obs["obs_cat"] == obs_cats[0]
    assert_equal(adata_orig[subset_obs, :], adata_remote[subset_obs, :].to_memory())

    var_cats = adata_orig.var["var_cat"].cat.categories
    subset_var = adata_orig.var["var_cat"] == var_cats[0]
    assert_equal(adata_orig[:, subset_var], adata_remote[:, subset_var].to_memory())


def test_view_of_view_to_memory(adata_remote: AnnData, adata_orig: AnnData):
    cats_obs = adata_orig.obs["obs_cat"].cat.categories
    subset_obs = (adata_orig.obs["obs_cat"] == cats_obs[0]) | (
        adata_orig.obs["obs_cat"] == cats_obs[1]
    )
    subsetted_adata = adata_orig[subset_obs, :]
    subset_subset_obs = subsetted_adata.obs["obs_cat"] == cats_obs[1]
    subsetted_subsetted_adata = subsetted_adata[subset_subset_obs, :]
    assert_equal(
        subsetted_subsetted_adata,
        adata_remote[subset_obs, :][subset_subset_obs, :].to_memory(),
    )

    cats_var = adata_orig.var["var_cat"].cat.categories
    subset_var = (adata_orig.var["var_cat"] == cats_var[0]) | (
        adata_orig.var["var_cat"] == cats_var[1]
    )
    subsetted_adata = adata_orig[:, subset_var]
    subset_subset_var = subsetted_adata.var["var_cat"] == cats_var[1]
    subsetted_subsetted_adata = subsetted_adata[:, subset_subset_var]
    assert_equal(
        subsetted_subsetted_adata,
        adata_remote[:, subset_var][:, subset_subset_var].to_memory(),
    )


@pytest.mark.zarr_io
def test_unconsolidated(mtx_format):
    adata = gen_adata((10, 10), mtx_format, **GEN_ADATA_NO_XARRAY_ARGS)
    orig_store = MemoryStore()
    write_zarr(orig_store, adata, consolidate_metadata=False)
    store = AccessTrackingStore(orig_store)
    store.initialize_key_trackers(["obs/zarr.json", "zarr.json"])
    with pytest.warns(UserWarning, match=r"Did not read zarr as consolidated"):
        remote = read_lazy(store)
    remote_to_memory = remote.to_memory()
    assert_equal(remote_to_memory, adata)
    store.assert_access_count("obs/zarr.json", 1)


@pytest.mark.parametrize("attr", ["obs", "var"])
@pytest.mark.parametrize(
    "kind", ["pandas", "xarray", pytest.param("lazy", marks=pytest.mark.zarr_io)]
)
def test_set_dim_df_no_columns(
    attr: Literal["obs", "var"], kind: Literal["pandas", "xarray", "lazy"]
) -> None:
    """Assigning a frame without columns works and doesn’t warn (#2802)."""
    adata = AnnData(np.ones((2, 3)))
    match kind:
        case "pandas":
            df = pd.DataFrame(index=getattr(adata, f"{attr}_names"))
        case "xarray":
            df = XDataset.from_dataframe(
                pd.DataFrame(index=getattr(adata, f"{attr}_names"))
            )
        case "lazy":
            adata.write_zarr(store := MemoryStore())
            df = read_elem_lazy(zarr.open_group(store)[attr])
            assert isinstance(df, Dataset2D)
    setattr(adata, attr, df)
    assert getattr(adata, attr).columns.empty


def test_h5_file_obj(tmp_path: Path):
    adata = gen_adata((10, 10), **GEN_ADATA_NO_XARRAY_ARGS)
    orig_pth = tmp_path / "adata.h5ad"
    adata.write_h5ad(orig_pth)
    remote = read_lazy(orig_pth)
    assert remote.file.is_open
    assert remote.filename == orig_pth
    assert_equal(remote.to_memory(), adata)


@pytest.fixture(scope="session")
def df_group() -> zarr.Group:
    df = gen_typed_df(120)
    store = MemoryStore()
    g = zarr.open_group(store, mode="w", zarr_format=2)
    write_elem(g, "foo", df, dataset_kwargs={"chunks": 25})
    foo = zarr.open_group(store, mode="r")["foo"]
    assert isinstance(foo, zarr.Group)
    return foo


@pytest.mark.parametrize(
    ("chunks", "expected_chunks"),
    [((1,), (1,)), ((-1,), (120,)), (None, (25,))],
    ids=["small", "minus_one_uses_full", "none_uses_ondisk_chunking"],
)
def test_chunks_df(
    chunks: tuple[int] | None,
    expected_chunks: tuple[int],
    df_group: zarr.Group,
):
    ds = read_elem_lazy(df_group, chunks=chunks)
    assert isinstance(ds, Dataset2D)
    for k in ds:
        if isinstance(arr := ds[k].data, DaskArray):
            assert arr.chunksize == expected_chunks


def test_nullable_string_index_decoding(tmp_path: Path):
    """Test that nullable string indices are properly decoded from bytes.

    HDF5 stores strings as bytes. When reading nullable-string-array indices,
    they should be decoded to proper strings, not converted using str() which
    would produce "b'...'" representations.

    Regression test for https://github.com/scverse/anndata/issues/2271
    """
    expected_obs = ["cell_A", "cell_B", "cell_C", "cell_D", "cell_E"]
    expected_var = ["gene_X", "gene_Y", "gene_Z"]

    adata = AnnData(
        np.zeros((len(expected_obs), len(expected_var))),
        obs=dict(obs_names=expected_obs),
        var=dict(var_names=expected_var),
    )

    path = tmp_path / "test.h5ad"
    adata.write_h5ad(path)

    lazy = read_lazy(path)
    obs_names = list(lazy.obs_names)
    var_names = list(lazy.var_names)

    assert obs_names == expected_obs
    assert var_names == expected_var


@pytest.mark.zarr_io
def test_read_elem_lazy_zarr_rectilinear_chunks() -> None:
    """Regression test for #2793: lazy reading zarr arrays with rectilinear chunk grids."""
    if not hasattr(zarr.Array, "read_chunk_sizes"):
        pytest.skip("zarr version does not support rectilinear chunk grids")

    expected = np.arange(20, dtype="f8").reshape(10, 2)
    with zarr.config.set({"array.rectilinear_chunks": True}):
        g = zarr.open_group(MemoryStore(), mode="w")

        arr = g.create_array(
            "x",
            shape=(10, 2),
            dtype="f8",
            chunks=[[3, 5, 2], [2]],
            attributes={"encoding-type": "array", "encoding-version": "0.2.0"},
        )
        arr[:] = expected

        lazy = read_elem_lazy(g["x"])
        assert isinstance(lazy, DaskArray)
        assert lazy.chunks == ((3, 5, 2), (2,))
        np.testing.assert_array_equal(lazy.compute(), expected)

        lazy_rechunked = read_elem_lazy(g["x"], chunks=(5, 2))
        assert isinstance(lazy_rechunked, DaskArray)
        assert lazy_rechunked.chunks == ((5, 5), (2,))
        np.testing.assert_array_equal(lazy_rechunked.compute(), expected)

        sharded = g.create_array(
            "x_sharded",
            shape=(10, 2),
            dtype="f8",
            shards=[[4, 6], [2]],
            chunks=(2, 2),
            attributes={"encoding-type": "array", "encoding-version": "0.2.0"},
        )
        sharded[:] = expected
        lazy_sharded = read_elem_lazy(g["x_sharded"])
        assert isinstance(lazy_sharded, DaskArray)
        assert lazy_sharded.chunks == ((4, 6), (2,))
        np.testing.assert_array_equal(lazy_sharded.compute(), expected)

        g.create_array(
            "x_empty",
            shape=(0, 2),
            dtype="f8",
            chunks=[[3], [2]],
            attributes={"encoding-type": "array", "encoding-version": "0.2.0"},
        )
        lazy_empty = read_elem_lazy(g["x_empty"])
        assert isinstance(lazy_empty, DaskArray)
        assert lazy_empty.shape == (0, 2)
        assert lazy_empty.chunks == ((0,), (2,))
        assert lazy_empty.compute().shape == (0, 2)

        g_cat = g.create_group(
            "cat",
            attributes={
                "encoding-type": "categorical",
                "encoding-version": "0.2.0",
                "ordered": False,
            },
        )
        g_cat.create_array("codes", shape=(10,), dtype="i1", chunks=[[3, 5, 2]])[:] = (
            np.array([0, 1] * 5, dtype="i1")
        )
        g_cat.create_array("categories", data=np.array(["a", "b"], dtype=str))
        lazy_cat = read_elem_lazy(g_cat)
        assert lazy_cat.shape == (10,)

        g_mask = g.create_group(
            "nullable_int",
            attributes={
                "encoding-type": "nullable-integer",
                "encoding-version": "0.1.0",
            },
        )
        g_mask.create_array("values", shape=(10,), dtype="i8", chunks=[[3, 5, 2]])[
            :
        ] = np.arange(10, dtype="i8")
        g_mask.create_array("mask", shape=(10,), dtype="bool", chunks=[[3, 5, 2]])[
            :
        ] = np.zeros(10, dtype="bool")
        lazy_mask = read_elem_lazy(g_mask)
        assert lazy_mask.shape == (10,)

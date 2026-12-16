from __future__ import annotations

from collections.abc import Mapping
from typing import TYPE_CHECKING

import awkward as ak
import h5py
import numpy as np
import pandas as pd
import pytest
from scipy import sparse
from zarr.storage import MemoryStore

import anndata as ad
from anndata import AnnData, concat
from anndata._core import merge
from anndata._core.merge import _resolve_axis
from anndata._core.sparse_dataset import BaseCompressedSparseDataset
from anndata.experimental.merge import as_group, concat_on_disk
from anndata.io import read_elem, write_elem
from anndata.tests.helpers import assert_equal, gen_adata
from anndata.utils import asarray

if TYPE_CHECKING:
    from collections.abc import Collection
    from pathlib import Path
    from typing import Any, Literal

    from anndata._types import Join_T


GEN_ADATA_OOC_CONCAT_ARGS = dict(
    obsm_types=(
        sparse.csr_matrix,
        np.ndarray,
        pd.DataFrame,
    ),
    varm_types=(sparse.csr_matrix, np.ndarray, pd.DataFrame),
    layers_types=(sparse.csr_matrix, np.ndarray, pd.DataFrame),
)


@pytest.fixture(params=list(merge.MERGE_STRATEGIES.keys()))
def merge_strategy(request):
    return request.param


@pytest.fixture(params=[0, 1])
def axis(request) -> Literal[0, 1]:
    return request.param


@pytest.fixture(params=["array", "sparse", "sparse_array"])
def array_type(request) -> Literal["array", "sparse", "sparse_array"]:
    return request.param


@pytest.fixture(params=["inner", "outer"])
def join_type(request) -> Literal["inner", "outer"]:
    return request.param


@pytest.fixture(params=["zarr", "h5ad"])
def file_format(request) -> Literal["zarr", "h5ad"]:
    return request.param


# 5 is enough to guarantee that the feature is being used since the
# `test_anndatas` generates a minimum of 5 on at least one of the axes.
# Thus there will be at least 5 elems.
@pytest.fixture(params=[5, 1_000_000])
def max_loaded_elems(request) -> int:
    return request.param


def _make_store(
    tmp_path: Path, file_format: str, name: str, *, on_disk_zarr: bool
) -> Path | MemoryStore:
    if file_format == "h5ad" or on_disk_zarr:
        return tmp_path / f"{name}.{file_format}"
    return MemoryStore()


def _adatas_to_stores(
    adatas: Mapping[str, AnnData] | Collection[AnnData],
    tmp_path: Path,
    file_format: str,
    *,
    on_disk_zarr: bool,
) -> dict[str, Path | MemoryStore] | list[Path | MemoryStore]:
    """Gets list of adatas, writes them and returns their stores."""
    stores: dict[str, Path | MemoryStore] = {}
    for k, v in adatas.items() if isinstance(adatas, Mapping) else enumerate(adatas):
        store = _make_store(tmp_path, file_format, str(k), on_disk_zarr=on_disk_zarr)
        with as_group(store, mode="a") as f:
            write_elem(f, "/", v)
        stores[str(k)] = store
    return stores if isinstance(adatas, Mapping) else list(stores.values())


def assert_eq_concat_on_disk(
    adatas: Mapping[str, AnnData] | Collection[AnnData],
    tmp_path: Path,
    file_format: Literal["zarr", "h5ad"],
    max_loaded_elems: int | None = None,
    *args,
    merge_strategy: merge.StrategiesLiteral | None = None,
    on_disk_zarr: bool = False,
    **kwargs,
) -> Path | MemoryStore:
    """Concatenate on disk and compare to the in-memory result, returning the output store."""
    # create one from the concat function
    res1 = concat(adatas, *args, merge=merge_strategy, **kwargs)
    # create one from the on disk concat function
    stores = _adatas_to_stores(adatas, tmp_path, file_format, on_disk_zarr=on_disk_zarr)
    if max_loaded_elems is not None:
        kwargs["max_loaded_elems"] = max_loaded_elems

    out = _make_store(tmp_path, file_format, "out", on_disk_zarr=on_disk_zarr)
    concat_on_disk(stores, out, *args, merge=merge_strategy, **kwargs)
    with as_group(out, mode="r") as rg:
        res2 = read_elem(rg)
    assert_equal(res1, res2, exact=False)
    return out


def get_array_type(array_type, axis):
    if array_type == "sparse":
        return sparse.csr_matrix if axis == 0 else sparse.csc_matrix
    if array_type == "sparse_array":
        return sparse.csr_array if axis == 0 else sparse.csc_array
    if array_type == "array":
        return asarray
    msg = f"array_type {array_type} not implemented"
    raise NotImplementedError(msg)


def assert_sparse_concat_dtype(
    adatas, tmp_path, file_format, max_loaded_elems, *, axis, **kwargs
):
    if axis == 1:
        adatas = [a.T for a in adatas]
    expected = concat(adatas, axis=axis, **kwargs)
    out = assert_eq_concat_on_disk(
        adatas, tmp_path, file_format, max_loaded_elems, axis=axis, **kwargs
    )
    with as_group(out, mode="r") as group:
        actual = read_elem(group)
    for actual_array, expected_array in [
        (actual.X, expected.X),
        (actual.layers["counts"], expected.layers["counts"]),
    ]:
        assert actual_array.dtype == expected_array.dtype
        np.testing.assert_array_equal(actual_array.toarray(), expected_array.toarray())


@pytest.mark.parametrize(
    ("first_dtype", "second_dtype", "scale"),
    [
        (np.int8, np.int32, 300),
        (np.int32, np.float64, 0.5),
        (np.float32, np.complex64, 1 + 2j),
    ],
    ids=["wide-integers", "fractional", "complex"],
)
@pytest.mark.parametrize("reverse", [False, True], ids=["forward", "reverse"])
def test_concat_sparse_dtypes(
    tmp_path,
    file_format,
    max_loaded_elems,
    axis,
    first_dtype,
    second_dtype,
    scale,
    reverse,
):
    adatas = []
    for i, (dtype, factor) in enumerate([(first_dtype, 1), (second_dtype, scale)]):
        x = sparse.csr_matrix(
            [[0, 1, -1], [2, 0, -2], [3, -3, 0], [4, 0, -4]], dtype=dtype
        )
        x.data *= factor
        adatas.append(
            AnnData(
                x,
                obs=pd.DataFrame(index=[f"{i}-{j}" for j in range(x.shape[0])]),
                layers={"counts": x * 3},
            )
        )
    if reverse:
        adatas.reverse()
    # An unused fill value should not promote integer inputs to floating point.
    assert_sparse_concat_dtype(
        adatas, tmp_path, file_format, max_loaded_elems, axis=axis, fill_value=np.nan
    )


@pytest.mark.parametrize(
    "second_names", [["c", "b", "a"], ["b", "c", "d"]], ids=["reorder", "inner"]
)
def test_concat_sparse_unused_fill_dtype(tmp_path, file_format, axis, second_names):
    adatas = []
    for i, (names, dtype) in enumerate([
        (["a", "b", "c"], np.int8),
        (second_names, np.int32),
    ]):
        x = sparse.csr_matrix([[1, 2, 3]], dtype=dtype)
        if i:
            x *= 100
        adatas.append(
            AnnData(
                x,
                obs=pd.DataFrame(index=[str(i)]),
                var=pd.DataFrame(index=names),
                layers={"counts": x * 3},
            )
        )
    assert_sparse_concat_dtype(
        adatas,
        tmp_path,
        file_format,
        1_000_000,
        axis=axis,
        join="inner",
        fill_value=np.nan,
    )


@pytest.mark.parametrize("fill_value", [0.5, np.nan], ids=["fractional", "nan"])
def test_concat_sparse_fill_dtype(
    tmp_path, file_format, max_loaded_elems, axis, fill_value
):
    adatas = []
    for i, (values, names) in enumerate([
        ([[1, 0, 2], [0, 3, 0], [4, 0, 5], [0, 6, 0]], ["a", "b", "c"]),
        ([[7, 0], [0, 8], [9, 0], [0, 10], [11, 0]], ["c", "a"]),
    ]):
        x = sparse.csr_matrix(values, dtype=np.int32)
        adatas.append(
            AnnData(
                x,
                obs=pd.DataFrame(index=[f"{i}-{j}" for j in range(x.shape[0])]),
                var=pd.DataFrame(index=names),
                layers={"counts": x * 3},
            )
        )
    # The first input covers the union; only the later input needs filling.
    assert_sparse_concat_dtype(
        adatas,
        tmp_path,
        file_format,
        max_loaded_elems,
        axis=axis,
        join="outer",
        fill_value=fill_value,
    )


@pytest.mark.parametrize(
    ("first_shape", "second_shape", "fill_value"),
    [
        ((0, 3), (4, 3), None),
        ((4, 0), (4, 3), np.nan),
        ((4, 3), (4, 0), np.nan),
        ((4, 3), (4, 0), None),
        ((4, 0), (4, 0), None),
    ],
    ids=[
        "empty-first",
        "zero-width-first",
        "zero-width-second",
        "zero-width-default-fill",
        "zero-width-both",
    ],
)
def test_concat_sparse_empty_dtypes(
    tmp_path, file_format, axis, first_shape, second_shape, fill_value
):
    adatas = []
    for i, (shape, dtype, value) in enumerate([
        (first_shape, np.int8, 1),
        (second_shape, np.int32, 300),
    ]):
        x = sparse.csr_matrix(np.full(shape, value, dtype=dtype))
        adatas.append(
            AnnData(
                x,
                obs=pd.DataFrame(
                    index=pd.Index([f"{i}-{j}" for j in range(shape[0])], dtype="str")
                ),
                layers={"counts": x * 3},
            )
        )
    assert_sparse_concat_dtype(
        adatas,
        tmp_path,
        file_format,
        5,
        axis=axis,
        join="outer",
        fill_value=fill_value,
    )


@pytest.mark.parametrize("reindex", [True, False], ids=["reindex", "no_reindex"])
@pytest.mark.filterwarnings("ignore:Misaligned chunks detected")
def test_anndatas(
    *,
    axis: Literal[0, 1],
    array_type: Literal["array", "sparse", "sparse_array"],
    join_type: Join_T,
    tmp_path: Path,
    max_loaded_elems: int,
    file_format: Literal["zarr", "h5ad"],
    reindex: bool,
    merge_strategy: merge.StrategiesLiteral,
):
    off_axis: Literal[0, 1] = 1 if axis == 0 else 0
    _, off_axis_name = _resolve_axis(off_axis)
    random_axes = {0, 1} if reindex else {axis}
    sparse_fmt: Literal["csr", "csc"] = "csr" if axis == 0 else "csc"
    kw: dict[str, Any] = (
        GEN_ADATA_OOC_CONCAT_ARGS
        if not reindex
        else dict(
            obsm_types=(get_array_type("sparse", 1 - axis), np.ndarray, pd.DataFrame),
            varm_types=(get_array_type("sparse", 1 - axis), np.ndarray, pd.DataFrame),
            layers_types=(get_array_type("sparse", axis), np.ndarray, pd.DataFrame),
        )
    )

    adatas = []
    for i in range(3):
        M, N = (np.random.randint(5, 10) if a in random_axes else 50 for a in (0, 1))
        a = gen_adata(
            (M, N),
            X_type=get_array_type(array_type, axis),
            sparse_fmt=sparse_fmt,
            obs_dtypes=[pd.CategoricalDtype(ordered=False)],
            var_dtypes=[pd.CategoricalDtype(ordered=False)],
            **kw,
        )
        # ensure some names overlap, others do not, for the off-axis so that inner/outer is properly tested
        off_names = getattr(a, f"{off_axis_name}_names").array.copy()
        off_names[1::2] = f"{i}-" + off_names[1::2]
        setattr(a, f"{off_axis_name}_names", off_names)
        adatas.append(a)

    assert_eq_concat_on_disk(
        adatas,
        tmp_path,
        file_format,
        max_loaded_elems,
        axis=axis,
        join=join_type,
        merge_strategy=merge_strategy,
    )


def test_concat_ordered_categoricals_retained(tmp_path, file_format):
    a = AnnData(
        X=np.ones((5, 1)),
        obs=pd.DataFrame(
            {
                "cat_ordered": pd.Categorical(list("aabcd"), ordered=True),
            },
            index=[f"cell{i:02}" for i in range(5)],
        ),
    )
    b = AnnData(
        X=np.ones((5, 1)),
        obs=pd.DataFrame(
            {
                "cat_ordered": pd.Categorical(list("abcdd"), ordered=True),
            },
            index=[f"cell{i:02}" for i in range(5, 10)],
        ),
    )

    adatas = [a, b]
    assert_eq_concat_on_disk(adatas, tmp_path, file_format)


@pytest.fixture
def xxxm_adatas():
    def gen_index(n):
        return [f"cell{i}" for i in range(n)]

    return [
        AnnData(
            X=sparse.csr_matrix((3, 5)),
            obs=pd.DataFrame(index=gen_index(3)),
            obsm={
                "dense": np.arange(6).reshape(3, 2),
                "sparse": sparse.csr_matrix(np.arange(6).reshape(3, 2)),
                "df": pd.DataFrame(
                    {
                        "a": np.arange(3),
                        "b": list("abc"),
                        "c": pd.Categorical(list("aab")),
                    },
                    index=gen_index(3),
                ),
            },
        ),
        AnnData(
            X=sparse.csr_matrix((4, 10)),
            obs=pd.DataFrame(index=gen_index(4)),
            obsm=dict(
                dense=np.arange(12).reshape(4, 3),
                df=pd.DataFrame(dict(a=np.arange(3, 7)), index=gen_index(4)),
            ),
        ),
        AnnData(
            X=sparse.csr_matrix((2, 100)),
            obs=pd.DataFrame(index=gen_index(2)),
            obsm={
                "sparse": sparse.csr_matrix(np.arange(8).reshape(2, 4)),
                "dense": np.arange(4, 8).reshape(2, 2),
                "df": pd.DataFrame(
                    {
                        "a": np.arange(7, 9),
                        "b": list("cd"),
                        "c": pd.Categorical(list("ab")),
                    },
                    index=gen_index(2),
                ),
            },
        ),
    ]


def test_concatenate_xxxm(xxxm_adatas, tmp_path, file_format, join_type):
    if join_type == "outer":
        for i in range(len(xxxm_adatas)):
            xxxm_adatas[i] = xxxm_adatas[i].T
            xxxm_adatas[i].X = sparse.csr_matrix(xxxm_adatas[i].X)
    assert_eq_concat_on_disk(xxxm_adatas, tmp_path, file_format, join=join_type)


def test_singleton(xxxm_adatas, tmp_path, file_format):
    # A single input written to a path takes the `shutil` copy shortcut,
    # so this test needs the file system.
    assert_eq_concat_on_disk(
        xxxm_adatas[:1], tmp_path, file_format=file_format, on_disk_zarr=True
    )


def test_output_dir_exists(tmp_path):
    in_pth = tmp_path / "in.h5ad"
    out_pth = tmp_path / "does_not_exist" / "out.h5ad"

    AnnData(X=np.ones((5, 1))).write_h5ad(in_pth)

    with pytest.raises(FileNotFoundError, match=str(out_pth)):
        concat_on_disk([in_pth], out_pth)


def test_no_open_h5_file_handles_after_error(tmp_path):
    in_pth = tmp_path / "in.h5ad"
    in_pth2 = tmp_path / "in2.h5ad"
    out_pth = tmp_path / "out.h5ad"

    adata = AnnData(
        X=np.ones((2, 1)),
        obsm={
            "awk": ak.Array([
                [{"a": 1, "b": "foo"}],
                [{"a": 2, "b": "bar"}],
            ])
        },
    )
    adata.write_h5ad(in_pth)
    adata.write_h5ad(in_pth2)

    # Intentionally write an unsupported array type, which could leave dangling file handles:
    # https://github.com/scverse/anndata/issues/2198
    try:
        concat_on_disk([in_pth, in_pth2], out_pth)
    except NotImplementedError:
        for path in [in_pth, in_pth2, out_pth]:
            # should not error out because there are no file handles open
            f = h5py.File(path, mode="w")
            f.close()


def test_write_using_groups(tmp_path, file_format):
    in_store, in_store2, out_store = (
        _make_store(tmp_path, file_format, name, on_disk_zarr=False)
        for name in ["in", "in2", "out"]
    )

    adata = AnnData(X=np.ones((2, 1)))
    getattr(adata, f"write_{file_format}")(in_store)
    getattr(adata, f"write_{file_format}")(in_store2)

    with (
        as_group(in_store, mode="r") as f1,
        as_group(in_store2, mode="r") as f2,
        as_group(out_store, mode="w") as fout,
    ):
        concat_on_disk([f1, f2], fout)
    adata_out = getattr(ad, f"read_{file_format}")(out_store)
    assert_equal(adata_out, concat([adata, adata]))


def test_failure_w_no_args(tmp_path):
    with pytest.raises(ValueError, match=r"No objects to concatenate"):
        concat_on_disk([], tmp_path / "out.h5ad")


@pytest.mark.parametrize("reindex", [True, False], ids=["reindex", "no_reindex"])
@pytest.mark.filterwarnings("ignore:Misaligned chunks detected")
def test_max_loaded_elems_chunks_sparse_x(
    tmp_path, file_format, join_type, reindex, monkeypatch
):
    # chunking must not depend on whether the inputs need to be reindexed
    n_obs, n_vars, max_loaded_elems = 40, 10, 50
    kw = (
        GEN_ADATA_OOC_CONCAT_ARGS
        if not reindex
        else dict(
            obsm_types=(sparse.csc_matrix, np.ndarray, pd.DataFrame),
            varm_types=(sparse.csc_matrix, np.ndarray, pd.DataFrame),
            layers_types=(sparse.csr_matrix, np.ndarray, pd.DataFrame),
        )
    )
    adatas = []
    for i in range(3):
        a = gen_adata(
            (n_obs, n_vars),
            X_type=sparse.csr_matrix,
            obs_dtypes=[pd.CategoricalDtype(ordered=False)],
            var_dtypes=[pd.CategoricalDtype(ordered=False)],
            **kw,
        )
        # some names overlap, others do not, so that inner/outer is tested
        var_names = np.array([f"var{j}" for j in range(n_vars)], dtype=object)
        if reindex:
            var_names[1::2] = f"{i}-" + var_names[1::2]
        a.var_names = var_names
        adatas.append(a)

    appended_rows: list[int] = []
    append = BaseCompressedSparseDataset.append

    def spy(self, sparse_matrix):
        appended_rows.append(sparse_matrix.shape[0])
        return append(self, sparse_matrix)

    monkeypatch.setattr(BaseCompressedSparseDataset, "append", spy)
    assert_eq_concat_on_disk(
        adatas, tmp_path, file_format, max_loaded_elems, axis=0, join=join_type
    )
    assert appended_rows
    assert max(appended_rows) * n_vars <= max_loaded_elems

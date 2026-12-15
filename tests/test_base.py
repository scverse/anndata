from __future__ import annotations

import re
import warnings
from itertools import product
from typing import TYPE_CHECKING

import h5py
import numpy as np
import pandas as pd
import pytest
import zarr
from numpy import ma
from scipy import sparse as sp
from scipy.sparse import csr_matrix, issparse
from zarr.storage import MemoryStore

import anndata as ad
from anndata import AnnData, ImplicitModificationWarning
from anndata._core.raw import Raw
from anndata._core.sparse_dataset import sparse_dataset
from anndata._settings import settings
from anndata.acc import A
from anndata.compat import XDataset, xarray
from anndata.tests.helpers import (
    GEN_ADATA_NO_XARRAY_ARGS,
    assert_equal,
    gen_adata,
    get_multiindex_columns_df,
    jnp,
)
from anndata.types import AnnDataLike, AnnDataLikeMetadataOnly
from anndata.utils import asarray

if TYPE_CHECKING:
    from collections.abc import Callable
    from pathlib import Path
    from typing import Any, Literal

    from anndata.typing import Index1D

# some test objects that we use below
adata_dense = AnnData(np.array([[1, 2], [3, 4]]))
assert isinstance(adata_dense.X, np.ndarray)
adata_dense.layers["test"] = adata_dense.X
adata_sparse = AnnData(
    csr_matrix([[0, 2, 3], [0, 5, 6]]),
    dict(obs_names=["s1", "s2"], anno1=["c1", "c2"]),
    dict(var_names=["a", "b", "c"]),
)


@pytest.fixture(params=["zarr", "h5ad"], scope="session")
def diskfmt(request) -> Literal["zarr", "h5ad"]:
    return request.param


@pytest.fixture(
    params=[adata_sparse, adata_dense], ids=["sparse", "dense"], scope="session"
)
def adata(request) -> AnnData:
    return request.param


@pytest.fixture(scope="session")
def adata_on_disk(
    diskfmt: Literal["h5ad", "zarr"],
    adata: AnnData,
    tmp_path_factory: pytest.TempPathFactory,
) -> tuple[Path | MemoryStore, bool]:
    store = (
        tmp_path_factory.mktemp("disk_backed")
        / f"{'sparse' if adata is adata_sparse else 'dense'}.h5ad"
        if diskfmt == "h5ad"
        else MemoryStore()
    )
    getattr(adata, f"write_{diskfmt}")(store)
    return store, adata is adata_sparse


@pytest.mark.parametrize("elem_name", ["X", "obsm", "layers"])
def test_cant_copy_disk_backed(
    adata_on_disk: tuple[Path | MemoryStore, bool],
    elem_name: Literal["X", "obsm", "layers"],
):
    store, is_sparse = adata_on_disk
    is_zarr = isinstance(store, MemoryStore)
    root = (zarr.open if is_zarr else h5py.File)(store)
    assert isinstance(root, zarr.Group | h5py.File)
    elem = root["X"]
    X: object
    if is_sparse:
        assert isinstance(elem, zarr.Group | h5py.Group)
        X = ad.io.sparse_dataset(elem)
    else:
        X = elem
    kwargs: dict[str, Any] = {elem_name: (X if elem_name == "X" else {"X": X})}
    adata = AnnData(**kwargs)
    with pytest.raises(NotImplementedError, match=r"Copy is not implemented"):
        adata.copy()
    if not is_zarr:
        assert isinstance(root, h5py.File)
        root.close()


def test_creation():
    AnnData(np.array([[1, 2], [3, 4]]))
    AnnData(np.array([[1, 2], [3, 4]]), {}, {})
    AnnData(ma.array([[1, 2], [3, 4]]), uns=dict(mask=[0, 1, 1, 0]))
    AnnData(sp.eye(2, format="csr"))
    AnnData(sp.csr_array([[1, 0], [0, 1]]))
    X = np.array([[1, 2, 3], [4, 5, 6]])
    adata = AnnData(
        X=X,
        obs=dict(Obs=["A", "B"]),
        var=dict(Feat=["a", "b", "c"]),
        obsm=dict(X_pca=np.array([[1, 2], [3, 4]])),
        raw=dict(X=X, var=dict(var_names=["a", "b", "c"])),
    )

    assert adata.raw.X.tolist() == X.tolist()
    assert adata.raw.var_names.tolist() == ["a", "b", "c"]

    # init with empty data matrix
    shape = (3, 5)
    adata = AnnData(None, uns=dict(test=np.array((3, 3))), shape=shape)
    assert adata.X is None
    assert adata.shape == shape
    assert "test" in adata.uns


@pytest.mark.parametrize(
    ("src", "src_arg", "dim_msg"),
    [
        pytest.param(
            "X",
            adata_dense.X,
            "`{dim}` must have as many rows as `X` has {mat_dim}s",
            id="x",
        ),
        pytest.param(
            "shape", (2, 2), "`shape` is inconsistent with `{dim}`", id="shape"
        ),
    ],
)
@pytest.mark.parametrize("dim", ["obs", "var"])
@pytest.mark.parametrize(
    ("dim_arg", "msg"),
    [
        pytest.param(
            lambda _: dict(TooLong=[1, 2, 3, 4]),
            "Length of values (4) does not match length of index (2)",
            id="too_long_col",
        ),
        pytest.param(
            lambda dim: {f"{dim}_names": ["a", "b", "c"]}, None, id="too_many_names"
        ),
        pytest.param(
            lambda _: pd.DataFrame(index=["a", "b", "c"]), None, id="too_long_df"
        ),
    ],
)
def test_creation_error(src, src_arg, dim_msg, dim, dim_arg, msg: str | None):
    if msg is None:
        mat_dim = "row" if dim == "obs" else "column"
        msg = dim_msg.format(dim=dim, mat_dim=mat_dim)
    with pytest.raises(ValueError, match=re.escape(msg)):
        AnnData(**{src: src_arg, dim: dim_arg(dim)})


@pytest.mark.parametrize(
    ("mk_x", "msg"),
    [
        pytest.param(
            lambda: "string is not a valid X",
            r"X needs to be of one of <class 'numpy.ndarray'>.*not <class 'str'>\.",
            id="str",
        ),
        pytest.param(
            lambda: pytest.importorskip("xarray").Dataset(),
            r"X needs to be an array, not a dataset",
            id="xr_dataset",
        ),
    ],
)
def test_invalid_X(mk_x: Callable[[], object], msg: str) -> None:
    with pytest.raises(ValueError, match=msg):
        AnnData(mk_x())


def test_create_with_dfs() -> None:
    X = np.ones((6, 3))
    obs = pd.DataFrame(dict(cat_anno=pd.Categorical(["a", "a", "a", "a", "b", "a"])))
    obs_copy = obs.copy()
    adata = AnnData(X=X, obs=obs)
    assert obs.index.equals(obs_copy.index)
    assert obs.index.astype(str).equals(adata.obs.index)


def test_create_from_df():
    df = pd.DataFrame(np.ones((3, 2)), index=["a", "b", "c"], columns=["A", "B"])
    ad = AnnData(df)
    assert df.to_numpy().tolist() == ad.X.tolist()
    assert df.columns.tolist() == ad.var_names.tolist()
    assert df.index.tolist() == ad.obs_names.tolist()


@pytest.mark.parametrize("attr", ["X", "obs", "obsm"])
def test_error_create_from_multiindex_df(attr):
    df = get_multiindex_columns_df((100, 20))
    val = df if attr != "obsm" else {"df": df}
    with pytest.raises(ValueError, match=r"MultiIndex columns are not supported"):
        AnnData(**{attr: val}, shape=(100, 10))


def test_create_from_sparse_df():
    s = sp.random(20, 30, density=0.2, format="csr")
    obs_names = [f"obs{i}" for i in range(20)]
    var_names = [f"var{i}" for i in range(30)]
    df = pd.DataFrame.sparse.from_spmatrix(s, index=obs_names, columns=var_names)
    a = AnnData(df)
    b = AnnData(s, obs=pd.DataFrame(index=obs_names), var=pd.DataFrame(index=var_names))
    assert_equal(a, b)
    assert issparse(a.X)


def test_create_from_df_with_obs_and_var():
    df = pd.DataFrame(np.ones((3, 2)), index=["a", "b", "c"], columns=["A", "B"])
    obs = pd.DataFrame(np.ones((3, 1)), index=df.index, columns=["C"])
    var = pd.DataFrame(np.ones((2, 1)), index=df.columns, columns=["D"])
    ad = AnnData(df, obs=obs, var=var)
    assert df.to_numpy().tolist() == ad.X.tolist()
    assert df.columns.tolist() == ad.var_names.tolist()
    assert df.index.tolist() == ad.obs_names.tolist()
    assert obs.equals(ad.obs)
    assert var.equals(ad.var)

    with pytest.raises(ValueError, match=r"Index of obs must match index of X."):
        AnnData(df, obs=obs.reset_index())
    with pytest.raises(ValueError, match=r"Index of var must match columns of X."):
        AnnData(df, var=var.reset_index())


def test_matching_int_index() -> None:
    adata = AnnData(
        pd.DataFrame(dict(a=[0.0, 0.5]), index=[0, 1]), obs=pd.DataFrame(index=[0, 1])
    )
    pd.testing.assert_index_equal(adata.obs_names, pd.Index(["0", "1"]))


def test_from_df_and_dict() -> None:
    df = pd.DataFrame(dict(a=[0.1, 0.2, 0.3], b=[1.1, 1.2, 1.3]))
    adata = AnnData(df, dict(species=pd.Categorical(["a", "b", "a"])))
    assert adata.obs["species"].tolist() == ["a", "b", "a"]


def test_df_warnings() -> None:
    df = pd.DataFrame(dict(A=[1, 2, 3], B=[1.0, 2.0, 3.0]), index=["a", "b", "c"])
    with pytest.warns(UserWarning, match=r"X.*dtype float64"):
        adata = AnnData(df)
    with pytest.warns(UserWarning, match=r"X.*dtype float64"):
        adata.X = df


@pytest.mark.parametrize("use_raw", [True, False], ids=["raw", "no_raw"])
@pytest.mark.parametrize("use_uns", [True, False], ids=["uns", "no_uns"])
def test_sizeof_print_stratified(capsys, *, use_raw: bool, use_uns: bool):
    adata = gen_adata((10, 20))
    if use_uns:
        adata.uns = {"foo": np.arange(10), "nested": {"here": np.arange(10)}}
    else:
        adata.uns = {}
    if use_raw:
        adata.raw = adata.copy()
    adata.__sizeof__(show_stratified=True)
    captured = capsys.readouterr()
    for attr in [
        "layers",
        "obsm",
        "varm",
        "obsp",
        "varp",
    ]:
        assert attr in captured.out
    assert use_uns == ("uns" in captured.out)
    assert use_raw == ("raw" in captured.out)


@pytest.mark.parametrize("attr", ["X", "layers", "obsm", "varm", "obsp", "varp"])
@pytest.mark.parametrize("when", ["init", "assign"])
def test_convert_matrix(attr, when):
    """Test that initializing or assigning aligned arrays to a np.matrix converts it."""
    with warnings.catch_warnings():
        warnings.filterwarnings(
            "ignore", r"the matrix.*not.*recommended", PendingDeprecationWarning
        )
        mat = np.matrix([[1, 2], [3, 0]])

    direct = attr in {"X"}

    with pytest.warns(  # noqa: PT031
        expected_warning=ImplicitModificationWarning, match=r"np\.ndarray"
    ):
        if when == "init":
            adata = (
                AnnData(**{attr: mat})
                if direct
                else AnnData(shape=(2, 2), **{attr: {"a": mat}})
            )
        elif when == "assign":
            adata = AnnData(shape=(2, 2))
            if direct:
                setattr(adata, attr, mat)
            else:
                getattr(adata, attr)["a"] = mat
        else:
            raise ValueError(when)

    arr = getattr(adata, attr) if direct else getattr(adata, attr)["a"]
    assert isinstance(arr, np.ndarray), f"{arr} is not an array"
    assert not isinstance(arr, np.matrix), f"{arr} is still a matrix"


def test_attr_deletion() -> None:
    full = gen_adata((30, 30))
    # Empty has just X, obs_names, var_names
    empty = AnnData(None, obs=full.obs[[]], var=full.var[[]])
    for attr in ["X", "obs", "var", "obsm", "varm", "obsp", "varp", "layers", "uns"]:
        delattr(full, attr)
        assert_equal(getattr(full, attr), getattr(empty, attr))
    assert_equal(full, empty, exact=True)


def test_names() -> None:
    adata = AnnData(
        np.array([[1, 2, 3], [4, 5, 6]]),
        dict(obs_names=["A", "B"]),
        dict(var_names=["a", "b", "c"]),
    )

    assert adata.obs_names.tolist() == ["A", "B"]
    assert adata.var_names.tolist() == ["a", "b", "c"]

    adata = AnnData(np.array([[1, 2], [3, 4], [5, 6]]), var=dict(var_names=["a", "b"]))
    assert adata.var_names.tolist() == ["a", "b"]


@pytest.mark.parametrize(
    ("names", "after"),
    [
        pytest.param(["a", "b"], None, id="list"),
        pytest.param(
            pd.Series(["AAD", "CCA"], name="barcodes"), "barcodes", id="Series-str"
        ),
        pytest.param(pd.Series(["x", "y"], name=0), None, id="Series-int"),
    ],
)
@pytest.mark.parametrize("attr", ["obs_names", "var_names"])
def test_setting_index_names(names, after, attr):
    adata = adata_dense.copy()
    assert getattr(adata, attr).name is None
    setattr(adata, attr, names)
    assert getattr(adata, attr).name == after
    if hasattr(names, "name"):
        assert names.name is not None

    # Testing for views
    new = adata[:, :]
    assert new.is_view
    setattr(new, attr, names)
    assert_equal(new, adata, exact=True)
    assert not new.is_view


@pytest.mark.parametrize("attr", ["obs_names", "var_names"])
def test_setting_index_names_error(attr):
    orig = adata_sparse[:2, :2]
    adata = adata_sparse[:2, :2]
    assert getattr(adata, attr).name is None
    with pytest.raises(ValueError, match=rf"AnnData expects \.{attr[:3]}\.index\.name"):
        setattr(adata, attr, pd.Index(["x", "y"], name=0))
    assert adata.is_view
    assert getattr(adata, attr).tolist() != ["x", "y"]
    assert getattr(adata, attr).tolist() == getattr(orig, attr).tolist()
    assert_equal(orig, adata, exact=True)


@pytest.mark.parametrize("dim", ["obs", "var"])
@pytest.mark.parametrize(
    ("obs_xdataset", "var_xdataset"), [(False, False), (True, True)]
)
def test_setting_dim_index(dim, obs_xdataset, var_xdataset):
    index_attr = f"{dim}_names"
    mapping_attr = f"{dim}m"

    orig = gen_adata((5, 5), obs_xdataset=obs_xdataset, var_xdataset=var_xdataset)
    orig.raw = orig.copy()
    curr = orig.copy()
    view = orig[:, :]
    new_idx = pd.Index(list("abcde"), name="letters")

    setattr(curr, index_attr, new_idx)
    pd.testing.assert_index_equal(getattr(curr, index_attr), new_idx)
    pd.testing.assert_index_equal(getattr(curr, mapping_attr)["df"].index, new_idx)
    pd.testing.assert_index_equal(getattr(curr, mapping_attr).dim_names, new_idx)
    pd.testing.assert_index_equal(curr.obs_names, curr.raw.obs_names)

    # Testing view behaviour
    setattr(view, index_attr, new_idx)
    assert not view.is_view
    pd.testing.assert_index_equal(getattr(view, index_attr), new_idx)
    pd.testing.assert_index_equal(getattr(view, mapping_attr)["df"].index, new_idx)
    pd.testing.assert_index_equal(getattr(view, mapping_attr).dim_names, new_idx)
    with pytest.raises(AssertionError):
        pd.testing.assert_index_equal(
            getattr(view, index_attr), getattr(orig, index_attr)
        )
    assert_equal(view, curr, exact=True)

    # test case in #459
    fake_m = pd.DataFrame(curr.X.T, index=getattr(curr, index_attr))
    getattr(curr, mapping_attr)["df2"] = fake_m


def test_indices_dtypes() -> None:
    adata = AnnData(
        np.array([[1, 2, 3], [4, 5, 6]]),
        dict(obs_names=["A", "B"]),
        dict(var_names=["a", "b", "c"]),
    )
    adata.obs_names = ["ö", "a"]
    assert adata.obs_names.tolist() == ["ö", "a"]


@pytest.mark.parametrize(
    "xp",
    [pytest.param(jnp, marks=pytest.mark.array_api), np],
    ids=["jax", "numpy"],
)
def test_slicing(xp) -> None:
    adata = AnnData(xp.array([[1, 2, 3], [4, 5, 6]]))

    # assert adata[:, 0].X.tolist() == adata.X[:, 0].tolist()  # No longer the case

    assert asarray(adata[0, 0].X).tolist() == xp.reshape(1, (1, 1)).tolist()
    assert (
        asarray(adata[0, :].X).tolist()
        == xp.reshape(xp.array([1, 2, 3]), (1, 3)).tolist()
    )
    assert (
        asarray(adata[:, 0].X).tolist() == xp.reshape(xp.array([1, 4]), (2, 1)).tolist()
    )

    assert asarray(adata[:, [0, 1]].X).tolist() == [[1, 2], [4, 5]]
    assert asarray(adata[:, xp.array([0, 2])].X).tolist() == [[1, 3], [4, 6]]
    assert asarray(adata[:, xp.array([False, True, True])].X).tolist() == [
        [2, 3],
        [5, 6],
    ]
    assert (
        asarray(adata[xp.array([0]), xp.array([0, 2])].X).tolist()
        == asarray(adata[xp.array([0]), :][:, xp.array([0, 2])].X).tolist()
    )
    assert asarray(adata[:, 1:3].X).tolist() == [[2, 3], [5, 6]]

    assert asarray(adata[0:2, :][:, 0:2].X).tolist() == [[1, 2], [4, 5]]
    assert (
        asarray(adata[0:1, :][:, 0:2].X).tolist()
        == xp.reshape(xp.array([1, 2]), (1, 2)).tolist()
    )
    assert asarray(adata[0, :][:, 0].X).tolist() == xp.reshape(1, (1, 1)).tolist()
    assert asarray(adata[:, 0:2][0:2, :].X).tolist() == [[1, 2], [4, 5]]
    assert (
        asarray(adata[:, 0:2][0:1, :].X).tolist()
        == xp.reshape(xp.array([1, 2]), (1, 2)).tolist()
    )
    assert asarray(adata[:, 0][0, :].X).tolist() == xp.reshape(1, (1, 1)).tolist()


def test_boolean_slicing():
    adata = AnnData(np.array([[1, 2, 3], [4, 5, 6]]))

    obs_selector = np.array([True, False], dtype=bool)
    vars_selector = np.array([True, False, False], dtype=bool)
    assert adata[obs_selector, :][:, vars_selector].X.tolist() == [[1]]
    assert adata[:, vars_selector][obs_selector, :].X.tolist() == [[1]]
    assert adata[obs_selector, :][:, 0].X.tolist() == [[1]]
    assert adata[:, 0][obs_selector, :].X.tolist() == [[1]]
    assert adata[0, :][:, vars_selector].X.tolist() == [[1]]
    assert adata[:, vars_selector][0, :].X.tolist() == [[1]]

    obs_selector = np.array([True, False], dtype=bool)
    vars_selector = np.array([True, True, False], dtype=bool)
    assert adata[obs_selector, :][:, vars_selector].X.tolist() == [[1, 2]]
    assert adata[:, vars_selector][obs_selector, :].X.tolist() == [[1, 2]]
    assert adata[obs_selector, :][:, 0:2].X.tolist() == [[1, 2]]
    assert adata[:, 0:2][obs_selector, :].X.tolist() == [[1, 2]]
    assert adata[0, :][:, vars_selector].X.tolist() == [[1, 2]]
    assert adata[:, vars_selector][0, :].X.tolist() == [[1, 2]]

    obs_selector = np.array([True, True], dtype=bool)
    vars_selector = np.array([True, True, False], dtype=bool)
    assert adata[obs_selector, :][:, vars_selector].X.tolist() == [
        [1, 2],
        [4, 5],
    ]
    assert adata[:, vars_selector][obs_selector, :].X.tolist() == [
        [1, 2],
        [4, 5],
    ]
    assert adata[obs_selector, :][:, 0:2].X.tolist() == [[1, 2], [4, 5]]
    assert adata[:, 0:2][obs_selector, :].X.tolist() == [[1, 2], [4, 5]]
    assert adata[0:2, :][:, vars_selector].X.tolist() == [[1, 2], [4, 5]]
    assert adata[:, vars_selector][0:2, :].X.tolist() == [[1, 2], [4, 5]]


def test_oob_boolean_slicing() -> None:
    len1, len2 = np.random.choice(100, 2, replace=False)
    with pytest.raises(IndexError) as e:
        AnnData(np.empty((len1, 100)))[np.random.randint(0, 2, len2, dtype=bool), :]
    assert str(len1) in str(e.value)
    assert str(len2) in str(e.value)

    len1, len2 = np.random.choice(100, 2, replace=False)
    with pytest.raises(IndexError) as e:
        AnnData(np.empty((100, len1)))[:, np.random.randint(0, 2, len2, dtype=bool)]
    assert str(len1) in str(e.value)
    assert str(len2) in str(e.value)


def test_pd_index(subtests: pytest.Subtests) -> None:
    adata = AnnData(
        np.array([[1, 2, 3], [4, 5, 6], [7, 8, 9]]),
        dict(obs_names=["A", "B", "C"]),
        dict(var_names=["a", "b", "c"]),
    )
    with subtests.test("bool"):
        assert_equal(
            adata[pd.Index(adata.obs_names.isin(["A", "B"]))],
            adata[adata.obs_names.isin(["A", "B"])],
        )
    with subtests.test("bool"):
        assert_equal(
            adata[pd.Index([0, 2])],
            adata[[0, 2]],
        )


def test_slicing_strings():
    adata = AnnData(
        np.array([[1, 2, 3], [4, 5, 6]]),
        dict(obs_names=["A", "B"]),
        dict(var_names=["a", "b", "c"]),
    )

    assert adata["A", "a"].X.tolist() == [[1]]
    assert adata["A", :].X.tolist() == [[1, 2, 3]]
    assert adata[:, "a"].X.tolist() == [[1], [4]]
    assert adata[:, ["a", "b"]].X.tolist() == [[1, 2], [4, 5]]
    assert adata[:, np.array(["a", "c"])].X.tolist() == [[1, 3], [4, 6]]
    assert adata[:, "b":"c"].X.tolist() == [[2, 3], [5, 6]]

    with pytest.raises(KeyError):
        _ = adata[:, "X"]
    with pytest.raises(KeyError):
        _ = adata["X", :]
    with pytest.raises(KeyError):
        _ = adata["A":"X", :]
    with pytest.raises(KeyError):
        _ = adata[:, "a":"X"]

    # Test if errors are helpful
    with pytest.raises(KeyError, match=r"not_in_var"):
        adata[:, ["A", "B", "not_in_var"]]
    with pytest.raises(KeyError, match=r"not_in_obs"):
        adata[["A", "B", "not_in_obs"], :]


@pytest.mark.parametrize(
    "cls",
    [lambda s: s, lambda s: s.array, lambda s: s.to_numpy()],
    ids=["pd_ser", "pd_arr", "np_arr"],
)
def test_slicing_pd(cls: Callable[[pd.Series], Index1D]):
    adata = AnnData(
        np.array([[1, 2], [3, 4], [5, 6]]),
        dict(obs_names=["A", "B", "C"]),
        dict(var_names=["a", "b"]),
    )
    df = pd.DataFrame(dict(a=["1", "2", "2"]))
    df1 = pd.DataFrame(dict(b=["1", "2"]))
    assert adata[cls(df["a"]) == "2"].X.tolist() == [[3, 4], [5, 6]]  # ty: ignore[missing-union-attribute]  # `X` can be any `AlignedArray`
    assert adata[:, cls(df1["b"]) == "2"].X.tolist() == [[2], [4], [6]]  # ty: ignore[missing-union-attribute]  # see above


def test_strings_to_categoricals() -> None:
    adata = AnnData(
        np.array([[1, 2], [3, 4], [5, 6], [7, 8]]), dict(k=["a", "a", "b", "b"])
    )
    adata.strings_to_categoricals()
    assert adata.obs["k"].cat.categories.tolist() == ["a", "b"]


def test_slicing_remove_unused_categories() -> None:
    adata = AnnData(
        np.array([[1, 2], [3, 4], [5, 6], [7, 8]]), dict(k=["a", "a", "b", "b"])
    )
    adata.strings_to_categoricals()
    assert adata[2:4].obs["k"].cat.categories.tolist() == ["b"]


def test_slicing_dont_remove_unused_categories() -> None:
    with settings.override(remove_unused_categories=False):
        adata = AnnData(
            np.array([[1, 2], [3, 4], [5, 6], [7, 8]]), dict(k=["a", "a", "b", "b"])
        )
        adata.strings_to_categoricals()
        assert adata[2:4].obs["k"].cat.categories.tolist() == ["a", "b"]


def test_no_uniqueness_check_gives_repeat_indices() -> None:
    with settings.override(check_uniqueness=False):
        obs_names = ["0", "0", "1", "1"]
        with warnings.catch_warnings():
            warnings.simplefilter("error")
            adata = AnnData(
                np.array([[1, 2], [3, 4], [5, 6], [7, 8]]),
                obs=pd.DataFrame(index=obs_names),
            )
    assert adata.obs_names.tolist() == obs_names


def test_get_subset_annotation() -> None:
    adata = AnnData(
        np.array([[1, 2, 3], [4, 5, 6]]),
        dict(S=["A", "B"]),
        dict(F=["a", "b", "c"]),
    )

    assert adata[0, 0].obs["S"].tolist() == ["A"]
    assert adata[0, 0].var["F"].tolist() == ["a"]


def test_append_col() -> None:
    adata = AnnData(np.array([[1, 2, 3], [4, 5, 6]]))

    adata.obs["new"] = [1, 2]
    # this worked in the initial AnnData, but not with a dataframe
    # adata.obs[['new2', 'new3']] = [['A', 'B'], ['c', 'd']]

    with pytest.raises(
        ValueError, match=r"Length of values.*does not match length of index"
    ):
        adata.obs["new4"] = ["far", "too", "long"]


def test_delete_col():
    adata = AnnData(np.array([[1, 2, 3], [4, 5, 6]]), dict(o1=[1, 2], o2=[3, 4]))
    assert adata.obs.columns.tolist() == ["o1", "o2"]

    del adata.obs["o1"]
    assert adata.obs.columns.tolist() == ["o2"]
    assert adata.obs["o2"].tolist() == [3, 4]


def test_set_obs() -> None:
    adata = AnnData(np.array([[1, 2, 3], [4, 5, 6]]))

    adata.obs = pd.DataFrame(dict(a=[3, 4]))
    assert adata.obs_names.tolist() == ["0", "1"]

    with pytest.raises(ValueError, match="`shape` is inconsistent with `obs`"):
        adata.obs = pd.DataFrame(dict(a=[3, 4, 5]))


@pytest.mark.parametrize("attr", ["obs", "var"])
@pytest.mark.parametrize(
    "convert",
    [
        pytest.param(lambda df: df, id="pandas"),
        pytest.param(
            lambda df: XDataset.from_dataframe(df),  # noqa: PLW0108
            marks=pytest.mark.skipif(not xarray, reason="xarray missing"),
            id="xarray",
        ),
    ],
)
def test_set_dim_df_no_columns(
    attr: Literal["obs", "var"], convert: Callable[[pd.DataFrame], object]
) -> None:
    """Assigning a frame without columns works and doesn’t warn (#2802)."""
    adata = AnnData(np.ones((2, 3)))
    setattr(adata, attr, convert(pd.DataFrame(index=getattr(adata, f"{attr}_names"))))
    assert getattr(adata, attr).columns.empty


def test_multicol():
    adata = AnnData(np.array([[1, 2, 3], [4, 5, 6]]))
    # 'c' keeps the columns as should be
    adata.obsm["c"] = np.array([[0.0, 1.0], [2, 3]])
    assert adata.obsm.keys() == {"c"}
    assert adata.obsm["c"].tolist() == [[0.0, 1.0], [2, 3]]


def test_n_obs() -> None:
    adata = AnnData(np.array([[1, 2], [3, 4], [5, 6]]))
    assert adata.n_obs == 3
    adata1 = adata[:2]
    assert adata1.n_obs == 2


def test_equality_comparisons() -> None:
    adata1 = AnnData(np.array([[1, 2], [3, 4], [5, 6]]))
    adata2 = AnnData(np.array([[1, 2], [3, 4], [5, 6]]))
    with pytest.raises(NotImplementedError):
        adata1 == adata1  # noqa: B015, PLR0124
    with pytest.raises(NotImplementedError):
        adata1 == adata2  # noqa: B015
    with pytest.raises(NotImplementedError):
        adata1 != adata2  # noqa: B015
    with pytest.raises(NotImplementedError):
        adata1 == 1  # noqa: B015
    with pytest.raises(NotImplementedError):
        adata1 != 1  # noqa: B015


def test_rename_categories() -> None:
    X = np.ones((6, 3))
    obs = pd.DataFrame(dict(cat_anno=pd.Categorical(["a", "a", "a", "a", "b", "a"])))
    adata = AnnData(X=X, obs=obs)
    adata.uns["tool"] = {}
    adata.uns["tool"]["cat_array"] = np.rec.fromarrays(
        [np.ones(2) for cat in adata.obs["cat_anno"].cat.categories],
        dtype=[(cat, "float32") for cat in adata.obs["cat_anno"].cat.categories],
    )
    adata.uns["tool"]["params"] = dict(groupby="cat_anno")

    new_categories = ["c", "d"]
    with pytest.warns(FutureWarning, match=r"cat\.rename_categories"):
        adata.rename_categories("cat_anno", new_categories)  # ty: ignore[deprecated]

    assert list(adata.obs["cat_anno"].cat.categories) == new_categories
    assert list(adata.uns["tool"]["cat_array"].dtype.names) == new_categories


def test_pickle() -> None:
    import pickle

    adata = AnnData()
    adata2 = pickle.loads(pickle.dumps(adata))
    assert adata2.obsm.parent is adata2


def test_to_df_dense() -> None:
    X_df = adata_dense.to_df()
    layer_df = adata_dense.to_df(layer="test")

    np.testing.assert_array_equal(adata_dense.layers["test"], layer_df.values)
    np.testing.assert_array_equal(adata_dense.X, X_df.values)
    pd.testing.assert_index_equal(X_df.columns, layer_df.columns)
    pd.testing.assert_index_equal(X_df.index, layer_df.index)


@pytest.mark.filterwarnings("ignore:.*Use anndata.acc.A instead of.*:FutureWarning")
def test_convenience(subtests: pytest.Subtests) -> None:
    adata = adata_sparse.copy()
    assert isinstance(adata.X, csr_matrix)
    adata.layers["x2"] = adata.X * 2
    adata.var["anno2"] = ["p1", "p2", "p3"]
    adata.raw = adata.copy()
    adata.X = adata.X / 2
    adata_dense = adata.copy()
    assert isinstance(adata_dense.X, csr_matrix)
    adata_dense.X = adata_dense.X.toarray()

    def assert_same_op_result(a1, a2, op, /, *args, label: str = "", **kwargs) -> None:
        label = f"{op.__name__}-{'-'.join(map(str, args))}" + (
            f"-{label}" if label else ""
        )
        with subtests.test(label, **kwargs):
            r1 = op(a1, *args, **kwargs)
            r2 = op(a2, *args, **kwargs)
            assert np.all(r1 == r2)
            assert type(r1) is type(r2)

    assert adata.raw is not None
    with subtests.test("obs_vector"):
        assert np.allclose(asarray(adata.obs_vector("b")), np.array([1.0, 2.5]))  # ty: ignore[deprecated]
        assert np.allclose(asarray(adata.raw.obs_vector("c")), np.array([3, 6]))
        assert np.all(adata.obs_vector("anno1") == np.array(["c1", "c2"]))  # ty: ignore[deprecated]
    with subtests.test("var_vector"):
        assert np.allclose(asarray(adata.var_vector("s1")), np.array([0, 1.0, 1.5]))  # ty: ignore[deprecated]
        assert np.allclose(asarray(adata.raw.var_vector("s2")), np.array([0, 5, 6]))

    for obs_k, layer in product(["a", "b", "c", "anno1"], [None, "x2"]):
        assert_same_op_result(
            adata,
            adata_dense,
            AnnData.obs_vector,  # ty: ignore[deprecated]
            obs_k,
            layer=layer,
        )
    for obs_k in ["a", "b", "c"]:
        assert_same_op_result(
            adata.raw, adata_dense.raw, Raw.obs_vector, obs_k, label="raw"
        )
    for var_k, layer in product(["s1", "s2", "anno2"], [None, "x2"]):
        assert_same_op_result(
            adata,
            adata_dense,
            AnnData.var_vector,  # ty: ignore[deprecated]
            var_k,
            layer=layer,
        )
    for var_k in ["s1", "s2", "anno2"]:
        assert_same_op_result(
            adata.raw, adata_dense.raw, Raw.var_vector, var_k, label="raw"
        )


def test_1d_slice_dtypes(subtests: pytest.Subtests) -> None:
    N, M = 10, 20
    obs_df = pd.DataFrame(
        dict(
            cat=pd.Categorical(np.arange(N, dtype=int)),
            int=np.arange(N, dtype=int),
            float=np.arange(N, dtype=float),
            obj=[str(i) for i in np.arange(N, dtype=int)],
        ),
        index=[f"cell{i}" for i in np.arange(N, dtype=int)],
    )
    var_df = pd.DataFrame(
        dict(
            cat=pd.Categorical(np.arange(M, dtype=int)),
            int=np.arange(M, dtype=int),
            float=np.arange(M, dtype=float),
            obj=[str(i) for i in np.arange(M, dtype=int)],
        ),
        index=[f"gene{i}" for i in np.arange(M, dtype=int)],
    )
    adata = AnnData(X=np.random.random((N, M)), obs=obs_df, var=var_df)

    new_obs_df = pd.DataFrame(
        {k: adata[A.obs[k]] for k in obs_df.columns}, index=adata.obs_names
    )
    new_var_df = pd.DataFrame(
        {k: adata[A.var[k]] for k in var_df.columns}, index=adata.var_names
    )

    with subtests.test("obs"):
        assert new_obs_df.dtypes.to_dict() == obs_df.dtypes.to_dict()
        assert np.all(new_obs_df == obs_df)
    with subtests.test("var"):
        assert new_var_df.dtypes.to_dict() == var_df.dtypes.to_dict()
        assert np.all(new_var_df == var_df)


def test_to_df_sparse():
    X = adata_sparse.X.toarray()
    df = adata_sparse.to_df()
    assert df[df.columns[0]].dtype == pd.SparseDtype(np.int64, 0)
    assert df.to_numpy().tolist() == X.tolist()


def test_to_df_no_X() -> None:
    adata = AnnData(
        obs=pd.DataFrame(index=[f"cell-{i:02}" for i in range(20)]),
        var=pd.DataFrame(index=[f"gene-{i:02}" for i in range(30)]),
        layers={"present": np.ones((20, 30))},
    )
    v = adata[:10]

    with pytest.raises(ValueError, match=r"X is None"):
        _ = adata.to_df()
    with pytest.raises(ValueError, match=r"X is None"):
        _ = v.to_df()

    expected = pd.DataFrame(
        np.ones(adata.shape), index=adata.obs_names, columns=adata.var_names
    )
    actual = adata.to_df(layer="present")

    pd.testing.assert_frame_equal(actual, expected)

    view_expected = pd.DataFrame(
        np.ones(v.shape), index=v.obs_names, columns=v.var_names
    )
    view_actual = v.to_df(layer="present")

    pd.testing.assert_frame_equal(view_actual, view_expected)


def test_copy() -> None:
    adata_copy = adata_sparse.copy()

    def assert_eq_not_id(a, b):
        assert a is not b
        assert issparse(a) == issparse(b)
        if issparse(a):
            assert np.all(a.data == b.data)
            assert np.all(a.indices == b.indices)
            assert np.all(a.indptr == b.indptr)
        else:
            assert np.all(a == b)

    assert adata_sparse is not adata_copy
    assert_eq_not_id(adata_sparse.X, adata_copy.X)
    for attr in ["layers", "var", "obs", "obsm", "varm"]:
        map_sprs = getattr(adata_sparse, attr)
        map_copy = getattr(adata_copy, attr)
        assert map_sprs is not map_copy
        if attr not in {"obs", "var"}:
            # check that we don’t create too many references
            assert getattr(adata_copy, f"_{attr}") is map_copy._data
        assert_eq_not_id(map_sprs.keys(), map_copy.keys())
        for key in map_sprs:
            assert_eq_not_id(map_sprs[key], map_copy[key])


def test_to_memory_no_copy() -> None:
    adata = gen_adata((3, 5), **GEN_ADATA_NO_XARRAY_ARGS)
    mem = adata.to_memory()

    assert mem.X is adata.X
    # Currently does not hold for `obs`, `var`, but should in future
    for key in adata.layers:
        assert mem.layers[key] is adata.layers[key]
    for key in adata.obsm:
        assert mem.obsm[key] is adata.obsm[key]
    for key in adata.varm:
        assert mem.varm[key] is adata.varm[key]
    for key in adata.obsp:
        assert mem.obsp[key] is adata.obsp[key]
    for key in adata.varp:
        assert mem.varp[key] is adata.varp[key]


@pytest.mark.parametrize("axis", ["obs", "var"])
@pytest.mark.parametrize("elem_type", ["p", "m"])
def test_create_adata_from_single_axis_elem(
    axis: Literal["obs", "var"], elem_type: Literal["m", "p"], tmp_path: Path
):
    d = dict(
        a=np.zeros((10, 10)),
    )
    kwargs: dict[str, Any] = {f"{axis}{elem_type}": d}
    in_memory = AnnData(**kwargs)
    assert in_memory.shape == ((10, 0) if axis == "obs" else (0, 10))
    in_memory.write_h5ad(tmp_path / "adata.h5ad")
    from_disk = ad.read_h5ad(tmp_path / "adata.h5ad")
    assert_equal(from_disk, in_memory)


@pytest.mark.parametrize("in_x", [True, False], ids=["X", "layers"])
@pytest.mark.parametrize("is_sparse", [True, False], ids=["sparse", "dense"])
@pytest.mark.parametrize("storage", ["h5ad", "zarr"])
def test_transpose_errors_with_backed_arrays(
    tmp_path: Path, storage: str, *, is_sparse: bool, in_x: bool
):
    adata = AnnData(X=csr_matrix(np.ones((3, 4))) if is_sparse else np.ones((3, 4)))
    store = tmp_path / "test.h5ad" if storage == "h5ad" else MemoryStore()
    getattr(adata, f"write_{storage}")(store)
    f = (h5py.File if storage == "h5ad" else zarr.open)(store)
    assert isinstance(f, zarr.Group | h5py.File)
    elem = f["X"]
    raw_array: object
    if is_sparse:
        assert isinstance(elem, zarr.Group | h5py.Group)
        raw_array = sparse_dataset(elem)
    else:
        raw_array = elem

    kwargs: dict[str, Any] = (
        {"X": raw_array} if in_x else {"layers": {"test": raw_array}}
    )
    adata = AnnData(**kwargs)

    with pytest.raises(ValueError, match=r"Cannot transpose anndata object"):
        adata.transpose()
    if storage == "h5ad":
        assert isinstance(f, h5py.File)
        f.close()


def test_protocol_compatibility(adata: AnnData) -> None:
    # annotated assignments are checked by ty, the asserts at runtime
    a: AnnDataLike = adata
    assert isinstance(a, AnnDataLike)
    m: AnnDataLikeMetadataOnly = adata
    assert isinstance(m, AnnDataLikeMetadataOnly)

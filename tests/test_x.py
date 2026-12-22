"""Tests for the attribute .X"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest
from scipy import sparse

import anndata as ad
from anndata import AnnData
from anndata._warnings import ImplicitModificationWarning
from anndata.tests.helpers import (
    GEN_ADATA_NO_XARRAY_ARGS,
    IGNORE_SPMATRIX_DEPRECATION,
    assert_equal,
    gen_adata,
    jnp_array_or_idempotent,
)
from anndata.utils import asarray

UNLABELLED_ARRAY_TYPES = [
    pytest.param(sparse.csr_matrix, id="csr", marks=IGNORE_SPMATRIX_DEPRECATION),
    pytest.param(sparse.csc_matrix, id="csc", marks=IGNORE_SPMATRIX_DEPRECATION),
    pytest.param(sparse.csr_array, id="csr_array"),
    pytest.param(sparse.csc_array, id="csc_array"),
    pytest.param(asarray, id="ndarray"),
    pytest.param(jnp_array_or_idempotent, id="jax", marks=pytest.mark.array_api),
]
SINGULAR_SHAPES = [
    pytest.param(shape, id=str(shape)) for shape in [(1, 10), (10, 1), (1, 1)]
]


@pytest.mark.parametrize("shape", SINGULAR_SHAPES)
@pytest.mark.parametrize("orig_array_type", UNLABELLED_ARRAY_TYPES)
@pytest.mark.parametrize("new_array_type", UNLABELLED_ARRAY_TYPES)
def test_setter_singular_dim(shape, orig_array_type, new_array_type):
    # https://github.com/scverse/anndata/issues/500
    adata = gen_adata(shape, X_type=orig_array_type)
    to_assign = new_array_type(np.ones(shape))
    adata.X = to_assign
    np.testing.assert_equal(asarray(adata.X), 1)
    assert isinstance(adata.X, type(to_assign))


@pytest.mark.parametrize("orig_array_type", UNLABELLED_ARRAY_TYPES)
@pytest.mark.parametrize("new_array_type", UNLABELLED_ARRAY_TYPES)
def test_setter_view(orig_array_type, new_array_type):
    adata = gen_adata((10, 10), X_type=orig_array_type)
    orig_X = adata.X
    expected_X = asarray(orig_X.copy())
    to_assign = new_array_type(np.ones((9, 9)))
    view = adata[:9, :9]
    with (
        pytest.warns(ImplicitModificationWarning, match=r"initializing view as actual"),
    ):
        view.X = to_assign
    # view has been initialized
    new_adata = view
    assert not new_adata.is_view
    assert_equal(new_adata.X, to_assign)
    assert isinstance(new_adata.X, type(to_assign))
    assert_equal(adata.X, expected_X)


###############################
# Tests for `adata.X is None` #
###############################


def test_set_x_is_none() -> None:
    # test setter and getter
    adata = AnnData(np.array([[1, 2, 3], [4, 5, 6]]), dict(o1=[1, 2], o2=[3, 4]))
    adata.X = None
    assert adata.X is None


def test_del_set_equiv_x() -> None:
    """Tests that `del adata.X` is equivalent to `adata.X = None`"""
    # test setter and deleter
    orig = gen_adata((10, 10))
    copy = orig.copy()

    del orig.X
    copy.X = None

    assert orig.X is None
    assert_equal(orig, copy)

    # Check that deleting again is still fine
    del orig.X
    assert orig.X is None


@pytest.mark.parametrize(
    ("obs", "var", "shape_expected"),
    [
        pytest.param(dict(obs_names=["1", "2"]), None, (2, 0), id="obs"),
        pytest.param(None, dict(var_names=["a", "b"]), (0, 2), id="var"),
        pytest.param(
            dict(obs_names=["1", "2", "3"]),
            dict(var_names=["a", "b"]),
            (3, 2),
            id="both",
        ),
    ],
)
def test_init_x_as_none_shape_from_obs_var(obs, var, shape_expected):
    adata = AnnData(None, obs, var)
    assert adata.X is None
    assert adata.shape == shape_expected


def test_init_x_as_none_explicit_shape() -> None:
    shape = (3, 5)
    adata = AnnData(None, uns=dict(test=np.array((3, 3))), shape=shape)
    assert adata.X is None
    assert adata.shape == shape


@pytest.mark.parametrize("shape", [*SINGULAR_SHAPES, pytest.param((5, 3), id="(5, 3)")])
def test_transpose_with_X_as_none(shape):
    adata = gen_adata(shape, X_type=lambda x: None)
    adataT = adata.transpose()
    assert_equal(adataT.shape, shape[::-1])
    assert_equal(adataT.obsp.keys(), adata.varp.keys())
    assert_equal(adataT.T, adata)


def test_copy() -> None:
    adata = AnnData(
        None,
        obs=pd.DataFrame(index=[f"cell{i:03}" for i in range(100)]),
        var=pd.DataFrame(index=[f"gene{i:03}" for i in range(200)]),
    )
    assert_equal(adata.copy(), adata)


def test_copy_view() -> None:
    adata = AnnData(
        None,
        obs=pd.DataFrame(index=[f"cell{i:03}" for i in range(100)]),
        var=pd.DataFrame(index=[f"gene{i:03}" for i in range(200)]),
    )
    v = adata[::-2, ::-2]
    assert_equal(v.copy(), v)


############
# IO tests #
############


def test_io_missing_X(diskfmt_store, diskfmt):
    write = lambda obj, pth: getattr(obj, f"write_{diskfmt}")(pth)
    read = getattr(ad, f"read_{diskfmt}")

    adata = gen_adata((20, 30), **GEN_ADATA_NO_XARRAY_ARGS)
    del adata.X

    write(adata, diskfmt_store)
    from_disk = read(diskfmt_store)

    assert_equal(from_disk, adata)


def test_fail_on_non_csr_csc_matrix() -> None:
    X = sparse.eye(100, format="coo")
    with pytest.raises(
        ValueError,
        match=r"Only CSR and CSC.*",
    ):
        ad.AnnData(X=X)


class _ArrayApiNoDLPack:
    def __init__(self, arr: np.ndarray):
        self._arr = arr
        self.shape = arr.shape
        self.size = arr.size
        self.device = "cpu"
        self.dtype = arr.dtype
        self.ndim = arr.ndim

    def __array_namespace__(self, *, api_version=None):
        return np

    def to_device(self, device, /, *, stream=None):
        return self

    def __getitem__(self, k):
        return _ArrayApiNoDLPack(self._arr[k])

    @property
    def T(self) -> _ArrayApiNoDLPack:
        return _ArrayApiNoDLPack(self._arr.T)


def test_store_array_api_without_dlpack() -> None:
    X = _ArrayApiNoDLPack(np.arange(6.0).reshape(2, 3))
    adata = ad.AnnData(X)
    assert adata.X is X
    assert adata.shape == (2, 3)

    # also usable as a layer, and survives subsetting
    adata.layers["copy"] = _ArrayApiNoDLPack(np.zeros((2, 3)))
    assert isinstance(adata[0:1].X, _ArrayApiNoDLPack)

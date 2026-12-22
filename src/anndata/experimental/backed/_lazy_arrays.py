from __future__ import annotations

from functools import cached_property
from typing import TYPE_CHECKING

import h5py
import numpy as np
import pandas as pd
import zarr

from anndata._core.index import _subset_dispatch
from anndata._core.views import _as_view_dispatch
from anndata._io.specs.lazy_methods import get_chunksize

from ..._io.utils import pandas_nullable_dtype
from ..._settings import settings
from ...compat import H5AsTypeView, XBackendArray, XDataArray, XZarrArrayWrapper

if TYPE_CHECKING:
    from collections.abc import Callable
    from pathlib import Path
    from typing import Literal

    from numpy.typing import NDArray
    from pandas._libs.missing import NAType
    from pandas.core.dtypes.dtypes import BaseMaskedDtype

    from ..._core.views import ViewArgs
    from ...typing import _Index1DNorm

    if TYPE_CHECKING:  # Double nesting so Sphinx can import the parent block
        from xarray.core.extension_array import PandasExtensionArray
        from xarray.core.indexing import ExplicitIndexer


class ZarrOrHDF5Wrapper[K: h5py.Dataset | H5AsTypeView | zarr.Array](XZarrArrayWrapper):
    def __init__(self, array: K) -> None:
        # AstypeView from h5py .astype() lacks chunks attribute, and zarr arrays
        # with rectilinear chunk grids raise NotImplementedError on .chunks.
        try:
            self.chunks = getattr(array, "chunks", None)
        except NotImplementedError:
            self.chunks = None
        if isinstance(array, zarr.Array):
            super().__init__(array)
            return
        self._array = array
        self.shape = self._array.shape
        self.dtype = self._array.dtype

    def __getitem__(self, key: ExplicitIndexer):
        from xarray.core.indexing import IndexingSupport, explicit_indexing_adapter

        if isinstance(self._array, zarr.Array):
            return super().__getitem__(key)
        res = explicit_indexing_adapter(
            key, self.shape, IndexingSupport.OUTER_1VECTOR, self._getitem
        )
        return res

    def _getitem(self, key: tuple[int | np.integer | slice | np.ndarray]):
        if not isinstance(key, tuple):
            msg = f"`xr.core.indexing.explicit_indexing_adapter` should have produced a tuple, got {type(key)} instead"
            raise ValueError(msg)
        if (n_key_dims := len(key)) != 1:
            msg = f"Backed arrays currently only supported in 1d, got {n_key_dims} dims"
            raise ValueError(msg)
        idx = key[0]
        # See https://github.com/h5py/h5py/issues/293 for why we need to convert.
        # See https://github.com/pydata/xarray/blob/fa03b5b4ae95a366f6de5b60f5cc4eb801cd51ec/xarray/core/indexing.py#L1259-L1263
        # for why we can expect sorted/deduped indexers (which are needed for hdf5).
        if (
            isinstance(idx, np.ndarray)
            and np.issubdtype(idx.dtype, np.integer)
            and isinstance(self._array, h5py.Dataset | H5AsTypeView)
        ):
            key_mask = np.zeros(self._array.shape).astype("bool")
            key_mask[idx] = True
            return self._array[key_mask]
        return self._array[idx]  # ty: ignore[invalid-argument-type]  # ty can’t resolve `__getitem__` on the constrained `K`


class CategoricalArray[K: (h5py.Dataset, zarr.Array)](XBackendArray):
    """
    A wrapper class meant to enable working with lazy categorical data.
    We do not guarantee the stability of this API beyond that guaranteed
    by :class:`xarray.backends.BackendArray`.
    """

    _codes: ZarrOrHDF5Wrapper[K]
    _categories: K
    shape: tuple[int, ...]
    base_path_or_zarr_group: Path | zarr.Group
    elem_name: str

    def __init__(
        self,
        codes: K,
        categories: K,
        base_path_or_zarr_group: Path | zarr.Group,
        elem_name: str,
        *args,
        ordered: bool,
        **kwargs,
    ):
        self._categories = categories
        self._ordered = ordered
        self._codes = ZarrOrHDF5Wrapper(codes)
        self.shape = self._codes.shape
        self.base_path_or_zarr_group = base_path_or_zarr_group
        self.file_format = "zarr" if isinstance(codes, zarr.Array) else "h5"
        self.elem_name = elem_name

    @cached_property
    def categories(self) -> np.ndarray:
        if isinstance(self._categories, zarr.Array):
            return np.asarray(self._categories[...])
        from anndata.io import read_elem

        return np.asarray(read_elem(self._categories))

    def __getitem__(self, key: ExplicitIndexer) -> PandasExtensionArray:
        from xarray.core.extension_array import PandasExtensionArray

        codes = self._codes[key]
        categorical_array = pd.Categorical.from_codes(codes=codes, dtype=self.dtype)
        if settings.remove_unused_categories:
            categorical_array = categorical_array.remove_unused_categories()
        return PandasExtensionArray(categorical_array)

    @cached_property
    def dtype(self):
        return pd.CategoricalDtype(categories=self.categories, ordered=self._ordered)


class MaskedArray[K: (h5py.Dataset | H5AsTypeView, zarr.Array)](XBackendArray):
    """
    A wrapper class meant to enable working with lazy masked data.
    We do not guarantee the stability of this API beyond that guaranteed
    by :class:`xarray.backends.BackendArray`.
    """

    _mask: ZarrOrHDF5Wrapper[K]
    _values: ZarrOrHDF5Wrapper[K]
    _dtype_str: Literal["nullable-integer", "nullable-boolean", "nullable-string-array"]
    shape: tuple[int, ...]
    base_path_or_zarr_group: Path | zarr.Group
    elem_name: str

    def __init__(
        self,
        values: K,
        dtype_str: Literal[
            "nullable-integer", "nullable-boolean", "nullable-string-array"
        ],
        mask: K,
        base_path_or_zarr_group: Path | zarr.Group,
        elem_name: str,
    ):
        self._mask = ZarrOrHDF5Wrapper(mask)
        self._values = ZarrOrHDF5Wrapper(values)
        self._dtype_str = dtype_str
        self.shape = self._values.shape
        self.base_path_or_zarr_group = base_path_or_zarr_group
        self.file_format = "zarr" if isinstance(mask, zarr.Array) else "h5"
        self.elem_name = elem_name

    def __getitem__(
        self, key: ExplicitIndexer
    ) -> PandasExtensionArray | NDArray[np.str_]:
        values = self._values[key]
        mask = self._mask[key]

        if isinstance(self.dtype, np.dtypes.StringDType):
            # https://github.com/pydata/xarray/issues/10419
            values = values.astype(self.dtype)
            values[mask] = pd.NA
            return values

        from xarray.core.extension_array import PandasExtensionArray

        # pandas-stubs only types the base class’ argument-less constructor
        cls: Callable[..., pd.api.extensions.ExtensionArray] = (
            self.dtype.construct_array_type()
        )
        return PandasExtensionArray(cls(values, mask))  # ty: ignore[too-many-positional-arguments]

    @cached_property
    def dtype(self) -> BaseMaskedDtype | np.dtypes.StringDType[NAType]:
        if self._dtype_str == "nullable-string-array":
            # https://github.com/pydata/xarray/issues/10419
            return np.dtypes.StringDType(na_object=pd.NA)
        try:
            return pandas_nullable_dtype(self._values.dtype)
        except NotImplementedError:
            msg = f"Invalid dtype_str {self._dtype_str}"
            raise RuntimeError(msg) from None


@_subset_dispatch.register(XDataArray)
def _subset_masked(
    a: XDataArray, subset_idx: tuple[_Index1DNorm] | tuple[_Index1DNorm, _Index1DNorm]
):
    return a[subset_idx]


@_as_view_dispatch.register(XDataArray)
def _view_pd_boolean_array(a: XDataArray, view_args: ViewArgs) -> XDataArray:
    return a


@get_chunksize.register(MaskedArray)
def _(a: MaskedArray):
    return get_chunksize(a._values)


@get_chunksize.register(CategoricalArray)
def _(a: CategoricalArray):
    return get_chunksize(a._codes)

from __future__ import annotations

from codecs import decode
from contextlib import nullcontext
from enum import Enum, auto
from functools import partial, singledispatch
from importlib import import_module
from importlib.metadata import version
from importlib.util import find_spec
from typing import TYPE_CHECKING, Protocol, cast, overload

import h5py
import numpy as np
import pandas as pd
import scipy.sparse as sps
from legacy_api_wrap import legacy_api  # noqa: TID251
from packaging.version import Version

from anndata.types import SupportsArrayApi, SupportsArrayApiBase

from .._warnings import warn

if TYPE_CHECKING:
    import asyncio
    from collections.abc import Mapping
    from contextlib import AbstractContextManager
    from typing import Any, Self, TypeAlias, TypeGuard, TypeIs

    import zarr
    from numpy.typing import NDArray

    from .._core.anndata import AnnData
    from ..typing import AlignedArray, InMemoryArray

    type SparseArray[ST: np.number | np.bool] = (
        sps.bsr_array[ST]
        | sps.coo_array[ST]
        | sps.csc_array[ST]
        | sps.csr_array[ST]
        | sps.dia_array[ST]
        | sps.dok_array[ST]
        | sps.lil_array[ST]
    )
    type SparseMatrix[ST: np.number | np.bool] = (
        sps.bsr_matrix[ST]
        | sps.coo_matrix[ST]
        | sps.csc_matrix[ST]
        | sps.csr_matrix[ST]
        | sps.dia_matrix[ST]
        | sps.dok_matrix[ST]
        | sps.lil_matrix[ST]
    )


#############################
# scipy sparse array comapt #
#############################


# runtime unions: used with `isinstance` and `singledispatch`, so no `type` statement
CSMatrix: TypeAlias = sps.csr_matrix | sps.csc_matrix  # noqa: UP040
CSArray: TypeAlias = sps.csr_array | sps.csc_array  # noqa: UP040


class IndexManager:
    """Manages index arrays across multiple devices for efficient subsetting.

    This class stores index arrays (for subsetting AnnData views) on different
    devices and can produce the appropriate index array when subsetting arrays
    that live on those devices. For numpy/pandas/sparse operations, use
    ``np.asarray(index_manager)`` or let the ``__array__`` method be invoked.
    """

    _manager: dict[tuple[int, int], SupportsArrayApi]

    def __init__(self, *, device: tuple[int, int], arr: SupportsArrayApi) -> None:
        self._manager = {device: arr}

    @classmethod
    def from_array(cls, arr: SupportsArrayApi) -> Self:
        """Create an IndexManager from an array-api compatible array."""
        return cls(device=arr.__dlpack_device__(), arr=arr)

    def __array__(
        self,
        dtype: np.dtype | None = None,
        copy: bool | None = None,  # noqa: FBT001
    ) -> np.ndarray:
        """Return numpy array for compatibility with numpy/pandas/sparse operations."""
        if (1, 0) not in self._manager:
            # (1, 0) is the default python interpreter key from __dlpack_device__ i.e., where numpy arrays live.
            # As of 2023 dlpack, it must be possible for a library to export to this, see: https://data-apis.org/array-api/latest/API_specification/generated/array_api.array.__dlpack__.html#array_api.array.__dlpack__
            # However, https://github.com/numpy/numpy/issues/20742 means we can't roundtrip jax arrays using dlpack so better to just let numpy do its thing in asarray.
            self.add_array(np.asarray(self.get_default()))
        res = np.from_dlpack(self._manager[(1, 0)])
        return res.copy() if copy else res

    def get_default(self) -> SupportsArrayApi:
        """Returns the first key added i.e., a no-copy index, useful for getting an array-api compatible index on some device."""
        return self._manager[next(iter(self._manager))]

    def add_array(self, arr: SupportsArrayApi) -> None:
        """Add an index array for a specific device."""
        self._manager[arr.__dlpack_device__()] = arr

    def get_for_array(self, arr: SupportsArrayApi) -> SupportsArrayApi:
        """Get an index array on the same device as the input array.

        If an index doesn't exist for the array's device, it will be
        created by transferring from an existing device if possible. If an index
        exists but has a different array-api implementation, it will
        be converted to match the input array's array-api if possible.
        Otherwise, the input is cached and returned.
        """
        device = arr.__dlpack_device__()
        xp = arr.__array_namespace__()
        src_arr = self._manager[next(iter(self._manager))]

        if device in self._manager:
            existing = self._manager[device]
            existing_xp = existing.__array_namespace__()
            if existing_xp is xp:
                return existing
            try:
                return xp.from_dlpack(existing)  # type: ignore[return-value]  # https://github.com/data-apis/array-api-compat/issues/485
            except BufferError:
                # Some old Array API implementations don’t support DLPack 1.0 (e.g. DLPACK_FLAG_BITMASK_READ_ONLY)
                # E.g. https://github.com/jax-ml/jax/issues/40789
                # See “Notes” at the end of https://data-apis.org/array-api/latest/API_specification/generated/array_api.array.__dlpack__.html
                return xp.asarray(existing)  # type: ignore[arg-type, return-value]  # https://github.com/data-apis/array-api-compat/issues/485
        self.add_array(xp.from_dlpack(src_arr, copy=True))  # type: ignore[arg-type]  # https://github.com/data-apis/array-api-compat/issues/485
        return self._manager[device]


class Empty(Enum):
    TOKEN = auto()


# h5py recommends using .astype("T") over .asstr() when using numpy ≥2
if TYPE_CHECKING:
    from h5py._hl.dataset import AsTypeView as H5AsTypeView
else:
    try:
        try:
            from h5py._hl.dataset import AsTypeView as H5AsTypeView
        except ImportError:
            # h5py 3.11 uses AstypeWrapper (lowercase 't')
            from h5py._hl.dataset import AstypeWrapper as H5AsTypeView
    except ImportError:  # pragma: no cover
        warn("AsTypeView changed import location", DeprecationWarning)
        H5AsTypeView = type(
            h5py.File.in_memory().create_dataset("x", shape=(), dtype="S1").astype("U1")
        )


#############################
# Optional deps
#############################


if find_spec("awkward") or TYPE_CHECKING:
    import awkward  # noqa: F401
    from awkward import Array as AwkArray
else:

    class AwkArray:
        @staticmethod
        def __repr__() -> str:
            return "mock awkward.highlevel.Array"


if find_spec("zappy") or TYPE_CHECKING:
    from zappy.base import ZappyArray
else:

    class ZappyArray:
        @staticmethod
        def __repr__() -> str:
            return "mock zappy.base.ZappyArray"


if TYPE_CHECKING or find_spec("dask"):
    from dask.array import Array as DaskArray
else:
    DaskArray = type("Array", (), dict(__module__="dask.array"))


if TYPE_CHECKING or find_spec("xarray"):
    import xarray
    from xarray import DataArray as XDataArray
    from xarray import Dataset as XDataset
    from xarray import Variable as XVariable
    from xarray.backends import BackendArray as XBackendArray
    from xarray.backends.zarr import ZarrArrayWrapper as XZarrArrayWrapper
else:
    xarray = None
    XDataArray = type("DataArray", (), dict(__module__="xarray"))
    XDataset = type("Dataset", (), dict(__module__="xarray"))
    XVariable = type("Variable", (), dict(__module__="xarray"))
    XBackendArray = type("BackendArray", (), dict(__module__="xarray.backends"))
    XZarrArrayWrapper = type(
        "ZarrArrayWrapper", (), dict(__module__="xarray.backends.zarr")
    )


def zarr_async_node(
    elem: zarr.Group | zarr.Array,
) -> zarr.AsyncGroup | zarr.AsyncArray:
    """The async object behind a sync zarr node.

    zarr has no public accessor for a group, and `Array.async_array` only from 3.1.4.
    """
    import zarr

    if isinstance(elem, zarr.Group):
        return elem._async_group
    return elem.async_array if hasattr(elem, "async_array") else elem._async_array


def zarr_loop() -> asyncio.AbstractEventLoop:
    """The event loop of zarr’s synchronous API, which zarr keeps private."""
    from zarr.core.sync import _get_loop

    return _get_loop()


# https://github.com/scverse/anndata/issues/1749
def is_cupy_importable() -> bool:
    try:
        import cupy  # noqa: F401
    except ImportError:
        return False
    return True


if is_cupy_importable() or TYPE_CHECKING:
    from cupy import ndarray as CupyArray
    from cupyx.scipy.sparse import coo_matrix as CupyCOOMatrix
    from cupyx.scipy.sparse import csc_matrix as CupyCSCMatrix
    from cupyx.scipy.sparse import csr_matrix as CupyCSRMatrix
    from cupyx.scipy.sparse import spmatrix as CupySparseMatrix

    try:
        import dask.array as da
    except ImportError:
        pass
    else:
        da.register_chunk_type(CupyCSRMatrix)
        da.register_chunk_type(CupyCSCMatrix)
else:
    CupyArray = type("ndarray", (), dict(__module__="cupy"))
    CupyCOOMatrix = type("coo_matrix", (), dict(__module__="cupyx.scipy.sparse"))
    CupyCSCMatrix = type("csc_matrix", (), dict(__module__="cupyx.scipy.sparse"))
    CupyCSRMatrix = type("csr_matrix", (), dict(__module__="cupyx.scipy.sparse"))
    CupySparseMatrix = type("spmatrix", (), dict(__module__="cupyx.scipy.sparse"))


# no `type` keyword so `isinstance` checking works
CupyCSMatrix: TypeAlias = CupyCSCMatrix | CupyCSRMatrix  # noqa: UP040

old_positionals = partial(legacy_api, category=FutureWarning)


#############################
# IO helpers
#############################


def _optional_pandas_array_type(
    module: str, name: str
) -> type[pd.api.extensions.ExtensionArray] | None:
    """Look up an array class that only exists in some pandas versions."""
    return getattr(import_module(module), name, None)


PANDAS_STRING_ARRAY_TYPES: list[type[pd.api.extensions.ExtensionArray]] = [
    typ
    for typ in (
        pd.arrays.StringArray,
        pd.arrays.ArrowStringArray,
        # these are removed in favor of the above classes: https://github.com/pandas-dev/pandas/pull/62149
        _optional_pandas_array_type(
            "pandas.core.arrays.string_", "StringArrayNumpySemantics"
        ),
        _optional_pandas_array_type(
            "pandas.core.arrays.string_arrow", "ArrowStringArrayNumpySemantics"
        ),
    )
    if typ is not None
]


class SparseFrameAccessor(Protocol):
    """The part of :attr:`pandas.DataFrame.sparse` we use, which pandas-stubs declares as an untyped `...`."""

    def to_coo(self) -> sps.coo_matrix: ...


def pandas_sparse(df: pd.DataFrame) -> SparseFrameAccessor:
    """Access :attr:`pandas.DataFrame.sparse` with type information."""
    return cast("SparseFrameAccessor", df.sparse)


PANDAS_3 = Version(version("pandas")) >= Version("3rc0")


@overload
def pandas_as_str(a: pd.Index[Any]) -> pd.Index[str]: ...
@overload
def pandas_as_str(a: pd.Series[Any]) -> pd.Series[str]: ...


def pandas_as_str(a: pd.Index | pd.Series) -> pd.Index[str] | pd.Series[str]:
    """Convert to fitting dtype, maintaining NA semantics if possible.

    This is `"str"` when `pd.options.future.infer_string` is `True` (e.g. in Pandas 3+), and `"object"` otherwise.
    """
    if a.array.dtype == "string":  # any `pd.StringDtype`
        return a

    dtype = pd.StringDtype(na_value=a.array.dtype.na_value)
    a = a.astype(dtype)
    return a if PANDAS_3 or pd.options.future.infer_string else a.astype(object)


def pandas_no_chained_assignment_warning() -> AbstractContextManager[object]:
    """Silence `SettingWithCopyWarning` in pandas < 3.

    pandas 3 removed that warning, and pandas 3.1 deprecates the option.
    """
    if PANDAS_3:
        return nullcontext()
    return pd.option_context("mode.chained_assignment", None)


@singledispatch
def _read_attr_dispatch[V, T](
    attrs: Mapping[str, V], name: str, default: T | Empty = Empty.TOKEN
) -> V | T:
    if default is Empty.TOKEN:
        return attrs[name]
    else:
        return attrs.get(name, default)


@_read_attr_dispatch.register(h5py.AttributeManager)
def _read_attr_hdf5[T](
    attrs: h5py.AttributeManager, name: str, default: T | Empty = Empty.TOKEN
) -> str | list[str] | T:
    """
    Read an HDF5 attribute and perform all necessary conversions.

    At the moment, this only implements conversions for string attributes, other types
    are passed through. String conversion is needed compatibility with other languages.
    For example Julia's HDF5.jl writes string attributes as fixed-size strings, which
    are read as bytes by h5py.
    """
    if name not in attrs and default is not Empty.TOKEN:
        return default
    attr = attrs[name]
    attr_id = attrs.get_id(name)
    dtype = h5py.check_string_dtype(attr_id.dtype)
    if dtype is None or dtype.length is None:  # variable-length string, no problem
        return attr
    elif len(attr_id.shape) == 0:  # Python bytestring
        return attr.decode("utf-8")
    else:  # NumPy array
        return [decode(s, "utf-8") for s in attr]


# `singledispatch` can’t carry the overloads, so they live on this thin wrapper
@overload
def _read_attr[V](
    attrs: Mapping[str, V], name: str, default: Empty = Empty.TOKEN
) -> V: ...
@overload
def _read_attr[V, T](attrs: Mapping[str, V], name: str, default: T) -> V | T: ...
def _read_attr[V, T](
    attrs: Mapping[str, V], name: str, default: T | Empty = Empty.TOKEN
) -> V | T:
    return _read_attr_dispatch(attrs, name, default)


def _dtype_fields(
    dtype: np.dtype,
) -> Mapping[str, tuple[np.dtype, int] | tuple[np.dtype, int, Any]]:
    """The fields of a structured `dtype`."""
    if (fields := dtype.fields) is None:
        msg = f"Expected a structured dtype, got {dtype}"
        raise ValueError(msg)
    return fields


def _from_fixed_length_strings(value: NDArray[np.void]) -> NDArray[np.void]:
    """\
    Convert from fixed length strings to unicode.

    For backwards compatibility with older h5ad and zarr files.
    """
    new_dtype = []
    for dt in value.dtype.descr:
        dt_list = list(dt)
        dt_type = dt[1]
        # could probably match better
        is_annotated = isinstance(dt_type, tuple)
        if is_annotated:
            dt_type = dt_type[0]
        # Fixing issue introduced with h5py v2.10.0, see:
        # https://github.com/h5py/h5py/issues/1307
        if issubclass(np.dtype(dt_type).type, np.bytes_):
            dt_list[1] = f"U{int(dt_type[2:])}"
        elif is_annotated or np.issubdtype(np.dtype(dt_type), np.str_):
            dt_list[1] = "O"  # Assumption that it’s a vlen str
        new_dtype.append(tuple(dt_list))
    return value.astype(new_dtype)


def _decode_structured_array(
    arr: np.ndarray, *, dtype: np.dtype | None = None, copy: bool = False
) -> np.ndarray:
    """
    h5py 3.0 now reads all strings as bytes. There is a helper method which can convert these to strings,
    but there isn't anything for fields of structured dtypes.

    Params
    ------
    arr
        An array with structured dtype
    dtype
        dtype of the array. This is checked for h5py string data types.
        Passing this is allowed for cases where array may have been processed by another function before hand.
    """
    if copy:
        arr = arr.copy()
    if dtype is None:
        dtype = arr.dtype
    # codecs.decode is 2x slower than this lambda, go figure
    decode = np.frompyfunc(lambda x: x.decode("utf-8"), 1, 1)
    # fields with a title are 3-tuples, the rest are 2-tuples
    for k, (dt, *_) in _dtype_fields(dtype).items():
        check = h5py.check_string_dtype(dt)
        if check is not None and check.encoding == "utf-8":
            decode(arr[k], out=arr[k])
    return arr


def _to_fixed_length_strings(value: np.ndarray) -> np.ndarray:
    """\
    Convert variable length strings to fixed length.

    Formerly a workaround for
    https://github.com/zarr-developers/zarr-python/pull/422,
    resolved in https://github.com/zarr-developers/zarr-python/pull/813.

    But if we didn't do this conversion, we would have to use a special codec in v2
    for objects and v3 doesn't support objects at all.  So we leave this function as-is.
    """
    new_dtype: list[tuple[str, np.dtype | tuple[str, int]]] = []
    for dt_name, (dt_type, dt_offset, *_) in _dtype_fields(value.dtype).items():
        if dt_type.kind == "O":
            #  Assuming the objects are str
            size = max(len(x.encode()) for x in value.getfield("O", dt_offset))
            new_dtype.append((dt_name, ("U", size)))
        else:
            new_dtype.append((dt_name, dt_type))
    return value.astype(new_dtype)


# TODO: This is a workaround for https://github.com/scverse/anndata/issues/874
# See https://github.com/h5py/h5py/pull/2311#issuecomment-1734102238 for why this is done this way.
@overload
def _require_group_write_dataframe(
    f: zarr.Group, name: str, df: pd.DataFrame
) -> zarr.Group: ...
@overload
def _require_group_write_dataframe(
    f: h5py.Group, name: str, df: pd.DataFrame
) -> h5py.Group: ...
def _require_group_write_dataframe(
    f: zarr.Group | h5py.Group, name: str, df: pd.DataFrame
) -> zarr.Group | h5py.Group:
    if len(df.columns) > 5_000 and isinstance(f, h5py.Group):
        # actually 64kb is the limit, but this should be a conservative estimate
        return f.create_group(name, track_order=True)
    return f.require_group(name)


#############################
# Dealing with uns
#############################


def _clean_uns(adata: AnnData) -> None:
    """
    Compat function for when categorical keys were stored in uns.
    This used to be buggy because when storing categorical columns in obs and var with
    the same column name, only one `<colname>_categories` is retained.

    Still needed for scanpy<1.13.1’s pre-0.7 `pbmc3k_processed` dataset.
    """
    k_to_delete = set()
    for cats_name, cats in adata.uns.items():
        if not cats_name.endswith("_categories"):
            continue
        name = cats_name.replace("_categories", "")
        # fix categories with a single category
        if isinstance(cats, str | int):
            cats = [cats]
        for ann in [adata.obs, adata.var]:
            if name not in ann:
                continue
            codes = ann[name].to_numpy()
            # hack to maybe find the axis the categories were for
            if not np.all(codes < len(cats)):
                continue
            ann[name] = pd.Categorical.from_codes(codes, cats)
            k_to_delete.add(cats_name)
    for cats_name in k_to_delete:
        del adata.uns[cats_name]


def _move_adj_mtx(d: dict[str, Any]) -> None:  # any: old compat API
    """Read-time fix for moving adjacency matrices from uns to obsp."""
    n = d.get("uns", {}).get("neighbors", {})
    obsp = d.setdefault("obsp", {})

    for k in ("distances", "connectivities"):
        if (
            (k in n)
            and isinstance(n[k], sps.spmatrix | np.ndarray)
            and len(n[k].shape) == 2
        ):
            msg = (
                f"Moving element from .uns['neighbors'][{k!r}] to .obsp[{k!r}].\n\n"
                "This is where adjacency matrices should go now."
            )
            warn(msg, FutureWarning)
            obsp[k] = n.pop(k)


def _transpose_by_block(dask_array: DaskArray) -> DaskArray:
    import dask.array as da

    b = dask_array.blocks
    b_raveled = b.ravel()
    block_layout = np.zeros(b.shape, dtype=object)

    for i in range(block_layout.size):
        block_layout.flat[i] = b_raveled[i].map_blocks(
            lambda x: x.T, chunks=b_raveled[i].chunks[::-1]
        )

    return da.block(block_layout.T.tolist())


def _safe_transpose(x: AlignedArray) -> InMemoryArray | XDataArray:
    """Safely transpose x

    This is a workaround for: https://github.com/scipy/scipy/issues/19161
    """
    from ..typing import _is_in_memory

    sparse_types = sps.spmatrix | sps.sparray | CupySparseMatrix
    if isinstance(x, DaskArray) and isinstance(x._meta, sparse_types):
        return _transpose_by_block(x)
    if _is_in_memory(x) or isinstance(x, XDataArray):
        return x.T
    msg = f"Cannot transpose {type(x).__name__}, load it into memory first."
    raise TypeError(msg)


def has_xp_base(x: object) -> TypeGuard[SupportsArrayApiBase]:
    return isinstance(x, SupportsArrayApiBase)


def has_xp(x: object) -> TypeGuard[SupportsArrayApi]:
    return isinstance(x, SupportsArrayApi)


def known_dim(n: int | None) -> int:
    """Narrow an array API dimension size, which is `None` if unknown (e.g. for lazy arrays)."""
    if n is None:
        msg = "Array has a dimension of unknown size, compute it first."
        raise ValueError(msg)
    return n


def is_scipy_sparse(obj: object) -> TypeIs[SparseArray[Any] | SparseMatrix[Any]]:
    # https://github.com/scipy/scipy/issues/22432#issuecomment-5205755178
    return isinstance(obj, sps.sparray | sps.spmatrix)

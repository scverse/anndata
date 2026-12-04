from __future__ import annotations

from contextlib import contextmanager
from functools import partial, singledispatch
from pathlib import Path
from typing import TYPE_CHECKING, overload

import h5py
import numpy as np
import pandas as pd
import zarr
from zarr.registry import get_ndbuffer_class

import anndata as ad
from anndata import compat
from anndata._core.file_backing import filename, get_elem_name
from anndata._core.sparse_dataset import BackedSparseMatrix, get_np_module, is_gpu
from anndata._core.xarray import Dataset2D, requires_xarray
from anndata.abc import CSCDataset, CSRDataset
from anndata.compat import DaskArray, XDataset, XVariable, pandas_as_str

from .registry import _LAZY_REGISTRY, IOSpec, read_elem

if TYPE_CHECKING:
    from collections.abc import Generator, Mapping, Sequence
    from typing import Literal

    from anndata.experimental.backed._lazy_arrays import CategoricalArray, MaskedArray

    from ...compat import CSArray, CSMatrix
    from .registry import LazyDataStructures, LazyReader

    BlockInfo = Mapping[
        None,
        dict[str, Sequence[tuple[int, int]]],
    ]


@overload
@contextmanager
def maybe_open_h5(
    path_or_other: Path, elem_name: str
) -> Generator[h5py.File, None, None]: ...
@overload
@contextmanager
def maybe_open_h5[D](path_or_other: D, elem_name: str) -> Generator[D, None, None]: ...
@contextmanager
def maybe_open_h5[D](
    path_or_other: h5py.File | D, elem_name: str
) -> Generator[h5py.File | D, None, None]:
    if not isinstance(path_or_other, Path):
        yield path_or_other
        return
    file = h5py.File(path_or_other, "r")
    try:
        yield file[elem_name]
    finally:
        file.close()


_DEFAULT_STRIDE = 1000


def _gpu_meta() -> bool:
    return is_gpu() and compat.is_cupy_importable() and get_np_module().is_available()


def compute_chunk_layout_for_axis_size(
    chunk_axis_size: int, full_axis_size: int
) -> tuple[int, ...]:
    # A zero-length axis must be expressed as a single zero-length chunk:
    # dask rejects empty chunk tuples ("Empty tuples are not allowed in
    # chunks"), and ``np.divmod(0, 0)`` would otherwise divide by zero.
    if full_axis_size == 0:
        return (0,)
    n_strides, rest = np.divmod(full_axis_size, chunk_axis_size)
    chunk = (chunk_axis_size,) * n_strides
    if rest > 0:
        chunk += (rest,)
    return chunk


def make_dask_chunk(
    path_or_sparse_dataset: Path | object,
    elem_name: str,
    block_info: BlockInfo | None = None,
) -> CSMatrix | CSArray:
    if block_info is None:
        msg = "Block info is required"
        raise ValueError(msg)
    # We need to open the file in each task since `dask` cannot share h5py objects when using `dask.distributed`
    # https://github.com/scverse/anndata/issues/1105
    with maybe_open_h5(path_or_sparse_dataset, elem_name) as f:
        # See https://github.com/scverse/anndata/pull/2005 for why
        # should_cache_indptr is False.
        # The prupose of caching the indptr was when the dataset is reused
        # which is in general the case but is not here.  Hence
        # caching it on every access to the dataset here is quite costly.
        mtx = (
            ad.io.sparse_dataset(f, should_cache_indptr=False)
            if isinstance(f, h5py.Group)
            else f
        )
        idx = tuple(
            slice(start, stop) for start, stop in block_info[None]["array-location"]
        )
        chunk = mtx[idx]
    return chunk


@singledispatch
def get_chunksize(obj) -> tuple[int, ...]:
    if hasattr(obj, "chunks"):
        return obj.chunks
    msg = "object of type {type(obj)} has no recognized chunks"
    raise ValueError(msg)


@_LAZY_REGISTRY.register_read(h5py.Group, IOSpec("csc_matrix", "0.1.0"))
@_LAZY_REGISTRY.register_read(h5py.Group, IOSpec("csr_matrix", "0.1.0"))
@_LAZY_REGISTRY.register_read(zarr.Group, IOSpec("csc_matrix", "0.1.0"))
@_LAZY_REGISTRY.register_read(zarr.Group, IOSpec("csr_matrix", "0.1.0"))
def read_sparse_as_dask(
    elem: h5py.Group | zarr.Group,
    *,
    _reader: LazyReader,
    chunks: tuple[int, ...] | None = None,  # only tuple[int, int] is supported here
) -> DaskArray:
    import dask.array as da

    path_or_sparse_dataset = (
        Path(filename(elem))
        if isinstance(elem, h5py.Group)
        else ad.io.sparse_dataset(elem, should_cache_indptr=False)
    )
    elem_name = get_elem_name(elem)
    shape: tuple[int, int] = tuple(elem.attrs["shape"])
    if isinstance(path_or_sparse_dataset, CSRDataset | CSCDataset):
        dtype = path_or_sparse_dataset.dtype
    else:
        dtype = elem["data"].dtype
    is_csc: bool = elem.attrs["encoding-type"] == "csc_matrix"

    stride: int = _DEFAULT_STRIDE
    major_dim, minor_dim = (1, 0) if is_csc else (0, 1)
    if chunks is not None:
        if len(chunks) != 2:
            msg = "`chunks` must be a tuple of two integers"
            raise ValueError(msg)
        if chunks[minor_dim] not in {shape[minor_dim], -1, None}:
            msg = (
                "Only the major axis can be chunked. "
                f"Try setting chunks to {((-1, _DEFAULT_STRIDE) if is_csc else (_DEFAULT_STRIDE, -1))}"
            )
            raise ValueError(msg)
        stride = (
            chunks[major_dim]
            if chunks[major_dim] not in {None, -1}
            else shape[major_dim]
        )

    shape_minor, shape_major = shape if is_csc else shape[::-1]
    chunks_major = compute_chunk_layout_for_axis_size(stride, shape_major)
    chunks_minor = (shape_minor,)
    chunk_layout = (
        (chunks_minor, chunks_major) if is_csc else (chunks_major, chunks_minor)
    )
    memory_format = BackedSparseMatrix.memory_class(csr=not is_csc, gpu=_gpu_meta())
    make_chunk = partial(make_dask_chunk, path_or_sparse_dataset, elem_name)
    da_mtx = da.map_blocks(
        make_chunk,
        dtype=dtype,
        chunks=chunk_layout,
        meta=memory_format((0, 0), dtype=dtype),
    )
    return da_mtx


def resolve_chunks(
    elem: h5py.Dataset | zarr.Array,
    chunks_arg: tuple[int, ...] | None,
    shape: tuple[int, ...],
) -> tuple[int, ...]:
    shape = tuple(elem.shape)
    if chunks_arg is not None:
        # None and -1 on a given axis indicate that one should use the shape
        # in `dask`'s semantics.
        return tuple(
            c if c not in {None, -1} else s
            for c, s in zip(chunks_arg, shape, strict=True)
        )
    elif elem.chunks is None:  # h5 unchunked
        return tuple(min(_DEFAULT_STRIDE, s) for s in shape)
    return elem.chunks


# TODO: `map_blocks` of a string array in h5py is so insanely slow on benchmarking that in the case someone has
# a pure string annotation (not categoricals! or nullables strings!), it's probably better to pay the memory penalty.
# In the long run, it might be good to figure out what exactly is going on here but for now, this will do.
@_LAZY_REGISTRY.register_read(h5py.Dataset, IOSpec("string-array", "0.2.0"))
def read_h5_string_array(
    elem: h5py.Dataset, *, _reader: LazyReader, chunks: tuple[int, ...] | None = None
) -> DaskArray:
    import dask.array as da

    chunks = resolve_chunks(elem, chunks, tuple(elem.shape))
    return da.from_array(read_elem(elem), chunks=chunks)


@_LAZY_REGISTRY.register_read(h5py.Dataset, IOSpec("array", "0.2.0"))
def read_h5_array(
    elem: h5py.Dataset, *, _reader: LazyReader, chunks: tuple[int, ...] | None = None
) -> DaskArray:
    import dask.array as da

    path = Path(elem.file.filename)
    elem_name: str = elem.name
    shape = tuple(elem.shape)
    dtype = elem.dtype
    chunks = resolve_chunks(elem, chunks, shape)

    chunk_layout = tuple(
        compute_chunk_layout_for_axis_size(chunks[i], shape[i])
        for i in range(len(shape))
    )

    make_chunk = partial(make_dask_chunk, path, elem_name)
    return da.map_blocks(
        make_chunk, dtype=dtype, chunks=chunk_layout, meta=np.array([])
    )


@_LAZY_REGISTRY.register_read(zarr.Array, IOSpec("string-array", "0.2.0"))
@_LAZY_REGISTRY.register_read(zarr.Array, IOSpec("array", "0.2.0"))
def read_zarr_array(
    elem: zarr.Array, *, _reader: LazyReader, chunks: tuple[int, ...] | None = None
) -> DaskArray:
    import dask.array as da

    if chunks is None:
        if hasattr(elem, "shards") and (elem.shards is not None):
            chunks = elem.shards
        else:
            chunks = elem.chunks

    if not is_gpu() or _gpu_meta():
        meta = get_ndbuffer_class().empty((0,) * elem.ndim, elem.dtype)
        return da.from_array(elem, chunks=chunks, meta=meta.as_ndarray_like())
    return da.from_zarr(elem, chunks=chunks)


def _gen_xarray_dict_iterator_from_elems(
    elem_dict: dict[str, LazyDataStructures],
    dim_name: str,
    index: np.typing.NDArray,
) -> Generator[tuple[str, XVariable], None, None]:
    from anndata.experimental.backed._lazy_arrays import CategoricalArray, MaskedArray

    from ...compat import xarray as xr

    for k, v in elem_dict.items():
        if isinstance(v, DaskArray) and k != dim_name:
            variable = xr.Variable([dim_name], data=v)
        elif isinstance(v, CategoricalArray | MaskedArray) and k != dim_name:
            variable = xr.Variable(
                [dim_name],
                data=xr.core.indexing.LazilyIndexedArray(v),
                attrs={
                    "base_path_or_zarr_group": v.base_path_or_zarr_group,
                    "elem_name": v.elem_name,
                    "is_nullable_string": (
                        isinstance(v, MaskedArray)
                        and isinstance(v.dtype, pd.StringDtype | np.dtypes.StringDType)
                    ),
                },
            )
        elif k == dim_name:
            variable = xr.Variable([dim_name], data=index)
        else:
            msg = f"Could not read {k}: {v} from into xarray Dataset2D"
            raise ValueError(msg)
        yield k, variable


DUMMY_RANGE_INDEX_KEY = "_anndata_dummy_range_index"


@_LAZY_REGISTRY.register_read(zarr.Group, IOSpec("dataframe", "0.2.0"))
@_LAZY_REGISTRY.register_read(h5py.Group, IOSpec("dataframe", "0.2.0"))
@requires_xarray
def read_dataframe(
    elem: h5py.Group | zarr.Group,
    *,
    _reader: LazyReader,
    use_range_index: bool = False,
    chunks: tuple[int, ...] | None = None,
) -> Dataset2D:
    # going through dask for reading into memory the index doesn't make sense, hence the ternary.
    elem_dict = {
        k: _reader.read_elem(elem[k], chunks=chunks)
        if (use_range_index and k == elem.attrs["_index"]) or k != elem.attrs["_index"]
        else pd.Index(ad.io.read_elem(elem[k]))
        for k in [*elem.attrs["column-order"], elem.attrs["_index"]]
    }
    if (
        pd.api.types.is_string_dtype(elem_dict[elem.attrs["_index"]])
        and not use_range_index
    ):
        elem_dict[elem.attrs["_index"]] = pandas_as_str(elem_dict[elem.attrs["_index"]])
    # If we use a range index, the coord axis needs to have the special dim name
    # which is used below as well.
    if not use_range_index:
        dim_name = elem.attrs["_index"]
        # no sense in reading this in multiple times since xarray requires an in-memory index
        index = elem_dict[dim_name]
    else:
        dim_name = DUMMY_RANGE_INDEX_KEY
        index = pd.RangeIndex(len(elem_dict[elem.attrs["_index"]])).astype("str")
    elem_xarray_dict = dict(
        _gen_xarray_dict_iterator_from_elems(elem_dict, dim_name, index)
    )
    if use_range_index:
        elem_xarray_dict[DUMMY_RANGE_INDEX_KEY] = XVariable(
            [DUMMY_RANGE_INDEX_KEY],
            data=index,
        )
    ds = Dataset2D(XDataset(elem_xarray_dict))
    ds.is_backed = True
    # We ensure the indexing_key attr always points to the true index
    # so that the roundtrip works even for the `use_range_index` `True` case
    ds.true_index_dim = elem.attrs["_index"]
    return ds


@_LAZY_REGISTRY.register_read(zarr.Group, IOSpec("categorical", "0.2.0"))
@_LAZY_REGISTRY.register_read(h5py.Group, IOSpec("categorical", "0.2.0"))
@requires_xarray
def read_categorical(
    elem: h5py.Group | zarr.Group,
    *,
    _reader: LazyReader,
    chunks: tuple[int, ...] | None = None,
) -> CategoricalArray:
    from anndata.experimental.backed._lazy_arrays import CategoricalArray

    del chunks  # ignored when reading groups

    base_path_or_zarr_group = (
        Path(filename(elem)) if isinstance(elem, h5py.Group) else elem
    )
    elem_name = get_elem_name(elem)
    return CategoricalArray(
        codes=elem["codes"],
        categories=elem["categories"],
        ordered=elem.attrs["ordered"],
        base_path_or_zarr_group=base_path_or_zarr_group,
        elem_name=elem_name,
    )


@requires_xarray
def read_nullable(
    elem: h5py.Group | zarr.Group,
    *,
    encoding_type: Literal[
        "nullable-integer", "nullable-boolean", "nullable-string-array"
    ],
    _reader: LazyReader,
    chunks: tuple[int, ...] | None = None,
) -> MaskedArray:
    from anndata.experimental.backed._lazy_arrays import MaskedArray

    del chunks  # ignored when reading groups

    base_path_or_zarr_group = (
        Path(filename(elem)) if isinstance(elem, h5py.Group) else elem
    )
    elem_name = get_elem_name(elem)
    values = elem["values"]
    # HDF5 stores strings as bytes; use .astype("T") to decode on access
    # h5py recommends .astype("T") over .asstr() when using numpy ≥2
    if encoding_type == "nullable-string-array" and isinstance(elem, h5py.Group):
        values = values.astype("T")
    return MaskedArray(
        values=values,
        mask=elem["mask"],
        dtype_str=encoding_type,
        base_path_or_zarr_group=base_path_or_zarr_group,
        elem_name=elem_name,
    )


for dtype in ["integer", "boolean", "string-array"]:
    for group_type in [zarr.Group, h5py.Group]:
        _LAZY_REGISTRY.register_read(group_type, IOSpec(f"nullable-{dtype}", "0.1.0"))(
            partial(read_nullable, encoding_type=f"nullable-{dtype}")
        )

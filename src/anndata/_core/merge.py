"""
Code for merging/ concatenating AnnData objects.
"""

from __future__ import annotations

import uuid
import warnings
from collections import OrderedDict
from collections.abc import Mapping, MutableSet
from functools import partial, reduce, singledispatch
from itertools import repeat
from operator import and_, or_, sub
from typing import TYPE_CHECKING, Literal, assert_never, cast, get_args

import numpy as np
import pandas as pd
from natsort import natsorted
from scipy import sparse

from anndata._core.file_backing import to_memory
from anndata._types import Join_T
from anndata._warnings import ExperimentalFeatureWarning

from ..compat import (
    AwkArray,
    CSArray,
    CSMatrix,
    CupyArray,
    CupyCSMatrix,
    CupyCSRMatrix,
    CupySparseMatrix,
    DaskArray,
    has_xp_base,
    known_dim,
)
from ..utils import Default, asarray, axis_len, warn, warn_once
from .anndata import AnnData
from .index import _subset, make_slice
from .xarray import Dataset2D

JOIN_OPTIONS = get_args(Join_T.__value__)

if TYPE_CHECKING:
    from collections.abc import (
        Callable,
        Collection,
        Generator,
        Hashable,
        Iterable,
        Sequence,
    )
    from pathlib import Path

    import zarr
    from numpy.typing import NDArray
    from pandas.api.extensions import ExtensionDtype
    from pandas.api.typing.aliases import Scalar

    from ..compat import XDataArray
    from ..types import SupportsArrayApiBase
    from .raw import Raw


###################
# Utilities
###################


# Pretty much just for maintaining order of keys
class OrderedSet(MutableSet):
    def __init__(self, vals=()):
        self.dict = OrderedDict(zip(vals, repeat(None)))

    def __contains__(self, val):
        return val in self.dict

    def __iter__(self):
        return iter(self.dict)

    def __len__(self):
        return len(self.dict)

    def __repr__(self):
        return "OrderedSet: {" + ", ".join(map(str, self)) + "}"

    def copy(self):
        return OrderedSet(self.dict.copy())

    def add(self, val):
        self.dict[val] = None

    def union(self, *vals) -> OrderedSet:
        return reduce(or_, vals, self)

    def discard(self, val):
        if val in self:
            del self.dict[val]

    def difference(self, *vals) -> OrderedSet:
        return reduce(sub, vals, self)


def union_keys(ds: Collection[Iterable[Hashable]]) -> OrderedSet:
    return reduce(or_, ds, OrderedSet())


def intersect_keys(ds: Collection[Iterable[Hashable]]) -> OrderedSet:
    return reduce(and_, map(OrderedSet, ds))


class MissingVal:
    """Represents a missing value."""


def is_missing(v) -> bool:
    return v is MissingVal


def not_missing(v) -> bool:
    return v is not MissingVal


# We need to be able to check for equality of arrays to know which are the same.
# Unfortunately equality of arrays is poorly defined.
# * `np.array_equal` does not work for sparse arrays
# * `np.array_equal(..., equal_nan=True)` does not work for null values at the moment
#   (see https://github.com/numpy/numpy/issues/16377)
# So we have to define it ourselves with these two issues in mind.
# TODO: Hopefully this will stop being an issue in the future and this code can be removed.
@singledispatch
def equal(a, b) -> bool:
    a = asarray(a)
    b = asarray(b)
    if a.ndim == b.ndim == 0:
        return bool(a == b)
    a_na = (
        pd.isna(a) if a.dtype.names is None else np.False_
    )  # pd.isna doesn't work for record arrays
    b_na = pd.isna(b) if b.dtype.names is None else np.False_
    return np.array_equal(a_na, b_na) and np.array_equal(a[~a_na], b[~b_na])


@equal.register(pd.DataFrame)
@equal.register(Dataset2D)
@equal.register(pd.Series)
def equal_dataframe(a, b) -> bool:
    return a.equals(b)


@equal.register(DaskArray)
def equal_dask_array(a, b) -> bool:
    import dask.array as da
    from dask.base import tokenize

    if a is b:
        return True
    if a.shape != b.shape:
        return False
    if isinstance(b, DaskArray) and tokenize(a) == tokenize(b):
        return True
    if isinstance(a._meta, np.ndarray):
        return da.equal(a, b, where=~(da.isnan(a) & da.isnan(b))).all().compute()
    if a.chunksize == b.chunksize and isinstance(
        a._meta, CupySparseMatrix | CSMatrix | CSArray
    ):
        # TODO: Maybe also do this in the other case?
        return da.map_blocks(equal, a, b, drop_axis=(0, 1)).all()
    msg = "Misaligned chunks detected when checking for merge equality of dask arrays.  Reading full arrays into memory."
    warn(msg, UserWarning)
    return equal(a.compute(), b.compute())


@equal.register(np.ndarray)
def equal_array(a, b) -> bool:
    # Reshaping allows us to compare inputs with >2 dimensions
    # We cast to pandas since it will still work with non-numeric types
    b = asarray(b)
    if a.shape != b.shape:
        return False

    return equal(pd.DataFrame(a.reshape(-1)), pd.DataFrame(b.reshape(-1)))


@equal.register(CupyArray)
def equal_cupyarray(a, b) -> bool:
    import cupy as cp

    return bool(cp.array_equal(a, b, equal_nan=True))


@equal.register(CSMatrix)
@equal.register(CSArray)
@equal.register(CupySparseMatrix)
def equal_sparse(a, b) -> bool:
    # It's a weird api, don't blame me
    import array_api_compat

    xp = array_api_compat.array_namespace(a.data)

    if isinstance(b, CupySparseMatrix | CSMatrix | CSArray):
        if isinstance(a, CupySparseMatrix):
            # Comparison broken for CSC matrices
            # https://github.com/cupy/cupy/issues/7757
            a, b = CupyCSRMatrix(a), CupyCSRMatrix(b)
        comp = a != b
        if isinstance(comp, bool):
            return not comp
        if isinstance(comp, CupySparseMatrix):
            # https://github.com/cupy/cupy/issues/7751
            comp = comp.get()
        # fmt: off
        return (
            (len(comp.data) == 0)
            or (
                xp.isnan(a[comp]).all()
                and xp.isnan(b[comp]).all()
            )
        )
        # fmt: on
    else:
        return False


@equal.register(AwkArray)
def equal_awkward(a, b) -> bool:
    from ..compat import awkward as ak

    return ak.almost_equal(a, b)


def as_sparse(x, *, use_sparse_array: bool = False) -> CSMatrix | CSArray:
    if not isinstance(x, CSMatrix | CSArray):
        in_memory_array_class = (
            sparse.csr_array if use_sparse_array else sparse.csr_matrix
        )
        if isinstance(x, DaskArray):
            import dask.array as da

            x = da.map_blocks(
                sparse.csr_matrix,
                x,
                meta=sparse.csr_matrix(x._meta),
                dtype=x.dtype,
            ).compute()
        return in_memory_array_class(x)
    return x


def as_cp_sparse(x) -> CupySparseMatrix:
    import cupyx.scipy.sparse as cpsparse

    if isinstance(x, cpsparse.spmatrix):
        return x
    elif isinstance(x, np.ndarray):
        return cpsparse.csr_matrix(as_sparse(x))
    else:
        return cpsparse.csr_matrix(x)


def unify_dtypes[T: (pd.DataFrame, Dataset2D)](dfs: Iterable[T]) -> list[T]:
    """Attempt to unify datatypes from multiple dataframes.

    For catching cases where pandas would convert to object dtype.
    """
    dfs = list(dfs)
    # Get shared categorical columns
    df_dtypes = [
        cast("pd.Series[ExtensionDtype]", df.dtypes).to_dict()
        if isinstance(df, pd.DataFrame)
        else df.dtypes
        for df in dfs
    ]
    columns = reduce(lambda x, y: x.union(y), [df.columns for df in dfs])
    dtypes = {
        col: (
            [df[col] for df in df_dtypes if col in df],
            any(col not in df for df in df_dtypes),
        )
        for col in columns
    }
    if len(dtypes) == 0:
        return dfs

    new_dtypes = {
        col: target_dtype
        for col, (dts, has_missing) in dtypes.items()
        if (target_dtype := try_unifying_dtype(dts, has_missing=has_missing))
        is not None
    }

    dfs = [df.copy(deep=False) for df in dfs]
    for df in dfs:
        for col, dtype in new_dtypes.items():
            if col in df:
                df[col] = df[col].astype(dtype)
    return dfs


def try_unifying_dtype(
    dtypes: Sequence[np.dtype | ExtensionDtype], *, has_missing: bool
) -> ExtensionDtype | type[object] | None:
    """Determine unified dtype if possible.

    Returns None if they can’t be unified, or if we can expect pandas to unify them for us.

    Params
    ------
    dtypes
        A list of dtypes to unify. Can be numpy or pandas dtypes
    has_missing
        Whether the result needs to accommodate missing values
    """
    # Categorical
    if any(isinstance(dtype, pd.CategoricalDtype) for dtype in dtypes):
        if not all(isinstance(dtype, pd.CategoricalDtype) for dtype in dtypes):
            return None
        if TYPE_CHECKING:
            dtypes = cast("Sequence[pd.CategoricalDtype]", dtypes)

        all_categories = reduce(
            lambda x, y: x.union(y), (dtype.categories for dtype in dtypes)
        )
        if not any(dtype.ordered for dtype in dtypes):
            return pd.CategoricalDtype(natsorted(all_categories), ordered=False)

        dtypes_with_categories = [
            dtype for dtype in dtypes if len(dtype.categories) > 0
        ]
        if dtypes_with_categories and all(
            len(dtype.categories) == len(all_categories)
            and dtype.ordered
            and np.all(all_categories == dtype.categories)
            for dtype in dtypes_with_categories
        ):
            return dtypes_with_categories[0]

        return object

    # Boolean
    if all(pd.api.types.is_bool_dtype(dtype) for dtype in dtypes) and has_missing:
        return pd.BooleanDtype()

    return None


def check_combinable_cols(cols: list[pd.Index], join: Join_T):
    """Given columns for a set of dataframes, checks if the can be combined.

    Looks for if there are duplicated column names that would show up in the result.
    """
    repeated_cols: set[str] = reduce(
        lambda x, y: x.union(y[y.duplicated()]), cols, set()
    )
    if join == "inner":
        intersecting_cols = intersect_keys(cols)
        problem_cols = repeated_cols.intersection(intersecting_cols)
    elif join == "outer":
        problem_cols = repeated_cols
    else:
        raise ValueError()

    if len(problem_cols) > 0:
        msg = (
            f"Cannot combine dataframes as some contained duplicated column names - "
            "causing ambiguity.\n\n"
            f"The problem columns are: {sorted(problem_cols)}"
        )
        raise pd.errors.InvalidIndexError(msg)


# TODO: open PR or feature request to cupy
def _cp_block_diag(mats, format=None, dtype=None):
    """
    Modified version of scipy.sparse.block_diag for cupy sparse.
    """
    import cupy as cp
    from cupyx.scipy import sparse as cpsparse

    row = []
    col = []
    data = []
    r_idx = 0
    c_idx = 0
    for a in mats:
        # if isinstance(a, (list, numbers.Number)):
        #     a = cpsparse.coo_matrix(a)
        nrows, ncols = a.shape
        if cpsparse.issparse(a):
            a = a.tocoo()
            row.append(a.row + r_idx)
            col.append(a.col + c_idx)
            data.append(a.data)
        else:
            a_row, a_col = cp.divmod(cp.arange(nrows * ncols), ncols)
            row.append(a_row + r_idx)
            col.append(a_col + c_idx)
            data.append(a.reshape(-1))
        r_idx += nrows
        c_idx += ncols
    row = cp.concatenate(row)
    col = cp.concatenate(col)
    data = cp.concatenate(data)
    return cpsparse.coo_matrix(
        (data, (row, col)), shape=(r_idx, c_idx), dtype=dtype
    ).asformat(format)


def _dask_block_diag(mats):
    from itertools import permutations

    import dask.array as da

    blocks = np.zeros((len(mats), len(mats)), dtype=object)
    for i, j in permutations(range(len(mats)), 2):
        blocks[i, j] = da.from_array(
            sparse.csr_matrix((mats[i].shape[0], mats[j].shape[1]))
        )
    for i, x in enumerate(mats):
        if not isinstance(x._meta, sparse.csr_matrix | CupyCSMatrix):
            x = x.map_blocks(sparse.csr_matrix)
        blocks[i, i] = x

    return da.block(blocks.tolist())


###################
# Per element logic
###################


def unique_value[T](vals: Sequence[T]) -> T | type[MissingVal]:
    """
    Given a collection vals, returns the unique value (if one exists), otherwise
    returns MissingValue.
    """
    unique_val = vals[0]
    for v in vals[1:]:
        if not equal(v, unique_val):
            return MissingVal
    return unique_val


def first[T](vals: Collection[T]) -> T | type[MissingVal]:
    """
    Given a collection of vals, return the first non-missing one. If they're all missing,
    return MissingVal.
    """
    for val in vals:
        if not_missing(val):
            return val
    return MissingVal


def only[T](vals: Sequence[T]) -> T | type[MissingVal]:
    """Return the only value in the collection, otherwise MissingVal."""
    if len(vals) == 1:
        return vals[0]
    else:
        return MissingVal


###################
# Merging
###################


def merge_nested(ds: Collection[Mapping], keys_join: Callable, value_join: Callable):
    out = {}
    for k in keys_join(ds):
        v = _merge_nested(ds, k, keys_join, value_join)
        if not_missing(v):
            out[k] = v
    return out


def _merge_nested(
    ds: Collection[Mapping], k, keys_join: Callable, value_join: Callable
):
    vals = [d[k] for d in ds if k in d]
    if len(vals) == 0:
        return MissingVal
    elif all(isinstance(v, Mapping) and not isinstance(v, Dataset2D) for v in vals):
        new_map = merge_nested(vals, keys_join, value_join)
        if len(new_map) == 0:
            return MissingVal
        else:
            return new_map
    else:
        return value_join(vals)


def merge_unique(ds: Collection[Mapping]) -> Mapping:
    return merge_nested(ds, union_keys, unique_value)


def merge_same(ds: Collection[Mapping]) -> Mapping:
    return merge_nested(ds, intersect_keys, unique_value)


def merge_first(ds: Collection[Mapping]) -> Mapping:
    return merge_nested(ds, union_keys, first)


def merge_only(ds: Collection[Mapping]) -> Mapping:
    return merge_nested(ds, union_keys, only)


###################
# Interface
###################

MERGE_STRATEGIES = {
    None: lambda x: {},
    "same": merge_same,
    "unique": merge_unique,
    "first": merge_first,
    "only": merge_only,
}

StrategiesLiteral = Literal["same", "unique", "first", "only"]


def resolve_merge_strategy(
    strategy: str | Callable[[Collection[Mapping]], Mapping] | None,
) -> Callable[[Collection[Mapping]], Mapping]:
    if callable(strategy):
        return strategy
    return MERGE_STRATEGIES[strategy]


#####################
# Concatenation
#####################


class Reindexer:
    """
    Indexing to be applied to axis of 2d array orthogonal to the axis being concatenated.

    Attrs
    -----
    old_idx
        Original index
    new_idx
        Target index
    old_pos
        Indices of original index which will be kept
    new_pos
        Indices of new index which data from old_pos will be placed in.
        Together with `old_pos` this forms a mapping.
    """

    def __init__(self, old_idx: pd.Index, new_idx: pd.Index) -> None:
        self.old_idx = old_idx
        self.new_idx = new_idx
        self.no_change = new_idx.equals(old_idx)

        new_pos = new_idx.get_indexer(old_idx)
        old_pos = np.arange(len(new_pos))

        mask = new_pos != -1

        self.new_pos = new_pos[mask]
        self.old_pos = old_pos[mask]

    def __call__(
        self, el, *, axis: Literal[0, 1] = 1, fill_value: Scalar | None = None
    ):
        return self.apply(el, axis=axis, fill_value=fill_value)

    def apply(self, el, *, axis: Literal[0, 1], fill_value: Scalar | None = None):  # noqa: PLR0911
        """
        Reindex element so el[axis] is aligned to self.new_idx.

        Missing values are to be replaced with `fill_value`.
        """
        if self.no_change and (axis_len(el, axis) == len(self.old_idx)):
            return el
        if isinstance(el, pd.DataFrame | Dataset2D):
            return self._apply_to_df_like(el, axis=axis, fill_value=fill_value)
        # one branch per backend, so `_apply_to_sparse` is type checked once per backend
        # (a union can’t solve a constrained TypeVar: https://github.com/python/mypy/issues/14721)
        elif isinstance(el, CSMatrix):  # noqa: SIM114
            return self._apply_to_sparse(el, axis=axis, fill_value=fill_value)
        elif isinstance(el, CSArray):  # noqa: SIM114
            return self._apply_to_sparse(el, axis=axis, fill_value=fill_value)
        elif isinstance(el, CupyCSMatrix):
            return self._apply_to_sparse(el, axis=axis, fill_value=fill_value)
        elif isinstance(el, AwkArray):
            return self._apply_to_awkward(el, axis=axis, fill_value=fill_value)
        elif isinstance(el, DaskArray):
            return self._apply_to_dask_array(el, axis=axis, fill_value=fill_value)
        elif isinstance(el, CupyArray):
            return self._apply_to_cupy_array(el, axis=axis, fill_value=fill_value)
        elif has_xp_base(el):
            return self._apply_to_array_api(el, axis=axis, fill_value=fill_value)
        else:  # pragma: no cover
            msg = "Cannot reindex element of unsupported type."
            raise TypeError(msg)

    def _apply_to_df_like(
        self,
        el: pd.DataFrame | Dataset2D,
        *,
        axis: Literal[0, 1],
        fill_value: Scalar | None = None,
    ):
        if fill_value is None:
            fill_value = np.nan
        # Reindexing with missing values promotes numpy bool columns to object,
        # which cannot be written to disk, so use pandas' nullable boolean dtype instead.
        if isinstance(el, pd.DataFrame) and -1 in self.idx:
            el = np_bool_to_pd_bool_array(el.copy())
        # axis=1 is not supported for Dataset2D, but it will throw an error
        axis = cast("Literal[0]", axis)
        return el.reindex(self.new_idx, axis=axis, fill_value=fill_value)

    def _apply_to_dask_array(
        self, el: DaskArray, *, axis: Literal[0, 1], fill_value: Scalar | None = None
    ):
        import dask.array as da

        indexer = self.idx
        is_outer = any(indexer == -1)
        # Fast path for the majority of sparse matrices whose minor-axis is unchunked and is being reindexed.
        # This prevents 0's from being stored explicitly in the sparse matrices when outer joining, for example (see below).
        if (
            is_sparse_sub := isinstance(el._meta, CSArray | CSMatrix | CupyCSMatrix)
            and el.chunksize[minor_axis := int(el._meta.format == "csr")]
            == el.shape[minor_axis]
            and axis == minor_axis
            and is_outer
        ):
            return da.map_blocks(
                partial(
                    self._apply_to_sparse,
                    axis=axis,
                    fill_value=fill_value,
                ),
                el,
                chunks=(el.chunks[0], len(self.new_idx))
                if minor_axis == 1
                else (len(self.new_idx), el.chunks[1]),
                meta=el._meta,
            )
        if fill_value is None:
            fill_value = default_fill_value([el])
        shape = list(el.shape)
        if el.shape[axis] == 0:
            # Presumably faster since it won't allocate the full array
            shape[axis] = len(self.new_idx)
            return da.broadcast_to(fill_value, tuple(shape))

        sub_el = _subset(el, make_slice(indexer, axis, len(shape)))

        if is_outer:
            # TODO: Remove this condition once https://github.com/dask/dask/pull/12078 is released
            if is_sparse_sub and np.isscalar(fill_value):
                fill_value = np.array([[fill_value]])
            sub_el[make_slice(indexer == -1, axis, len(shape))] = fill_value

        return sub_el

    def _apply_to_cupy_array(
        self, el, *, axis: Literal[0, 1], fill_value: Scalar | None = None
    ):
        import cupy as cp

        if fill_value is None:
            fill_value = default_fill_value([el])
        if el.shape[axis] == 0:
            # Presumably faster since it won't allocate the full array
            shape = list(el.shape)
            shape[axis] = len(self.new_idx)
            # cupy rejects non-numeric fill values at runtime
            return cp.broadcast_to(cp.asarray(fill_value), tuple(shape))  # type: ignore[arg-type]

        old_idx_tuple = make_slice(self.old_pos, axis, len(el.shape))
        new_idx_tuple = make_slice(self.new_pos, axis, len(el.shape))

        out_shape = list(el.shape)
        out_shape[axis] = len(self.new_idx)

        out = cp.full(tuple(out_shape), fill_value)  # type: ignore[arg-type]  # see above
        out[new_idx_tuple] = el[old_idx_tuple]

        return out

    def _apply_to_array_api(
        self,
        el: SupportsArrayApiBase,
        *,
        axis: Literal[0, 1],
        fill_value: Scalar | None = None,
    ) -> SupportsArrayApiBase:
        if fill_value is None:
            fill_value = default_fill_value([el])
        xp = el.__array_namespace__()
        indexer = xp.asarray(self.idx)

        # Handling edge case to mimic pandas behavior
        if el.shape[axis] == 0:
            shape = [known_dim(d) for d in el.shape]
            shape[axis] = known_dim(indexer.shape[0])
            # convert fill_value to the same type as el - to keep everything in the same dtype
            # fv = xp.asarray(fill_value, dtype=getattr(el, "dtype", None))
            # array API implementations reject non-numeric fill values at runtime
            fv = xp.asarray(fill_value)  # type: ignore[arg-type]
            return xp.broadcast_to(fv, tuple(shape))
        # marking which positions are missing, so we could use fill_value
        missing_mask = indexer == -1
        safe_indexer = xp.where(missing_mask, 0, indexer)
        taken = xp.take(el, safe_indexer, axis=axis)  # type: ignore[arg-type]  # https://github.com/data-apis/array-api-compat/issues/485
        # Expand mask so we can apply xp.where along the right axis
        mask_shape = [1] * taken.ndim
        mask_shape[axis] = -1
        mask = xp.reshape(missing_mask, tuple(mask_shape))
        if not xp.any(missing_mask):
            return taken
        fv = xp.asarray(fill_value)  # type: ignore[arg-type]  # see above
        return xp.where(mask, fv, taken)

    def _apply_to_sparse[M: (CSMatrix, CSArray, CupyCSMatrix)](  # noqa: PLR0912
        self,
        el: M,
        *,
        axis: Literal[0, 1],
        fill_value: Scalar | None = None,
    ) -> CSMatrix | CSArray | CupyCSMatrix:
        if isinstance(el, CupyCSMatrix):
            import cupy as cp
            import cupyx.scipy.sparse as cpsparse

            csr_cls, coo_cls = cpsparse.csr_matrix, cpsparse.coo_matrix
        elif isinstance(el, CSArray):
            csr_cls, coo_cls = sparse.csr_array, sparse.coo_array
        elif isinstance(el, CSMatrix):
            csr_cls, coo_cls = sparse.csr_matrix, sparse.coo_matrix
        else:
            assert_never(el)

        if fill_value is None:
            fill_value = default_fill_value([el])
        if not isinstance(
            fill_value, bool | int | float | complex | np.bool | np.number
        ):
            msg = f"Sparse arrays can only be filled with numbers, not {fill_value!r}."
            raise TypeError(msg)
        if fill_value != 0:
            to_fill = self.new_idx.get_indexer(self.new_idx.difference(self.old_idx))
        else:
            to_fill = np.array([], dtype=np.intp)

        # Fixing outer indexing for missing values
        if el.shape[axis] == 0:
            shape = (
                (len(self.new_idx), el.shape[1])
                if axis == 0
                else (el.shape[0], len(self.new_idx))
            )
            if fill_value == 0:
                return csr_cls(shape)
            elif isinstance(el, CupyCSMatrix):
                return type(el)(cp.broadcast_to(cp.asarray(fill_value), shape))
            else:
                return type(el)(np.broadcast_to(np.asarray(fill_value), shape))

        if len(to_fill) > 0 or isinstance(el, CupyCSMatrix):
            idxmtx_dtype = np.result_type(el.dtype, np.asarray(fill_value).dtype)
        else:
            idxmtx_dtype = np.dtype(bool)
        # `old_new` maps old to new positions along `axis`
        # TODO: dedupe once https://github.com/python/mypy/issues/22302 is fixed
        if isinstance(el, CupyCSMatrix):
            ones = cp.ones(len(self.new_pos), dtype=idxmtx_dtype)
            old_new = (cp.asarray(self.old_pos), cp.asarray(self.new_pos))
        else:
            ones = np.ones(len(self.new_pos), dtype=idxmtx_dtype)
            old_new = (np.asarray(self.old_pos), np.asarray(self.new_pos))
        shape_old_new = (len(self.old_idx), len(self.new_idx))
        idxmtx = coo_cls(
            (ones, old_new if axis == 1 else old_new[::-1]),
            shape=shape_old_new if axis == 1 else shape_old_new[::-1],
            dtype=idxmtx_dtype,
        )
        product = el @ idxmtx if axis == 1 else idxmtx @ el

        if len(to_fill) > 0:
            # CSC/CSR can efficiently set whole columns/rows
            filled = product.tocsc() if axis == 1 else product.tocsr()
            fill_idx = (slice(None), to_fill) if axis == 1 else (to_fill, slice(None))
            filled[fill_idx] = fill_value
            return filled.tocsr() if el.format == "csr" else filled.tocsc()
        return product.tocsr() if el.format == "csr" else product.tocsc()

    def _apply_to_awkward(
        self, el: AwkArray, *, axis: Literal[0, 1], fill_value: Scalar | None = None
    ):
        import awkward as ak

        if self.no_change:
            return el
        elif axis == 1:  # Indexing by field
            if self.new_idx.isin(self.old_idx).all():  # inner join
                return el[self.new_idx]
            else:  # outer join
                # TODO: this code isn't actually hit, we should refactor
                msg = "This should be unreachable, please open an issue."
                raise Exception(msg)
        else:
            if len(self.new_idx) > len(self.old_idx):
                el = ak.pad_none(el, 1, axis=axis)  # axis == 0
            return el[self.idx]

    @property
    def idx(self) -> NDArray[np.intp]:
        return self.old_idx.get_indexer(self.new_idx)


def merge_indices(inds: Iterable[pd.Index], join: Join_T) -> pd.Index:
    if join == "inner":
        return reduce(lambda x, y: x.intersection(y), inds)
    elif join == "outer":
        return reduce(lambda x, y: x.union(y), inds)
    else:
        msg = f"`join` must be one of 'inner' or 'outer', got {join!r}"
        raise ValueError(msg)


def default_fill_value(els: Iterable[object]) -> Scalar:
    """Given some arrays, returns what the default fill value should be.

    This is largely due to backwards compat, and might not be the ideal solution.
    """
    if any(
        isinstance(el, CSMatrix | CSArray)
        or isinstance(getattr(el, "_meta", None), CSMatrix | CSArray | CupyCSMatrix)
        for el in els
    ):
        return 0
    else:
        return np.nan


def gen_reindexer(new_var: pd.Index, cur_var: pd.Index) -> Reindexer:
    """
    Given a new set of var_names, and a current set, generates a function which will reindex
    a matrix to be aligned with the new set.

    Usage
    -----

    >>> a = AnnData(sparse.eye(3, format="csr"), var=pd.DataFrame(index=list("abc")))
    >>> b = AnnData(sparse.eye(2, format="csr"), var=pd.DataFrame(index=list("ba")))
    >>> reindexer = gen_reindexer(a.var_names, b.var_names)
    >>> sparse.vstack([a.X, reindexer(b.X)]).toarray()
    array([[1., 0., 0.],
           [0., 1., 0.],
           [0., 0., 1.],
           [0., 1., 0.],
           [1., 0., 0.]])
    """
    return Reindexer(cur_var, new_var)


def np_bool_to_pd_bool_array(df: pd.DataFrame):
    for col_name, col_type in dict(df.dtypes).items():
        if col_type is np.dtype(bool):
            df[col_name] = pd.array(df[col_name].to_numpy())
    return df


def concat_arrays(  # noqa: PLR0911, PLR0912
    arrays, reindexers, axis=0, index=None, fill_value=None, *, force_lazy: bool = False
):
    from anndata.experimental.backed._compat import Dataset2D

    arrays = list(arrays)
    if fill_value is None:
        fill_value = default_fill_value(arrays)

    if any(isinstance(a, Dataset2D) for a in arrays):
        if any(isinstance(a, pd.DataFrame) for a in arrays):
            arrays = [to_memory(a) if isinstance(a, Dataset2D) else a for a in arrays]
        elif not all(isinstance(a, Dataset2D) for a in arrays):
            msg = f"Cannot concatenate a Dataset2D with other array types {[type(a) for a in arrays if not isinstance(a, Dataset2D)]}."
            raise ValueError(msg)
        else:
            return concat_dataset2d_on_annot_axis(
                arrays, join="outer", force_lazy=force_lazy
            )
    if any(isinstance(a, pd.DataFrame) for a in arrays):
        # TODO: This is hacky, 0 is a sentinel for outer_concat_aligned_mapping
        if not all(
            isinstance(a, pd.DataFrame) or a is MissingVal or 0 in a.shape
            for a in arrays
        ):
            msg = "Cannot concatenate a dataframe with other array types."
            raise NotImplementedError(msg)
        # TODO: behaviour here should be chosen through a merge strategy
        df = pd.concat(
            unify_dtypes(f(x) for f, x in zip(reindexers, arrays, strict=True)),
            axis=axis,
            ignore_index=True,
        )
        df.index = index
        return df
    elif any(isinstance(a, AwkArray) for a in arrays):
        from ..compat import awkward as ak

        if not all(
            isinstance(a, AwkArray) or a is MissingVal or 0 in a.shape for a in arrays
        ):
            msg = "Cannot concatenate an AwkwardArray with other array types."
            raise NotImplementedError(msg)

        return ak.concatenate(
            [f(a) for f, a in zip(reindexers, arrays, strict=True)], axis=axis
        )
    elif any(isinstance(a, CupySparseMatrix) for a in arrays):
        import cupyx.scipy.sparse as cpsparse

        if not all(
            isinstance(a, CupySparseMatrix | CupyArray) or 0 in a.shape for a in arrays
        ):
            msg = "Cannot concatenate a cupy array with other array types."
            raise NotImplementedError(msg)
        cp_sparse_stack = (cpsparse.vstack, cpsparse.hstack)[axis]
        return cp_sparse_stack(
            [
                f(as_cp_sparse(a), axis=1 - axis, fill_value=fill_value)
                for f, a in zip(reindexers, arrays, strict=True)
            ],
            format="csr",
        )
    elif any(isinstance(a, CupyArray) for a in arrays):
        import cupy as cp

        if not all(isinstance(a, CupyArray) or 0 in a.shape for a in arrays):
            msg = "Cannot concatenate a cupy array with other array types."
            raise NotImplementedError(msg)
        return cp.concatenate(
            [
                f(cp.asarray(x), fill_value=fill_value, axis=1 - axis)
                for f, x in zip(reindexers, arrays, strict=True)
            ],
            axis=axis,
        )
    elif any(isinstance(a, CSMatrix | CSArray) for a in arrays):
        sparse_stack = (sparse.vstack, sparse.hstack)[axis]
        use_sparse_array = any(issubclass(type(a), CSArray) for a in arrays)
        mat = sparse_stack(
            [
                f(
                    as_sparse(a, use_sparse_array=use_sparse_array),
                    axis=1 - axis,
                    fill_value=fill_value,
                )
                for f, a in zip(reindexers, arrays, strict=True)
            ],
            format="csr",
        )
        return mat

    elif all(has_xp_base(a) for a in arrays):
        # All arrays are array-api compatible

        # use first as a reference to check if all of the arrays are the same type
        if len(array_apis := {a.__array_namespace__() for a in arrays}) > 1:
            msg = f"Cannot concatenate array-api arrays from different backends: {array_apis}."
            raise ValueError(msg)

        return next(iter(array_apis)).concatenate(
            [
                f(x, fill_value=fill_value, axis=1 - axis)
                for f, x in zip(reindexers, arrays, strict=True)
            ],
            axis=axis,
        )
    else:
        return np.concatenate(
            [
                f(x, fill_value=fill_value, axis=1 - axis)
                for f, x in zip(reindexers, arrays, strict=True)
            ],
            axis=axis,
        )


def inner_concat_aligned_mapping(  # noqa: PLR0913
    mappings,
    *,
    keys,
    reindexers=None,
    index=None,
    axis=0,
    concat_axis=None,
    force_lazy: bool = False,
    fill_value=None,
):
    """Inner-content concat of aligned mappings over an explicit key set."""
    if concat_axis is None:
        concat_axis = axis

    result = {}
    ns = [m.parent.shape[axis] for m in mappings]
    cur_reindexers: Sequence[Reindexer | Callable]

    for k in keys:
        els = [m.get(k, MissingVal) for m in mappings]
        any_missing = any(is_missing(el) for el in els)

        if not any_missing:
            # All keys present in all mappings — the default
            # ``intersect_keys`` path. No fill_value handling needed.
            if reindexers is None:
                cur_reindexers = gen_inner_reindexers(
                    els, new_index=index, axis=concat_axis
                )
            else:
                cur_reindexers = reindexers
            result[k] = concat_arrays(
                els,
                cur_reindexers,
                index=index,
                axis=concat_axis,
                force_lazy=force_lazy,
            )
            continue

        # Missing-key path: only reachable when caller passes an explicit
        # ``keys`` set wider than ``intersect_keys`` (the outer-key + inner-
        # content combination from ``concat(aligned_axis_key_join=...)``).
        present_els = [el for el in els if not_missing(el)]

        if any(isinstance(el, AwkArray) for el in present_els):
            msg = (
                "Combining `aligned_axis_key_join` with `join='inner'` is "
                "not yet implemented for awkward arrays in `obsm`/`varm` "
                "when the key is missing from at least one input. Use the "
                "same value for `join` and `aligned_axis_key_join`, or "
                "drop the affected awkward entries before concatenating."
            )
            raise NotImplementedError(msg)

        if reindexers is not None:
            # Caller-provided reindexers already encode the alt-axis alignment
            # across *all* mappings (e.g. the gene-axis intersection for
            # ``layers`` when ``join="inner"``). The present-only reindexers
            # below would intersect over the present subset only, which is
            # wrong for layers because their alt-axis must match X's. Honour
            # the caller's reindexers and drop in an identity reindexer for
            # missing entries; the filler created by ``missing_element``
            # below uses the matching alt-axis size.
            target_idx = reindexers[0].new_idx
            cur_reindexers = [
                reindexers[i] if not_missing(el) else Reindexer(target_idx, target_idx)
                for i, el in enumerate(els)
            ]
            off_axis_size = len(target_idx)
        elif all(isinstance(el, pd.DataFrame) for el in present_els):
            common_cols = reduce(
                lambda x, y: x.intersection(y),
                (el.columns for el in present_els),
            )
            cur_reindexers = [
                Reindexer(el.columns, common_cols)
                if not_missing(el)
                else (
                    lambda _, n=n, cols=common_cols, fv=fill_value: pd.DataFrame(
                        np.nan if fv is None else fv,
                        index=range(n),
                        columns=cols,
                    )
                )
                for el, n in zip(els, ns, strict=True)
            ]
            off_axis_size = 0
        else:
            inner_present = gen_inner_reindexers(
                present_els, new_index=index, axis=concat_axis
            )
            target_idx = inner_present[0].new_idx
            present_iter = iter(inner_present)
            cur_reindexers = [
                next(present_iter)
                if not_missing(el)
                else Reindexer(target_idx, target_idx)
                for el in els
            ]
            off_axis_size = len(target_idx)

        result[k] = concat_arrays(
            [
                el
                if not_missing(el)
                else missing_element(
                    n,
                    axis=concat_axis,
                    els=els,
                    fill_value=fill_value,
                    off_axis_size=off_axis_size,
                )
                for el, n in zip(els, ns, strict=True)
            ],
            cur_reindexers,
            axis=concat_axis,
            index=index,
            fill_value=fill_value,
            force_lazy=force_lazy,
        )
    return result


def gen_inner_reindexers(els, new_index, axis: Literal[0, 1] = 0) -> list[Reindexer]:
    alt_axis = 1 - axis
    if axis == 0:
        df_indices = lambda x: x.columns
    elif axis == 1:
        df_indices = lambda x: x.indices

    if all(isinstance(el, pd.DataFrame) for el in els if not_missing(el)):
        common_ind = reduce(
            lambda x, y: x.intersection(y), (df_indices(el) for el in els)
        )
        reindexers = [Reindexer(df_indices(el), common_ind) for el in els]
    elif any(isinstance(el, AwkArray) for el in els if not_missing(el)):
        if not all(isinstance(el, AwkArray) for el in els if not_missing(el)):
            msg = "Cannot concatenate an AwkwardArray with other array types."
            raise NotImplementedError(msg)
        common_keys = intersect_keys([el.fields for el in els])
        # TODO: replace dtype=object once this is fixed: https://github.com/scikit-hep/awkward/issues/3730
        reindexers = [
            Reindexer(
                pd.Index(el.fields, dtype=object),
                pd.Index(list(common_keys), dtype=object),
            )
            for el in els
        ]
    else:
        min_ind = min(el.shape[alt_axis] for el in els)
        reindexers = [
            gen_reindexer(pd.RangeIndex(min_ind), pd.RangeIndex(el.shape[alt_axis]))
            for el in els
        ]
    return reindexers


def gen_outer_reindexers(els, shapes, new_index: pd.Index, *, axis=0):
    if all(isinstance(el, pd.DataFrame) for el in els if not_missing(el)):
        reindexers = [
            (lambda x: x)
            if not_missing(el)
            else (lambda _, shape=shape: pd.DataFrame(index=range(shape)))
            for el, shape in zip(els, shapes, strict=True)
        ]
    elif any(isinstance(el, AwkArray) for el in els if not_missing(el)):
        import awkward as ak

        if not all(isinstance(el, AwkArray) for el in els if not_missing(el)):
            msg = "Cannot concatenate an AwkwardArray with other array types."
            raise NotImplementedError(msg)
        msg = (
            "Outer joins on awkward.Arrays will have different return values in the future. "
            "For details, and to offer input, please see:\n\n\t"
            "https://github.com/scverse/anndata/issues/898"
        )
        warn_once(msg, ExperimentalFeatureWarning)
        # all_keys = union_keys(el.fields for el in els if not_missing(el))
        reindexers = []
        for el in els:
            if not_missing(el):
                reindexers.append(lambda x: x)
            else:
                reindexers.append(
                    lambda x: ak.pad_none(
                        ak.Array([]),
                        len(x),
                        0,
                    )
                )
    else:
        max_col = max(el.shape[1] for el in els if not_missing(el))
        orig_cols = [el.shape[1] if not_missing(el) else 0 for el in els]
        reindexers = [
            gen_reindexer(pd.RangeIndex(max_col), pd.RangeIndex(n)) for n in orig_cols
        ]
    return reindexers


def missing_element(
    n: int,
    els: list[CSArray | CSMatrix | np.ndarray | DaskArray],
    axis: Literal[0, 1] = 0,
    fill_value: Scalar | None = None,
    off_axis_size: int = 0,
) -> NDArray[np.bool_] | DaskArray:
    """Generates value to use when there is a missing element."""
    should_return_dask = any(isinstance(el, DaskArray) for el in els)
    # 0 sized array for in-memory prevents allocating unnecessary memory while preserving broadcasting.
    shape = (n, off_axis_size) if axis == 0 else (off_axis_size, n)
    if should_return_dask:
        import dask.array as da

        for meta in (el._meta for el in els if isinstance(el, DaskArray)):
            if isinstance(meta, CupyArray | CupyCSMatrix):
                fill = np.float32(0) if default_fill_value(els) == 0 else np.nan
                value = fill if fill_value is None else np.asarray(fill_value)[()]
                dtype = np.result_type(meta.dtype, value, fill if fill == 0 else value)
                buffer = meta.data if isinstance(meta, CupyCSMatrix) else meta
                return da.full(shape, value, dtype=dtype, meta=buffer)
        return da.full(
            shape, default_fill_value(els) if fill_value is None else fill_value
        )
    non_numpy_array_apis = {
        a.__array_namespace__()
        for a in els
        if has_xp_base(a) and not isinstance(a, np.ndarray)
    }
    if len(non_numpy_array_apis) not in {0, 1}:
        msg = "Cannot generate missing elements when there are multiple array backends supported including at least one that is array api compatible."
        raise ValueError(msg)
    xp = next(iter(non_numpy_array_apis)) if len(non_numpy_array_apis) == 1 else np
    return xp.zeros(shape, dtype=bool)


def outer_concat_aligned_mapping(  # noqa: PLR0913
    mappings,
    *,
    keys,
    reindexers=None,
    index=None,
    axis=0,
    concat_axis=None,
    fill_value=None,
    force_lazy: bool = False,
):
    """Outer-content concat of aligned mappings over an explicit key set."""
    if concat_axis is None:
        concat_axis = axis

    result = {}
    ns = [m.parent.shape[axis] for m in mappings]

    for k in keys:
        els = [m.get(k, MissingVal) for m in mappings]
        if reindexers is None:
            cur_reindexers = gen_outer_reindexers(
                els, ns, new_index=index, axis=concat_axis
            )
        else:
            cur_reindexers = reindexers

        # Dask needs to create a full array and can't do the size-0 trick
        off_axis_size = 0
        if any(isinstance(e, DaskArray) for e in els):
            if not isinstance(cur_reindexers[0], Reindexer):  # pragma: no cover
                msg = "Cannot re-index a dask array without a Reindexer"
                raise ValueError(msg)
            off_axis_size = cur_reindexers[0].idx.shape[0]
        # Handling of missing values here is hacky for dataframes
        # We should probably just handle missing elements for all types
        result[k] = concat_arrays(
            [
                el
                if not_missing(el)
                else missing_element(
                    n,
                    axis=concat_axis,
                    els=els,
                    fill_value=fill_value,
                    off_axis_size=off_axis_size,
                )
                for el, n in zip(els, ns, strict=True)
            ],
            cur_reindexers,
            axis=concat_axis,
            index=index,
            fill_value=fill_value,
            force_lazy=force_lazy,
        )
    return result


def concat_pairwise_mapping(
    mappings: Collection[Mapping], shapes: Collection[int], join_keys=intersect_keys
):
    result = {}
    sparse_class: Callable[..., CSMatrix | CSArray]
    if any(any(isinstance(v, CSArray) for v in m.values()) for m in mappings):
        sparse_class = sparse.csr_array
    else:
        sparse_class = sparse.csr_matrix

    for k in join_keys(mappings):
        els = [
            m.get(k, sparse_class((s, s)).astype(bool))
            for m, s in zip(mappings, shapes, strict=True)
        ]
        if all(isinstance(el, CupySparseMatrix | CupyArray) for el in els):
            result[k] = _cp_block_diag(els, format="csr")
        elif all(isinstance(el, DaskArray) for el in els):
            result[k] = _dask_block_diag(els)
        else:
            # TODO: Remove the warning catch some time around scipy 1.2 (stated in the warning)
            # https://docs.scipy.org/doc/scipy/reference/sparse.migration_to_sparray.html#existing-functions-that-need-careful-migration
            with warnings.catch_warnings():
                if any(isinstance(v, np.ndarray) for v in els):
                    warnings.filterwarnings(
                        "ignore",
                        r"`block_diag` is switching to the sparse array interface.",
                        DeprecationWarning,
                    )

                diag = sparse.block_diag(els, format="csr")
            # TODO: Remove once we migrate internally to xxx_array
            if isinstance(diag, CSArray):
                diag = sparse.csr_matrix(diag)
            result[k] = diag
    return result


def merge_dataframes(
    dfs: Iterable[pd.DataFrame], new_index, merge_strategy=merge_unique
) -> pd.DataFrame:
    dfs = [Reindexer(df.index, new_index)(df, axis=0) for df in dfs]
    # New dataframe with all shared data
    new_df = pd.DataFrame(merge_strategy(dfs), index=new_index)
    return new_df


def merge_outer(mappings, batch_keys, *, join_index="-", merge=merge_unique):
    """
    Combine elements of two mappings, such that non-overlapping entries are added with their batch-key appended.

    Note: this currently does NOT work for nested mappings. Additionally, values are not promised to be unique, and may be overwritten.
    """
    all_keys = union_keys(mappings)
    out = merge(mappings)
    for key in all_keys.difference(out.keys()):
        for b, m in zip(batch_keys, mappings, strict=True):
            val = m.get(key, None)
            if val is not None:
                out[f"{key}{join_index}{b}"] = val
    return out


def _all_raws(adatas: Collection[AnnData]) -> list[Raw] | None:
    """Every object’s :attr:`~anndata.AnnData.raw`, or `None` if any lacks one."""
    raws = []
    for adata in adatas:
        if (raw := adata.raw) is None:
            return None
        raws.append(raw)
    return raws


def _other_axis(axis: Literal[0, 1]) -> Literal[0, 1]:
    return 1 if axis == 0 else 0


def _resolve_axis(
    axis: Literal["obs", 0, "var", 1],
) -> tuple[Literal[0], Literal["obs"]] | tuple[Literal[1], Literal["var"]]:
    if axis in {0, "obs"}:
        return (0, "obs")
    if axis in {1, "var"}:
        return (1, "var")
    msg = f"`axis` must be either 0, 1, 'obs', or 'var', was {axis}"
    raise ValueError(msg)


def axis_indices(adata: AnnData, axis: Literal["obs", 0, "var", 1]) -> pd.Index:
    """Helper function to get adata.{dim}_names."""
    _, axis_name = _resolve_axis(axis)
    attr = getattr(adata, axis_name)
    if isinstance(attr, Dataset2D):
        return attr.true_index
    else:
        return attr.index


def make_dask_col_from_extension_dtype(
    col: XDataArray, *, use_only_object_dtype: bool = False
) -> DaskArray:
    """
    Creates dask arrays from :class:`pandas.api.extensions.ExtensionArray` dtype :class:`xarray.DataArray`s.

    Parameters
    ----------
    col
        The columns to be converted
    use_only_object_dtype
        Whether or not to cast all :class:`pandas.api.extensions.ExtensionArray` dtypes to `object` type, by default False

    Returns
    -------
    A :class:`dask.Array`: representation of the column.
    """
    import dask.array as da

    from anndata._io.specs.lazy_methods import (
        compute_chunk_layout_for_axis_size,
        get_chunksize,
        maybe_open_h5,
    )
    from anndata.compat import xarray as xr
    from anndata.experimental import read_elem_lazy

    base_path_or_zarr_group: Path | zarr.Group | None = col.attrs.get(
        "base_path_or_zarr_group"
    )
    elem_name: str | None = col.attrs.get("elem_name")
    if (
        base_path_or_zarr_group is not None and elem_name is not None
    ):  # lazy, backed by store
        dims = col.dims
        with maybe_open_h5(base_path_or_zarr_group, elem_name) as f:
            maybe_chunk_size = get_chunksize(read_elem_lazy(f))
            chunk_size = (
                compute_chunk_layout_for_axis_size(
                    1000 if maybe_chunk_size is None else maybe_chunk_size[0],
                    col.shape[0],
                ),
            )

        def get_chunk(block_info=None):
            # reopening is important to get around h5py's unserializable lock in processes
            with maybe_open_h5(base_path_or_zarr_group, elem_name) as f:
                v = read_elem_lazy(f)
                variable = xr.Variable(
                    data=xr.core.indexing.LazilyIndexedArray(v), dims=dims
                )
                idx = tuple(
                    slice(start, stop)
                    for start, stop in block_info[None]["array-location"]
                )
                chunk = np.array(variable.data[idx])
            return chunk

        dtype: str | np.dtype
        if col.dtype == "category" or col.dtype == "string" or use_only_object_dtype:  # noqa PLR1714
            dtype = "object"
        else:
            dtype = np.dtype(col.dtype.type)
        return da.map_blocks(
            get_chunk,
            chunks=chunk_size,
            meta=np.array([], dtype=dtype),
            dtype=dtype,
            name=f"{uuid.uuid4()}/{base_path_or_zarr_group}/{elem_name}-{dtype}",
        )

    return da.from_array(col.values, chunks=-1)  # in-memory


def make_xarray_extension_dtypes_dask(
    annotations: Iterable[Dataset2D], *, use_only_object_dtype: bool = False
) -> Generator[Dataset2D]:
    """
    Creates a generator of Dataset2D objects with dask arrays in place of :class:`pandas.api.extensions.ExtensionArray` dtype columns.

    Parameters
    ----------
    annotations
        The datasets to be altered
    use_only_object_dtype
        Whether or not to cast all :class:`pandas.api.extensions.ExtensionArray` dtypes to `object` type, by default False

    Yields
    ------
    An altered dataset.
    """
    for a in annotations:
        extension_cols = {
            col for col in a.columns if pd.api.types.is_extension_array_dtype(a[col])
        }

        yield a.copy(
            data={
                name: (
                    make_dask_col_from_extension_dtype(
                        col, use_only_object_dtype=use_only_object_dtype
                    )
                    if name in extension_cols
                    else col
                )
                for name, col in a._items()
            }
        )


DS_CONCAT_DUMMY_INDEX_NAME = "_anndata_concat_index"
DS_MERGE_DUMMY_INDEX_NAME = "_anndata_merge_index"


def concat_dataset2d_on_annot_axis(
    annotations: Iterable[Dataset2D],
    join: Join_T,
    *,
    force_lazy: bool,
    concat_indices: pd.Index | None = None,
) -> Dataset2D:
    """Create a concatenate dataset from a list of :class:`~anndata.experimental.backed.Dataset2D` objects.
    The goal of this function is to mimic `pd.concat(..., ignore_index=True)` so has some complicated logic
    for handling the "index" to ensure (a) nothing is loaded into memory and (b) the true index is always tracked.

    Parameters
    ----------
    annotations
        The :class:`~anndata.experimental.backed.Dataset2D` objects to be concatenated.
    join
        Type of join operation
    force_lazy
        Whether to lazily concatenate elements using dask even when eager concatenation is possible.
    concat_indices
        Already calculated indices to be used as the index on the concatenated object.

    Returns
    -------
    Concatenated :class:`~anndata.experimental.backed.Dataset2D`
    """
    import xarray as xr

    from anndata._core.xarray import Dataset2D
    from anndata._io.specs.lazy_methods import DUMMY_RANGE_INDEX_KEY

    annotations_re_indexed = []
    have_backed = any(a.is_backed for a in annotations)
    if have_backed or force_lazy:
        annotations = make_xarray_extension_dtypes_dask(annotations)
    else:
        annotations = unify_dtypes(annotations)
    for a in annotations:
        old_key = a.index_dim
        is_fake_index = old_key != a.true_index_dim
        # First create a dummy index
        a.ds.coords[DS_CONCAT_DUMMY_INDEX_NAME] = (
            old_key,
            pd.RangeIndex(a.shape[0]),
        )
        # Set all the dimensions to this new dummy index
        ds_swapped = a.ds.swap_dims({old_key: DS_CONCAT_DUMMY_INDEX_NAME})
        # Move the old coordinate into a variable
        old_coord = ds_swapped.coords[old_key]
        del ds_swapped.coords[old_key]
        ds_swapped[old_key] = old_coord
        a = Dataset2D(ds_swapped)
        if not is_fake_index:
            a.true_index_dim = old_key
        annotations_re_indexed.append(a)
    # Concat along the dummy index
    ds_concat = xr.concat(
        [a.ds for a in annotations_re_indexed],
        join=join,
        dim=DS_CONCAT_DUMMY_INDEX_NAME,
    )
    ds_concat.attrs.pop("indexing_key", None)
    # Wrapping allows us to use the Dataset2D methods
    # directly for setting certain attrs/coords without duplicating here.
    ds_concat_2d = Dataset2D(ds_concat)
    ds_concat_2d.is_backed = have_backed
    if concat_indices is not None:
        concat_indices.name = DS_CONCAT_DUMMY_INDEX_NAME
        ds_concat_2d.index = concat_indices
        ds_concat = ds_concat_2d.ds
    else:
        ds_concat.coords[DS_CONCAT_DUMMY_INDEX_NAME] = pd.RangeIndex(
            ds_concat.coords[DS_CONCAT_DUMMY_INDEX_NAME].shape[0]
        )
    # Drop any lingering dimensions (swap doesn't delete)
    ds_concat = ds_concat.drop_dims(
        d for d in ds_concat.dims if d != DS_CONCAT_DUMMY_INDEX_NAME
    )
    # Create a new true index and then delete the columns resulting from the concatenation for each index.
    # This includes the dummy column (which is neither a dimension nor a true indexing column)
    if concat_indices is None:
        index = xr.concat(
            [a.true_xr_index for a in annotations_re_indexed],
            dim=DS_CONCAT_DUMMY_INDEX_NAME,
        )
        # prevent duplicate values
        index.coords[DS_CONCAT_DUMMY_INDEX_NAME] = ds_concat.coords[
            DS_CONCAT_DUMMY_INDEX_NAME
        ]
        ds_concat.coords[DS_CONCAT_DUMMY_INDEX_NAME] = index
    for key in {
        true_index
        for a in annotations_re_indexed
        if (true_index := a.true_index_dim) != a.index_dim
    }:
        del ds_concat[key]
    if DUMMY_RANGE_INDEX_KEY in ds_concat:
        del ds_concat[DUMMY_RANGE_INDEX_KEY]
    ds_concat_2d = Dataset2D(ds_concat)
    return ds_concat_2d


def concat(  # noqa: PLR0912, PLR0913, PLR0915
    adatas: Collection[AnnData] | Mapping[str, AnnData],
    *,
    axis: Literal["obs", 0, "var", 1] = "obs",
    join: Join_T | Default[Join_T] = Default("inner"),  # noqa: B008
    aligned_axis_key_join: Join_T | None = None,
    merge: StrategiesLiteral | Callable | None = None,
    uns_merge: StrategiesLiteral | Callable | None = None,
    label: str | None = None,
    keys: Collection[Hashable] | None = None,
    index_unique: str | None = None,
    fill_value: Scalar | None = None,
    pairwise: bool = False,
    force_lazy: bool = False,
) -> AnnData:
    """Concatenates AnnData objects along an axis.

    See the :doc:`concatenation <../tutorials/concatenation>` section in the docs for a more in-depth description.

    Params
    ------
    adatas
        The objects to be concatenated. If a Mapping is passed, keys are used for the `keys`
        argument and values are concatenated.
    axis
        Which axis to concatenate along.
    join
        How to align values when concatenating. If "outer", the union of the other axis
        is taken. If "inner", the intersection. See :doc:`concatenation <../tutorials/concatenation>`
        for more.
    aligned_axis_key_join
        How to join keys on the *concatenation axis* itself: columns of `obs`/`var`,
        keys of `obsm`/`obsp` (or `varm`/`varp` when concatenating along `axis="var"`),
        and keys of `layers`. Use "outer" to take the union of these keys, "inner"
        to take the intersection. The off-axis content of each value (e.g. the var
        index of an obsm DataFrame, or the gene axis of a layer) still follows
        `join`. Defaults to `None`, in which case `join` is used for both the
        off-axis index alignment and the on-axis key join (the historical
        behaviour).
    merge
        How elements not aligned to the axis being concatenated along are selected.
        Currently implemented strategies include:

        * `None`: No elements are kept.
        * `"same"`: Elements that are the same in each of the objects.
        * `"unique"`: Elements for which there is only one possible value.
        * `"first"`: The first element seen at each from each position.
        * `"only"`: Elements that show up in only one of the objects.

        For :class:`xarray.Dataset` objects, we use their :func:`xarray.merge` with `override` to stay lazy.
    uns_merge
        How the elements of `.uns` are selected. Uses the same set of strategies as
        the `merge` argument, except applied recursively.
    label
        Column in axis annotation (i.e. `.obs` or `.var`) to place batch information in.
        If it's None, no column is added.
    keys
        Names for each object being added. These values are used for column values for
        `label` or appended to the index if `index_unique` is not `None`. Defaults to
        incrementing integer labels.
    index_unique
        Whether to make the index unique by using the keys. If provided, this
        is the delimiter between "{orig_idx}{index_unique}{key}". When `None`,
        the original indices are kept.
    fill_value
        When `join="outer"`, this is the value that will be used to fill the introduced
        indices. By default, sparse arrays are padded with zeros, while dense arrays and
        DataFrames are padded with missing values.
    pairwise
        Whether pairwise elements along the concatenated dimension should be included.
        This is False by default, since the resulting arrays are often not meaningful.
    force_lazy
        Whether to lazily concatenate elements using dask even when eager concatenation is possible.
        At the moment, this only affects obs/var and elements of obsm/varm that are xarray Datasets.

    Notes
    -----

    .. warning::

        If you use `join='outer'` this fills 0s for sparse data when
        variables are absent in a batch. Use this with care. Dense data is
        filled with `NaN`.

    Examples
    --------

    Preparing example objects

    >>> import anndata as ad, pandas as pd, numpy as np
    >>> from scipy import sparse
    >>> a = ad.AnnData(
    ...     X=sparse.csr_matrix(np.array([[0, 1], [2, 3]])),
    ...     obs=pd.DataFrame({"group": ["a", "b"]}, index=["s1", "s2"]),
    ...     var=pd.DataFrame(index=["var1", "var2"]),
    ...     varm={
    ...         "ones": np.ones((2, 5)),
    ...         "rand": np.random.randn(2, 3),
    ...         "zeros": np.zeros((2, 5)),
    ...     },
    ...     uns={"a": 1, "b": 2, "c": {"c.a": 3, "c.b": 4}},
    ... )
    >>> b = ad.AnnData(
    ...     X=sparse.csr_matrix(np.array([[4, 5, 6], [7, 8, 9]])),
    ...     obs=pd.DataFrame(
    ...         {"group": ["b", "c"], "measure": [1.2, 4.3]}, index=["s3", "s4"]
    ...     ),
    ...     var=pd.DataFrame(index=["var1", "var2", "var3"]),
    ...     varm={"ones": np.ones((3, 5)), "rand": np.random.randn(3, 5)},
    ...     uns={"a": 1, "b": 3, "c": {"c.b": 4}},
    ... )
    >>> c = ad.AnnData(
    ...     X=sparse.csr_matrix(np.array([[10, 11], [12, 13]])),
    ...     obs=pd.DataFrame({"group": ["a", "b"]}, index=["s1", "s2"]),
    ...     var=pd.DataFrame(index=["var3", "var4"]),
    ...     uns={"a": 1, "b": 4, "c": {"c.a": 3, "c.b": 4, "c.c": 5}},
    ... )

    Concatenating along different axes

    >>> ad.concat([a, b]).to_df()
        var1  var2
    s1     0     1
    s2     2     3
    s3     4     5
    s4     7     8
    >>> ad.concat([a, c], axis="var").to_df()
        var1  var2  var3  var4
    s1     0     1    10    11
    s2     2     3    12    13

    Inner and outer joins

    >>> inner = ad.concat([a, b])  # Joining on intersection of variables
    >>> inner
    AnnData object with n_obs × n_vars = 4 × 2
        obs: 'group'
        layers: None (.X)
    >>> (
    ...     inner.obs_names.astype("string"),
    ...     inner.var_names.astype("string"),
    ... )  # doctest: +NORMALIZE_WHITESPACE
    (Index(['s1', 's2', 's3', 's4'], dtype='string'),
    Index(['var1', 'var2'], dtype='string'))
    >>> outer = ad.concat([a, b], join="outer")  # Joining on union of variables
    >>> outer
    AnnData object with n_obs × n_vars = 4 × 3
        obs: 'group', 'measure'
        layers: None (.X)
    >>> outer.var_names.astype("string")
    Index(['var1', 'var2', 'var3'], dtype='string')
    >>> outer.to_df()  # Sparse arrays are padded with zeroes by default
        var1  var2  var3
    s1     0     1     0
    s2     2     3     0
    s3     4     5     6
    s4     7     8     9

    Using the axis’ index instead of its name

    >>> ad.concat([a, b], axis=0).to_df()  # Equivalent to axis="obs"
        var1  var2
    s1     0     1
    s2     2     3
    s3     4     5
    s4     7     8
    >>> ad.concat([a, c], axis=1).to_df()  # Equivalent to axis="var"
        var1  var2  var3  var4
    s1     0     1    10    11
    s2     2     3    12    13

    Keeping track of source objects

    >>> ad.concat({"a": a, "b": b}, label="batch").obs
       group batch
    s1     a     a
    s2     b     a
    s3     b     b
    s4     c     b
    >>> ad.concat([a, b], label="batch", keys=["a", "b"]).obs  # Equivalent to previous
       group batch
    s1     a     a
    s2     b     a
    s3     b     b
    s4     c     b
    >>> ad.concat({"a": a, "b": b}, index_unique="-").obs
         group
    s1-a     a
    s2-a     b
    s3-b     b
    s4-b     c

    Combining values not aligned to axis of concatenation

    >>> ad.concat([a, b], merge="same")
    AnnData object with n_obs × n_vars = 4 × 2
        obs: 'group'
        varm: 'ones'
        layers: None (.X)
    >>> ad.concat([a, b], merge="unique")
    AnnData object with n_obs × n_vars = 4 × 2
        obs: 'group'
        varm: 'ones', 'zeros'
        layers: None (.X)
    >>> ad.concat([a, b], merge="first")
    AnnData object with n_obs × n_vars = 4 × 2
        obs: 'group'
        varm: 'ones', 'rand', 'zeros'
        layers: None (.X)
    >>> ad.concat([a, b], merge="only")
    AnnData object with n_obs × n_vars = 4 × 2
        obs: 'group'
        varm: 'zeros'
        layers: None (.X)

    The same merge strategies can be used for elements in `.uns`

    >>> dict(ad.concat([a, b, c], uns_merge="same").uns)
    {'a': 1, 'c': {'c.b': 4}}
    >>> dict(ad.concat([a, b, c], uns_merge="unique").uns)
    {'a': 1, 'c': {'c.a': 3, 'c.b': 4, 'c.c': 5}}
    >>> dict(ad.concat([a, b, c], uns_merge="only").uns)
    {'c': {'c.c': 5}}
    >>> dict(ad.concat([a, b, c], uns_merge="first").uns)
    {'a': 1, 'b': 2, 'c': {'c.a': 3, 'c.b': 4, 'c.c': 5}}

    `aligned_axis_key_join` controls on-axis key joining (obs columns,
    obsm/obsp keys) independently of the off-axis index `join`. The default
    of `None` falls back to `join`, preserving existing behaviour. To keep
    the union of `var` indices but the intersection of obs columns:

    >>> ad.concat(
    ...     [a, b], join="outer", aligned_axis_key_join="inner"
    ... ).obs.columns.tolist()
    ['group']
    >>> ad.concat([a, b], join="outer").obs.columns.tolist()
    ['group', 'measure']
    """

    from anndata._core.xarray import Dataset2D
    from anndata.compat import xarray as xr

    # Argument normalization
    merge = resolve_merge_strategy(merge)
    uns_merge = resolve_merge_strategy(uns_merge)

    if aligned_axis_key_join is not None and aligned_axis_key_join not in JOIN_OPTIONS:
        msg = (
            f"`aligned_axis_key_join` must be one of 'inner', 'outer', or None, "
            f"got {aligned_axis_key_join!r}"
        )
        raise ValueError(msg)

    if isinstance(adatas, Mapping):
        if keys is not None:
            msg = (
                "Cannot specify categories in both mapping keys and using `keys`. "
                "Only specify this once."
            )
            raise TypeError(msg)
        keys, adatas = list(adatas.keys()), list(adatas.values())
    else:
        adatas = list(adatas)

    if isinstance(join, Default):
        join = join.val
        if (num_xs := sum(a.X is not None for a in adatas)) > 0 and num_xs < len(
            adatas
        ):
            msg = (
                "Some Xs are None and non-explicit join found - Xs will be dropped, which matches the behavior of `layers`."
                "This warning will be removed in the next minor release, 0.14."
                "To silence this warning pass in an explicit `join` parameter."
            )
            warn(msg, UserWarning)

    # Resolve the on-axis key join. When aligned_axis_key_join is None, the
    # historical behaviour applies and `join` controls both off-axis index
    # alignment and on-axis key joining. When set, it overrides the on-axis
    # key joining for obs/obsm/obsp (or var/varm/varp when axis="var").
    # Resolved after the `Default` unwrap above so `aligned_join` is always
    # a plain string.
    aligned_join = aligned_axis_key_join if aligned_axis_key_join is not None else join

    if keys is None:
        keys = np.arange(len(adatas)).astype(str)

    axis, axis_name = _resolve_axis(axis)
    alt_axis, alt_axis_name = _resolve_axis("var" if axis == 0 else "obs")

    # Label column
    label_col = pd.Categorical.from_codes(
        np.repeat(np.arange(len(adatas)), [a.shape[axis] for a in adatas]),
        categories=pd.Index(keys),
    )

    # Combining indexes
    concat_indices = pd.concat(
        [axis_indices(a, axis=axis).to_series() for a in adatas], ignore_index=True
    )
    if index_unique is not None:
        concat_indices = concat_indices.str.cat(
            list(label_col.map(str, na_action="ignore")), sep=index_unique
        )
    concat_indices = pd.Index(concat_indices)

    alt_indices = merge_indices(
        [axis_indices(a, axis=alt_axis) for a in adatas], join=join
    )
    reindexers = [
        gen_reindexer(alt_indices, axis_indices(a, axis=alt_axis)) for a in adatas
    ]

    # Annotation for concatenation axis
    check_combinable_cols(
        [getattr(a, axis_name).columns for a in adatas], join=aligned_join
    )
    annotations = [getattr(a, axis_name) for a in adatas]
    are_any_annotations_dataframes = any(
        isinstance(a, pd.DataFrame) for a in annotations
    )
    concat_annot: pd.DataFrame | Dataset2D
    if are_any_annotations_dataframes:
        annotations_in_memory = (
            to_memory(a) if isinstance(a, Dataset2D) else a for a in annotations
        )
        concat_annot = pd.concat(
            unify_dtypes(annotations_in_memory),
            join=aligned_join,
            ignore_index=True,
        )
        concat_annot.index = concat_indices
    else:
        concat_annot = concat_dataset2d_on_annot_axis(
            annotations,
            aligned_join,
            force_lazy=force_lazy,
            concat_indices=concat_indices,
        )
    if label is not None:
        concat_annot[label] = label_col

    # Annotation for other axis
    alt_annotations = [getattr(a, alt_axis_name) for a in adatas]
    are_any_alt_annotations_dataframes = any(
        isinstance(a, pd.DataFrame) for a in alt_annotations
    )
    alt_annot: pd.DataFrame | Dataset2D
    if are_any_alt_annotations_dataframes:
        alt_annotations_in_memory = [
            to_memory(a) if isinstance(a, Dataset2D) else a for a in alt_annotations
        ]
        alt_annot = merge_dataframes(alt_annotations_in_memory, alt_indices, merge)
    else:
        # TODO: figure out mapping of our merge to theirs instead of just taking first, although this appears to be
        # the only "lazy" setting so I'm not sure we really want that.
        # Because of xarray's merge upcasting, it's safest to simply assume that all dtypes are objects.
        annotations_with_only_dask = list(
            make_xarray_extension_dtypes_dask(
                alt_annotations, use_only_object_dtype=True
            )
        )
        for a in annotations_with_only_dask:
            if a.true_index_dim != a.index_dim:
                a.index = a.true_index
        datasets_to_merge = [
            a.ds.rename({a.true_index_dim: DS_MERGE_DUMMY_INDEX_NAME})
            for a in annotations_with_only_dask
        ]
        alt_annot = Dataset2D(xr.merge(datasets_to_merge, join=join, compat="override"))

    if join == "inner":
        concat_aligned_mapping = inner_concat_aligned_mapping
    elif join == "outer":
        concat_aligned_mapping = partial(
            outer_concat_aligned_mapping, fill_value=fill_value
        )
    else:
        msg = f"{join=} should have been validated above by pd.concat"
        raise AssertionError(msg)

    if aligned_join == "inner":
        aligned_join_keys = intersect_keys
    elif aligned_join == "outer":
        aligned_join_keys = union_keys
    else:
        msg = f"{aligned_join=} should have been validated"
        raise AssertionError(msg)

    layer_mappings = [a.layers for a in adatas]
    layers = concat_aligned_mapping(
        layer_mappings,
        axis=axis,
        reindexers=reindexers,
        keys=aligned_join_keys(layer_mappings),
    )

    obsm_mappings = [getattr(a, f"{axis_name}m") for a in adatas]
    concat_mapping = concat_aligned_mapping(
        obsm_mappings,
        axis=axis,
        concat_axis=0,
        index=concat_indices,
        force_lazy=force_lazy,
        keys=aligned_join_keys(obsm_mappings),
    )
    if pairwise:
        concat_pairwise = concat_pairwise_mapping(
            mappings=[getattr(a, f"{axis_name}p") for a in adatas],
            shapes=[a.shape[axis] for a in adatas],
            join_keys=aligned_join_keys,
        )
    else:
        concat_pairwise = {}

    # TODO: Reindex lazily, so we don't have to make those copies until we're sure we need the element
    alt_mapping = merge(
        [
            {k: r(v, axis=0) for k, v in getattr(a, f"{alt_axis_name}m").items()}
            for r, a in zip(reindexers, adatas, strict=True)
        ],
    )
    alt_pairwise = merge([
        {k: r(r(v, axis=0), axis=1) for k, v in getattr(a, f"{alt_axis_name}p").items()}
        for r, a in zip(reindexers, adatas, strict=True)
    ])
    uns = uns_merge([a.uns for a in adatas])

    raw = None
    raws = _all_raws(adatas)
    if raws is not None:
        raw = concat(
            [
                AnnData(
                    X=a_raw.X,
                    obs=pd.DataFrame(index=a.obs_names),
                    var=a_raw.var,
                    varm=a_raw.varm,
                )
                for a, a_raw in zip(adatas, raws, strict=True)
            ],
            join=join,
            aligned_axis_key_join=aligned_axis_key_join,
            label=label,
            keys=keys,
            index_unique=index_unique,
            fill_value=fill_value,
            axis=axis,
        )
    elif any(a.raw is not None for a in adatas):
        msg = (
            "Only some AnnData objects have `.raw` attribute, "
            "not concatenating `.raw` attributes."
        )
        warn(msg, UserWarning)
    return AnnData(**{
        "layers": layers,
        axis_name: concat_annot,
        alt_axis_name: alt_annot,
        f"{axis_name}m": concat_mapping,
        f"{alt_axis_name}m": alt_mapping,
        f"{axis_name}p": concat_pairwise,
        f"{alt_axis_name}p": alt_pairwise,
        "uns": uns,
        "raw": raw,
    })

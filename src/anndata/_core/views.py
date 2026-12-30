from __future__ import annotations

from contextlib import contextmanager
from copy import deepcopy
from functools import partial, reduce, singledispatch
from importlib.util import find_spec
from typing import TYPE_CHECKING, Literal, overload

import numpy as np
import pandas as pd
from pandas.api.types import is_bool_dtype
from scipy import sparse

from anndata._warnings import ImplicitModificationWarning
from anndata.types import SupportsArrayApiBase

from .._settings import settings
from ..compat import (
    AwkArray,
    CupyArray,
    CupyCSCMatrix,
    CupyCSRMatrix,
    DaskArray,
    IndexManager,
    ZappyArray,
    has_xp,
    has_xp_base,
    known_dim,
    pandas_no_chained_assignment_warning,
)
from ..utils import warn
from .access import ElementRef
from .xarray import Dataset2D

if TYPE_CHECKING:
    from collections.abc import Callable, Hashable, Iterable
    from typing import ClassVar

    from numpy.typing import ArrayLike, NDArray

    from anndata import AnnData

    from ..typing import _Index1DNorm


@contextmanager
def view_update(adata_view: AnnData, attr_name: str, keys: tuple[str, ...]):
    """Context manager for updating a view of an AnnData object.

    Contains logic for "actualizing" a view. Yields the object to be modified in-place.

    Parameters
    ----------
    adata_view
        A view of an AnnData
    attr_name
        Name of the attribute being updated
    keys
        Keys to the attribute being updated

    Yields
    ------

    `adata.attr[key1][key2][keyn]...`
    """
    new = adata_view.copy()
    attr = getattr(new, attr_name)
    container = reduce(lambda d, k: d[k], keys, attr)
    yield container
    adata_view._init_as_actual(new)


if TYPE_CHECKING:

    class _SupportsSetItem:
        def __setitem__(self, key: object, value: object) -> None: ...

else:
    _SupportsSetItem = object


type ViewArgs = tuple["AnnData", str] | tuple["AnnData", str, tuple[str | None, ...]]
"""`ElementRef` args; its `keys` defaults to `()`."""


class _SetItemMixin(_SupportsSetItem):
    """\
    Class which (when values are being set) lets their parent AnnData view know,
    so it can make a copy of itself.
    This implements copy-on-modify semantics for views of AnnData objects.
    """

    _view_args: ElementRef | None

    def __setitem__(self, key: object, value: object) -> None:
        if self._view_args is None:
            super().__setitem__(key, value)
        else:
            msg = (
                f"Trying to modify attribute `.{self._view_args.attrname}` of view, "
                "initializing view as actual."
            )
            warn(msg, ImplicitModificationWarning)
            with view_update(*self._view_args) as container:
                container[key] = value


class _ViewMixin(_SetItemMixin):
    def __init__(
        self,
        *args,
        view_args: ViewArgs | None = None,
        **kwargs,
    ):
        if view_args is not None:
            view_args = ElementRef(*view_args)
        self._view_args = view_args
        super().__init__(*args, **kwargs)

    # TODO: This makes `deepcopy(obj)` return `obj._view_args.parent._adata_ref`, fix it
    def __deepcopy__(self, memo):
        parent, attrname, _keys = self._view_args
        return deepcopy(getattr(parent._adata_ref, attrname))


_UFuncMethod = Literal["__call__", "reduce", "reduceat", "accumulate", "outer", "at"]


class ArrayView(_SetItemMixin, np.ndarray):
    def __new__(
        cls,
        input_array: ArrayLike,
        view_args: ViewArgs | None = None,
    ):
        arr = np.asanyarray(input_array).view(cls)

        if view_args is not None:
            view_args = ElementRef(*view_args)
        arr._view_args = view_args
        return arr

    def __array_finalize__(self, obj: np.ndarray | None):
        if obj is not None:
            self._view_args = getattr(obj, "_view_args", None)

    def __array_ufunc__(
        self: ArrayView,
        ufunc: np.ufunc,
        method: _UFuncMethod,
        *inputs,
        out: tuple[np.ndarray, ...] | None = None,
        **kwargs,
    ) -> np.ndarray | np.generic | tuple[np.ndarray | np.generic, ...]:
        """Makes numpy ufuncs convert all instances of views to plain arrays.

        Since inputs and outputs are converted, results are already plain arrays
        (or numpy scalars, e.g. for reductions).

        See https://numpy.org/devdocs/user/basics.subclassing.html#array-ufunc-for-ufuncs
        """

        def convert_all(arrs: Iterable[np.ndarray]) -> Iterable[np.ndarray]:
            return (
                arr.view(np.ndarray) if isinstance(arr, ArrayView) else arr
                for arr in arrs
            )

        if out is not None:
            out = tuple(convert_all(out))
        return super().__array_ufunc__(
            ufunc, method, *convert_all(inputs), out=out, **kwargs
        )

    def __array_function__(
        self: ArrayView,
        func: Callable[..., object],
        types: tuple[type, ...],
        args: tuple[object, ...],
        kwargs: dict[str, object],
    ) -> object:
        """Makes numpy functions convert all instances of views to plain arrays.

        See https://numpy.org/neps/nep-0018-array-function-protocol.html
        """

        def convert(obj: object) -> object:
            if isinstance(obj, ArrayView):
                return obj.view(np.ndarray)
            if isinstance(obj, tuple):
                return tuple(convert(x) for x in obj)
            if isinstance(obj, list):
                return [convert(x) for x in obj]
            if isinstance(obj, dict):
                return {k: convert(v) for k, v in obj.items()}
            return obj

        return func(*convert(args), **convert(kwargs))

    def keys(self) -> tuple[str, ...]:
        # it’s a structured array
        return self.dtype.names or ()

    def copy(  # ty: ignore[incompatible-method-override]  # copying a view deliberately returns the non-view base class
        self, order: Literal["K", "A", "C", "F"] | None = "C"
    ) -> np.ndarray:
        # we want a conventional array
        return np.array(self, order=order)

    def toarray(self) -> np.ndarray:
        return self.copy()


# Extends DaskArray
# Calls parent __new__ constructor since
# even calling astype on a dask array
# needs a .compute() call to actually happen.
# So no construction by view casting like ArrayView
class DaskArrayView(_SetItemMixin, DaskArray):
    def __new__(
        cls,
        input_array: DaskArray,
        view_args: ViewArgs | None = None,
    ):
        arr = super().__new__(
            cls,
            dask=input_array.dask,
            name=input_array.name,
            chunks=input_array.chunks,
            dtype=input_array.dtype,
            meta=input_array._meta,
            shape=input_array.shape,
        )
        if view_args is not None:
            view_args = ElementRef(*view_args)
        arr._view_args = view_args

        return arr

    def __array_finalize__(self, obj: DaskArray | None):
        if obj is not None:
            self._view_args = getattr(obj, "_view_args", None)

    def keys(self) -> tuple[str, ...]:
        # it’s a structured array
        return self.dtype.names or ()


# Unlike array views, SparseCSRMatrixView and SparseCSCMatrixView
# do not propagate through subsetting.
#
# Each `copy` below returns the unwrapped type rather than `Self`, which is what
# https://github.com/scverse/anndata/issues/656 asks for and what
# `test_deepcopy_subset` checks. scipy declares `copy() -> Self`, so these are
# genuine Liskov violations that cannot be expressed — hence the ignores.
class SparseCSRMatrixView(_ViewMixin, sparse.csr_matrix):
    def copy(self) -> sparse.csr_matrix:  # ty: ignore[incompatible-method-override]  # copying a view deliberately returns the non-view base class
        return sparse.csr_matrix(self).copy()


class SparseCSCMatrixView(_ViewMixin, sparse.csc_matrix):
    def copy(self) -> sparse.csc_matrix:  # ty: ignore[incompatible-method-override]  # copying a view deliberately returns the non-view base class
        return sparse.csc_matrix(self).copy()


class SparseCSRArrayView(_ViewMixin, sparse.csr_array):
    def copy(self) -> sparse.csr_array:  # ty: ignore[incompatible-method-override]  # copying a view deliberately returns the non-view base class
        return sparse.csr_array(self).copy()


class SparseCSCArrayView(_ViewMixin, sparse.csc_array):
    def copy(self) -> sparse.csc_array:  # ty: ignore[incompatible-method-override]  # copying a view deliberately returns the non-view base class
        return sparse.csc_array(self).copy()


class CupySparseCSRView(_ViewMixin, CupyCSRMatrix):  # ty: ignore[lost-keyword-for-regular-parameter]  # bases name `__setitem__`’s parameters differently; nobody passes them by keyword
    def copy(self) -> CupyCSRMatrix:  # ty: ignore[incompatible-method-override]  # copying a view deliberately returns the non-view base class
        return CupyCSRMatrix(self).copy()


class CupySparseCSCView(_ViewMixin, CupyCSCMatrix):  # ty: ignore[lost-keyword-for-regular-parameter]  # bases name `__setitem__`’s parameters differently; nobody passes them by keyword
    def copy(self) -> CupyCSCMatrix:  # ty: ignore[incompatible-method-override]  # copying a view deliberately returns the non-view base class
        return CupyCSCMatrix(self).copy()


class CupyArrayView(_ViewMixin, CupyArray):  # ty: ignore[lost-keyword-for-regular-parameter]  # bases name `__setitem__`’s parameters differently; nobody passes them by keyword
    def __new__(
        cls,
        input_array: ArrayLike,
        view_args: ViewArgs | None = None,
    ):
        import cupy as cp

        arr = cp.asarray(input_array).view(type=cls)

        if view_args is not None:
            view_args = ElementRef(*view_args)
        arr._view_args = view_args
        return arr

    def copy(self, order: Literal["C", "F", "A", "K"] = "C") -> CupyArray:
        import cupy as cp

        return cp.array(self).copy(order)


class DictView(_ViewMixin, dict):
    pass


class DataFrameView(_ViewMixin, pd.DataFrame):
    _metadata: ClassVar = ["_view_args"]

    def drop(self, *args, inplace: bool = False, **kw):
        """Drop labels, as :meth:`pandas.DataFrame.drop` does.

        Dropping in place initializes the parent view as an actual `AnnData`.
        """
        if not inplace:
            return self.copy().drop(*args, **kw)
        if self._view_args is None:
            super().drop(*args, inplace=True, **kw)  # noqa: PD002
            return
        with view_update(*self._view_args) as df:
            df.drop(*args, inplace=True, **kw)  # noqa: PD002

    def __setattr__(self, key: str, value: object) -> None:
        if key == "index" and self._view_args is not None:
            msg = (
                f"Trying to modify {key} of attribute `.{self._view_args.attrname}` of view, "
                "initializing view as actual."
            )
            warn(msg, ImplicitModificationWarning)
            with view_update(*self._view_args) as container:
                setattr(container, key, value)
        else:
            super().__setattr__(key, value)


# `singledispatch` can’t carry the overloads, so they live on this thin wrapper
@overload
def as_view(obj: np.ndarray, view_args: ViewArgs, /) -> ArrayView: ...
@overload
def as_view(obj: DaskArray, view_args: ViewArgs, /) -> DaskArrayView: ...
@overload
def as_view(
    obj: pd.DataFrame,
    view_args: ViewArgs,
    /,
    *,
    remove_unused_categories: bool | None = None,
) -> DataFrameView: ...
@overload
def as_view(
    obj: Dataset2D,
    view_args: ViewArgs,
    /,
    *,
    remove_unused_categories: bool | None = None,
) -> Dataset2D: ...
@overload
def as_view(obj: sparse.csr_matrix, view_args: ViewArgs, /) -> SparseCSRMatrixView: ...
@overload
def as_view(obj: sparse.csc_matrix, view_args: ViewArgs, /) -> SparseCSCMatrixView: ...
@overload
def as_view(obj: sparse.csr_array, view_args: ViewArgs, /) -> SparseCSRArrayView: ...
@overload
def as_view(obj: sparse.csc_array, view_args: ViewArgs, /) -> SparseCSCArrayView: ...
@overload
def as_view(obj: dict, view_args: ViewArgs, /) -> DictView: ...
@overload
def as_view(obj: CupyArray, view_args: ViewArgs, /) -> CupyArrayView: ...
@overload
def as_view(obj: CupyCSRMatrix, view_args: ViewArgs, /) -> CupySparseCSRView: ...
@overload
def as_view(obj: CupyCSCMatrix, view_args: ViewArgs, /) -> CupySparseCSCView: ...
@overload
def as_view[T](obj: T, view_args: ViewArgs, /) -> T: ...
def as_view(obj: object, view_args: ViewArgs, /, **kwargs: bool | None) -> object:
    return _as_view_dispatch(obj, view_args, **kwargs)


@singledispatch
def _as_view_dispatch(obj: object, view_args: ViewArgs, /) -> object:
    if has_xp_base(obj):
        # TODO: Determine if we need some sort of specific view object for array-api, or some sort of wrapper that just warns loudly?
        # Likely not - we will just make it clear that any view-specific behavior is offloaded onto the array-api.
        # You should NOT update views.
        return obj
    else:  # pragma: no cover
        msg = f"No view type has been registered for {type(obj)}"
        raise NotImplementedError(msg)


def remove_unused_categories(df: pd.DataFrame, col: Hashable) -> None:
    """Remove unused categories of a categorical column in place.

    Checking usage with :func:`numpy.bincount` first is much faster than always calling
    :meth:`pandas.Series.cat.remove_unused_categories`, which sorts all codes.
    """
    # use the array directly: `.cat.codes` would build a new Series, which costs as much as the check
    cat: pd.Categorical = df[col].array
    # shift by 1 to count missing values (code -1) separately
    counts = np.bincount(cat.codes + 1, minlength=len(cat.categories) + 1)
    if counts[1:].all():
        return
    with pandas_no_chained_assignment_warning():
        df[col] = df[col].cat.remove_unused_categories()


@_as_view_dispatch.register
def as_view_df(
    df: pd.DataFrame,
    view_args: ViewArgs,
    /,
    *,
    remove_unused_categories: bool | None = None,
) -> DataFrameView:
    if remove_unused_categories is None:
        remove_unused_categories = settings.remove_unused_categories
    if remove_unused_categories:
        from .views import remove_unused_categories as ruc  # shadowed above

        for col in df.columns:
            if isinstance(df[col].dtype, pd.CategoricalDtype):
                ruc(df, col)
    return DataFrameView(df, view_args=view_args)  # ty: ignore[no-matching-overload]  # pandas-stubs type `DataFrame.__new__`, which doesn’t know subclasses’ `__init__` parameters


def _as_view_wrap[T](
    obj: object, view_args: ViewArgs, /, *, view_cls: Callable[..., T]
) -> T:
    return view_cls(obj, view_args=view_args)


for _cls, _view_cls in [
    (np.ndarray, ArrayView),
    (DaskArray, DaskArrayView),
    (sparse.csr_matrix, SparseCSRMatrixView),
    (sparse.csc_matrix, SparseCSCMatrixView),
    (sparse.csr_array, SparseCSRArrayView),
    (sparse.csc_array, SparseCSCArrayView),
    (dict, DictView),
    (CupyArray, CupyArrayView),
    (CupyCSRMatrix, CupySparseCSRView),
    (CupyCSCMatrix, CupySparseCSCView),
]:
    _as_view_dispatch.register(_cls, partial(_as_view_wrap, view_cls=_view_cls))


# Previous code says ZappyArray works as view, but as far as I can tell they’re immutable.
# `Dataset2D` gets `remove_unused_categories` like `pd.DataFrame`, but ignores it.
for _cls in [ZappyArray, Dataset2D]:
    _as_view_dispatch.register(_cls, lambda obj, view_args, /, **_: obj)


if find_spec("awkward") or TYPE_CHECKING:
    import weakref

    from ..compat import awkward as ak

    # Registry to store weak references from AwkwardArrayViews to their parent AnnData container
    _registry: weakref.WeakValueDictionary[str, AnnData] = weakref.WeakValueDictionary()
    _PARAM_NAME = "_view_args"

    class AwkwardArrayView(_ViewMixin, AwkArray):  # ty: ignore[lost-keyword-for-regular-parameter]  # bases name `__setitem__`’s parameters differently; nobody passes them by keyword
        @property
        def _view_args(self):
            """Override _view_args to retrieve the values from awkward arrays parameters.

            Awkward arrays cannot be subclassed like other python objects. Instead subclasses need
            to be attached as "behavior". These "behaviors" cannot take any additional parameters (as we do
            for other data types to store `_view_args`). Therefore, we need to store `_view_args` using awkward's
            parameter mechanism. These parameters need to be json-serializable, which is why we can't store
            ElementRef directly, but need to replace the reference to the parent AnnDataView container with a weak
            reference.
            """
            parent_key, attrname, keys = self.layout.parameter(_PARAM_NAME)
            parent = _registry[parent_key]
            return ElementRef(parent, attrname, keys)

        def __copy__(self) -> AwkArray:
            """
            Turn the AwkwardArrayView into an actual AwkwardArray with no special behavior.

            Need to override __copy__ instead of `.copy()` as awkward arrays don't implement `.copy()`
            and are copied using python's standard copy mechanism in `aligned_mapping.py`.
            """
            array = self
            # makes a shallow copy and removes the reference to the original AnnData object
            array = ak.with_parameter(self, _PARAM_NAME, None)
            array = ak.with_parameter(array, "__list__", None)
            return array

    @_as_view_dispatch.register
    def as_view_awkarray(array: AwkArray, view_args: ViewArgs, /) -> AwkArray:
        parent, attrname, keys = ElementRef(*view_args)  # ty: ignore[invalid-argument-type]  # https://github.com/astral-sh/ty/issues/5278
        parent_key = f"target-{id(parent)}"
        _registry[parent_key] = parent
        # TODO: See https://github.com/scverse/anndata/pull/647#discussion_r963494798_ for more details and
        # possible strategies to stack behaviors.
        # A better solution might be based on xarray-style "attrs", once this is implemented
        # https://github.com/scikit-hep/awkward/issues/1391#issuecomment-1412297114
        if type(array).__name__ != "Array":
            msg = (
                "Cannot create a view of an awkward array with __array__ parameter. "
                "Please open an issue in the AnnData repo and describe your use-case."
            )
            raise NotImplementedError(msg)
        array = ak.with_parameter(array, _PARAM_NAME, (parent_key, attrname, keys))
        array = ak.with_parameter(array, "__list__", "AwkwardArrayView")
        return array

    ak.behavior["AwkwardArrayView"] = AwkwardArrayView

else:

    class AwkwardArrayView:
        pass


def _resolve_idxs(
    old: tuple[_Index1DNorm[IndexManager], _Index1DNorm[IndexManager]],
    new: tuple[_Index1DNorm[IndexManager], _Index1DNorm[IndexManager]],
    adata: AnnData,
) -> tuple[_Index1DNorm[IndexManager], _Index1DNorm[IndexManager]]:
    o, v = (_resolve_idx(old[i], new[i], adata.shape[i]) for i in (0, 1))
    return o, v


@singledispatch
def _resolve_idx(
    old: _Index1DNorm[IndexManager], new: _Index1DNorm[IndexManager], l: int
) -> _Index1DNorm[IndexManager]:
    msg = f"Unrecognized indexer of type {type(old)}"
    raise TypeError(msg)


@_resolve_idx.register(SupportsArrayApiBase)
def _resolve_idx_array_api(
    old: SupportsArrayApiBase, new: _Index1DNorm[IndexManager], l: int
) -> SupportsArrayApiBase:
    xp = old.__array_namespace__()

    # handle slice indexing by converting to array indices
    if isinstance(new, slice):
        new = xp.arange(*new.indices(known_dim(old.shape[0])))
    if not has_xp_base(new):  # pragma: no cover
        msg = "New indexer must have array api compatibility"
        raise RuntimeError(msg)

    if (new_xp := new.__array_namespace__()) is not xp:
        msg = f"Cannot resolve indices when the old indexer and new indexer are not the same array-api compatible type. old: {xp}, new: {new_xp}"
        raise RuntimeError(msg)
    if xp.isdtype(old.dtype, "bool"):
        if xp.isdtype(new.dtype, "bool"):
            n = known_dim(old.shape[0])
            selected = xp.nonzero(old)[0][new]  # ty: ignore[invalid-argument-type]  # https://github.com/data-apis/array-api-compat/issues/485
            return xp.any(
                xp.arange(n)[:, None] == selected[None, :],
                axis=1,
            )
        old = xp.nonzero(old)[0]  # ty: ignore[invalid-argument-type]  # https://github.com/data-apis/array-api-compat/issues/485
    return old[new]  # ty: ignore[invalid-argument-type]  # https://github.com/data-apis/array-api-compat/issues/485


@_resolve_idx.register(np.ndarray)
def _resolve_idx_ndarray(
    old: NDArray[np.bool] | NDArray[np.integer],
    new: _Index1DNorm[IndexManager],
    l: int,
) -> NDArray[np.bool] | NDArray[np.integer]:
    if not isinstance(new, slice | np.ndarray):
        # `old` is a numpy index, so the resolved index has to be one, too
        new = np.asarray(new)
    if not isinstance(new, slice) and is_bool_dtype(old) and is_bool_dtype(new):
        mask_new = np.zeros_like(old)
        mask_new[np.flatnonzero(old)[new]] = True
        return mask_new
    if is_bool_dtype(old):
        old = np.flatnonzero(old)
    return old[new]


@_resolve_idx.register(slice)
def _resolve_idx_slice(
    old: slice, new: _Index1DNorm[IndexManager], l: int
) -> slice | NDArray[np.integer]:
    if isinstance(new, slice):
        return _resolve_idx_slice_slice(old, new, l)
    if not isinstance(new, np.ndarray):
        # `old` resolves to a numpy index, so the resolved index has to be one, too
        new = np.asarray(new)
    return np.arange(*old.indices(l))[new]


def _resolve_idx_slice_slice(old: slice, new: slice, l: int) -> slice:
    r = range(*old.indices(l))[new]
    # Convert back to slice
    stop: int | None = r.stop
    if len(r) == 0:
        stop = r.start
    elif r.stop < 0:
        stop = None
    return slice(r.start, stop, r.step)


@_resolve_idx.register(IndexManager)
def _resolve_idx_index_manager(
    old: IndexManager, new: _Index1DNorm[IndexManager], l: int
) -> _Index1DNorm[IndexManager]:
    """Resolve indices when old is an IndexManager.

    If new is an array-api array, use get_for_array to get a matching
    index and resolve with the array-api implementation. Device mismatch
    raises an error.
    """
    old_arr = old.get_for_array(new) if has_xp(new) else old.get_default()
    resolved = _resolve_idx(old_arr, new, l)
    return IndexManager.from_array(resolved) if has_xp(resolved) else resolved

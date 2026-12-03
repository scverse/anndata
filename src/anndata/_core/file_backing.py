from __future__ import annotations

import weakref
from collections.abc import Mapping
from functools import singledispatch
from pathlib import Path, PurePosixPath
from typing import TYPE_CHECKING

import h5py
import zarr

from ..compat import AwkArray, DaskArray
from .sparse_dataset import BaseCompressedSparseDataset
from .xarray import Dataset2D

if TYPE_CHECKING:
    from collections.abc import Iterator
    from os import PathLike
    from typing import Literal

    from .._types import _ArrayStorageType
    from . import anndata


class AnnDataFileManager:
    """Backing file manager for AnnData."""

    def __init__(
        self,
        adata: anndata.AnnData,
        file_name: PathLike[str] | str | None = None,
        file_mode: Literal["r", "r+"] | None = None,
        file_obj: h5py.File | None = None,
    ):
        if file_obj is not None and (file_name is not None or file_mode is not None):
            msg = "Cannot provide both a h5py.File and the name and/or mode arguments to constructor"
            raise ValueError(msg)
        self._adata_ref = weakref.ref(adata)
        self._file: h5py.File | None
        if file_obj is not None:
            self.filename = filename(file_obj)
            self._filemode = file_obj.mode
            self._file = file_obj
        else:
            self.filename = file_name
            self._filemode = file_mode
            self._file = file_obj
            if file_name and not self._file:
                self.open()

    def __getstate__(self):
        state = self.__dict__.copy()
        state["_adata_ref"] = state["_adata_ref"]()
        return state

    def __setstate__(self, state):
        self.__dict__ = state.copy()
        self.__dict__["_adata_ref"] = weakref.ref(state["_adata_ref"])

    @property
    def _adata(self):
        return self._adata_ref()

    def __repr__(self) -> str:
        if self.filename is None:
            return "Backing file manager: no file is set."
        else:
            return f"Backing file manager of file {self.filename}."

    @property
    def _open_file(self) -> h5py.File:
        if self._file is None:
            msg = "Backing file is not open."
            raise RuntimeError(msg)
        return self._file

    def __contains__(self, x) -> bool:
        return x in self._open_file

    def __iter__(self) -> Iterator[str]:
        return iter(self._open_file)

    def __getitem__(
        self, key: str
    ) -> h5py.Group | h5py.Dataset | BaseCompressedSparseDataset:
        return self._open_file[key]

    def __setitem__(
        self,
        key: str,
        value: h5py.Group | h5py.Dataset | BaseCompressedSparseDataset,
    ):
        self._open_file[key] = value

    def __delitem__(self, key: str):
        del self._open_file[key]

    @property
    def filename(self) -> Path | None:
        return self._filename

    @filename.setter
    def filename(self, file_name: PathLike[str] | str | None):
        self._filename = None if file_name is None else Path(file_name)

    def open(
        self,
        file_name: PathLike[str] | str | None = None,
        filemode: Literal["r", "r+"] | None = None,
    ):
        if file_name is not None:
            self.filename = file_name
        if filemode is not None:
            self._filemode = filemode
        if self.filename is None:
            msg = "Cannot open backing file if backing not initialized."
            raise ValueError(msg)
        self._file = h5py.File(self.filename, self._filemode)

    def close(self) -> None:
        """Close the backing file, remember filename, do *not* change to memory mode."""
        if self._file is not None:
            self._file.close()

    def _to_memory_mode(self):
        """Close the backing file, forget filename, *do* change to memory mode."""
        adata = self._adata
        adata.X = adata.X[()]
        raw = adata.raw
        if raw is not None:
            # Unlike `.X`, the contents of `.raw` are not held in memory
            # while the object is backed, so they must be loaded before the
            # backing file is closed or they would be lost.
            raw_args = dict(X=to_memory(raw.X), var=raw.var, varm=raw.varm)
        self._file.close()
        self._file = None
        self._filename = None
        if raw is not None:
            from .raw import Raw

            adata._raw = Raw(adata, **raw_args)

    @property
    def is_open(self) -> bool:
        """State of backing file."""
        if self._file is None:
            return False
        # try accessing the id attribute to see if the file is open
        return bool(self._file.id)


@singledispatch
def to_memory(x, *, copy: bool = False):
    """Permissivley convert objects to in-memory representation.

    If they already are in-memory, (or are just unrecognized) pass a copy through.
    """
    if copy and hasattr(x, "copy"):
        return x.copy()
    else:
        return x


@to_memory.register(zarr.Array)
@to_memory.register(h5py.Dataset)
def _(x: _ArrayStorageType, *, copy: bool = False):
    return x[...]


@to_memory.register(BaseCompressedSparseDataset)
def _(x: BaseCompressedSparseDataset, *, copy: bool = False):
    return x.to_memory()


@to_memory.register(DaskArray)
def _(x: DaskArray, *, copy: bool = False):
    return x.compute()


@to_memory.register(Mapping)
def _(x: Mapping[str, object], *, copy: bool = False):
    return {k: to_memory(v, copy=copy) for k, v in x.items()}


@to_memory.register(AwkArray)
def _(x: AwkArray, *, copy: bool = False):
    from copy import copy as _copy

    if copy:
        return _copy(x)
    else:
        return x


@to_memory.register(Dataset2D)
def _(x: Dataset2D, *, copy: bool = False):
    return x.to_memory(copy=copy)


@singledispatch
def filename(x: h5py.Group | h5py.Dataset) -> str:
    return x.file.filename


@singledispatch
def get_elem_name(x):
    msg = f"Not implemented for {type(x)}"
    raise NotImplementedError(msg)


@get_elem_name.register(h5py.Group)
def _(x):
    return x.name


@get_elem_name.register(zarr.Group)
def _(x):
    return PurePosixPath(x.path).name

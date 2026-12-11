"""Tests for :class:`anndata.WriteCompat` and the `compat` write argument."""

from __future__ import annotations

from importlib.util import find_spec
from itertools import pairwise
from typing import TYPE_CHECKING, cast, get_args

import h5py
import numpy as np
import pandas as pd
import pytest
import zarr
import zarr.storage

import anndata as ad
from anndata._io.specs.registry import IORegistryError, read_elem_partial
from anndata.acc import A, AdAcc, AdRef
from anndata.experimental.backed import Dataset2D

if TYPE_CHECKING:
    from collections.abc import Mapping
    from pathlib import Path
    from typing import Any, Literal

    from zarr.storage import MemoryStore

    from anndata.acc import RefAcc
    from anndata.experimental import IOSpec, StorageType, Write
    from anndata.typing import RWAble


needs_xarray = pytest.mark.skipif(
    not find_spec("xarray"), reason="xarray not installed"
)


def test_profile_features() -> None:
    profiles = list(ad.WriteCompat)
    # each profile keeps every feature of the one before
    for old, new in pairwise(profiles):
        assert old.features in new.features
    assert profiles[-1].features == ~ad.WriteFeatures(0), "newest profile has all"
    assert ad.WriteFeatures.ACCESSOR not in ad.WriteCompat.V0_13.features


def test_literal_matches_enum() -> None:
    assert get_args(ad.WriteCompatStr.__value__) == tuple(
        str(c) for c in ad.WriteCompat
    )


def test_default_is_alias() -> None:
    assert ad.WriteCompat.DEFAULT in ad.WriteCompat
    assert "DEFAULT" not in {c.name for c in ad.WriteCompat}


def test_takes_str() -> None:
    assert ad.WriteCompat("0.13") is ad.WriteCompat.V0_13
    # this anndata version can’t write anything older than 0.13
    with pytest.raises(ValueError, match=r"0\.12"):
        ad.AnnData().unwriteable(compat="0.12")  # ty: ignore[invalid-argument-type]  # deliberately invalid


def test_accessor_needs_0_14(
    diskfmt_store: Path | MemoryStore, diskfmt: Literal["h5ad", "zarr"]
) -> None:
    """Accessors are refused before 0.14."""
    adata = ad.AnnData(shape=(3, 4), uns={"v": A.obsm["pca"][0]})
    assert adata.unwriteable()
    assert not adata.unwriteable(compat="0.14")
    assert not adata.unwriteable(compat=ad.WriteFeatures.ACCESSOR)
    with pytest.raises(IORegistryError, match=r'Pass `compat="0.14"`'):
        getattr(adata, f"write_{diskfmt}")(diskfmt_store)


def test_accessor_subclass_unwriteable() -> None:
    """Subclasses from packages without an `anndata.acc` entry point can’t be written."""

    class MyRef(AdRef): ...

    adata = ad.AnnData(shape=(3, 4), uns={"r": AdAcc(ref_class=MyRef).obsm["pca"][0]})
    assert adata.unwriteable(compat="0.14")


@pytest.mark.parametrize("acc", [A.obs, A], ids=str)
def test_accessor_without_json_unwriteable(
    diskfmt_store: Path | MemoryStore,
    diskfmt: Literal["h5ad", "zarr"],
    acc: RefAcc | AdAcc,
) -> None:
    """Accessors reach the accessor writer, but ones without JSON form (`A.obs`, `A`) fail."""
    adata = ad.AnnData(shape=(3, 4), uns={"r": acc})
    assert adata.unwriteable(compat="0.14")
    with pytest.raises(TypeError, match=r"Unsupported accessor"):
        getattr(adata, f"write_{diskfmt}")(diskfmt_store, compat="0.14")


@pytest.mark.parametrize(
    "key",
    [
        pytest.param("a/b", id="slash"),
        pytest.param("CON", id="windows-device"),
        pytest.param("__x", id="zarr-reserved"),
        pytest.param("item_0", id="looks-like-child"),
    ],
)
def test_indexed_keys_roundtrip(
    diskfmt_store: Path | MemoryStore, diskfmt: Literal["h5ad", "zarr"], key: str
) -> None:
    """`compat="0.14"` allows any key everywhere keys can occur."""
    index = pd.Index(["c1", "c2"], name=f"idx{key}")
    adata = ad.AnnData(
        np.zeros((2, 3)),
        obs=pd.DataFrame({key: [1, 2]}, index=index),
        uns={key: 1},
        obsm={key: np.zeros((2, 2))},
        layers={key: np.zeros((2, 3))},
    )
    getattr(adata, f"write_{diskfmt}")(diskfmt_store, compat="0.14")
    back = getattr(ad, f"read_{diskfmt}")(diskfmt_store)

    assert list(back.obs.columns) == [key]
    assert back.obs.index.name == f"idx{key}"
    assert list(back.uns) == [key]
    assert list(back.obsm) == [key]
    assert set(back.layers) == {None, key}


def test_indexed_layout_on_disk(
    diskfmt_store: Path | MemoryStore, diskfmt: Literal["h5ad", "zarr"]
) -> None:
    """Children are numbered, dataframes follow the convention.

    Names are stored in an attribute in zarr (saving a request) and in an array in HDF5.
    """
    obs = pd.DataFrame({"a/b": [1, 2], "x": [3, 4]}, index=["c1", "c2"])
    adata = ad.AnnData(np.zeros((2, 3)), obs=obs, uns={"c:d": 1})
    getattr(adata, f"write_{diskfmt}")(diskfmt_store, compat="0.14")

    def check(f: h5py.Group | zarr.Group) -> None:
        uns, obs_g = (cast("h5py.Group | zarr.Group", f[k]) for k in ("uns", "obs"))

        assert uns.attrs["encoding-type"] == "dict"
        assert uns.attrs["encoding-version"] == "0.2.0"
        assert set(uns) - {"keys"} == {"item_0"}
        assert _names(uns, "dict:keys", "keys", in_attrs=diskfmt == "zarr") == ["c:d"]

        assert obs_g.attrs["encoding-version"] == "0.3.0"
        assert list(obs_g.attrs["df:shape"]) == [2, 3]  # ty: ignore[invalid-argument-type]  # attribute values are typed as any JSON value
        assert obs_g.attrs["df:index"] == 0
        assert set(obs_g) - {"columns"} == {"column_0", "column_1", "column_2"}
        assert _names(obs_g, "df:columns", "columns", in_attrs=diskfmt == "zarr") == [
            "",
            "a/b",
            "x",
        ]

    if diskfmt == "zarr":
        check(zarr.open_group(diskfmt_store))
    else:
        with h5py.File(diskfmt_store) as f:
            check(f)


def _names(
    g: h5py.Group | zarr.Group, attr: str, key: str, *, in_attrs: bool
) -> list[str]:
    """Get names stored either in attribute `attr` or array `key`, asserting it’s not both."""
    if in_attrs:
        assert key not in g
        return list(g.attrs[attr])  # ty: ignore[invalid-argument-type]  # attribute values are typed as any JSON value
    assert attr not in g.attrs
    # a `string-array`, never a `nullable-string-array` group
    assert isinstance(arr := g[key], h5py.Dataset | zarr.Array)
    return list(ad.io.read_elem(arr))  # ty: ignore[invalid-argument-type]  # `read_elem` can return anything


def test_long_names_in_array() -> None:
    """Names too long for an attribute go into an array, even in zarr."""
    long = "x" * 5000
    g = zarr.open_group(zarr.storage.MemoryStore())
    df = pd.DataFrame({long: [1, 2]})
    ad.io.write_elem(g, "df", df, compat="0.14")
    ad.io.write_elem(g, "d", {long: 1}, compat="0.14")

    assert _names(g["df"], "df:columns", "columns", in_attrs=False) == ["", long]  # ty: ignore[invalid-argument-type]  # `Group.__getitem__` can return a group or an array
    assert _names(g["d"], "dict:keys", "keys", in_attrs=False) == [long]  # ty: ignore[invalid-argument-type]  # `Group.__getitem__` can return a group or an array
    assert list(cast("pd.DataFrame", ad.io.read_elem(g["df"])).columns) == [long]
    assert ad.io.read_elem(g["d"]) == {long: 1}


@needs_xarray
def test_column_named_index(
    diskfmt_store: Path | MemoryStore, diskfmt: Literal["h5ad", "zarr"]
) -> None:
    """With `compat="0.14"`, the index is found by position, so `_index` is a normal name."""
    df = pd.DataFrame({"_index": [1, 2]}, index=["c1", "c2"])
    adata = ad.AnnData(np.zeros((2, 3)), obs=df)
    with pytest.raises(ValueError, match=r"'_index' is a reserved name"):
        getattr(adata, f"write_{diskfmt}")(diskfmt_store)

    getattr(adata, f"write_{diskfmt}")(diskfmt_store, compat="0.14")
    back = getattr(ad, f"read_{diskfmt}")(diskfmt_store)
    pd.testing.assert_frame_equal(back.obs, df)
    lazy = ad.experimental.read_lazy(diskfmt_store)
    assert isinstance(lazy.obs, Dataset2D)
    pd.testing.assert_frame_equal(lazy.obs.to_memory(), df)


@needs_xarray
def test_index_named_index(
    diskfmt_store: Path | MemoryStore, diskfmt: Literal["h5ad", "zarr"]
) -> None:
    """An unnamed index is stored as `""`, so `_index` keeps its name."""
    df = pd.DataFrame({"a": [1, 2]}, index=pd.Index(["c1", "c2"], name="_index"))
    adata = ad.AnnData(np.zeros((2, 3)), obs=df)
    getattr(adata, f"write_{diskfmt}")(diskfmt_store, compat="0.14")
    back = getattr(ad, f"read_{diskfmt}")(diskfmt_store)
    assert back.obs.index.name == "_index"
    lazy = ad.experimental.read_lazy(diskfmt_store)
    assert isinstance(lazy.obs, Dataset2D)
    assert lazy.obs.to_memory().index.name == "_index"


@needs_xarray
@pytest.mark.parametrize("names_in", ["attr", "array"])
def test_dataframe_without_index(names_in: Literal["attr", "array"]) -> None:
    """The convention makes `df:index` optional, so we read a range index then.

    It also allows storing names in `df:columns` or `columns`.
    """
    g = zarr.open_group(zarr.storage.MemoryStore())
    ad.io.write_elem(g, "column_0", np.array([1, 2, 3]))
    if names_in == "attr":
        g.attrs["df:columns"] = ["a"]
    else:
        ad.io.write_elem(g, "columns", np.array(["a"], dtype=object))
    g.attrs.update({
        "encoding-type": "dataframe",
        "encoding-version": "0.3.0",
        "df:shape": [3, 1],
    })
    expected = pd.DataFrame({"a": [1, 2, 3]})

    pd.testing.assert_frame_equal(cast("pd.DataFrame", ad.io.read_elem(g)), expected)
    partial = read_elem_partial(g, indices=(slice(1, 3), slice(None)))
    pd.testing.assert_frame_equal(partial, expected.iloc[1:3])
    lazy = cast("Dataset2D", ad.experimental.read_elem_lazy(g))
    assert list(lazy.columns) == ["a"]
    np.testing.assert_array_equal(lazy["a"], [1, 2, 3])
    assert list(lazy.index) == ["0", "1", "2"]


def test_names_in_attr_and_array() -> None:
    """Names stored in both places are ambiguous."""
    g = zarr.open_group(zarr.storage.MemoryStore())
    ad.io.write_elem(g, "d", {"a": 1}, compat="0.14")
    assert isinstance(d := g["d"], zarr.Group)
    ad.io.write_elem(d, "keys", np.array(["a"], dtype=object))
    with pytest.raises(ValueError, match=r"both in attribute 'dict:keys' and array"):
        ad.io.read_elem(d)


def test_no_indexed_keys_before_0_14(tmp_path: Path) -> None:
    """The default profile still writes keys as child names and still rejects `/`."""
    ad.AnnData(np.zeros((2, 3)), uns={"a:b": 1}).write_h5ad(tmp_path / "t.h5ad")
    with h5py.File(tmp_path / "t.h5ad") as f:
        assert f["uns"].attrs["encoding-version"] == "0.1.0"
        assert f["obs"].attrs["encoding-version"] == "0.2.0"
        assert "a:b" in f["uns"]

    adata = ad.AnnData(np.zeros((2, 3)), uns={"a/b": 1})
    with pytest.raises(ValueError, match=r'compat="0.14"'):
        adata.write_h5ad(tmp_path / "slash.h5ad")


@pytest.mark.parametrize("attr", ["uns", "obsm"])
def test_empty_key(
    diskfmt_store: Path | MemoryStore,
    diskfmt: Literal["h5ad", "zarr"],
    attr: Literal["uns", "obsm"],
) -> None:
    """`""` names the parent group itself, so it needs `compat="0.14"`."""
    adata = ad.AnnData(np.zeros((2, 3)))
    getattr(adata, attr)[""] = np.zeros((2, 1))
    write = getattr(adata, f"write_{diskfmt}")
    with pytest.raises(ValueError, match=r"Empty keys are not allowed"):
        write(diskfmt_store)

    write(diskfmt_store, compat="0.14")
    back = getattr(ad, f"read_{diskfmt}")(diskfmt_store)
    assert list(getattr(back, attr)) == [""]


@needs_xarray
def test_indexed_keys_read_lazy(
    diskfmt_store: Path | MemoryStore, diskfmt: Literal["h5ad", "zarr"]
) -> None:
    index = pd.Index(["c1", "c2"], name="cell/id")
    obs = pd.DataFrame({"a/b": [1, 2], "c:d": [3, 4]}, index=index)
    adata = ad.AnnData(
        np.zeros((2, 3)), obs=obs, uns={"a/b": 1}, obsm={"c:d": np.zeros((2, 2))}
    )
    getattr(adata, f"write_{diskfmt}")(diskfmt_store, compat="0.14")
    lazy = ad.experimental.read_lazy(diskfmt_store)
    assert list(lazy.uns) == ["a/b"]
    assert list(lazy.obsm) == ["c:d"]
    assert set(lazy.obs.columns) == {"a/b", "c:d"}
    assert lazy.obs.index.name == "cell/id"
    pd.testing.assert_frame_equal(
        cast("pd.DataFrame", lazy.to_memory().obs), cast("pd.DataFrame", adata.obs)
    )


@pytest.mark.parametrize("compat", [None, "0.14", "0.13"])
@pytest.mark.parametrize("axis", ["obs", "var"])
def test_indexed_keys_concat_on_disk(
    tmp_path: Path,
    diskfmt: Literal["h5ad", "zarr"],
    axis: Literal["obs", "var"],
    compat: Literal["0.13", "0.14"] | None,
) -> None:
    """Indexed keys survive on-disk concatenation, both along and across the axis.

    They’re inferred from the inputs unless `compat` is passed explicitly.
    """
    paths: list[Path] = []
    for i in range(2):
        adata = ad.AnnData(
            np.ones((2, 2)),
            obs=pd.DataFrame({"g/h": ["x", "y"]}),
            obsm={"a/b": np.ones((2, 1))},
            varm={"c:d": np.ones((2, 1))},
            layers={"e/f": np.ones((2, 2))},
        )
        setattr(adata, f"{axis}_names", [f"{i}-{j}" for j in range(2)])
        paths.append(tmp_path / f"{i}.{diskfmt}")
        getattr(adata, f"write_{diskfmt}")(paths[-1], compat="0.14")
    out = tmp_path / f"out.{diskfmt}"
    if compat == "0.13":
        with pytest.raises(ValueError, match=r"Forward slashes are not allowed"):
            ad.experimental.concat_on_disk(paths, out, axis=axis, compat=compat)
        return
    ad.experimental.concat_on_disk(paths, out, axis=axis, merge="same", compat=compat)
    back = getattr(ad, f"read_{diskfmt}")(out)
    assert list(back.obsm) == ["a/b"]
    assert list(back.varm) == ["c:d"]
    assert set(back.layers) == {None, "e/f"}
    assert list(back.obs.columns) == ["g/h"]


def test_indexed_keys_roundtrip_full(
    diskfmt_store: Path | MemoryStore, diskfmt: Literal["h5ad", "zarr"]
) -> None:
    """Every element type survives `compat="0.14"`, e.g. nested and empty mappings."""
    from anndata.tests.helpers import GEN_ADATA_NO_XARRAY_ARGS, assert_equal, gen_adata

    adata = gen_adata((10, 8), **GEN_ADATA_NO_XARRAY_ARGS)
    adata.uns["empty"] = {}
    getattr(adata, f"write_{diskfmt}")(diskfmt_store, compat="0.14")
    assert_equal(getattr(ad, f"read_{diskfmt}")(diskfmt_store), adata)


@pytest.mark.parametrize(
    ("compat", "versions"),
    [
        pytest.param("0.13", {"dict": "0.1.0", "dataframe": "0.2.0"}, id="0.13"),
        pytest.param("0.14", {"dict": "0.2.0", "dataframe": "0.3.0"}, id="0.14"),
    ],
)
def test_callback_iospec_matches_written(
    compat: Literal["0.13", "0.14"], versions: dict[str, str]
) -> None:
    """`write_dispatched` callbacks see the spec that’s actually written."""
    g = zarr.open_group(zarr.storage.MemoryStore())
    seen: dict[str, str] = {}

    def callback(
        func: Write,
        store: StorageType,
        k: str,
        elem: RWAble,
        *,
        dataset_kwargs: Mapping[str, Any],
        iospec: IOSpec,
    ) -> None:
        func(store, k, elem, dataset_kwargs=dataset_kwargs)
        if iospec.encoding_type in versions:
            seen[iospec.encoding_type] = iospec.encoding_version
            assert isinstance(store, zarr.Group)
            assert store[k].attrs["encoding-version"] == iospec.encoding_version

    elem = {"df": pd.DataFrame({"a": [1, 2]})}
    ad.experimental.write_dispatched(g, "/", elem, callback=callback, compat=compat)
    assert seen == versions


def test_register_write_no_matching_flags() -> None:
    from anndata._io.specs.registry import IORegistry, IORegistryError, IOSpec, Writer

    registry = IORegistry()
    registry.register_write(
        zarr.Group, dict, IOSpec("x", "0"), when=ad.WriteFeatures.ACCESSOR
    )(lambda *_, **__: None)
    with pytest.raises(
        IORegistryError, match=r"needs flag\(s\) `WriteFeatures\.ACCESSOR`"
    ):
        Writer(registry, compat="0.13").find_write_func(zarr.Group, {})


def test_register_write_ambiguous_flags() -> None:
    """Writers needing different flags of the same count can’t be told apart."""
    from anndata._io.specs.registry import IORegistry, IORegistryError, IOSpec, Writer

    registry = IORegistry()
    for flag in ad.WriteFeatures:
        registry.register_write(zarr.Group, dict, IOSpec("x", "0"), when=flag)(
            lambda *_, **__: None
        )
    # one enabled flag picks its writer unambiguously
    Writer(registry, compat=ad.WriteFeatures.ACCESSOR).find_write_func(zarr.Group, {})
    with pytest.raises(IORegistryError, match=r"Ambiguous writers"):
        Writer(registry, compat="0.14").find_write_func(zarr.Group, {})


@pytest.mark.parametrize("compat", ["0.13", "0.14"])
def test_non_str_key(tmp_path: Path, compat: Literal["0.13", "0.14"]) -> None:
    adata = ad.AnnData(np.zeros((2, 3)), uns={1: 1})  # ty: ignore[invalid-argument-type]  # deliberately invalid
    with pytest.raises(TypeError, match=r"invalid key\. Should be str"):
        adata.write_h5ad(tmp_path / "t.h5ad", compat=compat)

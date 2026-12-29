from __future__ import annotations

import importlib
import importlib.resources
import json
import re
from collections.abc import Callable, Sequence
from typing import TYPE_CHECKING, Any, cast

import jsonschema
import numpy as np
import pandas as pd
import pytest
from referencing import Registry, Resource

from anndata import AnnData
from anndata.acc import A

if TYPE_CHECKING:
    from collections.abc import Callable, Collection
    from typing import Any, Literal

    from anndata.acc import (
        AdAcc,
        AdRef,
        DFAcc,
        GraphAcc,
        ItemAcc,
        LayerAcc,
        MapAcc,
        MetaAcc,
        MultiAcc,
        MultiMapAcc,
    )

    type MatrixAcc = LayerAcc | MultiAcc | GraphAcc | ItemAcc | DFAcc | AdAcc


type AdRefSer = Sequence[str | int | AdRefSer | None]

with importlib.resources.open_text("anndata.acc", "acc-schema-v1.json") as f:
    SCHEMA = json.load(f)

REGISTRY = Resource.from_contents(SCHEMA) @ Registry()
"""Resolves the schema’s `$id` to its contents, so JSON pointers into it work offline."""


def validate(data: AdRefSer, pointer: str = "") -> None:
    """Validate against the schema or a JSON pointer into it, e.g. `/$defs/ref`."""
    schema = {"$ref": f"{SCHEMA['$id']}#{pointer}"}
    jsonschema.validate(data, schema, registry=REGISTRY)


PATHS: list[tuple[AdRef, AdRefSer]] = [
    (A.X[:, :], ["layers", None, None, None]),
    (A.X[:, "gene-3"], ["layers", None, None, "gene-3"]),
    (A.X["cell-5", :], ["layers", None, "cell-5", None]),
    (A.X[:, 3], ["layers", None, None, 3]),
    (A.X[4, :], ["layers", None, 4, None]),
    (A.X[-1, :], ["layers", None, -1, None]),
    (A.obs["type"], ["obs", "type"]),
    (A.obs.index, ["obs", None]),
    (A.layers["a"][:, :], ["layers", "a", None, None]),
    (A.layers["a"][:, "gene-18"], ["layers", "a", None, "gene-18"]),
    (A.layers["a"]["cell-77", :], ["layers", "a", "cell-77", None]),
    (A.layers["a"][:, 15], ["layers", "a", None, 15]),
    (A.obsm["umap"][0], ["obsm", "umap", 0]),
    (A.obsm["umap"][1], ["obsm", "umap", 1]),
    (A.varm["df"][:, 0], ["varm", "df", 0]),
    (A.varp["cons"][:, :], ["varp", "cons", None, None]),
    (A.varp["cons"]["gene-46", :], ["varp", "cons", "gene-46", None]),
    (A.varp["cons"][:, "gene-46"], ["varp", "cons", None, "gene-46"]),
    (A.varp["cons"][46, :], ["varp", "cons", 46, None]),
    (A.varp["cons"][:, 46], ["varp", "cons", None, 46]),
    (A.varm["df"].DF["a"], ["varm", "df", "DF", "a"]),
    (A.uns["df"].DF.index, ["uns", ["df"], "DF", None]),
    (A.uns["n"].AD.obs["x"], ["uns", ["n"], "AD", ["obs", "x"]]),
    (
        A.uns["n"]["o"].AD.obsm["df"].DF["c"],
        ["uns", ["n", "o"], "AD", ["obsm", "df", "DF", "c"]],
    ),
    (
        A.uns["n"].AD.uns["m"].AD.X[:, "g"],
        ["uns", ["n"], "AD", ["uns", ["m"], "AD", ["layers", None, None, "g"]]],
    ),
    (A.uns["n"].AD.X[2, :], ["uns", ["n"], "AD", ["layers", None, 2, None]]),
]


@pytest.fixture(scope="session", params=PATHS, ids=[str(p[0]) for p in PATHS])
def path_and_expected_fn(
    request: pytest.FixtureRequest,
) -> tuple[AdRef, AdRefSer]:
    return request.param


@pytest.fixture(scope="session")
def ad_ref(path_and_expected_fn: tuple[AdRef, AdRefSer]) -> AdRef:
    return path_and_expected_fn[0]


@pytest.fixture(scope="session")
def ad_serialized(
    path_and_expected_fn: tuple[AdRef, AdRefSer],
) -> AdRefSer:
    return path_and_expected_fn[1]


def test_repr(ad_ref: AdRef) -> None:
    from anndata.acc import A  # for eval

    assert repr(ad_ref) == str(ad_ref)
    assert repr(ad_ref)[:2] == "A."
    assert eval(repr(ad_ref)) == ad_ref
    del A


@pytest.mark.parametrize("compare", ["json", "obj"])
def test_serialization(
    ad_ref: AdRef, ad_serialized: AdRefSer, compare: Literal["json", "obj"]
) -> None:
    if compare == "obj":
        assert A.from_json(ad_serialized) == ad_ref
    else:
        assert A.to_json(ad_ref) == ad_serialized


def test_serialization_schema(ad_serialized: AdRefSer) -> None:
    validate(ad_serialized)
    validate(ad_serialized, "/$defs/ref")
    with pytest.raises(jsonschema.ValidationError):
        validate(ad_serialized, "/$defs/acc")


MATRICES: list[tuple[MatrixAcc, AdRefSer]] = [
    (A.X, ["layers", None]),
    (A.layers["a"], ["layers", "a"]),
    (A.obsm["umap"], ["obsm", "umap"]),
    (A.varm["PCs"], ["varm", "PCs"]),
    (A.obsp["conn"], ["obsp", "conn"]),
    (A.varp["cons"], ["varp", "cons"]),
    (A.uns["a"], ["uns", ["a"]]),
    (A.uns["a"]["b"], ["uns", ["a", "b"]]),
    (A.uns["n"].AD.obsm["p"], ["uns", ["n"], "AD", ["obsm", "p"]]),
    (A.uns["n"].AD.uns["m"], ["uns", ["n"], "AD", ["uns", ["m"]]]),
    (A.obsm["df"].DF, ["obsm", "df", "DF"]),
    (A.uns["df"].DF, ["uns", ["df"], "DF"]),
    (A.uns["n"].AD.varm["df"].DF, ["uns", ["n"], "AD", ["varm", "df", "DF"]]),
    (A.uns["n"].AD, ["uns", ["n"], "AD"]),
    (A.uns["n"].AD.uns["m"].AD, ["uns", ["n"], "AD", ["uns", ["m"], "AD"]]),
]


@pytest.mark.parametrize(
    ("acc", "serialized"), MATRICES, ids=[str(m[0]) for m in MATRICES]
)
@pytest.mark.parametrize("vec", [None, False], ids=["vec=None", "vec=False"])
def test_serialization_matrix(
    acc: MatrixAcc, serialized: AdRefSer, *, vec: Literal[False] | None
) -> None:
    validate(serialized)
    validate(serialized, "/$defs/acc")
    with pytest.raises(jsonschema.ValidationError):
        validate(serialized, "/$defs/ref")
    assert A.to_json(acc) == serialized
    assert A.from_json(serialized, vec=vec) == acc


@pytest.mark.parametrize(
    ("serialized", "vec"),
    [
        pytest.param(["layers", None], True, id="x-matrix-as-vec"),
        pytest.param(["layers", None, None, None], False, id="x-vec-as-matrix"),
        pytest.param(["obs", "type"], False, id="obs-as-matrix"),
        pytest.param(["obsm", "umap"], True, id="obsm-matrix-as-vec"),
        pytest.param(["obsm", "umap", 0], False, id="obsm-vec-as-matrix"),
        pytest.param(["varp", "cons"], True, id="varp-matrix-as-vec"),
        pytest.param(["uns", ["a"]], True, id="uns-item-as-vec"),
        pytest.param(["uns", ["a"], "DF", "c"], False, id="uns-df-vec-as-matrix"),
        pytest.param(["uns", ["a"], "AD", ["obsm", "p"]], True, id="ad-acc-as-vec"),
    ],
)
def test_from_json_vec_mismatch(
    serialized: AdRefSer, *, vec: Literal[True, False]
) -> None:
    with pytest.raises(ValueError, match="vec"):
        A.from_json(serialized, vec=vec)


@pytest.mark.parametrize("acc", [A.obs, A.uns["n"].AD.var, A], ids=str)
def test_to_json_unsupported(acc: MetaAcc | AdAcc) -> None:
    with pytest.raises(
        TypeError, match=rf"Unsupported accessor {re.escape(repr(acc))}$"
    ):
        A.to_json(acc)


@pytest.mark.parametrize(
    "serialized",
    [
        pytest.param(["uns", []], id="empty-path"),
        pytest.param(["uns", [0]], id="int-first"),
        pytest.param(["uns", ["a", 0]], id="int-in-path"),
        pytest.param(["uns", ["a", True]], id="bool-in-path"),
        pytest.param(["uns", ["a"], "XX", "c"], id="unknown-cast"),
        pytest.param(["obsm", "p", "AD", ["obs", "x"]], id="ad-cast-on-obsm"),
        pytest.param(["uns", ["a"], ["DF", "c"]], id="nested-cast"),
    ],
)
def test_from_json_invalid(serialized: AdRefSer) -> None:
    with pytest.raises(jsonschema.ValidationError):
        validate(serialized)
    with pytest.raises(ValueError, match=r"Failed to parse"):
        A.from_json(serialized)


@pytest.mark.parametrize(
    ("ad_ref", "dims"),
    [
        pytest.param(A.X[:, :], {"obs", "var"}, id="x"),
        pytest.param(A.layers["y"][:, :], {"obs", "var"}, id="layer"),
        # selecting one obs gives a vector along the var dimension:
        pytest.param(A.layers["y"]["c", :], {"var"}, id="layer-obs"),
        pytest.param(A.var["a"], {"var"}, id="var"),
        pytest.param(A.obsm["c"][:, 0], {"obs"}, id="obsm"),
        pytest.param(A.varp["d"][:, :], ("var", "var"), id="varp"),
        pytest.param(A.varp["d"][:, "c2"], {"var"}, id="varp-col"),
    ],
)
def test_dims(ad_ref: AdRef, dims: Collection[Literal["obs", "var"]]) -> None:
    assert ad_ref.dims == dims


OBS_MAPS: Sequence[MapAcc] = [A.obsm, A.obsp]
VAR_MAPS: Sequence[MapAcc] = [A.varm, A.varp]


@pytest.mark.parametrize(
    ("obj", "expected"),
    [
        pytest.param(A.layers["a"], "a", id="A.layers[]"),
        *[pytest.param(o, "obs", id=str(o)) for o in [A.obs, *OBS_MAPS]],
        *[pytest.param(v, "var", id=str(v)) for v in [A.var, *VAR_MAPS]],
        *[pytest.param(o["b"], ("obs", "b"), id=f"{o}[]") for o in OBS_MAPS],
        *[pytest.param(v["c"], ("var", "c"), id=f"{v}[]") for v in VAR_MAPS],
        pytest.param(A.obs["d"], (A.obs, "d"), id="path"),
    ],
)
def test_match(*, obj: object, expected: object) -> None:
    from anndata import acc

    match obj:
        case (
            acc.LayerAcc(arg)
            | acc.MetaAcc(arg)
            | acc.MultiMapAcc(arg)
            | acc.GraphMapAcc(arg)
        ):
            assert len(type(obj).__match_args__) == 1
            assert arg == expected
        case acc.MultiAcc(a0, a1) | acc.GraphAcc(a0, a1) | acc.AdRef(a0, a1):
            assert len(type(obj).__match_args__) == 2
            assert (a0, a1) == expected
        case _:
            pytest.fail(f"unhandled case: {obj}")


@pytest.mark.parametrize(
    "mk_path",
    [
        pytest.param(lambda a: a.X["c1"], id="x-notuple"),
        pytest.param(lambda a: a.X[:3, :], id="x-partslice"),
        pytest.param(lambda a: a.X[:, b""], id="x-nostr"),
        pytest.param(lambda a: a.X[["a"], ["b"]], id="x-twolists"),
        pytest.param(lambda a: a.X[True, :], id="x-bool"),
        pytest.param(lambda a: a.X[:, [True, False]], id="x-bool-list"),
        pytest.param(lambda a: a.layers[1], id="layers-nostr"),
        pytest.param(lambda a: a.layers["a"][:3, :], id="layer-partslice"),
        pytest.param(lambda a: a.layers["a"][:, b""], id="layer-nostr"),
        pytest.param(lambda a: a.layers["a"][["a"], ["b"]], id="layer-twolists"),
        pytest.param(lambda a: a.obs[1], id="obs-nostr"),
        pytest.param(lambda a: a.obsm[0], id="obsms-nostr"),
        pytest.param(lambda a: a.obsm["a"][:3, 0], id="obsm-partslice"),
        pytest.param(lambda a: a.obsm["a"]["b"], id="obsm-noint"),
        pytest.param(lambda a: a.obsm["a"][True], id="obsm-bool"),
        pytest.param(lambda a: a.obsm["a"][[True, False]], id="obsm-bool-list"),
        pytest.param(lambda a: a.varp[0], id="varps-nostr"),
        pytest.param(lambda a: a.varp["x"]["a", "b"], id="varp-twostr"),
        pytest.param(lambda a: a.varp["x"][["a"], ["b"]], id="varp-twolists"),
        pytest.param(lambda a: a.varp["x"][:, False], id="varp-bool"),
        pytest.param(lambda a: a.varp["x"][:, :3], id="varp-partslice"),
    ],
)
def test_invalid(mk_path: Callable[[Any], AdRef]) -> None:
    with pytest.raises((ValueError, TypeError)):
        mk_path(A)


@pytest.mark.parametrize(
    ("mk_expr", "expanded"),
    [
        pytest.param(lambda l: A.obs[l("a", "b")], [A.obs["a"], A.obs["b"]], id="obs"),
        pytest.param(lambda l: A.var[l("x", "y")], [A.var["x"], A.var["y"]], id="var"),
        pytest.param(
            lambda l: A.X[l("a", "b"), :], [A.X["a", :], A.X["b", :]], id="x-obs"
        ),
        pytest.param(
            lambda l: A.X[:, l("x", "y")], [A.X[:, "x"], A.X[:, "y"]], id="x-var"
        ),
        pytest.param(
            lambda l: A.layers["l"][l("a", "b"), :],
            [A.layers["l"]["a", :], A.layers["l"]["b", :]],
            id="layer-obs",
        ),
        pytest.param(
            lambda l: A.layers["l"][:, l("x", "y")],
            [A.layers["l"][:, "x"], A.layers["l"][:, "y"]],
            id="layer-var",
        ),
        pytest.param(lambda l: A.X[l(1, 2), :], [A.X[1, :], A.X[2, :]], id="x-obs-int"),
        pytest.param(
            lambda l: A.layers["l"][:, l(3, 4)],
            [A.layers["l"][:, 3], A.layers["l"][:, 4]],
            id="layer-var-int",
        ),
        pytest.param(
            lambda l: A.varm["p"][l(0, 1)],
            [A.varm["p"][:, 0], A.varm["p"][:, 1]],
            id="varm-int",
        ),
        pytest.param(
            lambda l: A.varm["p"][:, l(3, 4)],
            [A.varm["p"][:, 3], A.varm["p"][:, 4]],
            id="varm-tuple",
        ),
        pytest.param(
            lambda l: A.obsp["p"][l("a", "b"), :],
            [A.obsp["p"]["a", :], A.obsp["p"]["b", :]],
            id="obsp-0",
        ),
        pytest.param(
            lambda l: A.obsp["p"][:, l("a", "b")],
            [A.obsp["p"][:, "a"], A.obsp["p"][:, "b"]],
            id="obsp-1",
        ),
        pytest.param(
            lambda l: A.obsp["p"][:, l(5, 6)],
            [A.obsp["p"][:, 5], A.obsp["p"][:, 6]],
            id="obsp-int",
        ),
    ],
)
@pytest.mark.parametrize(
    "mk_list",
    [
        lambda *e: [*e],
        lambda *e: pd.Index([*e], dtype=type(e[0])),
        lambda *e: [*np.array(e)],  # numpy scalars: `np.int64`, `np.str_`
    ],
    ids=["list", "index", "list-np"],
)
def test_special[C](
    mk_expr: Callable[[C], list[AdRef]], mk_list: C, expanded: list[AdRef]
) -> None:
    """Some paths have shortcuts for convenience."""
    expr = mk_expr(mk_list)
    assert expr == expanded


@pytest.mark.parametrize(
    "ref_or_acc",
    [
        *(p[0] for p in PATHS if p[1][0] != "uns"),  # see test_nested.py for those
        A.X,
        A.obs,
        A.layers,
        A.layers["a"],
        A.obsm,
        A.obsm["umap"],
        A.obsm["umap"][-1],  # negative indices count from the end, as in numpy
        A.obsm["umap"][-2],
        A.varp,
        A.varp["cons"],
    ],
    ids=str,
)
def test_in(adata: AnnData, ref_or_acc: AdRef | MapAcc) -> None:
    assert ref_or_acc in adata


@pytest.mark.parametrize(
    "ref_or_acc",
    [
        A.layers["a"]["gene-0", :],  # not an obs name
        A.layers["a"][:, "cell-3"],  # not a var name
        A.X[100, :],  # out of range: 100 obs
        A.X[-101, :],
        A.layers["a"][:, 50],  # out of range: 50 vars
        A.layers["b"],
        A.obsm["umap"][:, 3],
        A.obsm["umap"][:, -3],
        A.obsm["b"],
        A.obsp,
        A.varp["cons"]["cell-1", :],  # not a var name
        A.varp["cons"][:, "cell-2"],  # not a var name either
        A.varp["cons"][50, :],  # out of range: 50 vars
        A.varp["cons"][:, -51],
        A.varp["b"],
    ],
    ids=str,
)
def test_not_in(adata: AnnData, ref_or_acc: AdRef | MapAcc) -> None:
    assert ref_or_acc not in adata


def test_not_in_empty(ad_ref: AdRef) -> None:
    if ad_ref in {A.obs.index, A.var.index}:
        pytest.xfail("obs.index and var.index are always in AnnData")
    assert ad_ref not in AnnData()


@pytest.mark.parametrize(
    ("acc", "expected"),
    [
        pytest.param(A.X, lambda ad: ad.X, id="X"),
        pytest.param(A.layers["a"], lambda ad: ad.layers["a"], id="layer"),
        pytest.param(A.obs, lambda ad: ad.obs, id="obs"),
        pytest.param(A.var, lambda ad: ad.var, id="var"),
        pytest.param(A.obsm["umap"], lambda ad: ad.obsm["umap"], id="obsm"),
        pytest.param(A.varp["cons"], lambda ad: ad.varp["cons"], id="varp"),
    ],
)
def test_get_full_array(
    adata: AnnData,
    acc: LayerAcc | MetaAcc | MultiAcc | GraphAcc,
    expected: Callable[[AnnData], object],
) -> None:
    assert expected(adata) is adata[acc]


@pytest.mark.parametrize("acc", [A.obsm, A.varm], ids=str)
def test_get_full_array_map_unsupported(adata: AnnData, acc: MultiMapAcc) -> None:
    with pytest.raises(IndexError, match=rf"Cannot index with {acc}"):
        adata[acc]  # ty: ignore[invalid-argument-type]  # deliberately invalid


@pytest.mark.parametrize(
    ("spec", "expected"),
    [
        pytest.param("X[:,:]", A.X[:, :], id="x"),
        pytest.param("layers.y[c,:]", A.layers["y"]["c", :], id="layer"),
        pytest.param("layers.y[:,g]", A.layers["y"][:, "g"], id="layer-var"),
        pytest.param("obs.a", A.obs["a"], id="obs"),
        pytest.param("var.b", A.var["b"], id="var"),
        pytest.param("obsm.c.0", A.obsm["c"][0], id="obsm"),
        pytest.param("varm.d.1", A.varm["d"][1], id="varm"),
        pytest.param("obsp.g[c1,:]", A.obsp["g"]["c1", :], id="obsp"),
        pytest.param("obsp.g[:,c2]", A.obsp["g"][:, "c2"], id="obsp-var"),
    ],
)
@pytest.mark.parametrize("vec", [None, True], ids=["vec=None", "vec=True"])
def test_resolve_vec(spec: str, expected: AdRef, *, vec: Literal[True] | None) -> None:
    assert A.resolve(spec, vec=vec) == expected


@pytest.mark.parametrize(
    ("spec", "expected"),
    [
        pytest.param("X", A.X, id="x"),
        pytest.param("layers.y", A.layers["y"], id="layer"),
        pytest.param("obsm.c", A.obsm["c"], id="obsm"),
        pytest.param("varm.d", A.varm["d"], id="varm"),
        pytest.param("obsp.g", A.obsp["g"], id="obsp"),
        pytest.param("varp.h", A.varp["h"], id="varp"),
    ],
)
@pytest.mark.parametrize("vec", [None, False], ids=["vec=None", "vec=False"])
def test_resolve_matrix(
    spec: str, expected: object, *, vec: Literal[False] | None
) -> None:
    assert A.resolve(spec, vec=vec) == expected


@pytest.mark.parametrize(
    ("spec", "vec"),
    [
        pytest.param("X", True, id="x-matrix-as-vec"),
        pytest.param("X[:,:]", False, id="x-vec-as-matrix"),
        pytest.param("layers.y", True, id="layer-matrix-as-vec"),
        pytest.param("layers.y[c,:]", False, id="layer-vec-as-matrix"),
        pytest.param("obs.a", False, id="obs-as-matrix"),
        pytest.param("var.a", False, id="var-as-matrix"),
        pytest.param("obsm.c", True, id="obsm-matrix-as-vec"),
        pytest.param("obsm.c.0", False, id="obsm-vec-as-matrix"),
        pytest.param("obsp.g", True, id="obsp-matrix-as-vec"),
        pytest.param("obsp.g[c1,:]", False, id="obsp-vec-as-matrix"),
    ],
)
def test_resolve_vec_mismatch(spec: str, *, vec: Literal[True, False]) -> None:
    with pytest.raises(ValueError, match="vec"):
        A.resolve(spec, vec=vec)


@pytest.mark.parametrize(
    ("spec", "pat"),
    [
        pytest.param("Xenon", r"Unknown accessor name", id="x-like"),
        pytest.param("Xenon[:,:]", r"Unknown accessor name", id="x-vec-like"),
    ],
)
def test_resolve_errors(spec: str, *, pat: str) -> None:
    with pytest.raises(ValueError, match=pat):
        A.resolve(spec)


@pytest.mark.parametrize(
    ("spec", "vec"),
    [("X", True), ("X[:,:]", False)],
    ids=["as-vec", "as-matrix"],
)
def test_resolve_vec_mismatch_not_strict(
    spec: str, *, vec: Literal[True, False]
) -> None:
    assert A.resolve(spec, strict=False, vec=vec) is None


def test_multi_acc_slicing(adata: AnnData) -> None:
    from anndata.acc import A

    # Slicing accessor
    sliced = A.obsm["umap"][:, :1]
    assert repr(sliced) == "A.obsm['umap'][:, :1]"
    assert eval(repr(sliced)) == sliced
    assert sliced in adata

    # Sliced matrix get
    sliced_arr = adata[sliced]
    assert sliced_arr.shape == (adata.n_obs, 1)
    np.testing.assert_array_equal(sliced_arr, adata.obsm["umap"][:, :1])

    # Chained indexing
    ref0 = sliced[:, 0]
    assert repr(ref0) == "A.obsm['umap'][:, :1][:, 0]"
    assert eval(repr(ref0)) == ref0
    assert ref0 in adata
    np.testing.assert_array_equal(adata[ref0], adata.obsm["umap"][:, 0])

    # Out of range indexing on sliced accessor
    ref_out = sliced[:, 1]
    assert ref_out not in adata
    with pytest.raises(IndexError, match="out of range"):
        _ = adata[ref_out]

    # Chained slicing
    chain_sliced = A.obsm["umap"][:, :2][:, :1]
    assert repr(chain_sliced) == "A.obsm['umap'][:, :1]"
    assert chain_sliced == sliced

    # Setting on sliced accessor
    orig = np.array(adata.obsm["umap"])
    new_col = np.ones((adata.n_obs, 1))
    adata[sliced] = new_col
    np.testing.assert_array_equal(adata.obsm["umap"][:, :1], new_col)

    # Setting on chained AdRef
    adata[ref0] = 42.0
    np.testing.assert_array_equal(adata.obsm["umap"][:, 0], 42.0)
    adata.obsm["umap"] = orig

    # Slicing with step and negative indices
    step_sliced = A.obsm["umap"][:, 0:2:1]
    assert repr(step_sliced) == "A.obsm['umap'][:, 0:2:1]"
    assert eval(repr(step_sliced)) == step_sliced

    neg_chained = A.obsm["umap"][:, 0:2][:, -1]
    assert repr(neg_chained) == "A.obsm['umap'][:, 0:2][:, -1]"
    assert neg_chained in adata
    np.testing.assert_array_equal(adata[neg_chained], adata.obsm["umap"][:, 1])

    # Out of range on chained negative indexing
    with pytest.raises(IndexError, match="out of range"):
        _ = adata[A.obsm["umap"][:, 0:2][:, -3]]

    # Empty slice has 0 cols and cannot index
    empty_sliced = A.obsm["umap"][:, 0:0]
    assert empty_sliced in adata
    assert empty_sliced[:, 0] not in adata
    assert adata[empty_sliced].shape == (adata.n_obs, 0)
    with pytest.raises(IndexError, match="out of range"):
        _ = adata[empty_sliced[:, 0]]


def test_multi_acc_slicing_dataframe(adata: AnnData) -> None:
    from anndata.acc import A

    # Slicing on DataFrame in varm
    sliced_df = A.varm["df"][:, :1]
    assert repr(sliced_df) == "A.varm['df'][:, :1]"
    assert eval(repr(sliced_df)) == sliced_df
    assert sliced_df in adata

    # Sliced DataFrame get
    df_arr = adata[sliced_df]
    assert df_arr.shape == (adata.n_vars, 1)
    pd.testing.assert_frame_equal(df_arr, adata.varm["df"].iloc[:, :1])

    # Chained indexing on sliced DataFrame
    ref_df0 = sliced_df[:, 0]
    assert repr(ref_df0) == "A.varm['df'][:, :1][:, 0]"
    assert eval(repr(ref_df0)) == ref_df0
    assert ref_df0 in adata
    np.testing.assert_array_equal(adata[ref_df0], adata.varm["df"].iloc[:, 0].array)

    # Setting on sliced DataFrame accessor
    orig_df_vals = adata.varm["df"].iloc[:, :1].to_numpy().copy()
    adata[sliced_df] = np.zeros((adata.n_vars, 1))
    np.testing.assert_array_equal(adata.varm["df"].iloc[:, :1].to_numpy(), 0.0)
    adata[sliced_df] = orig_df_vals

    # Setting on chained AdRef of DataFrame
    orig_val = float(adata.varm["df"].iloc[0, 0])
    adata[ref_df0] = 99.0
    np.testing.assert_array_equal(adata.varm["df"].iloc[:, 0].to_numpy(), 99.0)
    adata[ref_df0] = orig_val


def test_compose_slices() -> None:
    from anndata.acc import _compose_slices

    assert _compose_slices(slice(None), slice(1, 3)) == slice(1, 3)
    assert _compose_slices(slice(1, 3), slice(None)) == slice(1, 3)
    assert _compose_slices(slice(0, 10), slice(2, 5)) == slice(2, 5, None)
    assert _compose_slices(slice(2, 10, 2), slice(1, 3, 2)) == slice(4, 8, 4)
    assert _compose_slices(slice(0, 10), slice(-3, -1)) == slice(7, 9, None)
    assert _compose_slices(slice(1, 10), slice(None, -2)) == slice(1, 8, None)
    assert _compose_slices(slice(2, None), slice(None, 5)) == slice(2, 7, None)
    assert _compose_slices(slice(None, None), slice(None, 5)) == slice(None, 5, None)


def test_multi_acc_non_iterable() -> None:
    from anndata.acc import A

    with pytest.raises(TypeError, match="not iterable"):
        for _ in cast("Any", A.obsm["umap"]):
            pass

    with pytest.raises(TypeError, match="not iterable"):
        for _ in cast("Any", A.obsm):
            pass

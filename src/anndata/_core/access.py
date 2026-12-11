from __future__ import annotations

from functools import reduce
from typing import TYPE_CHECKING, NamedTuple

if TYPE_CHECKING:
    from collections.abc import MutableMapping

    from anndata import AnnData


class ElementRef[K: (str, str | None)](NamedTuple):
    parent: AnnData
    attrname: str
    keys: tuple[K, ...] = ()

    def __str__(self) -> str:
        return f".{self.attrname}" + "".join(f"[{x!r}]" for x in self.keys)

    @property
    def _parent_el(self) -> MutableMapping[K, object]:
        return reduce(
            lambda d, k: d[k], self.keys[:-1], getattr(self.parent, self.attrname)
        )

    def get(self) -> object:
        """Get referenced value in self.parent."""
        return reduce(lambda d, k: d[k], self.keys, getattr(self.parent, self.attrname))  # ty: ignore[not-subscriptable]  # ty infers `reduce`’s type from the `object` return type

    def set(self, val: object) -> None:
        """Set referenced value in self.parent."""
        self._parent_el[self.keys[-1]] = val

    def delete(self) -> None:
        del self._parent_el[self.keys[-1]]

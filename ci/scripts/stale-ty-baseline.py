#!/usr/bin/env python3
"""Find entries in `ty-baseline.json` that are no longer needed.

`ty check` already fails for diagnostics that aren’t in the baseline,
this script fails for baselined diagnostics that don’t occur anymore,
so the baseline only ever shrinks.
"""

from __future__ import annotations

import json
import shutil
import subprocess
import sys
from collections import Counter
from pathlib import Path
from tempfile import TemporaryDirectory

ROOT = Path(__file__).parent.parent.parent
BASELINE = ROOT / "ty-baseline.json"


def entries(path: Path) -> Counter[tuple[str, str]]:
    files: dict[str, list[dict[str, object]]] = json.loads(path.read_text())["files"]
    return Counter(
        (file, json.dumps(entry, sort_keys=True))
        for file, file_entries in files.items()
        for entry in file_entries
    )


def main() -> int:
    with TemporaryDirectory() as tmp:
        # `--update-baseline` also adds new diagnostics, so update a copy and only look at removals.
        updated = Path(tmp) / BASELINE.name
        shutil.copy(BASELINE, updated)
        subprocess.run(
            [
                "ty",
                "check",
                "--exit-zero",
                "--quiet",
                f"--baseline={updated}",
                "--update-baseline",
            ],
            cwd=ROOT,
            check=True,
        )
        old, new = entries(BASELINE), entries(updated)
        if not (stale := old - new):
            return 0
        # Only prune: with new diagnostics, the copy would baseline them too (and `ty check` fails anyway).
        if added := new - old:
            action = f"not updated, {added.total()} new diagnostics need fixing first"
        else:
            shutil.copy(updated, BASELINE)
            action = "removed them"

    counts = Counter(file for file, _ in stale.elements())
    problems = [f"{file}: {n} stale" for file, n in sorted(counts.items())]
    print(
        f"Stale entries in {BASELINE.name} ({action}):",
        *problems,
        sep="\n  ",
        file=sys.stderr,
    )
    return 1


if __name__ == "__main__":
    sys.exit(main())

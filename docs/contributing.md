# Contributing

AnnData follows the development practices outlined in the [Scanpy contribution guide](https://scanpy.readthedocs.io/en/latest/dev/release.html).

```{eval-rst}
.. include:: _key_contributors.rst
```

## Code checks

We use [prek][] to run the [pre-commit][] hooks that enforce code style, formatting, and static type checking.
Install it and run `prek install` once to set up the git hook, then `prek run --all-files` or `hatch check` to check the whole repository.
The same hooks run in the `Pre-commit checks` job of the CI, and Dependabot keeps their versions current.

Static type checking is done by [ty][] over `src` and `tests`, configured through `[tool.ty]` in the `pyproject.toml`.
ty also checks functions without annotations.
Their existing diagnostics are recorded in `ty-baseline.json`, so only new ones are reported.
After annotating such a function, run `hatch check types --update-baseline` to drop its entries.

[prek]: https://prek.j178.dev/
[pre-commit]: https://pre-commit.com/
[ty]: https://docs.astral.sh/ty/

## CI

### GPU CI

To test GPU specific code we have a paid self-hosted runner to run the gpu specific tests on.
This CI runs by default on the main branch, but for PRs requires the `run-gpu-ci` label to prevent unnecessary runs.

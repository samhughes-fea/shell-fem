# U6 · Stability, deprecation and migration

The public API is the names in `shell_fem.__all__`, a list written out by hand, imported
from the package itself.
Module paths are not part of it, except for the analysis modules documented by path
in the [API reference](../api/index.md). A public name is not removed without a
release in which it raises a `DeprecationWarning` first, under the shared
[API-stability standard](https://github.com/samhughes-fea/repository-guidelines/blob/main/standards/api-stability.md).
Numbers that the tests and the V manual pin move only on purpose, with the reason in
the [changelog](../../CHANGELOG.md).

The list below is the repository's own record, `docs/conventions/DEPRECATED.md`.

```{include} ../conventions/DEPRECATED.md
:heading-offset: 1
```

# U5 · API reference

Generated from the docstrings. The package's own public names are imported from the
package itself (`from shell_fem import FEAMesh`) and are listed here by the module
that defines them; the module paths of those names are not part of the public API
([U6](../u/U6_stability.md)). The analysis modules that are not re-exported (the blade
runner, blade loads, ply failure, section loads, mesh convergence and the benchmark
problems) are documented by module path, which is how they are imported.

Materials, plies and laminates, the kinematic theories, hygrothermal states, failure
criteria and `PaganoPlate` belong to
[laminate-constitutive-model](https://samhughes-fea.github.io/laminate-constitutive-model/)
and are documented there, as `Airfoil` and `Station` are in
[implicit-geometry-kernel](https://samhughes-fea.github.io/implicit-geometry-kernel/).
`shell_fem` still passes both sets of names on, with a `DeprecationWarning`, until 0.4.0.

```{toctree}
:maxdepth: 1

elements
model
static
stability
results
backends
verification
```

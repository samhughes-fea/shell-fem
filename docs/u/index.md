# U · Use

The U manual is for anyone who builds a model with the package: how to install it,
a first model, how to do each task, and where every public name, default and limit
is listed. It says what to do; the derivations are in the [R manual](../r/index.md),
and the evidence that the results are correct is in the [V manual](../v/index.md).

## Documents

| Key | Title |
|---|---|
| U0 | [Introduction](U0_introduction.md): purpose, scope, related packages, how to cite |
| U1 | [Installation](U1_installation.md): requirements, the sibling packages and optional extras |
| U2 | [Tutorial](U2_tutorial.md): a first model, and the workflow every analysis follows |
| U3 | [Element library](U3_elements.md): choosing an element; shells, solids, links and springs |
| U4 | [Materials and laminates](U4_materials.md): ply books, orientation, hygrothermal loads |
| U5 | [Meshing and blade models](U5_meshing.md): structured meshes, Gmsh, blades, section properties, model checks |
| U6 | [Loads and supports](U6_loads.md) |
| U7 | [Solvers](U7_solvers.md): statics, buckling, vibration, mesh convergence, geometric nonlinearity |
| U8 | [Results and post-processing](U8_results.md): result levels, through-thickness stresses, failure, ParaView |
| U9 | [External solvers](U9_external_solvers.md): CalculiX, Nastran and the benchmark runner |
| U10 | [Conventions](U10_conventions.md): units, axes, DOFs and sign conventions |
| U11 | [Known limitations](U11_limitations.md) |
| U12 | [Stability, deprecation and migration](U12_stability.md) |
| U13 | [Worked examples](examples/index.md), one page per example, from its README |
| U14 | [API reference](../api/index.md), generated from the docstrings |

```{toctree}
:maxdepth: 1
:caption: U documents

U0_introduction
U1_installation
U2_tutorial
U3_elements
U4_materials
U5_meshing
U6_loads
U7_solvers
U8_results
U9_external_solvers
U10_conventions
U11_limitations
U12_stability
examples/index
../api/index
```

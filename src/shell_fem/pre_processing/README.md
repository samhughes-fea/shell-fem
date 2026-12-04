# pre_processing

Everything a solve needs, prepared but not solved. Nothing here imports
`processing` or later stages (`tests/test_layout.py`).

| Folder | Holds |
|---|---|
| `containers/` | `FEAMesh` (nodes, elements, sets, DOF numbering), `BoundaryConditions` |
| `element_library/` | shell, curved shell, discrete-Kirchhoff and layered solid elements; RBE2 / RBE3 links |
| `property_library/` | ply books (`Layup`) and material orientation on curved shells |
| `load_library/` | `LoadCase`, `LoadCombination` and blade span loads |
| `mesh_library/` | plate, panel, Gmsh and blade mesh builders, including the kernel shell mesh |
| `model_check.py` | `ModelChecker`: pre-solve model checks |

Import from the package root: `from shell_fem import FEAMesh, BoundaryConditions, LoadCase`.

- How to build models: [U3](https://samhughes-fea.github.io/shell-fem/u/U3_how_to.html)
- Element theory: [R1](https://samhughes-fea.github.io/shell-fem/r/R1_shell_kinematics.html) to [R5](https://samhughes-fea.github.io/shell-fem/r/R5_isogeometric.html)
- Layout of the package: [D1](https://samhughes-fea.github.io/shell-fem/d/D1_architecture.html)

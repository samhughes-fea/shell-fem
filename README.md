# shell-fem

[![tests](https://github.com/samhughes-fea/shell-fem/actions/workflows/tests.yml/badge.svg?branch=main)](https://github.com/samhughes-fea/shell-fem/actions/workflows/tests.yml)
[![CodeQL](https://github.com/samhughes-fea/shell-fem/actions/workflows/codeql.yml/badge.svg?branch=main)](https://github.com/samhughes-fea/shell-fem/actions/workflows/codeql.yml)
[![docs](https://github.com/samhughes-fea/shell-fem/actions/workflows/docs.yml/badge.svg?branch=main)](https://samhughes-fea.github.io/shell-fem/)
[![docs audit](https://github.com/samhughes-fea/shell-fem/actions/workflows/doc-audit.yml/badge.svg?branch=main)](https://github.com/samhughes-fea/shell-fem/actions/workflows/doc-audit.yml)
[![release](https://img.shields.io/github/v/tag/samhughes-fea/shell-fem?label=release&sort=semver)](https://github.com/samhughes-fea/shell-fem/releases)
[![python](https://img.shields.io/python/required-version-toml?tomlFilePath=https://raw.githubusercontent.com/samhughes-fea/shell-fem/main/pyproject.toml)](pyproject.toml)
[![licence](https://img.shields.io/github/license/samhughes-fea/shell-fem?label=licence)](LICENSE)
[![Ruff](https://img.shields.io/endpoint?url=https://raw.githubusercontent.com/astral-sh/ruff/main/assets/badge/v2.json)](https://github.com/astral-sh/ruff)

`shell-fem` is a Python package of layered shell and solid finite elements for
composite structures, blades above all (wind and tidal turbine blades, helicopter blades
and aircraft wings: sandwich and monolithic skins, spar caps and shear webs), from thin
plates to thick laminates. The ply and laminate behaviour it builds on is
[laminate-constitutive-model](https://github.com/samhughes-fea/laminate-constitutive-model),
and its names are imported from there; blade geometry and meshes come from
[implicit-geometry-kernel](https://github.com/samhughes-fea/implicit-geometry-kernel).

- Flat, curved, discrete-Kirchhoff (DKT, DKQ) and isogeometric Kirchhoff-Love shells,
  and layered Hex8 / Hex20 solids, with CLPT, FSDT, refined zig-zag and layerwise
  kinematics.
- Linear statics with many load cases on one factorisation, linear buckling, natural
  frequencies, and corotational geometrically nonlinear statics.
- Ply stresses through the thickness, σz and interlaminar shear from 3D equilibrium,
  and ply failure.
- Blade models on the geometry kernel's shell mesh, ply books with drops, and beam
  section properties (Timoshenko 6 × 6 and Timoshenko-Vlasov 7 × 7) from a shell model.
- Gmsh meshing, CalculiX and Nastran kernels, and ParaView export of every ply.

**The manual is the documentation site, <https://samhughes-fea.github.io/shell-fem/>.** Start with the
[tutorial](https://samhughes-fea.github.io/shell-fem/u/U2_tutorial.html), find a recipe in the
[how-to guides](https://samhughes-fea.github.io/shell-fem/u/U3_how_to.html), choose an element with
[U8](https://samhughes-fea.github.io/shell-fem/u/U8_choosing_an_element.html), and browse the
[example gallery](https://samhughes-fea.github.io/shell-fem/u/U9_examples.html). The theory of every element and solver is in
the [R manual](https://samhughes-fea.github.io/shell-fem/r/index.html), the evidence in the [V manual](https://samhughes-fea.github.io/shell-fem/v/index.html), and
how the package is built, tested and released in the [D manual](https://samhughes-fea.github.io/shell-fem/d/index.html).

![Computed over reference against degrees of freedom for every shell element on the shell obstacle course](examples/27_shell_obstacle_course/figures/shell_obstacle_course.png)

*Every shell element on the shell obstacle course (Scordelis-Lo roof, pinched cylinder
and hemisphere, twisted beam): computed over reference against degrees of freedom
([V3](https://samhughes-fea.github.io/shell-fem/v/V3_shell_obstacle_course.html), example 27).*

## Install

The package is not on PyPI yet, and neither are its two suite dependencies, so they
are pinned in `requirements/`. The constitutive model (`suite.txt`) is always needed.
The geometry kernel (`geometry.txt`, the `blade` extra) is needed only for blade shell
models on its shell mesh; it loads the system GEOS library (`apt install libgeos-dev`,
`brew install geos` or `conda install geos`). From a clone:

```bash
pip install -r requirements/suite.txt
pip install -r requirements/geometry.txt   # only for blade models on the kernel's mesh
pip install -e .              # NumPy only (dense solver)
pip install -e ".[examples]"  # + SciPy, matplotlib and Gmsh for the examples
```

Python 3.11 or newer. The extras (`blade`, `sparse`, `gmsh`, `examples`, `dev`, `docs`) are in
[U1](https://samhughes-fea.github.io/shell-fem/u/U1_installation.html).

## A first model

A simply supported quasi-isotropic plate under pressure and a cool-down, with the ply
stresses and a failure index through one element. The [tutorial](https://samhughes-fea.github.io/shell-fem/u/U2_tutorial.html)
walks through it.

```python
from laminate_constitutive_model import FSDTModel, HashinCriterion, HygrothermalState, Laminate, create_default_library
from shell_fem import DOF, BoundaryConditions, ExactStressRecoverer, FEAMesh, LoadCase, StructuralGlobalSolver

card = create_default_library().get("T300/5208")
laminate = Laminate.from_angles(card, [0, 45, -45, 90], ply_thickness=0.25e-3)
mesh = FEAMesh.rectangular_plate(0.2, 0.2, 10, 10, laminate, FSDTModel())

bcs = BoundaryConditions()
edges = {n for axis in (0, 1) for v in (0.0, 0.2) for n in mesh.nodes_on_line(axis, v)}
bcs.fix(edges, [DOF.UZ])
bcs.fix([mesh.closest_node((0, 0))], [DOF.UX, DOF.UY])
bcs.fix([mesh.closest_node((0.2, 0))], [DOF.UY])

loads = LoadCase().add_pressure(1e3).set_hygrothermal(HygrothermalState(delta_temperature=-50))
result = StructuralGlobalSolver().solve(mesh, bcs, loads)

element = mesh.element(56)
profile = ExactStressRecoverer().through_thickness_profile(
    element, result.element_displacements(56), state=loads.state_for(56))
for p in profile:
    print(p.ply_index, p.z, p.stress_material, HashinCriterion("3d").evaluate(
        p.material_stress_3d(), laminate.plies[p.ply_index].material.strength).index)
```

## Related packages

| Package | Holds |
| --- | --- |
| [implicit-geometry-kernel](https://github.com/samhughes-fea/implicit-geometry-kernel) | `Airfoil`, `Station`, `BladeGeometry`, the blade shell mesh and the implicit section geometry |
| [laminate-constitutive-model](https://github.com/samhughes-fea/laminate-constitutive-model) | materials, plies, laminates, ABD, the CLPT / FSDT / RZT / layerwise section stiffness, failure criteria, `PaganoPlate` |
| **shell-fem** (this one) | shell and solid elements, solvers, stress recovery, ply books, blade models, beam section properties from a shell model |
| [anisotropic-section-model](https://github.com/samhughes-fea/anisotropic-section-model) | thin-walled and solid beam-section theory; it never imports this package, nor this package it |

## Contributing, citing and licence

[CONTRIBUTING.md](CONTRIBUTING.md) and the [D manual](https://samhughes-fea.github.io/shell-fem/d/index.html) say how to
change the package; [CHANGELOG.md](CHANGELOG.md) lists every release.
[CITATION.cff](CITATION.cff) says how to cite it. MIT; see [LICENSE](LICENSE).

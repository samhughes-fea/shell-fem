# shell-fem

[![tests](https://github.com/samhughes-fea/shell-fem/actions/workflows/tests.yml/badge.svg?branch=main)](https://github.com/samhughes-fea/shell-fem/actions/workflows/tests.yml)
[![CodeQL](https://github.com/samhughes-fea/shell-fem/actions/workflows/codeql.yml/badge.svg?branch=main)](https://github.com/samhughes-fea/shell-fem/actions/workflows/codeql.yml)
[![docs](https://github.com/samhughes-fea/shell-fem/actions/workflows/docs.yml/badge.svg?branch=main)](https://samhughes-fea.github.io/shell-fem/)
[![docs audit](https://github.com/samhughes-fea/shell-fem/actions/workflows/doc-audit.yml/badge.svg?branch=main)](https://github.com/samhughes-fea/shell-fem/actions/workflows/doc-audit.yml)
[![release](https://img.shields.io/github/v/tag/samhughes-fea/shell-fem?label=release&sort=semver)](https://github.com/samhughes-fea/shell-fem/releases)
[![python](https://img.shields.io/python/required-version-toml?tomlFilePath=https://raw.githubusercontent.com/samhughes-fea/shell-fem/main/pyproject.toml)](pyproject.toml)
[![licence](https://img.shields.io/github/license/samhughes-fea/shell-fem?label=licence)](LICENSE)
[![Ruff](https://img.shields.io/endpoint?url=https://raw.githubusercontent.com/astral-sh/ruff/main/assets/badge/v2.json)](https://github.com/astral-sh/ruff)

`shell-fem` is a Python package of layered shell and solid finite elements for the
linear static analysis of composite structures, blades above all (wind and tidal
turbine blades, helicopter blades and aircraft wings: sandwich and monolithic skins,
spar caps and shear webs), from thin plates to thick laminates. The ply and laminate
behaviour it builds on (materials, laminates, the kinematic theories and failure
criteria) is
[laminate-constitutive-model](https://github.com/samhughes-fea/laminate-constitutive-model),
whose public names are re-exported here. Both were split out of
composite-laminate-model.

The documentation site is at **<https://samhughes-fea.github.io/shell-fem/>**: a user
manual (tutorial, how-to recipes, an element chooser and the example gallery), the theory
of every element and solver, the validation evidence, the development notes and an API
reference generated from the docstrings.

- a blade section builder: airfoils, chordwise skin regions, spar caps and shear webs,
  twist, taper and pitch axis, and beam section properties extracted from the shell
  model: the Timoshenko 6 × 6 stiffness with all its couplings (and the classical
  4 × 4 inside it), the Timoshenko-Vlasov 7 × 7 with the warping DOF, and the shear,
  tension and mass centres
- shell meshes straight from the implicit section geometry of
  [implicit-geometry-kernel](https://github.com/samhughes-fea/implicit-geometry-kernel)
  (`BladeBuilder.from_shell_mesh` on the kernel's own shell mesh): any of its 40 section
  layouts, lofted along the span
- ply books: laminates defined ply by ply over element sets, with ply drops and
  per-ply results
- 3D orthotropic materials, plies and laminates, with temperature-dependent properties
- four kinematic theories: CLPT, FSDT, refined zig-zag (RZT) and layerwise, the
  last two with their own zig-zag / interface DOFs
- Tri3, Quad4 and Quad8 composite shell elements, and curved Quad8 / Tri6 shells,
  behind one `ShellElement` interface
- layered Hex8 / Hex20 solids for 3D detail (ply drops, bonded joints), tied into a
  shell model
- rigid (RBE2) and distributing (RBE3) links for load introduction and measurement
- material orientation on curved shells, laminate offsets, springs and skew supports
- pressure fields, line loads, body loads and hygrothermal (thermal and moisture) loads;
  many load cases with one factorisation, and load combinations
- through-thickness stress recovery, including σz and interlaminar shear from 3D equilibrium
- failure criteria (with a delamination onset check)
- Pagano's exact 3D solution as a built-in benchmark
- structured and Gmsh meshing, and pre-solve model checks
- pluggable solver kernels: native NumPy/SciPy, CalculiX and MSC/NX Nastran
- ParaView (VTK) export of the model and of every ply

```
.
├── pyproject.toml                          package metadata (name shell-fem, version from __init__)
├── LICENSE                                 MIT
├── CHANGELOG.md
├── RELEASING.md                            how to cut a release (PyPI publishing is manual and off by default)
├── src/
│   └── shell_fem/                          shell and solid FEA
│       ├── __init__.py                     public API and __version__ (pyproject reads it)
│       ├── pre_processing/                 prepares the model; solves nothing
│       │   ├── containers/                 FEAMesh (nodes, elements, sets, DOF numbering), BoundaryConditions
│       │   ├── element_library/            shell.py (ShellElement, Tri3 / Quad4 / Quad8), curved_shell.py (curved
│       │   │                               Quad8 / Tri6), solid.py (layered Hex8 / Hex20), connectors.py (RBE2, RBE3)
│       │   ├── property_library/           layup.py (ply books, ply drops), orientation.py (material directions)
│       │   ├── load_library/               load_case.py: LoadCase, LoadCombination, line, body, traction and
│       │   │                               centrifugal loads; blade_loads.py: spanwise force, torque and
│       │   │                               pressure per span bay, clamp_root
│       │   ├── mesh_library/               builders.py (plates, panels), gmsh.py, blade.py (BladeBuilder,
│       │   │                               BladeMesh), blade_kernel_mesh.py (from_shell_mesh on the
│       │   │                               kernel's own shell mesh, PCOMP assignment)
│       │   └── model_check.py              ModelChecker: quality, slenderness, units, supports
│       ├── processing/                     computes; one folder per analysis type
│       │   ├── static/operations/          one class per solve stage (see below), linear solvers, system states
│       │   ├── static/results/             SolutionResult, primary results, ResultsExtractor, stress recovery,
│       │   │                               3D-equilibrium σz and interlaminar shear, section_loads.py
│       │   │                               (internal loads at every span cut)
│       │   ├── buckling/                   linear_buckling stages in operations.py; LinearBucklingRunner
│       │   │                               stages in geometric.py, eigen.py and results/
│       │   ├── nonlinear/                  Newton equilibrium: corotational shells (corotational.py),
│       │   │                               finite rotations, tangent assembly, the Newton increment
│       │   ├── vibration/                  shell natural frequencies and mode shapes
│       │   ├── eigenpairs.py               dense and ARPACK solves for linear_buckling and vibration
│       │   └── stage_log.py                blade.stage timing reports
│       ├── simulation_runner/              sequences the stages and owns the results
│       │   ├── static/                     LinearStaticRunner, StructuralGlobalSolver, solve_kernel_pcomp
│       │   ├── buckling/                   linear_buckling and LinearBucklingRunner
│       │   ├── nonlinear/                  GeometricNonlinearRunner (load or displacement control)
│       │   ├── blade/                      BladeStaticRunner: load cases and combinations on a clamped blade,
│       │   │                               root loads, section loads along the span, deflection and twist,
│       │   │                               optional buckling
│       │   ├── vibration/                  vibration_modes (blade modes; a rotor is not assembled)
│       │   └── backends/                   FEAKernel + native / CalculiX / Nastran adapters and deck writers
│       ├── post_processing/                vtk.py (ParaView files, one cell per ply),
│       │                                   beam_section_properties.py (6 x 6 / 7 x 7 from the shell model)
│       ├── verification/                   shell obstacle course (Scordelis-Lo, pinched cylinder and hemisphere,
│       │                                   twisted beam), buckling benchmarks (plates, column, cylinder),
│       │                                   blade benchmarks (tube in bending, torsion, rotation),
│       │                                   nonlinear benchmarks (Sze, Liu and Lo 2004),
│       │                                   Pagano stress verifier, benchmark runner (shell-fem-benchmarks)
├── examples/                               worked examples with figures (see examples/README.md)
└── tests/                                  pytest suite
```

A linear static solve is a sequence of stage classes in `processing/static/operations`,
each one engineering step from one system state to the next, and
`simulation_runner/static/LinearStaticRunner` runs them in order:

| stage | step | output |
|---|---|---|
| `AssembleGlobalSystem` | element stiffness and springs into global K | `GlobalSystem` |
| `ConstrainGlobalSystem` | supports and multi-point constraints as U = T q + g | `ConstrainedSystem` |
| `ReduceConstrainedSystem` | K_r = Tᵀ K T | `ReducedSystem` |
| `SolveReducedSystem` | factorise once, then K_r q = Tᵀ (F − K g) for each load case | `FactorisedSystem`, q |
| `AssembleLoadVector` | nodal, pressure, traction, line, body, centrifugal and hygrothermal loads into F | F |
| `ReconstructGlobalField` | U = T q + g | U |
| `ComputePrimaryResults` | reactions R = K U − F | `SolutionResult` |

```python
results = LinearStaticRunner(mesh, bcs, [dead, wind], [LoadCombination("uls", {"dead": 1.35, "wind": 1.5})]).execute().get_results()
results["uls"].displacements, results.diagnostics.phase_times   # wall time of each stage
```

`StructuralGlobalSolver().solve(...)` / `solve_many` / `solve_combinations` run the same stages.

`linear_buckling(mesh, bcs, load_case, n_modes=1)` returns the positive load factors of that
reference load and the modes. `LinearBucklingRunner` runs the same static stages, then
geometric stiffness of the membrane prestress, a dense or Lanczos eigen-solve (positive
load factors, or both signs) and `ComputeBucklingModes`.

```python
factors = linear_buckling(mesh, bcs, load, n_modes=1).load_factors
results = LinearBucklingRunner(mesh, bcs, load, n_modes=4).execute().get_results()
results.critical_load_factor, results[0].displacement_array()   # lowest factor, first mode shape
```

`GeometricNonlinearRunner` solves large-displacement statics by Newton's method. Every shell
element is wrapped in an element-independent corotational formulation (Rankin and Brogan;
Felippa and Haugen 2005): a best-fit frame follows each element through large rigid
rotations, the element's own linear stiffness acts on what is left, and the quadratic
elements add second-order membrane strains for the rotation within them. The tangent is
consistent (quadratic convergence), and at the start of a path it reproduces the geometric
stiffness of linear buckling. Prescribed values scale with the load factor, which gives
displacement control.

```python
results = GeometricNonlinearRunner(mesh, bcs, load, load_factors=np.linspace(0.1, 1.0, 10)).execute().get_results()
lam, w = results.node_path(tip, DOF.UZ)            # load factor and deflection along the path
results.final.positions, results.final.reactions   # deformed node coordinates, f_int - lambda F
```

Imports point one way only: pre_processing ← processing ← simulation_runner ←
post_processing (checked by `tests/test_layout.py`).

## Install

The package is not on PyPI yet. It depends on
[implicit-geometry-kernel](https://github.com/samhughes-fea/implicit-geometry-kernel)
and [laminate-constitutive-model](https://github.com/samhughes-fea/laminate-constitutive-model),
so install those first, then this package from a clone. The kernel loads the
system GEOS library (`apt install libgeos-dev`, `brew install geos` or
`conda install geos`):

```bash
pip install "implicit-geometry-kernel @ git+https://github.com/samhughes-fea/implicit-geometry-kernel@v0.9.6"
pip install "laminate-constitutive-model @ git+https://github.com/samhughes-fea/laminate-constitutive-model@v0.2.0"
pip install -e .             # NumPy only (dense solver)
pip install -e ".[sparse]"   # + SciPy sparse solver
pip install -e ".[gmsh]"     # + Gmsh meshing
pip install -e ".[examples]" # + SciPy, matplotlib and Gmsh for the examples
pip install -e ".[dev]"      # everything above, plus pytest, build and twine
pytest                       # run the test suite
```

Python 3.11 or newer. NumPy is required, and the geometry kernel brings Shapely and
Numba. SciPy is optional: without it the solver falls back to dense Cholesky.

### Related packages

| Package | Holds | Depends on |
| --- | --- | --- |
| [implicit-geometry-kernel](https://github.com/samhughes-fea/implicit-geometry-kernel) | `Airfoil`, `Station`, `BladeGeometry`, the blade shell mesh and the implicit section geometry: 40 structural layouts, wall midlines and cells at any span position | numpy, numba, system GEOS (`libgeos-dev`) |
| [laminate-constitutive-model](https://github.com/samhughes-fea/laminate-constitutive-model) | materials, `Ply`, `Laminate`, ABD, the CLPT / FSDT / RZT / layerwise section stiffness, hygrothermal states, failure criteria, `PaganoPlate` | numpy |
| **shell-fem** (this one) | shell and solid elements, solver, constraints and links, stress recovery, layups, Gmsh, CalculiX and Nastran kernels, `BladeBuilder`, `beam_section_properties` | the geometry kernel and the constitutive model |
| [anisotropic-section-model](https://github.com/samhughes-fea/anisotropic-section-model) | `ThinWalledSection`, `RestrainedTorsionBeam`, `GeneralizedBeam`, `TimoshenkoBeam`: thin-walled beam-section theory | the constitutive model |

Shell physics and beam-section physics stay apart: this package never imports the
section model (`tests/test_import_boundary.py` checks it), and the section model never
extracts properties from a shell model. They meet in the section model's tests and
examples. `Airfoil` and `Station` are re-exported here from
the geometry kernel, and the constitutive model's public names (`Laminate`,
`FSDTModel`, `create_default_library`, ...) from it, so a model can be built from
`shell_fem` alone.

## Quick start

```python
from shell_fem import (
    DOF, BoundaryConditions, ExactStressRecoverer, FEAMesh, FSDTModel,
    HashinCriterion, HygrothermalState, Laminate, LoadCase,
    StructuralGlobalSolver, create_default_library,
)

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

## Blade structures

The blade mesh is the geometry kernel's (its decision 0005).
`implicit_geometry_kernel.BladeGeometry` lofts one of the kernel's 40 section layouts
(skins, spar caps, any number of webs, cap bands and boxes) between `Station`s (chord,
airfoil, twist, pitch axis), and `implicit_geometry_kernel.mesh.shell_mesh` meshes it:
quads on the skin and web mid-surfaces, rib faces and the tip closure, one conforming
sheet whose cells carry their partition, layers and cap eccentricity.
`quadratic_shell_mesh` turns it into curved 8-node quads and 6-node triangles (kernel
decision 0021). `BladeBuilder.from_shell_mesh` builds the shell model on that mesh with
no remeshing:

```python
from implicit_geometry_kernel import Airfoil, BladeGeometry, Station
from implicit_geometry_kernel.mesh import quadratic_shell_mesh, shell_mesh
from shell_fem import BladeBuilder, BoundaryConditions, FSDTModel, beam_section_properties

stations = [Station(0.0, 1.2, Airfoil.naca4("0024"), pitch_axis=0.35),
            Station(10.0, 0.6, Airfoil.naca4("0018"), twist=-6.0, pitch_axis=0.35)]
geo = BladeGeometry(stations, "2D-F-LC-0R", skin.thickness, spar_cap_thickness=cap.thickness,
                    shear_web_thickness=web.thickness, web_positions=(0.2, 0.5), pitch_axis=0.35)
mesh = quadratic_shell_mesh(shell_mesh(geo, h=0.05), geo)
blade = BladeBuilder.from_shell_mesh(mesh, geo, exclude=("tip_closure",)).build(
    {"skin": skin, "cap": cap, "web": web}, FSDTModel())

bcs = BoundaryConditions().clamp(blade.nodes("root"))
props = beam_section_properties(blade)   # of a prismatic segment
props.stiffness_6x6, props.stiffness, props.shear_centre, props.mass_per_length, props.bend_twist_coupling
props = beam_section_properties(blade, warping=True, end_ribs=0.2)   # adds stiffness_7x7, EGamma
```

**Section stiffness: 4 × 4, 6 × 6 and 7 × 7.** The matrices nest, and each adds a
deformation the one before leaves out:

| Matrix | Strains | Forces | Adds |
|---|---|---|---|
| `stiffness` (4 × 4, classical) | ε, κx, κy, κz | N, Mx, My, Mz | extension, bending, Saint-Venant torsion and their couplings |
| `stiffness_6x6` (Timoshenko) | γx, γy, ε, κx, κy, κz | Fx, Fy, N, Mx, My, Mz | transverse shear and its couplings with twist (the shear centre) and bending |
| `stiffness_7x7` (Timoshenko-Vlasov) | ... and κz′ | ... and the bimoment B | restrained warping: EΓ, with Benscoter's warping shear stiffness S alongside |

The 6 × 6 is in the BeamDyn / windIO order, about the reference point, with
γx = u_x′ − θy and γy = u_y′ + θx. The 4 × 4 is the 6 × 6 with the shear forces free,
so it is what an Euler-Bernoulli code wants. `transform_beam_stiffness(K, offset,
angle)` moves a 6 × 6 to another point or turns its axes.
[anisotropic-section-model](https://github.com/samhughes-fea/anisotropic-section-model)'s
`ThinWalledSection` gives the same matrices from thin-wall theory, from no shell model
at all. The two share no code, and its
[example 03](https://github.com/samhughes-fea/anisotropic-section-model/tree/main/examples/03_timoshenko_vlasov_stiffness/)
compares them with each other and with the published IEA 15 MW 6 × 6.

- **Geometry.** z is the span, x the chord (leading to trailing edge) and y the
  thickness, with the pitch axis at x = 0. Skin nodes lie on the skin mid-surface,
  half the skin thickness inside the outer mould line.
- **Laminates.** `build` looks laminates up by the kernel's layer label, then the
  label before `:`, then kind: `{"skin": ..., "cap": ..., "web": ..., "rib": ...}`
  or `{"spar_cap_suction_surface": ..., "shear_web_1": ...}`, so the two caps can
  differ (bend-twist or extension-twist coupling). A spar cap is stacked on the skin
  inside it and the stack takes the kernel's offset. `build_pcomp` takes one
  `PcompAssignment` (plies inside to outside, offset) per kernel element instead, for
  laminates that change from partition to partition, such as the kernel's stepped
  sub-partitions (`SubPartition`) carrying PreComp sectors (examples 24 and 25).
- **Sets.** An element set per kernel region and partition (`spar_cap_suction_surface`,
  `skin_pressure_surface:trailing_edge`, `shear_web_0`, ...), and `skin`, `caps`,
  `webs`, `ribs`, `tip_closure`, `all`; node sets `root`, `tip` and one per web.
  `blade.source_elements[i]` gives the shell elements made from kernel element `i`.
- **Elements.** The kernel's linear mesh gives `quad4` and `tri3`, its curved mesh
  `quad8_curved` and `tri6`. Both keep the torsional stiffness of thick-walled
  sections, because the skins are meshed on their mid-surface (see Limitations).
- **Open segments.** `exclude=("tip_closure",)` leaves the kernel's tip closure out.
  Ribs, web ends and the tip closure otherwise come with the mesh, so a blade whose
  webs start and stop along the span needs no splitting.

`add_reference_node`, `rigid_link` (RBE2) and `distributing_link` (RBE3) bring
section loads from an aeroelastic code into the model, and measure section motion.
See examples [20](https://github.com/samhughes-fea/shell-fem/tree/main/examples/20_blade_beam_properties/),
[21](https://github.com/samhughes-fea/shell-fem/tree/main/examples/21_spar_cap_ply_drops/) and [23](https://github.com/samhughes-fea/shell-fem/tree/main/examples/23_blade_segment/).

The station mesher (`BladeBuilder(stations, regions, webs, ...)`) and
`BladeBuilder.from_geometry` were removed in 0.3.0; see
[docs/conventions/DEPRECATED.md](docs/conventions/DEPRECATED.md).

## Beam-section theory

Torsion beyond Saint-Venant (restrained warping, the bimoment, GBT distortion and
ribs), thin-wall 6 × 6 and 7 × 7 stiffness, Timoshenko beams, and the bending and
axial hierarchy (shear lag, distortion, end effects) live in
[anisotropic-section-model](https://github.com/samhughes-fea/anisotropic-section-model),
which builds on this package's `Laminate`. Its examples check each layer against
shell models built here.

## Ply books, solids and ParaView

```python
from shell_fem import Layup, PlyDefinition, solid_block, couple_shell_to_solid, write_vtu

plies = [PlyDefinition("cap_12", glass, 1.0e-3, 0.0, elements="spar_cap", region=lambda x: x[2] < 4.0), ...]
layup = Layup(plies, reference="top")
layup.apply(mesh, blade.element_sets)
layup.check_drops(mesh, max_per_step=2, element_sets=blade.element_sets)
worst = layup.ply_failure(solution, TsaiWuCriterion())     # per named ply

block = solid_block(mesh, laminate, 0.01, 0.01, 14, 2, element="hex20")   # layered solids
couple_shell_to_solid(mesh, bcs, shell_edge_nodes, block.nodes("x0"))

write_vtu("out/blade", solution, TsaiWuCriterion(), layered=True)   # model and one cell per ply
```

- **Layups.** Plies are listed from the inside out; each covers an element set,
  optionally cut by a region function. Every element gets the stack of plies over
  it, `drops` lists the edges where plies stop and `ply_table` gives each ply's
  area and mass.
- **Solids.** `LayeredHex8Element` (with incompatible modes) and
  `LayeredHex20Element` take a laminate through their thickness and give the full
  3D stress state, plus a consistent mass matrix and Cauchy-stress geometric
  stiffness so a solid patch runs in modal and linear buckling, not only static.
  `merge_coincident_nodes` joins solid blocks and
  `couple_shell_to_solid` ties shell edges to solid faces. See
  [example 22](https://github.com/samhughes-fea/shell-fem/tree/main/examples/22_ply_drop_solid_detail/).
- **ParaView.** `write_vtu` writes the deformed model with displacements, stress
  resultants and failure indices, plus a second file with one cell per ply,
  offset through the thickness; `write_pvd` collects several load cases.

## Results at every level

`ResultsExtractor` turns a solution into arrays at each level of fidelity:

```python
from shell_fem import EquilibriumStressRecoverer, ResultsExtractor, TsaiWuCriterion, ply_stack_stress_strain

ex = ResultsExtractor(result, load_case=loads, criterion=TsaiWuCriterion())
ex.gauss_points()   # strains and N, M, Q at the 2x2 Gauss points
ex.ply_points()     # ply stresses (global and fibre axes) and failure indices
ex.elements()       # element N, M, Q, strain-energy split, worst ply
ex.nodes()          # displacements, reactions, extrapolated and averaged N, M, Q
ex.totals()         # strain energy, external work, reaction sums, equilibrium residual
ex.formulation()    # B, C_ee, C_ss, N, J, weights at the same recovery points
ex.to_csv("results/")

ply_stack_stress_strain(result)  # same ply field; constitutive recovery
ply_stack_stress_strain(result, recoverer=EquilibriumStressRecoverer(result, loads))
```

For the bilinear element, moments and stresses are most accurate at element
centroids (O(h²) convergence); nodal values are smoothed for plotting. See
[example 03](https://github.com/samhughes-fea/shell-fem/tree/main/examples/03_result_fidelity/).

The constitutive shell stresses have no σz, and FSDT's interlaminar shear jumps
between plies. `EquilibriumStressRecoverer` integrates the 3D equilibrium
equations through the thickness for any theory, and checks every ply interface
for delamination onset:

```python
from shell_fem import EquilibriumStressRecoverer

rec = EquilibriumStressRecoverer(result, loads)
tau_yz, tau_xz, sigma_z = rec.transverse_stresses(element, 0.0, 0.0, z)
worst = rec.critical_interface()     # DelaminationOnsetCriterion by default
```

See [example 02](https://github.com/samhughes-fea/shell-fem/tree/main/examples/02_through_thickness_stresses/) and
[example 17](https://github.com/samhughes-fea/shell-fem/tree/main/examples/17_pagano_benchmark/), which checks it against Pagano's
3D solution.

## Elements, orientation and loads

```python
from shell_fem import BladeBuilder, LoadCombination, RectangularPlateBuilder

mesh = RectangularPlateBuilder(0.4, 0.2, 20, 10, element="quad8").build(laminate, RefinedZigZagModel())
blade = BladeBuilder.from_shell_mesh(mesh, geo, material_axis=(0.0, 0.0, 1.0))   # 0° along the span (default)

bcs.add_spring([node], [DOF.UZ], 5e5).fix_direction(edge_nodes, (1.0, 1.0, 0.0))
cases = [LoadCase("dead").add_body_load((0, 0, -9.81)),
         LoadCase("wind").add_pressure(lambda x: 800.0 * x[2]),
         LoadCase("tip").add_line_load(tip_nodes, (0.0, 0.0, -50.0))]
results = StructuralGlobalSolver().solve_combinations(
    mesh, bcs, cases, [LoadCombination("ULS", {"dead": 1.35, "wind": 1.5, "tip": 1.0})])
```

- **Elements.** The curved `"quad8_curved"` (default), `"quad4_curved"` (MITC4) and
  `"tri6"`, the flat `"quad4"`, `"tri3"` and `"quad8"`, and the Kirchhoff-Love
  `"tri3_dkt"` and `"quad4_dkq"`, everywhere a mesh is built (`FEAMesh.rectangular_plate`
  stays a Quad4 helper); `FEAMesh.add_element` picks the type from the node count, and new
  element classes plug in through `ElementRegistry`.
- **Orientation.** `material_axis` (a vector, `CylindricalDirection`, or
  `FieldDirection(f)`) sets each element's 0° direction; by default it is the
  global x axis projected onto the element.
- **Offsets.** `Laminate(..., offset=d)` or `laminate.with_offset(d)` puts the
  reference surface at distance d below the mid-plane (d = h/2: reference on the
  bottom face).
- **Checks.** `ModelChecker().check(mesh, bcs)` reports distorted or warped
  elements, CLPT on thick plates, likely unit mix-ups and missing supports.

See [example 18](https://github.com/samhughes-fea/shell-fem/tree/main/examples/18_element_comparison/) and
[example 19](https://github.com/samhughes-fea/shell-fem/tree/main/examples/19_load_combinations/).

## Meshing with Gmsh

`FEAMesh.rectangular_plate` covers structured rectangles. For anything else,
mesh the geometry in [Gmsh](https://gmsh.info) and import it. Physical surfaces
choose the laminate of each region, and every physical group becomes a named
node set for supports and loads:

```python
from shell_fem import CircularHole, GmshMeshImporter, GmshPlateBuilder

importer = GmshMeshImporter({"skin": skin, "doubler": doubler}, FSDTModel())
gm = importer.from_file("panel.geo")        # or .step / .brep (meshed in quads), or a .msh
bcs.fix(gm.nodes("clamped_edge"), [DOF.UX, DOF.UY, DOF.UZ])

# A plate with holes, meshed in graded quads straight from Python:
gm = GmshPlateBuilder(0.3, 0.15, [CircularHole(0.15, 0.075, 0.005)], size=0.012, hole_size=0.0003).build(
    GmshMeshImporter(laminate, FSDTModel()))
```

Tri3, Quad4 and Quad8 cells (Gmsh types 2, 3 and 16) are imported, in any mix.
`GmshPlateBuilder(..., element="quad4")` and `from_file(..., element=...)` set the
Gmsh options (`"quad8_curved"` by default, `"tri3"`, `"quad4"`, `"quad8"`, `"tri6"` or
`"quad_dominant"`); 8-node quads read from a `.msh` file become curved Quad8 unless
the importer is given `curved=False`; for Quad8 in
your own models use `Mesh.ElementOrder = 2` with `Mesh.SecondOrderIncomplete = 1`. Gmsh is
optional: `pip install -e ".[gmsh]"`; headless Linux machines also need
`libglu1-mesa`. See [example 08](https://github.com/samhughes-fea/shell-fem/tree/main/examples/08_open_hole_gmsh/).

## Examples

[`examples/`](examples/) holds twenty-six worked examples, each in its own folder
with a script, its figures and a README that walks through the model. Examples
01–19 cover the laminate mechanics underneath: the kinematic theories,
through-thickness stresses, result fidelity, hygrothermal loads, failure criteria
and envelopes, Gmsh meshing, sandwich panels, bending-twist
coupling, design sweeps, solver scaling, a CalculiX cross-check, the Pagano 3D
benchmark, the element types and load combinations. Examples 20–23 are blade
structures: beam properties and bend-twist tailoring, spar cap ply drops, the 3D
stresses at a ply drop, and a sandwich blade segment checked against a beam. Examples
24 and 25 validate the blade tools on the IEA 15 MW published blade: section
properties against PreComp and the published data, and a 20 m segment against
CalculiX. Run them all with `python examples/run_all.py`.

The torsion, section-stiffness and bending examples (27 to 32 before the split) are now
examples 01 to 06 of
[anisotropic-section-model](https://github.com/samhughes-fea/anisotropic-section-model/tree/main/examples/).

## Benchmark runner

```bash
shell-fem-benchmarks --n 10 --work-dir benchmark_runs   # installed with pip install -e .
```

This builds a simply supported 200 mm square plate with the asymmetric stack `[0/45/-45/90/0/90]` in T300/5208, loaded by 1 kPa pressure and a 50 K cool-down. It then:

1. runs the native, CalculiX and Nastran kernels in turn, timed with `perf_counter`
2. prints a summary of the maximum absolute displacements and runtimes
3. compares the four native kinematic models
4. prints failure indices at the centre element
5. reports error statistics (MAE, max error, RMS) for displacements and ply-stress profiles from each external solver against the native engine

If `ccx` or `nastran` is not on the `PATH`, that kernel still writes its input deck and is reported as `skipped`, so the run always completes.

## Conventions

| Item | Convention |
|---|---|
| Units | Any consistent set. The default material library is SI (Pa, m, 1/K). |
| Material axes | 1 = fibre, 2 = in-plane transverse, 3 = thickness. 3D Voigt order is [11, 22, 33, 23, 13, 12]. |
| Ply angle | Degrees, counter-clockwise about the element normal from the element's material axis (by default global X projected onto the element plane; set with `material_axis`). |
| Stacking | Plies are listed bottom to top. z is measured from the reference surface, which is the mid-plane unless the laminate has an `offset`. |
| DOFs | Six per node: [u, v, w, θx, θy, θz], with u = u0 + z·θy and v = v0 − z·θx. Full RZT adds 2 zig-zag amplitudes per node and layerwise 2 per internal interface; fix them with `EnrichedDOF.X / Y / ALL`. |
| Shear vectors | [γyz, γxz] in global axes and [γ23, γ13] in material axes, so Q_s = diag(G23, G13). |
| Pressure | Positive pressure acts along the element normal (counter-clockwise node order). |

## Theory notes

- **Q̄ transform.** `Q̄ = T⁻¹ Q R T R⁻¹`, where R is the Reuter matrix. The tests check it against the Tsai–Pagano invariant form at every angle.
- **Kirchhoff-Love (DKT and DKQ).** `"tri3_dkt"` (`DKTShellElement`, Batoz, Bathe and Ho 1980) and `"quad4_dkq"` (`DKQShellElement`, Batoz and Ben Tahar 1982) are true Kirchhoff-Love shells: the membrane and drilling term of Tri3 and Quad4 (with its incompatible modes) and discrete Kirchhoff bending, with the Kirchhoff constraint imposed exactly along each edge and no shear energy. They take `CLPTModel()` (A, B and D are used, its penalty shear is not) and refuse shear-deformable kinematics. Both pass the constant-curvature patch test exactly and converge to the CLPT Navier plate at any thickness (DKQ 1.0003 and DKT 0.9986 at 16 × 16), and neither locks on the thin pinched hemisphere (example 27). DKQ is the better of the two: 1.02 on the pinched cylinder at 16 × 16 where Quad4 gives 0.93. DKT's constant-strain membrane makes it weak on membrane-dominated shells (Scordelis-Lo 0.86 at 16 × 16). Build them with `RectangularPlateBuilder(..., element="quad4_dkq")` or `FEAMesh.add_element(..., element_type="quad4_dkq")`.
- **Curved MITC4.** `"quad4_curved"` (`CurvedQuad4ShellElement`, Dvorkin and Bathe 1984) is the textbook four-node degenerated shell: bilinear geometry, a director at each node, global rotations with the drilling term of the curved elements, covariant transverse shear tied at the edge midpoints (MITC4), and the incompatible membrane modes of Quad4 (`membrane="standard"` turns them off). On a bilinear quad the curvature has to come from the directors, so pass `directors=` (4 × 3 unit normals of the true surface, shared by neighbouring elements); the structured builders do this from their exact geometry, and without them each node takes its own element's normal (a warped facet). Six rigid-body modes on warped and curved elements, the membrane patch test on distorted quads, and within 1% of Quad4 on the roof, cylinder and hemisphere, where it is free of locking. Its gain over Quad4 is the twisted beam (0.995 and 0.987 at 12 elements, where Quad4 is 26–31% too flexible). Like every MITC4 it keeps a mild membrane locking on the thin pinched cylinder at coarse meshes (0.38 at 8 × 8 for R/t = 1000, 0.92 at 32 × 32).
- **MITC6 Tri6.** `"tri6"` ties both transverse shear (a rotated Raviart-Thomas field of degree 1, tied at two Gauss points per edge and the element means) and membrane strains. The membrane interpolates the covariant strains along the three edge directions (e_rr, e_ss and e_qq along edge 2-3) linearly, tied at the two Gauss points of each edge and to their element means; e_rs = (e_rr + e_ss − e_qq)/2. This keeps six rigid-body modes, treats the three edges alike, passes the membrane patch test on straight-sided triangles, and removes the membrane locking of the quadratic triangle (thin pinched hemisphere 0.98 at 8 × 8, from 0.05).
- **Isogeometric Kirchhoff-Love.** `KirchhoffLovePatch` (Kiendl et al. 2009) puts the displacement on one B-spline patch of degree p ≥ 2 (three global components per control point, no rotations) over the exact surface map (`ParametricSurface`, or the kernel's `PartitionPatch` through `KernelPatchSurface`). C1 continuity carries the Kirchhoff-Love kinematics, so there is no penalty, discrete constraint or faceting, and A, B and D keep unsymmetric coupling. Exact on the Navier plate at degree 3; Scordelis-Lo converges to the thin-shell 0.3006; hemisphere 0.994 and cylinder 0.986 at 16 spans (degree 3). The membrane strains are L2-projected on reduced spline spaces (B-bar, `membrane="projected"`, the default), which removes most membrane locking: at R/t = 1000 on 8 × 8 spans, degree 3, the hemisphere goes from 0.72 to 0.98 and Scordelis-Lo from 0.59 to 1.00 (example 27). The obstacle-course functions take it as `"iga3"`, `"iga4"`, …. `KirchhoffLoveShell` joins patches (shared control points on matched seams, a rotation penalty for the angle at seams, kinks and webs, after Herrema et al. 2019), and `KernelBladeShell` builds a blade from the kernel's partitions: on the Example 29 blade, 3,105 DOFs match the 54k-DOF curved Quad8 tip deflection within 0.1% flapwise and edgewise, and the twist within 1.4% (example 34).
- **CLPT.** The element is C0, so the Kirchhoff constraint is imposed with a penalty shear stiffness (1000 × Σ Q̄_s h). MITC4 shear keeps Quad4 free of locking, on flat plates and curved shells alike. Transverse shear stresses are recovered with the parabolic equilibrium profile.
- **FSDT.** A_s = k Σ Q̄_s h with k = 5/6.
- **Refined zig-zag (RZT).** u(z) = u0 + z·β + φ(z)·ψ, with the zig-zag function φ built from the ply shear moduli (Tessler, Di Sciuva and Gherlone). The amplitudes ψ are extra nodal DOFs, so the element carries the zig-zag through the thickness and its gradients. `RefinedZigZagModel(condensed=True)` ties ψ to the mean shear instead (6 DOFs per node, shear stiffness A_s = hG), so it sits on the same mesh as FSDT. Exact and equilibrium recovery both run through the full stack via `ply_stack_stress_strain`. This is the 6-DOF sibling, not a substitute for independent ψ on a Pagano plate.
- **Layerwise.** Each internal interface carries its own in-plane displacement (hat functions in z), optionally with sub-layers inside each ply. `LayerwiseModel(condensed=True)` condenses them out into a 6-DOF section.
- **Generalised sections.** Every theory is written as ε(z) = E(z)·e and γ(z) = G(z)·s, with section matrices ∫EᵀQ̄E dz and ∫GᵀQ̄sG dz, so all theories share one element formulation.
- **Elements.** Flat facets with a drilling penalty tying θz to ½(v,x − u,y). Quad4: 2×2 Gauss, MITC4 shear and incompatible (QM6) membrane modes, which removes in-plane shear locking. Tri3: constant-strain membrane with MITC3 shear (stiffer; use where quads cannot go). Quad8: serendipity, 3×3 Gauss with 2×2 selective-reduced shear. Each element has exactly six rigid-body modes and passes the membrane patch test on distorted meshes. Curved Quad8 (the default): degenerated-shell kinematics with a tangent frame at every integration point; membrane (with its coupling to bending, so offset and unsymmetric laminates keep a positive semi-definite stiffness) and transverse shear on 2×2 points, bending and drilling on 3×3. A single element keeps one non-communicable membrane mode, as S8R does; two or more have exactly six rigid-body modes.
- **Equilibrium recovery.** In-plane strains are smoothed to the nodes by superconvergent patch recovery, differentiated twice, and the 3D equilibrium equations are integrated analytically through each ply. Face conditions are enforced exactly, and the shear profile is scaled to the element shear force.
- **Constraints.** Fixed DOFs, skew supports and multi-point constraints u_s = Σ c_i u_i + c0 are eliminated with U = T U_r + g. A free rigid-body mode raises `SingularStiffnessError`, detected from the factorisation pivots.

## External kernels

**CalculiX** (tested here against ccx 2.21):

- CalculiX only allows composite shell sections on S8R/S6 elements, so each Quad4 is promoted to S8R and each Tri3 to S6 by adding shared mid-side nodes; Quad8 maps to S8R directly.
- Each element group gets `*ORIENTATION` cards from its material axes and ply angles, `OFFSET` from the laminate offset, and springs become SPRING1 elements.
- A mid-side node takes a fixed DOF only when both corner nodes of its edge fix it.
- CalculiX reports stresses in each layer's own axes, so its profiles are compared in the material frame.
- Moisture loads are converted to an equivalent expansion coefficient α + β·ΔC/ΔT. This is exact for uniform states.

**Nastran:**

- Writes a fixed-field SOL 101 deck with GRID, CQUAD4 / CTRIA3 / CQUAD8, PCOMP (Z0 from the offset), MAT8, CORD2R material axes where needed, SPC1/SPC, MPC, CELAS2 springs, FORCE/MOMENT, PLOAD2 and TEMPD / TEMPP1 (per-element temperatures and gradients) cards.
- Runs `nastran <job>.bdf batch=no scr=yes` and reads the displacement and layered-composite stress tables from the `.f06`.
- The parser is tested against MSC-format excerpts, but the adapter has not been run against a licensed Nastran install yet.

CalculiX supports one uniform hygrothermal state; Nastran also takes per-element temperatures and gradients, but not per-element moisture. Anything a deck cannot express raises `UnsupportedFeatureError`. The decks describe the laminate, not the native kinematic model: each external solver uses its own shell theory, and constraints on RZT or layerwise DOFs are left out.

## Verification

Every example checks itself against a reference: closed-form or series
solutions, exact 3D elasticity, classical laminate and thin-walled beam theory,
CalculiX, PreComp and the published IEA 15 MW data (see the
[examples index](examples/)). The test suite includes:

- Navier series solutions for simply supported cross-ply plates (CLPT and FSDT): the native solver is within 1% at a/h = 100 and a/h = 10, and each element type converges to them.
- Pagano's exact 3D solution: RZT and layerwise centre deflections within 2–3% at a/h = 4 (FSDT is 11% stiff), and equilibrium-recovered interlaminar shear and σz within 3–4%.
- Patch tests on distorted meshes, rigid-body modes, an in-plane cantilever against beam theory, a pressurised cylinder against pR/t, and a rotated plate giving the same answer as an unrotated one.
- Free thermal warping of unsymmetric laminates, which matches ABD⁻¹{N_ht; M_ht} exactly, with self-equilibrated residual stresses.
- Classical-laminate-theory ply stresses for laminates in tension.
- First-ply failure of a [0/90]s laminate in tension at the CLT-predicted load.
- Layered Hex8 and Hex20 solids against Pagano within about 1–2% (deflection and stresses), shell–solid coupling within 0.1% of an all-shell model, and curved Quad8 within 0.2% of CalculiX S8R on a curved panel.
- Beam section properties of a thin circular tube against closed-form EA, EI and GJ (exact with curved Quad8, about 1% with Quad4), and RBE2/RBE3 links against hand calculations.
- A direct comparison with CalculiX, which runs only when `ccx` is installed. On the benchmark plate, displacements agree within about 2% and in-plane ply stresses within about 3%.
- The IEA 15 MW published blade ([example 24](https://github.com/samhughes-fea/shell-fem/tree/main/examples/24_iea15mw_section_properties/)): from its published layup, the tension centre agrees with PreComp on the same sections within 0.1% of the chord at six stations, and EA, EI and mass are 0–2% below PreComp because the mid-surface mesh takes each wall's mid-line length where PreComp takes the mould line (on the mould line they agree within 0.3%). At the root tube the shell model matches the published EA, GJ and mass within 0.1%. The shear centre follows the published reference data rather than PreComp, and GJ lies between the two, close to the published data outboard, where PreComp's thin-wall torsion falls to half of it. A 20 m segment of the same blade ([example 25](https://github.com/samhughes-fea/shell-fem/tree/main/examples/25_blade_calculix_crosscheck/)) agrees with CalculiX S8R within 0.2% in deflection, 1.2% in twist and 6% in spar-cap fibre stress.
- Geometrically nonlinear statics against Sze, Liu and Lo (2004) ([example 33](https://github.com/samhughes-fea/shell-fem/tree/main/examples/33_geometric_nonlinearity/)): a cantilever rolled into a full ring by an end moment (curved Quad8 within 0.02% of the closed form), a cantilever under a large end force (0.2% of the elastica), a slit annular plate (0.5%), a pinched hemisphere (1.5%) and the snap-through of a hinged cylindrical roof by displacement control (1.3%). The corotational tangent matches finite differences to 1e-9 for every element, and at the start of a path it gives the linear buckling load.
- The full 10 m blade of [example 32](https://github.com/samhughes-fea/shell-fem/tree/main/examples/32_full_blade_calculix/) on the kernel's curved Quad8/Tri6 mesh agrees with CalculiX S8R/S6 within 1% in flapwise deflection, twist and spar-cap fibre stress under every load case, and within 1% in the four lowest ULS linear buckling factors, with the same mode shapes (MAC above 0.99).

## Limitations

- Geometrically nonlinear statics (`GeometricNonlinearRunner`) take large displacements and rotations with small strains, under dead loads: pressure keeps its undeformed direction (follower pressure is not implemented), and hygrothermal and centrifugal loads, layered solids and enriched (full RZT, layerwise) kinematics are rejected. Load control stops at a limit point; trace past it with displacement control on a point that moves one way (arc-length is not implemented). Multi-point constraints (RBE2, RBE3, skew supports) stay linear, so they are exact only while the constrained nodes rotate little. Tri6 locks in nonlinear analyses as in linear ones and needs fine meshes. Every other analysis is linear and small-deflection.
- There is no progressive damage or stiffness degradation: failure criteria report first-ply failure only.
- Tri3, Quad4 and Quad8 are flat facets (warped elements raise a warning); use `quad8_curved` or `tri6` where curvature matters. Tri6 ties its covariant membrane strains (MITC6-type) and keeps 0.98 on an 8 × 8 pinched hemisphere at R/t = 1000, but with curved in-plane edges it reproduces a constant membrane strain only approximately (a few percent on strongly curved edges); `membrane="standard"` gives the displacement-based membrane, which locks (0.05 at R/t = 1000; the locking test of [example 27](examples/27_shell_obstacle_course/)).
- Flat facets (Quad4, flat Quad8) with laminates offset from the reference surface under-predict the torsional stiffness of thick-walled closed sections: GJ of a tube is about 7% low at t/R = 0.02, 22% low at 0.04 and 35% low at 0.06 with the skin on its outer surface, and refining the mesh does not help. Bending and axial stiffness are not affected. Curved Quad8 is within 2–3%. The geometry kernel therefore meshes skins on their mid-surface, which brings Quad4 and curved Quad8 to within 0.5% (example 24); this applies to offset laminates on other meshes (Gmsh, plates).
- Mid-surface blade meshes are inset from the outer mould line by half the skin thickness, so surface pressures act on a slightly smaller perimeter, and the wall area is the mid-wall length × thickness. Thin-wall section tools such as PreComp take the mould-line length × thickness instead, so EA and mass from a mid-surface model are typically 1–2% below PreComp on thick blade sections (example 24).
- Gmsh cells other than Tri3, Tri6, Quad4 and Quad8 (for example 9-node quads) are rejected with a clear error.
- The shells carry no through-thickness normal strain, so σ3 comes from `EquilibriumStressRecoverer` (post-processing) or from layered solids.
- `beam_section_properties` needs a prismatic segment long enough for the end restraint of warping to die out before the middle fifth, where it measures: about 8 chords for uncoupled layups and 12 for bend-twist-coupled caps (at 6 chords a ±20° cap layup reads EI flap 9% and the coupling 23% high). A tapered blade is handled one station at a time.
- With no ribs (`end_ribs=0`, the default), the GJ from `beam_section_properties` includes the cross-section distortion that the clamped root and rigid tip drive over the segment, a few percent either way (examples 02 and 03 of the section model); `end_ribs=0.2` holds the end fifths rigid in their plane and gives the Saint-Venant GJ (use it with Quad4 or curved Quad8: flat Quad8 on a faceted curved section reads stiff with ribs).
- The Timoshenko shear stiffness depends on how the section rotation is defined, as shear warps the section. `beam_section_properties` uses the stiffness-weighted rotation (the one that does work with the bending moment). With Poisson's ratio it reads a few percent stiffer than thin-wall theory (the Poisson strain of the bending stress varies along a beam in shear, as in Cowper's shear coefficient): +7% on the glass root tube of the IEA 15 MW blade, where the published 6 × 6 sides with thin-wall theory.
- Equilibrium recovery assumes the hygrothermal state is constant within each element, and is least accurate right at supports and free edges, where it falls back on the element shear force.
- Tri3 is markedly stiffer than Quad4 for the same mesh; use it to fill regions that cannot take quads.
- CLPT is a shear penalty, not a Kirchhoff-Love element, and on curved shells only Quad4 is free of locking with it (within 1% of FSDT on Scordelis-Lo, the pinched cylinder and the pinched hemisphere at 16 × 16). The curved Quad8 locks on coarse meshes (0.36 of the reference on a 4 × 4 hemisphere against 0.81 under FSDT) and is still 9% stiff on the pinched cylinder at 16 × 16; Tri3 reaches only 1–16% of the reference on the pinched cylinder and hemisphere. Use FSDT on curved shells, or Quad4 with CLPT.

## License

MIT; see [LICENSE](LICENSE).

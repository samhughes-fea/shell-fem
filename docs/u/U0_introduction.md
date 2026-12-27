# U0 · Introduction

shell-fem is a Python package of layered shell and solid finite elements for
composite structures, blades above all: wind and tidal turbine blades, helicopter
blades and aircraft wings, with sandwich and monolithic skins, spar caps and shear
webs, from thin plates to thick laminates. It is the high-fidelity reference model
of the suite: the beam and section models are checked against it.

## What it computes

| Capability | Main names | Theory |
|---|---|---|
| Mindlin-Reissner shells: flat MITC4 Quad4, MITC3 Tri3 and Quad8; curved Quad8, curved MITC4 and MITC6 Tri6 | `Quad4ShellElement`, `Tri3ShellElement`, `CurvedQuad8ShellElement`, `CurvedQuad4ShellElement`, `Tri6ShellElement` | [R1](../r/R1_shell_kinematics.md)–[R3](../r/R3_curved_shells.md) |
| Kirchhoff-Love shells: discrete Kirchhoff triangle and quad, and an isogeometric patch | `DKTShellElement`, `DKQShellElement`, `KirchhoffLovePatch` | [R4](../r/R4_discrete_kirchhoff.md), [R5](../r/R5_isogeometric.md) |
| Four through-thickness theories on one element formulation: CLPT, FSDT, refined zig-zag, layerwise | `CLPTModel`, `FSDTModel`, `RefinedZigZagModel`, `LayerwiseModel` | [R1](../r/R1_shell_kinematics.md) |
| Layered Hex8 and Hex20 solids, tied into a shell model | `LayeredHex8Element`, `LayeredHex20Element`, `couple_shell_to_solid` | – |
| Shell models of a blade on the geometry kernel's lofted mesh, with ply books and ply drops | `BladeBuilder.from_shell_mesh`, `Layup` | [U3](U3_how_to.md#build-a-blade-model) |
| Linear statics with many load cases on one factorisation | `LinearStaticRunner`, `BladeStaticRunner` | [R6](../r/R6_linear_statics.md) |
| Linear buckling, natural frequencies (at rest, loaded or spinning), geometrically nonlinear statics | `LinearBucklingRunner`, `vibration_modes`, `rotating_modes`, `GeometricNonlinearRunner` | [R7](../r/R7_linear_buckling.md), [R12](../r/R12_free_vibration.md), [R8](../r/R8_corotational.md) |
| Through-thickness stresses, σz and interlaminar shear from 3D equilibrium; ply failure | `ExactStressRecoverer`, `EquilibriumStressRecoverer`, `ply_failure_field` | [R9](../r/R9_stress_recovery.md) |
| Beam section properties from a shell model: 4 × 4, 6 × 6 and 7 × 7 | `beam_section_properties` | [R10](../r/R10_beam_properties.md) |
| Mesh convergence and the ASME grid convergence index | `MeshConvergenceStudy`, `grid_convergence_index` | [R11](../r/R11_grid_convergence.md) |
| The same model through CalculiX and Nastran | `CalculiXKernelAdapter`, `NastranKernelAdapter` | [U3](U3_how_to.md#run-an-external-solver) |

## What it does not do

| Topic | Where it belongs |
| --- | --- |
| Blade and section geometry, the blade shell mesh | [implicit-geometry-kernel](https://samhughes-fea.github.io/implicit-geometry-kernel/) |
| Ply and laminate constitutive behaviour, failure criteria | [laminate-constitutive-model](https://samhughes-fea.github.io/laminate-constitutive-model/) |
| Thin-walled beam-section theory | [anisotropic-section-model](https://github.com/samhughes-fea/anisotropic-section-model) |
| Beam solvers | [1d-fem](https://github.com/samhughes-fea/1d-fem) |

shell-fem imports the geometry kernel and the constitutive model, and never the
section model or the beam solver ([D1](../d/D1_architecture.md)). Materials, plies,
laminates and kinematic theories are imported from `laminate_constitutive_model`; the
names of them that `shell_fem` still passes on are deprecated ([U6](U6_stability.md)).
There is no progressive damage, and loads in the nonlinear solver are dead
([U7](U7_limitations.md)).

## How to cite

Cite the repository and the version you used. `CITATION.cff` in the repository root
holds the same record, and GitHub's "Cite this repository" button reads it:

> Hughes, S. shell-fem: layered shell and solid finite elements for composite
> structures, version 0.3.0. <https://github.com/samhughes-fea/shell-fem>

## Licence

MIT; see the [licence](../../LICENSE).

# R · Reference theory

The R manual derives what the package computes. Each R document states the problem,
the definitions and assumptions, the derivation equation by equation, the algorithm,
the function that implements it, its limits, the V document that checks it and its
references. Equations are numbered by document, (R3.2), and symbols are listed in
[R0](R0_notation.md). The laminate theory underneath (Q̄, ABD, the four
through-thickness theories, failure criteria) is derived in the
[constitutive model's R manual](https://samhughes-fea.github.io/laminate-constitutive-model/r/index.html)
and is not repeated here.

## Documents

| Key | Title | Implemented in | Checked in |
|---|---|---|---|
| [R0](R0_notation.md) | Notation, abbreviations and bibliography | – | – |
| [R1](R1_shell_kinematics.md) | Shell kinematics and generalised sections | `ShellElement` | [V1](../v/V1_element_tests.md), [V2](../v/V2_plates.md) |
| [R2](R2_flat_shells.md) | Flat Mindlin-Reissner shells: MITC4 Quad4, MITC3 Tri3, Quad8 | `Quad4ShellElement`, `Tri3ShellElement`, `Quad8ShellElement` | V1–V3 |
| [R3](R3_curved_shells.md) | Curved degenerated shells: curved Quad8, curved MITC4, MITC6 Tri6 | `CurvedShellElement` and subclasses | V1, V3, [V7](../v/V7_calculix.md) |
| [R4](R4_discrete_kirchhoff.md) | Discrete Kirchhoff shells: DKT and DKQ | `DKTShellElement`, `DKQShellElement` | V1–V3 |
| [R5](R5_isogeometric.md) | The isogeometric Kirchhoff-Love patch | `KirchhoffLovePatch` | V2, V3 |
| [R6](R6_linear_statics.md) | Constraints and the linear static solve | `ConstraintEliminator`, `LinearStaticRunner` | V1, V2 |
| [R7](R7_linear_buckling.md) | Linear buckling | `LinearBucklingRunner` | [V4](../v/V4_buckling.md) |
| [R8](R8_corotational.md) | Geometric nonlinearity: corotational shells and Newton's method | `GeometricNonlinearRunner` | [V5](../v/V5_nonlinear.md) |
| [R9](R9_stress_recovery.md) | Stress recovery through the thickness | `ExactStressRecoverer`, `EquilibriumStressRecoverer` | V2 |
| [R10](R10_beam_properties.md) | Beam section properties from a shell model | `beam_section_properties` | [V6](../v/V6_blades.md) |
| [R11](R11_grid_convergence.md) | Mesh convergence and the grid convergence index | `grid_convergence_index` | [V8](../v/V8_mesh_convergence.md) |
| [R12](R12_free_vibration.md) | Free vibration: consistent and lumped mass, prestress, spinning frame | `vibration_modes`, `rotating_modes` | [V9](../v/V9_vibration.md) |

```{toctree}
:maxdepth: 1
:caption: R documents

R0_notation
R1_shell_kinematics
R2_flat_shells
R3_curved_shells
R4_discrete_kirchhoff
R5_isogeometric
R6_linear_statics
R7_linear_buckling
R8_corotational
R9_stress_recovery
R10_beam_properties
R11_grid_convergence
R12_free_vibration
```

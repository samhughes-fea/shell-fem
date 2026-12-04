# R · Reference theory

The R manual derives what the package computes. Every formula the code evaluates is
to be derived here, equation by equation, from a stated definition or a cited result;
the other manuals cite these documents by key, [R2], and their equations by number,
(R2.4), rather than restating them. The ply and laminate theory (materials, Q̄, the
section matrices of CLPT, FSDT, refined zig-zag and layerwise theory, hygrothermal
resultants and failure criteria) is derived in the
[laminate-constitutive-model R manual](https://samhughes-fea.github.io/laminate-constitutive-model/r/index.html)
and is not repeated here.

## Documents

R0 is written. The others are planned, in the order the [roadmap](../d/D9_roadmap.md)
gives; until each is written, the [U manual](../u/index.md) page named beside it
describes the method and the [V manual](../v/index.md) gives its evidence.

| Key | Title | Implemented in | Now described in | Status |
|---|---|---|---|---|
| [R0](R0_notation.md) | Notation and bibliography | all modules | | Written |
| R1 | Shell kinematics and the generalised section matrices of the four theories | `pre_processing.element_library.shell` | [U3](../u/U3_elements.md#kinematic-theories), [U10](../u/U10_conventions.md) | Planned |
| R2 | Kirchhoff-Love elements: DKT and DKQ | `element_library.kirchhoff_shell` | [U3](../u/U3_elements.md#kirchhoff-love-dkt-and-dkq) | Planned |
| R3 | Mindlin-Reissner elements: MITC4, MITC3, MITC6 and Quad8, flat and curved | `element_library.shell`, `element_library.curved_shell` | [U3](../u/U3_elements.md#mindlin-reissner-elements) | Planned |
| R4 | The isogeometric Kirchhoff-Love patch | `processing.isogeometric` | [U3](../u/U3_elements.md#isogeometric-kirchhoff-love-patch) | Planned |
| R5 | Layered solids, rigid links and springs | `element_library.solid`, `element_library.connectors` | [U3](../u/U3_elements.md#solids-links-and-springs) | Planned |
| R6 | Constraints and reduction, $U = T U_r + g$ | `processing.static.operations` | [U10](../u/U10_conventions.md#theory-notes) | Planned |
| R7 | Linear buckling and natural frequencies | `processing` | [U7](../u/U7_solvers.md) | Planned |
| R8 | Stress recovery through the thickness from 3D equilibrium | `processing.static.results.stress_recovery` | [U8](../u/U8_results.md#through-thickness-stresses) | Planned |
| R9 | Beam section properties from a shell model | `post_processing.beam_section_properties` | [U5](../u/U5_meshing.md#beam-section-properties) | Planned |
| R10 | Geometric nonlinearity | `processing` | [U7](../u/U7_solvers.md#geometric-nonlinearity) | Planned |

```{toctree}
:maxdepth: 1
:caption: R documents

R0_notation
```

## Document template

Each R document has eight parts, in this order: problem; definitions and
assumptions; derivation; algorithm; implementation; limits; verification;
references ([documentation standard](https://github.com/samhughes-fea/repository-guidelines/blob/main/standards/documentation.md#r-documents)).

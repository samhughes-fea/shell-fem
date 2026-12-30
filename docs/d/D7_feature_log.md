# D7 · Feature log

**Audience: internal.** The curated record of features since 0.2.0, under the shared
[feature log rules](https://github.com/samhughes-fea/repository-guidelines/blob/main/standards/documentation.md#bug-and-feature-logs).
Each entry names the feature, the theory and validation pages that cover it, and the
pull request.

| ID | Feature | Theory | Validation | PR | Release |
|---|---|---|---|---|---|
| FD-001 | Spanwise blade loads, `BladeStaticRunner` and section loads along the span | [R6](../r/R6_linear_statics.md) | [V6](../v/V6_blades.md) | #23, #24 | 0.3.0 |
| FD-002 | ASME GCI and the blade mesh convergence study | [R11](../r/R11_grid_convergence.md) | [V8](../v/V8_mesh_convergence.md) | #29 | 0.3.0 |
| FD-003 | Per-ply failure fields, load-case envelope and fringe plots | [R9](../r/R9_stress_recovery.md) | [V2](../v/V2_plates.md) | #30 | 0.3.0 |
| FD-004 | The kernel's curved second-order mesh as `quad8_curved` and `tri6` | [R3](../r/R3_curved_shells.md) | [V3](../v/V3_shell_obstacle_course.md) | #35 | 0.3.0 |
| FD-005 | Full-blade comparison with CalculiX, including linear buckling | [R7](../r/R7_linear_buckling.md) | [V7](../v/V7_calculix.md) | #48 | 0.3.0 |
| FD-006 | Shell locking test (R/t sweep) | – | [V3](../v/V3_shell_obstacle_course.md) | #52 | 0.3.0 |
| FD-007 | Discrete Kirchhoff triangle `tri3_dkt` | [R4](../r/R4_discrete_kirchhoff.md) | [V1](../v/V1_element_tests.md), [V3](../v/V3_shell_obstacle_course.md) | #53 | 0.3.0 |
| FD-008 | Discrete Kirchhoff quadrilateral `quad4_dkq` | [R4](../r/R4_discrete_kirchhoff.md) | [V1](../v/V1_element_tests.md), [V3](../v/V3_shell_obstacle_course.md) | #54 | 0.3.0 |
| FD-009 | Curved MITC4 `quad4_curved` | [R3](../r/R3_curved_shells.md) | [V3](../v/V3_shell_obstacle_course.md) | #55 | 0.3.0 |
| FD-010 | MITC6-type membrane tying of Tri6 | [R3](../r/R3_curved_shells.md) | [V1](../v/V1_element_tests.md), [V3](../v/V3_shell_obstacle_course.md) | #58 | 0.3.0 |
| FD-011 | Isogeometric Kirchhoff-Love patch, with B-bar membrane projection | [R5](../r/R5_isogeometric.md) | [V2](../v/V2_plates.md), [V3](../v/V3_shell_obstacle_course.md) | #60, #65 | 0.3.0 |
| FD-012 | Geometrically nonlinear statics: corotational shells and Newton | [R8](../r/R8_corotational.md) | [V5](../v/V5_nonlinear.md) | #51 | 0.3.0 |
| FD-014 | Joined isogeometric patches and the blade (`KirchhoffLoveShell`, `KernelBladeShell`) | [R5](../r/R5_isogeometric.md) | [V6](../v/V6_blades.md) | #66 | 0.3.0 |
| FD-013 | Documentation site: the U, R, V and D manuals | – | – | #56, #68 | 0.3.0 |
| FD-014 | Imperfections seeded from linear buckling modes | [R8](../r/R8_corotational.md) | [V5](../v/V5_nonlinear.md) | #82 | 0.3.0 |
| FD-015 | Arc-length path following with limit-point and bifurcation detection | [R8](../r/R8_corotational.md) | [V5](../v/V5_nonlinear.md) | #85 | 0.3.0 |
| FD-016 | Follower pressure with its load stiffness | [R8](../r/R8_corotational.md) | [V5](../v/V5_nonlinear.md) | #86 | 0.3.0 |
| FD-017 | Blade collapse under ULS (Example 35), against CalculiX NLGEOM | [R8](../r/R8_corotational.md) | [V5](../v/V5_nonlinear.md) | #88 | 0.3.0 |
| FD-018 | Free vibration checked against Leissa (Example 38), with HRZ-lumped mass as an option | [R12](../r/R12_free_vibration.md) | [V9](../v/V9_vibration.md) | #111 | 0.3.0 |
| FD-019 | Blade sections from the kernel's mesh probe (`BladeMesh.section`), at stations and between them | – | [V6](../v/V6_blades.md) | #119 | 0.3.0 |
| FD-020 | Element-level cross-check against OpenSG's MITC shell elements | – | [V10](../v/V10_opensg_elements.md) | #123 | 0.3.0 |
| FD-021 | MITC4+ shell `quad4_mitc4p`; distorted meshes and the hyperboloid in the locking sweep | [R3](../r/R3_curved_shells.md) | [V3](../v/V3_shell_obstacle_course.md), [V10](../v/V10_opensg_elements.md) | #126 | 0.3.0 |
| FD-022 | MITC3+ shell `tri3_mitc3p` | [R3](../r/R3_curved_shells.md) | [V3](../v/V3_shell_obstacle_course.md), [V10](../v/V10_opensg_elements.md) | #133 | 0.3.0 |
| FD-023 | MITC9 shells `quad9_mitc9`, `quad8_mitc9`; untied Tri6 (`tying="none"`) | [R3](../r/R3_curved_shells.md) | [V3](../v/V3_shell_obstacle_course.md), [V10](../v/V10_opensg_elements.md) | #133 | 0.3.0 |
| FD-024 | Curvature matrix: every MITC element and the isogeometric patch on flat, singly and doubly curved shells; Navier plate and isogeometric hyperboloid benchmarks | [R3](../r/R3_curved_shells.md), [R5](../r/R5_isogeometric.md) | [V11](../v/V11_curvature_matrix.md) | #135 | 0.3.0 |
| FD-025 | Isogeometric Reissner-Mindlin patch `ReissnerMindlinPatch` (`"iga3_rm"`), displacement form | [R5](../r/R5_isogeometric.md) | [R5 §7](../r/R5_isogeometric.md) | #139 | 0.3.0 |
| FD-026 | Projected transverse shear and membrane strains of the isogeometric Reissner-Mindlin patch (B-bar) | [R5](../r/R5_isogeometric.md) | [R5 §7](../r/R5_isogeometric.md) | #143 | 0.3.0 |
| FD-027 | Joined isogeometric Reissner-Mindlin patches and the blade (`ReissnerMindlinShell`, `KernelBladeReissnerMindlinShell`) | [R5](../r/R5_isogeometric.md) | [V6](../v/V6_blades.md) | #145 | 0.3.0 |
| FD-028 | The isogeometric Reissner-Mindlin patch in the curvature matrix | [R5](../r/R5_isogeometric.md) | [V11](../v/V11_curvature_matrix.md) | #147 | 0.3.0 |
| FD-029 | Thin-shell convergence study: mesh ladders, published values and the graded pinched cylinder (`thin_shell_convergence`, `pinched_cylinder(grading=)`) | [R3](../r/R3_curved_shells.md) | [V11](../v/V11_curvature_matrix.md) | #150 | 0.3.0 |
| FD-030 | `ModelChecker` warns of an untied Tri6 on a thin shell (`untied_shear_locking`); the tied Tri6 in the curvature matrix | [R3](../r/R3_curved_shells.md) | [V11](../v/V11_curvature_matrix.md) | #152 | 0.3.0 |
| FD-031 | DKT and DKQ in the curvature matrix | [R4](../r/R4_discrete_kirchhoff.md) | [V11](../v/V11_curvature_matrix.md) | #154 | 0.3.0 |
| FD-032 | Reference case R1 for the section model: short cantilever boxes (`section_reference_cases`) | [R6](../r/R6_linear_statics.md) | [V12](../v/V12_section_reference_cases.md) | #157 | 0.3.0 |
| FD-033 | Kernel fibre angles passed to the ply book (`build_layered(..., angles=)`, kernel decision 0051) | [U3](../u/U3_how_to.md) | `test_kernel_layered.py` | #162 | 0.3.0 |
| FD-034 | Reference case R6 for the section model: a tube with a geodesic tape (`fibre_rule_cases`) | [V12](../v/V12_section_reference_cases.md) | `test_fibre_rule_cases.py` | #168 | 0.3.0 |
| FD-035 | Stand-alone 3D continuum MITC3+ (`mitc3_plus_continuum`) and `MITC3PlusShellElement.uncondensed_stiffness_matrix` against the published eigenvalues and plate tables | [R3](../r/R3_curved_shells.md) | [V11](../v/V11_curvature_matrix.md) | #170 | 0.3.0 |
| FD-036 | The flat DKQ blade's buckling factor on a finer mesh ladder (Example 36 `--buckling-ladder`) | [R4](../r/R4_discrete_kirchhoff.md) | [V6](../v/V6_blades.md) | #159 | 0.3.0 |
| FD-037 | Reference case R2 for the section model: curved and pretwisted closed tubes (`tube_response`, `add_bredt_torque`) | [R6](../r/R6_linear_statics.md) | [V12](../v/V12_section_reference_cases.md) | #173 | 0.3.0 |
| FD-038 | Reference case R3 for the section model: tapered and cored closed tubes | [R6](../r/R6_linear_statics.md) | [V12](../v/V12_section_reference_cases.md) | #175 | 0.3.0 |
| FD-039 | Reference case R4 for the section model: heated and moisture-loaded closed tubes | [R6](../r/R6_linear_statics.md) | [V12](../v/V12_section_reference_cases.md) | #178 | 0.3.0 |
| FD-040 | Reference case R5 for the section model: stress near a clamp and at a ply drop | [R6](../r/R6_linear_statics.md) | [V12](../v/V12_section_reference_cases.md) | #181 | 0.3.0 |
| FD-041 | Reference case R7 for the section model: a ply of a general anisotropic material; the constitutive model pinned at 0.12.0 | [R6](../r/R6_linear_statics.md) | [V12](../v/V12_section_reference_cases.md) | #184 | 0.3.0 |
| FD-042 | Vibration about a prestress and in a spinning frame (`vibration_modes(prestress=)`, `rotating_modes`, `campbell_diagram`), and reference case R8 for the section model | [R12](../r/R12_free_vibration.md) | [V9](../v/V9_vibration.md), [V12](../v/V12_section_reference_cases.md) | #208 | 0.3.0 |
| FD-043 | Blade models on the kernel's medial trailing edge: the bond and the skins ahead of it are pressed into the room there is | [R3](../r/R3_curved_shells.md) | [V6](../v/V6_blades.md) | #212 | 0.3.0 |
| FD-044 | Spinning structures about the shape the rotation gives them (`steady_state="nonlinear"` of `rotating_modes` and `campbell_diagram`) | [R12](../r/R12_free_vibration.md) | [V9](../v/V9_vibration.md) | #213 | 0.3.0 |
| FD-045 | Stresses, ply failure and load combinations with a temperature, moisture or eigenstrain per ply (`ThroughThicknessProfile`) | [R9](../r/R9_stress_recovery.md) | [V2](../v/V2_plates.md) | #229 | 0.3.0 |
| FD-046 | Added mass in water as matrices along the span, on the heave and pitch of whole sections (`SectionAddedMass`) | [R12](../r/R12_free_vibration.md) | [V9](../v/V9_vibration.md) | #243 | Unreleased |
| FD-047 | Edgewise added mass per unit span on whole sections, an option (`SectionAddedMass(edgewise_kg_m=)`) | [R12](../r/R12_free_vibration.md) | [V9](../v/V9_vibration.md) | #245 | Unreleased |
| FD-048 | Pressure that turns with the wall in linear buckling, and the geometric stiffness of members outside the mesh, both options (`pressure="follower"`, `extra_geometric_stiffness`) | [R7](../r/R7_linear_buckling.md) | [V4](../v/V4_buckling.md) | #273 | Unreleased |

Earlier features are in the
[changelog](https://github.com/samhughes-fea/shell-fem/blob/main/CHANGELOG.md) under
0.1.0 and 0.2.0.

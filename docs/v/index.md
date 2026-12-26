# V · Validation

The V manual is the evidence that the package computes what the
[R manual](../r/index.md) derives. Each V document evaluates the code against a closed
form, an independent computation or a published solution, states the error measured,
and names the test or example that keeps the check alive. Each R document links to the
V document that checks it, and each V document links back.

## Documents

| Key | Title | Checks | R | Tests and examples |
|---|---|---|---|---|
| [V1](V1_element_tests.md) | Element tests | Rigid-body modes, membrane and bending patch tests, equilibrium | R1–R6 | `test_element.py`, `test_dkt.py`, `test_dkq.py`, `test_curved_mitc4.py`, `test_tri6_mitc.py`, `test_solver.py` |
| [V2](V2_plates.md) | Plates against Navier and Pagano | Each theory and element against series and exact 3D solutions; stress recovery | R1, R2, R4, R5, R9 | `test_solver.py`, `test_stress_recovery.py`, `test_isogeometric_kirchhoff_love.py`; examples 01, 02, 17 |
| [V3](V3_shell_obstacle_course.md) | The shell obstacle course and locking | Scordelis-Lo, pinched cylinder and hemisphere, twisted beam; R/t sweep | R2–R5 | `test_shell_benchmarks.py`, `test_shell_locking.py`, `test_clpt_curved_shells.py`; example 27 |
| [V4](V4_buckling.md) | Linear buckling | Plates, a column, a heated plate and a cylinder against closed forms | R7 | `test_buckling.py`; examples 28, 48 |
| [V5](V5_nonlinear.md) | Geometric nonlinearity | Tangent against finite differences; five large-rotation benchmarks | R8 | `test_geometric_nonlinearity.py`, `test_nonlinear_newton.py`; examples 33, 47 |
| [V6](V6_blades.md) | Blades and beam properties | Tube against beam theory; IEA 15 MW sections against PreComp and published data | R10 | `test_blade.py`, `test_blade_loads.py`; examples 20, 24, 48 |
| [V7](V7_calculix.md) | CalculiX comparisons | Plate, curved panel, blade segment and full blade, statics and buckling | R2, R3, R7 | `test_kernels.py`; examples 07, 25, 32 |
| [V8](V8_mesh_convergence.md) | Mesh convergence of the blade | Observed order, extrapolation and GCI on two mesh ladders | R11 | `test_mesh_convergence.py`; example 30 |
| [V9](V9_vibration.md) | Free vibration | Plates and a cylinder against Leissa, Navier and Sanders, consistent and lumped mass; spinning ring, rotating beam, spinning box and CalculiX for prestressed and spinning structures | R12 | `test_vibration_benchmarks.py`, `test_rotating_modes.py`, `test_added_mass.py`; examples 38, 46, 49 |
| [V10](V10_opensg_elements.md) | OpenSG's MITC shell elements | Each flat element's stiffness against OpenSG's MITC3+, MITC4+, MITC9 and Tri6 on the same nodes and wall law | R2 | `test_opensg_elements.py` (`external`) |
| [V11](V11_curvature_matrix.md) | The curvature matrix | Every MITC element and the isogeometric shell on flat, singly and doubly curved shells, R/t 10 to 1000, regular and distorted meshes | R2, R3, R5 | `test_curvature_matrix.py`; example 39 |
| [V12](V12_section_reference_cases.md) | Reference cases for the section model | R1: a short cantilever box under gravity, rotation and internal pressure; R2: curved and pretwisted elliptical tubes, isotropic and laminated; R3: tapered and cored tubes; R4: heated and moisture-loaded tubes; R5: stress near a clamp and at a ply drop; R7: a ply of a general anisotropic material; R8: a spinning and a prestressed box; by mesh convergence, beam theory and the walls' free strains | R6, R11 | `test_section_reference_cases.py`; `test_rotating_modes.py`; examples 40 to 46 |

The numbers on V1–V8 are those of the committed examples and tests at the time of
writing; the tests assert them within the tolerances stated. V9's table is written from
its example's saved results at each build (`docs/_ext/example_results.py`), and so are
V11's. Generating the tables from
the code at each docs build, as the constitutive model does, is on the roadmap
([D9](../d/D9_roadmap.md)).

```{toctree}
:maxdepth: 1
:caption: V documents

V1_element_tests
V2_plates
V3_shell_obstacle_course
V4_buckling
V5_nonlinear
V6_blades
V7_calculix
V8_mesh_convergence
V9_vibration
V10_opensg_elements
V11_curvature_matrix
V12_section_reference_cases
```

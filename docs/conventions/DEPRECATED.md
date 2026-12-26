# Currently deprecated

Public names that still work with a `DeprecationWarning`
([API stability](https://github.com/samhughes-fea/repository-guidelines/blob/main/standards/api-stability.md)).

| Name | Use instead | Removed in |
|------|-------------|------------|
| laminate_constitutive_model's names from `shell_fem` (`Laminate`, `Ply`, `CLPTModel`, `FSDTModel`, `create_default_library` and 97 more: `shell_fem.__deprecated__`). `apply_operating_temperature` stays: it is shell-fem's own | `from laminate_constitutive_model import ...` | 0.4.0 |
| `shell_fem.Airfoil`, `shell_fem.Station` (and from `shell_fem.pre_processing.mesh_library.blade`), re-exports of the geometry kernel's types | `from implicit_geometry_kernel import Airfoil, Station` | 0.4.0 |
| `KernelMeshBladeBuilder.build` looking a laminate up by wall kind (`{"skin": ..., "cap": ..., "web": ..., "rib": ...}`, and `"skin"` for the tip closure) | Name the kernel's wall labels (`"skin_suction_surface"`, `"spar_cap_pressure_surface"`, `"shear_web_0"`, `"tip_closure"`, ...), or bind the kernel's layer keys with `build_layered(laminate_for)` (plybook's `PlyBook.laminate` fits it) | 0.4.0 |
| `StripHeaveAddedMass(rho_fluid, chord)`, `strip_heave_added_mass_per_length`, `strip_heave_areal_density` | `StripHeaveAddedMass(areal_density=...)`, the added mass per unit span divided by the chord: `rho_fluid * pi * chord / 4` for a flat plate, or [bem](https://github.com/samhughes-fea/bem)'s `plate_added_mass_per_length` over the chord | 0.4.0 |
| `Layup.ply_failure(solution, criterion)` | `named_ply_failure(solution, criterion)` from `shell_fem.processing.static.results.ply_failure`, which returns the same | 0.4.0 |
| `BladeMesh.section_nodes(z, tol=...)`: the `tol` argument | Nothing: the kernel's mesh probe finds the station (`BladeMesh.section(z)`) | 0.4.0 |

## Removed

| Name | Use instead | Removed in |
|------|-------------|------------|
| Flat pre-split module paths (`shell_fem.laminate_*`, `shell_fem.kernels`, ...) | The `pre_processing` / `processing` / `simulation_runner` paths | 0.3.0 |
| `shell_fem.processing.buckling.operations` (`AssembleGeometricStiffness`, `SolveBucklingEigenproblem`, also re-exported from `shell_fem.processing.buckling`) | `processing.buckling.geometric.AssembleGeometricStiffness`, `processing.buckling.eigen.SolveBucklingEigenproblem`, or `LinearBucklingRunner` | 0.3.0 |
| `BladeBuilder.from_geometry` (and `GeometryBladeBuilder`) | `BladeBuilder.from_shell_mesh(implicit_geometry_kernel.mesh.shell_mesh(geometry, h=...))` | 0.3.0 |
| `BladeBuilder(stations, regions, webs, ...)`, the station mesher, with `BladeMesh.to_mid_surface` and the `SkinRegion` / `ShearWeb` re-exports | `BladeBuilder.from_shell_mesh(...)`; for curved 8-node quads `BladeBuilder.from_shell_mesh(quadratic_shell_mesh(shell_mesh(geometry, h=...), geometry))` (kernel decision 0021) | 0.3.0 |
| Progressive damage (`DamageState`, `DegradationStrategy`, `SmearedCrackDegradation`, `ProgressiveDamageAnalysis`, `ProgressiveDamageResult`, `DamageStepRecord`), removed without a deprecation cycle | None: out of scope for now (maintainer's decision 2026-12-03) | 0.3.0 |

The blade meshers went because the blade mesh is the geometry kernel's (kernel
decision 0005, maintainer's choice 2026-12-01): `from_geometry` remeshed the
kernel's geometry, and the station mesher was kept for its curved 8-node quads only
until the kernel could supply them (`quadratic_shell_mesh`). Laminates that change
from region to region (sandwich panels, PreComp sectors) go on the kernel mesh with
`build_pcomp`, one assignment per kernel element, using the kernel's stepped
sub-partitions where the regions are not the layout's own.

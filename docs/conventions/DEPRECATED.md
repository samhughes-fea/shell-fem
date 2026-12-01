# Currently deprecated

Public names that still work with a `DeprecationWarning`
([API stability](standard/api-stability.md)).

| Name | Use instead | Removed in |
|------|-------------|------------|
| `BladeBuilder.from_geometry` (and `GeometryBladeBuilder`) | `BladeBuilder.from_shell_mesh(implicit_geometry_kernel.mesh.shell_mesh(geometry, h=...))` | 0.3.0 |
| `BladeBuilder(stations, regions, webs, ...)`, the station mesher | `BladeBuilder.from_shell_mesh(...)` | The release after the kernel's shell mesh offers curved higher-order elements (kernel consumer gap G20) |
| Flat pre-split module paths (`shell_fem.laminate_*`, `shell_fem.kernels`, ...) | The `pre_processing` / `processing` / `simulation_runner` paths | 0.3.0 |

The blade meshers are deprecated because the blade mesh is the geometry kernel's
(kernel decision 0005, maintainer's choice 2026-12-01): `from_geometry` remeshes
the kernel's geometry, so it goes first; the station mesher is kept for its curved
8-node quads until the kernel can supply them.

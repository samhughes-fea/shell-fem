# 0002. The blade mesh comes from the geometry kernel

*Decided by the maintainer on 2026-12-01, following
[kernel decision 0005](https://github.com/samhughes-fea/implicit-geometry-kernel/blob/main/docs/decisions/0005-kernel-shell-mesh.md)
and [kernel decision 0021](https://github.com/samhughes-fea/implicit-geometry-kernel/blob/main/docs/decisions/0021-curved-second-order-shell-mesh.md).*

**Decision.** A blade model is built on the kernel's shell mesh with
`BladeBuilder.from_shell_mesh`. shell-fem has no blade mesher of its own:
`BladeBuilder.from_geometry` and the station mesher were deprecated and removed in
0.3.0. Curved 8-node quads come from the kernel's `quadratic_shell_mesh`.

**Why.** One geometry source for every tool in the suite. `from_geometry` remeshed
geometry that the kernel had already meshed, and the station mesher was kept only
for its curved quads until the kernel could supply them.

**Follows.** A geometry or meshing gap found here is a kernel issue, not a local
workaround. Laminates that change from region to region go on the kernel mesh with
`build_pcomp`, one assignment per kernel element, using the kernel's stepped
sub-partitions where the regions are not the layout's own.

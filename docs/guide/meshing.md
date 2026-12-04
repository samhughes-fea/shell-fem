# Meshing and blade models

## Structured meshes

`RectangularPlateBuilder` and `CylindricalPanelBuilder` build structured plates and
panels with any shell element; `FEAMesh.rectangular_plate` is a Quad4 shortcut. The
builders return a `NamedMesh` with node and element sets for supports and loads, and pass
exact surface normals to `quad4_curved`.

```python
from shell_fem import RectangularPlateBuilder, RefinedZigZagModel

mesh = RectangularPlateBuilder(0.4, 0.2, 20, 10, element="quad8").build(laminate, RefinedZigZagModel())
```

## Gmsh

For other geometry, mesh it in [Gmsh](https://gmsh.info) and import it. Physical surfaces
choose the laminate of each region, and every physical group becomes a named node set:

```python
from shell_fem import CircularHole, DOF, FSDTModel, GmshMeshImporter, GmshPlateBuilder

importer = GmshMeshImporter({"skin": skin, "doubler": doubler}, FSDTModel())
gm = importer.from_file("panel.geo")        # or .step / .brep (meshed in quads), or a .msh
bcs.fix(gm.nodes("clamped_edge"), [DOF.UX, DOF.UY, DOF.UZ])

# A plate with holes, meshed in graded quads straight from Python:
gm = GmshPlateBuilder(0.3, 0.15, [CircularHole(0.15, 0.075, 0.005)], size=0.012, hole_size=0.0003).build(
    GmshMeshImporter(laminate, FSDTModel()))
```

Tri3, Tri6, Quad4 and Quad8 cells are imported, in any mix. `element=` sets the Gmsh
options (`"quad8_curved"` by default, `"tri3"`, `"quad4"`, `"quad8"`, `"tri6"` or
`"quad_dominant"`); 8-node quads read from a `.msh` become curved Quad8 unless the
importer is given `curved=False`. Gmsh is optional: `pip install -e ".[gmsh]"`. See
[Example 08](../examples/08_open_hole_gmsh/index.md).

## Blade models

The blade geometry and its shell mesh are the geometry kernel's.
`implicit_geometry_kernel.BladeGeometry` lofts one of the kernel's 40 section layouts
between `Station`s, `shell_mesh` meshes it as one conforming sheet (skins and webs on
their mid-surfaces, rib faces and the tip closure), and `quadratic_shell_mesh` turns it
into curved 8-node quads and 6-node triangles. `BladeBuilder.from_shell_mesh` builds the
shell model on that mesh with no remeshing:

```python
from implicit_geometry_kernel import Airfoil, BladeGeometry, Station
from implicit_geometry_kernel.mesh import quadratic_shell_mesh, shell_mesh
from shell_fem import BladeBuilder, BoundaryConditions, FSDTModel, beam_section_properties

stations = [Station(0.0, 1.2, Airfoil.naca4("0024"), pitch_axis=0.35),
            Station(10.0, 0.6, Airfoil.naca4("0018"), twist=-6.0, pitch_axis=0.35)]
geo = BladeGeometry(stations, "2D-F-LC-0R", skin.thickness, spar_cap_thickness=cap.thickness,
                    shear_web_thickness=web.thickness, web_positions=(0.2, 0.5), pitch_axis=0.35)
mesh = quadratic_shell_mesh(shell_mesh(geo, h=0.05, method="partition"), geo)
blade = BladeBuilder.from_shell_mesh(mesh, geo, exclude=("tip_closure",)).build(
    {"skin": skin, "cap": cap, "web": web}, FSDTModel())

bcs = BoundaryConditions().clamp(blade.nodes("root"))
```

!!! tip
    Use the kernel's partition mesher (`method="partition"`) with
    `quadratic_shell_mesh`. The curved mesh built on the older ruled-strip linear mesh
    gives poor web curvature.

- **Geometry.** z is the span, x the chord (leading to trailing edge) and y the
  thickness, with the pitch axis at x = 0. Skin nodes lie on the skin mid-surface.
- **Laminates.** `build` looks laminates up by the kernel's layer label, then the label
  before `:`, then kind (`skin`, `cap`, `web`, `rib`). `build_pcomp` takes one
  `PcompAssignment` per kernel element instead, for laminates that change from partition
  to partition.
- **Sets.** An element set per kernel region and partition, plus `skin`, `caps`, `webs`,
  `ribs`, `tip_closure` and `all`; node sets `root`, `tip` and one per web.
- **Elements.** The kernel's linear mesh gives `quad4` and `tri3`, its curved mesh
  `quad8_curved` and `tri6`.

## Beam section properties

`beam_section_properties(blade)` extracts beam stiffness from a prismatic shell segment:
the classical 4 × 4, the Timoshenko 6 × 6 with all its couplings (BeamDyn / windIO
order), and with `warping=True` the Timoshenko-Vlasov 7 × 7 with EΓ; plus the shear,
tension and mass centres. `transform_beam_stiffness` moves a 6 × 6 to another point or
turns its axes. See [Example 20](../examples/20_blade_beam_properties/index.md) and
[Example 24](../examples/24_iea15mw_section_properties/index.md).

## Model checks

`ModelChecker().check(mesh, bcs)` reports distorted or warped elements, CLPT on thick
plates, likely unit mix-ups and missing supports before a solve.

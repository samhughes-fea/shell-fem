# U3 · How-to guides

Each guide does one task and links to the theory behind it. The guides assume the
setup of the [tutorial](U2_tutorial.md): a `laminate`, a `mesh` and its
`bcs`.

## Build a plate or panel mesh

`RectangularPlateBuilder` and `CylindricalPanelBuilder` build structured plates and
panels with any shell element; `FEAMesh.rectangular_plate` is a Quad4 shortcut. The
builders return a `NamedMesh` with node and element sets for supports and loads, and pass
exact surface normals to `quad4_curved`.

```python
from laminate_constitutive_model import RefinedZigZagModel
from shell_fem import RectangularPlateBuilder

mesh = RectangularPlateBuilder(0.4, 0.2, 20, 10, element="quad8").build(laminate, RefinedZigZagModel())
```

Any other surface you can write as `point(s, t)`, with `s` and `t` from 0 to 1, takes a
structured mesh from `structured_mesh`. It names the four edges, and `periodic_u=True`
closes the mesh in `s`, for a tube.

## Mesh with Gmsh

For other geometry, mesh it in [Gmsh](https://gmsh.info) and import it. Physical surfaces
choose the laminate of each region, and every physical group becomes a named node set:

```python
from laminate_constitutive_model import FSDTModel
from shell_fem import CircularHole, DOF, GmshMeshImporter, GmshPlateBuilder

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
importer is given `curved=False`. For Quad8 in your own Gmsh models set
`Mesh.ElementOrder = 2` with `Mesh.SecondOrderIncomplete = 1`. Gmsh is optional:
`pip install -e ".[gmsh]"`; headless Linux machines also need `libglu1-mesa`. See
[Example 08](../../examples/08_open_hole_gmsh/).

## Build a blade model

The blade geometry and its shell mesh are the geometry kernel's.
`implicit_geometry_kernel.BladeGeometry` lofts one of the kernel's 40 section layouts
between `Station`s, `shell_mesh` meshes it as one conforming sheet (skins and webs on
their mid-surfaces, rib faces and the tip closure), and `quadratic_shell_mesh` turns it
into curved 8-node quads and 6-node triangles. `BladeBuilder.from_shell_mesh` builds the
shell model on that mesh with no remeshing:

```python
from implicit_geometry_kernel import Airfoil, BladeGeometry, Station
from implicit_geometry_kernel.mesh import quadratic_shell_mesh, shell_mesh
from laminate_constitutive_model import FSDTModel
from shell_fem import BladeBuilder, BoundaryConditions, beam_section_properties

stations = [Station(0.0, 1.2, Airfoil.naca4("0024"), pitch_axis=0.35),
            Station(10.0, 0.6, Airfoil.naca4("0018"), twist=-6.0, pitch_axis=0.35)]
geo = BladeGeometry(stations, "2D-F-LC-0R", skin.thickness, spar_cap_thickness=cap.thickness,
                    shear_web_thickness=web.thickness, web_positions=(0.2, 0.5), pitch_axis=0.35)
mesh = quadratic_shell_mesh(shell_mesh(geo, h=0.05, method="partition"), geo)
blade = BladeBuilder.from_shell_mesh(mesh, geo, exclude=("tip_closure",)).build(
    {"skin_suction_surface": skin, "skin_pressure_surface": skin,
     "spar_cap_suction_surface": cap, "spar_cap_pressure_surface": cap,
     "shear_web_0": web, "shear_web_1": web}, FSDTModel())

bcs = BoundaryConditions().clamp(blade.nodes("root"))
```

- **Sections.** `blade.section(z)` is the kernel's mesh probe
  (`implicit_geometry_kernel.mesh.probe`): the segments where the plane crosses skin
  and web elements, with the edge and weight of each end. At a mesh station (one of
  `blade.span_positions`) `.nodes` are the station's nodes, with any rib or tip
  closure there; between stations `.interpolate(solution.node_displacement)` reads a
  nodal field on the section and `.node_weights()` spreads a contour integral onto the
  edge nodes. `blade.section(origin=..., normal=...)` cuts any plane. The `root` and
  `tip` node sets, `beam_section_properties`, and the section loads and deflections of
  `BladeStaticRunner` all read sections this way: none finds nodes by their distance
  from a station.

!!! tip
    Use the kernel's partition mesher (`method="partition"`) with
    `quadratic_shell_mesh`. The curved mesh built on the older ruled-strip linear mesh
    gives poor web curvature.

!!! warning
    Tip twist and web buckling need care on a coarse mesh. From kernel 0.9.18 `h` is the edge length
    the mesher aims for; before, it placed edges of about half that on many blades. The webs also have skewed
    elements where the element count along them changes. On a 10 m blade with an open tip at h = 0.2 m, twist is
    1.7% above its value at h = 0.05 m ([Example 34](../../examples/34_isogeometric_blade/)), and flat
    DKQ or DKT elements can give a false web mode as the lowest buckling factor
    ([Example 48](../../examples/48_blade_dkt_triangles/)). Tip deflection, cap stress and skin buckling
    on curved Quad8 hold within 1%.

    Two remedies:

    - **Keep one element count along the span**, which leaves the webs' quads square:
      `column_shell_mesh(geo, h=h, counts="span")` from `implicit_geometry_kernel.mesh` (0.9.18)
      in place of `shell_mesh(geo, h=h)`. On that blade at h = 0.2 m it takes 3% more elements, gives the twist
      within 0.3% of the fine mesh and has no false web mode. At h = 0.1 m it takes 12% more elements.
    - **Halve `h`** for about the element density of earlier kernels. The skewed web elements stay,
      so check the result on a second mesh.

- **Geometry.** z is the span, x the chord (leading to trailing edge) and y the
  thickness, with the pitch axis at x = 0. Skin nodes lie on the skin mid-surface,
  half the skin thickness inside the outer mould line.
- **Laminates.** `build` looks laminates up by the kernel's layer label, then the label
  before `:`: `{"skin_suction_surface": ..., "spar_cap_suction_surface": ...,
  "shear_web_1": ..., "tip_closure": ...}`, so the two caps can differ (bend-twist or
  extension-twist coupling). Looking up by kind (`{"skin": ..., "cap": ..., "web": ...}`)
  still works with a `DeprecationWarning` and is removed in 0.4.0. A spar cap is stacked
  on the skin inside it, and the stack's mid-plane is the middle of the kernel's layer
  intervals (`implicit_geometry_kernel.mesh.layer_intervals`, `-eccentricity`). `build_pcomp` takes one `PcompAssignment`
  (plies inside to outside, offset) per kernel element instead, for laminates that
  change from partition to partition, such as the kernel's stepped sub-partitions
  carrying PreComp sectors (examples 24 and 25).
  `build_layered(laminate_for, kinematics)` calls `laminate_for(keys, thicknesses, z)` once
  per element with its own layer keys and thicknesses, innermost first, at its centroid,
  and places the stack it returns on the kernel's layer intervals. Use it with the kernel's
  layer extents (`apply_layer_extents`), where each element carries the plies that
  cover it; a ply book such as plybook's `PlyBook.laminate` fits as it is. Where the
  kernel reports fibre angles (`layer_angles`, from a ply book's fibre rules on its layer
  extents, kernel decision 0051), the call is `laminate_for(keys, thicknesses, z, angles=)`:
  radians about the element normal from the kernel's 0-degree axis, NaN where a layer has
  no rule. The ply book binds them; shell-fem only passes them on.
- **0-degree axis.** With no `material_axis`, each skin and web element takes the
  kernel's: the blade's reference axis tangent at the element, projected onto it (the
  `e1` of the kernel's laminate frame E, kernel decision 0044). That is the span axis
  on a straight blade, and it follows the axis on a prebent or swept one, so the
  kernel's fibre angles are applied from the direction they were measured from. Ribs
  and the tip closure take the section's chord. A given `material_axis` is one fixed
  direction for the whole blade.
- **Sets.** An element set per kernel region and partition (`spar_cap_suction_surface`,
  `skin_pressure_surface:trailing_edge`, `shear_web_0`, ...), plus `skin`, `caps`,
  `webs`, `ribs`, `tip_closure` and `all`; node sets `root`, `tip` and one per web.
  `blade.source_elements[i]` gives the shell elements made from kernel element `i`.
- **Elements.** The kernel's linear mesh gives `quad4` and `tri3`, its curved mesh
  `quad8_curved` and `tri6`. Both keep the torsional stiffness of thick-walled
  sections, because the skins are meshed on their mid-surface ([U7](U7_limitations.md)).
- **Trailing edge.** On the kernel's default trailing edge (`trailing_edge="medial"`) the two
  skins end in one wall, the `trailing_edge_bond`. It needs no laminate of its own: both
  skins' stacks are pressed into its thickness, every ply kept. Skins just ahead of it
  that would overlap are pressed into the room they have, which needs the `geometry`
  argument. `exclude=("trailing_edge_bond",)` leaves the bond out, and `build_pcomp` takes
  a bond laminate of your own.
- **Open segments.** `exclude=("tip_closure",)` leaves the kernel's tip closure out.
  Ribs, web ends and the tip closure otherwise come with the mesh, so a blade whose webs
  start and stop along the span needs no splitting.

## Define a ply book

A `Layup` defines a laminate ply by ply over element sets, with ply drops, instead of one
laminate per region:

```python
from laminate_constitutive_model import TsaiWuCriterion
from shell_fem import Layup, PlyDefinition
from shell_fem.processing.static.results.ply_failure import named_ply_failure

plies = [PlyDefinition("cap_12", glass, 1.0e-3, 0.0, elements="spar_cap", region=lambda x: x[2] < 4.0), ...]
layup = Layup(plies, reference="top")
layup.apply(mesh, blade.element_sets)
layup.check_drops(mesh, max_per_step=2, element_sets=blade.element_sets)
worst = named_ply_failure(solution, TsaiWuCriterion())     # per named ply
```

Plies are listed from the inside out; each covers an element set, optionally cut by a
region function. Every element gets the stack of plies over it, `drops` lists the edges
where plies stop and `ply_table` gives each ply's area and mass. See
[Example 21](../../examples/21_spar_cap_ply_drops/).

## Set material directions

`material_axis` (a vector, `FixedDirection`, `CylindricalDirection` or
`FieldDirection(f)`) sets each element's 0° direction; by default it is the global x
axis projected onto the element. Blade models take 0° along the span by default.
`ReferenceDirection`, `AngleField` and `TabulatedDrape` vary the ply angle over a ply
book.

## Offset the reference surface

`Laminate(..., offset=d)` or `laminate.with_offset(d)` puts the reference surface at
distance d below the mid-plane (d = h/2: reference on the bottom face); z is then
measured from that surface ([U4](U4_conventions.md)).

:::{warning}
In a closed section that twists, do not put the nodes on the outer face and offset the laminates. The section
comes out too soft, and **a finer mesh makes it worse**: by 3 to 7% on sandwich boxes and 7 to 27% on a smooth ellipse of
straight-edged elements, and by up to 29% with `FSDTModel("equilibrium")`, which shows the loss that the default factor 5/6 partly
hides on a sandwich. Put the nodes of each wall at z0 (below). On a smooth skin only, `directors=` with one normal per node is the alternative
([U7](U7_limitations.md), [bug log SO-006](../d/D6_bug_log.md#so-006)).
:::

The right node plane for torsion is where the wall's shear flow acts, z0 = B₆₆/A₆₆. It is the mid-plane if the wall is balanced through its
thickness, and 6.5 mm away in a 26 mm sandwich with skins of 5 and 1 mm. With the matrix taken about the mid-plane:

```python
abd = integrate_abd(laminate)          # laminate.offset == 0, from laminate_constitutive_model
z0 = abd[2, 5] / abd[2, 2]             # height above the mid-plane, along the element normal
laminate = laminate.with_offset(-z0)   # and move the nodes by +z0 along the normal
```

Where two walls meet at an angle, put the node where their z0 planes cross. To look for a wrong node plane, solve a torsion load on a coarse mesh with
`drilling_factor` 1e-3 and 0.1: a twist that moves by more than about 1% means the nodes are off z0. A twist that does not move does
not prove they are right. It misses offset spar caps, for example.

## Apply loads

A `LoadCase` collects any mix of loads; its methods chain:

| Method | Load |
| --- | --- |
| `add_nodal_load(node, dof, value)` | a force or moment at a node |
| `add_pressure(p, element_ids=None)` | pressure along the element normal; `p` is a number or a function of position |
| `add_line_load(nodes, force_per_length)` | a distributed load along a line of nodes |
| `add_traction(t, element_ids=None)` | a surface traction vector |
| `add_body_load(acceleration, element_ids=None)` | gravity or any uniform acceleration |
| `add_centrifugal(omega, origin, axis)` | rotation about an axis |
| `set_hygrothermal(state, element_ids=None)` | temperature and moisture change, linear through the wall or with values of its own in each ply |

```python
from shell_fem import LoadCase, LoadCombination

cases = [LoadCase("dead").add_body_load((0, 0, -9.81)),
         LoadCase("wind").add_pressure(lambda x: 800.0 * x[2]),
         LoadCase("tip").add_line_load(tip_nodes, (0.0, 0.0, -50.0))]
uls = LoadCombination("ULS", {"dead": 1.35, "wind": 1.5, "tip": 1.0})
```

Positive pressure acts along the element normal (counter-clockwise node order).
`LoadCombination` factors and sums named cases; a solve with several cases factorises the
stiffness once. See [Example 19](../../examples/19_load_combinations/).

A `HygrothermalState` varies linearly through the wall. To give each ply its own
temperature, moisture or eigenstrain (cure shrinkage, for example), pass the constitutive
model's `ThroughThicknessProfile`, listed from the bottom ply up. The stresses, the failure
indices and the buckling prestress follow it:

```python
from laminate_constitutive_model import ThroughThicknessProfile

sun = ThroughThicknessProfile.per_ply(temperature=[0.0, 5.0, 15.0, 40.0])  # four plies
loads = LoadCase("sun").set_hygrothermal(sun, element_ids=skin)
```

In the signatures, a `state` of type `ThroughThicknessState` is either of the two. The
profile needs as many plies as the laminates it acts on, so set it per element group
where the ply count changes. To combine it with a linear state, first write that state as
`ThroughThicknessProfile.from_state(state, laminate)`.

## Load a blade along its span

`shell_fem.pre_processing.load_library.blade_loads` turns spanwise distributions from an
aeroelastic code into shell loads, per span bay: `add_sectional_force`,
`add_sectional_torque` and `add_spanwise_pressure`, with `spanwise(z, values)` to
tabulate a distribution and `clamp_root(blade)` for the root support. See
[Example 29](../../examples/29_full_blade_loading/).

A blade meshed by hand needs element edges at stations of constant z. Without them the loads are spread over bays longer than an element, and on a
tapered or swept blade their total is wrong; shell-fem warns about it ([bug log PR-005](../d/D6_bug_log.md#pr-005)).

The torque is not applied as a shear flow along the wall. Each point of the skin is pushed at right angles to the line from the skin
centroid, in proportion to its distance. The total is right, but on a flat section most of the torque acts normal to the wall
(60% on a 4 to 1 ellipse), which distorts the section where the load acts and changes the twist read there.
`add_sectional_force` moves its force to the application point in the same way. To compare with a beam, read the twist away from the loaded
stretch or at a rib or closed tip. Reading it at the web feet rather than over the whole skin reduces the effect, but does not remove it ([bug log PR-004](../d/D6_bug_log.md#pr-004)).

## Apply supports and constraints

```python
from shell_fem import DOF, BoundaryConditions, EnrichedDOF

bcs = BoundaryConditions()
bcs.fix(edge_nodes, [DOF.UZ])              # any DOFs, optionally to a prescribed value
bcs.clamp(root_nodes)                      # all six DOFs
bcs.fix_direction(edge_nodes, (1.0, 1.0, 0.0))   # skew support
bcs.add_spring([node], [DOF.UZ], 5e5)      # grounded spring
bcs.tie((slave, DOF.UX), (master, DOF.UX)) # equal DOFs
```

`add_constraint` gives a general multi-point constraint u_s = Σ c_i u_i + c0, and
`rigid_link` (RBE2) and `distributing_link` (RBE3) tie a reference node to a set of
nodes. All constraints are eliminated as U = T q + g. RZT and layerwise DOFs are fixed
with `EnrichedDOF.X`, `EnrichedDOF.Y` or `EnrichedDOF.ALL`. A free rigid-body mode raises
`SingularStiffnessError`. Hold all six rigid-body motions, even under loads in balance; version 0.3.0 solves many
models that are held at too few points without a warning ([SO-007](../d/D6_bug_log.md#so-007)).

## Check a model before solving

`ModelChecker().check(mesh, bcs)` reports distorted or warped elements, CLPT on thick
plates, the default shear factor on a wall with a soft core, an untied Tri6 (`tying="none"`) on a shell thinner than span/100, likely unit
mix-ups and missing supports before a solve.

## Run a linear static analysis

`LinearStaticRunner` takes a linear static solve through these steps in order
([R6](../r/R6_linear_statics.md)):

| Step | What it does |
|---|---|
| Assemble | element stiffness and springs into global K |
| Constrain | supports and multi-point constraints as U = T q + g |
| Reduce | K_r = Tᵀ K T |
| Factorise | K_r, once for all load cases |
| Assemble the loads | nodal, pressure, traction, line, body, centrifugal and hygrothermal loads into F |
| Solve | K_r q = Tᵀ (F − K g) for each load case |
| Reconstruct | U = T q + g |
| Primary results | reactions R = K U − F, in a `SolutionResult` per load case |

```python
from shell_fem import LinearStaticRunner, LoadCombination

results = LinearStaticRunner(mesh, bcs, [dead, wind],
                             [LoadCombination("uls", {"dead": 1.35, "wind": 1.5})]).execute().get_results()
results["uls"].displacements, results.diagnostics.phase_times   # wall time of each step
```

`StructuralGlobalSolver().solve(...)`, `solve_many` and `solve_combinations` run the same
steps. The linear system is solved by `SparseLinearSolver` (SciPy) when SciPy is
installed and `DenseLinearSolver` (Cholesky) otherwise; pass `linear_solver=` to choose.
See [Example 15](../../examples/15_solver_scaling/) for how they scale.

## Run linear buckling

`LinearBucklingRunner` runs the static stages for one reference load, assembles the
geometric stiffness of the prestress (membrane resultants on shells, Cauchy stress on
layered solids), and solves (K + λ K_g) φ = 0 with a dense or Lanczos eigensolver:

```python
from shell_fem import LinearBucklingRunner, linear_buckling

factors = linear_buckling(mesh, bcs, load, n_modes=1).load_factors
results = LinearBucklingRunner(mesh, bcs, load, n_modes=4).execute().get_results()
results.critical_load_factor, results[0].displacement_array()   # lowest factor, first mode shape
```

**Water or air pressure on a closed section:** pass `pressure="follower"` to either. By default the pressure
keeps its direction as the wall turns, and a long closed section then twists off at a load that real
pressure does not cause, or a short one buckles too late ([bug log SO-011](../d/D6_bug_log.md#so-011)):

```python
results = LinearBucklingRunner(mesh, bcs, load, n_modes=4, pressure="follower").execute().get_results()
```

**Springs or other members that your own `assembler` adds to K** need their geometric stiffness too, or the load factors
can come out far too high. Pass a function of the static solution that returns it as a matrix over all DOFs:

```python
def spring_geometric_stiffness(reference):
    u = reference.displacements
    ...  # for each spring, from node p to node q along the unit vector d, with stiffness k and length L:
         # N = k * d @ (u_q - u_p), and N / L * (I - d d^T) times [[1, -1], [-1, 1]] on the translations of p and q
    return K_g_springs

LinearBucklingRunner(mesh, bcs, load, assembler=with_springs, pressure="follower",
                     extra_geometric_stiffness=spring_geometric_stiffness)
```

`tests/test_follower_pressure.py` has a full example, a box with springs across it. `BladeStaticRunner` hands both options on
as `buckling_pressure` and `buckling_extra_geometric_stiffness`.

Give sandwich walls `FSDTModel("equilibrium")`: with the default factor their buckling load comes out far too high, and
the runner warns ([U7](U7_limitations.md)).

It returns positive load factors by default, or both signs. Every shell element is
checked against classical buckling loads in
[Example 28](../../examples/28_linear_buckling/).

## Analyse a blade

`BladeStaticRunner` runs load cases and combinations on a clamped blade and reports root
loads, section loads at every span cut, deflection and twist along the span, optional
linear buckling of each case (`buckling_modes=`) and the ply failure field of each case
(`failure_criterion=`):

```python
from laminate_constitutive_model import TsaiWuCriterion
from shell_fem.simulation_runner.blade.blade_static_simulation import BladeStaticRunner

results = BladeStaticRunner(blade, [aero, gravity, rotation], [uls], buckling_modes=4,
                            failure_criterion=TsaiWuCriterion()).execute().get_results()
results["ULS"].root_load, results["ULS"].tip_translation, results["ULS"].buckling.critical_load_factor
```

See [Example 29](../../examples/29_full_blade_loading/) and
[Example 31](../../examples/31_ply_failure/).

## Compute natural frequencies

`vibration_modes(mesh, bcs, n_modes=6)` gives natural frequencies and mass-normalised mode
shapes, with generalised mass, rigid-body mass participation and per-element modal strain
energy. `mass="lumped"` uses HRZ-lumped mass instead of the consistent default. An
optional `StripHeaveAddedMass(areal_density=...)` adds strip-theory added mass for blades in
water, in kg/m² on the shell normal: the added mass per unit span
(`rho_fluid * pi * (chord/2)**2` for a flat plate) divided by the chord. Every shell carries
it, so halve it on a closed section, whose two skins share it. It suits the bending of slender
plates; twist needs 3/8 of it
([Example 49](../../examples/49_vibration_in_water/)).

For bending and twist in one run, or a chord that changes along the span, pass a flow solution's matrices on
whole sections instead. shell-fem does not compute them. They act once on a closed section, and along the chord only if `edgewise_kg_m` is given:

```python
water = SectionAddedMass(midchord=points,           # (n, 3), along the span
                         normal=(0.0, 1.0, 0.0),    # normal to the chord; one per point on a twisted blade
                         heave_kg=heave, pitch_kg_m2=pitch)   # (n, n) each
vibration_modes(mesh, bcs, added_mass=water)
```

Use them on smooth outlines at least five chords long. [bem](https://github.com/samhughes-fea/bem)'s
`finite_plate_added_mass` gives both matrices. It requires `thickness_ratio`, the section's thickness over its chord at each
station: with 0 the pitch inertia is a thin plate's, 13% too heavy at 24% thick and 42% at 40%. Without
`pitch_kg_m2` the water resists no twist, and twist reads high.

A thick section also moves water along its chord, which lowers the edgewise frequencies. Pass it as `edgewise_kg_m`, in kg per
metre of span, one value or one per point; it is left out by default. bem's `edgewise_added_mass_per_length` gives it from the
section's outline; call it once per point where the section changes. An ellipse has the thickness ratio squared of a plate's
heave value. It acts from the first point to the last, so take the points close to both ends: points that
stop 5% of the span short at each end lose 16 to 19% of its energy in the first two bending shapes. With points as close to the
ends as bem's, 48 of them are within 0.4%, 24 within 1.4% and 12 up to 5% low.

On a twisted blade give one normal per point, all to the same side of the chord. One normal for a blade with 40 degrees of twist puts the
edgewise energy in first bending up to 40% out, either way. Both bem functions are on its
main branch, not in a release yet (0.3.0 has neither). See also
[Example 38](../../examples/38_free_vibration/) and [V9](../v/V9_vibration.md).

`prestress=` takes a static solution of the same mesh and gives the modes about that
loaded state. For a structure that spins, `rotating_modes` solves the centrifugal load
itself and adds spin softening and Coriolis; `campbell_diagram` does it at many speeds on
one assembly:

```python
steady = StructuralGlobalSolver().solve(mesh, bcs, load_case)
loaded = vibration_modes(mesh, bcs, n_modes=6, prestress=steady)

diagram = campbell_diagram(mesh, bcs, omegas=[0.0, 0.5, 1.0], axis=(0, 1, 0), n_modes=6)
diagram.frequencies_hz        # (speeds, modes), seen from the structure
diagram.whirl                 # +1 forward, -1 backward
diagram.growth_rates          # positive: that mode is unstable
```

Loads that do not depend on the speed go in `load_case=`. `coriolis=False` leaves Coriolis
out. A structure with no supports, such as a free ring, has rigid motions: give
`static_bcs=` just enough supports to hold it in the static solve, and a `shift=` (rad/s)
near the modes you want, so that the search does not start at the rigid ones.

By default the structure vibrates about the shape of its mesh. If the rotation bends or
untwists it by more than a fraction of its thickness, vibrate it about the shape it
takes instead; prefer curved Quad8, which stays accurate when it bends:

```python
spinning = rotating_modes(mesh, bcs, omega=1.0, axis=(0, 1, 0), n_modes=6, steady_state="nonlinear")
spinning.steady_displacements   # the shape the modes are about
```

See
[Example 46](../../examples/46_spinning_structures/) and [R12](../r/R12_free_vibration.md).

## Study mesh convergence

`MeshConvergenceStudy` and `blade_convergence_study` run a model on a ladder of refined
meshes and report the observed order, the Richardson extrapolation and the ASME grid
convergence index (Celik et al. 2008) of every result through
`processing.diagnostics.grid_convergence_index`. See
[Example 30](../../examples/30_mesh_convergence/) and
[verification](../v/V8_mesh_convergence.md).

Keep the refinement ratios close to each other. In version 0.3.0, if the coarse ratio is above about the square of the fine one,
such as 2 and 1.3, the order and the GCI can be wrong or the function raises ([SO-008](../d/D6_bug_log.md#so-008)).

## Run a geometrically nonlinear analysis

`GeometricNonlinearRunner` solves large-displacement statics by Newton's method with
load stepping, with every shell element carried through large rotations by an
element-independent corotational frame ([R8](../r/R8_corotational.md)):

```python
import numpy as np
from shell_fem import DOF, GeometricNonlinearRunner

results = GeometricNonlinearRunner(mesh, bcs, load, load_factors=np.linspace(0.1, 1, 10)).execute().get_results()
lam, w = results.node_path(tip, DOF.UZ)     # load factor and deflection along the path
```

Loads are dead (they keep their undeformed direction). Prescribed values in the
boundary conditions scale with the load factor, which gives displacement control
through a limit point. `pressure="follower"` makes a pressure turn with the surface, and
`ArcLengthRunner` follows a path through limit points
([U7](U7_limitations.md)). See [Example 33](../../examples/33_geometric_nonlinearity/)
and [V5](../v/V5_nonlinear.md).


## Use the isogeometric Kirchhoff-Love patch

`KirchhoffLovePatch` is one B-spline patch over an exact surface map, with three
displacement components per control point and no rotations ([R5](../r/R5_isogeometric.md)).
It is a separate model, not a mesh element: build it on a `ParametricSurface` or on the
kernel's partition patch through `KernelPatchSurface`, and fix, clamp or mirror its edges
on the patch itself.

```python
from shell_fem import KirchhoffLovePatch

patch = KirchhoffLovePatch(surface, laminate, spans=8, degree=3)
```

The shell benchmarks run it as the element names `"iga2"` to `"iga9"`
([V3](../v/V3_shell_obstacle_course.md)).

`KirchhoffLoveShell` joins patches along shared edges (`connect()` finds them by
geometry), and `KernelBladeShell` builds a whole blade from the kernel's partitions:

```python
from shell_fem import KernelBladeShell

shell = KernelBladeShell(geometry, {"skin": skin, "cap": cap, "web": web},
                         zs=np.linspace(0.0, 10.0, 21), spans_along=20, h_around=0.1)
solution = shell.clamp_root().add_traction((0.0, 1000.0, 0.0), kinds=("skin", "cap")).solve()
v = solution.displacement(0, 0.5, 1.0)   # patch 0 at (s, t)
```

[Example 34](../../examples/34_isogeometric_blade/) compares it with the curved Quad8 blade.


## Read results

`ResultsExtractor` turns a solution into arrays at each level of fidelity:

```python
from laminate_constitutive_model import TsaiWuCriterion
from shell_fem import ResultsExtractor

ex = ResultsExtractor(result, load_case=loads, criterion=TsaiWuCriterion())
ex.gauss_points()   # strains and N, M, Q at the Gauss points
ex.ply_points()     # ply stresses (global and fibre axes) and failure indices
ex.elements()       # element N, M, Q, strain-energy split, worst ply
ex.nodes()          # displacements, reactions, extrapolated and averaged N, M, Q
ex.totals()         # strain energy, external work, reaction sums, equilibrium residual
ex.formulation()    # B, C_ee, C_ss, N, J, weights at the same recovery points
ex.to_csv("results/")
```

For the bilinear element, moments and stresses are most accurate at element centroids
(O(h²) convergence); nodal values are smoothed for plotting. See
[Example 03](../../examples/03_result_fidelity/).

Also on a solution: `deflection_profile` (section translation, rotation and twist along
one axis), `section_loads` (internal forces and moments at span cuts) and
`outer_ply_stress_strain` (stress and strain on the outer ply faces).

## Recover through-thickness stresses

`ExactStressRecoverer` gives the constitutive ply stresses through the stack.
`ply_stack_stress_strain` returns the same field for every element. The shell stresses
have no σz, and FSDT's interlaminar shear jumps between plies, so
`EquilibriumStressRecoverer` integrates the 3D equilibrium equations through the
thickness for any theory and checks every ply interface for delamination onset:

```python
from shell_fem import EquilibriumStressRecoverer, ply_stack_stress_strain

rec = EquilibriumStressRecoverer(result, loads)
tau_yz, tau_xz, sigma_z = rec.transverse_stresses(element, 0.0, 0.0, z)
worst = rec.critical_interface()     # DelaminationOnsetCriterion by default
ply_stack_stress_strain(result, recoverer=rec)
```

In-plane strains are smoothed to the nodes by superconvergent patch recovery,
differentiated twice, and integrated analytically through each ply. See
[Example 02](../../examples/02_through_thickness_stresses/) and
[Example 17](../../examples/17_pagano_benchmark/), which checks it against Pagano's
3D solution.

## Evaluate ply failure

Any failure criterion of the constitutive model can be evaluated per ply:
`ply_failure_field(solution, criterion)` gives the index of every ply at every point,
`failure_envelope` the worst over several load cases, and `named_ply_failure` the worst
per named ply. Failure criteria report first-ply failure; there is no progressive
damage. See [Example 31](../../examples/31_ply_failure/).

## Write ParaView files

```python
from laminate_constitutive_model import TsaiWuCriterion
from shell_fem import write_pvd, write_vtu

write_vtu("out/blade", solution, TsaiWuCriterion(), layered=True)   # model and one cell per ply
write_pvd("out/cases", {"dead": dead_solution, "wind": wind_solution})
```

`write_vtu` writes the deformed model with displacements, stress resultants and failure
indices, plus (with `layered=True`) a second file with one cell per ply, offset through
the thickness. `write_pvd` collects several load cases.

## Plot fringes

`shell_fem.post_processing.plots` draws fringe plots of element values on a blade
surface (`surface_fringe`) and on a section through it (`section_fringe`) with
matplotlib (`pip install -e ".[plots]"`).

## Extract beam section properties

`beam_section_properties(blade)` extracts beam stiffness from a prismatic shell segment:

```python
props = beam_section_properties(blade)
props.stiffness_6x6, props.stiffness, props.shear_centre, props.mass_per_length, props.bend_twist_coupling
props = beam_section_properties(blade, warping=True, end_ribs=0.2)   # adds stiffness_7x7, EGamma
```

The matrices nest, and each adds a deformation the one before leaves out:

| Matrix | Strains | Forces | Adds |
|---|---|---|---|
| `stiffness` (4 × 4, classical) | ε, κx, κy, κz | N, Mx, My, Mz | extension, bending, Saint-Venant torsion and their couplings |
| `stiffness_6x6` (Timoshenko) | γx, γy, ε, κx, κy, κz | Fx, Fy, N, Mx, My, Mz | transverse shear and its couplings with twist (the shear centre) and bending |
| `stiffness_7x7` (Timoshenko-Vlasov) | ... and κz′ | ... and the bimoment B | restrained warping: EΓ, with Benscoter's warping shear stiffness alongside |

The 6 × 6 is in the BeamDyn / windIO order, about the reference point, with
γx = u_x′ − θy and γy = u_y′ + θx. The 4 × 4 is the 6 × 6 with the shear forces free, so
it is what an Euler-Bernoulli code wants. `transform_beam_stiffness(K, offset, angle)`
moves a 6 × 6 to another point or turns its axes. The theory is [R10](../r/R10_beam_properties.md). See [Example 20](../../examples/20_blade_beam_properties/) and
[Example 24](../../examples/24_iea15mw_section_properties/).

## Run an external solver

The same model runs through pluggable solver kernels, so a native result can be checked
against a commercial or open-source solver:

```python
from shell_fem import AnalysisModel, CalculiXKernelAdapter, NativePythonKernelAdapter

model = AnalysisModel(mesh, bcs, loads)
native = NativePythonKernelAdapter().run(model)
ccx = CalculiXKernelAdapter(work_dir="runs/ccx").run(model)
```

`create_kernel("calculix")` builds a kernel by name from the `KernelRegistry`. If `ccx` or
`nastran` is not on the `PATH`, the kernel still writes its input deck and reports
`KernelStatus.SKIPPED`. Anything a deck cannot express raises `UnsupportedFeatureError`.
The decks describe the laminate, not the native kinematic model: each external solver
uses its own shell theory.

### CalculiX

Tested against ccx 2.21.

- CalculiX allows composite shell sections on S8R and S6 only, so each Quad4 is promoted
  to S8R and each Tri3 to S6 by adding shared mid-side nodes; Quad8 and curved Quad8 map
  to S8R and Tri6 to S6 directly.
- Each element group gets `*ORIENTATION` cards from its material axes and ply angles,
  `OFFSET` from the laminate offset, and springs become SPRING1 elements.
- CalculiX reports stresses in each layer's own axes, so profiles are compared in the
  material frame.
- Moisture loads become an equivalent expansion coefficient α + β·ΔC/ΔT, exact for
  uniform states.
- `AnalysisModel(buckling_modes=...)` runs a `*BUCKLE` step as well.
- Refused, because CalculiX would solve something else: a temperature on some elements only,
  a centrifugal load with a negative factor, and constraints on the rotations of shell nodes
  (a `rigid_link` with `rotations=True`; use a `distributing_link`).
- A moment about the wall normal is lost in CalculiX on a flat wall and misapplied on a curved
  one. The writer warns; give it as in-plane forces instead ([bug log SO-017](../d/D6_bug_log.md#so-017)).

!!! warning "CalculiX 2.21"
    Run `ccx` single-threaded on large models: multithreaded runs of the 54k-DOF blade
    gave wrong and varying results. `*EL PRINT` of composite shells with more than 13
    layers can crash.

### Nastran

- Writes a fixed-field SOL 101 deck with GRID, CQUAD4 / CTRIA3 / CQUAD8, PCOMP (Z0 from
  the offset), MAT8, CORD2R material axes where needed, SPC1/SPC, MPC, CELAS2 springs,
  FORCE/MOMENT, PLOAD2 and TEMPD / TEMPP1 cards.
- Runs `nastran <job>.bdf batch=no scr=yes` and reads the displacement and
  layered-composite stress tables from the `.f06`.
- The parser is tested against MSC-format excerpts, but the adapter has not been run
  against a licensed Nastran install yet.

### The benchmark runner

```bash
shell-fem-benchmarks --n 10 --work-dir benchmark_runs
```

Builds a simply supported 200 mm square plate, `[0/45/-45/90/0/90]` in T300/5208, under
1 kPa pressure and a 50 K cool-down; runs the native, CalculiX and Nastran kernels;
compares the four native kinematic models; prints failure indices at the centre element;
and reports displacement and ply-stress error statistics (MAE, maximum error, RMS) of each
external solver against the native one. If `ccx` or `nastran` is not on the `PATH`, that
kernel still writes its input deck and is reported as `skipped`, so the run always
completes.

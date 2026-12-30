# 25 · CalculiX cross-check on a 20 m blade segment

Example 07 checks the native solver against CalculiX on a flat coupon. This one
does it at blade scale: a 20 m outboard segment of the IEA 15 MW published blade,
with its published layup, under an operating-type load. The same analysis model
goes to both solvers, once meshed with Quad4 shells and once with curved Quad8.

The results are computed from private blade data, so no number or figure is committed
([G-0026](https://github.com/samhughes-fea/repository-guidelines/blob/main/decisions/G-0026-public-reference-designs-can-be-local.md)).
The script prints the comparison and draws `figures/blade_calculix_crosscheck.png`
(git-ignored). [Example 32](../32_full_blade_calculix/) shows the same check with its results
on a blade defined in this repository.

## The model

| Item | Value |
|---|---|
| Segment | IEA 15 MW blade from r = 64.5 m to r = 84.7 m (20.2 m), chord 4.07 m to 3.27 m, published twist (1.5° to −0.4°) |
| Section | The r = 64.5 m station from example 24: FFA-W3 blend about 27% thick, 89 mm carbon spar caps (18–40% chord), 27 mm foam-cored glass panels, 30 mm glass UD trailing-edge reinforcement, two foam-cored webs; the 56 mm flatback is pinched shut by the geometry kernel at the skin mid-surfaces, so its web is left out |
| Layup | The same along the segment (the r = 64.5 m station's sectors and laminae), laid inward from the outer mould line (`build_pcomp`) on the geometry kernel's mesh of the skin mid-surfaces; each PreComp sector is a kernel sub-partition |
| Meshes | The kernel's Quad4 mesh, 40 along the span (4440 elements), and its curved Quad8 mesh, 20 along the span (1380 elements). Sector edges closer than 0.3% of the chord to a partition end are dropped (see below) |
| Support | Root section clamped |
| Loads | Suction 1.7 kPa and pressure 0.8 kPa at the root, both rising 30% to the tip (about 10 kN/m flapwise); edgewise gravity; outboard shear at the tip, 250 kN flapwise on the web nodes and 60 kN edgewise on the skin nodes |

```bash
apt install calculix-ccx    # ccx on the PATH
python examples/25_blade_calculix_crosscheck/blade_calculix_crosscheck.py
```

Without `ccx` the script says so and stops. It takes about two minutes.

## Walkthrough

1. **The segment.** `examples/_shared/iea15mw.py` turns a station of the
   published blade (the PreComp sections of example 24) into a geometry-kernel
   loft, meshes it with a mesh line on every sector edge and gives each element its
   sector's laminate. `build_segment` tapers the chord and twists the section along
   the span:

   ```python
   blade = build_segment(ROOT, LENGTH, tip_chord=TIP["chord"], twist=(ROOT["twist_deg"], TIP["twist_deg"]),
                         straighten_slivers=True, element="quad4", n_span=40, h_perimeter=0.012)
   ```

2. **Loads.** Pressures are functions of position, so they rise along the span;
   suction acts along the outward normal on the suction side, pressure against it
   on the pressure side. Gravity is a body load. The outboard blade's shear goes on
   the tip nodes of the webs (flapwise) and of the skins (edgewise):

   ```python
   load = LoadCase("operating").add_body_load((-9.81, 0.0, 0.0))
   load.add_pressure(lambda x: 1.7e3 * (1 + 0.3 * x[2] / LENGTH), suction_side)
   load.add_pressure(lambda x: -0.8e3 * (1 + 0.3 * x[2] / LENGTH), pressure_side)
   ```

3. **Both solvers.** One `AnalysisModel` holds the mesh, supports, loads and the
   elements to report ply stresses for (both spar caps along the span, and one
   sandwich panel). `NativePythonKernelAdapter` and `CalculiXKernelAdapter` run it.
   CalculiX accepts composite shells only as S8R, so the Quad4 mesh is promoted to
   S8R with straight-sided mid-side nodes, and the curved Quad8 mesh is written
   node for node. CalculiX then expands every S8R into a 20-node brick with the
   plies inside it, so it treats the skins, the 95 mm thick caps, the
   web-to-skin joints and the pinched trailing edge in 3D.

4. **Comparing.** Section deflection and twist come from the node translations
   of each mesh section (CalculiX does not print shell rotations): the mean
   translation, and the least-squares rotation about the span axis. Ply stresses
   are compared in material axes at two points per ply.

## Results

The script prints, for both meshes, the tip deflections and twist and the ply stresses of the
two solvers, and draws four panels:

- **Top left:** flapwise and edgewise deflection along the segment.
- **Top right:** twist. The flap load acts away from the shear centre, so the segment twists;
  the kink near the tip is where the tip forces go in on the web and skin nodes (the same
  nodal forces in both solvers). The curved mesh is twice as coarse around the section.
- **Bottom left:** fibre stress in the carbon of both caps.
- **Bottom right:** ply stresses through the suction-side sandwich panel at a quarter span:
  the glass faces carry the load and the foam core next to nothing.

On the kernel mesh every sector laminate is laid from the mould line and offset from the
nodes, which CalculiX's brick expansion takes in 3D and the shell through its offset
stiffness. The other differences come from the two element formulations (FSDT shells
with a shear correction factor against 3D bricks with reduced integration) and
from where the stresses are sampled. The transverse stress σ22 in the caps is
small beside the fibre stress, so its relative error is large.

## What the check found

Running a blade through CalculiX exposed a problem in the CalculiX deck writer,
fixed in this change. Body loads were written as nodal forces and moments (the
moments come from the skin offset). CalculiX turns moments on shell nodes into
mean-rotation equations, which it rejected at the clamped root ("zero
coefficient on the dependent side of an equation") and which turned some
expanded bricks inside out at the flatback corners. Body loads are now written as
`*DLOAD, GRAV`, which CalculiX integrates over the expanded bricks, so the
offsets and ply densities are included directly.

Thick laminates on narrow elements are CalculiX's limit: it expands each shell into
a brick its laminate thick. Sector edges closer than 0.3% of the chord to a
partition end are dropped (`MERGE_CHORD` in `_shared/iea15mw.py`), which removes
slivers at the spar-cap edges. And where the geometry kernel folds the two skins
together at the pinched trailing edge, it can leave a row of curved elements narrower
than their laminate is thick, whose expanded bricks turn inside out ("nonpositive
jacobian"); `build_segment(straighten_slivers=True)` puts their mid-side nodes on
the straight edges, for both solvers.

Clamped shell edges keep their rotation constraints. Without them CalculiX fixes
only the mid-surface node of each expanded shell node and the edge becomes a
hinge (a clamped curved panel in `tests/test_generality.py` then deflects 40%
more than the native solver).

## Things to try

- Swap the station: `ROOT, TIP = DATA["stations"][4], DATA["stations"][5]` runs the
  outboard r = 84.7–104.8 m segment, which has a sharp trailing edge (the kernel
  meshes up to where the skin mid-surfaces meet, 2–3% of the chord short of it).
- Add `CalculiXKernelAdapter(threads=4)` for a faster CalculiX solve, and check the result against a
  one-thread run: the multithreaded solver of ccx 2.21 sometimes returns a wrong solution on large
  models (see example 32).
- Monitor other elements (webs, the leading-edge panel) by adding them to
  `monitor_elements`.

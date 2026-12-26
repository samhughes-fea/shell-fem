# 21 · Spar cap ply drops from a ply book

A real spar cap is not one laminate: it is a stack of named plies, each laid over
part of the blade, and the cap thins towards the tip as plies stop. This example
builds a tapered, twisted blade segment on the geometry kernel's shell mesh, then
rebuilds its spar caps ply by ply from a ply book (`Layup`), the way the laminate schedule of a
blade is written. Every element gets the stack of the plies that cover it, and
results come back per named ply.

![Cap thickness along the span, cap strain, and the worst Tsai-Wu index of each cap ply](figures/spar_cap_ply_drops.png)

## The model

| Item | Value |
|---|---|
| Geometry | 10 m segment, root 1.2 m NACA 0024, tip 0.6 m NACA 0018, −6° twist, pitch axis at 35% chord |
| Layout | the kernel's `2D-F-LC-0R`: webs at 20% and 50% chord, the spar caps between them |
| Mesh | the kernel's curved 8-node shell mesh (`quadratic_shell_mesh`), 5 cm round the section, 40 elements along the span, FSDT; tip open |
| Skins | E-glass/epoxy [45/−45/0/−45/45], 0.5 mm plies |
| Webs | E-glass/epoxy [45/−45]s |
| Spar caps | ply book: inner skin [±45], 8 full-length UD plies, 12 more UD plies stopping in pairs at 2, 3, 4, 5, 6 and 7 m, outer skin [∓45/0] |
| Load | flap pressure on the pressure side, 0 at the root to 3 kPa at the tip |
| Supports | root clamped |

```bash
python examples/21_spar_cap_ply_drops/spar_cap_ply_drops.py
```

It takes about two and a half minutes, most of it writing the ply-by-ply VTK file.

## Walkthrough

1. **Blade geometry.** Stations give the chord, airfoil, twist and pitch axis along
   the span; the geometry kernel lofts them, places the webs and caps, and meshes
   the skin and web mid-surfaces with curved 8-node quads:

   ```python
   stations = [Station(0.0, 1.2, Airfoil.naca4("0024"), pitch_axis=0.35),
               Station(10.0, 0.6, Airfoil.naca4("0018"), twist=-6.0, pitch_axis=0.35)]
   geo = BladeGeometry(stations, "2D-F-LC-0R", skin.thickness, spar_cap_thickness=...,
                       shear_web_thickness=web.thickness, web_positions=(0.2, 0.5), pitch_axis=0.35)
   mesh = quadratic_shell_mesh(shell_mesh(geo, h=0.05, zs=np.linspace(0, 10, 41)), geo)
   laminates = {"skin_suction_surface": skin, "skin_pressure_surface": skin,
                "shear_web_0": web, "shear_web_1": web,
                "spar_cap_suction_surface": root_cap, "spar_cap_pressure_surface": root_cap}
   blade = BladeBuilder.from_shell_mesh(mesh, geo, exclude=("tip_closure",)).build(
       laminates, FSDTModel())
   ```

   Skin normals point outwards and the nodes lie on the skin mid-surface. The 0°
   direction follows the span.

2. **The ply book.** Each `PlyDefinition` names a ply, its material, thickness and
   angle, the element set it lies on, and optionally a region function that cuts
   it short. Plies are listed from the inside out and the outer mould line stays
   fixed (`reference="top"`):

   ```python
   PlyDefinition("cap_12", glass, 1.0e-3, 0.0, elements="caps", region=lambda x: x[2] < 4.0)
   layup = Layup(plies, name="cap", reference="top")
   layup.apply(blade.mesh, blade.element_sets, element_ids=blade.elements("caps"))
   ```

   The ply book is the whole capped wall, its skin plies included. It is laid from
   the mould line, as in the mould: `reference="top"` puts each stack's outer face
   on the nodes, and the script then shifts every cap stack outward by half the skin
   thickness, so the outer face sits on the mould line while the nodes stay on the
   skin mid-surface. The cap's mid-plane steps inwards at every drop through its
   offset, not by moving nodes.

3. **Checking the schedule.** `layup.drops(...)` lists every element edge where a
   ply stops (192 here, both caps), `check_drops(max_per_step=2)` flags edges where
   more plies stop at once than allowed, and `ply_table(...)` gives the area and
   mass of each ply (163 kg of cap).

4. **Results per ply.** After the solve, `named_ply_failure(solution, TsaiWuCriterion())`
   returns the highest index of each named ply and where it occurs.

5. **Beam check.** `beam_reference` in the script treats the segment as a beam. At
   81 stations it builds the section (the airfoil blended from NACA 0024 to 0018,
   the chord, and the cap laminate the ply book gives at that station), finds its
   stiffness from thin-walled beam theory (`_shared/thin_wall.py`: laminate walls,
   Bredt-Batho shear flows in the three cells), and integrates the curvature from
   the bending moment of the pressure load twice from the clamped root. Twist and
   shear deformation are left out.

6. **ParaView.** `write_vtu(..., layered=True)` writes the shell model and a second
   file with one cell per ply, offset through the thickness, so the ply drops can
   be seen and coloured by failure index.

## Reading the figure

| | Shell model | Thin-walled beam |
|---|---|---|
| Tip flap deflection | 402.7 mm | 406.3 mm |
| Cap strain at z = 1.0 m | −882 µε | −887 µε |
| Cap strain at z = 4.5 m | −814 µε | −818 µε |
| Cap strain at z = 8.5 m | −205 µε | −205 µε |

The shell model and the beam agree within 0.9% in deflection and 0.6% in cap strain.
The pressure acts on the pressure-side skin and not on the millimetre-wide strip of bonded
trailing edge behind it, which takes 0.15% off the shell's load.

- **Left:** the cap steps from 22.5 mm to 10.5 mm in six 2 mm steps.
- **Middle:** the spanwise strain at the mid-plane of the suction-side cap,
  against the beam. Between drops the compressive strain falls towards the tip
  with the bending moment; at each drop the cap loses two plies and the strain
  steps up by about 8%. Shell and beam agree within 0.6% everywhere except right
  at each drop, where the shell spreads the step over one element and the beam
  jumps. (The strain is taken at the cap's own mid-plane, through the stack's
  offset from the nodes.)
- **Right:** the worst Tsai-Wu index of each cap ply. The full-length plies peak
  at the root. The dropped plies that run furthest out score highest, because
  the cap they end in is thinner for its bending moment. All are low at this load
  (the highest index in the cap stack, 0.11, is in the outer ±45 skin ply at the
  root).

The beam check covers the global load path: the ply book, the section
stiffness at every station and the taper. What the beam cannot give is the
local picture at a drop: the interlaminar stresses there are example 22.

## Things to try

- Stop more plies at once and see `check_drops` flag the edges.
- Turn the cap plies to ±5° on one side (`angle=5.0`) for bend-twist coupling.
- Open `vtk/blade_plies.vtu` in ParaView, threshold on `failure_index`, and
  scale the ply thickness with `thickness_scale` to see the drops.

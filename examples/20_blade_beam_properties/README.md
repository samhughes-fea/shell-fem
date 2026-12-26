# 20 · Blade beam properties and bend-twist tailoring

Aeroelastic codes model a blade or wing as a beam. They need, at each station,
the section's stiffness matrix, its shear and tension centres and its mass per
length. This example extracts all of them from a shell model of a blade segment,
then turns the spar cap fibres off-axis to couple flap bending to twist, the
mechanism behind load-alleviating, bend-twist-coupled blades.

![The section and its centres, stiffness against cap angle, and the bend-twist coupling coefficient](figures/blade_beam_properties.png)

## The model

| Item | Value |
|---|---|
| Section | NACA 0024, 1 m chord, pitch axis at 30% chord |
| Segment | 12 m prismatic (12 chords), the geometry kernel's curved 8-node shell mesh (6 cm round the section, 40 elements along the span), FSDT; tip open |
| Skins | E-glass/epoxy [0/45/−45]s, 0.5 mm plies (3 mm) |
| Spar caps | 16 × 0.5 mm T300/5208 stacked on the skin between the webs (18–48% chord), at +θ on the suction side and −θ on the pressure side |
| Webs | E-glass/epoxy [±45]s at 18% and 48% chord |
| Sweep | θ = 0° to 30° in 5° steps |
| References | thin-walled beam theory (`_shared/thin_wall.py`); PreComp on the same section (`data/precomp_reference.json`) |

```bash
python examples/20_blade_beam_properties/blade_beam_properties.py
```

## Walkthrough

1. **Building the section.** Two stations with the same airfoil make a prismatic
   segment. The geometry kernel lofts it with its `2D-F-LC-0R` layout (two webs, a
   spar cap between them on each surface) and meshes the skin and web mid-surfaces
   with curved 8-node quads. shell-fem reads that mesh as it is; laminates are given
   by the kernel's layer names, so the two caps can differ:

   ```python
   geo = BladeGeometry(stations, "2D-F-LC-0R", skin.thickness, spar_cap_thickness=cap.thickness,
                       shear_web_thickness=web.thickness, web_positions=(0.18, 0.48), pitch_axis=0.3)
   mesh = quadratic_shell_mesh(shell_mesh(geo, h=0.06, zs=np.linspace(0, 12, 41)), geo)
   blade = BladeBuilder.from_shell_mesh(mesh, geo, exclude=("tip_closure",)).build(
       {"skin_suction_surface": skin, "skin_pressure_surface": skin, "shear_web_0": web,
        "shear_web_1": web, "spar_cap_suction_surface": cap(+theta),
        "spar_cap_pressure_surface": cap(-theta)}, FSDTModel())
   ```

   The caps sit on the skin, inside it: the nodes stay on the skin mid-surface and
   the cap-and-skin stack takes the kernel's offset.

2. **Beam properties.** `beam_section_properties(blade)` clamps the root, closes
   the tip with a rigid end rib (an RBE2 on the translations) and applies unit axial
   force, two bending moments and a torque there. Two distributing links (RBE3) in
   the middle fifth of the span, clear of the root and tip, measure the mean
   section strains and curvatures. Inverting the 4 × 4 compliance gives the
   stiffness matrix about the pitch axis, couplings included:

   ```python
   props = beam_section_properties(blade)
   props.stiffness            # [N, Mx, My, Mz] against [axial strain, flap, edge curvature, twist rate]
   props.EI_x, props.GJ, props.shear_centre, props.tension_centre, props.mass_per_length
   props.bend_twist_coupling  # S14 / sqrt(S11 S44) for flap, and for edge
   ```

   Two tip shear loads then locate the shear centre (the twist each causes, less
   the twist its bending moment causes through the coupling terms).

3. **Segment length.** The clamp at the root and the rib at the tip stop the
   section warping, and the properties are measured where that restraint has died
   out. For off-axis caps it dies out slowly: on a 6 m segment the ±20° caps read
   EI flap 9% and the coupling 23% too high. At 12 m the answers no longer change
   (18 m gives the same to 0.2%).

4. **Thin-walled beam theory.** `_shared/thin_wall.py` computes the same 4 × 4
   stiffness the classical way: each skin and web segment is a laminate wall
   (its A matrix, hoop stress free) at its mid-thickness, the capped skin one wall
   of skin and cap plies, the shear flows in the three cells follow from
   Bredt-Batho compatibility, and the section forces from the wall forces. It is
   exact in the thin-wall limit for a long segment with free warping and symmetric
   walls, and it knows nothing about the shell model.

5. **PreComp.** `data/prepare_precomp_reference.py` runs NREL's PreComp (WISDEM's
   Python port) on the same section: the NACA 0024 profile, the same sectors on
   each surface, the same laminae (in the cap sector the skin's, then the cap's
   inside it) and webs, the library materials' E1, E2, G12, ν12 and density. Its
   output is committed, so the example does not need WISDEM.

## Reading the figure

At θ = 0 (all about the pitch axis, except EI edge about the tension centre):

| | Shell model | Thin-walled beam | PreComp |
|---|---|---|---|
| EA [N] | 1.017e9 | 1.019e9 | 1.018e9 |
| EI flap [N m²] | 1.151e7 | 1.177e7 | 1.150e7 |
| EI edge [N m²] | 2.131e7 | 2.165e7 | 2.153e7 |
| GJ [N m²] | 1.899e6 | 1.891e6 | 1.128e6 |
| Tension centre aft of the pitch axis | 49.8 mm | 50.2 mm | 50.0 mm |

Over the cap-angle sweep:

| θ | EI flap: shell / thin wall / PreComp [N m²] | GJ: shell / thin wall / PreComp [N m²] | Flap-twist coupling: shell / thin wall / PreComp |
|---|---|---|---|
| 0° | 1.151e7 / 1.177e7 / 1.150e7 | 1.899e6 / 1.891e6 / 1.128e6 | 0 / 0 / 0 |
| 10° | 8.69e6 / 8.90e6 / 1.07e7 | 2.05e6 / 2.05e6 / 1.16e6 | −0.242 / −0.252 / −0.129 |
| 20° | 5.17e6 / 5.28e6 / 7.94e6 | 2.20e6 / 2.22e6 / 1.19e6 | −0.305 / −0.319 / −0.137 |
| 30° | 3.32e6 / 3.36e6 / 4.79e6 | 2.23e6 / 2.26e6 / 1.19e6 | −0.273 / −0.286 / −0.125 |

The capped skin is an unsymmetric wall: glass outside, carbon inside. Its B matrix
couples the wall's stretching to its bending, which the shell model carries and
thin-wall theory, with the A matrix alone, does not. That is the stiff limit: the
shell model's flap stiffness is 2.2% below it and its coupling 3–5% below. (Letting
the walls bend freely instead, the other limit, takes thin-wall EI flap 19% lower.)
EA and GJ, which the B matrix hardly touches, agree within 1.1%.

- **Left:** the section with its centres. The tension centre (50 mm aft of the
  pitch axis) sits where the carbon caps put it, the mass centre further aft
  (112 mm), pulled back by the long trailing-edge skin. The section weighs
  20.6 kg/m. The shear centre lands within a millimetre of the pitch axis.
- **Middle:** turning the cap fibres costs axial and flap stiffness fast (EI
  flap falls to 0.45 of its 0° value at 20°) and gains torsional stiffness (GJ
  rises by about 16%).
- **Right:** the bend-twist coupling coefficient S₁₄/√(S₁₁S₄₄). With +θ on one
  cap and −θ on the other, flap bending shears the two caps in opposite
  directions, and the closed section turns that into twist. The coupling peaks at
  about −0.30 near 20° and falls beyond as the caps lose stiffness.
- **PreComp agrees at 0° in EA, EI and the tension centre (within 1%) but not
  in torsion or coupling.** Its GJ is 41% below the other two, and with off-axis
  caps it keeps far more flap stiffness (0.69 of the 0° value at 20°, against
  0.45) and gives less than half the coupling. This matches example 24, where
  PreComp's GJ falls short of the published value outboard, and the published
  comparisons of section tools, which single out PreComp's torsion and coupling
  terms as its weakest outputs. For bend-twist-coupled designs, use the shell
  model (or thin-wall theory) rather than PreComp.

## Things to try

- Set the same angle on both caps (`cap(theta)` on both sides) and read the
  extension-twist term `stiffness[0, 3]`.
- Move the webs (`web_positions`) and watch the shear centre move.
- Shorten the segment to 6 m (`LENGTH = 6.0`, `N_SPAN = 20`) and watch the
  coupled properties drift away from thin-wall theory.
- Build a prismatic segment for each station of a tapered blade and tabulate the
  properties along the span, as input for an aeroelastic code.

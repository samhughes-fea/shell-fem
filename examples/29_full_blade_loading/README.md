# 29 · Full-blade loading

A whole blade as one shell model, clamped at the root and loaded along its span.
The blade is built by implicit-geometry-kernel from public NACA 4-digit sections, so
it holds no private blade data:

- 10 m long, chord 1.0 m at the root to 0.4 m at the tip;
- NACA 0030 at the root to NACA 0015 at the tip, twisted 10° to 0°, pitch axis at 30 % chord;
- a box spar (layout `2D-F-LC-0R`): two 8 mm carbon caps, two 2 mm glass webs at 18 % and
  48 % chord, a 3 mm glass skin and a tip closure.

shell-fem meshes nothing itself. It takes the kernel's own shell mesh at h = 0.2 m, made
curved and second order by the kernel (`kernel_mesh.quadratic_shell_mesh`, kernel
decision 0021): 8-node quads and 6-node triangles whose mid-side nodes lie on the blade
surface, 3046 elements and 52,398 DOFs. `BladeBuilder.from_shell_mesh` turns them into
`quad8_curved` and `tri6` elements, which take the surface's two principal curvatures
from their node positions (`tests/test_kernel_mesh_curvature.py` checks them against the
kernel's k1 and k2). `blade(curved=False)` gives the kernel's linear mesh as flat
`quad4` facets instead. Each cap and the skin it is bonded to form one
laminate on the skin mid-surface, offset by the kernel's eccentricity.

![Aero load per unit span; flapwise and edgewise deflection and twist along the span for each case; flapwise bending moment along the span from the shell cuts and from the applied loads; and the first buckling mode of the ULS combination on the suction side](figures/full_blade_loading.png)

## Load cases

| Case | Load | How it is applied |
|---|---|---|
| aero | flapwise force 2500 sin(πs/2)(1 − 0.6 s⁴) N/m (s = z/L), edgewise drag of −0.1 × flap, nose-down pitching moment −0.05 × chord × flap | `add_sectional_force`, `add_sectional_torque` |
| gravity | blade horizontal, g = 9.81 m/s² edgewise (−x) | `LoadCase.add_body_load` |
| rotation | Ω = 2 rad/s about the rotor axis (y), 1 m inboard of the root | `LoadCase.add_centrifugal` |
| ULS | 1.35 aero + 1.1 gravity + 1.0 rotation | `LoadCombination` |

The aero distributions are illustrative, not the output of a rotor code. The script
builds them as `spanwise(z, values)` tables, which interpolate linearly and hold the end
values beyond the table.

```python
from shell_fem.pre_processing.load_library.blade_loads import add_sectional_force, add_sectional_torque, spanwise
from shell_fem.simulation_runner.blade import BladeStaticRunner

aero = add_sectional_torque(add_sectional_force(LoadCase("aero"), blade, force), blade, torque)
results = BladeStaticRunner(blade, [aero, gravity, rotation], [uls],
                            buckling_modes=1, buckling_cases=["ULS"]).execute().get_results()
results["ULS"].root_load, results["ULS"].tip_translation, results["ULS"].buckling.critical_load_factor
```

## How sectional loads reach the shell

A beam code gives loads per unit span at a reference axis. A shell has no axis, so
`blade_loads` spreads each one over the skin of a span bay, the strip between two
consecutive `BladeMesh.span_positions`:

- **Force per unit span f(z)** acts at an application point a of the section, the pitch
  axis (x = y = 0) by default or any `point=(x, y)` or function of z. On the bay's skin it
  becomes a uniform traction f/P, where P is the bay's skin perimeter (skin area / bay
  length), plus a traction with no net force that carries the moment (a − c) × f of
  moving the force from the skin centroid c to a: the traction below for the torque about z and
  an axial traction linear over the section for the bending moments of an axial force.
  The bay's resultant is then f times the bay length, acting at a.
- **Moment per unit span m(z)** about z becomes a traction
  m/J · ẑ × (x − c) about the bay's skin centroid c, with J = ∮ r² ds over
  the skin. It adds no net force and a moment of exactly m per unit length. It is not a
  shear flow along the wall: it stands at right angles to the line from c, so part of it pushes on the skin
  and distorts the section.

In this blade the skin centroid lies about 0.17 m aft of the pitch axis at the root
(near 47 % chord). Before the application point was added, the force acted there, and
its offset torque was about three times the nose-down pitching moment and of the other
sign, so the aero twist came out positive (+0.34° at the tip). With the force on the
pitch axis, the root torque is the integral of the pitching moment alone (0.42 kN m)
and the blade twists nose-down. `point=None` keeps the old placement at the skin
centroid.

Gravity and rotation act on every element through its areal density ρ_A, from the
laminate. The centrifugal load ρ_A Ω² r⊥ uses each integration point's distance from
the rotation axis.

## Results

| Case | Root Mx (kN m) | Root My (kN m) | Root Fz (kN) | Tip flap v (mm) | Tip edge u (mm) | Tip twist (°) | Equilibrium residual |
|---|---|---|---|---|---|---|---|
| aero | 76.81 | 7.68 | 0.00 | 251.4 | 11.7 | −0.268 | 6.6e-10 |
| gravity | 0.00 | 5.95 | 0.00 | −1.8 | −10.6 | 0.001 | 3.5e-10 |
| rotation | 0.02 | 0.05 | −3.00 | 0.0 | 0.0 | −0.001 | 2.4e-12 |
| ULS | 103.71 | 16.96 | −3.00 | 337.3 | 4.1 | −0.361 | 6.6e-10 |

Root loads are the reactions of the clamped root nodes, as a resultant about the pitch
axis at the root. The residual is the largest component of (applied load + root
reaction) over the largest applied component: every case is in equilibrium to round-off.
ULS is solved as one combined load case (`LoadCase.combine`); being linear, its root
loads equal 1.35, 1.1 and 1.0 times those of the three cases.

Deflection and twist are those of a rigid section fitted to the nodes at each span
position. The aero twist grows nose-down along the span and levels off over the last
half metre, where the tip closure keeps the section from warping. The small nose-up
twist near the root is most likely local to the clamp, which stops the root section
warping; this is not checked.

Between the clamp and the tip closure the twist includes distortion of the section by the sectional torque, which pushes on the skin
as well as along it. Under the pitching moment alone the spar box turns by 0.040° at 3 m, 0.092° at 5 m and 0.165° at the tip,
where beam theory with this blade's own torsional stiffness gives 0.017°, 0.044° and 0.161°. So the tip twist is within 3% of the
beam's for that moment, and the twist inboard is about twice it ([bug log PR-004](../../docs/d/D6_bug_log.md#pr-004)).

The ULS combination buckles at a load factor of 1.58. The mode sits in the suction-side
skin and spar cap over the first 2 m, where the flapwise bending compression is
largest and the panels between cap, webs and leading edge are widest. Example 30 puts the
blade on refined ladders of both meshes. This curved mesh is within 0.5 % of the
extrapolated buckling factor of its ladder (1.576). The earlier flat Quad4 mesh at h = 0.1 m (7534 elements,
43,188 DOFs) gave 1.76, about 12 % high: flat facets are too stiff for the panel mode
until they are much finer. The flat mesh also gave 1–2 % more tip deflection (342.7 mm
at ULS).

## Section loads along the span

The runner also cuts the blade at every span position (`BladeCaseResult.section_loads`).
At each cut it takes two resultants about the pitch axis:

- **internal**: from the shell itself. At the cut nodes, the internal forces K_e u_e of
  the outboard elements, less their own distributed loads, are what the inboard part
  supplies. This is the load the section carries, from the element stresses.
- **applied**: every load on the outboard part, integrated from the tip in. This is what a
  beam code gets from V(z) = ∫_z^L f dζ and M(z) = ∫_z^L (ζ − z) × f dζ.

Each cut is a free body, so the two balance. In every case here the largest residual
over all the cuts is below 1e-9 of the largest section load; the bending-moment panel
plots both. At the root cut, internal equals the root reaction.

```python
cut = results["ULS"].section_loads
cut.stations, cut.internal[:, 3]   # flapwise bending moment Mx at every span position
cut.relative_residual              # ~4e-10
```

## Is the loading right?

`shell_fem.verification.blade_benchmarks` puts the same loads on a thin aluminium tube
(R = 0.5 m, t = 10 mm, L = 10 m) built as a `BladeMesh`, and compares its tip with beam
theory:

| Check | Beam theory | Quad4 | Quad8 (curved) | Tri6 |
|---|---|---|---|---|
| uniform force per span | fL⁴/8EI + fL²/(2κGA), κ = 0.5 | 1.028 | 0.9993 | 0.9975 |
| uniform torque per span | mL²/2GJ | 1.046 | 1.0000 | 0.9989 |
| rotation about an axis through the root | ρ_A P Ω² L³/(3EA) | 0.997 | 0.9981 | 0.9976 |

The section cuts of the tube match the beam integrals at every span position to 1e-6:
shear f(L − z), bending moment f(L − z)²/2, torque m(L − z) and axial force
ρ_A P Ω²(L² − z²)/2 (`tests/test_blade_loads.py`).

```python
from shell_fem.verification.blade_benchmarks import tube_bending
tube_bending("quad8_curved").ratio     # 0.9993
```

## Limits

- Tractions and centrifugal loads act on shells only; a traction listed on a solid raises,
  and a centrifugal load on a solid raises `NotImplementedError`.
- Sectional loads are spread over the skin only. The webs and ribs take them through the
  structure, not directly.
- The analysis is linear: no stress stiffening from rotation and no follower pressure.
  The buckling factor is a linear eigenvalue, with no imperfection or knock-down.

Run with `python examples/29_full_blade_loading/full_blade_loading.py` (about two
minutes; needs implicit-geometry-kernel v0.9.6 or later for the curved mesh).

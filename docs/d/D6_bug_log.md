# D6 · Bug log

**Audience: internal.** The curated record of defects, by area, under the shared
[bug log rules](https://github.com/samhughes-fea/repository-guidelines/blob/main/standards/documentation.md#bug-and-feature-logs):
an entry is written when the defect is found, completed when it is fixed, and never
deleted. GitHub issues stays the live tracker.

| ID | Area | Summary | Status | Issue |
|---|---|---|---|---|
| [PR-001](#pr-001) | pre-processing | Kernel-mesh `build()` picks the laminate at the element centroid, not at the station the kernel's thickness and offset come from | Fixed (#206) | [#46](https://github.com/samhughes-fea/shell-fem/issues/46) |
| [PR-002](#pr-002) | pre-processing | A drape-field test fails when two element centroids tie between drape table points | Fixed (#206) | [#47](https://github.com/samhughes-fea/shell-fem/issues/47) |
| [PR-003](#pr-003) | pre-processing | `SectionAddedMass` loses added mass when neighbouring normals point to opposite sides of the chord | Fixed (#247) | [#246](https://github.com/samhughes-fea/shell-fem/issues/246) |
| [PR-004](#pr-004) | pre-processing | `add_sectional_torque` is described as a shear flow along the wall, but part of it pushes on the wall and distorts the section | Fixed (#268): description only, the load is unchanged | [#266](https://github.com/samhughes-fea/shell-fem/issues/266) |
| [PR-005](#pr-005) | pre-processing | `add_sectional_force` and `add_sectional_torque` apply too little on a blade without `span_positions` whose elements cross node stations | Fixed (#284) | [#282](https://github.com/samhughes-fea/shell-fem/issues/282) |
| [PR-006](#pr-006) | pre-processing | Gravity acts at the mid-plane of the wall, not at its mass centre, where the plies differ in density | Fixed (#PRC) | [#283](https://github.com/samhughes-fea/shell-fem/issues/283) |
| [SO-001](#so-001) | solvers | `tri3_mitc3p` reads 1 to 6% below the published MITC3+ on the pinched cylinder at R/t = 100 | Not a defect (#170) | [#149](https://github.com/samhughes-fea/shell-fem/issues/149) |
| [SO-002](#so-002) | solvers | A uniformly heated tube on the curved shell elements changes shape where its curvature varies round the section | Fixed (#171) | [#155](https://github.com/samhughes-fea/shell-fem/issues/155) |
| [SO-003](#so-003) | solvers | CalculiX decks bend too stiffly where neighbouring elements differ in thickness or offset | Fixed (#193) | [#192](https://github.com/samhughes-fea/shell-fem/issues/192) |
| [SO-004](#so-004) | solvers | Curved shell elements give wrong natural frequencies when the laminate is offset | Fixed (#195) | [#194](https://github.com/samhughes-fea/shell-fem/issues/194) |
| [SO-005](#so-005) | solvers | Reference case R6 leaves the glass wall out under the tape | Fixed (#199) | [#198](https://github.com/samhughes-fea/shell-fem/issues/198) |
| [SO-006](#so-006) | solvers | Laminates offset from the nodes make closed sections too soft in torsion, at corners and on smooth skins of straight-edged elements, and refining makes it worse | Open: known limit, put the nodes at z0 = B66/A66 of each wall (the mid-plane if it is balanced) | [#248](https://github.com/samhughes-fea/shell-fem/issues/248) |
| [SO-007](#so-007) | solvers | The singularity test solves models that can still move as a rigid body or a mechanism, and can refuse a sound mesh with very short elements | Fixed (#254) | [#252](https://github.com/samhughes-fea/shell-fem/issues/252) |
| [SO-008](#so-008) | solvers | The grid convergence index gives a wrong observed order, or raises, when the coarse refinement ratio is above about the square of the fine one | Fixed (#271) | [#256](https://github.com/samhughes-fea/shell-fem/issues/256) |
| [SO-009](#so-009) | solvers | A web that lands on foam is joined too stiffly in torsion, and neither the mesh nor the drilling factor shows it | Open: known limit of joining shells at shared nodes | [#267](https://github.com/samhughes-fea/shell-fem/issues/267) |
| [SO-010](#so-010) | solvers | The default FSDT shear factor of 5/6 makes foam-cored sandwich walls too stiff in shear, so they bend too little and buckle too late | Open: warned of (#270); the default is unchanged, use `FSDTModel("equilibrium")` | [#269](https://github.com/samhughes-fea/shell-fem/issues/269) |
| [SO-011](#so-011) | solvers | Linear buckling takes pressure as a dead load, so closed sections under fluid pressure buckle in a twist that is not real, or too late | Open: option `pressure="follower"` added (#273); the default stays dead | [#272](https://github.com/samhughes-fea/shell-fem/issues/272) |
| [SO-012](#so-012) | solvers | Follower pressure raises an error on a mesh that mixes quads and triangles | Fixed (#273) | [#274](https://github.com/samhughes-fea/shell-fem/issues/274) |
| [SO-013](#so-013) | solvers | CalculiX and Nastran decks put a temperature or moisture change given for some elements on the whole mesh | Fixed (#281) | [#279](https://github.com/samhughes-fea/shell-fem/issues/279) |
| [SO-014](#so-014) | solvers | CalculiX decks drop the rotations of reference nodes and the ties to rotations of shell nodes, and long link equations stop ccx | Fixed (#281) | [#279](https://github.com/samhughes-fea/shell-fem/issues/279) |
| [SO-015](#so-015) | solvers | ccx solves a centrifugal load with a negative factor as no load | Fixed (#281) | [#279](https://github.com/samhughes-fea/shell-fem/issues/279) |
| [SO-016](#so-016) | solvers | ccx stops on a spring with a whole-number stiffness | Fixed (#281) | [#279](https://github.com/samhughes-fea/shell-fem/issues/279) |
| [SO-017](#so-017) | solvers | CalculiX does not carry a moment about the wall normal of a shell | Open: known limit of CalculiX, warned of (#281) | [#280](https://github.com/samhughes-fea/shell-fem/issues/280) |
| [PK-001](#pk-001) | packaging | `apply_operating_temperature` is imported from the constitutive model instead of owned here | Fixed (#81) | [#57](https://github.com/samhughes-fea/shell-fem/issues/57) |
| [PK-002](#pk-002) | packaging | Tests fail on Windows: text files are read and written without an encoding, so the locale code page (cp1252) is used | Fixed (#97) | [#96](https://github.com/samhughes-fea/shell-fem/issues/96) |
| [EX-001](#ex-001) | examples | Example 35's mesh ladder refines the shear webs 2, 3 and 4 elements deep, not at the ladder's ratio, so the collapse convergence check (roadmap D9) misreads | Fixed (#107) | [#100](https://github.com/samhughes-fea/shell-fem/issues/100) |
| [EX-002](#ex-002) | examples | Example 36 puts CalculiX's 2.3% lower blade twist down to the open tip; it is the cap offset at CalculiX's knots | Fixed (#103) | [#101](https://github.com/samhughes-fea/shell-fem/issues/101) |
| [EX-003](#ex-003) | examples | Example 27 stops with a `KeyError` in its locking figure, which loops over problems it has no title or axes for | Fixed (#189) | [#188](https://github.com/samhughes-fea/shell-fem/issues/188) |
| [EX-004](#ex-004) | examples | Example 24 thins the outboard profiles' blunt trailing edge and puts the resulting edgewise gap to PreComp on the kernel | Fixed | [#204](https://github.com/samhughes-fea/shell-fem/issues/204) |

Areas: `PR` pre-processing, `SO` solvers, `PO` post-processing, `EX` examples, `PK`
packaging.

## Pre-processing (PR)

### PR-001

**Symptom:** beside a ply drop, an element of a kernel-mesh blade gets the laminate of one
station and the thickness and offset of another.

**Evidence:** a cap that steps from 8 to 4 mm at z = 2 m, between mesh stations at 1.6 and
2.4 m: the bay's elements are 8 mm thick in the mesh and their laminate was asked for at
z = 2 m, where the cap is 4 mm. 6 of the 42 cap elements were wrong. A thickness more than
1% out raised a `ValueError`; a step in angle or material went through without a word.

**Cause:** `build` and `build_layered` evaluated laminates at the element centroid, which
is mid-bay. The kernel takes an element's layers, thickness and eccentricity from one
station, its `owner_z` (the bay's root).

**Status:** Fixed (#206). Laminates are asked for at `ShellMesh.owner_z`, on the linear and
the second-order mesh.
`tests/test_blade_from_kernel_mesh.py::test_a_ply_drop_between_stations_takes_one_stations_stack`
failed before the fix. No example or verification case gives a laminate as a function of z,
so no stored result moves.

### PR-002

**Symptom:** `test_drape_fields_change_the_fibre_angle` fails on some machines.

**Cause:** two element centroids were equally far from both `TabulatedDrape` points, so
rounding chose the nearest one. The drape lookup itself is right.

**Status:** Fixed (#206). The table's second point moves from (0.1, 0.1) to (0.1, 0), which
leaves no centroid half-way.

### PR-003

**Symptom:** natural frequencies in water read too high, with no warning, when the normals given
to `SectionAddedMass` change side between neighbouring points.

**Affected versions:** `main` from da6068b (#243), and the edgewise term from #245. No release has it.

**Effect on results:** with every second normal negated on the box of Example 46 (48 points, bem's
matrices), flap reads 10.39 Hz instead of 6.69 and edge 20.16 Hz instead of 14.99. No stored result
is affected: Example 49 gives one normal for all its points.

**Reproduce:** build `SectionAddedMass` on that box with one normal per point, negate every second one and call
`vibration_modes`.

**Cause:** a section's heave and edgewise motions take their sign from its normal. With opposite signs at
neighbouring points the terms between them cancel. Twist does not depend on the sign.

**Status:** Fixed (#247). Neighbouring normals more than 90 degrees apart are refused, with the
two points named (`tests/test_added_mass.py`).

### PR-004

**Symptom:** the description of `add_sectional_torque` calls the load a shear flow round the skin. The blade twists more under it
than beam theory gives, inside the loaded stretch.

**Affected versions:** the text of all versions up to 0.3.0. The load itself is as intended and does not change.

**Cause:** the traction is m/J e_z × r, with r from the skin centroid. It follows the wall only on a circle. The part of the torque that
acts normal to the wall is 21% on a 2 to 1 ellipse, 60% on a 4 to 1 ellipse and 52% on a 4 to 1 box; on the skin of Example 29's blade it is
59% at the root, 72% at mid-span and 81% at the tip. The total torque is right, with no net force. The normal part bends the walls and distorts the section wherever the load
acts. `add_sectional_force` uses the same traction to move its force to the application point.

**Effect on results:**

- *Example 29's blade, pitching moment alone:* the spar box turns by 0.040°, 0.092°, 0.188° and 0.165° at 3, 5, 9 and 10 m. Its twist rate under
  a couple at the tip, integrated over the same moment, gives 0.017°, 0.044°, 0.148° and 0.161°. The tip closure takes the distortion out,
  so the tip is within 3%, and the twist inboard is about twice the beam's.
  A rigid fit to the whole section, as `tip_twist` and the example's figure use, reads more: 0.067° and 0.127° at 3 and 5 m, about three times the beam's or more.
  Reading at the web feet reduces the effect but does not remove it. The stored aero and ULS twist of
  Examples 29 to 32, 34 to 36 and 48, which share this blade and load, contains it between the clamp and the tip, and most likely at the tip where that is open (34 and 36). Those examples compare models under one load, so their comparisons stand. No stored number is wrong for the load
  as applied.
- *An elliptical tube without ribs* twists 53% more than under the wall's own shear flow ([V12](../v/V12_section_reference_cases.md)). Cases R2 and R3
  therefore use `add_bredt_torque`, and R6 and the tube of Example 30 are circular: none is affected. Nor are the torsion cases of SO-006, which do not use this load.

**Reproduce:** `tests/test_section_reference_cases.py::test_part_of_the_sectional_torque_pushes_on_an_elliptical_wall`. The blade's figures were a
one-off run on Example 29's mesh at h = 0.2 m.

**Status:** Fixed (#268): the docstrings, U3 and Example 29 say how the load is applied. The load is not changed.

### PR-005

**Symptom:** the sectional loads add up to less than was asked for when the blade has no `span_positions` and its mesh is second-order or unstructured.

**Evidence:** on a tube of 12 by 6 `quad8_curved` elements both loads come to 58% of what was asked. With `span_positions` they are exact.

**Affected versions:** 0.3.0 and `main` before #284.

**Effect on results:** hand-made blades only. Blades on the kernel's mesh and the tubes of the verification cases have span positions, and
linear structured meshes are right without, so no stored result is affected.

**Root cause:** the bays then ended at every node station. Mid-side nodes put some of those inside elements, and a bay got the area of its whole elements over a part of their length.

**Fix:** bays end only at stations that no element crosses. Node positions of one station may differ by a millionth of the element's length.

**Limit:** an unstructured mesh may have no such station between root and tip. The blade is then one bay, which is right only for a section that does not
change along it. On a tube tapering by 80%, with its rows of elements waved along the span and a load falling to zero at the tip, the force comes to 1.22 and the torque to 1.50 times what was asked
(0.79 and 0.80 before the fix, on `quad4`). Such a mesh now gives a warning; it needs element edges at stations of constant z.

**Verification:** `test_sectional_loads_are_whole_without_span_positions` and
`test_bays_tolerate_rounded_node_positions_and_warn_where_elements_overlap` in `tests/test_blade_loads.py`.

**Status:** Fixed (#284).

### PR-006

**Symptom:** a wall whose plies differ in density does not bend under gravity along it as it should.

**Evidence:** a 1 m cantilever of two 5 mm plies, 2700 and 27000 kg/m³, with 1000 g along its length. The tip bends out by 170.27 mm in CalculiX 2.21
and by nothing in the native solver. With the moment taken from the first moment of the density, the native solver gives 170.27 mm as well.

**Affected versions:** 0.1.0 to 0.3.0 and `main` before #PRC.

**Effect on results:** the moment per area is wrong by the areal density times the distance from the mid-plane to the mass centre, times the acceleration along
the wall. That is 0.13 mm at most on Example 29's blade, where correcting it moves the tip deflection under gravity by less than 1e-7 of itself.
Walls of one density are right, offset or not.

**Root cause:** `body_load_vector` used the laminate offset as the height of the mass centre. The mass matrix integrates the density ply by ply and was right.

**Fix:** the moment comes from the first moment of the density, as in the mass matrix. Test: `test_gravity_acts_at_the_mass_centre_of_the_wall`.

**Similar code:** the centrifugal load acts at the reference surface and leaves out the moment of an offset altogether, as its docstring and
[R12](../r/R12_free_vibration.md) say (0.3.0 and `main`). A flat strip with its laminate 30 mm off its nodes, 1 m long, 10 mm thick and spinning in its plane, bends out by 11.6 mm
where CalculiX gives nothing. On Example 29's closed blade putting it in moves the small twist under rotation by 0.2% and the ULS twist by under 0.001%.

**Status:** Fixed (#PRC); the centrifugal load is unchanged.

## Solvers (SO)

### SO-001

**Symptom:** on the pinched cylinder at R/t = 100, regular meshes of N = 4, 8, 16, 32
and 64, `tri3_mitc3p` reads 0.361, 0.705, 0.892, 0.971 and 0.999 of the reference where
{cite:t}`ko2017benchmarks` print 0.407, 0.768, 0.931, 0.985 and 1.002 for MITC3+.

**Evidence:** the same element is within 0.6% of the published values on the
Scordelis-Lo roof from N = 8, equals OpenSG's MITC3+ on a flat triangle to round-off
and converges to the same limit on the cylinder. Flipping the mesh diagonals does not
close the gap (0.346, 0.703, 0.898, 0.975), nor does the drilling factor between 1e-5
and 1e-1 ([V11](../v/V11_curvature_matrix.md#thin-shell-convergence)).

**Diagnosis:** the element is the published MITC3+; the published cylinder column is
not reached by it. A second MITC3+ was written from the papers alone
(`shell_fem.verification.mitc3_plus_continuum`): the 3D continuum shell of
{cite:t}`lee2014` with five unknowns per node, the corner rotations on
f_i = h_i - f4/3, two Gauss points through the thickness and no shear correction factor.

- Its 17 × 17 single-element eigenvalues equal those {cite:t}`lee2015modal` print
  (Table 2) to their five digits, and so do those of `tri3_mitc3p` taken to the same
  basis (`uncondensed_stiffness_matrix`). The two condensed matrices are equal to
  1e-6 on a flat triangle.
- It reproduces the plate columns of {cite:t}`ko2017benchmarks` (Tables 2 and 4, t/L
  = 1/100) within 0.3% at N = 4, 8 and 16 when the cell diagonals alternate row by row
  (clamped 0.9315, 0.9804, 0.9944 against 0.9321, 0.9817, 0.9947; simply supported
  0.9698, 0.9936, 0.9998 against 0.9690, 0.9963, 1.002); a uniform split misses by up
  to 5%.
- On the pinched cylinder it agrees with `tri3_mitc3p` (0.364 and 0.705 at N = 4 and
  8 against 0.361 and 0.705) and no split of the cells reaches the published 0.407 at
  N = 4: uniform 0.364, flipped 0.349, alternating rows or columns 0.342 to 0.379,
  alternating in both directions 0.377, four quadrants 0.346 or 0.372. Neither do
  averaged or element normals in place of the exact ones (0.345 to 0.360), the five
  unknowns per node, the shear correction factor or the corner functions. On the distorted mesh of their Fig. 9(c)
  it reads 0.353, 0.687, 0.887 and 0.971 against their 0.409, 0.724, 0.899 and 0.973.
- Against MITC3+ values from the same group on other problems ({cite:t}`jun2018`,
  Tables 6 and 7, two mesh patterns each) it is within about 1%: the two uniform splits
  read 1.039 and 1.012 on the pinched hemisphere at 4 × 4 against their 1.028 and
  1.000, and 0.724 and 0.666 on the Scordelis-Lo roof against their 0.731 and 0.668
  (one-off runs on the same element code, not kept in the tests).

So `tri3_mitc3p` is a faithful MITC3+ and the cylinder column of the 2017 paper was
computed on a mesh, or in a form, that the paper does not describe. No change to the
element.

**Status:** Not a defect (#170). `tests/test_mitc3_plus_published.py` holds the
eigenvalues, the plate tables, the agreement of the two codes and the cylinder gap;
`tests/test_thin_shell_convergence.py` still holds the gap inside 7%.

### SO-002

**Symptom:** a uniformly heated closed tube on the curved shell elements (`quad8_curved`,
the kernel's second-order mesh) changes shape as well as size where its curvature varies
round the section. The straight elliptical aluminium tube of the section reference cases
(chord 0.4, 2 to 1, wall 8 mm, 2 m, clamped root), heated by 50 K, grows at mid-span by
0.88 alpha dT along its long axis and 1.49 alpha dT along its short axis, where an
unrestrained isotropic body grows by alpha dT in every direction with no stress away from
the clamp.

**Evidence:** found while building reference case R4. The same tube on the kernel's flat
Quad4 facets grows by 1.004 and 0.987 alpha dT, and flat `quad8` is right too. A circular
tube on the curved elements is right (0.9997). The error does not move with the mesh (32 or
64 elements round) and is constant along the span; the tip extension (1.005 alpha dT L) and
the twist of a wall with a free shear strain are right on both meshes. Integrating the
thermal load on the membrane rule does not change it.

**Cause:** the curved elements' bending and transverse shear strains took the whole
displacement gradient u,b into their director terms (d,a . u,b and d . u,a, R3 §3.1). A
uniform stretch eps of a curved surface then bends it by b eps (b the curvature): the
bending strain was Koiter's change of curvature, not zero for a dilation, and the
assumed-director elements (Quad4, MITC4+, MITC3+) also sheared it through the director's
tangent part. On a circle the spurious moment is uniform and only shifts the radius; on an
ellipse it varies and bends the section. Checked element by element: the nodal field
u = eps x gave bending strains of order eps b and K u - F of order F on every curved element.

**Fix:** the director terms now see w,b = u,b - eps_cb e_c, the gradient without its
membrane stretch, which makes the bending strain the modified one of Koiter and of
Budiansky and Sanders, zero for rigid motions and uniform dilations. The hygrothermal load
of the selective elements (curved Quad8, Tri6) is split between the two rules as their
stiffness is, so K u_free = F holds element by element. A free heated elliptical tube now
grows by exactly alpha dT x on curved Quad8, Quad4, MITC4+ and MITC3+ (round-off);
MITC9 and Tri6 converge to it with the mesh (their assumed membrane cannot hold a constant
strain on a curved element exactly). The clamped tube of the symptom reads 1.02 and 1.01
alpha dT at mid-span on 32 × 10 curved Quad8, as flat Quad8 does (1.006, 1.018): what
remains is the clamp's hold on the section shape, which reaches most of the span on this
tube. Mechanical results move by order (t/R)^2: under 0.03% on the curvature matrix's
problems, and the pressurised tube of V12 moves onto pR^2/(Et) (1.002 to 1.000) because
the old measure put a small bending moment in it.

**Status:** Fixed (#171). Tests: `test_a_uniform_dilation_does_not_bend_or_shear_a_curved_element`,
`test_a_free_heated_elliptical_tube_grows_without_changing_shape`. R4 can move back to the
curved kernel mesh.

### SO-003

**Symptom:** a blade whose layup changes from element to element bends too stiffly in
CalculiX when its deck comes from `CalculiXDeckWriter`.

**Evidence:** a 20 mm plate, 1 m by 0.5 m, of one material with
$\nu_{12} = \nu_{13} = \nu_{23} = 0.48$, bent into a cylinder by a tip force (ccx 2.21).
Plate theory gives 3.879 mm. Elements of one thickness give 3.703 mm, and elements
alternating in thickness by 0.01% give 1.852 mm.

**Cause:** CalculiX expands shells into bricks and ties a node where neighbouring elements
differ in thickness, offset or normal into a rigid knot. The wall there cannot change
thickness, and with nonzero $\nu_{13}$ and $\nu_{23}$ that constraint stiffens it.

**Status:** Fixed (#193). The writer sets $\nu_{13} = \nu_{23} = 0$, which shell theory
never uses: both plates give 3.878 mm.
`test_calculix_bends_a_plate_whose_thickness_steps_as_plate_theory` fails without it. The
same change fixes two stops met on such models: "increase nk_" where sections differ in
layer count, and an `AttributeError` for a material without strength data.

### SO-004

**Symptom:** on the curved shell elements the natural frequencies of a plate with an
offset laminate change when the plate is turned in space.

**Evidence:** a clamped 1 m by 0.3 m aluminium plate, 10 mm thick and offset 50 mm. Its
first four frequencies are 8.374, 52.33, 56.72 and 147.09 Hz on `quad8` in any attitude,
and on `quad8_curved` in the xy plane; turned into the xz plane `quad8_curved` gave 8.203,
44.11, 50.96 and 110.89 Hz.

**Cause:** curved elements carry global DOFs, but the mass took them as the wall's own and
put the through-thickness motion along global z. The rotary inertia was on the wrong axes
for the same reason, which is too small to see on a thin centred wall (the
[V9](../v/V9_vibration.md) cylinder). The strip-heave added mass had the same fault: it
acted along global z instead of along the normal.

**Status:** Fixed (#195). The mass is built from the displacement field of the strain
operators, u + z θ × d, in the frame of each integration point ([R12](../r/R12_free_vibration.md)).
`test_frequencies_of_an_offset_curved_element_do_not_depend_on_its_attitude`,
`test_an_offset_tube_has_the_rotary_inertia_of_its_wall` and
`test_added_mass_acts_along_the_normal_of_a_curved_element` fail without it. Example 38's
frequencies on the curved elements move by at most 0.04%.

### SO-005

**Symptom:** the taped tubes of reference case R6 (Example 45, V12) are 7% too soft: their
taped elements carry the 2 mm carbon tape alone, not the 4 mm glass wall with the tape on it.

**Evidence:** the laminates of the 216 taped elements at h = 0.2 m have one layer, `tape`.
The stored taped cylinder was softer in torsion than the bare one. Found by comparing with
anisotropic-section-model, whose stations of the documented tube were 7% stiffer and with
the tape alone within 1.2%.

**Cause:** an element under a kernel `LayerExtent` reports the layers of the extents that
cover it, not its host's wall, and the case passed only the tape.

**Status:** Fixed (#199). The wall is an extent too, below the tape.
`test_a_taped_element_carries_the_wall_and_the_tape` fails without it. Example 45's numbers
and figure are regenerated: the cone extends 284.1 µm (301.9 before) and its coupled twist is
57.0 µrad (151.1 before).

### SO-006

**Symptom:** a closed section whose nodes are off the plane of its walls' shear flow is too soft in torsion: nodes on
the outer face with the laminates offset inward, or nodes on the mid-plane of a wall with unequal skins. Refining the mesh makes it softer, so a mesh study settles on the wrong answer.

**Affected versions:** all, up to 0.3.0 and `main`. It comes from the shell model, not from a coding
error, so every shell element has it at a corner.

**Effect on results:** GJ of a three-cell box, 2.0 by 0.5 m, webs at ±0.35 m, with 3 mm skins on a foam core,
against the solid section (Saint-Venant warping, converged to 0.02%):

| Core | Outer face, FSDT, h = 12.5 mm | Same, `FSDTModel("equilibrium")` | Outer face, Kirchhoff-Love | Mid-plane, FSDT |
|---|---|---|---|---|
| 10 mm | −2.9% | −10.4% | −1.5% | −0.2% |
| 20 mm | −4.4% | −12.3% | −2.3% | −0.3% |
| 40 mm | −6.9% | −14.6% | −4.1% | −0.5% |

With the 40 mm core and FSDT the error is −4.9% at h = 0.5 m and −6.0% at 0.1 m. Walls without a core have it
too: a glass box of 2.0 by 0.5 m, 20 mm thick, loses 3.5% against its mid-plane mesh. The same overlap makes the
wall area too large, by 3.8% in mass and axial stiffness for the 40 mm core.

*Smooth skins of straight-edged elements.* Every fold between two flat elements is a small corner. An ellipse
of 2.0 by 0.5 m with the same skins and nodes equally spaced on the outer face, against its solid section:

| Elements round | 32 | 64 | 128 |
|---|---|---|---|
| 20 mm core, flat Quad4, factor 5/6 | −7.0% | −9.1% | −12.3% |
| 20 mm core, flat Quad4, `"equilibrium"` | −16.5% | −16.3% | −16.3% |
| 40 mm core, flat Quad4, factor 5/6 | −12.7% | −15.5% | −17.6% |
| 40 mm core, flat Quad4, `"equilibrium"` | −20.5% | −19.9% | −19.7% |
| 20 mm core, 8-node with straight edges, factor 5/6 | −9.8% | −14.6% | −20.3% |
| 20 mm core, 8-node with straight edges, `"equilibrium"` | −24.4% | −25.0% | −25.3% |
| 40 mm core, 8-node with straight edges, factor 5/6 | −17.6% | −23.3% | −26.7% |
| 40 mm core, 8-node with straight edges, `"equilibrium"` | −28.6% | −28.6% | −28.7% |
| 40 mm core, DKQ (Kirchhoff-Love) | −5.4% | −4.1% | −3.8% |
| 40 mm core, curved Quad8 with mid-side nodes on the curve, either factor | −4.6 to −10.6% | −3.5 to −7.2% | −1.9 to −2.5% |
| 40 mm core, `quad4_curved` with shared `directors=`, either factor | −1.7 to −2.0% | −0.9% | −0.7% |
| 40 mm core, flat Quad4 on the mid-plane, either factor | −1.8 to −2.1% | −0.7 to −0.8% | −0.5% |

- The factor 5/6 hides part of the loss on a sandwich: it makes the core's shear far too stiff, and a coarse mesh hides more.
- 8-node elements with straight edges (`quad8`, or `quad8_curved` with its mid-side nodes on the chord) lose more than Quad4 with as many elements round.
- On folds the drilling factor matters. On flat Quad4 the 20 mm core with `"equilibrium"` and 64 elements loses 48% at a factor of 1e-6, 28% at 1e-4,
  16% at the default 1e-3 and 8% at 1e-2. On the box it changes under 0.1 points between 1e-6 and 1e-2. No value is right for both.
- Curved Quad8 depends on how well neighbours agree on the normal at their shared node: 0.2% on the 20 mm core with nodes
  equally spaced in the ellipse's parameter, 1 to 8% with nodes equally spaced along its length.

*Spar caps.* A spar cap stacked inside a skin whose nodes are on the skin's mid-surface has a milder form. On box
sections of the proportions of Example 29's blade (3 mm skin, 8 mm cap) GJ is 1.2% low at the root, 1.9% at mid-span and
3.9% at the tip under FSDT, and 0.7%, 1.3% and 2.9% under Kirchhoff-Love. The twist of that blade in Examples 29 to 32, 34
to 36 and 48 is therefore likely 1 to 4% high; the blade itself has no solid reference. Examples 20, 21, 23, 24 and 25
also offset their walls. The most exposed are the flat Quad4 models of Examples 24 and 25, with offset sandwich panels
on curved skins (their stored data is not in this repository), and Example 30's Quad4 ladder, whose tip twist ends 2.5% above curved
Quad8's. Reference cases R1 to R5 and R8 do not twist an offset wall; R6 has a 1 mm offset under its
tape on a smooth tube, which was not measured.

*A stiffer drilling term does not cure offset caps.* Two boxes with their skin nodes at mid-skin and the caps stacked inside
between the webs, on flat Quad4 with FSDT (factor 5/6), against the solid section:

| Box | Element size | Drilling factor 1e-3 | Drilling factor 0.1 |
|---|---|---|---|
| 0.7 by 0.15 m, webs at ±0.105 m, 3 mm skin, 8 mm cap, 2 mm webs | 50 mm | −1.4% | −1.1% |
| | 4 mm | −1.9% | −1.9% |
| 2.0 by 0.6 m, webs at ±0.35 m, 3 mm skin, 30 mm cap, 5 mm webs | 50 mm | −3.2% | −3.0% |
| | 12.5 mm | −3.6% | −3.5% |

The shear moduli are 8.5 GPa (skin), 7 GPa (cap) and 11 GPa (webs). What the factor 0.1 gains is added stiffness that
fades as the mesh is refined.

*Caps with their nodes at z0.* The same two boxes with the capped wall on nodes at its own z0 (3.8 and 13.2 mm inside the mid-skin), the skin still on
its mid-surface, and a 10 mm strip of skin that joins the two planes outside each web:

| Box | Mid-skin, h = 50 mm | Mid-skin, fine mesh | z0, any mesh |
|---|---|---|---|
| 8 mm cap | −1.4% | −1.9% | −1.2% |
| 30 mm cap | −3.2% | −3.6% | −1.8% |

`FSDTModel("equilibrium")` and Kirchhoff-Love elements give the same at z0. So z0 stops the growth with refining and removes 40 to 50% of the error on a fine mesh. It is no full
cure: 1 to 2% stays, and moves by up to 0.3 points with the strip's width (4 to 40 mm).

*A foam filling is a separate gap.* Foam of 50 MPa shear modulus in all three cells adds 7.9% (8 mm cap) and 23.8% (30 mm cap) to the solid
section's GJ, because it has to follow the warping of the skins. A shell without that foam is short of it by as much, and no node plane helps:

| Shell, nodes at mid-skin, against the filled solid section | 8 mm cap | 30 mm cap |
|---|---|---|
| No foam, h = 10 and 12.5 mm | −9.0% | −22.1% |
| Springs across the box that only stretch | −9.0% | −22.1% |
| The foam as Hex8 on the skins' nodes, h = 50 mm | −1.0% | −2.7% |
| The same, h = 10 and 12.5 mm | −1.4% | −3.1% |

The share grows with the foam's shear modulus and falls with the walls' thickness, so take it from the section at hand.

*Unbalanced walls, nodes on the mid-plane.* Until #265 this entry gave the mid-plane as the remedy. That holds only for
walls that are balanced through the thickness. The shear flow acts at z0 = B₆₆/A₆₆, and with glass skins (26 GPa) of 5 mm
outside and 1 mm inside a 20 mm foam core (130 MPa) that is 6.5 mm from the mid-plane. A round tube of mid-plane radius 0.5 m,
4 m long and clamped at one end, all walls with `FSDTModel("equilibrium")`, against the exact GJ:

| Skins and node plane | Elements round | Quad4, drilling 1e-3 | Quad4, 0.1 | Straight Quad8, 1e-3 | Straight Quad8, 0.1 |
|---|---|---|---|---|---|
| 3 and 3 mm, mid-plane | 32 | −1.2% | −1.2% | −1.2% | −1.2% |
| | 64 | −0.4% | −0.3% | −0.4% | −0.3% |
| 5 and 1 mm, mid-plane | 32 | −12.8% | −1.3% | −26.3% | −2.2% |
| | 64 | −12.5% | −0.5% | −27.9% | −1.4% |
| 5 and 1 mm, at z0 | 32 | −1.2% | −1.1% | −1.2% | −1.1% |
| | 64 | −0.3% | −0.3% | −0.3% | −0.3% |

Curved Quad8 is within 0.1% on either plane, at either factor, and `quad4_curved` with shared `directors=` equals the z0 rows.
Neither helps at a corner. A box of 1.0 by 0.4 m with the 5 and 1 mm wall on top and bottom, h = 20 mm, Quad4
(curved Quad8 is within 0.1 points at z0, and as low on the mid-plane), against its solid section and against
closed-cell (Bredt) theory with the shear flow at z0:

| Side walls, outer and inner skin | Mid-plane, 1e-3 / 0.1, to solid | At z0, either factor, to solid | At z0, to closed-cell theory |
|---|---|---|---|
| 5 and 1 mm | −9.0 / −6.8% | −0.6% | −0.1% |
| 3 and 3 mm | −2.3 / −1.0% | +2.2% | −0.1% |
| 1 and 5 mm | +2.8 / +5.5% | +12.5% | −0.1% |

- Where walls with different z0 meet at an angle, the node goes where their z0 planes cross. The shell then agrees with closed-cell theory.
- That is not the solid section when the skins do not line up. The shear flow must cross the foam at the corner
  to change skins, which softens the solid and which neither the shell nor the theory contains. The mid-plane's smaller
  error there is two errors that partly cancel. The numbers depend on how the corner is built (mitred here).
- Where z0 jumps along a flat skin, at a web foot, one node cannot lie on both planes. With the foot half-way between them and the 5 mm
  skin changing from outside to inside there, GJ is 0.7 to 1.5% below closed-cell theory (mid-plane nodes: 11 to 13%), but 4 to 5% above the solid.
- At a sharp edge (two 1 m walls 0.2 m apart at the base) GJ is 0.3 to 0.7% below closed-cell theory at z0 and 3 to 6% below on the mid-plane at 1e-3. No solid was run.

**Quick test:** solve the same torsion load with drilling factors 1e-3 and 0.1. If the twist moves by more than about 1%, the nodes are off
the shear-flow plane. **A twist that does not move proves nothing.** The capped boxes above move by 0.04 to 0.3% and are 1.4 to
3.6% low; the three-cell box with outer-face nodes and factor 5/6 moves by 0.4 to 0.9% and is up to 6.9% low; the box with
swapped skins does not move at all at z0 and is 12.5% high. The change fades as the mesh is refined where walls meet at a corner,
so run it on the coarse mesh.

**Not covered:** the effect of the node plane on bending and on stresses, plies whose shear couples with stretch or bending
(A₁₆, A₂₆, B₁₆, B₂₆ not zero, where B₆₆/A₆₆ is only an estimate), and capped walls on curved skin. All walls here are isotropic layers.

**Stored examples:** none puts mid-plane nodes under an unbalanced wall because of the old advice. Their
unbalanced walls are the skin-and-cap stacks of Examples 20, 21, 29 to 32, 34 to 36 and 48, whose nodes are at
mid-skin and which are listed above, and the taped wall of Example 45 (R6), and the thinned wall of Example 44,
which is only pulled. The taped tube is smooth and on curved Quad8, and its twist under torque moves by 0.03%
between the two factors. The sandwich panels of Example 23 are balanced; they are offset, as listed. The panels
of Examples 24 and 25 come from data outside this repository and were not checked for balance.

**Reproduce:** `tests/test_offset_corner_torsion.py`; the unbalanced walls are
`test_an_unbalanced_tube_needs_its_nodes_at_z0_not_on_the_mid_plane` and `test_corners_of_unbalanced_walls`, on a slice one
element long, within 0.1 points of the 4 m tube on Quad4. The web foot, the sharp edge and the tube of finite length were one-off runs. The capped boxes are `CAPPED_BOXES` and
`test_a_stiffer_drilling_term_does_not_cure_offset_caps` there, with
`test_caps_with_their_nodes_at_z0_lose_less_on_any_mesh` and `test_a_foam_filling_carries_torsion_that_stretching_springs_leave_out`.

**Cause:** two effects, which a closed form reproduces on the single-cell box within 0.5% of GJ.

- *Overlap.* Each laminate runs on to the corner node, past the point where the mid-planes meet. With the offset e the
  shear flow goes 2e too far at each right-angled corner. All elements have this, on any mesh.
- *Relief.* The shear flow q acts at e from the nodes (at z0, so an unbalanced wall has e ≠ 0 even with its nodes on the mid-plane) and carries the twisting moment q e. At a corner this moment
  points along another axis in each wall, and the node has only the drilling stiffness to balance it. A
  Mindlin-Reissner wall can then turn beside the corner, over a length √(D₆₆/S) (S the transverse shear stiffness),
  which adds e²/√(D₆₆ S) of flexibility per wall end. That length is 7 to 23 mm here, so only a fine mesh shows
  all of it, and it grows as S falls. Kirchhoff-Love elements tie the rotation to the edge and do not
  have it. Flat facets have it at every fold, where only the drilling stiffness resists. There it outweighs the
  overlap; on the box the overlap is the larger. It is also why a faceted tube is so soft
  ([U7](../u/U7_limitations.md)).

**Published:** {cite:t}`forcier2022` report a 36% error in the torsional stiffness of a blade section from a 3D model of 8-node shells
with offset nodes, so quadratic elements are no cure by themselves. {cite:t}`noevercastelos2022` find deviations of about 20% in
the twist of a tested 20 m blade, mostly overestimated, and name the offset nodes as a possible cause.

**Status:** Open. The remedy is to put the nodes of each wall at z0 = B₆₆/A₆₆, where its shear flow acts. For a wall that is balanced
through the thickness this is the mid-plane. *Sign:* z is measured from the nodes along the element normal, as
in the laminate's ABD matrix, so with B₆₆ and A₆₆ taken about the mid-plane (`offset=0`), z0 is the height of the new node plane above
the mid-plane, towards the last ply. Move the nodes by z0 along the normal and pass `offset=-z0`; B₆₆ about the nodes is then zero.
The wall itself does not move. On a smooth skin, one normal per node shared by the
elements (`directors=` of `quad4_curved`, `quad4_mitc4p` and `tri3_mitc3p`) also cures it. It does not help where walls
really meet at an angle, and `BladeBuilder.from_shell_mesh` does not offer it. Tying the corner rotations to the edge removes the relief
(FSDT then gives the Kirchhoff-Love values) but not the overlap, so it is not offered. The geometry
kernel's blade meshes have their skins on the mid-surface; only stacks thicker than the skin are offset there.

### SO-007

**Symptom:** two faults of one test. `SparseLinearSolver` solves a model that is not held, where it should raise
`SingularStiffnessError`. On a mesh with very short elements it can raise that error for a sound model.

**Affected versions:** 0.3.0 and `main`, since #164. 0.1.0 and 0.2.0 compared the smallest with the largest pivot;
that test refuses the tubes below, but it can also refuse a sound model whose stiffnesses are far apart.
`DenseLinearSolver` and `symmetric=False` still used it in 0.3.0.

**Effect on results:** no result of a sound model changes. A model that can still move gave displacements with no
warning. A tube 5 m long and 1 m across, under internal pressure and held in translation at one node only, can
turn about that node: its smallest pivot ratio was 3e-13 to 1.4e-12 on Quad4, Quad8 and curved Quad8, above the limit of
1e-14, and it was solved. Under a load in balance the strains of such a solution can be right, but its rigid motion is
arbitrary; under any other load there is no solution. In a sample of curved panels pinned at one node, 92 of 123 regular
meshes and 33 of 103 with a sliver row were solved. False refusals are rare: 1 of 459 sound panels with a sliver row
in one search, none in the others.

**Cause:** the test compared each pivot with the entry of K it started from.

- *Missed mechanisms.* The pivot of a mechanism is the round-off that the elimination leaves. It is small beside the
  largest numbers met on the way, not beside its own entry of K, so the ratio reached 5e-10 on a tube of 35,000
  unknowns.
- *False refusals.* Very short elements put stiffnesses of very different size side by side, and SuperLU then takes
  pivots off the diagonal. Such a pivot often stands where K has a zero, so the test compared it with the largest
  entry of K, which grows as the element gets shorter. The pivot says nothing about a mechanism there.

**To reproduce:** `tests/test_singularity_check.py`. Its panel (0.5 m wide, 2 m long, radius 1 m, 0.5 mm skin with a
100 mm edge strip) has one row of curved Quad8 elements 0.04 mm long beside 0.5 m ones, and one edge node 6 mm off the surface.
The old ratio is about 1e-14 there and moves between 3e-16 and 3e-12 when the coordinates change by round-off, so the
refusal comes and goes; a known solution is recovered to 1e-6. The pinned tube and three small matrices fail every time without the fix.

**Status:** Fixed (#254). The test is now the smallest eigenvalue of the stiffness scaled to a unit diagonal, from three
inverse iterations with the factors already made ([R6](../r/R6_linear_statics.md)). It does not depend on units or on
the scale of an unknown. In the sample above it is at most 4e-16 on every mechanism and at least 1.2e-14 on every sound
panel, and it takes 0.14 s beside 10.6 s of assembly and factorisation on 35,000 unknowns. Both solver classes and the
spinning modes use it. The factors and the solution are unchanged.

**Not changed:** how a sound model is solved. A model that relied on the fault, held at too few points under a load in
balance, now raises: hold its six rigid-body motions.

### SO-008

**Symptom:** `grid_convergence_index` gives a wrong observed order, extrapolated value and GCI, or raises
`ValueError: math domain error`, when the coarse refinement ratio r32 is above about the square of the fine one, r21².

**Affected versions:** 0.3.0, since #29. `MeshConvergenceStudy` and `blade_convergence_study` use the
same function. 0.1.0 and 0.2.0 have no GCI.

**Effect on results:** on exact data φ = 1 + 0.01 hᵖ:

| r21, r32 | True p | p given | True GCI | GCI given |
|---|---|---|---|---|
| 1.3, 2 | 2 | 3.71 | 1.24% | 0.52% |
| 1.3, 2 | 3 | 0.12 | 1.24% | 47% |
| 1.2, 3 | 2 | raises | 1.24% | raises |

The GCI can come out too small, which is the unsafe side. `in_asymptotic_range` is false in both wrong rows, but not
always. In 30,000 random exact cases (r21 from 1.1 to 2.5, r32 from 1.1 to 4, p from 0.5 to 5) every order was right
where r32 is below r21². With r32 between r21² and r21³, 61% were wrong, 6% of those without that flag, and 2% raised;
above r21³ all raised.

No stored result is affected. Every stored GCI has ln r32 / ln r21 of 1.32 or less (the fault needs about 2): Example 30
0.84 to 1.10, Example 40 1.00 and Example 45 1.32. Examples 35 and 38 have equal ratios and their own formulas.

**Reproduce:**

```python
from shell_fem.processing.diagnostics import grid_convergence_index

h = [1.0, 1.3, 2.6]
grid_convergence_index(h, [1.0 + 0.01 * x**2 for x in h]).order  # 3.71 in 0.3.0; 2.00
```

**Root cause:** p was found by the fixed-point iteration that {cite:t}`celik2008` suggest ([R11](../r/R11_grid_convergence.md)).
Its slope at the root grows with ln r32 / ln r21 and passes 1 at a value between 2 and 3 that depends on p. Above that the
iteration moves away from the root. After 200 steps the function returned the last value without checking that it settled,
or the order has grown until a power overflows.

**Fix:** `_observed_order` in `processing/diagnostics/gci.py` keeps the iteration where it settles on a root of the equation, so
those results do not change by a digit. Where it does not and a positive order fits, that order is found by bisection. Where it does
not settle and no positive order fits, the order and the GCI are nan instead of a last value or an error.

**Verification:** `tests/test_mesh_convergence.py::test_gci_recovers_the_order_at_uneven_refinement_ratios` (five orders, five pairs of ratios,
both signs; 29 of its 50 cases failed before the fix). All of 30,000 random exact cases (r21 from 1.1 to 2.5, r32 from 1.1 to 4, p from 0.5 to 5) now give the
right order. The stored orders, GCIs and extrapolated values of Examples 40 and 45 come out identical from their stored inputs.

**Why the tests missed it:** they had three pairs of ratios, none with r32 above r21².

**Similar code:** the separate gci package has the same iteration in its 0.2.0. No other copy is in this repository.

**Check that now catches it:** the test above.

**Status:** Fixed (#271). Taking the calculation from the gci package, once that is released with its own fix, stays possible. That package gives no order wherever no
positive one fits, which would remove Example 45's coupled twist order (7.0, GCI 0.002%); this fix keeps it.

### SO-009

**Symptom:** a closed section with a web that ends on a foam core is too stiff in torsion. The answer does not move with the mesh or the
drilling factor, so nothing warns of it.

**Affected versions:** all. It is a limit of joining shells at shared nodes, not a coding error.

**Effect on results:** GJ of a box, 1.0 by 0.3 m between the lines of its cap glass, with a web 0.3 m from the front, against its solid section
(Saint-Venant warping). Glass has E = 26 GPa, foam 130 MPa, both ν = 0.3. Caps and rear wall are 6 mm glass, the walls ahead of
x = 0.25 m are 1 mm glass on foam, and the web is 5 mm glass, 20 mm foam, 5 mm glass. Nodes are at z0 = B₆₆/A₆₆ of each wall
([SO-006](#so-006)), so the node plane is not the cause.

| The web ends on | Solid GJ | Shell / solid, h = 0.1 m | h = 0.02 m | h = 0.1 m, drilling factor 0.1 |
|---|---|---|---|---|
| 20 mm of foam inside the cap glass | 5.19 MN m² | 1.223 | 1.223 | 1.225 |
| the cap glass | 6.30 MN m² | 0.992 | 0.992 | 0.994 |

Curved Quad8 gives the same. The first solid is within 0.1% of a finer mesh, the second closer. The size of the error depends on the core's thickness and shear modulus and on how
much shear flow the web carries, so 22% is no general figure.

**Cause:** the shear flow of the web has to cross the foam to reach the cap glass. Shells that share a node pass it on directly, as
if the web's glass ran through to the cap's. With the web's glass carried through the foam in the solid section, its GJ rises to
6.41 MN m² and the shell is within 1% of it.

**Stored examples:** none is known to have it. The webs of Examples 20, 21, 29 to 32, 34 to 36 and 48 land on solid laminate. In
Example 23 they stand where the solid cap meets a foam-cored panel, so the cap's glass is there on one side; this was not
measured. The webs of Examples 24 and 25 follow data outside this repository and were not checked.

**Reproduce:** `tests/test_offset_corner_torsion.py::test_a_web_that_lands_on_foam_is_joined_too_stiffly`.

**Status:** Open (#267): known limit. Compare such a joint with a solid section, or run the web through to the glass if the blade is built that way.

### SO-010

**Symptom:** a sandwich wall on `FSDTModel()` deflects too little and buckles at too high a load. Refining the mesh does not show it.

**Evidence:** a simply supported square plate, 0.5 m wide, with 3 mm glass faces (26 GPa) on foam (130 MPa), under compression along x. The
reference is sandwich theory: bending, and shear of the core with S = G d² / c, d the distance between the faces' middles. Quad8, 6 by 6:

| Core | Factor 5/6 (default) | `FSDTModel("equilibrium")` |
|---|---|---|
| 5 mm | 1.35 | 1.02 |
| 10 mm | 1.72 | 1.02 |
| 20 mm | 2.73 | 1.01 |
| 40 mm | 4.88 | 1.00 |

Quad4, 12 by 12, is within 0.05 of these. Quad4 faces on a solid Hex8 foam block, 8 by 8 by 2, read 1.00 for the 20 mm core.

**Affected versions:** all in deflection, and 0.3.0 and `main` in buckling, which is new in 0.3.0. `FSDTModel("equilibrium")` works in 0.3.0.

**Effect on results:** buckling loads of sandwich panels too high, on the unsafe side, and more so for a thicker core and a narrower panel. Kirchhoff-Love
elements and `CLPTModel()` have no transverse shear and are at least as far out. Walls of solid laminate are not affected.

- *Example 23's segment* has panels with 10 and 15 mm of foam. With the energy-consistent factor its tip deflection grows by 0.1% and its tip twist
  falls by 0.3%. Its lowest buckling factor under the example's load, which the example does not report, falls by 2.8%, from 1.467 to 1.426.
- Examples 24 and 25 have foam-cored panels too; their data is not in this repository and they were not rerun. They do no buckling.
- *Example 42's sandwich tubes (R3)* have 6 mm of foam. With the energy-consistent factor the tip moves 0.1 and 0.3% further under the
  transverse forces and twists 0.9% more (straight), and 0.02, 0.06 and 0.3% more (tapered). Example 43's sandwich tube (R4) has the same wall and was not rerun.
- Example 09 compares the kinematic models and says that FSDT is wrong there.

**Root cause:** the shear stiffness is k Σ Q̄ₛ h. The faces' shear stiffness swamps the core's in that sum, and 5/6 is right only for one material. In a sandwich
the core carries the shear, with S close to G d² / c.

**Reproduce:** `tests/test_buckling.py::test_sandwich_plate_needs_the_energy_consistent_shear_factor`.

**Status:** Open (#269). Since #270 `LinearBucklingRunner` and `ModelChecker` (`soft_core_shear`) warn when the factor in use is more than twice the
energy-consistent one; a linear static solve does not warn. The default stays 5/6, because a change moves results and the factor belongs to the
constitutive model. With `"equilibrium"` the node plane matters more in torsion: put the nodes at z0 ([SO-006](#so-006)).

### SO-011

**Symptom:** under outside pressure a long closed section buckles by twisting as a whole, at a load that falls with the square of its length. A
short one buckles later than it should. Refining the mesh does not show either.

**Evidence:** a tube of 0.1 m radius with a 10 mm wall, E = 70 GPa, clamped at one end and open at the other. Buckling pressure in MPa:

| Length | Dead (default) | Follower | Dead / follower |
|---|---|---|---|
| 0.5 m | 29.5 | 22.5 | 1.31 |
| 1 m | 25.7 | 19.3 | 1.33 |
| 2 m | 16.6 | 19.0 | 0.88 |
| 4 m | 4.16 | 19.0 | 0.22 |

The closed forms are 4.15 for the twist of the dead load at 4 m (R7.5) and 19.2 for a long tube that flattens under fluid pressure.

**Affected versions:** 0.3.0 and `main`. Releases before 0.3.0 have no linear buckling. The arc-length and nonlinear runners have
`pressure="follower"` already.

**Effect on results:** buckling factors of closed sections under fluid pressure, too low (safe) where the twist is the first mode and up to
a third too high (unsafe) where the wall flattens first. Open panels held all round, and loads other than pressure, are not affected. Example 47 is
the only example that buckles under pressure; it gives both loads and says which is which, so no stored result changes.

**Root cause:** the runner solves with K_g alone. A pressure that turns with the wall adds a load stiffness K_p, which takes back the work p A θ²
that a dead pressure does when the section turns by θ ([R7](../r/R7_linear_buckling.md)).

**Reproduce:** `tests/test_follower_pressure.py::test_dead_pressure_twists_a_long_tube_and_follower_pressure_does_not`.

**Similar code:** members that a caller's own assembler adds to K are missing from K_g in the same way. On a 0.2 by 0.05 m box with springs across it
that carry three quarters of the pressure, the first factor reads 39% (dead) and 12% (follower) too high. Since #273
`extra_geometric_stiffness` takes their matrix; `test_springs_across_a_box_need_their_geometric_stiffness` checks it.

**Status:** Open (#272). Since #273 `LinearBucklingRunner` and `linear_buckling` take `pressure="follower"`, and `BladeStaticRunner` takes
`buckling_pressure="follower"`. The default stays dead, because a change moves results, and the `AnalysisModel` backends still have only the dead load.

### SO-012

**Symptom:** `AssembleFollowerPressure.run` raises `ValueError: all the input array dimensions except for the concatenation axis must match exactly`
on a mesh whose loaded elements have different numbers of nodes, such as Quad4 with Tri3.

**Evidence:** one Quad4 and one Tri3 under pressure are enough (sizes 144 and 81, the squares of 12 and 9 DOFs).

**Affected versions:** 0.3.0 and unreleased commits before #273. 0.1.0 and 0.2.0 have no follower pressure.

**Effect on results:** none wrong; `GeometricNonlinearRunner` and `ArcLengthRunner` with `pressure="follower"` stop on such a mesh. A dead pressure and
meshes of one element type are not affected.

**Root cause:** the element matrices were kept as one row per element, and rows of different lengths cannot be joined.

**Fix:** they are flattened before they are joined, in the order of the row and column indices, which were flat already.

**Verification:** on a box of both elements the force is the dead load's on the undeformed shape and the stiffness is the force's derivative. The buckling
factors of a mixed box with springs across it are the empty box's, as on quads.

**Why the tests missed it:** every follower-pressure test used one element type per mesh.

**Similar code:** the element-type groups of the static assembler and of the corotational stage flatten before they join.

**Check that now catches it:** `tests/test_follower_pressure.py::test_load_stiffness_on_a_mesh_of_quads_and_triangles`.

**Status:** Fixed (#273).

### SO-013

**Symptom:** a temperature or moisture change set with `element_ids` heats every element of a CalculiX or Nastran deck. No message says so.

**Evidence:** a 1 m aluminium cantilever heated by 50 K on its outer half: the tip moves 500 µm natively and 1000 µm in ccx 2.21.

**Affected versions:** 0.1.0 to 0.3.0 and `main` before #281.

**Effect on results:** decks with a single state on part of the mesh. The native solver is right. No example or recorded reference uses one, so
no stored result is affected.

**Root cause:** `equivalent_thermal_load` left the elements without a state out before it checked that all states are the same.

**Fix:** they count as a state of zero. The CalculiX deck then refuses the load, as it does two different states, and the Nastran deck writes the
temperatures element by element (`TEMPP1`). Moisture on part of the mesh is refused in both.

**Verification:** `tests/test_deck_loads.py::test_a_temperature_on_part_of_the_mesh_does_not_reach_the_rest`, on some elements and on all but some.

**Status:** Fixed (#281).

### SO-014

**Symptom:** in CalculiX a moment on a reference node does nothing, and a `rigid_link` does not turn with its reference node. A `distributing_link`
of more than about five terms stops ccx with "there should not be more than 16 entries in a line".

**Evidence:** a 1.0 by 0.4 m plate, clamped at one end and linked rigidly at the other to a node 0.2 m beyond it. A moment on that node moves nothing in ccx, and a
sideways force on it moves the plate about a quarter as far as in the native solver.

**Affected versions:** 0.1.0 to 0.3.0 and `main` before #281.

**Effect on results:** CalculiX decks with links or with moments on reference nodes. Nastran decks and the native solver are not affected. No stored
CalculiX result uses a link.

**Root cause:** CalculiX gives rotations only to nodes of shells and beams, and ignores the rotations of shell nodes in `*EQUATION`. Neither gives an error.

**Fix:** each reference node gets a second node whose translations are its rotations, in the equations, supports and loads. Equations are written
four terms to a line. A constraint on the rotation of a shell node is refused, with the alternative named.

**Verification:** forces and moments on a node held by a `distributing_link` agree with the native solver within 1%
(`tests/test_deck_loads.py::test_loads_on_a_reference_node_agree_with_the_native_solver`).

**Why the tests missed it:** no test ran a deck with a link through ccx.

**Status:** Fixed (#281).

### SO-015

**Symptom:** a load combination with a negative factor on a centrifugal load has no centrifugal load in CalculiX.

**Evidence:** every displacement of a spinning plate is zero in ccx 2.21 when its load case is scaled by -1.

**Affected versions:** 0.3.0 and `main` before #281. Earlier releases have no centrifugal load.

**Effect on results:** only such decks. The native solver is right and no stored result has a negative factor.

**Root cause:** the `CENTRIF` card takes the square of the speed, and ccx does nothing with a negative one.

**Fix:** the writer refuses it (`tests/test_deck_loads.py::test_a_negative_centrifugal_factor_is_refused`).

**Status:** Fixed (#281).

### SO-016

**Symptom:** ccx stops with "*SPRING card without data" on a model with `add_spring(..., 1000)`.

**Affected versions:** 0.1.0 to 0.3.0 and `main` before #281.

**Effect on results:** none wrong, since ccx does not run.

**Root cause:** the stiffness was written without a decimal point when it is a whole number, and ccx does not take that as the stiffness.

**Fix:** it is always written with one. A plate on springs agrees with the native solver within 1%
(`tests/test_deck_loads.py::test_springs_agree_with_the_native_solver`).

**Why the tests missed it:** the tests read the card but did not run it.

**Status:** Fixed (#281).

### SO-017

**Symptom:** a nodal moment, or the moment of a line load, about the normal of a shell wall is lost in CalculiX or bends the wall by the wrong amount.

**Evidence:** ccx 2.21 against the native solver:

- *Flat plate*, 1.0 by 0.4 m, clamped at one end, in-plane moment along the free edge: the edge moves 2.82 mm natively and not at all in ccx, on two meshes. One moment at a single node is lost too.
- *Curved edge* of a 120° panel, moment about the local normal: 6.7 to 7 times the native deflection, on two meshes. The same moment as in-plane
  forces agrees within 0.1% between ccx and the native solver, and with the native solver's moment within 1%. So the native solver is right.

Moments about axes in the wall agree within 0.1%.

**Affected versions:** every CalculiX deck, 0.1.0 to 0.3.0 and `main`.

**Effect on results:** decks with such moments only. Gravity, spin and tractions put no moments in the deck. No stored CalculiX result has one.

**Cause:** CalculiX's shells are expanded into bricks, whose nodes have no rotation about the normal.

**Remedy:** give the moment as in-plane forces. The writer warns when more than 1% of the nodal moments act about the normal
(`tests/test_deck_loads.py::test_a_moment_about_the_wall_normal_warns`).

**Status:** Open (#280): a limit of CalculiX, warned of since #281.

## Packaging (PK)

### PK-001

**Status:** Fixed (#81). shell-fem now defines its own
`apply_operating_temperature` (`pre_processing.property_library.temperature`), built on
the constitutive model's `laminate_at_temperature`; the import-boundary test checks that
no module imports the constitutive model's copy, which that package can now deprecate.

### PK-002

**Symptom:** a local `pytest` run on Windows fails in `test_import_boundary.py`:
`read_text()` without an encoding decodes source as cp1252, and the UTF-8 bytes of
`pre_processing/element_library/shell.py` and `solid.py` include one cp1252 does not map.

**Evidence:** 50 text-mode `read_text`, `write_text` and `open` calls in `src/`, `tests/`,
`examples/` and `docs/` named no encoding, among them the CalculiX and Nastran deck
writers, the CalculiX `.dat` reader and the VTK and CSV writers, so their files also
depended on the platform.

**Status:** Fixed (#97). Every such call names `encoding="utf-8"`.
`tests/test_text_encoding.py` walks the repository's Python and fails on any text-mode
call without an encoding; it failed with the 50 calls before the fix.

## Examples (EX)

### EX-001

**Symptom:** Example 35 reports the blade collapse load as not converged: the partition
ladder k = 1, 1.5, 2.25 gives 1.566, 1.369 and 1.309, the two finest levels differ by
4.6%, and roadmap D9's 3% criterion is missed.

**Evidence:** the collapse is shear-web buckling at 1.1 to 1.6 m span, but the ladder's
webs are 2, 3 and 4 Quad8 elements deep (each level's count is `ceil(depth / h)` over the
deepest web section), refinement ratios 1.5 and 1.33 where the Richardson extrapolation
and GCI take 1.5. A prototype ladder refined in the webs (4, 6 and 9 elements deep through
sub-partition lines on each web, span stations at web depth / n between 0.7 and 2.1 m,
skin h = 0.133) gives 1.305, 1.281 and 1.280 at 58k, 75k and 104k DOF: 1.9% then 0.1%
between levels. With webs 6 deep, coarsening the skin to h = 0.2 moves the collapse load
by 0.5%.

**Status:** Fixed (#107). Example 35's convergence study is the web-refined ladder
(`w4`, `w6`, `w9`: webs 4, 6 and 9 elements deep through kernel sub-partition lines,
span stations at web depth / n through 0.7 to 2.1 m, skin h = 0.133 m). Re-run: 1.305,
1.281 and 1.280, the two finest 0.1% apart, extrapolated 1.278 (GCI 0.12%); every other
Example 35 number reproduced. `tests/test_example_35_ladder.py` checks that each ladder
level puts 1.5 times as many elements through the web depth as the last; it fails on the
old ladder (2, 3, 4).

### EX-002

**Symptom:** Example 36 reads the tip twist of the open-tip blade 2.3% lower in
CalculiX than on curved Quad8, says the difference has not been traced, and points to
Example 32, where the blade with its tip closure agrees within 0.5%. That reads as if
the open tip caused it.

**Evidence:** on the same h = 0.2 m mesh, with ccx 2.21 on one thread:

- with the tip closure, the twist of the four spar-box corners differs by the same
  amount (−2.2% at z = 9 m, −2.4% at z = 7 m). Example 32's 0.5% is a different measure,
  the least-squares rotation of every node of the tip section, which the closure holds
  rigid;
- the gap is the same along the whole span and shows in the web nodes away from the
  corners (−1.5% to −1.9%), so the box is stiffer in CalculiX;
- the 4 mm spar-cap offset causes it. Under pure torque CalculiX is 1.7% stiffer with
  the offset and within 0.1% with the caps centred; the twist from the flap force
  differs by 3.6% with the offset and 1.1% without;
- CalculiX makes a knot, a rigid body, at every node where a web meets a cap and the
  skin (804 nodes, listed in the job's `.12d` file). Its manual warns that offsets with
  knots deform too stiffly. About 0.7% of the gap is on the Quad8 side: the transverse
  shear that FSDT carries through the offset (#87).

**Status:** Fixed (#103). The example and [V7](../v/V7_calculix.md) now give the cause.
No solver code changes, so there is no failing test: the evidence above is the check.
Part of the gap was [SO-003](#so-003): with that fixed it is 1.3%, from 1.9% on the same mesh.
Later, [SO-006](#so-006) showed that the FSDT share is an error of the shell, not real shear, and
that the shell is too soft on such sections, so more of the gap may be on its side.

### EX-003

**Symptom:** Example 27 stops with `KeyError: 'simply_supported_plate'` in `locking()`,
after the obstacle course itself has run.

**Evidence:** found on 24 December 2026 by the first full CI run of the examples (#76).

**Cause:** the locking figure looped over `LOCKING_PROBLEMS`, which gained a flat plate
and two hyperboloids for the curvature matrix (Example 39, #135). The figure has titles
and axes for its three curved shells only.

**Status:** Fixed (#189). The example names its three shells. No result or figure
changes. `tests/test_example_27_locking.py` failed with the `KeyError` before the fix.

### EX-004

**Symptom:** Example 24 read the shell's edgewise EI well below PreComp on the outboard
IEA 15 MW stations and said the geometry kernel's trailing edge loses the material.

**Evidence:** found on 26 December 2026 when the gap was measured again on the kernel's
medial trailing edge (kernel 0.9.17). The medial trailing edge alone closed only a small
part of the outboard gap. Kept at its true thickness, the profile brings the outboard
stations onto PreComp in edgewise EI, EA, mass and the tension centre. At the flatbacks
PreComp's own trailing-edge web, run over the full face while both skins already fill
it, raises PreComp's edgewise EI (anisotropic-section-model#436).

**Cause:** `airfoil()` in `examples/_shared/iea15mw.py` closed every trailing-edge gap
under 1% of the chord by bringing both surfaces together over the last 10% of the chord,
a rule written when the kernel had no trailing-edge closure. On the thin outboard blunt
edges this moved the outer surface in where the glass trailing-edge plies sit.

**Status:** Fixed. `build_segment` takes `trailing_edge="medial"` by default and keeps
the blunt trailing edge open: the kernel's closure takes PreComp's trailing-edge web
laminate, and its bond, where there is one, both sides' laminae pressed into its
thickness. Example 25 keeps the pinched trailing edge by name. Example 24's README is
updated; its numbers stay on the user's machine (G-0026).

## Fixed

Defects fixed before this log began are in the
[changelog](https://github.com/samhughes-fea/shell-fem/blob/main/CHANGELOG.md):
among them the warped-element rigid-body failure (fixed by the warping correction,
[V3](../v/V3_shell_obstacle_course.md)), sectional forces applied away from the pitch
axis (#28), and the rib and tip material axes (#49).

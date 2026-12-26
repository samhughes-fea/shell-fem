# D6 · Bug log

**Audience: internal.** The curated record of defects, by area, under the shared
[bug log rules](https://github.com/samhughes-fea/repository-guidelines/blob/main/standards/documentation.md#bug-and-feature-logs):
an entry is written when the defect is found, completed when it is fixed, and never
deleted. GitHub issues stays the live tracker.

| ID | Area | Summary | Status | Issue |
|---|---|---|---|---|
| [PR-001](#pr-001) | pre-processing | Kernel-mesh `build()` picks the laminate at the element centroid, not at the station the kernel's thickness and offset come from | Open | [#46](https://github.com/samhughes-fea/shell-fem/issues/46) |
| [PR-002](#pr-002) | pre-processing | A drape-field test fails when two element centroids tie between drape table points | Open | [#47](https://github.com/samhughes-fea/shell-fem/issues/47) |
| [SO-001](#so-001) | solvers | `tri3_mitc3p` reads 1 to 6% below the published MITC3+ on the pinched cylinder at R/t = 100 | Not a defect (#170) | [#149](https://github.com/samhughes-fea/shell-fem/issues/149) |
| [SO-002](#so-002) | solvers | A uniformly heated tube on the curved shell elements changes shape where its curvature varies round the section | Fixed (#171) | [#155](https://github.com/samhughes-fea/shell-fem/issues/155) |
| [SO-003](#so-003) | solvers | CalculiX decks bend too stiffly where neighbouring elements differ in thickness or offset | Fixed (#193) | [#192](https://github.com/samhughes-fea/shell-fem/issues/192) |
| [SO-005](#so-005) | solvers | Reference case R6 leaves the glass wall out under the tape | Fixed (#199) | [#198](https://github.com/samhughes-fea/shell-fem/issues/198) |
| [PK-001](#pk-001) | packaging | `apply_operating_temperature` is imported from the constitutive model instead of owned here | Fixed (#81) | [#57](https://github.com/samhughes-fea/shell-fem/issues/57) |
| [PK-002](#pk-002) | packaging | Tests fail on Windows: text files are read and written without an encoding, so the locale code page (cp1252) is used | Fixed (#97) | [#96](https://github.com/samhughes-fea/shell-fem/issues/96) |
| [EX-001](#ex-001) | examples | Example 35's mesh ladder refines the shear webs 2, 3 and 4 elements deep, not at the ladder's ratio, so the collapse convergence check (roadmap D9) misreads | Fixed (#107) | [#100](https://github.com/samhughes-fea/shell-fem/issues/100) |
| [EX-002](#ex-002) | examples | Example 36 puts CalculiX's 2.3% lower blade twist down to the open tip; it is the cap offset at CalculiX's knots | Fixed (#103) | [#101](https://github.com/samhughes-fea/shell-fem/issues/101) |
| [EX-003](#ex-003) | examples | Example 27 stops with a `KeyError` in its locking figure, which loops over problems it has no title or axes for | Fixed (#189) | [#188](https://github.com/samhughes-fea/shell-fem/issues/188) |
| [EX-004](#ex-004) | examples | Example 24 thins the outboard profiles' blunt trailing edge and puts the resulting 4 to 8% edgewise gap to PreComp on the kernel | Fixed | [#204](https://github.com/samhughes-fea/shell-fem/issues/204) |

Areas: `PR` pre-processing, `SO` solvers, `PO` post-processing, `EX` examples, `PK`
packaging.

## Pre-processing (PR)

### PR-001

**Status:** Open. The laminate an element gets and the thickness and offset the kernel
gives it can come from different stations near a ply drop. See the issue.

### PR-002

**Status:** Open. A tie in the drape table lookup makes the test order-dependent. See
the issue.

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

**Symptom:** Example 24 reads the shell's edgewise EI 4 to 8% below PreComp on the
IEA 15 MW blade (0.920 at r = 84.7 m) and says the geometry kernel's trailing edge loses
the material.

**Evidence:** found on 26 December 2026 when the gap was measured again on the kernel's
medial trailing edge (kernel 0.9.17). The medial trailing edge alone took r = 84.7 m to
0.945. Kept at its true thickness, the profile gives 0.993 there and at r = 104.8 m, with
EA, mass and the tension centre on PreComp's. At the flatbacks (r = 28.2 to 64.5 m)
PreComp's own trailing-edge web, run over the full face while both skins already fill
it, adds 3.0 to 3.6% to PreComp's edgewise EI (anisotropic-section-model#436).

**Cause:** `airfoil()` in `examples/_shared/iea15mw.py` closed every trailing-edge gap
under 1% of the chord by bringing both surfaces together over the last 10% of the chord,
a rule written when the kernel had no trailing-edge closure. At r = 84.7 m the edge is
16 mm thick (0.49% of the chord), so the outer surface moved in by up to 8 mm a side
where the glass trailing-edge plies sit.

**Status:** Fixed. `build_segment` takes `trailing_edge="medial"` by default and keeps
the blunt trailing edge open: the kernel's closure takes PreComp's trailing-edge web
laminate, and its bond, where there is one, both sides' laminae pressed into its
thickness. Example 25 keeps the pinched trailing edge by name. Example 24's README and
figures are regenerated.

## Fixed

Defects fixed before this log began are in the
[changelog](https://github.com/samhughes-fea/shell-fem/blob/main/CHANGELOG.md):
among them the warped-element rigid-body failure (fixed by the warping correction,
[V3](../v/V3_shell_obstacle_course.md)), sectional forces applied away from the pitch
axis (#28), and the rib and tip material axes (#49).

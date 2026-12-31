# Changelog

All notable changes to this project are listed here. The format follows
[Keep a Changelog](https://keepachangelog.com/en/1.1.0/), and versions follow
[Semantic Versioning](https://semver.org/).

## [Unreleased]

- **Gravity acts at the mass centre of the wall (PR-006).** Where plies differ in density, `body_load_vector` left out the moment between the mid-plane and the mass centre. Walls of one density keep their results (#PRC, closes #283).
- **Sectional loads are whole on blades without span positions (PR-005).** On second-order or unstructured meshes of hand-made blades, `add_sectional_force` and `add_sectional_torque` applied too little, 58% on a test tube. A mesh whose elements share no edges at span stations now gives a warning, because on a tapered or swept blade its loads stay wrong. Blades on the kernel's mesh are not affected and no stored result changes. Also logged: gravity acts at the mid-plane of a wall, not at its mass centre (PR-006), which matters only where plies differ in density (#284, closes #282, refs #283).
- **CalculiX and Nastran decks no longer change some loads and supports without a word (SO-013 to SO-017).** A temperature on some elements only went on the whole mesh; Nastran decks now write it element by element and CalculiX decks refuse it. In CalculiX, reference nodes keep their rotations, so moments on them and `distributing_link` work; springs of whole-number stiffness run; a negative centrifugal factor and ties to the rotations of shell nodes (`rigid_link` with `rotations=True`) are refused, because ccx ignores them; and a moment about the wall normal, which ccx does not carry, gives a warning. The native solver was right in every case, and no stored result changes (#281, closes #279, refs #280).
- **SO-006 covers caps with their nodes at z0, and foam-filled boxes.** On two three-cell boxes z0 cuts the torsion loss of offset caps from 1.9 and 3.6% to 1.2 and 1.8%, on any mesh. A foam filling adds 7.9 and 23.8% to the solid section's GJ, which skins alone, or springs across the box, leave out. Tests and docs only; no result changes (#276, refs #248).
- **Linear buckling can let pressure turn with the wall (SO-011).** `LinearBucklingRunner` and `linear_buckling` take `pressure="follower"`, for water or air on closed sections. As a dead load, the default, a 4 m tube of 0.1 m radius reads 0.22 times the right load and a 1 m tube 1.33 times. `LinearBucklingRunner` also takes `extra_geometric_stiffness`, for springs that your own assembler adds. `BladeStaticRunner` hands both on (`buckling_pressure`, `buckling_extra_geometric_stiffness`). No default or stored result changes (#273, refs #272).
- **Follower pressure works on meshes that mix quads and triangles (SO-012).** It raised an error there, in the nonlinear runners too (#273, closes #274).
- **Linear buckling warns when the default shear factor hides a soft core (SO-010).** With `FSDTModel()`'s factor of 5/6 a foam-cored panel buckles at 1.35 to 4.9 times the right load (5 to 40 mm of foam between 3 mm glass faces, 0.5 m wide). Use `FSDTModel("equilibrium")`, which is within 3%. `ModelChecker` reports the same as `soft_core_shear` (`soft_core_issue` alone). No default or result changes (#270, refs #269).
- **The grid convergence index finds the right order at uneven refinement ratios (SO-008).** With the coarse ratio above about the square of the fine one it gave a wrong order and GCI (3.71 and 0.52% instead of 2.00 and 1.24% at ratios 1.3 and 2) or raised. Where the old iteration settled on the order nothing changes, and no stored result moves (#271, closes #256).
- **Known limit logged (SO-009): a web that lands on foam is joined too stiffly in torsion.** A box with 20 mm of foam between the web's foot and the cap glass is 22% too stiff against its solid section, whatever the mesh, element or drilling factor. U7 says so. No code or result changes (#268, refs #267).
- **`add_sectional_torque` is described as it works (PR-004).** The traction stands at right angles to the line from the skin centroid, so off a circle part of the torque pushes on the wall and distorts the section; it was called a shear flow. The twist of Example 29's blade under its pitching moment is within 3% of beam theory at the tip and about twice it inboard for this reason. The load and all results are unchanged (#268, closes #266).
- **SO-006's advice is corrected: nodes on the wall mid-planes cure the torsion loss only for walls that are balanced through the thickness.** The nodes belong at z0 = B66/A66 of each wall. A round tube with 5 and 1 mm skins on foam is 13% (Quad4) to 28% (straight 8-node) too soft with mid-plane nodes and within 1.2% at z0. U3 and U7 say so, with the sign convention, a quick test and its limits, and corners where even z0 misses the solid section. No code or result changes (#265, refs #248).
- Inside the package, no two directories below `pre_processing` or `processing` import each other any more. The rigid and distributing links move to `mesh_library`, `eigenpairs` becomes a directory, and `FEAMesh.rectangular_plate` builds its own mesh, node for node the same. No public name or result changes (#264, closes #263).
- **Results of local blade runs are out of the current text.** The READMEs of examples 24 and 25 keep the method and how to read the comparison; the results stay on the machine that runs them (G-0026) (#262).
- The nonlinear runners take the follower-load step through `shell_fem.processing`'s public list, and the deprecated `shell_fem.Airfoil` and `shell_fem.Station` come straight from the geometry kernel. No public name or result changes (#259, closes #255).
- **Fault logged (SO-008): the grid convergence index is wrong at very uneven refinement ratios.** When the coarse ratio is above about the square of the fine one, `grid_convergence_index` gives a wrong order and GCI (3.71 and 0.52% instead of 2.00 and 1.24% at ratios 1.3 and 2) or raises. Keep the ratios close until it is fixed. No stored GCI rests on such ratios. No code or result changes (#257, refs #256).
- **The solver refuses models that can still move, and no longer refuses sound meshes with very short elements (SO-007).** In 0.3.0 a tube held in translation at one node only was solved without a warning; it now raises `SingularStiffnessError`. The test is the smallest eigenvalue of the stiffness scaled to a unit diagonal, which does not depend on units; `pivot_tolerance` (still 1e-14) is its limit. A model that relied on the old behaviour needs supports for all six rigid-body motions, and a very slender one with about three digits left can now be refused. Nothing changes in how a sound model is solved (#254, closes #252).
- **Fault logged (SO-007): a model that is not fully supported can be solved without a warning.** The singularity test of 0.3.0 misses many mechanisms, such as a tube held in translation at one node only, and on rare meshes with very short elements it refuses a sound model. Until it is fixed, hold all six rigid-body motions and check that the reactions balance the loads. No code or result changes (#253, refs #252).
- SO-006 gains two capped boxes as a stored case: raising the drilling factor from 1e-3 to 0.1 does not cure the torsion loss of spar caps offset inside the skin. No code or result changes (#251, refs #248).
- **The torsion limit of offset laminates (SO-006) also holds on smooth curved skins of straight-edged elements.** A sandwich ellipse with its nodes on the outer face loses 7 to 18% of its torsional stiffness on flat Quad4, 10 to 27% on 8-node elements with straight edges, and up to 29% with `FSDTModel("equilibrium")`; the default factor 5/6 hides part of it. The loss there depends on the drilling factor, which the entry had wrongly ruled out. Nodes on the mid-plane cure it, and so does one shared normal per node (`directors=` of `quad4_curved` and `quad4_mitc4p`). U3 and U7 say so, with two published cases. No code or result changes (#250, refs #248).
- **Known limit logged (SO-006): laminates offset from the nodes make closed sections too soft in torsion where walls meet.** 3 to 7% on a sandwich box with its nodes on the outer face, up to 15% with `FSDTModel("equilibrium")`, and refining the mesh makes it worse. Nodes on the wall mid-planes are within 0.7% of a solid section. U3 and U7 warn about it. The twist gap between FSDT and Kirchhoff-Love blades with offset caps is this error, not real transverse shear as the pages said; they are corrected. No code or result changes (#249, refs #248).
- **`SectionAddedMass` refuses normals that change side between neighbouring points (PR-003).** They cancelled part of the added mass without a warning. The how-to gives the error from points that stop short of the ends and from one normal on a twisted blade. No stored result changes (#247, closes #246).
- **`SectionAddedMass` can also take the water that a thick section moves along its chord.** `edgewise_kg_m` is an added mass per unit span, one value or one per point, from the section's outline; bem's `edgewise_added_mass_per_length` gives it. A closed box's edge frequency then falls as a beam's does. It is a strip theory, without flow round the tip. Off by default: no earlier result changes (#245, closes #244).
- **`vibration_modes` can take the added mass of a whole blade, as matrices along its span.** `SectionAddedMass` puts a flow solution's heave and pitch matrices on the motion of whole sections, so one run gives bending and twist, a closed section carries the water once, and side walls and webs carry none. On Example 49's plates it is within 0.7% of potential flow in the first two bending modes and first twist, where the strip model is 4 to 35% low. For smooth outlines at least five chords long. An option: no default and no earlier result changes (#243, closes #242).
- **Example 49 says why the strip added mass reads 14 to 36% below the measured plate in water.** It splits the gap for each mode: the added mass model accounts for all of it, the frequencies in air and what is left push the other way. Tests on a plate five chords long are added, where potential flow is within 2.3% of the measured drop from air to water; on the square plate 3 to 13% stays unexplained. The page numbers of Lindholm et al. (1965) are corrected. No earlier result changes (#241, closes #240).

## [0.3.0] - 2026-12-27

**In short**

- Blades are built on the geometry kernel's shell mesh, with its medial trailing edge and its laminate axes, and take laminates per wall label or from a ply book.
- New shell elements: curved Quad4, MITC4+, MITC3+, MITC9, the thin-plate DKT and DKQ, and isogeometric Kirchhoff-Love and Reissner-Mindlin patches.
- New analyses: linear buckling, large displacements with arc-length and follower pressure, vibration, prestressed and spinning modes, and mesh convergence with the GCI.
- Each ply can have its own temperature, moisture change and eigenstrain.
- Reference cases R1 to R8 for section models, and comparisons with CalculiX and OpenSG.

**When you upgrade from 0.2.0**

- Needs laminate-constitutive-model 0.14.0, and implicit-geometry-kernel 0.9.15 or later for blades (`blade` extra). CI runs on kernel 0.9.18.
- Removed: the flat `shell_fem.laminate_*` and `shell_fem.kernels` paths, `BladeBuilder.from_geometry`, the station mesher, `processing.buckling.operations` and progressive damage.
- Deprecated until 0.4.0: laminate_constitutive_model's names taken from `shell_fem`, laminates by wall kind, `StripHeaveAddedMass(rho_fluid, chord)`, `Layup.ply_failure` and the rest of `docs/conventions/DEPRECATED.md`.
- Results that changed because of a fix are marked "Golden change" below.

**All changes**

- **CI and the examples use implicit-geometry-kernel 0.9.18.** At the same `h` its `shell_mesh` gives fewer elements (Example 29's blade: 3046, was 3144), so deflections, cap stresses and buckling factors of the curved blades move by under 0.6%. Two results move more: the spar-box twist of Example 34's open blade at h = 0.2 m (+1.7%; the old value returns at h = 0.05 m), and the web buckling factors of flat DKQ and DKT blades on coarse meshes (Example 48), which can now be false low modes. For twist and web buckling use `column_shell_mesh(geo, h=h, counts="span")` or a finer mesh (U3). The pages of the blade examples and V6, V7, V8 and V12 give the new numbers; Example 35's stored collapse runs are still from the older kernel. Its geodesic tows cross from one wall partition into the next. Kernels from 0.9.15 still work. The label sync moves to guidelines b823667 (#237, closes #236).
- **Internal solve steps leave the public list before 0.3.0.** 24 names that no release has carried are no longer offered by `shell_fem`: the static, buckling and nonlinear solve steps and the states between them (`AssembleGlobalSystem`, `ReducedSystem`, `AssembleTangentSystem` and the like), the added-mass assembly, `geometric_nonlinearity_scope` with its type, three text constants, and `strip_heave_added_mass_per_length` and `strip_heave_areal_density`. `shell_fem.processing.nonlinear` no longer offers five of them either. The runners are the way in: `LinearStaticRunner`, `LinearBucklingRunner`, `GeometricNonlinearRunner`, `ArcLengthRunner`. Nothing in 0.2.0 goes and no result changes (#235, closes #233).
- **Two imports no longer point the wrong way between layers.** `named_ply_failure(solution, criterion)` in `processing.static.results.ply_failure` gives the worst failure index of each named ply over the mesh. **Deprecated**, removed in 0.4.0: `Layup.ply_failure`, which returns the same through it. `ThicknessProfile` moves from `verification` to the static results, so the solver backends import nothing from `verification`; `shell_fem.ThicknessProfile` and its old path still work. No result changes (#234, closes #232).
- The type hints of the `state` parameters say what they take since #229: `ThroughThicknessState`, the constitutive model's type for a `HygrothermalState` and a per-ply `ThroughThicknessProfile`. No behaviour changes. The API check moves to guidelines b823667, which lets a parameter's type hint change without a label (#231, closes #230).
- The tests, examples and docs import laminate_constitutive_model's names from it, not through `shell_fem`, which stops passing them on in 0.4.0; the test suite fails if a test goes back. U3's blade example imports `BladeStaticRunner` from the module that offers it (it named `shell_fem`, which does not) (#227, closes #226).
- **Each ply can have its own temperature, moisture change and eigenstrain (R9, V2).** `LoadCase.set_hygrothermal` takes the constitutive model's `ThroughThicknessProfile`, and what reads the solution follows it: `ExactStressRecoverer`, `EquilibriumStressRecoverer`, `outer_ply_stress_strain`, `ply_failure_field` and layered solids. The static solve accepted a profile before, but stress recovery raised. Load cases with profiles combine; `apply_operating_temperature` uses the mean through the thickness; the CalculiX and Nastran decks refuse a profile. Two layers of one metal with one heated match the hand solution to 1e-6. Results with a `HygrothermalState` are unchanged (#229, closes #228).
- **Every directory of the package lists the names it offers, and the package imports through those lists.** The 13 directories without an `__all__` have one, imports past a directory's `__all__` fall from 271 to 3, and laminate_constitutive_model is imported from its top level only. That needs laminate-constitutive-model 0.14.0, now the lowest version accepted and the pinned one (0.10.0 and 0.12.0 before). **New public name: `shell_fem.structured_mesh`** meshes any surface given as `point(s, t)`, open or closed into a tube; it was the private `_structured`, which still works at its old path, with a `DeprecationWarning`, until 0.4.0. No module moves, no public name is removed and no result changes (#225, closes #224).
- **laminate_constitutive_model's names are deprecated as names of `shell_fem`.** The 102 names shell-fem passed on (`Laminate`, `Ply`, `CLPTModel`, `FSDTModel`, `create_default_library` and the rest of `shell_fem.__deprecated__`) still work with a `DeprecationWarning` until 0.4.0; import them from `laminate_constitutive_model`. `apply_operating_temperature` is shell-fem's own and stays (#223).
- **The public names are written out, and the suite's shared script checks them (guidelines decision G-0031).** `shell_fem.__all__` is a list by hand, not computed from what the package imports. `tests/golden/public-api.json` records every public name and every name an inner directory's `__all__` lists; removing or changing one needs the `breaking` or `internal-breaking` label. `tests/golden/doors.txt` lists the imports that still go past a directory's `__all__`, and only shrinks. The package's own snapshot script and test are gone (#223).
- **Two examples: a ring buckling under external pressure (47) and a whole blade on DKT triangles (48).** Six elements put the follower buckling pressure of a thin ring within 0.2% of 3EI/R³ and the dead one within 0.2% of 4EI/R³ (symmetry on a quarter) or 36/11 EI/R³ (held at three points), and the buckled ring follows the elastica to contact (5.243 against 5.247). The Example 29 blade on `tri3_dkt` is within 0.5% of curved Quad8 in flap and twist, 1 to 5% stiff in edgewise bending, and its buckling factor on coarse meshes depends on which way the quads are cut, because DKT's shear buckling load does (V4, V6, U7). No library code changes (#217, closes #214).
- **Blade examples name the kernel's wall labels and use its default trailing edge.** Examples 20, 21, 24, 29, 34 and 36 no longer give `build` a laminate per wall kind (deprecated, removed in 0.4.0). Examples 20, 21 and 29, and 30, 31 and 32 which use Example 29's blade, move from the pinched to the medial trailing edge; `blade(trailing_edge="pinch")` in Example 29 keeps the old one. **What moves**, from the trailing edge alone: at most 0.2% in tip flap deflection, 0.4% in twist, 0.9% in the small ULS edge deflection and 0.2% in section stiffness, ply failure index and buckling factor. The tables of 29 to 32, V6, V7 and V8 are regenerated, so they also pick up earlier changes to the elements and the kernel that had not reached them. Example 24's bond takes its two sides by the same rule as `build` (the bottom skin turned over, its angles negated); it was not rerun here. Examples 34 and 36 stay on the pinched edge because isogeometric blades leave the bond out, and 35 because its stored runs take five hours (#221, closes #207).
- **Blade models take the kernel's default (medial) trailing edge.** `KernelMeshBladeBuilder.build` and `build_layered` press the two skins' stacks into the `trailing_edge_bond`, every ply kept and scaled to the bond's thickness, each skin on its own face with the far side's angles negated. Skins ahead of the bond whose room, from the mould line to the mid-line, is less than their stack are pressed into it with their outer face kept, so the trailing edge's material is counted once (this part reads the kernel's section, so it needs the builder's `geometry`). It is the section model's rule. On a 1 m NACA 0024 with 12 mm skins the area, centroid and edgewise second moment are within 0.2% of the kernel's exact solid section; whole skins read 1.4% high edgewise. Meshes with a pinched trailing edge are unchanged; `exclude=("trailing_edge_bond",)` leaves the bond out (#212, closes #160).
- Example 39 gives each of its worker processes one maths thread. Its full run took 64 minutes on GitHub's runners and once hit the 90-minute limit; a sample of its cases on four cores drops from 27 s to 12 s, with the same results (#210, closes #209).
- **Example 24 builds on the kernel's medial trailing edge and keeps the true profile (EX-004).** `examples/_shared/iea15mw.py`'s `build_segment` takes `trailing_edge="medial"` by default: the blunt and flatback trailing edges stay open, the kernel's `trailing_edge_closure` takes PreComp's trailing-edge web laminate and its `trailing_edge_bond` both sides' laminae pressed into its thickness. `airfoil(st, te_close=)` closes gaps under 1% of the chord only for the pinched trailing edge; it had thinned blunt profiles over their last 10% of chord. Example 25 asks for the pinched trailing edge by name and is unchanged. No library code changes (#205, closes #204).
- **An element beside a ply drop takes its laminate from the station its thickness comes from (PR-001).** `KernelMeshBladeBuilder.build` and `build_layered` evaluate a laminate given as a function of `z` at the element's owning station (`ShellMesh.owner_z`), not at its centroid, which is mid-bay: a step between two stations gave an element one station's plies with the other's thickness and offset, raised as a thickness mismatch or, for a step in angle or material, not reported. **Laminates that vary with `z` are now read at the root station of each bay**; laminates that do not vary are unchanged, and no stored result moves. The drape-table test no longer ties between two table points (PR-002) (#206, closes #46 and #47).
- **Spinning structures vibrate about the shape the rotation gives them: `steady_state="nonlinear"` of `rotating_modes` and `campbell_diagram` (R12, V9, Example 46).** The steady state is found with the corotational elements and the centrifugal load where the structure has moved to, and the tangent stiffness, mass and Coriolis matrices are those of the deformed structure; `RotatingModes.steady_displacements` holds the shape. The default stays `"linear"`, which carries the steady stresses only, and its results do not change. A 5 mm plate at 45° to its plane of rotation, whose twisting mode reads 16% below CalculiX (`NLGEOM`) about the mesh, is within 0.5% about the deformed shape, and a strip coned by 30° is within 0.05% of an inextensible beam with unlimited rotations (22% about the mesh). `verification.rotating_benchmarks` gains `coned_beam_parameters` and `coned_strip`, and its plate takes a `thickness`. The API snapshot changes on purpose: `NewtonEquilibrium.run` accepts any `FollowerLoad`, of which `AssembleFollowerPressure` is one, so no call breaks (#213, closes #211).
- **CalculiX decks of several steps.** `CalculiXDeckWriter.write_steps` writes one deck with a static or buckling step per load case, none carrying over into the next, then a vibration step; `CalculiXResultReader.read_steps` reads the displacements, support reactions, mass, frequencies and buckling factors of every step into a `CalculiXSteps`. A whole-blade study no longer needs a writer of its own (G-0024). **Rotation goes to CalculiX as `CENTRIF` cards**, as gravity already went as `GRAV`, in place of the native elements' nodal forces and moments. Example 32's rotation case, which moves the tip by 10 µm, now differs from the native solver by 1.7% of its peak; its other cases, stresses and buckling factors do not move. The writer's documentation now gives the known error of CalculiX on walls that are both curved and offset, about t / 2R too stiff (#203).
- **Golden change: reference case R6 carries its glass wall under the tape (SO-005).** The taped elements of `verification.fibre_rule_cases` had the 2 mm carbon tape alone, because an element under a kernel `LayerExtent` reports the extents' layers and not the host's wall. The wall is now an extent as well. Example 45 and V12 are regenerated: on the cone the axial load extends the tube 284.1 µm (301.9 before) and twists it 57.0 µrad (151.1 before), and the torque twists it 0.965 mrad (1.040 before). The angles and the bare cylinder are unchanged. Found by comparing with anisotropic-section-model (#199).
- **Curved shell elements and isogeometric patches form their stiffness faster.** The strain rows of a curved element are worked out for all its nodes at once and once per integration point while its stiffness is formed (they were formed up to four times, node by node), cross products of single vectors no longer go through `np.cross`, and a B-spline basis keeps the values it has evaluated. No golden number moves and no test is removed; benchmark deflections agree with the old code within 2e-9 on thin (R/t = 1000) shells. V11's committed tables are regenerated from Example 39's saved results, which #171 had updated, and the docs workflow now fails when a committed table differs from what the build writes (#197, closes #196).
- **Vibration of prestressed and spinning structures: `vibration_modes(prestress=)`, `rotating_modes`, `campbell_diagram`; reference case R8 for the section model (V9, V12, Example 46).** `prestress` takes a static solution and adds the geometric stiffness of its stresses; past the buckling load the solve raises. `rotating_modes` solves the steady state of a structure spinning about a fixed axis (centrifugal load, and any loads that do not depend on the speed) and its modes in the spinning frame, with spin softening and Coriolis: complex modes, growth rates where a mode is unstable, and the sense of each mode's whirl. `campbell_diagram` runs many speeds on one assembly. Elements gain `gyroscopic_matrix` and `spin_softening_matrix`. A spinning ring is within 0.25% of the closed form (Bryan's split), a rotating strip within 0.14% of the rotating beam, a spinning cylinder within 0.4% of CalculiX with Coriolis, and the R8 box whirls, diverges between its two critical speeds and is stable above them as a shaft with two bending stiffnesses does. The steady state adds its stresses, not its displacements. Shells only. No existing result moves (#208, closes #140).
- **Golden change: CalculiX decks are in plane stress, so CalculiX no longer stiffens a wall whose thickness or offset changes between elements (SO-003).** `CalculiXDeckWriter` writes every material with nu13 = nu23 = 0. Shell theory never uses them, but CalculiX ties a node where neighbouring elements differ in thickness, offset or normal into a rigid knot, and with the material's own values the wall there, unable to change thickness, bent too stiffly: a plate whose elements alternate in thickness by 0.01% deflected 0.48 of plate theory (nu = 0.48), and now agrees within 0.02%. The native solver is unchanged. **What moves:** CalculiX's numbers only. The recorded plate (`tests/golden/calculix_plate.json`) moves by at most 0.21% of the peak in translations and 0.12% in ply stresses, and is recorded again; Example 36's spar-box twist gap to CalculiX falls from 1.9% to 1.3%, and Example 32's results move by less than 0.1%. Two more faults that stopped CalculiX are fixed: a model whose sections change from element to element and differ in layer count (`increase nk_`; the writer now repeats section cards so that ccx reserves enough room), and materials without strength data (`AttributeError`; the Nastran writer too) (#193, closes #192).
- **Golden change: curved shell elements have the right mass when the laminate is offset (SO-004).** The mass matrix of `quad8_curved`, `quad4_curved`, `tri6` and the MITC curved elements took their global DOFs as the wall's own axes, so the through-thickness motion went along global z: a clamped plate offset by five times its thickness gave 8.37, 52.3 and 56.7 Hz lying in the xy plane and 8.20, 44.1 and 51.0 Hz turned into the xz plane. The mass now comes from the displacement field of the strain operators in the frame of each integration point, and is the same in every attitude. The strip-heave added mass had the same fault and now acts along the wall's normal. **What moves:** natural frequencies on curved elements, by a large amount only where the laminate is offset or added mass is on; on Example 38's centred walls by at most 0.04% (its `results.json` holds the new values for the curved elements; the figure is unchanged to the eye and not redrawn). Flat elements, statics and buckling are unchanged (#195, closes #194).
- **Example 49: vibration in water, and how far the strip added mass can be trusted (V9, U7).** With bem's flat-plate coefficient, `StripHeaveAddedMass` reads the first two bending frequencies of a cantilever plate ten chords long 4 to 5% below a potential-flow solution and those of a square one 25 to 31% below; on Lindholm's square steel plate it is 14 to 36% below the five measured frequencies. First twist reads 30 to 35% low at any length, because a uniform density has 8/3 of the water's pitch inertia; 3/8 of the density corrects it. On a closed section both skins carry the density, so it has to be halved, and the side walls still add mass edgewise. bem v0.3.0 is pinned in `requirements/suite.txt` for the example only. No library code changes (#219, closes #218).
- `StripHeaveAddedMass(areal_density=...)` takes the added mass coefficient from the caller. **Deprecated**, removed in 0.4.0: `StripHeaveAddedMass(rho_fluid, chord)`, `strip_heave_added_mass_per_length` and `strip_heave_areal_density`, which compute the flat-plate formula here; bem owns the water loads. Results are unchanged (#216).
- CI: moves the shared test workflow to guidelines 2df95cc (decision G-0030, samhughes-fea/repository-guidelines#78), which carries the geometry kernel's CI speed-ups: one maths thread per pytest worker, better balanced workers, Python 3.11 before a merge and the other versions nightly, coverage on full runs only. `tests/slow_tests.txt` lists the tests of over about 5 s, measured on GitHub's runners with the new settings; a pull request leaves them out, and `main`, the nightly run and the label `full-ci` run them. A new test checks that every listed test exists. (#191)
- Results computed from private blade data leave the repository (guidelines decision G-0026): the figures of examples 24 and 25 and the computed values in their READMEs, V6, V7 and U7. The scripts draw them git-ignored, and find the data again where a checkout keeps it under `wind/` (#202).
- CI: tests run on the shared test workflow (`tests.yml` calls the guidelines' `reusable-tests.yml`): lint and type check, the suite on 3.11 and 3.12, the wheel alone and the examples, with one required check, `tests / result`. A pull request leaves out the tests marked slow (13, over about 40 s each) and the slow examples listed in `examples/run_all.py` (`EXAMPLES_LANE=fast`); the examples run in 6 shards; Example 35, about 5 hours on one core, is run by hand and never in CI; `main`, the nightly run and the `full-ci` label run everything. The solver benchmark CLI, which only this repository needs, moves to `benchmarks.yml`, from the editable install and from the wheel alone. `requirements/lint.txt` pins NumPy for mypy (#76).
- Geometry kernel pin moved to v0.9.17, whose shell mesh takes the laminate frame E from the blade's reference axis tangent (kernel decision 0044). The bent-blade test of the 0-degree axis (`tests/test_blade_from_kernel_mesh.py`) now runs in CI; straight blades are unchanged (#187).
- **The blade's 0-degree axis on the kernel's mesh is the kernel's.** `BladeBuilder.from_shell_mesh(shell_mesh, geometry)` and `KernelMeshBladeBuilder` now default to `material_axis=None`: each skin and web element takes the blade's reference axis tangent at its span position (`implicit_geometry_kernel.mesh.axis_directions`, kernel decision 0044) and projects it, which gives the `e1` of the kernel's laminate frame E. The kernel's fibre angles (`layer_angles`, passed on by `build_layered`) are measured from that `e1`, so on a prebent or swept blade they are now applied from the right direction; the builder used to project a fixed `+z`. On a straight blade the axis is `+z` exactly and every model is unchanged, as it is on a kernel without the axis tangent (v0.9.16 and earlier) or with no `geometry`. A given `material_axis` is still one fixed direction. Ribs and the tip closure keep the section chord. API snapshot: the one default (#185).
- **Reference case R7 for the section model: a ply of a general anisotropic material (V12); laminate-constitutive-model pinned at 0.12.0.** `general_card` gives T300/5208 as the constitutive model's general 6 x 6 law (`AnisotropicProperties3D`), optionally turned about the ply normal, and `TUBE_WALLS["general"]` is the off-axis wall of R2 given as a material (`GENERAL_TURN`). Its laminate equals the off-axis one to round-off and the tube's tip motion under the four loads agrees to 2e-11. The pin moves from 0.8.0 to 0.12.0 (`requirements/suite.txt`; `pyproject.toml` asks for 0.10.0 or later); the API snapshot gains the names shell-fem passes on from the constitutive model and takes the wider signatures of those it already passed on; no name is removed (#184, closes #182).
- Example 27 runs to the end again: its locking figure names its three curved shells instead of looping over every entry of `LOCKING_PROBLEMS`, which had gained problems it has no axes for (`KeyError`). No result changes; D6 EX-003 (#189, closes #188).
- **Reference case R5 for the section model: stress near a clamp and at a ply drop (V12, Example 44).** `wall_state` reads the spanwise membrane force, moment, strain and curvature of a box wall at a fixed point; `box_clamp_stress` puts a tip shear force and a tip torque on the R1 box and reads the top wall at `CLAMP_STATIONS`; `box_ply_drop` gives the box a T300/5208 wall that loses its two inner plies at mid-span (`PLY_DROP_STACK`, `PLY_DROP`, `ply_drop_walls`) and pulls it. Shear lag leaves the middle of the wall at 0.823 of the beam's stress at the root; the clamped corner is singular and is read from 0.1 m out. Under torque the held warping puts an axial force of 0.185 of the shear flow in the corner, decaying over about one box width. The ply drop steps the wall's neutral plane, and the outer surface strains 1.63 and 0.60 times the uniform wall's either side of it. Interlaminar stresses at the ply ends stay with Example 22's solid detail. Example 44 writes `results.json` (#181, closes #180).
- Geometry kernel pin moved to v0.9.16, which carries fibre rules on layer extents and per-element layer angles (kernel decision 0051). The R6 reference case (`tests/test_fibre_rule_cases.py`) and the fibre-angle end-to-end test of `build_layered` now run in CI; they skipped on v0.9.15. The kernel's removals announced for 0.9.16 moved to 0.9.17 (#179).
- **Reference case R4 for the section model: heated and moisture-loaded closed tubes (V12, Example 43).** `TUBE_STATES` holds a 50 K rise, a 0.5% moisture uptake and a 50 K gradient through the wall; `tube_free_strain` and `tube_hygrothermal_theory` give the free state of a closed tube from its wall (extension, growth of the section and, for a free shear strain, twist), and `tube_hygrothermal` measures them on the shell with the distortion of the mid-span section. `tube_blade(flat=)` keeps the kernel's flat Quad4 facets and the aluminium wall carries an expansion coefficient (`ALPHA`). Extension and growth are within 0.5% of the free strains except where the clamp reaches (angle-ply extension 1.4% over; off-axis twist 1.2% under and its section distorted through the whole span). The case runs on flat facets, and the curved mesh agrees; it is where bug SO-002 was found. Example 43 writes `results.json` (#178, closes #176).
- **Reference case R3 for the section model: tapered and cored closed tubes (V12, Example 42).** The R2 tube gains a shape whose chord tapers linearly to half (`TUBE_VARIANTS["tapered"]`, `tube_geometry(taper=)`) and a sandwich wall of [0/90] carbon faces on 6 mm of PVC foam (`TUBE_WALLS["sandwich"]`, `SANDWICH`). `add_bredt_torque` follows the enclosed area along the span (`enclosed_area(blade, z)`; R2's numbers are unchanged) and `tube_beam_theory(taper=)` integrates the beam along the tapering section. All four tubes change by less than 0.07% on a mesh of twice the sections. The tapered aluminium shell is 1.2% and 2.3% stiffer in bending than the stationwise beam (the inclined walls carry part of the shear) and within 0.5% in extension and torsion. Example 42 writes `results.json` (#175, closes #174).
- **Reference case R2 for the section model: curved and pretwisted closed tubes (V12, Example 41).** `section_reference_cases` gains a single-cell elliptical tube from the geometry kernel (`tube_geometry`, `tube_blade`), straight, pretwisted by 30°, curved and both, with aluminium, [0/90]s, [45/−45]s and [20]4 walls, under a uniform force along each axis and a uniform torque; `tube_response` gives the tip translation and twist of each, sixteen numbers per tube. The torque goes on as the Bredt shear flow (`add_bredt_torque`, with `enclosed_area`), because the blade loads' sectional torque ovalises an elliptical tube without ribs (53% more twist). The straight aluminium tube is within 0.25% of beam theory in bending and extension and 1.5% in torsion (`tube_beam_theory`), and a mesh of twice the sections changes the direct terms by less than 0.01%. Pretwist raises the twist under torque by 14% to 99% depending on the wall, as the square of the twist rate and not at all on a circular tube. Example 41 writes `results.json` (#173, closes #172).
- **Golden change: a heated tube on the curved shell elements no longer changes shape (SO-002).** The curved elements' bending and transverse shear strains took the whole displacement gradient into their director terms (d,a . u,b and d . u,a), so a uniform stretch of a curved surface bent it by b eps: a free heated 2-to-1 elliptical tube on curved Quad8 grew 0.85 and 1.61 alpha dT along its two axes where it should grow alpha dT in every direction. The director terms now see the gradient without its membrane stretch, which makes the bending strain the modified one of Koiter and of Budiansky and Sanders (R3 §3.1), zero for rigid motions and uniform dilations; the hygrothermal load of the selective elements is split between their two rules as their stiffness is. A free heated ellipse now expands exactly (round-off) on `quad8_curved`, `quad4_curved`, `quad4_mitc4p` and `tri3_mitc3p`; `quad9_mitc9`, `quad8_mitc9` and `tri6` converge to it with the mesh. **What moves:** thermal results on every curved element where the curvature varies (on a circle only slightly), and mechanical results by order (t/R)^2: under 0.03% on Scordelis-Lo, the pinched cylinder and hemisphere and the hyperboloid for every curved element, under 0.006% on the tube bending, torsion and rotation checks, and the pressurised tube of V12 moves onto pR^2/(Et) (ratio 1.002 to 1.000; its test tightens to 2e-4). Example 39's `results.json` and figure are regenerated (coverage is unchanged; the curved elements' ratios move by at most 0.16%, and the Reissner-Mindlin references, a 48 × 48 curved Quad8, by up to 0.6% at R/t = 10, so the isogeometric Reissner-Mindlin row's doubly curved cell reads 0.994 where it read 0.999) and Example 40's tube row updated. Flat elements are unchanged. New tests in `test_hygrothermal.py`; D6 SO-002 is fixed (#171, closes #155).
- **The flat DKQ blade's buckling factor on a finer mesh ladder (Example 36).** `--buckling-ladder` runs the ULS buckling factor alone on kernel meshes of h = 0.035 and 0.025 m: 1.647 and 1.631 (136,038 and 264,660 DOFs), after 1.770 and 1.670 at 0.1 and 0.05 m, against 1.585 on curved Quad8. The factor falls with every mesh and is 2.9% above Quad8 at the finest; its extrapolated value depends on the size measure (1.575 to 1.622) and brackets Quad8's. The README and V6 give the table. No library code changes (#159, closes #158).
- **SO-001 closed, not a defect: `tri3_mitc3p` is the published MITC3+, and the published pinched cylinder column is out of reach of that element.** `shell_fem.verification.mitc3_plus_continuum` is a second MITC3+ that shares no code with shell-fem's: the 3D continuum shell of Lee, Lee and Bathe (2014) with five unknowns per node, the corner rotations on f_i = h_i - f4/3, two Gauss points through the thickness and no shear correction factor. Its single-element eigenvalues equal those of Lee, Jeon, Lee and Bathe (2015, Table 2) to five digits, as do `tri3_mitc3p`'s from the new `MITC3PlusShellElement.uncondensed_stiffness_matrix()` (the matrix before condensation, in the paper's basis), and the two condensed matrices agree to 1e-6. It reproduces the plate tables of Ko, Lee, Lee and Bathe (2017) within 0.3% on diagonals alternating row by row (`continuum_square_plate`), and on their pinched cylinder (`continuum_pinched_cylinder`) it reads as `tri3_mitc3p` does, 0.35 to 0.38 at N = 4 on every split of the cells tried, against their 0.407. No element changes and no result moves. D6 (SO-001 not a defect), D7 (FD-035), V11 and D9 updated (#149, #170).
- D6 bug log: SO-002, a heated tube on the curved shell elements changing shape where its curvature varies (#155). It was filed as an issue but had no log entry. Docs only (#169).
- **Reference case R6 for the section model: a tube whose tape follows a geodesic rule (V12, Example 45).** `shell_fem.verification.fibre_rule_cases` builds a circular tube on the kernel's `0A-LC-0R` layout, with a glass [0/90]s wall and a carbon tape on its suction half. The tape is laid as a geodesic from mid-span (`structure.GeodesicFrom`, kernel decision 0051). The kernel evaluates the rule per element and `build_layered` passes the angle on. Checks: the bare cylinder against the thin tube's closed forms; on the cylinder, the rule against the constant angle (round-off); on the cone, every element's angle against Clairaut's relation (0.016°); and the cone's extension and twist over three meshes. Needs a kernel with fibre rules; the tests skip on v0.9.15 (#168).
- **Fibre angles from the kernel reach the ply book: `build_layered` passes `angles=`.** Where the kernel's shell mesh carries `layer_angles` (a ply book's fibre rules, evaluated by the kernel on the surface: kernel decision 0051), `KernelMeshBladeBuilder.build_layered` calls `laminate_for(keys, thicknesses, z, angles=angles)`, one angle per layer in radians about the element normal from the kernel's laminate frame E's `e1`, NaN where a layer has no rule. Elements with the same stack and angles still share one call. A mesh without angles is called as before, so existing callers are unchanged; shell-fem never evaluates a rule or converts an angle (SCOPE.md). This is the shell-fem side of reference case R6 (Refs #117, #162).
- **Tests and examples ask for the pinched trailing edge by name.** implicit-geometry-kernel 0.9.15 makes `trailing_edge="medial"` the default of `BladeGeometry`; a blade model does not take the medial mesh's bond yet (#160), so every `BladeGeometry(...)` in the tests and examples now passes `trailing_edge="pinch"`, which builds the same mesh on 0.9.14 and 0.9.15. No result changes. (#161)
- **Reference case R1 for the section model: short cantilever boxes (V12, Example 40).** `shell_fem.verification.section_reference_cases` builds a rectangular aluminium box (0.4 × 0.2 m, 8 mm walls, 1.2 m long) as a blade mesh (`box_blade`) and runs it under gravity, rotation and internal pressure on Quad8, with the grid convergence index of three meshes (`box_convergence`), plus a pressurised circular tube against pR²/(Et) (within 0.2%). The box cases are converged within 0.03%. Gravity is 5% above the Timoshenko beam through shear lag (0.05% on a box four times as long) and rotation 2.3% below the rotating bar through Poisson's ratio (equal at ν = 0); the pressure bulge has no closed form and its Richardson limit is recorded (`BOX_PRESSURE_BULGE`). Section motion is read at the corners (`corner_translation`). New V12 page and Example 40 with `results.json` (#157, closes #156).
- **DKT and DKQ are in the curvature matrix (V11, Example 39).** `tri3_dkt` and `quad4_dkq`, flat facets with the thin-plate section, run every problem at R/t = 10, 100 and 1000 on regular and distorted meshes of 8, 16 and 32 a side against the Kirchhoff-Love converged solution. DKQ covers flat, singly curved and doubly curved shells within 1% on the fine mesh and reads 1.006 on the thin pinched cylinder (MITC4+ on the same nodes: 0.90). DKT covers flat and doubly curved shells; on the thin Scordelis-Lo roof its constant-strain membrane reads 0.87. Coarse thin DKQ meshes overshoot the roof (1.29 at 8 × 8). `CLAIMS` gains both rows; `run_entry` gives the discrete Kirchhoff elements `CLPTModel`; Example 39's `--only` takes several keys. Example 39's `results.json`, README and figure gain the rows (its subject gained two elements; every other run is unchanged) (#154, closes #153).
- **`ModelChecker` warns of an untied Tri6 on a thin shell, and the tied Tri6 is in the curvature matrix.** An element built with `tying="none"` on a model whose span/thickness is above `untied_slenderness` (100) gets the warning `untied_shear_locking`: it locks in transverse shear there (0.64 on the plate and 0.12 on the hemisphere at a/t = 1000, V11) and is kept for parity with OpenSG. V11 and Example 39 gain the row `tri6_tied`, the default `tri6` on the untied element's meshes: it covers flat and doubly curved shells (0.999 and 0.992 on the fine mesh) and reads 0.85 on the thin pinched cylinder. Example 39's `results.json`, README and figure gain the row (its subject gained an element; every other run is unchanged). The API snapshot gains `ModelChecker(untied_slenderness=)` (#152, closes #151).
- **Why MITC4+ and MITC3+ are slow on the thin pinched cylinder: `shell_fem.verification.thin_shell_convergence` and `pinched_cylinder(grading=)`.** At R/t = 1000 on uniform meshes of 8 to 128 a side `quad4_mitc4p` reads 0.366, 0.693, 0.893, 0.971 and 0.993 and `tri3_mitc3p` 0.338, 0.676, 0.868, 0.954 and 0.986, with the observed order rising to 2: they converge and do not lock, and the uniform mesh does not resolve the dimple under the load (about √(Rt) wide). `grading=2` draws the mesh toward the load and gives 0.984 and 0.976 at 32 × 32 at second order from the coarsest mesh. Beside the values of Ko, Lee, Lee and Bathe (2017) at R/t = 100 the quads agree within 0.3% on the cylinder and the Scordelis-Lo roof; the published MITC4+ also carries an in-plane membrane improvement that `quad4_mitc4p` (and OpenSG's element) does not, and is matched on these flat-faceted meshes by `quad4_curved` with its default incompatible membrane. `tri3_mitc3p` agrees on the roof and is 1 to 6% low on the cylinder, logged as SO-001 (#149). No element changes. New: `convergence_ladder`, `observed_orders`, `published_comparison`, `PUBLISHED`, `COUNTERPART`; V11 gains the section (#150, closes #148).
- **The isogeometric Reissner-Mindlin patch is in the curvature matrix (V11, Example 39).** `"iga3_rm"` runs the plate, the Scordelis-Lo roof, the pinched cylinder, the pinched hemisphere and both hyperboloids at R/t = 10, 100 and 1000 on regular and distorted parametrisations at 8, 16 and 32 spans, against the Reissner-Mindlin converged solution. It covers flat, singly curved and doubly curved shells: every fine run is within 0.7%, and on the thin pinched cylinder it reads 0.85, 0.965 and 1.006 where the Kirchhoff-Love patch reads 0.63, 0.896 and 0.986. `CLAIMS` gains the row, which the docs build checks. Example 39's `results.json`, README and figure gain the row (its subject gained an element; every other run is unchanged) (#147, closes #146).
- **Joined isogeometric Reissner-Mindlin patches and the blade: `ReissnerMindlinShell`, `KernelBladeReissnerMindlinShell`.** Reissner-Mindlin patches carry global rotations, so a matched seam merges its control points' displacements and rotations and holds the angle exactly at smooth seams, kinks and T-junctions, with no penalty (R5 §3.2). A four-patch tube is within 1% of Timoshenko beam theory in bending and 0.1% in torsion, a kinked box within 1% of Bredt, and a T-junction keeps exactly six rigid modes. `KernelBladeReissnerMindlinShell` is `KernelBladeShell` on these patches: on the blade of Example 34 its tip twist is within 0.3% of the curved Quad8 mesh (0.4493° against 0.4506°, 10,074 DOFs against 51,948), where the Kirchhoff-Love blade is 1.5% below, which confirms that gap as the transverse shear through the offset spar caps; bending agrees within 0.03%. Example 34 runs both theories (README and figure regenerated, since its subject gained the second theory). `KirchhoffLoveShell` now refuses patches of the other theory and its solution classes are set by `patch_class`, `solution_class` and `dofs_per_control`. The API snapshot gains the three classes and those attributes (new, nothing removed) (#145, closes #144).
- **The isogeometric Reissner-Mindlin patch no longer locks: `shear="projected"` and `membrane="projected"`, the defaults.** The covariant transverse shear strains are L2-projected on reduced spline spaces (gam_s on degree (p-1, p), gam_t on (p, p-1)) and the membrane strains on those of the Kirchhoff-Love patch, a B-bar method (R5 §3.3, eq. R5.6). At R/t = 1000 on 8 × 8 spans of degree 3 the pinched hemisphere reads 0.991 (0.70 in the displacement form; 0.93 and 0.74 with either projection alone), the Scordelis-Lo roof 1.000 and the pinched cylinder 0.85 (0.97 on 16 × 16); the thin plate (a/t = 1000) is within 0.02% on 4 × 4 spans (0.88 before). Exactly six rigid-body modes are kept at degrees 2 to 4, flat and doubly curved. `"standard"` gives the displacement form of either strain. New: `ReissnerMindlinPatch(membrane=, shear=)`, `shear_strains`; `resultants` uses the projected strains, so the shear force of a thin cantilever is uniform to 1e-6. The API snapshot gains these (new, nothing removed) (#143, closes #142).
- **Isogeometric Reissner-Mindlin patch: `ReissnerMindlinPatch` (`"iga3_rm"` in the benchmarks).** The shear-deformable counterpart of `KirchhoffLovePatch`: three displacements and three global rotations at each control point on the same spline, the exact surface normal as director at every quadrature point, the laminate's first-order section (A, B, D and transverse shear) and a drilling penalty on the rotation about the normal (R5 §3.3). `fix` takes `"rx"`, `"ry"` and `"rz"`, `clamp` holds all six unknowns and `symmetry` the two rotations out of the plane; `add_point_moment` loads a rotation; `ReissnerMindlinSolution` gives `rotation` and the shear forces with `resultants`. It keeps exactly six rigid-body modes on a doubly curved patch, matches the FSDT Navier plate within 1e-4 at a/t = 10 and 100 on 16 × 16 spans and reads 0.996 on Scordelis-Lo and 0.992 on the pinched hemisphere. This is the displacement form: it locks on thin shells at coarse spans (hemisphere 0.70 at 8 × 8, R/t = 1000) until the projection of the next step. The benchmark names `"iga<p>_rm"` run it on the obstacle course; `simply_supported_plate` holds the hard support's rotations for it and compares with the FSDT series. The API snapshot gains the two classes, `iga_shear_deformable` and `KirchhoffLovePatch.dofs_per_control` (new, nothing removed) (#139, closes #138).
- `BladeMesh.section` imports the kernel's mesh probe as `probe_mesh` when the kernel has it (kernel 0.9.15 renames `mesh.probe`, which then warns until 0.9.16), else as `probe`; no change on the pinned v0.9.14 (#136).
- **The curvature matrix: V11 and Example 39.** Every MITC element (MITC4+, MITC3+, MITC9 on 8 and 9 nodes, the untied Tri6) and the isogeometric Kirchhoff-Love patch run a flat plate, two singly curved shells (Scordelis-Lo, pinched cylinder) and three doubly curved ones (pinched hemisphere, hyperboloid free and clamped) at R/t = 10, 100 and 1000, on regular and distorted meshes, at three densities, each against the converged solution of its own theory, beside OpenSG on flat elements. `quad9_mitc9` and the patch cover all three curvatures within 5% on their fine meshes; `quad4_mitc4p`, `tri3_mitc3p` and `quad8_mitc9` cover flat and doubly curved shells (the thin pinched cylinder converges slowly); the untied Tri6 locks in shear past a/t = 100. New: `shell_fem.verification.curvature_matrix` (with `CLAIMS`, which the docs build checks against the saved results), `simply_supported_plate` and `navier_plate_centre` (Navier, CLPT or FSDT), the isogeometric `hyperboloid` and `simply_supported_plate`, `distortion=` on the isogeometric benchmarks (a shifted parametrisation that keeps parameter lines normal to the edges), and `KirchhoffLoveSolution.external_work`. `docs/_ext/example_results.py` writes V11's tables from the example's `results.json` (#135, closes #134).
- **MITC9: `quad9_mitc9` (`MITC9ShellElement`, a new 9-node curved Lagrange quad) and `quad8_mitc9` (`MITC9Quad8ShellElement`); the untied Tri6 (`tri6`, `tying="none"`).** MITC9 ties the covariant shear (12 points) and the covariant membrane strains and curvatures (e_rr, e_ss at 6 points, e_rs at 4) after Bucalem and Bathe (1993), 3 × 3 Gauss points (R3 §3.2a). On flat elements all three equal OpenSG's to round-off (V10). On a regular 4 × 4 at R/t = 1000 the 9-node MITC9 holds the pinched hemisphere at 0.996 and the free hyperboloid at 0.981 (curved Quad8: 0.34 and 0.53); the 8-node tying locks more than the selective curved Quad8 and is kept for parity only (V3, U8). The structured builders take both names (with centre nodes for the 9-node quad). The API snapshot gains the two classes and `Tri6ShellElement(tying=)` (#133, closes #132).
- **MITC3+: `tri3_mitc3p` (`MITC3PlusShellElement`).** The linear triangle of Lee, Lee and Bathe (2014) on the curved director base: rotations enriched with the cubic bubble on two tangent amplitudes, condensed out; transverse shear of corner and bubble columns tied at points A to F (d = 1e-4); 7-point rule (R3 §3.3b). On a flat triangle it equals OpenSG's MITC3+ to round-off in any orientation (V10). At R/t = 1000 on 8 × 8 it lifts the thin pinched hemisphere from 0.033 (MITC3) to 0.995 and the free hyperboloid from 0.027 to 0.983, on distorted meshes too (V3). The structured builders take `"tri3_mitc3p"` with the exact surface's normals as directors. The API snapshot gains `MITC3PlusShellElement` (#133, closes #131).
- **MITC4+: `quad4_mitc4p` (`MITC4PlusShellElement`), or `membrane="mitc4+"` on `quad4_curved`.** The curved MITC4 quad with the assumed membrane strains of Ko, Lee and Bathe (2017): covariant e_rr, e_ss and e_rs tied at the edge midpoints and the centre and interpolated with the element's distortion coefficients (R3 §3.3a). On a flat element it is the bilinear membrane and equals OpenSG's MITC4+ to round-off (V10); on warped quads it removes the membrane locking of thin bending-dominated shells: at R/t = 1000 on a distorted 8 × 8 mesh the pinched hemisphere reads 1.006 against 0.677 with the bilinear membrane, and the free hyperboloid 0.996 against 0.858 (V3). The curved benchmarks take `distortion=` (interior nodes moved off the grid lines, `_structured(distortion=)`, `CylindricalPanelBuilder.distortion`), and `hyperboloid` adds Lee and Bathe's doubly curved shell of negative Gaussian curvature, clamped and free, to the obstacle course and `locking_sweep`. The structured builders take `"quad4_mitc4p"`. The API snapshot gains `MITC4PlusShellElement`, `hyperboloid` and the `distortion` field (new, nothing removed) (#126, closes #125).
- The geometry kernel is pinned at its v0.9.13 release (`requirements/geometry.txt`; was v0.9.12). 0.9.13 adds the section jet's regions and wall-gauge rates and deprecates `section_normal_at` and `cut_layer_assignment` (removed in 0.9.14), which this package does not call. The floor is unchanged (#128).
- **The shell elements are checked against OpenSG's MITC elements, one element at a time: V10.** `shell_fem.verification.opensg_elements` builds the stiffness of OpenSG's (2.4.0) MITC3+, MITC4+, MITC9 or Tri6 shell element from its own operator functions on a shell-fem element's nodes and wall law, and `compare_with_opensg` sets the two matrices side by side (membrane and plate blocks, zero modes, constant-strain energies). Quad4 with `membrane="standard"` equals MITC4+ to round-off on flat elements in any orientation; the default Quad4 differs only in its incompatible membrane modes; Tri3 and Tri6 share OpenSG's membranes, and Quad8 is 2% (membrane) and 7% (plate) from MITC9. The tests are marked `external` and need the new `opensg` extra. D9 gains the plan to offer the whole MITC family, curved for doubly curved shells (#123, closes #122).
- The geometry kernel is pinned at its v0.9.12 release (was commit 8ee44c8 on its main) in `requirements/geometry.txt`, and the `blade` extra asks for `implicit-geometry-kernel>=0.9.12`: v0.9.12 is the first release with `mesh.probe` and `mesh.layer_intervals`, which the blade sections read.
- **Blade sections come from the geometry kernel's mesh probe; laminates no longer fall back to the wall kind.** `BladeMesh.section(z)` (or `section(origin=..., normal=...)` for any plane) returns the kernel probe's section (`implicit_geometry_kernel.mesh.probe`, kernel decision 0041): one segment per skin or web element the plane crosses, with the edge and weight of each end, so `interpolate` reads a nodal field anywhere along the span and `node_weights` spreads a contour integral onto the edge nodes. At a mesh station `.nodes` are the station's skin and web nodes, the mid-side nodes on its curved edges, and the nodes of a rib or tip closure there (by the kernel's owning station). `section_nodes`, the `root` and `tip` node sets, `beam_section_properties` (its stiffness weights now integrate Et along the probe's segments) and `BladeStaticRunner`'s section loads and deflections (new `cut_nodes` of `SectionLoadIntegrator`, `SectionLoadIntegrator.from_blade`, `station_nodes` of `deflection_profile`) all read sections this way: no node is found by its distance from a station on a kernel mesh. Every station's node set equals the old search's and the beam 6 × 6 is unchanged to 1e-14 on flat and curved meshes. A capped stack's offset is the mid-plane of the kernel's layer intervals (`mesh.layer_intervals`, decision 0036). Deprecated, removed in 0.4.0: `build` finding a laminate by wall kind (`{"skin": ..., "cap": ..., "web": ..., "rib": ...}`; name the kernel's wall labels or bind layer keys with `build_layered`) and `section_nodes(tol=)`. The tests bind by label; the examples move in a follow-up. The kernel pin moves to the commit with the probe (#119, closes #118).
- `tests/test_kernel_layered.py` checks a layered skin element's outer face against the geometry kernel's corrected cap offset (its BG-091 fix: the skin keeps its gauge and the stack's outer face is half the gauge outside the nodes), which fails the kernel's shell-fem consumer check on kernel main. The outer-face check is skipped on kernels without the fix (0.9.11 and older, so on the pinned v0.9.9) until the pin moves; every element's laminate offset is still checked against `-eccentricity` (#114).
- **Free vibration is checked: Example 38 and V9.** Every shell element's first six frequencies against Leissa's simply supported, clamped and cantilever square plates, a Navier [0/90]s plate and a simply supported cylinder (Sanders' equations), with consistent and lumped mass and the convergence rate. The quadratic elements are within 0.35% of the closed forms and the clamped plate at 16 × 16, DKT and DKQ within 0.9% at 32 × 32 (the cantilever reads 0.6–0.9% low for every element: Leissa's Ritz values are upper bounds). New: `vibration_modes(..., mass="lumped")` (HRZ lumping, `processing.vibration.hrz_lumped`, `AssembleMassMatrix(matrix=...)`; consistent stays the default), `shell_fem.verification.vibration_benchmarks`, R12 and V9. V9's table is written from the example's `results.json` at each docs build by `docs/_ext/example_results.py`, and a row outside its tolerance fails the build. The API snapshot gains the `mass` argument (#111).
- **Per-element laminates from the kernel's layers: `KernelMeshBladeBuilder.build_layered(laminate_for, kinematics)`.** `laminate_for(keys, thicknesses, z)` is called with each element's own layer keys and thicknesses, innermost first (the kernel's layer extents, decision 0028 there), at its centroid; the stack it returns is offset by the mesh eccentricity, checked against the summed layer thicknesses (`thickness_tol`, `None` to skip), and called once per distinct set of arguments. A ply book binds here without shell-fem importing one. Pins move to the geometry kernel v0.9.9 and the constitutive model v0.8.0 (floors in `pyproject.toml` too). The constitutive model's names shell-fem re-exports change with it: `MaterialCard` takes `strength=None`, `TsaiWuCriterion()` defaults to `interaction="tsai-wu"` (it was `"hoffman"`), and new names such as `FirstPlyFailure` and `EngineeringConstants` are re-exported; the API snapshot is updated for them.
- **Example 35's blade collapse load converges: 1.280 × ULS.** The convergence study is a web-refined ladder (webs 4, 6 and 9 elements deep through kernel sub-partition lines, span stations at web depth / n through the collapse zone): 1.305, 1.281, 1.280, the two finest 0.1% apart, against the plan's 3% (roadmap D9 met). Example 30's whole-blade ladder, kept as the record, refined the webs only 2, 3 and 4 deep and its two finest differed by 4.6%. The GCI now caps the observed order at 2, which puts that ladder's extrapolation at 1.261 (was 1.283 at order 2.9). Every other number reproduced; README, V5 and figure regenerated (EX-001, #107).
- **The geometry kernel is optional: the `blade` extra.** shell-fem imported it at package import only to re-export `Airfoil` and `Station`; every other use was already inside the kernel-mesh calls. A workflow that needs shell elements on its own meshes now installs the constitutive model alone; `tests/test_import_boundary.py` imports every module with the kernel blocked. `shell_fem.Airfoil` and `shell_fem.Station` are deprecated (import them from `implicit_geometry_kernel`; removed in 0.4.0) and leave `__all__` and the API snapshot. `KernelMeshBladeBuilder` no longer falls back to a `region` field for meshes without the kernel's `name`: no kernel mesh lacks it, and `src/` names no downstream project (#105).
- **External solvers follow the shared V&V standard.** The CalculiX and Nastran adapters stay here as local verification (the deprecation of #71 is withdrawn). Importing `shell_fem` no longer loads them: the backend names are re-exported and loaded on first use. `KernelResult.program_version` carries the version the program reported; `ProcessRunner` starts the program in its own process group and kills the whole group on timeout. `solve_kernel_pcomp` returns its own `PcompCaseResult`, so the native solve no longer touches the backends. `tests/golden/calculix_plate.json` records CalculiX's numbers for the example 07 plate, with provenance, written by `scripts/record_calculix_reference.py`; `tests/test_recorded_references.py` checks the native solver against them without CalculiX. The `slow`, `private_data` and `external` markers are registered with `--strict-markers`, and the CalculiX tests are marked `external`. `SCOPE.md` states the repository type. The API snapshot gains `PcompCaseResult` and `KernelResult.program_version` (new, nothing removed) (#77).
- Documentation: Example 36 and V7 give the cause of CalculiX's 2.3% lower blade twist: the 4 mm spar-cap offset at CalculiX's rigid knots where the webs meet the caps (within 0.1% under pure torque with the caps centred), not the open tip; Example 32's 0.5% fits every node of the tip section, which the closure holds rigid. Logged as EX-002 in the D6 bug log (#103).
- Example 30: the Quad4 ladder runs on the kernel's partition mesher (`h=0.2/k`, fixed span stations), since kernel v0.9.9 removes the ruled-strip mesher and its `n_span`/`n_chord` sizing; Example 29's `blade()` takes `h` and other mesh options only. The two ladders now agree on the deflections; README and figure regenerated (#99).
- **Text files are read and written as UTF-8 on every platform.** 50 `read_text`, `write_text` and `open` calls (deck writers, the CalculiX `.dat` reader, VTK and CSV writers, tests, examples, `docs/conf.py`) named no encoding, so on Windows the tests failed to decode UTF-8 source and files were written in cp1252; `tests/test_text_encoding.py` now fails on any text-mode call without one (PK-002, #97).
- `SCOPE.md`: laminates come from a ply book tool through laminate maps; ply books and design load cases are out of scope (#80).
- Tests: a public-API snapshot. `tests/golden/api.json` holds every public name and signature, `tests/test_api_snapshot.py` fails when one is removed or changed without a deprecation, and `python scripts/snapshots.py --update` rewrites it after a deliberate change (#93).
- Tests: `test_import_boundary.py` also forbids `rotor_dynamics`, which sits in a higher layer of the suite (#93).
- A typing table in D3 (which subpackage is at which mypy level, and what is next). The root, `post_processing`, `processing`, `simulation_runner` and `verification` already passed level 2 and are now checked at it, so they cannot slip back (#93).
- Documentation: `ARCHITECTURE.md` at the root holds the architecture, as the guidelines' architecture standard asks, and D1 includes it; it now also states the layers inside the package and the two imports that still point up. `docs/decisions/` (D5) starts with two records of earlier choices: no progressive damage (0001) and the blade mesh comes from the geometry kernel (0002) (#92).
- Example 36 (plan v2 D3): the Example 29 blade's load cases on curved Quad8 (FSDT), CalculiX, flat DKQ facets and the isogeometric spline blade, open tip. Kirchhoff-Love deflections are within 1% of Quad8 in flap and twist (twist 0.5–0.8% lower, the transverse shear through the offset caps), cap fibre stress within 3%; flat DKQ's buckling factor is 1.67 at h = 0.05 m against 1.585. `BladeBuilder.from_shell_mesh(..., kirchhoff=True)` builds the kernel's linear mesh as `quad4_dkq` and `tri3_dkt`.
- Documentation: R4 and U7 record the shallow-shell DKT / DKQ experiment (plan v2 D2): a Marguerre rise off the facet, with the kernel's curvature tensor, did not halve flat DKQ's error on Scordelis-Lo and the hemisphere at 8 × 8 under any of three membrane couplings, so no shallow variant is kept (PR 83, closed).
- **`apply_operating_temperature` is shell-fem's own** (`shell_fem.pre_processing.property_library.temperature`,
  still `shell_fem.apply_operating_temperature`), built on the laminate model's `laminate_at_temperature`.
  It needs a mesh and a load case, so it belongs here; results are unchanged (checked against the
  laminate model's copy to 1e-12), and the laminate model can now deprecate its copy (#81, closes #57).
- Documentation: the joined isogeometric shell (`KirchhoffLoveShell`, `KernelBladeShell`) is in U8's element table and
  D7's feature log, and the spline blade's 1.4% stiffer tip twist (Example 34) is explained in R5, U7 and V6: it is the
  transverse shear Kirchhoff-Love leaves out, acting through the offset spar caps (0.14% with the caps centred) (#87).
- Documentation: `SCOPE.md` opens with the repository's type (tool) and its layer in the suite, as the guidelines' repository-types standard asks (#78).
- Labels follow the shared standard's single source: the `area:` labels come from this repository's scopes in the guidelines' `repos.yml`, so `.github/labels.yml` is removed; `label-sync` also runs weekly and deletes labels made by hand; the PR check asks for exactly one type label; the gap form sets `consumer-gap` (#74).
### Changed

- Kernel names are imported from the kernel's package doors, not from module paths below them, which kernel 0.9.15 marks internal: `PartitionPatch` from `implicit_geometry_kernel.blade`; `assign_sub_partitions`, `element_curvature` and `reference_frames` from `implicit_geometry_kernel.mesh`. The `blade` extra now asks for `implicit-geometry-kernel>=0.9.15`, the first release whose mesh door has `reference_frames` and `element_curvature`. No behaviour changes (#166).
- Geometry kernel pin moved to v0.9.15, which makes `trailing_edge="medial"` the default of `BladeGeometry` and deprecates the renamed and internal names of its API freeze (gone in 0.9.16). Tests and examples already ask for `trailing_edge="pinch"` by name (#161). (#164).
- Geometry kernel pin moved to v0.9.14, which removes `section_normal_at` and `cut_layer_assignment` (nothing here calls them) (#130).
- Shared standard re-pinned: AGENTS rules 14 (log a bug when you find it) and 15 (open an issue first) with the `conventional / bug-log` and `conventional / issue` checks; this repository's own rules now number from 16 (#90).
- **Sparse solves order the stiffness as a symmetric matrix.** `SparseLinearSolver` now defaults to minimum degree on Kᵀ+K with SuperLU's symmetric mode and a diagonal pivot threshold of 1e-3 (`ordering="MMD_AT_PLUS_A"`, `symmetric=True`, `diag_pivot_thresh=1e-3`), and the vibration eigensolve's shift-invert uses the same factorisation (`splu_stiffness`). The old default ordered KᵀK for an unsymmetric LU. On a 25,007-element blade shell (144,258 free DOF) the factor falls from 241 million to 80 million entries and from 56 s to 11 s, with the same residual (7e-11); at 0.04 m on the same blade the old factorisation needed more than 13 GB. With symmetric elimination the smallest/largest pivot ratio is not a mechanism test (9e-16 on the well-posed refined open-hole plate), so the singularity check compares each pivot with the diagonal entry it started from (1e-14, as before; a mechanism gives 8e-17). `SparseLinearSolver(ordering="MMD_ATA", symmetric=False)` keeps the old factorisation. (#75)
- Documentation: the shared rules block in `AGENTS.md` is the standard's current one (thirteen rules, with "commit as the owner"); this repository's own hard rules are renumbered from 14 (#79).

- **Documentation to the shared standard.** Each R document's implementation links into
  the API reference; V1 and V2 name the tests and tolerances that keep them in CI; the
  tutorial and U8's example run as doctests in the docs workflow; D8 is a tracker
  snapshot written from GitHub issues at each build (`scripts/tracker.py`);
  `CITATION.cff` is added and kept in the release steps; each subpackage has a short
  README; the README is a signpost to the manual, and the detail it held now lives in
  U3, U7, R1, V1, V2 and V7.

- The geometry extra pins implicit-geometry-kernel v0.9.8 (was v0.9.7).

### Added

- **Blade collapse (Example 35).** The Example 29 blade under ULS, from first-mode
  imperfections of 0.1, 0.5 and 1 skin thickness, traced to collapse with
  `ArcLengthRunner`. It collapses by shear-web buckling, not in the linear buckling
  mode: at 0.5 t the collapse load is 1.566, 1.369 and 1.309 on a three-level mesh ladder
  (extrapolated 1.283, GCI 2.5%) against linear buckling at 1.58. CalculiX NLGEOM agrees
  within 2% on displacements to 1.2 × ULS and within 5% on the load factor on the
  46k-DOF mesh. `ArcLengthRunner` takes `on_step` for progress reports (#88).

- **Follower pressure.** `AssembleFollowerPressure` integrates a pressure along the
  current normal on the current area of every shell element, with its unsymmetric load
  stiffness (finite-difference check to 1e-10), and both nonlinear runners take
  `pressure="follower"`. A ring under external follower pressure bifurcates at
  1.0002 × 3EI/R³, and a pressurised ring matches the membrane closed forms (#86).

- **Arc-length path following.** `ArcLengthRunner` traces a load path with Crisfield's
  cylindrical arc-length method (stage `ArcLengthEquilibrium`, Feng's predictor sign),
  through limit points, snap-through and snap-back, with arc control from the Newton
  iteration count. After each step the tangent's factorisation gives its determinant
  sign and negative pivots; `ArcLengthResults.critical_points` lists limit points
  (refined by a parabola) and bifurcations (refined by the eigenvalue nearest zero).
  The thin hinged roof (h = 6.35, Sze et al. Table 9d) follows the published path within
  0.8% and its first limit load within 0.3%; a perfect column reports a bifurcation at
  its linear buckling load (`hinged_roof_arc_length`, `path_distances`) (#85).

- **Imperfections from buckling modes.** `ModalImperfection` moves the nodes of a shell
  mesh by a weighted sum of linear buckling modes, scaled so the largest node offset is
  a fraction of the wall thickness (the local laminate thickness unless one is given),
  and rebuilds the elements there (nodal directors turn with the mode rotations).
  Weights are given or drawn from a seed; the `Imperfection` record lists modes, load
  factors, weights, scale and seed. `GeometricNonlinearRunner(imperfection=...)` solves
  the perturbed mesh and carries the record in its results. A first-mode imperfection on
  a compressed plate follows w/w0 = 1/(1 − P/Pcr) within 1.1% up to 0.8 Pcr (#82).

- **Joined isogeometric patches and the blade.** `KirchhoffLoveShell` couples
  `KirchhoffLovePatch` objects along shared edges: matched edge control points are
  merged and the angle across each seam is held by a penalty on the linearised rotation
  (Herrema et al. 2019), at smooth seams, kinks and web junctions alike; `connect()`
  finds the seams by geometry. `KernelBladeShell` builds a blade from the geometry
  kernel's partitions (skin runs, caps stacked at their eccentricity, webs). Example 34:
  on the Example 29 blade, 3,105 DOFs match the 54k-DOF curved Quad8 tip deflection
  within 0.1% flapwise and edgewise and the twist within 1.4%. (#66)
- **Geometrically nonlinear statics.** `GeometricNonlinearRunner` now solves large-displacement,
  small-strain statics by full Newton with load stepping (cut back on failure, grown after easy
  steps), under load control or displacement control (prescribed values scale with the load
  factor). Every shell element is element-independent corotational (`CorotationalShell`,
  `AssembleTangentSystem`): a best-fit frame carries it through large rotations, its linear
  stiffness acts on the rest, and the quadratic elements add second-order membrane strains. The
  tangent is consistent. `NonlinearStaticResults` holds each converged step (displacements,
  reactions, positions, nodal rotations) with `node_path` and `reaction_path`.
  `NewtonEquilibrium` runs instead of raising; `AssembleFollowerPressure` still raises.
  Hygrothermal and centrifugal loads, layered solids and enriched kinematics are rejected. (#51)
- **Example 33 and `verification.nonlinear_benchmarks`.** The Sze, Liu and Lo (2004) set: a
  cantilever rolled into a ring, a cantilever under an end force, a slit annular plate, a pinched
  hemisphere and a hinged roof through snap-through. Curved Quad8 is within 1.5% of every
  reference. (#51)

- **Locking-free membrane for the isogeometric patch.** `KirchhoffLovePatch` now
  L2-projects its covariant membrane strains on reduced spline spaces (e_ss on degree
  (p-1, p), e_tt on (p, p-1), e_st on (p-1, p-1)): a B-bar method that keeps exactly the
  rigid-body modes. At R/t = 1000 on 8 × 8 spans, degree 3, the hemisphere goes from 0.72
  to 0.98, Scordelis-Lo from 0.59 to 1.00 and the pinched cylinder from 0.12 to 0.64.
  Golden change: the patch's results move; `membrane="standard"` keeps the displacement
  form. Resultants use the projected strains. (#65)
- **Isogeometric Kirchhoff-Love patch.** `KirchhoffLovePatch` (Kiendl et al. 2009) in the
  new `shell_fem.processing.isogeometric` package: a B-spline displacement of any degree ≥ 2 over an
  exact surface map (`ParametricSurface`, or the geometry kernel's `PartitionPatch` through
  `KernelPatchSurface`), with A, B and D sections, edge fixes, clamps and symmetry planes,
  and point, edge, area and pressure loads. The obstacle course and `locking_sweep` run it
  as `"iga3"`, `"iga4"`, …, and example 27 adds it beside the finite elements. (#60)
- **Documentation site on the shared standard.** The site is rebuilt with Sphinx, Furo and
  MyST, as the other suite packages are: a U manual (installation, tutorial, how-to recipes,
  conventions, an element chooser, limitations and an example gallery), an R manual with
  the theory of every element and solver (shell kinematics, flat and curved MITC shells,
  discrete Kirchhoff, isogeometric Kirchhoff-Love, statics, buckling, corotational Newton,
  stress recovery, beam properties, GCI) and its references, a V manual with the evidence
  for each (element tests, plates, the shell obstacle course and locking, buckling,
  nonlinear benchmarks, blades, CalculiX, mesh convergence), a D manual, and an API
  reference whose classes, methods and attributes carry coloured kind labels. `docs.yml`
  builds it with warnings as errors and every cross-reference resolved, checks docstring
  coverage (floor 67%) and links. MkDocs and `requirements/docs.txt` are gone; the tools
  are the `docs` extra. Docstrings that did not parse as NumPy style are fixed. (#68)
- **Documentation site.** A MkDocs Material site published to GitHub Pages
  (<https://samhughes-fea.github.io/shell-fem/>) by the new `docs.yml` workflow: getting
  started, a user guide (element library, laminates, meshing and blade models, loads,
  solvers, results, external solvers, conventions), every example with its figures (taken
  from the example READMEs at build time), the verification results and an API reference
  generated from the docstrings with mkdocstrings. `requirements/docs.txt` pins the
  tools; pull requests build it with `mkdocs build --strict`. (#56)
- **MITC6 membrane for Tri6.** `tri6` now ties its covariant membrane strains along
  the three edge directions (linear, tied at the edge Gauss points and to their element
  means), as well as its transverse shear. The membrane locking on thin curved shells is
  gone: the 8 × 8 pinched hemisphere at R/t = 1000 goes from 0.05 to 0.98, and Scordelis-Lo
  at 4 × 4 from 0.43 to 0.80. Golden change: Tri6 results on curved shells move (flat,
  straight-sided triangles are unchanged). `Tri6ShellElement(membrane="standard")` keeps
  the old displacement-based membrane. (#58)
- **Curved MITC4 `quad4_curved`.** `CurvedQuad4ShellElement` (Dvorkin and Bathe 1984):
  the four-node degenerated shell with nodal directors, global rotations, MITC4
  transverse shear in covariant components and Quad4's incompatible membrane modes.
  `directors=` gives the nodal normals of the true surface; the structured builders
  (plate, cylindrical panel, the shell benchmarks) pass them from the exact geometry.
  Six rigid-body modes on warped and curved elements, no locking on the hemisphere
  sweep, and the twisted beam within 1.3% at 12 elements where Quad4 is 26–31% too
  flexible. Examples 27 and 28 run it beside the other elements. (#55)
- **Kirchhoff-Love quad `quad4_dkq`.** `DKQShellElement` (Batoz and Ben Tahar 1982): Quad4's
  membrane with discrete Kirchhoff bending on `CLPTModel` sections, sharing the DKT
  construction. Exact patch test on distorted quads, six rigid-body modes on warped
  quads, the CLPT Navier plate within 0.03% at 16 × 16, and no locking on the thin
  hemisphere. The buckling benchmarks take `kinematics=`, and examples 27 and 28 run
  DKT and DKQ (with CLPT) beside the other elements. (#54)
- **Kirchhoff-Love triangle `tri3_dkt`.** `DKTShellElement` (Batoz, Bathe and Ho 1980):
  Tri3's constant-strain membrane and drilling term with discrete Kirchhoff bending and
  no transverse shear energy, on `CLPTModel` sections. Exact constant-curvature patch
  test, second-order convergence to the CLPT Navier plate at any thickness, and no
  locking on the thin pinched hemisphere. The structured mesh builders take
  `element="tri3_dkt"`. (#53)
- **Locking test.** `locking_sweep` runs Scordelis-Lo, the pinched cylinder and the
  pinched hemisphere at R/t = 10, 100 and 1000 against a fine curved Quad8 at the
  same thickness (the problems take `thickness=`). Example 27 adds the table and
  `locking_sweep.png`: Quad4 and the curved Quad8 hold on the hemisphere, while Tri3,
  Tri6 and the flat Quad8 lock (3–14% of converged at R/t = 1000). (#52)
- The shell obstacle-course problems take a `kinematics=` model (FSDT by default), and
  `tests/test_clpt_curved_shells.py` records how the penalty CLPT holds up on curved
  shells: Quad4 matches FSDT within 1%, the curved Quad8 locks on coarse meshes and is
  9% stiff on the pinched cylinder at 16 × 16, and Tri3 locks badly. The README's CLPT
  note and Limitations say so. This is the baseline a Kirchhoff-Love element must beat. (#50)
- **Linear buckling through the kernel adapters.** `AnalysisModel(buckling_modes=n)` asks a
  kernel for the n lowest linear buckling load factors of the load case and their mode
  shapes, returned as `KernelResult.buckling_factors` and `KernelResult.buckling_shapes`
  (node translations, largest 1). `NativePythonKernelAdapter` runs `LinearBucklingRunner`;
  `CalculiXKernelAdapter` runs a second job with a `*BUCKLE` step
  (`CalculiXDeckWriter.write(..., buckling_modes=n)`, `CalculiXResultReader.read_buckling`).
  The Nastran kernel rejects buckling. `ProcessRunner.run` takes an optional `env`.
- **Example 32: the full blade against CalculiX.** The Example 29 blade on its curved
  Quad8/Tri6 mesh goes through both kernels for every load case: deflection, twist,
  every node's displacement, spar-cap fibre stress and the ULS buckling factors and
  modes. They agree within 1% in deflection, twist, cap stress and buckling factor. (#48)

### Fixed

- **Isogeometric clamp.** `KirchhoffLovePatch.clamp` held the whole second row of
  control points, which also froze the membrane strain over the first knot span and
  stiffened curved and stretched shells by O(h). It now fixes the edge and holds the
  rotation about it by a penalty. The twisted beam out of plane goes from 0.986 to 0.998
  at 12 spans. (#66)

- **CalculiX decks for thick laminates.** ccx 2.21 crashes (segmentation fault) printing
  `*EL PRINT` stresses of composite shells with more than 13 layers. The deck writer merges
  neighbouring plies of the same material and angle in such laminates, which leaves the
  solution unchanged, and refuses a monitored element that still has more than 13 layers. (#48)
- **CalculiX threads.** `CalculiXKernelAdapter` passes `threads` (one by default) to each
  `ccx` run as `OMP_NUM_THREADS` and `CCX_NPROC_EQUATION_SOLVER` instead of setting
  `OMP_NUM_THREADS` for the whole Python process; its docstring warns that the
  multithreaded ccx 2.21 solver sometimes returns wrong results on large models. (#48)

### Removed

- **Progressive damage.** `DamageState`, `DegradationStrategy`,
  `SmearedCrackDegradation`, `ProgressiveDamageAnalysis`, `ProgressiveDamageResult` and
  `DamageStepRecord`, the `processing.progressive_damage` and
  `simulation_runner.progressive_damage` packages, their tests and example 06 are gone
  without a deprecation cycle: degradation models are out of scope for now, and no
  package in the suite uses them (maintainer's decision 2026-12-03). Failure criteria
  still report first-ply failure.

### Changed

- **README badges.** The README carries the standard badge set: tests, CodeQL, docs, docs audit, release, Python, licence and Ruff. The Python and licence badges read `pyproject.toml` and `LICENSE`, so they cannot drift.
- **Link check no longer hangs.** It skips links to the maintainer's other GitHub repositories, which GitHub rate-limits until the job is cancelled; those files are checked where they live.
- Private blade data has generic public names, as the guidelines' data-and-security standard requires: examples find the checkout through `PRIVATE_DATA_DIR` or a git-ignored `private_data/` folder (the old variable and folder names are no longer read), and the loader is `examples/_shared/private_data.py`. No public file names or links the private data repository. A maintainer with a checkout sets `PRIVATE_DATA_DIR` or moves it to `private_data/`.
- The suite packages CI installs are pinned once, in `requirements/geometry.txt` (the
  kernel) and `requirements/suite.txt` (the constitutive model); `tests.yml` installs both,
  and the geometry kernel's consumer check installs `suite.txt` over its own checkout (#59).
- Ribs and the tip closure of a kernel mesh (`BladeBuilder.from_shell_mesh`) take their
  0-degree ply axis from the geometry kernel's `reference_frames`: the material axis
  projected onto the element, or the kernel's fallback where the axis is normal to it,
  as the default span axis is on a rib: the section's twisted chord, leading edge to
  trailing edge (kernel decision 0026; `+x` with the pinned kernel v0.9.7).
  They used to fall back to the element's first edge, which varied element by element.
  Rib and tip-closure ply orientations, and results that depend on them, change (#49).
- **Examples 29 and 30 run on the kernel's curved mesh.** Example 29 builds its blade on
  `quadratic_shell_mesh` (curved Quad8 and Tri6, h = 0.2 m, 54k DOFs); `blade(curved=False)`
  keeps the flat Quad4 mesh. The ULS buckling factor drops from 1.76 to 1.58, within
  0.1 % of its extrapolated limit. Example 30 adds a curved Quad8 ladder on the partition
  mesher beside the Quad4 one: both converge to the same buckling factor (1.567 and
  1.579), and the Quad4 ladder's ruled-strip mesh converges to a different tip edge
  deflection (7.1 mm against 4.1 mm, which a fine flat partition mesh confirms). (#44)

- Follows the shared development standard 0.2.1, which lives only in the
  development guidelines: the copy in `docs/conventions/standard/`,
  `.github/repo.yml` and `.github/labels.base.yml` are gone, and `pr-title`,
  `label-sync`, `codeql` and `release` call the shared workflows. Typing levels and
  next steps move from `docs/conventions/TYPING.md` to `[tool.mypy]` in
  `pyproject.toml`. (#42)

- **implicit-geometry-kernel v0.9.7.** CI and the dependency floor move to kernel `v0.9.7` (shell-fem already passes `pitch_axis=`).
- Examples, tests and the README build blades with `BladeGeometry(..., pitch_axis=...)`
  instead of `pivot_fraction=`, which the kernel deprecates in 0.9.7 and removes in 0.9.8
  (`pitch_axis` already works on v0.9.6).
- CI and the README pin implicit-geometry-kernel at the `v0.9.6` release tag instead of
  commit `9c0cccf`, and the dependency floor is `implicit-geometry-kernel>=0.9.6`: the
  quadratic shell mesh and the partition region names this package uses first ship in 0.9.6.
- CI typechecks the package with a pinned mypy (2.4.1, in the `lint` job): 67 of the
  97 modules pass at level 1 (annotated functions) and are held to it; the other 30
  are a listed baseline to work down (`docs/conventions/TYPING.md`). Typing-only fixes:
  optional `element_sets` and `argv` defaults are annotated `Optional`, names in string
  annotations are imported for type checkers, accumulators are annotated. No behaviour
  changes. (#34)

### Removed

- **Breaking:** the 0.1 flat module paths (`shell_fem.laminate_*`, `shell_fem.kernels`,
  `shell_fem.laminate_kernels`, `shell_fem.laminate_fea_engine`,
  `shell_fem.run_solver_benchmarks`) and the import hook in `_legacy.py` that served
  them, deprecated in 0.2.0. Import from the `pre_processing` / `processing` /
  `simulation_runner` / `post_processing` / `verification` paths, or from `shell_fem`. (#39)
- **Breaking:** `shell_fem.processing.buckling.operations` and its two stage classes
  (`AssembleGeometricStiffness`, `SolveBucklingEigenproblem`, also re-exported from
  `shell_fem.processing.buckling`), deprecated in 0.2.0. Use
  `processing.buckling.geometric.AssembleGeometricStiffness`,
  `processing.buckling.eigen.SolveBucklingEigenproblem` or `LinearBucklingRunner`. (#39)
- **Breaking:** the `BladeBuilder` station mesher (`BladeBuilder(stations, regions,
  webs, ...)`, with `mesh_surface`, `skin_reference` and `BladeMesh.to_mid_surface`),
  `BladeBuilder.from_geometry` and `GeometryBladeBuilder`, and the `SkinRegion` and
  `ShearWeb` re-exports, deprecated earlier in this release. The blade mesh is the
  geometry kernel's: use `BladeBuilder.from_shell_mesh(shell_mesh(geometry, h=...))`,
  or `quadratic_shell_mesh` of it for curved 8-node quads. `BladeBuilder(...)` now
  raises a `TypeError` that says so. Tests that used them run on the kernel mesh. (#38)
- Example 26 (mould-line against mid-surface meshing): the kernel always meshes skins
  on their mid-surface, so there is nothing left to choose. Its thick-tube check is in
  example 24 and the tests. (#38)

### Changed

- Examples 20, 21, 23, 24 and 25 build their blades on the kernel's curved shell mesh.
  Region-by-region laminates (sandwich panels, PreComp sectors) go on with
  `build_pcomp`, laid from the outer mould line (`examples/_shared/kernel_blade.py`);
  the IEA 15 MW sectors are the kernel's stepped sub-partitions. Example 20's thin-wall
  reference now takes the capped skin as one wall, and its PreComp reference was
  regenerated with the cap on the skin. (#38)

### Deprecated

- `BladeBuilder.from_geometry` warns and goes in 0.3.0: it remeshes the kernel's
  geometry, which the kernel's shell mesh already is (kernel decision 0005). Use
  `BladeBuilder.from_shell_mesh(shell_mesh(geometry, h=...))`.
- The `BladeBuilder` station mesher warns and goes in 0.3.0. The kernel's curved
  mesh replaces it: `BladeBuilder.from_shell_mesh(quadratic_shell_mesh(mesh, geometry))`.
  See `docs/conventions/DEPRECATED.md`.

### Changed

- `BladeBuilder.from_shell_mesh` is tested and documented against the partition
  mesher's region names (`spar_cap_suction_surface`, `shear_web_0`, ...), which
  `shell_mesh(geometry, h=...)` returns from kernel main onwards. The ruled mesher's
  short names (`cap_su`, `web_0`, ...) are no longer assumed: look up regions by
  their partition names (kernel consumer gap G21). (#33)
- Follows the shared development standard 0.1.1: the bug form asks for the system
  libraries the package loads (GEOS) and where they came from. (#27)
- CI lints with a pinned ruff (`requirements/lint.txt`, syntax errors and pyflakes);
  thirteen unused imports removed. (#27)
- Follows the shared development standard 0.1.0: synced issue forms, PR template,
  labels, `pr-title`, `label-sync`, `codeql` and `release` workflows, and the standard
  in `docs/conventions/standard/`. Releases are now tagged by `release.yml` when a
  `chore(release): prepare X.Y.Z` PR merges. The PR build and wheel smoke test moved
  from `release.yml` to the `core-install` job in `tests.yml`. Added `AGENTS.md`,
  `SCOPE.md`, `CONTRIBUTING.md` and `.github/labels.yml`. (#25)

### Added

- `CurvedShellElement.curvature(xi, eta)`: the curvature tensor the element carries,
  from its interpolated director. `tests/test_kernel_mesh_curvature.py` checks that on
  the kernel's curved mesh its principal curvatures match the kernel's k1 and k2
  (`element_curvature`) on a singly and a doubly curved skin, to 3 % (median). (#44)
- `BladeBuilder.from_shell_mesh(..., exclude=("tip_closure",))` leaves kernel surfaces out
  of the model, with the nodes only they use: an open-ended segment for thin-walled beam
  benchmarks, where the kernel closes every blade's tip. (#36)
- `BladeBuilder.from_shell_mesh` takes the kernel's curved second-order mesh
  (`implicit_geometry_kernel.mesh.quadratic_shell_mesh`, kernel decision 0021): its
  8-node quads become `quad8_curved` and its 6-node triangles `tri6` elements on the
  kernel's nodes. On a 5 m NACA 0024 box blade it gives GJ within 0.1 % of the
  station mesher's curved quads; the kernel's 4-node mesh is 1 % softer. (#35)
- **Per-ply failure field and fringe plots.**
  - `processing.static.results.ply_failure.ply_failure_field(solution, criterion)`:
    the largest failure index of every ply of every shell element, from any
    laminate-constitutive-model criterion. It samples bottom, mid and top of each ply at
    every recovery point, and returns the strength ratio, mode, location and governing
    ply as a `PlyFailureField` (`worst()`, `for_elements()`). `failure_envelope` takes
    the worst of several cases per element and ply.
  - `ExactStressRecoverer.recover_at_heights` and `recover_from_strains` compute a
    point's strains once for all its plies. Results are identical to
    `ResultsExtractor`'s, about four times faster.
  - `BladeStaticRunner(failure_criterion=...)` adds `BladeCaseResult.failure`, and
    `BladeStaticResults.failure_envelope()` envelopes the cases.
  - `post_processing.plots`: `surface_fringe` (element polygons on two global axes) and
    `section_fringe` (the elements crossing a span position, in the section plane). A
    new `[plots]` extra installs matplotlib. `tube_blade` takes a `laminate`.
  - Example 31: the Tsai-Wu field of the Example 29 blade. (#30)
- **Mesh convergence with the ASME GCI.**
  - `processing.diagnostics.grid_convergence_index(h, values)`: the grid convergence
    index of Celik et al. (2008) from three meshes. It returns the observed order, the
    Richardson extrapolated value, the relative and extrapolated errors, the fine- and
    medium-mesh GCI and the asymptotic-range ratio, and flags oscillatory convergence.
    A result that doesn't change between meshes (within `rtol`/`atol`) is reported as
    converged. `mesh_size(mesh)` gives h = (A / N)^½.
  - `simulation_runner.convergence.MeshConvergenceStudy` runs any analysis on a ladder
    of meshes and reports each result's GCI. `blade_convergence_study` does this for a
    blade under `BladeStaticRunner`, tracking tip deflection and twist, root moments and
    optionally the buckling factor.
  - Example 30 runs the Example 29 blade on five systematically refined kernel meshes
    (4k to 70k DOFs). Example 29's `blade()` now passes kernel mesh options through, and
    its load cases are a reusable `load_cases(blade)`. (#29)

- **Full-blade loading.** A blade clamped at the root under spanwise loads, solved as
  load cases and combinations in one run:
  - `LoadCase.add_traction(traction, element_ids=None)`: a force per unit area in global
    axes, constant or a function of position (`SurfaceTraction`), integrated over the
    shell surface. Shells only: a traction listed on a solid raises.
  - `LoadCase.add_centrifugal(omega, origin, axis)`: ρ_A Ω² r⊥ from each element's areal
    density (`CentrifugalLoad`). Shells only for now.
  - `load_library.blade_loads`: `spanwise(z, values)` tables, `span_bays(blade)` (the skin
    binned between `BladeMesh.span_positions`), `add_sectional_force` (a force per unit
    span, spread as a uniform traction f/P over each bay's skin perimeter P),
    `add_sectional_torque` (a moment per unit span as the shear flow m ẑ × (x − c)/J of a
    thin closed section), `add_spanwise_pressure` and `clamp_root`.
  - `simulation_runner.blade.BladeStaticRunner`: clamps the root, solves every case and
    combination, and reports root loads about a root point, the applied resultant and
    their equilibrium residual, the section deflection and twist along the span, and
    optionally the linear buckling factors of chosen cases.
  - `verification.blade_benchmarks`: a thin aluminium tube as a blade, against beam theory
    in bending (with shear), torsion and rotation; curved Quad8 is within 0.2 %.
  - `isotropic_laminate(..., density=1.0)`.
  - `processing.static.results.section_loads`: section cuts at every span position.
    `SectionLoadIntegrator` takes the six internal resultants at each cut from the shell
    (Σ K_e u_e − f_e of the outboard elements at the cut nodes) and the applied loads
    integrated from the tip to the cut; their sum is zero to round-off. On the tube,
    shear, bending moment, torque and axial force match the beam integrals to 1e-6.
    `BladeCaseResult.section_loads` holds them for every case.
  - Example 29: a tapered, twisted NACA blade from the kernel's shell mesh under aero,
    gravity, rotation and a ULS combination.

### Fixed

- **Sectional forces act at the pitch axis.** `add_sectional_force` spread a force per
  unit span as a uniform traction, which put it at each bay's skin centroid: on the
  Example 29 aerofoil about 0.17 m aft of the pitch axis, an extra torque about three
  times the pitching moment that flipped the sign of the aero twist. It now takes
  `point=(x, y)` (or a function of z), the pitch axis (0, 0) by default, and adds the
  self-balanced shear flow and linear axial traction that carry the moment of the offset,
  so each bay's resultant is that of the force at the point. `point=None` keeps the old
  placement. `SpanBay` gains `second_moment`. Golden change: Example 29's aero tip twist
  goes from +0.338° to −0.277° and its root torque from −1.38 to +0.42 kN m; root
  bending and deflection barely move. Loads on sections centred on the axis (the tube
  checks) are unchanged. (#28)
- **Section cuts must lie on element boundaries.** `SectionLoadIntegrator` accepted a
  cut through midside nodes, where elements cross the cut plane, and returned zero
  internal load with a residual of about 1e13. It now raises `ValueError`;
  `BladeStaticRunner` warns and reports no section loads if the blade's span positions
  cross elements. (#28)

- **Warped flat shells move rigidly.** Flat Quad4 and Quad8 elements work on their
  nodes projected onto a mean plane. On a warped element, a rigid rotation strained
  that projection (a residual of about 1e-2 of K on one warped Quad4), which made
  twisted and doubly curved meshes of flat elements far too stiff. Each projected
  point is now tied to its node by a rigid offset along the normal (MacNeal's
  warping correction; `warping_correction=True`, the default). Flat elements on
  flat meshes are unchanged bit for bit; the curved elements are not affected.

### Changed

- **One linear buckling path.** `linear_buckling(mesh, bcs, load_case, n_modes=1)` now
  runs `LinearBucklingRunner`, so both calls use the same stages
  (`geometric.AssembleGeometricStiffness`, `eigen.SolveBucklingEigenproblem`,
  `ComputeBucklingModes`). Its signature and `BucklingResult` are unchanged: positive
  factors, modes scaled to a largest absolute component of 1 (now always +1), and
  per-element mode energy. The runner reports `geometric_stiffness` and `eigen_solve` on
  the `blade.stage` logger. The eigen-solve switches from dense to Lanczos at
  `processing.eigenpairs.DENSE_LIMIT` (800 free DOFs, the vibration solve's limit), not
  1500. The old stage classes `processing.buckling.operations.AssembleGeometricStiffness`
  and `SolveBucklingEigenproblem` (also importable from `processing.buckling`) still work
  with a DeprecationWarning and go in 0.3.0.
- CI, the wheel check and the README install implicit-geometry-kernel `v0.9.5`, and
  the dependency floor is `>=0.9.5` (was `v0.9.3`; `v0.9.4` carries 0.9.3 code).
- **Kernel v0.9.3.** CI, the release check and the README install implicit-geometry-kernel
  `v0.9.3` instead of the non-release tag `K9`, and `pyproject.toml` requires `>=0.9.3`.
  `tests/test_kernel_pcomp.py` imports `ShellMesh` from `implicit_geometry_kernel.mesh`,
  since 0.9.3 drops the flat `mesh.shell_mesh` module. Kernel 0.9.3 meshes rib and
  tip-closure cells as triangles, so `BladeBuilder.from_shell_mesh` takes a 3-node cell
  as one `tri3` (it used to fan it about a new centre node into three); polygons of five
  or more nodes from earlier kernels are still fanned.

- **Package layout.** The flat `laminate_*` modules moved into `pre_processing/`
  (containers, element_library, property_library, load_library, mesh_library,
  model_check), `processing/` (static operations and results, progressive damage),
  `simulation_runner/` (static, progressive damage, and the solver backends that were
  `kernels/`), `post_processing/` (VTK, beam section properties) and `verification/`.
  Imports point one way only, checked by `tests/test_layout.py`. The public API
  (`from shell_fem import ...`) is unchanged. The old paths (`shell_fem.laminate_*`,
  `shell_fem.kernels`, `shell_fem.run_solver_benchmarks`) still import, with a
  DeprecationWarning, until 0.3.0. The two compatibility files `laminate_fea_engine.py`
  and `laminate_kernels.py` are now old paths too. `laminate_blade_kernel_mesh` follows
  them: the builder is `pre_processing/mesh_library/blade_kernel_mesh.py` and
  `solve_kernel_pcomp` is `simulation_runner/static/kernel_pcomp.py`.
- The `shell-fem-benchmarks` command runs `shell_fem.verification.solver_benchmarks`.

### Added

- Geometric nonlinearity is scoped, not implemented: `geometric_nonlinearity_scope()`
  lists what exists (linear static `K u = F`, linear buckling `(K + λ Kg) φ = 0`,
  shell membrane `Kg`, solid Cauchy-stress `Kg`, dead pressure on the undeformed
  normal) and what is missing (Newton, follower pressure, `Kg` in the static
  tangent, updated geometry, arc-length post-buckling). `GeometricNonlinearRunner`,
  `NewtonEquilibrium` and `AssembleFollowerPressure` raise
  `GeometricNonlinearityNotImplemented`. Linear statics and linear buckling are
  unchanged.
- Labelled `StripHeaveAddedMass` on shells (Newman 1977 / Theodorsen 1935):
  `m_a' = rho_fluid * pi * (chord/2)**2`, spread over the chord as areal density
  `rho_fluid * pi * chord / 4` on the local-normal translation. Default vibration
  is unchanged; pass `added_mass=` to `vibration_modes` to attach it. Solids skip
  the strip model.
- `ply_stack_stress_strain` returns ply stress and strain at the bottom, mid and
  top of every ply (the through-thickness counterpart of `outer_ply_stress_strain`).
  Pass `EquilibriumStressRecoverer` to carry interlaminar shear and σz; the
  constitutive default is `ExactStressRecoverer`.
- `PlyPointField.normal_stress` is σz at each ply sample (zero unless the
  recoverer is equilibrium). VTK ply cells write that as s33.
- Condensed RZT (`RefinedZigZagModel(condensed=True)`) is tested beside FSDT on
  the same 6-DOF sandwich mesh, with both recoverers through the full stack.
- `ResultsExtractor.formulation()` returns the element strain operators (`B_membrane`,
  `B_bending`, `B_shear`), section matrices (`C_ee`, `C_ss`), shape functions,
  Jacobian and quadrature weights at the same recovery points as `gauss_points()`.
  `to_csv` writes a `formulation.csv` beside the result-level files.
- `PlyPointField` now includes in-plane total, mechanical and material strains at
  each ply sample (bottom, mid and top of every ply).
- Layered Hex8 and Hex20 solids assemble a consistent mass matrix and a Cauchy-stress
  geometric stiffness, so a local solid patch runs in `vibration_modes` and
  `linear_buckling` / `LinearBucklingRunner`, not only in a static solve. Rotational
  DOFs of the solids stay inert; the solver still holds solid-only rotations at zero.
- `GlobalTotals.mass` is the model mass: laminate areal density times element area,
  summed over shells and solids.
- `VibrationModes` reports generalised mass (`φ^T M φ`), mass participation
  (`φ^T M r` for the six rigid-body directions about the origin) and per-element
  modal strain energy (`½ φ_e^T K_e φ_e`).
- `BucklingResult` reports per-element strain energy of each buckling mode.
- Result CSVs from `ResultsExtractor.to_csv` start with `# schema=shell-fem/results@1`.
- `shell_fem.verification.shell_benchmarks`: the shell obstacle course
  (Scordelis-Lo roof, pinched cylinder, pinched hemisphere, twisted beam in both
  directions) for any element, mesh and element options, with
  `run_obstacle_course`. Example 27 runs it on all five elements and
  `tests/test_shell_benchmarks.py` checks it.
- `deflection_profile` reads a static solution as section-mean translation, rotation
  and twist along one axis. The span is z.
- `outer_ply_stress_strain` returns CLPT in-plane stress and strain at the outer
  face of the bottom ply and the top ply (`eps = eps0 + z kappa`). `z` is measured
  from the element reference surface, so a laminate offset stays the eccentricity.
- `linear_buckling(mesh, bcs, load_case, n_modes=1)` returns the positive load factors
  of one reference load and the corresponding modes.
- `LinearBucklingRunner(mesh, bcs, load_case, n_modes).execute().get_results()` runs
  the same reference load, then `AssembleGeometricStiffness`, `SolveBucklingEigenproblem`
  (dense or Lanczos; positive load factors, or both signs)
  and `ComputeBucklingModes`. `LinearBucklingResults` holds the modes (`BucklingMode`:
  load factor and mode shape scaled to a unit largest translation, `as_solution()` for
  VTK), the reference static solution and the stage timings.
- Shell elements gain `membrane_prestress` and `geometric_stiffness_matrix(..., resultants=)`
  for a uniform membrane prestress. `geometric_stiffness_matrix(u_elem, state)`, the call
  `linear_buckling` makes, is unchanged. Hygrothermal prestress counts. Layered solids
  contribute Cauchy-stress geometric stiffness on the same path.
- `shell_fem.verification.buckling_benchmarks`: simply supported plates in compression
  (isotropic or specially orthotropic, any aspect ratio), shear and restrained heating,
  a cantilever column and a cylinder in axial compression, each against its classical
  closed form. Example 28 runs them on all five elements and `tests/test_buckling.py`
  checks them. `isotropic_laminate` takes an optional thermal expansion coefficient.
- `vibration_modes` returns the shell model's natural frequencies and
  mass-normalised mode shapes. Those are the blade modes. A hub, shaft or rotor
  is not assembled.
- The static solve as one class per stage: `AssembleGlobalSystem`,
  `ConstrainGlobalSystem`, `ReduceConstrainedSystem`, `SolveReducedSystem`,
  `AssembleLoadVector`, `ReconstructGlobalField`, `ComputePrimaryResults`, passing
  the system states `GlobalSystem`, `ConstrainedSystem`, `ReducedSystem`,
  `FactorisedSystem`.
- `LinearStaticRunner(mesh, bcs, load_cases, combinations).execute().get_results()`
  returns `LinearStaticResults` (solutions by name plus `StaticDiagnostics`, the wall
  time of each stage). `StructuralGlobalSolver` keeps its API and runs the same stages,
  with the same results to the last bit.
- `KernelMeshBladeBuilder.build_pcomp` and `solve_kernel_pcomp` take the kernel shell
  mesh and one PCOMP per kernel element. Plies are bottom to top. `offset` is the
  node surface above the laminate mid-plane as a fraction of the thickness
  (`eccentricity / thickness` for a cap whose nodes stay on the skin mid-surface).
  The constitutive mid-plane is `-offset * thickness`, and the Nastran deck writes
  that as PCOMP `Z0 = -(0.5 + offset) * thickness`. `solve_kernel_pcomp` runs the
  native static solver on that mesh.
- `BladeBuilder.from_shell_mesh(shell_mesh, geometry=None)` builds the shell model on the
  geometry kernel's own shell mesh (`implicit_geometry_kernel.mesh.shell_mesh`, kernel
  0.9.2), with no remeshing: kernel quads become `quad4` elements, rib and tip-closure
  polygons `tri3` fans about a centroid node. Each element's laminate is looked up per
  layer by wall label, region or kind (`"rib"` for ribs; the tip closure is skin), and a
  capped skin is the cap + skin stack with the kernel's eccentricity as its offset.
  Normals are the kernel's (skin out of the section, webs to the trailing edge, ribs
  and tip along +z). `BladeMesh.shell_mesh` keeps the kernel mesh. EA, EI and GJ match
  `from_geometry` within 0.8 % on a prismatic 2D-F blade.
- Requires implicit-geometry-kernel 0.9.2. CI installs git tag K9
  (`d3f6c4fb74bff47131fd3dcbabb1228c3eea6b0b`), which still reports package version 0.9.2.

## [0.2.0] - 2026-11-11

- Requires implicit-geometry-kernel 0.9.1 or later (CI installs the v0.9.1 tag and the
  system GEOS library, `libgeos-dev`, which the kernel now loads). Layout codes carry
  their anchoring and rib tokens (`"2D-F-LC-0R"`) and `BladeGeometry` takes
  `pivot_fraction`; see the kernel's `docs/MIGRATING.md`.
- `BladeBuilder.from_geometry`: a spar cap bonded to a skin stays on the skin mid-surface,
  where the kernel now keeps it, and the stacked cap + skin laminate has an offset of half
  the cap thickness inward. Skin and capped-skin elements share one reference surface;
  the stack's eccentricity is in the laminate. Section stiffness is as before (EI within
  0.3 % on the example 20 section).
- CI installs laminate-constitutive-model at its v0.2.0 tag.
- Examples 24 to 26 read the IEA 15 MW section data from the private blade data
  catalogue (`examples/_shared/private_data.py`) and skip without it. The
  committed `iea15mw_sections.json` and its producer script are removed; figures and
  results stay.

## [0.1.0] - 2026-11-05

### Changed

- **Split.** This repository is shell-fem, the finite-element half of
  composite-laminate-model, with its history. The package is `shell_fem`. The ply
  and laminate behaviour (materials, `Ply`, `Laminate`, ABD, the CLPT / FSDT / RZT /
  layerwise section stiffness, hygrothermal states, temperature-dependent materials,
  failure criteria, `PaganoPlate`) moved to
  [laminate-constitutive-model](https://github.com/samhughes-fea/laminate-constitutive-model),
  which this package depends on and re-exports, so `from shell_fem import Laminate`
  works. Their tests and examples 05 and 13 moved with them.
- The benchmark command is `shell-fem-benchmarks` (was `laminate-benchmarks`).

### Changed

- The package is now `composite_laminate_model`, split out of a private predecessor repository
  with its history. The implicit geometry is its own package,
  [implicit-geometry-kernel](https://github.com/samhughes-fea/implicit-geometry-kernel)
  (formerly `blade_geometry_model`), and thin-walled beam-section theory is
  [anisotropic-section-model](https://github.com/samhughes-fea/anisotropic-section-model),
  together with former examples 27 to 32. `Airfoil`, `Station`, `SkinRegion` and
  `ShearWeb` are still importable from `composite_laminate_model`.

### Removed

- The `laminate_modelling_package` compatibility shim.

### Added

- `implicit_geometry_kernel` now holds a fork, with history, of a private structural-model repository's
  implicit section geometry: `section_geometry` (signed-distance solids with CSG,
  40 structural layouts, wall midlines and cell-wall loops) with `section_contract`,
  `coordinate_frames`, `area_2d` and `shoelace_integration`, and their 785 tests.
  `src/implicit_geometry_kernel/FORK.md` records the fork point and the files that stayed
  in that repository.
- `BladeGeometry` lofts one of those layouts between `Station`s (chord, twist, pitch
  axis, offset and airfoil interpolated linearly) and `section_at(z)` returns a
  `SectionCut`: wall midlines with thickness and region labels, cell loops and any
  dropped webs, in the `BladeBuilder` blade frame. Wall thicknesses may vary along the
  span, webs sit at chord fractions or at fixed distances from the leading edge, and
  walls thinner than the geometry's manufacturing floors are built exactly.
- `ThinWalledSection.from_geometry(cut, laminates)` builds a section from a cut, with
  laminates bound by label, region or kind and spar caps merged into the skin they are
  bonded to. On the example 20 section it matches `from_blade_mesh` to within 1% in EA,
  EI and GJ.
- `BladeBuilder.from_geometry(geometry, n_span, element, element_size, wall_elements)`
  meshes a `BladeGeometry` as shells on its walls' mid-surfaces, with spar caps merged
  into their skins and element sets named after the geometry's labels. It meshes any
  of the 40 layouts, and on the example 20 section it matches the region-based
  `BladeBuilder` model to within 1% in EA, EI and GJ.
- `SectionCut.mid_surface()`: the wall graph that `from_geometry` and the mesher share.
- Example 32: a blade from its implicit geometry.

### Fixed

- `BladeGeometry.section_at` now builds the section at the station's twist, so
  flapwise (`-F`) webs stay normal to the rotor plane on a twisted blade instead of
  turning with the chord like chord-normal (`-CN`) webs.
- Caps reaching less than their own thickness past a web onto the next skin, and bare
  skin slivers that short at a cap's end, are no longer separate walls. Whether they
  showed up depended on the sampling, so the section's walls changed along the span.

### Changed

- Python 3.11 or newer is required (the forked geometry needs it; 3.9 and 3.10 are
  past end of life). Shapely and Numba are now dependencies.
- pytest imports test modules by path (`--import-mode=importlib`) and also collects
  the geometry's tests under `src/implicit_geometry_kernel`.
- The code is split into three packages, each depending only on the ones before it:
  `implicit_geometry_kernel` (`Airfoil`, `Station`, `SkinRegion`, `ShearWeb`),
  `composite_laminate_model` (laminate mechanics, shell and solid FE, solver,
  kernels, `BladeBuilder`, `beam_section_properties`) and
  `anisotropic_section_model` (`ThinWalledSection`, `RestrainedTorsionBeam`,
  `GeneralizedBeam`, `TimoshenkoBeam`). The section modules drop their `laminate_`
  prefix (`laminate_gbt` is now `anisotropic_section_model.gbt`, and so on).
- `laminate_modelling_package` still imports and re-exports the same public names,
  and its old submodules are aliases of the new ones. It will be removed after the
  first release.
- `tests/test_package_split.py` checks every import against those boundaries.

## Predecessor 0.1.0 (never released)

First release of the predecessor repository (import name `laminate_modelling_package`).

### Added

- 3D orthotropic materials, plies and laminates, temperature-dependent properties
  and a material library.
- CLPT, FSDT, refined zig-zag and layerwise kinematics behind one generalised
  section formulation.
- Tri3, Quad4, Quad8, curved Quad8 (default) and Tri6 shells; layered Hex8 and
  Hex20 solids with shell-to-solid coupling; RBE2 and RBE3 links.
- Blade section builder (airfoils, skin regions, spar caps, shear webs, twist,
  taper), mould-line or mid-surface skins, ply books with ply drops, and beam
  section properties extracted from the shell model.
- Pressure fields, line, body and hygrothermal loads; load cases solved with one
  factorisation and load combinations.
- Through-thickness stress recovery, including interlaminar stresses from 3D
  equilibrium; Pagano's exact 3D solution as a benchmark.
- Maximum stress, Tsai-Hill, Tsai-Wu and Hashin failure criteria, a delamination
  onset check, and ply-by-ply stiffness knockdown for progressive damage.
- Native NumPy/SciPy, CalculiX and Nastran solver kernels, a benchmark runner
  (`laminate-benchmarks`), Gmsh meshing, model checks and ParaView export.
- Twenty-six worked examples, each checked against a reference.

### Packaging

- MIT licence, `pyproject.toml` packaging (setuptools), version taken from
  `laminate_modelling_package.__version__`.
- The benchmark runner moved into the package
  (`laminate_modelling_package.run_solver_benchmarks`).
- A release workflow that builds and checks the sdist and wheel; publishing to
  PyPI is manual and off by default (see `RELEASING.md`).

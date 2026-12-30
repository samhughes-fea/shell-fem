# U7 · Known limitations and performance

- The nonlinear solver takes dead loads, except a pressure under
  `pressure="follower"`, which follows the deformed surface. Paths through limit
  points and snap-back need `ArcLengthRunner` ([R8](../r/R8_corotational.md)). Strains are small within each element. It rejects
  hygrothermal and centrifugal loads, layered solids and enriched (full RZT, layerwise)
  kinematics. Multi-point constraints (RBE2, RBE3, skew supports) stay linear, so they
  are exact only while the constrained nodes rotate little, and Tri6 locks as in linear
  analyses. Every other analysis is linear and small-deflection.
- `vibration_modes(prestress=)`, and `rotating_modes` by default, vibrate the structure
  about the shape of its mesh: the steady state adds its stresses, not its displacements.
  For a flexible structure that bends or untwists as it spins use
  `rotating_modes(steady_state="nonlinear")`, which refuses hygrothermal loads. Bent
  flat Quad8 and Tri6 are stiff on coarse meshes there (1.5% on 12 elements along a coned
  strip); curved Quad8 is not. Shells only, on supports that turn with the structure
  ([R12](../r/R12_free_vibration.md)).
- `StripHeaveAddedMass` puts one density on every shell. Against potential flow it reads
  bending in water 4 to 5% low on a plate ten chords long and 25 to 31% low on a square one, and first
  twist 30 to 35% low on any. It cannot follow a chord that changes along the span or
  leave webs out ([V9](../v/V9_vibration.md), [issue 220](https://github.com/samhughes-fea/shell-fem/issues/220)).
- `SectionAddedMass` puts a flow solution's matrices on the heave and pitch of whole sections. It suits smooth
  outlines at least five chords long. Plates that bend across the chord and skin panels that vibrate on their
  own read high, because it gives those motions no water. Edgewise modes of thick sections read high unless
  `edgewise_kg_m` is given, a strip theory without flow round the tip that also loses the water beyond the first
  and last points ([U3](U3_how_to.md) gives the size). `rotating_modes` takes no added mass.
- There is no progressive damage or stiffness degradation: failure criteria report
  first-ply failure only.
- Tri3, Quad4 and Quad8 are flat facets (warped elements raise a warning); use
  `quad8_curved`, `quad4_curved` or `tri6` where curvature matters.
- Tri6's tied (MITC6) membrane reproduces a constant membrane strain only approximately
  on elements with strongly curved in-plane edges (a few percent).
- Penalty CLPT on curved shells holds up only on Quad4 (within 1% of FSDT on the
  Scordelis-Lo roof, pinched cylinder and pinched hemisphere at 16 × 16). The curved
  Quad8 locks with it on coarse meshes (0.36 of the reference on a 4 × 4 hemisphere,
  against 0.81 under FSDT) and is still 9% stiff on the pinched cylinder at 16 × 16;
  Tri3 reaches only 1–16% of the reference on the cylinder and hemisphere. Use FSDT, or
  DKQ / DKT for Kirchhoff-Love kinematics.
- DKT and DKQ are flat facets with no shallow-shell (curvature) variant: one was built
  and dropped because it did not beat flat DKQ at equal DOFs
  ([R4](../r/R4_discrete_kirchhoff.md)). Curvature inside a DK element is not modelled;
  refine, or use `quad4_curved` or the isogeometric shell.
- DKT's shear buckling load on a coarse mesh depends on which way the triangles are cut:
  at 4 elements across a panel it is 19% low with the cuts along the tension and far too high
  with them along the compression ([V4](../v/V4_buckling.md)). Put at least 8 elements
  across a panel in shear, or use DKQ, `tri6` or `quad8_curved`.
- Tri3 is markedly stiffer than Quad4 on the same mesh; use it to fill regions that
  cannot take quads.
- **Linear buckling takes pressure as a dead load by default.** For fluid pressure on a closed section pass
  `pressure="follower"` to `LinearBucklingRunner` or `linear_buckling` ([bug log SO-011](../d/D6_bug_log.md#so-011)): a tube of 0.1 m radius
  and 4 m length, clamped at one end, reads 0.22 times the follower load as dead, and one of 1 m reads 1.33 times. `BladeStaticRunner` takes it
  as `buckling_pressure`. The `AnalysisModel` backends have no such option, so their buckling factors are for dead pressure.
- **On a sandwich wall use `FSDTModel("equilibrium")`, not the default shear factor of 5/6.** The default lets the stiff faces hide the soft
  core: a 0.5 m panel with 3 mm glass faces buckles at 1.35 times the right load with 5 mm of foam and at 4.9 times with 40 mm.
  `LinearBucklingRunner` and `ModelChecker` warn of it, a static solve does not ([bug log SO-010](../d/D6_bug_log.md#so-010)). Face wrinkling, shorter than the
  wall is thick, is in no shell model.
- **A foam filling between the skins adds torsional stiffness that skins alone, or springs across the section, leave out.** Foam of 50 MPa
  shear modulus adds 7.9% to the GJ of a 0.7 by 0.15 m capped box and 23.8% to that of a 2.0 by 0.6 m one. Model it with solid elements on the skins'
  nodes, or leave it out of the section model too before you compare the two ([bug log SO-006](../d/D6_bug_log.md#so-006)).
- **In a closed section that twists, put the nodes of each wall where its shear flow acts, at z0 = B₆₆/A₆₆.** That is the mid-plane
  only if the wall is balanced through its thickness ([how to](U3_how_to.md#offset-the-reference-surface)). With the
  nodes on the outer face and the laminates offset inward, a sandwich box with a 40 mm core is 6.9% too
  soft in torsion, and 14.6% with `FSDTModel("equilibrium")`, against 0.5% and 0.6% on the
  mid-planes. **Refining the mesh does not show this: it moves the answer further away** (4.9% at h = 0.5 m, 6.9% at
  12.5 mm). No element avoids it: Kirchhoff-Love elements are still 4.1% low. A spar cap stacked inside the skin
  costs 1 to 4%, and with the capped wall's nodes at its own z0 still 1 to 2% ([bug log SO-006](../d/D6_bug_log.md#so-006)). Published blade models with offset nodes
  show errors of 36% in torsional stiffness {cite:p}`forcier2022` and about 20% in twist {cite:p}`noevercastelos2022`.
- **Smooth curved skins are not exempt: with straight-edged elements every fold is a small corner.** A sandwich ellipse with
  its nodes on the outer face is 7 to 18% too soft in torsion on flat Quad4 and 10 to 27% on 8-node elements with straight edges, or up to 29% with
  `FSDTModel("equilibrium")`; the default factor 5/6 hides part of the loss. The answer also depends on the drilling factor there.
  Put the nodes at z0, or on a smooth skin give `quad4_curved` or `quad4_mitc4p` one normal per node
  (`directors=`), which is within 2%. Curved Quad8 with its mid-side nodes on the curve loses 0.2 to 11%, depending on the mesh.
- **Mid-plane nodes are not enough for a wall with unequal skins.** A round tube with 5 mm and 1 mm glass skins on 20 mm foam is
  13% too soft in torsion on Quad4 and 26 to 28% on 8-node elements with straight edges with its nodes on the mid-plane, and within 1.2% at z0. At
  corners the mid-plane costs up to 9%, on curved elements too.
- **Where the skins of two walls do not line up at a corner, no node plane gives the solid section's torsion.** The shell takes the
  shear flow round the corner freely; a real one has to pass it through the core. At z0 a sandwich box is 2% too stiff
  where 5 and 1 mm skins meet 3 and 3 mm, and 12.5% where they meet 1 and 5 mm. Use a solid section for such a corner.
- **A web that lands on foam is joined too stiffly in torsion.** Walls that share a node pass the shear flow on directly, but
  a real web whose foot rests on the core has to pass it through the foam. A box with 20 mm of foam between the web and the cap glass comes out 22% too stiff against
  its solid section, and within 1% where the web reaches the glass. A finer mesh, another element or another drilling factor does not show
  it ([bug log SO-009](../d/D6_bug_log.md#so-009)).
- With laminates offset from the reference surface, flat facets under-predict the torsional stiffness of thick-walled closed sections: GJ of a tube is about 7% low at t/R = 0.02,
  22% low at 0.04 and 35% low at 0.06 with the skin on its outer surface, and refining
  the mesh does not help. Bending and axial stiffness are not affected, and curved Quad8
  is within 2–3%. The geometry kernel therefore meshes skins on their mid-surface, which
  brings Quad4 and curved Quad8 within 0.5% (Example 24); the same applies to offset
  laminates on other meshes (Gmsh, plates).
- Mid-surface blade meshes are inset from the outer mould line by half the skin
  thickness, so EA and mass are typically 1–2% below thin-wall tools such as PreComp on
  thick blade sections.
- Gmsh cells other than Tri3, Tri6, Quad4 and Quad8 (9-node quads, for example) are
  rejected with a clear error.
- The shells carry no through-thickness normal strain, so σ3 comes from
  `EquilibriumStressRecoverer` or from layered solids.
- `beam_section_properties` needs a prismatic segment long enough for end effects to die
  out before the middle fifth: about 8 chords for uncoupled layups and 12 for
  bend-twist-coupled caps (at 6 chords a ±20° cap layup reads EI flap 9% and the
  coupling 23% high). A tapered blade is handled one station at a time.
- With no ribs (`end_ribs=0`, the default), the GJ from `beam_section_properties`
  includes the cross-section distortion that the clamped root and rigid tip drive over
  the segment, a few percent either way; `end_ribs=0.2` holds the end fifths rigid in
  their plane and gives the Saint-Venant GJ (use it with Quad4 or curved Quad8: flat
  Quad8 on a faceted curved section reads stiff with ribs).
- The Timoshenko shear stiffness depends on how the section rotation is defined, as
  shear warps the section. `beam_section_properties` uses the stiffness-weighted
  rotation (the one that does work with the bending moment). With Poisson's ratio it
  reads a few percent stiffer than thin-wall theory, as in Cowper's shear coefficient:
  most on a tube of a high Poisson's ratio laminate, such as a blade root.
- Equilibrium recovery assumes the hygrothermal state is constant within each element,
  and is least accurate right at supports and free edges, where it falls back on the
  element shear force.
- A temperature per ply (`ThroughThicknessProfile`) is a load of the native linear solvers
  only: the CalculiX and Nastran decks refuse it.
- The Nastran adapter has not been run against a licensed Nastran install.
- The isogeometric blades (`KernelBladeShell`, `KernelBladeReissnerMindlinShell`) make
  patches of the skins and webs only, so on a medial trailing edge they leave the bond
  out; mesh them from a blade with `trailing_edge="pinch"`.
- The isogeometric Kirchhoff-Love patch has a dense stiffness per patch (joined patches
  go into one sparse system). Its projected membrane holds the thin hemisphere and roof
  on coarse spans, but the thin pinched cylinder still needs about 16 spans (0.64 at
  8 × 8, R/t = 1000). Joined patches need matching splines along each seam, and
  `KernelBladeShell` takes one laminate per partition (no ply drops along the span), no
  ribs and no tip closure. Its tip twist on the Example 29 blade is 1.4% below the
  curved Quad8 mesh (0.14% with the caps centred;
  [Example 34](../../examples/34_isogeometric_blade/)): FSDT walls relax where the offset caps meet the
  webs, which a solid section does not ([bug log SO-006](../d/D6_bug_log.md#so-006)). The Reissner-Mindlin
  blade, `KernelBladeReissnerMindlinShell`, is within 0.3% there; its patch stiffnesses
  are dense too, and with six unknowns a control point it takes longer (about two and a
  half minutes for 10,074 DOFs).

## Performance

A linear static solve factorises the stiffness once and reuses it for every load
case. The sparse solver scales to the 80k-DOF blade meshes of
[Example 30](../../examples/30_mesh_convergence/) in under five minutes each
(Example 15 compares the solvers). The nonlinear solver evaluates the elements of one
type together in stacked NumPy arrays.

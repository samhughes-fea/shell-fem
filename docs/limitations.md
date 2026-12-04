# Limitations

- The analyses are linear and small-deflection; a geometrically nonlinear solver is in
  progress (see [solvers](guide/solvers.md#geometric-nonlinearity)).
- There is no progressive damage or stiffness degradation: failure criteria report
  first-ply failure only.
- Tri3, Quad4 and Quad8 are flat facets (warped elements raise a warning); use
  `quad8_curved`, `quad4_curved` or `tri6` where curvature matters.
- Tri6's tied (MITC6) membrane reproduces a constant membrane strain only approximately
  on elements with strongly curved in-plane edges (a few percent).
- Penalty CLPT on curved shells holds up only on Quad4; use FSDT, or DKQ / DKT for
  Kirchhoff-Love kinematics.
- Flat facets with laminates offset from the reference surface under-predict the torsional
  stiffness of thick-walled closed sections (GJ of a tube about 7% low at t/R = 0.02 and
  35% low at 0.06 with the skin on its outer surface). The geometry kernel therefore
  meshes skins on their mid-surface, which brings Quad4 and curved Quad8 within 0.5%.
- Mid-surface blade meshes are inset from the outer mould line by half the skin
  thickness, so EA and mass are typically 1–2% below thin-wall tools such as PreComp on
  thick blade sections.
- Gmsh cells other than Tri3, Tri6, Quad4 and Quad8 are rejected with a clear error.
- The shells carry no through-thickness normal strain, so σ3 comes from
  `EquilibriumStressRecoverer` or from layered solids.
- `beam_section_properties` needs a prismatic segment long enough for end effects to die
  out before the middle fifth: about 8 chords for uncoupled layups and 12 for
  bend-twist-coupled caps. A tapered blade is handled one station at a time.
- Equilibrium recovery assumes the hygrothermal state is constant within each element,
  and is least accurate right at supports and free edges.
- The Nastran adapter has not been run against a licensed Nastran install.

The [README](https://github.com/samhughes-fea/shell-fem#limitations) has the full
list with the numbers behind each item.
- The isogeometric Kirchhoff-Love patch has a dense stiffness per patch (patches are
  joined into one sparse system). Its projected membrane holds the thin hemisphere and
  roof on coarse spans, but the thin pinched cylinder still needs about 16 spans (0.64 at
  8 × 8, R/t = 1000). Joined patches need matching splines along each seam, and
  `KernelBladeShell` takes one laminate per partition (no ply drops along the span), no
  ribs and no tip closure. Its tip twist on the Example 29 blade is 1.4% below the
  curved Quad8 mesh, for a reason not yet found.

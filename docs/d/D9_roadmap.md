# D9 · Roadmap

**Audience: internal.** What is planned, in rough order. GitHub
[issues](https://github.com/samhughes-fea/shell-fem/issues) holds the live state; this
page says why.

## Next

- **Multi-patch isogeometric shells.** Join kernel partitions into one Kirchhoff-Love
  shell with bending strips or Nitsche coupling, so a whole blade can run on splines
  ([R5](../r/R5_isogeometric.md)).
- **Converge the blade collapse load.** Example 35's collapse is shear-web buckling,
  and its load still falls 4.6% between the two finest meshes (81k DOF). A finer web
  mesh (or a web-refined partition) would close it without refining the whole blade
  ([V5](../v/V5_nonlinear.md)).
- **Generated V tables.** Compute the tables of the V manual at each docs build from
  the verification functions, as the constitutive model does, so they cannot drift
  from the code.
- **Close the open bug log entries** ([D6](D6_bug_log.md)).

## Later

- **Trailing-edge closure.** Mesh the last part of the chord that the kernel closes
  today; it is the largest difference in edge bending against PreComp
  ([V6](../v/V6_blades.md)).
- **Doctests in the API pages**, once examples in the docstrings are short enough to
  run in CI.

## Not planned

Blade geometry and meshing (the kernel's), ply constitutive laws (the constitutive
model's), cross-section and beam models (the section model and 1d-fem): see
[SCOPE.md](../../SCOPE.md).

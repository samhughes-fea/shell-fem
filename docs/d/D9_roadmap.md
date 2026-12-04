# D9 · Roadmap

**Audience: internal.** What is planned, in rough order. GitHub
[issues](https://github.com/samhughes-fea/shell-fem/issues) holds the live state; this
page says why.

## Next

- **Multi-patch isogeometric shells.** Join kernel partitions into one Kirchhoff-Love
  shell with bending strips or Nitsche coupling, so a whole blade can run on splines
  ([R5](../r/R5_isogeometric.md)).
- **Follower pressure and arc-length.** The Newton solver has dead loads and
  displacement control; aerodynamic pressure and post-buckling of panels need both
  ([R8](../r/R8_corotational.md)).
- **Generated V tables.** Compute the tables of the V manual at each docs build from
  the verification functions, as the constitutive model does, so they cannot drift
  from the code.
- **Close the open bug log entries** ([D6](D6_bug_log.md)).
- **Remove the deprecated solver backends in 0.4.0.** Move the CalculiX cross-check
  examples (07, 25, 32) out with them and rewrite examples 02 and 15 on the native
  solvers ([DEPRECATED](https://github.com/samhughes-fea/shell-fem/blob/main/docs/conventions/DEPRECATED.md)).

## Later

- **Trailing-edge closure.** Mesh the last part of the chord that the kernel closes
  today; it is the largest difference in edge bending against PreComp
  ([V6](../v/V6_blades.md)).
- **Doctests in the API pages**, once examples in the docstrings are short enough to
  run in CI.

## Not planned

Blade geometry and meshing (the kernel's), ply constitutive laws (the constitutive
model's), cross-section and beam models (the section model and 1d-fem), and adapters to
other solvers (the orchestrator's): see
[SCOPE.md](../../SCOPE.md).

# D9 · Roadmap

**Audience: internal.** What is planned, in rough order. GitHub
[issues](https://github.com/samhughes-fea/shell-fem/issues) holds the live state; this
page says why.

## Next

- **Multi-patch isogeometric shells.** Join kernel partitions into one Kirchhoff-Love
  shell with bending strips or Nitsche coupling, so a whole blade can run on splines
  ([R5](../r/R5_isogeometric.md)).
- **Generated V tables.** Compute the tables of the V manual at each docs build from
  the verification functions, as the constitutive model does, so they cannot drift
  from the code.
- **Close the open bug log entries** ([D6](D6_bug_log.md)).

## Reference cases for the section model

shell-fem has no plan of its own in this round. Its next work is the verification
cases that the generalised anisotropic-section-model compares with, in the order the
section model needs them. The section-model item each case checks is named in that
repository's long-term roadmap. Each case is a shell-fem verification case and an
example; its results are compared, never handed to the section model as inputs
([SCOPE.md](../../SCOPE.md#boundaries-with-the-neighbours)).

| Ref | Case | Section-model item it checks | Check on the shell-fem side |
| --- | --- | --- | --- |
| R1 | Short cantilever boxes with pressure, gravity and centrifugal loads | P4 (merged there) | Converges with mesh; matches a closed form for a pressurised tube |
| R2 | Curved and pretwisted closed boxes, isotropic and laminated, including ±45 stacks | P6 general operator, G1, G5 | Converges with mesh on quadratic elements |
| R3 | Tapered and cored boxes (follow-up E5) | P6 taper, G12 | Converges with mesh |
| R4 | Heated and moisture-loaded boxes: uniform, linear and per-ply through the wall, with the existing temperature loads | Steps 6.1 to 6.3, G14 | Matches a heated-tube closed form |
| R5 | Stress near a clamp and at a ply drop | P7 end effects | Converges near the feature; a solid model where the shell cannot resolve it |
| R6 | A blade with fibre angles varying per element from the ply book's rules | K4, plybook PB2 | Element angles equal the ply book's binding |
| R7 | A ply with a general anisotropic material | G10, laminate-constitutive-model L1 | Same result as the orthotropic card when given one |

Only two small code changes are needed, and both arrive through the laminate
callback that exists today:

- **R6:** a laminate per element from a ply book point binding.
- **R7:** the general material of laminate-constitutive-model, once its 0.10.0 ships
  (bump the pin per hard rule 19).

Status: all seven open. Boundaries checked on `main` at bf859e2 (v0.2.0).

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

# D9 · Roadmap

**Audience: internal.** What is planned, in rough order. GitHub
[issues](https://github.com/samhughes-fea/shell-fem/issues) holds the live state; this
page says why.

## Next

- **The MITC family, flat and curved ([V10](../v/V10_opensg_elements.md)).** Offer
  OpenSG's element family with both the Mindlin-Reissner (FSDT) and Kirchhoff-Love
  (CLPT) sections: MITC4+ (done: `quad4_mitc4p`, curved Quad4 with the MITC4+ membrane tying), MITC3+ (done: `tri3_mitc3p`, curved
  Tri3 with the cubic rotation bubble), MITC9 on 8- and 9-node quads (done: `quad9_mitc9`,
  `quad8_mitc9`) and an untied Tri6 option (done: `tying="none"`). Each element is built on the curved degenerated-shell base
  of [R3](../r/R3_curved_shells.md), so it models doubly curved shells, which OpenSG's
  flat elements do not; on a flat element each must equal OpenSG's to round-off (V10),
  and on curved ones pass the obstacle course and the doubly curved (hyperboloid)
  locking tests ([V3](../v/V3_shell_obstacle_course.md)). Beyond parity (Sam, Dec 2026):
  every element, and the isogeometric shell, is shown on flat, singly curved and
  doubly curved shells (positive and negative Gaussian curvature), on regular and
  distorted meshes, in one V-manual matrix (done: [V11](../v/V11_curvature_matrix.md),
  Example 39). MITC4+ and MITC3+ converge slowly on the thin pinched
  cylinder (0.90 and 0.87 at 32 × 32, R/t = 1000): diagnosed as resolution of the
  load, not locking (done: the ladder, the published values and a graded mesh that
  reads 0.98 at 32 × 32 are in V11, so neither element changes). The untied Tri6
  gets a `ModelChecker` warning past span/thickness = 100 and the tied Tri6 a row in
  V11 (done). `tri3_mitc3p` 1 to 6% below
  the published MITC3+ on the pinched cylinder at R/t = 100 is the paper's column, not
  the element: a stand-alone MITC3+ from the papers matches the element and the
  published plates and eigenvalues, and misses the same cylinder column (done,
  [SO-001](D6_bug_log.md#so-001)).
- **The Reissner-Mindlin isogeometric shell ([R5](../r/R5_isogeometric.md)).** So the
  spline element has both theories, in four steps: the single patch in the displacement
  form (done: `ReissnerMindlinPatch`, `"iga3_rm"`); the projection of its transverse
  shear and membrane strains against locking (done: `shear="projected"`,
  `membrane="projected"`, the defaults); joined patches and the blade (done: `ReissnerMindlinShell`,
  `KernelBladeReissnerMindlinShell`; the blade's twist is within 0.3% of curved Quad8,
  against 1.5% for the Kirchhoff-Love blade, Example 34); its row in the curvature
  matrix (done: it covers flat, singly and doubly curved shells within 0.7% on the fine
  mesh, [V11](../v/V11_curvature_matrix.md)). All four steps are done.
- **Multi-patch isogeometric shells.** Join kernel partitions into one Kirchhoff-Love
  shell with bending strips or Nitsche coupling, so a whole blade can run on splines
  ([R5](../r/R5_isogeometric.md)).
- **Generated V tables.** Compute the tables of the V manual at each docs build from
  the verification functions, as the constitutive model does, so they cannot drift
  from the code.
- **Close the open bug log entries** ([D6](D6_bug_log.md)).
- **Examples bind laminates by wall label.** Examples 20, 21, 24, 29, 34 and 36 still
  give `build` a laminate per wall kind, which is deprecated (#118) and removed in
  0.4.0: move them to the kernel's wall labels or to `build_layered` with a ply book.

## Reference cases for the section model

Beside its own element work above, shell-fem owes the generalised
anisotropic-section-model the verification cases it compares with, listed in the order
the section model needs them. The section-model item each case checks is named in that
repository's long-term roadmap. Each case is a shell-fem verification case and an
example; its results are compared, never handed to the section model as inputs
([SCOPE.md](../../SCOPE.md#boundaries-with-the-neighbours)).

| Ref | Case | Section-model item it checks | Check on the shell-fem side |
| --- | --- | --- | --- |
| R1 | Short cantilever boxes with pressure, gravity and centrifugal loads (done: [V12](../v/V12_section_reference_cases.md), Example 40) | P4 (merged there) | Converges with mesh; matches a closed form for a pressurised tube |
| R2 | Curved and pretwisted closed boxes, isotropic and laminated, including ±45 stacks (done as elliptical tubes from the kernel: [V12](../v/V12_section_reference_cases.md), Example 41) | P6 general operator, G1, G5 | Converges with mesh on quadratic elements |
| R3 | Tapered and cored boxes (follow-up E5) (done as tapered and sandwich tubes: [V12](../v/V12_section_reference_cases.md), Example 42) | P6 taper, G12 | Converges with mesh |
| R4 | Heated and moisture-loaded boxes: uniform, linear and per-ply through the wall, with the existing temperature loads (done as tubes, uniform and linear; per-ply is not a load the shell has: [V12](../v/V12_section_reference_cases.md), Example 43) | Steps 6.1 to 6.3, G14 | Matches a heated-tube closed form |
| R5 | Stress near a clamp and at a ply drop (done on the R1 box; the solid detail is Example 22's: [V12](../v/V12_section_reference_cases.md), Example 44) | P7 end effects | Converges near the feature; a solid model where the shell cannot resolve it |
| R6 | A blade with fibre angles varying per element from the ply book's rules | K4, plybook PB2 | Element angles equal the ply book's binding |
| R7 | A ply with a general anisotropic material (done: [V12](../v/V12_section_reference_cases.md)) | G10, laminate-constitutive-model L1 | Same result as the orthotropic card when given one |
| R8 | Prestressed and spinning boxes: natural frequencies about a centrifugal or named-load prestress, and whirl (forward and backward) about a spin axis | B1 section dynamics (G15, P8) | Spinning thin ring matches the closed form, Bryan's split included; a rotating cantilever plate's Campbell diagram |

R1 to R7 need only two small code changes, and both arrive through the laminate
callback that exists today:

- **R6:** a laminate per element from a ply book point binding. Boundary settled on
  18 Dec (kernel decision 0051, plybook decision 0004): the kernel evaluates a ply
  book's fibre rules into `layer_angles`, `build_layered` passes them on as `angles=`
  (done here), and plybook binds them (its P9). Left: plybook's `angles=`, a kernel
  release with the rules, then the R6 case. R6 is built ([V12](../v/V12_section_reference_cases.md),
  Example 45): a tube with a geodesic tape, running in CI on kernel v0.9.16.
- **R7:** the general material of laminate-constitutive-model (done; the pin is at
  0.12.0).

R8 needs a feature, not a small change
([#140](https://github.com/samhughes-fea/shell-fem/issues/140)): free vibration
([R12](../r/R12_free_vibration.md)) and the buckling geometric stiffness exist, but
there is no modal solve about a prestressed state, no spin-softening stiffness and no
Coriolis matrix. Needed: a prestressed modal state that takes a static solution's
stresses into K + K_sigma, spin softening and Coriolis matrices from the mass about a
spin axis, and the quadratic (gyroscopic) eigen solve
(K + K_sigma - Omega^2 M_soft) + i omega G - omega^2 M. Until then the section model
checks its rotating spectrum against closed forms only.

Status: R1 to R7 done, R8 open. Boundaries checked on `main` at bf859e2 (v0.2.0).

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

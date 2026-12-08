# D6 · Bug log

**Audience: internal.** The curated record of defects, by area, under the shared
[bug log rules](https://github.com/samhughes-fea/repository-guidelines/blob/main/standards/documentation.md#bug-and-feature-logs):
an entry is written when the defect is found, completed when it is fixed, and never
deleted. GitHub issues stays the live tracker.

| ID | Area | Summary | Status | Issue |
|---|---|---|---|---|
| [PR-001](#pr-001) | pre-processing | Kernel-mesh `build()` picks the laminate at the element centroid, not at the station the kernel's thickness and offset come from | Open | [#46](https://github.com/samhughes-fea/shell-fem/issues/46) |
| [PR-002](#pr-002) | pre-processing | A drape-field test fails when two element centroids tie between drape table points | Open | [#47](https://github.com/samhughes-fea/shell-fem/issues/47) |
| [EX-002](#ex-002) | examples | Example 36 puts CalculiX's 2.3% lower blade twist down to the open tip; it is the cap offset at CalculiX's knots | Fixed (#103) | [#101](https://github.com/samhughes-fea/shell-fem/issues/101) |
| [PK-001](#pk-001) | packaging | `apply_operating_temperature` is imported from the constitutive model instead of owned here | Fixed (#81) | [#57](https://github.com/samhughes-fea/shell-fem/issues/57) |
| [PK-002](#pk-002) | packaging | Tests fail on Windows: text files are read and written without an encoding, so the locale code page (cp1252) is used | Fixed (#97) | [#96](https://github.com/samhughes-fea/shell-fem/issues/96) |

Areas: `PR` pre-processing, `SO` solvers, `PO` post-processing, `EX` examples, `PK`
packaging.

## Pre-processing (PR)

### PR-001

**Status:** Open. The laminate an element gets and the thickness and offset the kernel
gives it can come from different stations near a ply drop. See the issue.

### PR-002

**Status:** Open. A tie in the drape table lookup makes the test order-dependent. See
the issue.

## Examples (EX)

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

## Fixed

Defects fixed before this log began are in the
[changelog](https://github.com/samhughes-fea/shell-fem/blob/main/CHANGELOG.md):
among them the warped-element rigid-body failure (fixed by the warping correction,
[V3](../v/V3_shell_obstacle_course.md)), sectional forces applied away from the pitch
axis (#28), and the rib and tip material axes (#49).

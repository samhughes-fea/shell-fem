# D6 · Bug log

**Audience: internal.** The curated record of defects, by area, under the shared
[bug log rules](https://github.com/samhughes-fea/repository-guidelines/blob/main/standards/documentation.md#bug-and-feature-logs):
an entry is written when the defect is found, completed when it is fixed, and never
deleted. GitHub issues stays the live tracker.

| ID | Area | Summary | Status | Issue |
|---|---|---|---|---|
| [PR-001](#pr-001) | pre-processing | Kernel-mesh `build()` picks the laminate at the element centroid, not at the station the kernel's thickness and offset come from | Open | [#46](https://github.com/samhughes-fea/shell-fem/issues/46) |
| [PR-002](#pr-002) | pre-processing | A drape-field test fails when two element centroids tie between drape table points | Open | [#47](https://github.com/samhughes-fea/shell-fem/issues/47) |
| [PK-001](#pk-001) | packaging | `apply_operating_temperature` is imported from the constitutive model instead of owned here | Fixed (#81) | [#57](https://github.com/samhughes-fea/shell-fem/issues/57) |
| [PK-002](#pk-002) | packaging | Tests fail on Windows: text files are read and written without an encoding, so the locale code page (cp1252) is used | Fixed (#97) | [#96](https://github.com/samhughes-fea/shell-fem/issues/96) |
| [EX-001](#ex-001) | examples | Example 35's mesh ladder refines the shear webs 2, 3 and 4 elements deep, not at the ladder's ratio, so the collapse convergence check (roadmap D9) misreads | Open | [#100](https://github.com/samhughes-fea/shell-fem/issues/100) |

Areas: `PR` pre-processing, `SO` solvers, `PO` post-processing, `EX` examples, `PK`
packaging.

## Pre-processing (PR)

### PR-001

**Status:** Open. The laminate an element gets and the thickness and offset the kernel
gives it can come from different stations near a ply drop. See the issue.

### PR-002

**Status:** Open. A tie in the drape table lookup makes the test order-dependent. See
the issue.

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

**Status:** Open. See the issue.

## Fixed

Defects fixed before this log began are in the
[changelog](https://github.com/samhughes-fea/shell-fem/blob/main/CHANGELOG.md):
among them the warped-element rigid-body failure (fixed by the warping correction,
[V3](../v/V3_shell_obstacle_course.md)), sectional forces applied away from the pitch
axis (#28), and the rib and tip material axes (#49).

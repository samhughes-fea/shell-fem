# D4 · Releases and dependencies

## Making a release

The rules are in [RELEASING.md](../../RELEASING.md) and the shared releasing
standard. A release is a pull request titled `chore(release): prepare X.Y.Z` that sets
`__version__` in `src/shell_fem/__init__.py` and moves the `## [Unreleased]` notes in
`CHANGELOG.md` under `## [X.Y.Z] - YYYY-MM-DD`, with the version and date in
`CITATION.cff`. `release.yml` tags and releases its
squash commit. Nobody pushes or moves a tag by hand.

## Dependencies

shell-fem depends on two suite packages, and Example 49 on a third, pinned by tag in `requirements/`:

| Package | Pin file | Used for |
|---|---|---|
| implicit-geometry-kernel | `requirements/geometry.txt` | blade geometry, the curved shell mesh, exact surface normals and curvature |
| laminate-constitutive-model | `requirements/suite.txt` | plies, laminates, section models, failure |
| bem | `requirements/suite.txt` | examples only: the added mass coefficient of Example 49 |

Release those first, then bump the pins here (and the floors in `pyproject.toml`) in
the pull request that needs them. The kernel's consumer check installs
`requirements/suite.txt` over its own checkout, so the pin has one home.

## History

| Version | Date | Holds |
|---|---|---|
| 0.1.0 | 2026-11-05 | the package split from the earlier monorepo |
| 0.2.0 | 2026-11-11 | the process-step layout |
| 0.3.0 | 2026-12-27 | kernel blade meshes, curved, MITC, DKT/DKQ and isogeometric shells, buckling, nonlinear statics, vibration of spinning structures, a state per ply, reference cases R1 to R8 ([D7](D7_feature_log.md), [#239](https://github.com/samhughes-fea/shell-fem/pull/239)) |

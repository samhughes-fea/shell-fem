<!-- guidelines:start (shared development standard 0.2.1; edit it there, not here) -->
## Shared rules

These rules hold in every tool repository. The full standard, with the reason
for each rule, is in the [development guidelines](https://github.com/samhughes-fea/repository-guidelines/blob/main/standards). The rules under
"Hard rules" below this block are this repository's own.

1. **Read before changing.** This file, then `SCOPE.md`.
2. **Work through pull requests.** `main` is protected. One concern per pull
   request; the title is a Conventional Commit
   ([commits](https://github.com/samhughes-fea/repository-guidelines/blob/main/standards/commits.md)) and becomes the squash commit.
3. **Keep the plan doc current** in the same pull request as the work.
4. **No private data.** Never commit confidential inputs or name a private
   project ([data and security](https://github.com/samhughes-fea/repository-guidelines/blob/main/standards/data-and-security.md)).
5. **Generic source.** `src/` and `tests/` never name or special-case a
   downstream project.
6. **Deprecate before removing** ([API stability](https://github.com/samhughes-fea/repository-guidelines/blob/main/standards/api-stability.md)).
7. **Golden numbers move only on purpose**, with the `golden-change` label and
   the reason in the changelog.
8. **Never remove `needs-decision`**; record a lasting decision in `docs/decisions/`.
9. **Releases follow the workflow.** Prepare the release pull request; never push
   or move a tag ([releasing](https://github.com/samhughes-fea/repository-guidelines/blob/main/standards/releasing.md)).
10. **Label everything**: one type, its areas, any flag, using only labels
    that exist; never create one ([labels](https://github.com/samhughes-fea/repository-guidelines/blob/main/standards/labels.md)).
11. **Example figures are committed** and embedded in the example README; commit a
    regenerated PNG only when the example's subject changed.
12. **Re-run only what failed** while fixing a failing check.
<!-- guidelines:end -->

Read this before changing the repository. It applies to people and to coding
agents alike. [SCOPE.md](SCOPE.md) says what belongs here;
[CONTRIBUTING.md](CONTRIBUTING.md) lists the checks.

## Hard rules

These are this repository's own rules, numbered on from the shared ones above.

13. **Imports point down.** shell-fem builds on implicit-geometry-kernel and
    laminate-constitutive-model, and never imports anisotropic-section-model,
    1d-fem or the old package names. `tests/test_import_boundary.py` checks every
    import, including ones inside functions.
14. **Geometry comes from the kernel.** Blade and section geometry, and the shell
    mesh of a lofted blade, are the kernel's. A geometry gap found here is a kernel
    to-do, not a local workaround. Gmsh meshing stays optional (`[gmsh]`) and is
    used for comparison and refinement studies.
15. **Layout.** Code lives under `pre_processing/`, `processing/`,
    `post_processing/`, `simulation_runner/` and `verification/`, one class per
    process step.
16. **Pinned dependencies.** The kernel and the constitutive model are installed by
    tag in `tests.yml`; bump both pins in the same PR as the code that needs them.

## Working conventions

- Commit scopes are listed in [pr-title.yml](.github/workflows/pr-title.yml) (set in the
  guidelines' `repos.yml`); `area:` labels are its scopes there, with their descriptions.
- Run the checks in [CONTRIBUTING.md](CONTRIBUTING.md) before pushing.

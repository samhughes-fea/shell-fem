# D2 · Contributing and workflow

The shared rules are in the development guidelines and in
[AGENTS.md](../../AGENTS.md); [CONTRIBUTING.md](../../CONTRIBUTING.md) lists the
checks. This page walks a change through them.

## A change end to end

1. Read [AGENTS.md](../../AGENTS.md) and [SCOPE.md](../../SCOPE.md).
2. Branch from `main` and make one change. The pull request title is a Conventional
   Commit with a scope from `pr-title.yml` (for example `feat(pre-processing): …`), and
   becomes the squash commit.
3. Add a `CHANGELOG.md` line under `## [Unreleased]`, ending with the pull request
   number.
4. Update the docs in the same pull request: the R page for new theory, the V page for
   new evidence, [U8](../u/U8_choosing_an_element.md) for a new element, and the API
   page under `docs/api/` for a new public name.
5. Run the checks of [D3](D3_testing.md); label the pull request (one type, its
   areas).
6. A change that moves a golden number takes the `golden-change` label and says why in
   the changelog.

## This repository's rules

- Imports point down; geometry comes from the kernel.
- Code lives under `pre_processing/`, `processing/`, `post_processing/`,
  `simulation_runner/` and `verification/`, one class per process step.
- The kernel and the constitutive model are pinned by tag in `requirements/`; bump a
  pin in the same pull request as the code that needs it.
- Example figures are committed and embedded in the example README; commit a
  regenerated figure only when the example's subject changed.

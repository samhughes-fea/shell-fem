# Releasing

The rules are the shared standard's
[releasing](https://github.com/samhughes-fea/repository-guidelines/blob/main/standards/releasing.md) and
[versioning](https://github.com/samhughes-fea/repository-guidelines/blob/main/standards/versioning.md): a release is a pull request
titled `chore(release): prepare X.Y.Z`, and the synced `release.yml` tags and
releases its squash commit when it merges. Never push or move a tag by hand.

This repository's specifics:

- `__version__` lives in `src/shell_fem/__init__.py`; `pyproject.toml` reads it
  from there.
- The release PR moves the `## [Unreleased]` notes in `CHANGELOG.md` under
  `## [X.Y.Z] - YYYY-MM-DD`, and sets `version` and `date-released` in
  `CITATION.cff`.
- shell-fem depends on implicit-geometry-kernel and laminate-constitutive-model by
  tag, so release those first and bump the pins in `tests.yml` (and the minimum versions in `pyproject.toml`).
- PyPI: not published. To publish, add a `publish` job to `release.yml` as the
  [releasing standard](https://github.com/samhughes-fea/repository-guidelines/blob/main/standards/releasing.md) describes, a PyPI trusted publisher
  for `shell-fem` (workflow `release.yml`, environment `pypi`), and the `pypi`
  environment in the repository settings.

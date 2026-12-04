"""Publish the worked examples (``examples/*/README.md``) as pages of the U manual.

The example READMEs and their committed figures are the single source; nothing is
copied into ``docs/`` by hand. At ``builder-inited`` this extension writes one page per
example into ``docs/u/examples/`` (git-ignored), with its links rewritten for the new
location: another example becomes a link to that example's page, a figure keeps
pointing at the committed file, and anything else in the repository is left as a
relative path for ``repo_links`` to turn into a GitHub link (or to warn about, if the
file does not exist).
"""

from __future__ import annotations

import posixpath
import re
import shutil
from pathlib import Path

LINK = re.compile(r"(!?\[[^\]]*\]\()([^)\s]+)(\))")
OUT = "u/examples"


def _rewrite(target: str, src_dir: str, root: Path) -> str:
    if re.match(r"^[a-z][a-z0-9+.-]*:", target) or target.startswith(("#", "/")):
        return target
    path, _, anchor = target.partition("#")
    anchor = f"#{anchor}" if anchor else ""
    repo_path = posixpath.normpath(posixpath.join(src_dir, path))
    disk = root / repo_path
    parts = repo_path.split("/")
    if len(parts) >= 2 and parts[0] == "examples" and (
        (disk.is_dir() and (disk / "README.md").is_file()) or disk.name == "README.md"
    ):
        name = parts[1]
        if name != "README.md":
            return f"{name}.md{anchor}"
    if repo_path == "examples" or repo_path == "examples/README.md":
        return f"index.md{anchor}"
    return posixpath.relpath(repo_path, f"docs/{OUT}") + anchor


def _page(readme: Path, root: Path) -> str:
    src_dir = readme.parent.relative_to(root).as_posix()
    text = readme.read_text(encoding="utf-8")
    return LINK.sub(lambda m: m.group(1) + _rewrite(m.group(2), src_dir, root) + m.group(3), text)


def write_pages(app) -> None:
    root = Path(app.confdir).parent
    out = Path(app.confdir) / OUT
    if out.exists():
        shutil.rmtree(out)
    out.mkdir(parents=True)
    index = _page(root / "examples" / "README.md", root)
    names = []
    for readme in sorted((root / "examples").glob("*/README.md")):
        if readme.parent.name.startswith("_"):
            continue
        names.append(readme.parent.name)
        (out / f"{readme.parent.name}.md").write_text(_page(readme, root), encoding="utf-8")
    toctree = "\n\n```{toctree}\n:hidden:\n:maxdepth: 1\n\n" + "\n".join(names) + "\n```\n"
    (out / "index.md").write_text(index.rstrip() + toctree, encoding="utf-8")


def setup(app):
    app.connect("builder-inited", write_pages)
    return {"parallel_read_safe": True, "parallel_write_safe": True}

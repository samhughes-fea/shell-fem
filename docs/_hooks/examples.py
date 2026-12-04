"""MkDocs hook: publish the worked examples (examples/) inside the site.

The example READMEs and their committed figures are the single source; this hook adds
them to the build as generated files, so nothing is copied into docs/. Links that
point at an example page or figure stay relative; links to scripts, source files and
anything else in the repository become GitHub links.
"""

from __future__ import annotations

import posixpath
import re
from pathlib import Path

from mkdocs.structure.files import File, Files

REPO_URL = "https://github.com/samhughes-fea/shell-fem"
IMAGE_SUFFIXES = {".png", ".svg", ".gif", ".jpg", ".jpeg"}
LINK = re.compile(r"(!?\[[^\]]*\]\()([^)\s]+)(\))")


def _root(config) -> Path:
    return Path(config.config_file_path).resolve().parent


def _example_pages(root: Path) -> list:
    """Nav entries for every example with a README, titled by its first heading."""
    pages = []
    for readme in sorted((root / "examples").glob("*/README.md")):
        first = next((line for line in readme.read_text(encoding="utf-8").splitlines() if line.startswith("# ")), "")
        title = first[2:].strip() or readme.parent.name
        pages.append({title: f"examples/{readme.parent.name}/index.md"})
    return pages


def on_config(config):
    """Expand the nav entry ``examples/index.md`` into the index and one page per example."""
    root = _root(config)
    for i, entry in enumerate(config.nav or []):
        if isinstance(entry, dict) and entry.get("Examples") == "examples/index.md":
            config.nav[i] = {"Examples": [{"Overview": "examples/index.md"}, *_example_pages(root)]}
    return config


def on_files(files: Files, config) -> Files:
    root = _root(config)
    for path in sorted((root / "examples").rglob("*")):
        if not path.is_file() or "vtk" in path.parts or "_shared" in path.parts:
            continue
        rel = path.relative_to(root).as_posix()
        if path.name == "README.md":
            rel = rel[: -len("README.md")] + "index.md"
        elif path.suffix.lower() not in IMAGE_SUFFIXES:
            continue
        files.append(File.generated(config, rel, abs_src_path=str(path)))
    return files


def _rewrite(target: str, page_dir: str, root: Path) -> str:
    if re.match(r"^[a-z][a-z0-9+.-]*:", target) or target.startswith(("#", "/")):
        return target
    path, _, anchor = target.partition("#")
    anchor = f"#{anchor}" if anchor else ""
    repo_path = posixpath.normpath(posixpath.join(page_dir, path))
    disk = root / repo_path
    in_examples = repo_path == "examples" or repo_path.startswith("examples/")
    if in_examples and disk.is_dir() and (disk / "README.md").is_file():
        return posixpath.relpath(posixpath.join(repo_path, "index.md"), page_dir) + anchor
    if in_examples and disk.name == "README.md":
        return posixpath.relpath(posixpath.join(posixpath.dirname(repo_path), "index.md"), page_dir) + anchor
    if in_examples and disk.suffix.lower() in IMAGE_SUFFIXES:
        return target
    kind = "tree" if disk.is_dir() else "blob"
    return f"{REPO_URL}/{kind}/main/{repo_path}{anchor}"


def on_page_markdown(markdown: str, page, config, files) -> str:
    src = page.file.src_uri
    if not src.startswith("examples/"):
        return markdown
    root = _root(config)
    page_dir = posixpath.dirname(src)
    return LINK.sub(lambda m: m.group(1) + _rewrite(m.group(2), page_dir, root) + m.group(3), markdown)

"""Sphinx configuration for the napari-ops-visualizer docs (brieflow-style layout)."""
import subprocess
from pathlib import Path

project = "napari-ops-visualizer"
author = "napari-ops-visualizer contributors"
copyright = "2026, napari-ops-visualizer contributors"
# The commit every page's content was checked against. Bump deliberately, after
# re-verifying chapter 4 against the then-current viewer; the build-time
# `release` below drifts on its own as the branch moves.
DOCUMENTED_COMMIT = "fc7e571"


def _git(*args) -> str:
    try:
        out = subprocess.check_output(["git", *args], cwd=Path(__file__).parent,
                                      text=True, stderr=subprocess.DEVNULL).strip()
        return out or "unknown"
    except Exception:
        return "unknown"


release = _git("describe", "--tags", "--always")
version = _git("rev-parse", "--short", "HEAD")

extensions = ["myst_parser"]
myst_enable_extensions = ["colon_fence", "substitution"]
myst_heading_anchors = 3   # cross-page #anchors (chapter 3 -> chapter 2 Cheaha section)
# Backticks live here, not in index.md: MyST does not expand {{ }} inside an
# inline-code span, so wrapping the placeholder in the page renders it literally.
myst_substitutions = {"release": f"`{release}`", "documented_commit": f"`{DOCUMENTED_COMMIT}`"}
source_suffix = {".md": "markdown"}
root_doc = "index"
exclude_patterns = ["_build"]
html_theme = "sphinx_rtd_theme"
html_title = f"{project} {release}"

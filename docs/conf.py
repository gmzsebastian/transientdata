"""Sphinx configuration. Build with: python -m sphinx -W docs docs/_build/html"""

from transientdata import __version__

project = "transientdata"
author = "Sebastian Gomez"
copyright = "2026, Sebastian Gomez"
version = release = __version__

extensions = [
    "myst_parser",
    "sphinx.ext.autodoc",
    "sphinx.ext.viewcode",
    "sphinx_copybutton",
]
exclude_patterns = ["_build"]

# Write pages in Markdown. Give every heading down to level 3 a link target.
myst_enable_extensions = ["colon_fence", "deflist", "dollarmath"]
myst_heading_anchors = 3

html_theme = "sphinx_rtd_theme"
html_title = f"transientdata {release}"
html_static_path = ["_static"]
html_theme_options = {"navigation_depth": 3, "collapse_navigation": False}
html_context = {
    "display_github": True,
    "github_user": "gmzsebastian",
    "github_repo": "transientdata",
    "github_version": "main",
    "conf_py_path": "/docs/",
}

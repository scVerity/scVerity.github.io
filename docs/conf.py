"""Sphinx configuration for scVerity Tutorials (scverse / Scanpy Tutorials book template)."""

from __future__ import annotations

project = "scVerity 教程"
copyright = "2026, scVerity Contributors"
author = "scVerity Team"
language = "zh_CN"

extensions = [
    "myst_nb",
    "sphinx_design",
    "sphinx_copybutton",
    "sphinx_tabs.tabs",
    "sphinx.ext.mathjax",
]

myst_enable_extensions = [
    "colon_fence",
    "deflist",
    "dollarmath",
    "amsmath",
    "fieldlist",
    "attrs_inline",
]
myst_heading_anchors = 3

# Notebooks are pre-executed against real scVerity .h5ad outputs prior to commit
nb_execution_mode = "off"
nb_merge_streams = True

templates_path = ["_templates"]
exclude_patterns = ["_build", "Thumbs.db", ".DS_Store", "**.ipynb_checkpoints"]

html_theme = "sphinx_book_theme"
html_title = "scVerity 单细胞注释教程"
html_static_path = ["_static"]
html_css_files = ["custom.css"]

html_theme_options = {
    "repository_url": "https://github.com/scVerity/scVerity.github.io",
    "repository_branch": "main",
    "path_to_docs": "docs",
    "use_repository_button": True,
    "use_issues_button": False,
    "use_edit_page_button": False,
    "use_download_button": True,
    "use_fullscreen_button": True,
    "home_page_in_toc": True,
    "show_navbar_depth": 2,
    "max_navbar_depth": 3,
    "show_toc_level": 2,
    "navigation_with_keys": True,
}

copybutton_prompt_text = r">>> |\.\.\. |\$ |In \[\d*\]: | {2,5}\.\.\.: "
copybutton_prompt_is_regexp = True

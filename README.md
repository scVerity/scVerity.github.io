# scVerity Tutorials & Documentation (中文 / English)

Online documentation and pre-executed Jupyter Notebook tutorials for **scVerity** — an open-world three-stage closed-loop cell identity inference framework for single-cell transcriptomics:

- **🇨🇳 中文版在线教程**: <https://scverity.github.io/>
- **🌐 English Edition**: <https://scverity.github.io/en/>
- **Template Stack**: Official `Sphinx` + `sphinx-book-theme` + `myst-nb` + `sphinx-design` + `sphinx-copybutton` (`scverse` / `Scanpy Tutorials` standard), with 1-click page-level Chinese ↔ English switching, dark/light themes, full-text search, and pre-executed single-cell bioinformatics notebooks.

## Local Preview / 本地构建预览

```bash
pip install -r requirements.txt
sphinx-build -W -b html docs/zh site
sphinx-build -W -b html docs/en site/en
python3 -m http.server 8000 --directory site
```

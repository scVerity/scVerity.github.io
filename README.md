# scVerity 教程与方法学文档站点

本仓库托管 **scVerity**（单细胞转录组三阶段闭环细胞身份推断框架）的在线教程文档站点：

- **在线阅读地址**：<https://scverity.github.io/>
- **文档模板栈**：采用与 `scanpy-tutorials` / `scverse` / `Single-Cell Best Practices` 一致的官方 **`Sphinx` + `sphinx-book-theme` + `myst-nb` + `sphinx-design` + `sphinx-copybutton`** 构建，支持多篇章章节导航、Jupyter Notebook 实跑单元格（`In [1]` / `Out[1]`）原生渲染、全文离线检索与深浅色主题切换。

## 本地预览构建

```bash
pip install -r requirements.txt
sphinx-build -b html docs docs/_build/html
python3 -m http.server 8000 --directory docs/_build/html
```

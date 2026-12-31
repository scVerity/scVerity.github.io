# scVerity Tutorials & Documentation (中文 / English)

Online documentation and pre-executed single-cell bioinformatics tutorials for **scVerity** — an iterative three-stage cell-type annotation tool for human single-cell and single-nucleus RNA-seq:

- **中文版在线教程**: <https://scverity.github.io/>
- **English Edition**: <https://scverity.github.io/en/>
- **Source Code Repository (GitHub)**: <https://github.com/HorizonGazer/scVerity>
- **Pretrained Reference Weights & Public Datasets (Hugging Face)**: <https://huggingface.co/datasets/HorizonGazer/scVerity-assets>

## Local Build Preview / 本地构建预览

```bash
pip install -r requirements.txt
sphinx-build -W -b html docs/zh site
sphinx-build -W -b html docs/en site/en
python3 -m http.server 8000 --directory site
```

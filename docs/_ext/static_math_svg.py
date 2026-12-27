"""Build-time TeX -> self-contained inline SVG renderer for Sphinx (zero client-side JS)."""

from __future__ import annotations

import html
import itertools
import re
from typing import Any

from docutils import nodes
from sphinx.application import Sphinx
from sphinx.writers.html5 import HTML5Translator
import ziamath as zm

_COUNTER = itertools.count(1)
_VIEWBOX_RE = re.compile(r'viewBox="([^"]+)"')
_ROOT_OPEN_RE = re.compile(r"^<svg\b[^>]*>")


def _render_svg(tex: str, *, display: bool) -> str:
    cleaned = tex.strip()
    cleaned = cleaned.replace(r"\subset", r"\;\subset\;").replace(r"\times", r"\,\times\,")
    base_pt = 24.0
    scale = 1.08 if display else 1.05
    m = zm.Latex(
        cleaned,
        size=base_pt,
        color="currentColor",
        inline=not display,
        margin=0.8,
    )
    raw_svg = m.svg()
    vb_match = _VIEWBOX_RE.search(raw_svg)
    if not vb_match:
        raise ValueError(f"Missing viewBox in ziamath SVG for: {cleaned}")
    vb_str = vb_match.group(1)
    _, ymin_s, w_s, h_s = vb_str.split()
    ymin = float(ymin_s)
    svg_w = float(w_s)
    svg_h = float(h_s)

    em_w = (svg_w / base_pt) * scale
    em_h = (svg_h / base_pt) * scale
    descent_em = ((ymin + svg_h) / base_pt) * scale

    uid = next(_COUNTER)
    namespaced = re.sub(
        r'id="([^"]+)"',
        lambda match: f'id="scvm{uid}_{match.group(1)}"',
        raw_svg,
    )
    namespaced = re.sub(
        r'href="#([^"]+)"',
        lambda match: f'href="#scvm{uid}_{match.group(1)}"',
        namespaced,
    )

    aria = html.escape(cleaned, quote=True)
    style = (
        f"width:{em_w:.4f}em;height:{em_h:.4f}em;"
        f"vertical-align:-{descent_em:.4f}em;"
        "display:inline-block;overflow:visible;color:inherit;"
    )
    new_open = (
        f'<svg xmlns="http://www.w3.org/2000/svg" class="scv-math-svg" '
        f'viewBox="{vb_str}" role="img" focusable="false" '
        f'aria-label="{aria}" style="{style}">'
    )
    return _ROOT_OPEN_RE.sub(lambda _: new_open, namespaced, count=1)


def html_visit_math(self: HTML5Translator, node: nodes.math) -> None:
    tex = node.astext()
    svg = _render_svg(tex, display=False)
    self.body.append(f'<span class="scv-math-inline notranslate nohighlight">{svg}</span>')
    raise nodes.SkipNode


def html_visit_math_block(self: HTML5Translator, node: nodes.math_block) -> None:
    tex = node.astext()
    svg = _render_svg(tex, display=True)
    label_attr = ""
    if node.get("ids"):
        first_id = html.escape(str(node["ids"][0]), quote=True)
        label_attr = f' id="{first_id}"'
    self.body.append(
        f'<div class="scv-math-block notranslate nohighlight"{label_attr}>{svg}</div>\n'
    )
    raise nodes.SkipNode


def setup(app: Sphinx) -> dict[str, Any]:
    app.add_html_math_renderer(
        "static_math_svg",
        (html_visit_math, None),
        (html_visit_math_block, None),
    )
    return {
        "version": "1.0",
        "parallel_read_safe": True,
        "parallel_write_safe": True,
    }

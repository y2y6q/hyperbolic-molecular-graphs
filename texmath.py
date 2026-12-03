# -*- coding: utf-8 -*-
"""
Render display mathematics with real LaTeX (pdflatex + amsmath), for the
formulas and derivations on the slides.

    path, w_in, h_in = render(r"d_{\mathbb H}(u,v)=\operatorname{arcosh}(...)", pt=20)

`body` is math-mode LaTeX without the surrounding $...$; it is typeset in
\displaystyle, so \begin{aligned}...\end{aligned} gives multi-line derivations.
The returned size is the natural size at `pt` points, so formulas placed at the
returned size all share one type size. Output is cached by content hash.

Needs pdflatex and pdftocairo (TeX Live ships both).
"""

from __future__ import print_function

import hashlib
import os
import shutil
import subprocess
import tempfile

TEXBIN = r"E:\Latex\texlive\2024\bin\windows"
CACHE = "tex_png"
INK = "171717"

_DOC = r"""\documentclass[border=1pt]{standalone}
\usepackage[T1]{fontenc}
\usepackage{lmodern}
%% mathtools is deliberately NOT loaded: with it, a prime or an \operatorname
%% inside an `aligned` environment makes pdflatex abort here.
\usepackage{amsmath,amssymb}
\usepackage{xcolor}
\DeclareMathOperator{\arcosh}{arcosh}
\DeclareMathOperator{\diam}{diam}
\DeclareMathOperator*{\argmin}{arg\,min}
\begin{document}
\fontsize{%(pt)s}{%(lead)s}\selectfont\color[HTML]{%(color)s}%%
$\displaystyle %(body)s$%%
\end{document}
"""


def _tool(name):
    p = os.path.join(TEXBIN, name + ".exe")
    return p if os.path.exists(p) else name


def render(body, pt=20, color=INK, dpi=600, outdir=CACHE):
    if not os.path.isdir(outdir):
        os.makedirs(outdir)
    key = hashlib.md5(("%s|%s|%s|%s" % (body, pt, color, dpi)).encode("utf-8")).hexdigest()[:16]
    png = os.path.join(outdir, key + ".png")
    if not os.path.exists(png):
        work = tempfile.mkdtemp(prefix="tex_")
        try:
            src = os.path.join(work, "f.tex")
            with open(src, "w", encoding="utf-8") as fh:
                fh.write(_DOC % {"pt": pt, "lead": round(pt * 1.25, 1),
                                 "color": color, "body": body})
            r = subprocess.run([_tool("pdflatex"), "-interaction=nonstopmode",
                                "-halt-on-error", "f.tex"], cwd=work,
                               stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
            if r.returncode != 0:
                log = r.stdout.decode("utf-8", "replace")
                err = [l for l in log.splitlines() if l.startswith("!")]
                raise RuntimeError("LaTeX failed on %r: %s" % (body[:60], err[:3]))
            subprocess.run([_tool("pdftocairo"), "-png", "-r", str(dpi), "-transp",
                            "-singlefile", "f.pdf", "f"], cwd=work, check=True,
                           stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
            shutil.copy(os.path.join(work, "f.png"), png)
        finally:
            shutil.rmtree(work, ignore_errors=True)
    from PIL import Image
    im = Image.open(png)
    return png, im.width / float(dpi), im.height / float(dpi)


def par(text, width_in, pt=16, color=INK):
    """A paragraph of LaTeX text (with inline $...$ math) set ragged-right in a
    box exactly `width_in` inches wide: statements and proofs."""
    body = (r"\parbox{%.3fin}{\raggedright\setlength{\parskip}{0.45em}"
            r"\setlength{\parindent}{0pt}%s}" % (width_in, text))
    return render(body, pt=pt, color=color)


if __name__ == "__main__":
    for b in (r"d_{\mathbb H}(u,v)=\arcosh\!\Big(1+\frac{2\,|u-v|^2}{(1-|u|^2)(1-|v|^2)}\Big)",
              r"\begin{aligned} K&=-\frac{1}{\lambda^2}\,\Delta\log\lambda\\ &=-1\end{aligned}"):
        print(render(b, pt=20))

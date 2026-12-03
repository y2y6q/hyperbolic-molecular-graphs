# -*- coding: utf-8 -*-
"""Render LaTeX snippets to transparent PNGs in Computer Modern,
matching the maths images already used in the existing deck."""

import hashlib
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

matplotlib.rcParams["mathtext.fontset"] = "cm"
matplotlib.rcParams["font.family"] = "serif"
matplotlib.rcParams["font.serif"] = ["cmr10", "DejaVu Serif"]
matplotlib.rcParams["axes.unicode_minus"] = False

CACHE = "math_png"
INK = "#171717"


def render(latex, fontsize=26, color=INK, dpi=400, outdir=CACHE):
    """latex: a string WITHOUT surrounding $. Returns (path, width_in, height_in)."""
    if not os.path.isdir(outdir):
        os.makedirs(outdir)
    key = hashlib.md5(("%s|%s|%s|%s" % (latex, fontsize, color, dpi)).encode("utf-8")).hexdigest()[:16]
    path = os.path.join(outdir, key + ".png")

    fig = plt.figure(figsize=(0.1, 0.1))
    t = fig.text(0, 0, "$%s$" % latex, fontsize=fontsize, color=color)
    fig.canvas.draw()
    bbox = t.get_window_extent()
    w_in = bbox.width / fig.dpi
    h_in = bbox.height / fig.dpi
    plt.close(fig)

    fig = plt.figure(figsize=(w_in + 0.1, h_in + 0.1))
    fig.text(0.5, 0.5, "$%s$" % latex, fontsize=fontsize, color=color,
             ha="center", va="center")
    fig.savefig(path, dpi=dpi, transparent=True, bbox_inches="tight", pad_inches=0.02)
    plt.close(fig)

    from PIL import Image
    im = Image.open(path)
    return path, im.width / float(dpi), im.height / float(dpi)


if __name__ == "__main__":
    tests = [
        r"\gamma_{ab}\subseteq N_\delta(\gamma_{ac}\cup\gamma_{cb})",
        r"\delta_4(a,b,c,d)=\frac{S_{\max}-S_{\mathrm{mid}}}{2}",
        r"d_H(u,v)=\mathrm{arcosh}\left(1+\frac{2\|u-v\|^2}{(1-\|u\|^2)(1-\|v\|^2)}\right)",
        r"\mathrm{Stress}=\min_{s>0}\sqrt{\frac{\sum_{(i,j)\in P}\left[s\,d_M(z_i,z_j)-d_G(i,j)\right]^2}{\sum_{(i,j)\in P}d_G(i,j)^2}}",
        r"\hat p_q=\frac{\sum_{i\in S}\exp\left[-d_M(z_q,z_i)/\tau\right]y_i}{\sum_{i\in S}\exp\left[-d_M(z_q,z_i)/\tau\right]}",
        r"\frac{1}{K}d_G(i,j)-C\;\leq\;d_M(f(i),f(j))\;\leq\;K\,d_G(i,j)+C",
        r"|\partial B_r|=2\pi\sinh r \qquad |B_r|=2\pi(\cosh r-1)",
        r"\int_0^1\frac{2}{1-r^2}\,dr=\infty",
        r"T(i,j)=\frac{|A_i\cap A_j|}{|A_i\cup A_j|}",
    ]
    for s in tests:
        p, w, h = render(s)
        print("%6.2f x %5.2f in  %s" % (w, h, p))

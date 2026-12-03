# -*- coding: utf-8 -*-
"""Estimate text overflow and out-of-bounds shapes in a pptx."""
import math
import sys
from pptx import Presentation
from pptx.util import Emu

SLIDE_W, SLIDE_H = 13.3333, 7.5
CW = 0.52
LINE = 1.21


def est_height(tf, width_in):
    total = 0.0
    for p in tf.paragraphs:
        txt = "".join(r.text for r in p.runs)
        size, bold = 18.0, False
        for r in p.runs:
            if r.font.size:
                size = r.font.size.pt
            bold = bold or bool(r.font.bold)
        w_per_char = CW * size * (1.06 if bold else 1.0) / 72.0
        if not txt.strip():
            total += size * LINE / 72.0
            continue
        per_line = max(1, int(width_in / w_per_char))
        lines = max(1, int(math.ceil(len(txt) / float(per_line))))
        sa = p.space_after.pt if p.space_after is not None else 0.0
        total += lines * size * LINE / 72.0 + sa / 72.0
    return total


def main(path):
    prs = Presentation(path)
    problems = []
    for i, slide in enumerate(prs.slides, 1):
        cards = []
        for sh in slide.shapes:
            if sh.shape_type == 1 and sh.has_text_frame and not sh.text_frame.text.strip():
                cards.append((Emu(sh.left).inches, Emu(sh.top).inches,
                              Emu(sh.width).inches, Emu(sh.height).inches))
        for sh in slide.shapes:
            L, T = Emu(sh.left).inches, Emu(sh.top).inches
            W, H = Emu(sh.width).inches, Emu(sh.height).inches
            if L < -0.05 or T < -0.05 or L + W > SLIDE_W + 0.05 or T + H > SLIDE_H + 0.05:
                problems.append((i, "off-slide", "%s (%.2f,%.2f %.2fx%.2f)"
                                 % (sh.shape_type, L, T, W, H)))
            if not sh.has_text_frame or not sh.text_frame.text.strip():
                continue
            need = est_height(sh.text_frame, W)
            if T + need > SLIDE_H - 0.05:
                problems.append((i, "past slide bottom",
                                 "needs %.2f, ends %.2f: %r"
                                 % (need, T + need, sh.text_frame.text[:46])))
                continue
            best = None
            for cl, ct, cw, ch in cards:
                if (L >= cl - 0.03 and L + W <= cl + cw + 0.06
                        and ct - 0.03 <= T < ct + ch):
                    if best is None or ct > best[1]:
                        best = (cl, ct, cw, ch)
            if best is not None:
                cl, ct, cw, ch = best
                if T + need > ct + ch - 0.04:
                    problems.append((i, "overflows card",
                                     "needs %.2f, card ends %.2f, text ends %.2f: %r"
                                     % (need, ct + ch, T + need,
                                        sh.text_frame.text[:40])))
    if not problems:
        print("no problems found")
    for p in problems:
        print("slide %-3d %-20s %s" % p)
    print("\n%d slides, %d problems" % (len(prs.slides._sldIdLst), len(problems)))


if __name__ == "__main__":
    main(sys.argv[1])

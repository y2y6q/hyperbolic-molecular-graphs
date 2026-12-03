# -*- coding: utf-8 -*-
"""Dump every text run with its font and size, every picture, and every
equation object, slide by slide. Flags non-Arial fonts and odd sizes."""
from __future__ import print_function
import sys
from collections import Counter
from pptx import Presentation
from pptx.util import Emu

NS_M = "{http://schemas.openxmlformats.org/officeDocument/2006/math}"


def walk(shapes):
    for sh in shapes:
        if sh.shape_type == 6:  # group
            for s in walk(sh.shapes):
                yield s
        else:
            yield sh


def main(path, only=None):
    prs = Presentation(path)
    fonts, sizes = Counter(), Counter()
    for i, slide in enumerate(prs.slides, 1):
        if only and i not in only:
            continue
        print("=" * 20, "slide", i)
        for sh in walk(slide.shapes):
            L, T = Emu(sh.left or 0).inches, Emu(sh.top or 0).inches
            W, H = Emu(sh.width or 0).inches, Emu(sh.height or 0).inches
            xml = sh._element.xml
            if NS_M + "oMath" in xml or "m:oMath" in xml:
                print("  [EQUATION] at (%.2f,%.2f) %.2fx%.2f" % (L, T, W, H))
            if sh.shape_type == 13:
                print("  [PICTURE] (%.2f,%.2f) %.2fx%.2f %s" % (L, T, W, H, getattr(sh, 'name', '')))
                continue
            if not sh.has_text_frame or not sh.text_frame.text.strip():
                continue
            for p in sh.text_frame.paragraphs:
                for r in p.runs:
                    if not r.text.strip():
                        continue
                    f = r.font
                    name = f.name
                    if name is None:
                        # try east asian / theme
                        rPr = r._r.find('{http://schemas.openxmlformats.org/drawingml/2006/main}rPr')
                        name = "(inherit)"
                        if rPr is not None:
                            for tag in ("latin", "ea", "cs"):
                                e = rPr.find('{http://schemas.openxmlformats.org/drawingml/2006/main}' + tag)
                                if e is not None:
                                    name = "%s:%s" % (tag, e.get("typeface"))
                                    break
                    size = f.size.pt if f.size else None
                    fonts[name] += 1
                    sizes[size] += 1
                    print("  (%.2f,%.2f w%.2f) %-14s %5s %s %r" % (
                        L, T, W, name, size, "B" if f.bold else " ", r.text[:70]))
    print("\nFONTS:", dict(fonts))
    print("SIZES:", sorted(sizes.items(), key=lambda kv: (kv[0] is None, kv[0])))


if __name__ == "__main__":
    only = set(int(x) for x in sys.argv[2].split(",")) if len(sys.argv) > 2 else None
    main(sys.argv[1], only)

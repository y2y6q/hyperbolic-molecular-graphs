# -*- coding: utf-8 -*-
"""
Minimal slide toolkit matching the house style of
MATH8750_Math_All_4_Steps.pptx:

  Arial everywhere, ink #171717, card #F7F7F7 with #DEDEDE hairline border,
  29pt bold title at x=0.74 y=0.40, a light rule under it, content from
  y=1.48 to y=7.03, two columns at 0.76/5.60 and 6.64/5.93.

One type scale for the whole deck (points):
  title 29 bold, card header 18 bold, body 16, small 14, big numbers 34.
Formulas are Computer Modern images rendered at a fixed size and placed at
their natural width, so every formula on every slide has the same type size:
  display 24, in-card 20.

Text may contain _{...} and ^{...}; they become real subscripts and
superscripts (Arial has no subscript digits, so Unicode ones break spacing).

Every text box is measured with the real Arial metrics before it is placed;
anything that would not fit its box is reported as a warning at build time.
"""

import math
import re

from pptx import Presentation
from pptx.util import Inches, Pt
from pptx.dml.color import RGBColor
from pptx.enum.text import PP_ALIGN, MSO_ANCHOR
from pptx.enum.shapes import MSO_SHAPE, MSO_CONNECTOR
from pptx.oxml.ns import qn

import mathimg
import texmath

SLIDE_W, SLIDE_H = 13.3333, 7.5
MARGIN_L, CONTENT_W = 0.74, 12.00
TITLE_Y, TITLE_H = 0.40, 0.56
RULE_Y = 1.17
BODY_TOP, BODY_BOTTOM = 1.48, 7.03
COL_L_X, COL_L_W = 0.76, 5.60
COL_R_X, COL_R_W = 6.64, 5.93

# type scale
T_TITLE, T_HEAD, T_BODY, T_SMALL, T_STAT = 29, 18, 16, 14, 34
M_DISPLAY, M_CARD = 24, 20
TEX_D, TEX_C = 20, 18   # LaTeX formulas: standalone display / inside a card
LINE = 1.36          # line pitch, in ems, for line_spacing 1.15 in Arial
CARD_GAP = 5         # points between paragraphs inside a card

INK = RGBColor(0x17, 0x17, 0x17)
CARD = RGBColor(0xF7, 0xF7, 0xF7)
BORDER = RGBColor(0xDE, 0xDE, 0xDE)
RULE = RGBColor(0xBE, 0xBE, 0xBE)
MUTED = RGBColor(0x6B, 0x6B, 0x6B)
WHITE = RGBColor(0xFF, 0xFF, 0xFF)
ACCENT = RGBColor(0x1F, 0x3A, 0x5F)      # deep navy, used very sparingly

FONT = "Arial"
WARNINGS = []

# A second language: set TRANSLATE to {english: 翻译} and every string that
# reaches the slide is looked up in it. COLLECT, if it is a set, records the
# strings instead, which is how the dictionary is built in the first place.
TRANSLATE = {}
COLLECT = None


class OrderedCollector(list):
    """A set that keeps the order strings were first seen in."""
    def add(self, s):
        if s not in self:
            self.append(s)


def tr(s):
    if isinstance(s, str):
        key = s.strip()
        if COLLECT is not None and key:
            COLLECT.add(key)
        if TRANSLATE:
            return TRANSLATE.get(key, s)
    return s


# ----------------------------------------------------------- measuring text
_FONTS = {}
_FONT_FILES = {False: r"C:\Windows\Fonts\arial.ttf",
               True: r"C:\Windows\Fonts\arialbd.ttf"}
_MARK = re.compile(r"(_\{[^}]*\}|\^\{[^}]*\})")
_CJK = re.compile(u"[\u2e80-\u9fff\u3000-\u303f\uff00-\uffef]")


def use_font(name, regular, bold):
    """Switch the whole deck to another font family, metrics included."""
    global FONT, _FONT_FILES
    FONT = name
    _FONT_FILES = {False: regular, True: bold}
    _FONTS.clear()


def _pil(bold):
    from PIL import ImageFont
    key = bool(bold)
    if key not in _FONTS:
        _FONTS[key] = ImageFont.truetype(_FONT_FILES[key], 100)
    return _FONTS[key]


def plain(s):
    """Text with the _{..} / ^{..} markers removed."""
    return _MARK.sub(lambda m: m.group(0)[2:-1], s)


def text_width(s, size, bold=False):
    """Width in inches of one line of text at `size` points."""
    f = _pil(bold)
    w = 0.0
    for part in _MARK.split(s):
        if not part:
            continue
        if _MARK.fullmatch(part):
            w += 0.66 * f.getlength(part[2:-1])
        else:
            w += f.getlength(part)
    return w / 100.0 * size / 72.0


def _tokens(s):
    """Pieces that may not be split: words for Latin text, single characters
    for Chinese, which is where PowerPoint is allowed to break a line."""
    out, cur = [], ""
    for ch in s:
        if _CJK.match(ch):
            if cur:
                out.append(cur)
                cur = ""
            out.append(ch)
        elif ch == " ":
            if cur:
                out.append(cur)
                cur = ""
        else:
            cur += ch
    if cur:
        out.append(cur)
    return out


def n_lines(s, width, size, bold=False):
    """Lines that PowerPoint needs to wrap `s` into `width` inches."""
    s = tr(s)
    if not s.strip():
        return 1
    space = text_width(" ", size, bold)
    lines, cur, prev_latin = 1, 0.0, False
    for t in _tokens(s):
        latin = not _CJK.match(t[0])
        w = text_width(t, size, bold)
        gap = space if (latin and prev_latin and cur > 0) else 0.0
        if cur == 0.0 or cur + gap + w <= width - 0.02:
            cur += gap + w
        else:
            lines += 1
            cur = w
        prev_latin = latin
    return lines


def block_height(lines, width, size, bold=False, space_after=6):
    total = 0.0
    for ln in lines:
        if isinstance(ln, dict):
            t, sz, b = ln.get("t", ""), ln.get("size", size), ln.get("bold", bold)
        else:
            t, sz, b = ln, size, bold
        total += n_lines(t, width, sz, b) * sz * LINE / 72.0 + space_after / 72.0
    return total


class Slide(object):
    def __init__(self, deck, title=None):
        self.deck = deck
        self.s = deck.prs.slides.add_slide(deck.blank)
        self.name = title or "(untitled)"
        if title is not None:
            self.title(title)

    def warn(self, msg):
        WARNINGS.append("[%s] %s" % (self.name[:44], msg))

    # ---------------------------------------------------------- primitives
    def _tb(self, x, y, w, h):
        tb = self.s.shapes.add_textbox(Inches(x), Inches(y), Inches(w), Inches(h))
        tf = tb.text_frame
        tf.word_wrap = True
        tf.margin_left = tf.margin_right = tf.margin_top = tf.margin_bottom = 0
        return tb, tf

    @staticmethod
    def _runs(p, txt, size, bold, italic, color):
        for part in _MARK.split(tr(txt)):
            if not part:
                continue
            r = p.add_run()
            base = None
            if _MARK.fullmatch(part):
                base = "-25000" if part[0] == "_" else "30000"
                part = part[2:-1]
            r.text = part
            r.font.name = FONT
            r.font.size = Pt(size)
            r.font.bold = bold
            r.font.italic = italic
            r.font.color.rgb = color
            if base:
                r.font._element.set("baseline", base)

    def text(self, body, x, y, w, h=None, size=T_BODY, bold=False, color=INK,
             align=PP_ALIGN.LEFT, space_after=6, line_spacing=1.15, italic=False,
             check=True):
        lines = body if isinstance(body, (list, tuple)) else [body]
        need = block_height(lines, w, size, bold, space_after)
        if h is None:
            h = need
        elif check and need > h + 0.06:
            self.warn("text needs %.2f in, box is %.2f: %r"
                      % (need, h, plain(str(lines[0] if not isinstance(lines[0], dict)
                                            else lines[0]["t"]))[:50]))
        if check and y + need > SLIDE_H - 0.1:
            self.warn("text runs off the slide bottom: %r" % plain(str(lines[0]))[:50])
        tb, tf = self._tb(x, y, w, h)
        for i, ln in enumerate(lines):
            p = tf.paragraphs[0] if i == 0 else tf.add_paragraph()
            p.alignment = align
            p.space_after = Pt(space_after)
            p.line_spacing = line_spacing
            if isinstance(ln, dict):
                txt, opts = ln.get("t", ""), ln
            else:
                txt, opts = ln, {}
            self._runs(p, txt, opts.get("size", size), opts.get("bold", bold),
                       opts.get("italic", italic), opts.get("color", color))
        return y + need

    def rect(self, x, y, w, h, fill=CARD, line=BORDER, line_w=1.0):
        shp = self.s.shapes.add_shape(MSO_SHAPE.RECTANGLE,
                                      Inches(x), Inches(y), Inches(w), Inches(h))
        if fill is None:
            shp.fill.background()
        else:
            shp.fill.solid()
            shp.fill.fore_color.rgb = fill
        if line is None:
            shp.line.fill.background()
        else:
            shp.line.color.rgb = line
            shp.line.width = Pt(line_w)
        shp.shadow.inherit = False
        if shp.has_text_frame:
            shp.text_frame.text = ""
        return shp

    def hline(self, x, y, w, color=RULE, width=1.0):
        from pptx.enum.shapes import MSO_CONNECTOR
        c = self.s.shapes.add_connector(MSO_CONNECTOR.STRAIGHT,
                                        Inches(x), Inches(y), Inches(x + w), Inches(y))
        c.line.color.rgb = color
        c.line.width = Pt(width)
        return c

    # ------------------------------------------------------------ building
    def title(self, text):
        """One line, 29pt. A title a little too long is set 1-2 points
        smaller rather than wrapped, which would push into the body."""
        text = tr(text)
        size = T_TITLE
        while size > 25 and text_width(text, size, True) > CONTENT_W:
            size -= 1
        if text_width(text, size, True) > CONTENT_W:
            self.warn("title wider than the slide")
        self.text(text, MARGIN_L, TITLE_Y + (T_TITLE - size) * 0.006,
                  CONTENT_W, TITLE_H, size=size, bold=True, check=False)
        self.hline(MARGIN_L, RULE_Y, CONTENT_W)
        return self

    def card(self, x, y, w, h, header=None, body=None, body_size=T_BODY,
             header_size=T_HEAD, fill=CARD, pad=0.28):
        """A grey card. Returns the y where free space inside it begins."""
        self.rect(x, y, w, h, fill=fill)
        cy = y + pad * 0.85
        usable = w - 2 * pad
        if header:
            hh = n_lines(header, usable, header_size, True) * header_size * LINE / 72.0
            self.text(header, x + pad, cy, usable, hh, size=header_size, bold=True,
                      space_after=0)
            cy += hh + 0.14
        if body:
            room = y + h - pad * 0.6 - cy
            self.text(body, x + pad, cy, usable, room, size=body_size,
                      space_after=CARD_GAP)
            cy += block_height(body if isinstance(body, (list, tuple)) else [body],
                               usable, body_size, False, CARD_GAP)
        return cy

    def math(self, latex, x, y, fontsize=M_DISPLAY, center_in=None, max_w=None):
        """Place a rendered formula at its natural size, so all formulas share
        one type size. center_in = (x, w) centres it horizontally."""
        path, iw, ih = mathimg.render(latex, fontsize=fontsize)
        w, h = iw, ih
        if max_w and w > max_w:
            self.warn("formula scaled to %d%%: %s" % (100 * max_w / w, latex[:40]))
            h *= max_w / w
            w = max_w
        if center_in:
            cx, cw = center_in
            x = cx + (cw - w) / 2.0
        self.s.shapes.add_picture(path, Inches(x), Inches(y), Inches(w), Inches(h))
        return y + h

    def math_size(self, latex, fontsize=M_DISPLAY):
        _, iw, ih = mathimg.render(latex, fontsize=fontsize)
        return iw, ih

    def tex(self, body, x, y, pt=TEX_D, center_in=None, max_w=None):
        """Typeset `body` with real LaTeX (amsmath) and place it at its natural
        size. Multi-line derivations: \\begin{aligned} ... \\end{aligned}."""
        path, w, h = texmath.render(body, pt=pt)
        if max_w and w > max_w:
            self.warn("LaTeX scaled to %d%%: %s" % (100 * max_w / w, body[:40]))
            h *= max_w / w
            w = max_w
        if center_in:
            cx, cw = center_in
            x = cx + (cw - w) / 2.0
        if y + h > SLIDE_H - 0.1:
            self.warn("formula runs off the slide bottom: %s" % body[:40])
        self.s.shapes.add_picture(path, Inches(x), Inches(y), Inches(w), Inches(h))
        return y + h

    def texpar(self, text, x, y, w, pt=16):
        """A LaTeX paragraph (statement or proof) set in a box w inches wide."""
        path, iw, ih = texmath.par(text, w, pt=pt)
        if y + ih > SLIDE_H - 0.1:
            self.warn("LaTeX paragraph runs off the slide bottom: %s" % text[:40])
        self.s.shapes.add_picture(path, Inches(x), Inches(y), Inches(iw), Inches(ih))
        return y + ih

    @staticmethod
    def tex_size(body, pt=TEX_D):
        _, w, h = texmath.render(body, pt=pt)
        return w, h

    # --------------------------------------------------------- flow charts
    def node(self, x, y, w, h, head, body=None, fill=CARD, line=RULE,
             color=INK, size=T_SMALL, head_size=None):
        """A flow-chart box: bold head line, optional body lines, centred."""
        head_size = head_size or size
        shp = self.rect(x, y, w, h, fill=fill, line=line, line_w=1.25)
        tf = shp.text_frame
        tf.word_wrap = True
        m = 0.08
        tf.margin_left = tf.margin_right = Inches(m)
        tf.margin_top = tf.margin_bottom = Inches(0.04)
        tf.vertical_anchor = MSO_ANCHOR.MIDDLE
        lines = [{"t": head, "bold": True, "size": head_size}]
        lines += [{"t": b, "size": size} for b in
                  (body if isinstance(body, (list, tuple)) else ([body] if body else []))]
        need = block_height(lines, w - 2 * m, size, False, 2)
        if need > h - 0.04:
            self.warn("flow box %r needs %.2f in, has %.2f" % (head[:24], need, h))
        for i, ln in enumerate(lines):
            p = tf.paragraphs[0] if i == 0 else tf.add_paragraph()
            p.alignment = PP_ALIGN.CENTER
            p.space_after = Pt(2)
            p.line_spacing = 1.0
            self._runs(p, ln["t"], ln["size"], ln.get("bold", False), False, color)
        return shp

    def arrow(self, x1, y1, x2, y2, color=MUTED, width=1.75):
        """A straight connector with an arrowhead at (x2, y2)."""
        c = self.s.shapes.add_connector(MSO_CONNECTOR.STRAIGHT, Inches(x1),
                                        Inches(y1), Inches(x2), Inches(y2))
        c.line.color.rgb = color
        c.line.width = Pt(width)
        ln = c.line._get_or_add_ln()
        ln.append(ln.makeelement(qn("a:tailEnd"),
                                 {"type": "triangle", "w": "med", "len": "med"}))
        return c

    def flow_row(self, x, y, w, h, nodes, gap=0.42, **kw):
        """Boxes left to right with arrows between them. nodes: list of
        (head, body) or dicts {head, body, fill, color}. Returns the box
        geometry as a list of (x, y, w, h)."""
        n = len(nodes)
        bw = (w - gap * (n - 1)) / float(n)
        out = []
        for i, nd in enumerate(nodes):
            if isinstance(nd, dict):
                opts = dict(kw)
                opts.update({k: v for k, v in nd.items() if k not in ("head", "body")})
                head, body = nd["head"], nd.get("body")
            else:
                (head, body), opts = nd, kw
            bx = x + i * (bw + gap)
            self.node(bx, y, bw, h, head, body, **opts)
            if i:
                self.arrow(bx - gap + 0.05, y + h / 2.0, bx - 0.05, y + h / 2.0)
            out.append((bx, y, bw, h))
        return out

    def spec(self, rows, x, y, w, label_w=2.0, size=T_BODY, row_gap=0.18):
        """The fixed experiment template: a label on the left, the answer on
        the right. Every experiment slide uses the same five labels in the
        same order, so the audience learns the shape once."""
        cy = y
        for label, value in rows:
            lines = value if isinstance(value, (list, tuple)) else [value]
            self.text(label, x, cy + 0.03, label_w - 0.15, None,
                      size=T_SMALL, bold=True, color=MUTED, space_after=0)
            cy = self.text(lines, x + label_w, cy, w - label_w, None,
                           size=size, space_after=2) + row_gap
        return cy

    def image(self, path, x, y, w=None, h=None, center_in=None, max_h=None):
        """Place a PNG, preserving aspect. Give w or h; center_in=(x, w) centres it."""
        from PIL import Image
        im = Image.open(path)
        ar = im.width / float(im.height)
        if w is None and h is None:
            raise ValueError("give w or h")
        if w is None:
            w = h * ar
        else:
            h = w / ar
        if max_h and h > max_h:
            self.warn("image %s shrunk to fit height" % path)
            h = max_h
            w = h * ar
        if center_in:
            cx, cw = center_in
            x = cx + (cw - w) / 2.0
        if y + h > SLIDE_H - 0.1:
            self.warn("image %s runs off the slide bottom" % path)
        self.s.shapes.add_picture(path, Inches(x), Inches(y), Inches(w), Inches(h))
        return y + h

    def grid(self, rows, x, y, col_w, size=T_BODY, header=True, row_h=0.42,
             align=None, hl_rows=(), hl_color=ACCENT):
        """Light table: header row in bold with a rule under it, no fills."""
        align = align or ([PP_ALIGN.LEFT] + [PP_ALIGN.RIGHT] * (len(col_w) - 1))
        cy = y
        for ri, row in enumerate(rows):
            cx = x
            bold = (header and ri == 0) or (ri in hl_rows)
            col = hl_color if ri in hl_rows else INK
            for ci, cell in enumerate(row):
                if text_width(str(cell), size, bold) > col_w[ci]:
                    self.warn("table cell too wide: %r" % str(cell))
                self.text(str(cell), cx, cy, col_w[ci], row_h, size=size,
                          bold=bold, color=col, align=align[ci], space_after=0,
                          check=False)
                cx += col_w[ci]
            cy += row_h
            if header and ri == 0:
                self.hline(x, cy - 0.06, sum(col_w), color=BORDER)
                cy += 0.06
        return cy

    def notes(self, text):
        self.s.notes_slide.notes_text_frame.text = tr(text)
        return self


class Deck(object):
    def __init__(self):
        self.prs = Presentation()
        self.prs.slide_width = Inches(SLIDE_W)
        self.prs.slide_height = Inches(SLIDE_H)
        self.blank = self.prs.slide_layouts[6]

    def slide(self, title=None):
        return Slide(self, title)

    @property
    def n(self):
        """Number of slides so far (= the number of the slide just added)."""
        return len(self.prs.slides)

    def save(self, path):
        self.prs.save(path)
        return path

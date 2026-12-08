"""svgkit.py: helpers to write Inkscape-editable slide SVGs in the style of CDB's talks (v2, Dec 7 2026).

Units are mm (viewBox in mm). Text is Noto Sans; equations are TexText objects in standard LaTeX (Computer Modern, the
packages of CDB's TexText preamble, textext_preamble.tex), which can be re-edited with TexText in Inkscape. Citations are
green, details are black (no gray text), key boxes follow CDB's style (0.2 mm line, bold keyword), as in the decks."""
import base64
import copy
import hashlib
import html
import math
import os
import pathlib
import re
import subprocess
import tempfile
import xml.etree.ElementTree as ET

from PIL import ImageFont

ROOT = pathlib.Path(__file__).resolve().parent.parent      # the repository: slides/, figures/, tools/
TMP = pathlib.Path(tempfile.gettempdir()) / "slip_talk_build"
DATA = ROOT / "tools" / "data"                            # inputs of the generators, e.g. gamma_cut.csv
TMP.mkdir(parents=True, exist_ok=True)
TEXMF = os.environ.get("TEXMFHOME", "")  # extra TeX packages, if any are not in the TeX distribution

# CDB, Dec 8 (18:43): no footer, so a regular slide is 160 x 80 mm under the 10 mm header (16:9 page, 160 x 90). The
# generators lay out in a frame of BODY_H = 76.4 mm, the height of the slides with the old 3.6 mm footer; the viewBox
# starts at Y0, which centers that frame in the slide (1.8 mm more white space above and below the content)
W, BODY_H, H = 160.0, 76.4, 80.0         # full page 160 x 90
Y0 = -(H - BODY_H) / 2
FONT = "Noto Sans"
PT = 0.352778                                               # mm per point
SZ = dict(key=8 * PT, body=7 * PT, label=6 * PT, small=5 * PT, cite=5 * PT, outline=10 * PT)   # font sizes (mm): whole points
# (CDB, Dec 8: every Noto Sans size an integer number of points; they were 7.9, 6.6, 5.9, 5.2 and 5.0 pt)
CORNER = dict(x=156.5, xl=3.5, top=4.0 + Y0, bottom=H - 2.8 + Y0, dy=2.2)   # citations in a corner: right edge,
# left edge, first baseline at the top, last baseline at the bottom (in the coordinates of the layout frame: 4.0 and
# 2.8 mm from the slide's top and bottom edges), line spacing (CDB, Dec 8: flush to the edges was too close; 3.5 mm in
# from the sides, about 2.5 mm from the header and from the bottom)
C = dict(navy="#011f5b", cite="#338000", slip="#b30000", period="#c0143c", ph="#9a9a9a",
         top="#000000", bottom="#8c8c8c", substrate="#e6e6e6", hl="#eaeaea", pink="#ffd5d5", green="#ccffaa",
         boron="#e0789a", nitrogen="#2f6db5")                # the atoms of hBN in the unit cells of frame 1
ENERGY = ["#ffffff", "#f3d9a4", "#dca24a", "#a8691a"]       # stacking energy, min -> max: the maps computed here (CDB,
# Dec 8: a darker upper end, so that AA stays visible on a washed-out projector)
ENERGY_POSTER = ["#ffffff", "#f4e0b5", "#e3b66c", "#c8913f"]  # the poster's scale: the 3D views and poster maps are
# images made with it, so their color bars keep it
BOX = 0.15                                                  # stroke width of boxes (mm), as in the decks
KEYBOX = dict(sw=0.2, h=2.0, padx=2.5)                      # CDB's key boxes: line (mm), height (× text), side padding (mm)
MARGIN = 8.0                                                # left and right margins of the content (mm)
BULLET = dict(r=0.19, x=0.20, y=0.36)                       # the bullet disk: radius, center from the left and
# above the baseline, in units of the font size (CDB, Dec 8: larger disks than the font's bullet, text unchanged)


def energy_color(t, palette=None):
    """the stacking-energy colormap at t in [0, 1] (palette: ENERGY, or ENERGY_POSTER for the images)"""
    pal = palette or ENERGY
    t = min(max(t, 0.0), 1.0) * (len(pal) - 1)
    i = min(int(t), len(pal) - 2)
    f = t - i
    a, b = (int(pal[i][k:k + 2], 16) for k in (1, 3, 5)), (int(pal[i + 1][k:k + 2], 16) for k in (1, 3, 5))
    return "#" + "".join(f"{round(x + f * (y - x)):02x}" for x, y in zip(a, b))


# ------------------------------------------------------------------ text
def _font_file(style):
    return subprocess.run(["fc-match", "-f", "%{file}", f"Noto Sans:style={style}"], capture_output=True, text=True).stdout


_FONTS = {"": "Regular", "b": "Bold", "i": "Italic", "bi": "Bold Italic"}
_fcache = {}


def runs_of(x):
    return [(x, "")] if isinstance(x, str) else x


def textwidth(runs, size):
    """width (mm) of text runs [(text, fmt)] at font size `size` (mm)"""
    w = 0.0
    for s, f, *_ in runs_of(runs):
        f = f.replace("h", "")
        if f not in _fcache:                      # Noto Sans is one variable font here: set its weight
            font = ImageFont.truetype(_font_file(_FONTS[f]), 200)
            try:
                font.set_variation_by_name("Bold" if "b" in f else "Regular")
            except (OSError, ValueError):
                pass
            _fcache[f] = font
        w += _fcache[f].getlength(s) / 200 * size
    return w


def esc(s):
    return html.escape(s, quote=False)


def text(x, y, runs, size=SZ["body"], anchor="start", color="#000000", opacity=None, id=None, halo=None):
    """one line of text at baseline y; runs: str or [(text, fmt)] or [(text, fmt, color)], fmt in '', 'b', 'i', 'bi'
    (a run's color overrides the line's). halo: width (mm) of a white outline behind the glyphs, for labels on maps"""
    spans = []
    for s, f, *col in runs_of(runs):
        a = (' font-weight="bold"' if "b" in f else "") + (' font-style="italic"' if "i" in f else "")
        a += f' fill="{col[0]}"' if col else ""
        spans.append(f"<tspan{a}>{esc(s)}</tspan>" if a else esc(s))
    extra = (f' opacity="{opacity}"' if opacity is not None else "") + (f' id="{id}"' if id else "")
    if halo:
        extra += (f' stroke="#ffffff" stroke-width="{halo}" stroke-linejoin="round" '
                  f'style="paint-order:stroke markers fill"')
    return (f'<text x="{x:.2f}" y="{y:.2f}" font-family="{FONT}" font-size="{size}" fill="{color}" '
            f'text-anchor="{anchor}" xml:space="preserve"{extra}>{"".join(spans)}</text>')


def lines(x, y, rows, size=SZ["body"], dy=None, **kw):
    dy = dy or 1.45 * size
    return "".join(text(x, y + i * dy, r, size, **kw) for i, r in enumerate(rows))


# ------------------------------------------------------------------ shapes
def rect(x, y, w, h, stroke="#000000", sw=BOX, fill="none", dash=None, rx=0, opacity=None):
    d = f' stroke-dasharray="{dash}"' if dash else ""
    o = f' opacity="{opacity}"' if opacity is not None else ""
    return (f'<rect x="{x:.2f}" y="{y:.2f}" width="{w:.2f}" height="{h:.2f}" rx="{rx}" fill="{fill}" '
            f'stroke="{stroke}" stroke-width="{sw}"{d}{o}/>')


def circle(x, y, r, fill, stroke="none", sw=0.2, opacity=None):
    o = f' opacity="{opacity}"' if opacity is not None else ""
    return f'<circle cx="{x:.3f}" cy="{y:.3f}" r="{r:.3f}" fill="{fill}" stroke="{stroke}" stroke-width="{sw}"{o}/>'


def line(x1, y1, x2, y2, color="#000000", sw=0.3, dash=None, cap="round"):
    d = f' stroke-dasharray="{dash}"' if dash else ""
    return (f'<line x1="{x1:.3f}" y1="{y1:.3f}" x2="{x2:.3f}" y2="{y2:.3f}" stroke="{color}" '
            f'stroke-width="{sw}" stroke-linecap="{cap}"{d}/>')


def polyline(pts, color="#000000", sw=0.3, fill="none", dash=None, closed=False, opacity=None):
    d = "M" + "L".join(f"{x:.3f} {y:.3f}" for x, y in pts) + ("Z" if closed else "")
    da = f' stroke-dasharray="{dash}"' if dash else ""
    o = f' opacity="{opacity}"' if opacity is not None else ""
    return (f'<path d="{d}" fill="{fill}" stroke="{color}" stroke-width="{sw}" stroke-linecap="round" '
            f'stroke-linejoin="round"{da}{o}/>')


def arrowhead(x2, y2, ang, color, head):
    bx, by = x2 - head * math.cos(ang), y2 - head * math.sin(ang)
    p = [(x2, y2)] + [(bx + 0.4 * head * math.cos(ang + s * math.pi / 2), by + 0.4 * head * math.sin(ang + s * math.pi / 2))
                      for s in (1, -1)]
    return f'<polygon points="{" ".join(f"{a:.3f},{b:.3f}" for a, b in p)}" fill="{color}"/>', (bx, by)


def axes_icon(x, y, length=4.0, labels=("x", "y"), size=None, sw=0.25, head=0.9, color="#000000"):
    """small coordinate axes with their origin at (x, y) (SVG, y down): the first axis to the right, the second up,
    each labeled at its tip in LaTeX (CDB, Dec 8, 21:08: x along zigzag; real and reciprocal space)"""
    size = size or SZ["label"]
    g = arrow(x, y, x + length, y, color=color, sw=sw, head=head) + arrow(x, y, x, y - length, color=color, sw=sw, head=head)
    g += eq(labels[0], x + length + 0.5, y, size, "w", color=None if color == "#000000" else color)[0]
    g += eq(labels[1], x + 0.6, y - length + 0.3, size, "w", color=None if color == "#000000" else color)[0]
    return g


def arrow(x1, y1, x2, y2, color="#000000", sw=0.3, head=1.2, both=False):
    """a line with a filled arrow head at (x2, y2) (and at (x1, y1) if both)"""
    ang = math.atan2(y2 - y1, x2 - x1)
    h2, (bx, by) = arrowhead(x2, y2, ang, color, head)
    out, sx, sy = h2, x1, y1
    if both:
        h1, (sx, sy) = arrowhead(x1, y1, ang + math.pi, color, head)
        out += h1
    return line(sx, sy, bx, by, color, sw, cap="butt") + out


def image(x, y, w, h, png, opacity=None):
    raw = base64.b64encode(pathlib.Path(png).read_bytes()).decode()
    data = "\n".join(raw[i:i + 76] for i in range(0, len(raw), 76))     # wrapped: no long lines
    o = f' opacity="{opacity}"' if opacity is not None else ""
    return (f'<image x="{x:.3f}" y="{y:.3f}" width="{w:.3f}" height="{h:.3f}" preserveAspectRatio="none"{o} '
            f'xlink:href="data:image/png;base64,{data}"/>')


# ------------------------------------------------------------------ LaTeX equations as TexText objects
# Every equation is a TexText 1.13 node: a group with the textext:* attributes that TexText reads when you
# re-edit it in Inkscape (source text, preamble, scale, alignment, jacobian). The glyphs are paths in pt from
# Inkscape's PDF import (as in TexText), and the group transform maps pt to mm times the scale factor.
TT_NS = "http://www.iki.fi/pav/software/textext/"
TT_VERSION = "1.13.0"
TT_PREAMBLE_STORED = "/home/cdebeule/.config/inkscape/extensions/textext/default_packages.tex"   # CDB's preamble
TT_PREAMBLE_FILE = ROOT / "textext_preamble.tex"            # the same packages, for compiling here
TT_PREAMBLE = "\n".join([
    r"% The packages of CDB's TexText preamble (default_packages.tex: TexText's defaults and bm), in the standalone",
    r"% class: standard LaTeX math (Computer Modern). Each equation stores CDB's own preamble path.",
    r"\documentclass[10pt,border=2pt]{standalone}",
    r"\usepackage{amsmath,amsthm,amssymb,amsfonts}",
    r"\usepackage{color}",
    r"\usepackage{bm}",
]) + "\n"
if not TT_PREAMBLE_FILE.exists() or TT_PREAMBLE_FILE.read_text() != TT_PREAMBLE:
    TT_PREAMBLE_FILE.write_text(TT_PREAMBLE)
TT_BORDER = 2.0                                             # pt around the TeX box: glyph overshoots are kept, as in TexText
MATH_SCALE = 1.15                                           # Computer Modern beside Noto Sans: the same visual size
# CDB, Dec 8 (23:16): every font size a whole number of points. Math beside text of n pt is set at n + 1 pt (TeX points:
# 9, 8, 7, 6 for the key, body, label and small sizes, about the 1.15 that matches Computer Modern to Noto Sans); a size
# that is not a whole number of points keeps the factor (tools/fontsize_check.py flags it)


def math_scale(size):
    """TexText's scale for an equation beside text of `size` mm: 10 pt LaTeX at scale 1"""
    n = size / (25.4 / 72)
    if abs(n - round(n)) < 0.02:
        return (round(n) + 1) / 10
    return round(size * MATH_SCALE / 3.514, 3)
TT_ALIGN = {"c": "middle center", "w": "middle left", "e": "middle right",
            "bl": "middle left", "bc": "middle center", "br": "middle right"}
PT = 25.4 / 72                                               # mm per pt (PDF points)


def _rgb(hexcolor):
    return ",".join(f"{int(hexcolor[i:i + 2], 16) / 255:.3g}" for i in (1, 3, 5))


def tt_source(expr, color=None):
    """the LaTeX that TexText stores: inline math (display style where it has sums, integrals or fractions), standard
    commands only (amsmath, bm, color), so it compiles with CDB's preamble"""
    expr = re.sub(r"\\hb(?![A-Za-z])", r"\\bar{h}", expr)
    expr = expr.replace(r"\textcolor{slip}", rf"\textcolor[rgb]{{{_rgb(C['slip'])}}}")
    expr = expr.replace(r"\textcolor{navy}", rf"\textcolor[rgb]{{{_rgb(C['navy'])}}}")
    expr = expr.replace(r"\textcolor{period}", rf"\textcolor[rgb]{{{_rgb(C['period'])}}}")
    if color and color.lower() != "#000000":
        expr = rf"\color[rgb]{{{_rgb(color)}}}" + expr
    display = any(k in expr for k in (r"\sum", r"\int", r"\frac", r"\prod", r"\oint"))
    return "$" + (r"\displaystyle " if display else "") + expr + "$"


def latex(src):
    r"""TexText source -> (SVG text, ascent/total height of the TeX box); cached on disk. The document is TexText's
    own (preamble, \pagestyle{empty}, the source in the body) and the PDF goes through Inkscape's poppler-cairo
    import, as in TexText (pdftocairo's SVG shrinks the glyphs by 5% and shifts them)."""
    key = hashlib.md5((TT_PREAMBLE + src + "|inkscape|cm").encode()).hexdigest()[:16]
    tex, pdf, svg, dim = (TMP / f"tt_{key}.{e}" for e in ("tex", "pdf", "svg", "dim"))
    if not svg.exists() or not dim.exists():
        tex.write_text(TT_PREAMBLE + "\\pagestyle{empty}\n\\begin{document}\n\\sbox0{" + src + "}"
                       "\\typeout{EQDIM \\the\\ht0\\space\\the\\dp0\\space\\the\\wd0}\\usebox0\n\\end{document}\n")
        env = dict(os.environ, TEXMFHOME=TEXMF) if TEXMF else dict(os.environ)
        r = subprocess.run(["pdflatex", "-interaction=nonstopmode", "-halt-on-error", "-output-directory", str(TMP),
                            str(tex)], capture_output=True, text=True, errors="replace", env=env)
        if r.returncode != 0 or not pdf.exists():
            raise RuntimeError(f"LaTeX failed for {src!r}:\n" + r.stdout[-1500:])
        m = re.search(r"EQDIM ([\d.]+)pt\s*([\d.]+)pt\s*([\d.]+)pt", r.stdout)
        dim.write_text(" ".join(m.groups()))
        pdf_to_svg(pdf, svg)
    ht, dp, wd = (float(v) for v in dim.read_text().split())
    return svg.read_text(), ht, dp, wd


def pdf_to_svg(pdf, svg):
    """first page of a PDF -> plain SVG in pt (the page box kept), glyphs as paths: Inkscape's poppler-cairo import"""
    page = "--pdf-page=1" if _inkscape_version() < (1, 3) else "--pages=1"
    subprocess.run(["inkscape", str(pdf), "--pdf-poppler", page, "--export-type=svg", "--export-plain-svg",
                    f"--export-filename={svg}"], check=True, capture_output=True)


def _inkscape_version(_v=[]):
    if not _v:
        out = subprocess.run(["inkscape", "--version"], capture_output=True, text=True).stdout
        _v.append(tuple(int(x) for x in re.search(r"Inkscape (\d+)\.(\d+)", out).groups()))
    return _v[0]


_SVG, _XL = "http://www.w3.org/2000/svg", "http://www.w3.org/1999/xlink"
ET.register_namespace("", _SVG)
ET.register_namespace("xlink", _XL)


def _tt_body(svg_text):
    """the imported drawing as TexText keeps it (_expand_defs): glyph clones replaced by copies of their paths,
    glyph definitions dropped, ids kept only on clip paths"""
    root = ET.fromstring(re.sub(r"<\?xml[^>]*\?>", "", svg_text))
    ids = {el.get("id"): el for el in root.iter() if el.get("id")}
    parents = {c: p for p in root.iter() for c in p}
    for use in list(root.iter(f"{{{_SVG}}}use")):
        ref = ids[use.get(f"{{{_XL}}}href").lstrip("#")]
        t = f"translate({use.get('x', '0')},{use.get('y', '0')})"
        g = ET.Element(f"{{{_SVG}}}g", transform=(use.get("transform") + " " + t) if use.get("transform") else t)
        for a in ("fill", "fill-rule"):
            if use.get(a) is not None:
                g.set(a, use.get(a))
        g.extend(copy.deepcopy(c) for c in ref)
        parent = parents[use]
        parent.insert(list(parent).index(use), g)
        parent.remove(use)
    for d in root.iter(f"{{{_SVG}}}defs"):
        for c in [c for c in d if c.tag != f"{{{_SVG}}}clipPath"]:
            d.remove(c)
    for el in root.iter():
        if el.tag != f"{{{_SVG}}}clipPath":
            el.attrib.pop("id", None)
    body = "".join(ET.tostring(c, encoding="unicode") for c in root if len(c) or c.tag != f"{{{_SVG}}}defs")
    return body.replace(f' xmlns="{_SVG}"', "").replace(f' xmlns:xlink="{_XL}"', "")


def _tt_attrs(src, scale, alignment, jac):
    meta = dict(version=TT_VERSION, texconverter="pdflatex", pdfconverter="inkscape",
                text=src.encode("unicode_escape").decode("utf-8"), preamble=TT_PREAMBLE_STORED,
                scale=f"{scale:g}", alignment=alignment, jacobian_sqrt=repr(jac))
    return " ".join(f'textext:{k}="{html.escape(v, quote=True)}"' for k, v in meta.items())


def eq(expr, x, y, size=SZ["body"], anchor="c", color=None, halo=None, tex_pt=None):
    """an equation (a TexText object) at font size `size` (mm). anchor: 'c' center of the box, 'w'/'e' left/right
    middle, 'bl'/'bc'/'br' left/center/right on the baseline y. halo: width (mm) of a white outline behind the
    glyphs, for labels on drawings. Returns (group, width, height, ascent)"""
    src = tt_source(expr, color)
    s, ht, dp, wd = latex(src)
    scale = tex_pt / 10 if tex_pt else math_scale(size)   # TexText scale factor: 10 pt LaTeX at scale 1; tex_pt: a
                                                          # figure drawn at another scale sets its TeX size directly
    k = scale * PT                                 # pt -> mm
    w, h, asc = wd * k, (ht + dp) * k, ht * k      # the TeX box, for the layout
    x0 = {"c": x - w / 2, "w": x, "e": x - w, "bl": x, "bc": x - w / 2, "br": x - w}[anchor]
    y0 = y - asc if anchor.startswith("b") else y - h / 2
    b = TT_BORDER * k                              # the page has a border, so no glyph is clipped to the TeX box
    body = _prefix_ids(_tt_body(s))
    ha = (f'stroke="#ffffff" stroke-width="{halo / k:.3f}" stroke-linejoin="round" '
          f'style="paint-order:stroke markers fill" ') if halo else ""
    g = (f'<g id="eq{_uid[0]}" transform="matrix({k!r},0,0,{k!r},{x0 - b:.4f},{y0 - b:.4f})" {ha}'
         f'{_tt_attrs(src, scale, TT_ALIGN[anchor], k)}>{body}</g>')
    return g, w, h, asc


def mixed(x, y, parts, size=SZ["body"], anchor="start", color="#000000", gap=None):
    """one line of text runs and equations on a common baseline y.
    parts: list of str / [(text, fmt)] (text) and ('$', expr) (math). Returns (group, width)"""
    gap = 0.06 * size if gap is None else gap
    items, wsum = [], 0.0
    for p in parts:
        if isinstance(p, tuple) and p[0] != "$":            # a single run (text, fmt)
            p = [p]
        if isinstance(p, tuple) and len(p) in (2, 3) and p[0] == "$":     # ('$', expr) or ('$', expr, color)
            _, w, _, _ = eq(p[1], 0, 0, size, "bl")
            items.append(("$", p[1:], w))
        else:
            w = textwidth(p, size)
            items.append(("t", p, w))
        wsum += w
    wsum += gap * (sum(1 for i in items if i[0] == "$") * 2)
    x0 = {"start": x, "middle": x - wsum / 2, "end": x - wsum}[anchor]
    g, cx = "", x0
    for kind, p, w in items:
        if kind == "$":
            cx += gap
            col = p[1] if len(p) > 1 else (None if color == "#000000" else color)
            g += eq(p[0], cx, y, size, "bl", color=col)[0]
            cx += w + gap
        else:
            rx = cx
            for s_, f_, *_ in runs_of(p):
                rw = textwidth([(s_, f_)], size)
                if "h" in f_:
                    g = rect(rx - 0.35, y - 0.86 * size, rw + 0.7, 1.16 * size, stroke="none", fill=C["pink"]) + g
                rx += rw
            runs = runs_of(p)
            if cx == x0 and runs and runs[0][0].startswith("•"):   # a bullet: a disk in place of the glyph, same advance
                g += circle(cx + BULLET["x"] * size, y - BULLET["y"] * size, BULLET["r"] * size, color)
                tx = cx + textwidth("•", size)
                runs = [(runs[0][0][1:], runs[0][1])] + list(runs[1:])
                g += text(tx, y, runs, size, color=color)
            else:
                g += text(cx, y, p, size, color=color)
            cx += w
    return g, wsum


# ------------------------------------------------------------------ boxes, labels, citations
def _parts(content):
    """normalize to mixed() parts: a str or a list of runs [(text, fmt)] is one text part"""
    if isinstance(content, str):
        return [content]
    if any(isinstance(p, tuple) and p[0] == "$" for p in content):
        return content                                       # already parts (runs may be bare tuples)
    if content and isinstance(content[0], tuple):
        return [content]                                     # one list of runs
    return content


def keybox(cx, cy, content, size=SZ["key"], padx=KEYBOX["padx"], width=None, fill="none", sw=KEYBOX["sw"]):
    """a key message in CDB's style: a thin black box (0.2 mm), 2.0 times the text height, centered at
    (cx, cy); content: text, runs (fmt 'b' bold, 'h' pink highlight), or mixed() parts. width: force the box width
    (several boxes on one slide of one size). Returns (group, w, h)"""
    g, w = mixed(cx, cy + 0.36 * size, _parts(content), size, "middle")
    bw = width or w + 2 * padx
    bh = KEYBOX["h"] * size
    return rect(cx - bw / 2, cy - bh / 2, bw, bh, fill=fill, sw=sw) + g, bw, bh


def boxwidth(content, size=SZ["key"], padx=KEYBOX["padx"]):
    """the width keybox() gives this content"""
    return mixed(0, 0, _parts(content), size)[1] + 2 * padx


def eqbox(cx, cy, expr, size=SZ["key"], pad=(2.2, 1.3), sw=BOX, color=None):
    """an equation in a thin box, centered at (cx, cy). Returns (group, width, height)"""
    e, w, h, _ = eq(expr, cx, cy, size, "c", color=color)
    bw, bh = w + 2 * pad[0], h + 2 * pad[1]
    return rect(cx - bw / 2, cy - bh / 2, bw, bh, sw=sw) + e, bw, bh


def highlight(cx, cy, runs, size=SZ["label"], fill=C["hl"], pad=0.9):
    """text on a flat colored background (the gray, pink and green labels of the decks)"""
    w = textwidth(runs, size) + 2 * pad
    h = 1.5 * size
    return rect(cx - w / 2, cy - h / 2, w, h, stroke="none", fill=fill) + text(cx, cy + 0.36 * size, runs, size, anchor="middle")


def cite(x, y, authors, journal, volume, rest, size=SZ["cite"], anchor="start", note=""):
    """a citation as in the decks: green, 'A. Author et al., Journal vol, page (year)' with the volume in bold"""
    runs = [(f"{authors}, {journal} ", ""), (volume, "b"), (f", {rest}" + (f" {note}" if note else ""), "")]
    return text(x, y, runs, size, anchor=anchor, color=C["cite"])


def own(x, y, rest, size=SZ["cite"], anchor="start"):
    """a citation of the speaker's own work: 'CDB, ...' in green with CDB in bold"""
    return text(x, y, [("CDB", "b"), (rest, "")], size, anchor=anchor, color=C["cite"])


def placeholder(x, y, w, h, rows, size=SZ["small"]):
    """dashed box for a figure to paste in (literature panel, photo, logo), with what goes there (italic)"""
    out = rect(x, y, w, h, stroke=C["ph"], sw=BOX, dash="1.0,0.7", fill="#fafafa")
    rows = [rows] if isinstance(rows, str) or (rows and isinstance(rows[0], tuple)) else rows
    y0 = y + h / 2 - (len(rows) - 1) * 0.72 * size + 0.36 * size
    for i, r in enumerate(rows):
        runs = [(s, "i" if "b" not in f else "bi") for s, f in runs_of(r)]
        out += text(x + w / 2, y0 + i * 1.45 * size, runs, size, anchor="middle")
    return out


# ------------------------------------------------------------------ embedding and layers
_uid = [0]


def _prefix_ids(body):
    _uid[0] += 1
    p = f"u{_uid[0]}-"
    body = re.sub(r'\bid="([^"]+)"', lambda m: f'id="{p}{m.group(1)}"', body)
    body = re.sub(r'url\(#([^)]+)\)', lambda m: f"url(#{p}{m.group(1)})", body)
    body = re.sub(r'((?:xlink:)?href)="#([^"]+)"', lambda m: f'{m.group(1)}="#{p}{m.group(2)}"', body)
    return body


def _svg_body(s):
    s = re.sub(r"<\?xml[^>]*\?>", "", s)
    s = re.sub(r"<!--.*?-->", "", s, flags=re.S)
    s = re.sub(r"<metadata.*?</metadata>", "", s, flags=re.S)
    s = re.sub(r"<sodipodi:namedview.*?(/>|</sodipodi:namedview>)", "", s, flags=re.S)
    return s[s.index(">", s.index("<svg")) + 1: s.rindex("</svg>")]


def _viewbox(s):
    m = re.search(r'viewBox="([-\d.e ]+)"', s)
    if m:
        return [float(v) for v in m.group(1).split()]
    w = float(re.search(r'width="([\d.]+)', s).group(1))
    h = float(re.search(r'height="([\d.]+)', s).group(1))
    return [0, 0, w, h]


def embed(svgfile, x, y, width=None, height=None, anchor="nw", desc=None):
    """another SVG file as a group, scaled to the given width (or height) in mm; returns (group, w, h).
    anchor: n/s/c for the vertical (top, bottom, center) and w/e/c for the horizontal reference"""
    s = pathlib.Path(svgfile).read_text()
    vx, vy, vw, vh = _viewbox(s)
    k = width / vw if width else height / vh
    w, h = vw * k, vh * k
    v, hz = (anchor[0], anchor[1]) if len(anchor) == 2 else ("c", "c")
    x0 = x - {"w": 0, "c": w / 2, "e": w}[hz]
    y0 = y - {"n": 0, "c": h / 2, "s": h}[v]
    d = f"<desc>{esc(desc)}</desc>" if desc else ""
    body, st = _svg_body(s), ""
    m = re.search(r"<style[^>]*>\s*\*\s*\{([^}]*)\}\s*</style>", body)
    if m:                       # CDB, Dec 9 (01:14): matplotlib's global rule *{stroke-linejoin: round; stroke-linecap:
        body = body.replace(m.group(0), "")     # butt}, inlined, restyled every line of the slide (the red slip marks
        st = f' style="{m.group(1).strip()}"'   # of slide 21 changed between its steps): scoped to the figure instead
    g = f'<g transform="translate({x0 - vx * k:.3f},{y0 - vy * k:.3f}) scale({k:.6f})"{st}>{d}{_prefix_ids(body)}</g>'
    return g, w, h


def layer(label, content, hidden=False):
    st = ' style="display:none"' if hidden else ""
    return f'<g inkscape:groupmode="layer" inkscape:label="{esc(label)}"{st}>{content}</g>'


def _break_lines(s):
    """one element per line outside <text> (whose spaces matter), so that no line is long: TeX reads the slide SVGs
    line by line (dvisvgm.def, for the browser build) and stops at lines over its buffer (200k characters)"""
    out, depth = [], 0
    for tok in re.split(r"(<[^>]+>)", s):
        if not tok:
            continue
        if tok.startswith("<text") and not tok.endswith("/>"):
            depth += 1
            out.append(tok)
        elif tok.startswith("</text"):
            depth -= 1
            out.append(tok + ("\n" if depth == 0 else ""))
        elif tok.startswith("<") and depth == 0:
            out.append(tok + "\n")
        else:
            out.append(tok)
    return "".join(out)


def document(content, w=W, h=H, title=None, y0=0.0):
    """an SVG document of w x h mm whose viewBox starts at (0, y0)"""
    t = f"<title>{esc(title)}</title>\n" if title else ""
    return ('<?xml version="1.0" encoding="UTF-8"?>\n'
            f'<svg xmlns="http://www.w3.org/2000/svg" xmlns:xlink="http://www.w3.org/1999/xlink" '
            f'xmlns:inkscape="http://www.inkscape.org/namespaces/inkscape" xmlns:textext="{TT_NS}" '
            f'width="{w}mm" height="{h}mm" viewBox="0 {y0:g} {w} {h}">\n{t}{_break_lines(content)}</svg>\n')


def columns(n, left=MARGIN, right=W - MARGIN, gutter=6.0):
    """centers and width of n equal columns between left and right"""
    w = (right - left - (n - 1) * gutter) / n
    return [left + w / 2 + i * (w + gutter) for i in range(n)], w

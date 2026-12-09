"""slides.py (v2): mock slides of "Slip superlattices: bending the rules of moire" (slides/*.svg).

Part 1 (title, acknowledgments, outline and dividers, introduction) and shared helpers; part 2 is in slides2.py.
Grid: content between x = 8 and 152 mm; boxes 0.15 mm; key messages at 3.0 mm in boxes of one height."""
import pathlib

from svgkit import (CORNER, BOX, C, KEYBOX, MARGIN, SZ, W, arrow, axes_icon, boxwidth, circle, columns, document, embed, eq, eqbox, highlight, keybox, layer, line,
                    mixed, own, placeholder, rect, text, textwidth)
from svgkit import cite as _cite

ROOT = pathlib.Path(__file__).resolve().parent.parent
SL, FG = ROOT / "slides", ROOT / "figures"
SL.mkdir(parents=True, exist_ok=True)
KEYH = KEYBOX["h"] * SZ["key"]               # height of every key-message box (CDB's style)
BOTTOM = 72.0                                # the last baseline: 4 mm above the footer, as the gap under the header


# slides of a part go into a folder of their own (as in CDB's talks): slides/<folder>/<frame>-<k>.svg
FOLDERS = {"introduction": ("patterns", "moire", "flatbands", "phases", "relax", "relaxbands"),
           "moire-to-bending": ("environments", "ghbn", "fvk", "normal", "pn", "mechanisms", "buckled",
                                 "suspended"),
           "bending-to-moire": ("question", "heterostrain"),
           "outlook": ("electrons", "tunneling"),
           "backup": ("models", "stacking", "cost", "suspended-ghbn", "suspended-ghbn-moire", "free-edges", "suspended-tbg",
                      "energetics", "interlayer", "pn-dislocation")}


def save(name, content, h=None, title=None):
    """a regular slide (160 x H mm, laid out in the BODY_H frame that the viewBox centers) or, with h, a full page"""
    from svgkit import H, Y0
    base = name.rsplit("-", 1)[0] if name[-1].isdigit() else name
    sub = next((f for f, frames in FOLDERS.items() if base in frames), "")
    out = SL / sub / f"{name}.svg"
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(document(content, 160, h or H, title or name, 0.0 if h else Y0))


def fig(name, x, y, width=None, anchor="nc", desc=None, height=None):
    g, w, h = embed(FG / f"{name}.svg", x, y, width=width, height=height, anchor=anchor,
                    desc=desc or f"figure: figures/{name}.svg")
    return g


def figsize(name, width):
    _, w, h = embed(FG / f"{name}.svg", 0, 0, width=width)
    return w, h


def cite(x, y, authors, journal, volume, rest, anchor="start"):
    return _cite(x, y, authors, journal, volume, rest, anchor=anchor)


def terms(frags, x, y, size=SZ["key"], anchor="bc"):
    """an equation given as LaTeX fragments (their concatenation is the equation), on the baseline y; returns
    (group, [(x_left, x_right) of each fragment], width). Prefixes end with {} to keep binary spacing."""
    full = "".join(frags)
    g, w, h, asc = eq(full, x, y, size, anchor)
    x0 = {"bl": x, "bc": x - w / 2, "br": x - w}[anchor]
    bounds, prev = [], 0.0
    for i in range(len(frags)):
        pre = "".join(frags[: i + 1]) + "{}"
        _, wi, _, _ = eq(pre, 0, 0, size, "bl")
        bounds.append((x0 + prev, x0 + wi))
        prev = wi
    return g, bounds, w


def eqline_box(cx, cy, expr, size=SZ["key"], padx=2.2, color=None):
    """an equation in a box of the key-message height, centered at (cx, cy)"""
    e, w, h, asc = eq(expr, cx, cy, size, "c", color=color)
    bh = max(KEYH, h + 1.2)
    return rect(cx - w / 2 - padx, cy - bh / 2, w + 2 * padx, bh) + e, w + 2 * padx, bh


# ------------------------------------------------------------------ title (full page): two versions
def _png_size(path):
    from PIL import Image
    with Image.open(path) as im:
        return im.size


def titleslide():
    """version A (default): the three slip-moire maps of the NCKU poster (substrate height, stacking energy,
    pseudomagnetic field), cropped without their titles and colorbars, as a band under the title"""
    from svgkit import image
    g = text(80, 13.0, "Slip superlattices: bending the rules of moiré", 5.0, anchor="middle")
    g += text(80, 21.0, [("Christophe De Beule", "b")], 3.6, anchor="middle")
    g += text(80, 26.3, "Department of Physics, National Cheng Kung University, Taiwan", 2.5, anchor="middle")
    g += text(80, 30.1, "Center for Quantum Frontiers of Research and Technology (QFort)", 2.2, anchor="middle")
    side, gap, top = 34.0, 9.0, 35.0
    x0 = 80 - (3 * side + 2 * gap) / 2
    maps = ""
    for i, (name, lab) in enumerate((("poster_map_substrate", "patterned substrate"), ("poster_map_stacking", "slip moiré"),
                                     ("poster_map_pmf", "pseudomagnetic field"))):
        x = x0 + i * (side + gap)
        maps += image(x, top, side, side, FG / f"{name}.png")
        maps += text(x + side / 2, top + side + 4.4, lab, SZ["body"], anchor="middle")
        if i == 0:                      # substrate -> slip moire; the field follows from the strain, not from the stacking
            maps += arrow(x + side + 1.8, top + side / 2, x + side + gap - 1.8, top + side / 2, sw=0.35, head=1.4)
    g += layer("figure: slip-moire maps (NCKU poster)", maps)
    g += text(6, 86.0, "9 December 2026 @ CTCP, National Yang Ming Chiao Tung University", 2.8)
    g += placeholder(125, 78, 13, 10, ["NCKU", "logo"])
    g += placeholder(141, 78, 13, 10, ["QFort", "logo"])
    save("titleslide-maps", g, h=90)


def stacking_colorbar(x, y, h=26.0, w=2.2, side="right"):
    """a vertical colorbar of the stacking energy E from AB/BA (0, bottom) to AA (top) on the square-root scale of the
    3D figure, (E/E_AA)^0.5, with the stackings named at their energies (the study's stacking energy along the
    armchair line: SP at 3.06, AA at 17.62 meV/cell)"""
    import csv
    import numpy as np
    from svgkit import DATA, ENERGY, energy_color
    rows = list(csv.DictReader(open(DATA / "gamma_cut.csv")))
    sc = np.array([float(r["s_A"]) for r in rows]); gc = np.array([float(r["gamma_meV_per_cell"]) for r in rows])
    e_aa, e_sp = float(gc[0]), float(np.interp(1.5 * 2.46 / np.sqrt(3), sc, gc))
    n = 60
    g = "".join(f'<rect x="{x:.3f}" y="{y + h - h * (i + 1) / n:.3f}" width="{w}" height="{h / n + 0.05:.3f}" '
                f'fill="{energy_color((i + 0.5) / n, ENERGY)}"/>' for i in range(n))   # the 3D image's scale (CDB, Dec 8,
                                                                                            # 21:08: the talk's palette)
    g += rect(x, y, w, h)
    g += text(x + w / 2, y - 5.2, [("layer", "b")], SZ["label"], anchor="middle")
    g += text(x + w / 2, y - 2.2, [("stacking", "b")], SZ["label"], anchor="middle")
    for frac, lab in ((1.0, "AA"), ((e_sp / e_aa) ** 0.5, "SP"), (0.0, "AB, BA")):     # square-root scale, as the figure
        yy = y + h - h * frac
        if side == "left":                                     # CDB, Dec 8 (22:33): the labels left of the bar
            g += line(x - 1.0, yy, x, yy, sw=BOX)
            g += text(x - 1.8, yy + 0.36 * SZ["label"], lab, SZ["label"], anchor="end")
        else:
            g += line(x + w, yy, x + w + 1.0, yy, sw=BOX)
            g += text(x + w + 1.8, yy + 0.36 * SZ["label"], lab, SZ["label"])
    return g


def titleslide_3d(bar="left"):
    """version B: the 3D view of the relaxed bilayer on a lattice of bumps (results/title_slip_superlattice.png),
    centered under the centered title, with a colorbar that names the stackings (CDB, Dec 8, 22:33: on the left, since
    the logos fill the right side; the composite of the two is the image of CDB's titleslide.svg)"""
    from svgkit import image
    png = FG / "title_slip_superlattice.png"
    pw, ph = _png_size(png)
    h = 38.0
    w = h * pw / ph
    g = text(80, 13.0, "Slip superlattices: bending the rules of moiré", 5.0, anchor="middle")
    g += text(80, 21.0, [("Christophe De Beule", "b")], 3.6, anchor="middle")
    g += text(80, 26.3, "Department of Physics, National Cheng Kung University, Taiwan", 2.5, anchor="middle")
    g += text(80, 29.4 + 0.7, "Center for Quantum Frontiers of Research and Technology (QFort)", 2.2, anchor="middle")
    top = 35.5
    g += layer("figure: bilayer on bumps, 3D", image(80 - w / 2, top, w, h, png))
    xb = 80 - w / 2 - 7.0 - 2.2 if bar == "left" else 80 + w / 2 + 7.0
    g += layer("colorbar: stacking", stacking_colorbar(xb, top + h / 2 - 9.25, h=22.0, side=bar))
    g += text(6, 86.0, "9 December 2026 @ CTCP, National Yang Ming Chiao Tung University", 2.8)
    g += placeholder(125, 78, 13, 10, ["NCKU", "logo"])
    g += placeholder(141, 78, 13, 10, ["QFort", "logo"])
    save("titleslide-generated", g, h=90)                      # slides/titleslide.svg is CDB's edited version


# ------------------------------------------------------------------ acknowledgments
def acknowledgments():
    """CDB, Dec 8: the photos and the UAntwerp logo from CDB's acknowledgments_figs.svg (figures/people,
    figures/logos/uantwerp.png); the two headshots centered on the slide, with what each collaborator does (theory,
    experiment) and the institutes' logos beside them (UAntwerp left, QFort right); the funding in the bottom-left
    corner with the NCKU seal and the TSMC logo (the start-up grant comes from TSMC's endowment of NCKU;
    figures/logos/tsmc.png from CDB's tsmc.svg), the reference in the bottom-right corner"""
    from PIL import Image
    from svgkit import image
    ph, top = 30.0, 7.0                                       # CDB, Dec 8: the top part a little lower
    people = ((52.0, "covaci.png", "Lucian Covaci", ["University of Antwerp, Belgium",
                                                     "theory: atomistic modeling, molecular dynamics"]),
              (108.0, "chen.png", "Tse-Ming Chen", ["NCKU and QFort, Taiwan",
                                                    "experiment: patterned hBN substrates and devices"]))
    g, edges = "", []
    for x, png, name, lines in people:                       # centered on the slide: 80 -+ 28 mm
        w0, h0 = Image.open(FG / "people" / png).size
        w = ph * w0 / h0
        g += image(x - w / 2, top, w, ph, FG / "people" / png)
        g += text(x, top + ph + 4.8, [(name, "b")], SZ["body"], anchor="middle")
        g += text(x, top + ph + 9.0, lines[0], SZ["label"], anchor="middle")          # CDB, Dec 8: the affiliation larger,
        g += text(x, top + ph + 13.6, lines[1], SZ["small"], anchor="middle")         # the role lower
        edges.append((x - w / 2, x + w / 2))
    ua = 16.0                                                 # UAntwerp, left of Lucian
    g += image(edges[0][0] - 4.0 - ua, top + ph / 2 - ua / 2, ua, ua, FG / "logos" / "uantwerp.png")
    qw = 152.0 - (edges[1][1] + 4.0)                          # QFort, right of Tse-Ming, as large as the margin allows
    qh = qw * 302 / 839
    g += image(edges[1][1] + 4.0, top + ph / 2 - qh / 2, qw, qh, FG / "logos" / "qfort.png")
    sh, yc = 15.0, 64.4                                       # the funding, bottom left: NCKU seal and TSMC logo of one
    runs = [("Funding", "b"), (": NCKU start-up grant", "")]   # height (CDB: equal and larger; Dec 8: the TSMC logo says it)
    tw = textwidth(runs, SZ["body"])
    g += image(8.0, yc - sh / 2, sh, sh * 958 / 960, FG / "logos" / "ncku.png")
    g += text(8.0 + sh + 3.0, yc + 0.85, runs, SZ["body"])
    g += image(8.0 + sh + 3.0 + tw + 3.0, yc - sh / 2, sh * 1000 / 789, sh, FG / "logos" / "tsmc.png")
    g += own(CORNER["x"], CORNER["bottom"], ", L. Covaci, and T.-M. Chen, in preparation", anchor="end")
    save("acknowledgments", g)


# ------------------------------------------------------------------ outline and dividers (new layout)
PARTS = [
    ("introduction", "what are moiré materials and why are they interesting"),
    ("moiré gives bending", "a membrane Peierls–Nabarro theory of buckling in moiré materials"),   # CDB, Dec 8 (21:08)
    ("bending gives moiré", "stretch or slip: slip superlattices"),
    ("outlook: electronic properties", "electronic theory of deformed bilayer graphene"),   # CDB, Dec 8 (21:08)
]                                                           # CDB, Dec 8: part 4 as it now is (no experiments slides)


def outline(k):
    """k = 0: the outline, numbered parts; k = 1..5: the divider of part k, which is highlighted (navy number,
    bold title, one-line description) while the other parts fade. The parts never move."""
    n, dy, r = len(PARTS), 15.0, 3.8                         # CDB, Dec 8 (18:36): larger, centered on the slide
    yc0 = 76.4 / 2 - (n - 1) * dy / 2 - 1.2
    ds = 9 * 0.352778                                       # the one-line descriptions: 9 pt
    fo = 13 * 0.352778                                      # the part titles: 13 pt
    tw = max(max(textwidth([(p, "b")], fo), textwidth(d, ds)) for p, d in PARTS)
    x0 = 80 - (2 * r + 4.5 + tw) / 2
    xt = x0 + 2 * r + 4.5
    g = ""
    for i, (part, desc) in enumerate(PARTS, 1):
        yc = yc0 + (i - 1) * dy
        cur = k == i
        fs = fo
        item = (circle(x0 + r, yc, r, C["navy"]) + text(x0 + r, yc + 0.36 * fs, [(str(i), "b")], fs, anchor="middle",
                                                       color="#ffffff")
                if cur else
                circle(x0 + r, yc, r, "none", stroke=C["navy"], sw=0.3) + text(x0 + r, yc + 0.36 * fs, str(i), fs,
                                                                               anchor="middle", color=C["navy"]))
        item += text(xt, yc + 0.36 * fo, [(part, "b" if cur else "")], fo)
        if cur:
            item += text(xt, yc + 6.8, desc, ds)
        op = "" if k in (0, i) else ' opacity="0.3"'
        g += f'<g{op}>{item}</g>'
    save(f"outline-{k}", g)


# ------------------------------------------------------------------ frame 0: moire patterns (CDB's slide, redrawn)
def grid(cx, cy, n=28, cell=0.8, angle=0.0, color="#12a1e7", sw=0.2):
    """a square grid of n x n cells, centered at (cx, cy) and turned by angle (degrees, counterclockwise on the page)"""
    h = n * cell / 2
    d = "".join(f"M{cx - h:.3f} {cy - h + k * cell:.3f}H{cx + h:.3f}M{cx - h + k * cell:.3f} {cy - h:.3f}V{cy + h:.3f}"
                for k in range(n + 1))
    return (f'<path d="{d}" fill="none" stroke="{color}" stroke-width="{sw}" '
            f'transform="rotate({-angle:.2f} {cx:.3f} {cy:.3f})"/>')


def patterns(n=2):
    """CDB's introduction-1.svg (Dec 8), redrawn in Noto Sans on the column grid: two square grids, the second turned
    by 10 deg, and their moiré (drawn smaller, so that the sum is no larger than each pattern); below, moirés in daily
    life (CDB's photos; the parrot and the textile from Wikipedia) and the word's origin. CDB, Dec 8: text one size
    smaller, photos larger and the captions on one baseline right under them. The photos are in figures/intro."""
    from PIL import Image
    cx, _ = columns(3)                                     # 30, 80, 130
    yc = 24.6                                              # the centers of the grids (CDB, Dec 8: all lower)
    g = text(80, 6.6, [("a ", ""), ("moiré", "b"), (" is a visual interference pattern", "")], SZ["key"],
             anchor="middle")                              # CDB, Dec 8 (21:08): larger
    g += grid(cx[0], yc) + grid(cx[1], yc, angle=10.0)
    g += grid(cx[2], yc, n=24) + grid(cx[2], yc, n=24, angle=10.0)
    xp, xe = (cx[0] + cx[1]) / 2, (cx[1] + cx[2]) / 2      # + and =
    g += line(xp - 3.5, yc, xp + 3.5, yc, sw=0.4) + line(xp, yc - 3.5, xp, yc + 3.5, sw=0.4)
    g += line(xe - 3.5, yc - 1.2, xe + 3.5, yc - 1.2, sw=0.4) + line(xe - 3.5, yc + 1.2, xe + 3.5, yc + 1.2, sw=0.4)
    for x, lab in zip(cx, ("pattern 1", "pattern 2", "moiré")):
        g += text(x, 42.2, lab, SZ["label"], anchor="middle")
    if n < 2:                                              # CDB, Dec 9 (01:05): every slide in steps
        save(f"patterns-{n}", layer("grids", g))
        return
    g = layer("grids", g)
    p = ""
    ph, top, gap = 16.0, 49.4, 3.0                         # the photos, all 4:3 (cropped); CDB, Dec 8: 2 mm lower
    yw, yl = top + ph + 2.3, top + ph + 6.4                # the credits; the captions, on one baseline
    names = ("chair", "screen", "parrot")
    ws = []
    for nm in names:
        w0, h0 = Image.open(FG / "intro" / f"{nm}.jpg").size
        ws.append(ph * w0 / h0)
    xm = (cx[0] + cx[1]) / 2                               # the daily-life photos under the first two columns
    xl = xm - (sum(ws) + gap * (len(ws) - 1)) / 2
    for nm, w in zip(names, ws):
        p += jpeg(xl, top, w, ph, FG / "intro" / f"{nm}.jpg")
        xl += w + gap
    p += text(xl - gap, yw, "from Wikipedia", SZ["cite"], anchor="end")
    w0, h0 = Image.open(FG / "intro" / "textile.jpg").size
    wt = ph * w0 / h0
    p += jpeg(cx[2] - wt / 2, top, wt, ph, FG / "intro" / "textile.jpg")
    p += text(cx[2] + wt / 2, yw, "from Wikipedia", SZ["cite"], anchor="end")
    p += text(xm, yl, "moirés in daily life", SZ["label"], anchor="middle")
    p += text(cx[2], yl, [("French ", ""), ("moire", "i"), (" “watered textile”", "")], SZ["label"], anchor="middle")
    g += layer("photos", p)
    save(f"patterns-{n}", g)


# ------------------------------------------------------------------ frame 1: moire superlattices
def caption(x, y, head, rows, size0=SZ["label"]):
    """a bold head and lines below it (black), centered at x; rows: mixed() parts per line, the first at size0"""
    g = text(x, y, [(head, "b")], SZ["body"], anchor="middle")
    for j, r in enumerate(rows):
        g += mixed(x, y + 3.9 + 3.3 * j, r, size0 if j == 0 else SZ["small"], "middle")[0]
    return g


def micro_cell(cx, cy, a, colors, dim, name, ya, ytext):
    """CDB, Dec 8 (after his intro slide): three hexagons of a honeycomb, drawn as the stacking icons, with the atoms of
    the two sublattices in colors[0] and colors[1]; the lattice constant as a double arrow at height ya between the
    centers of the two top hexagons, with dim (parts for mixed) above it, and the material's name on the baseline ytext"""
    import math
    r = a / 3 ** 0.5
    cs = [(-a / 2, -a * 3 ** 0.5 / 4), (a / 2, -a * 3 ** 0.5 / 4), (0.0, a * 3 ** 0.5 / 4)]
    g, atoms = "", {}
    for c in cs:
        pts = []
        for k, ang in enumerate((30, 90, 150, 210, 270, 330)):
            q = (cx + c[0] + r * math.cos(math.radians(ang)), cy + c[1] - r * math.sin(math.radians(ang)))
            pts.append(q)
            atoms[(round(q[0], 3), round(q[1], 3))] = k % 2
        g += f'<polygon points="{" ".join(f"{x:.3f},{y:.3f}" for x, y in pts)}" fill="none" stroke="#000000" stroke-width="0.22"/>'
    g += "".join(circle(x, y, 0.38, colors[sub]) for (x, y), sub in atoms.items())
    g += arrow(cx - a / 2, ya, cx + a / 2, ya, sw=0.2, head=0.75, both=True)
    g += mixed(cx, ya - 1.8, dim, SZ["body"], "middle")[0]              # math: at the body size (CDB, Dec 8, 23:16:
                                                                         # apart from the arrow)
    g += text(cx, ytext, name, SZ["label"], anchor="middle")
    return g


def moire(n):
    """moiré superlattices: twist and mismatch, with an AA site at the center of each hexagon (CDB, Dec 8). Below: the
    unit cells of graphene and hBN, and the moiré period (only the equation boxed, CDB, Dec 8); right (n = 3): locally a
    twist is a shift, and the colorbar of the stacking-energy maps on the row of the period"""
    cx, _ = columns(3)                        # 30, 80, 130
    st = "_stackings" if n == 3 else ""
    top = 4.0
    _, fh = figsize("twist_moire", 40)
    yc = top + fh + 4.6                       # the captions
    yb, yt = 63.6, 72.8                       # the bottom row: center of the unit cells; baseline of its last line
                                              # (CDB, Dec 8, 23:16: the cells and their names a little lower)
    yp = yb + 0.8                             # (CDB, Dec 8: graphene and hBN lower, so this line too); the period box
                                              # and its heading a little lower too (CDB, Dec 8, 17:50)
    ag, ah = 4.2, 4.2 * 1.1                   # the unit cells: graphene and hBN (drawn 10 % larger)
    ya = yb - 1.75 * ah / 3 ** 0.5 - 1.1      # their arrows, on one line
    g = layer("twist", fig(f"twist_moire{st}", cx[0], top, 40)
              + caption(cx[0], yc, "twist", [["identical layers, angle ", ("$", r"\theta")]], SZ["body"]))
    # CDB, Dec 8 (21:08): real space, once: x along the zigzag direction of every lattice, in the empty lower-left
    # corner of the first hexagon's box
    g += layer("axes", axes_icon(cx[0] - 18.6, top + fh - 1.0, 4.0, size=SZ["body"]))
    if n >= 2:
        g += layer("graphene", micro_cell(18.0, yb, ag, ("#000000", "#000000"), [("$", r"a\approx0.25"), " nm"],
                                          "graphene", ya, yt))
        g += layer("mismatch", fig(f"mismatch_moire{st}", cx[1], top, 40)
                   + caption(cx[1], yc, "lattice mismatch", [["lattice constants ", ("$", "a"), " and ", ("$", r"(1+\epsilon)\,a")]],
                             SZ["body"]))                 # CDB, Dec 8: math at the body size; the examples below
        g += layer("hBN", micro_cell(42.0, yb, ah, (C["boron"], C["nitrogen"]), [("$", r"(1+\epsilon)\,a"), ",  ",
                                                                            ("$", r"\epsilon\approx1.8\%")], "hBN",
                                     ya, yt))
        e, w, h, _ = eq(r"L\simeq\frac{a}{\sqrt{\epsilon^2+\theta^2}}", cx[1], yp, SZ["key"], "c")
        hh, pw = h + 2.0, w + 2 * KEYBOX["padx"]
        g += layer("moire period", text(cx[1], yp - hh / 2 - 1.7, [("moiré period", "b")], SZ["body"], anchor="middle")
                   + rect(cx[1] - pw / 2, yp - hh / 2, pw, hh, sw=KEYBOX["sw"]) + e
                   + mixed(cx[1], yt, [("$", r"\approx14"), " nm for ", ("$", r"\theta=1^\circ"), " or graphene on hBN"],
                           SZ["body"], "middle")[0])
    if n >= 3:
        x = cx[2]
        kb = text(x, top + KEYH / 2 + 0.36 * SZ["key"], [("locally a twist is a shift", "i")], SZ["key"],
                  anchor="middle")                # CDB, Dec 9: a heading, not a box (the period is the result)
        _, ih = figsize("stacking_icons", 40)
        _, eh = figsize("energy_bar", 26)                 # drawn 26 mm wide (figures.make_all)
        ye = yc                                   # the equation on the row of the captions
        y1 = ye - 6.8                             # the line above it
        icons_top = (top + KEYH + y1 - 2.0) / 2 - ih / 2
        g += layer("local stacking", kb + fig("stacking_icons", x, icons_top, 40)
                   + text(x, y1, "the moiré is a map of local stackings", SZ["label"], anchor="middle")
                   + eq(r"\bm\phi_0(\bm r)\simeq\theta\,\hat{\bm z}\times\bm r+\epsilon\,\bm r", x, ye, SZ["body"], "bc")[0])
        g += layer("stacking energy colorbar", fig("energy_bar", x, yp - eh / 2, 26))
    save(f"moire-{n}", g)


# ------------------------------------------------------------------ frame: flat moire bands
def flatbands(n):
    """the continuum model of twisted bilayer graphene (Bistritzer and MacDonald 2011): bands at 2 deg and at the
    model's magic angle, the moiré Brillouin zone (gamma, kappa, mu, kappa': CDB's notation), and the bandwidth of the
    two central bands against the twist (figures/tbg_flat_bands.svg, w = 110 meV, v_F = 1e6 m/s; BMContinuum.jl)"""
    g = layer("bands", fig("tbg_flat_bands", 80, 7.6, 144))         # CDB, Dec 8: our bands, so no citation under them
    g += layer("references", cite(CORNER["x"], CORNER["top"], "R. Bistritzer and A. H. MacDonald", "PNAS", "108",
                                  "12233 (2011)", "end")
               + cite(CORNER["x"], CORNER["top"] + CORNER["dy"], "E. Suárez Morell et al.", "PRB", "82", "121407(R) (2010)", "end")
               + cite(CORNER["x"], CORNER["top"] + 2 * CORNER["dy"], "E. J. Mele", "PRB", "81", "161405(R) (2010)", "end"))
    if n >= 2:
        g += layer("message", keybox(80, 67.2, [("flat bands", "b"), (": kinetic energy is quenched, Coulomb interaction "
                                                                  "dominates", "")])[0])
    save(f"flatbands-{n}", g)


# ------------------------------------------------------------------ frame 2: quantum phases in moire materials
COLS = [   # (heading: the material, subheading: its phases, panel from figures/papers, citations: the panel's first,
           # underlined; CDB, Dec 8 (21:08): one paper per line, so the third column fits in four lines)
    ("twisted bilayer graphene", "correlated insulators and superconductivity", "cao2018_sc.png",
     [[("Y. Cao et al., Nature ", ""), ("556", "b"), (", 43 (2018)", "")],
      [("Y. Cao et al., Nature ", ""), ("556", "b"), (", 80 (2018)", "")]]),
    ("TMD heterobilayers", "Hubbard physics: Mott and Wigner crystal states", "regan2020_odrc.png",
     [[("E. C. Regan et al., Nature ", ""), ("579", "b"), (", 359 (2020)", "")],
      [("Y. Tang et al., Nature ", ""), ("579", "b"), (", 353 (2020)", "")]]),
    ("twisted MoTe₂, graphene on hBN", "integer and fractional quantum anomalous Hall", "lu2024_fqah.png",
     [[("Z. Lu et al., Nature ", ""), ("626", "b"), (", 759 (2024)", "")],
      [("J. Cai et al., Nature ", ""), ("622", "b"), (", 63 (2023)", "")],
      [("H. Park et al., Nature ", ""), ("622", "b"), (", 74 (2023)", "")],
      [("M. Serlin et al., Science ", ""), ("367", "b"), (", 900 (2020)", "")]]),
]
# CDB, Dec 8 (21:08): our own y label in words beside the panels whose axis is not self-explanatory. Regan et al., Fig. 2a:
# the optically detected resistance and capacitance (ODRC) signal, the change of the WSe2 exciton reflectance (Delta OC)
# when an ac gate voltage charges the moire region; it dips where charging is suppressed: the insulating states at
# n/n0 = 1/3, 2/3 and 1 (the dashed lines)
YLABELS = {"regan2020_odrc.png": ["compressibility signal"]}   # CDB, Dec 9: no proportional sign   # CDB, Dec 8 (23:10): the charging of the
# moiré layer, set by its quantum capacitance e^2 dn/dmu, so a measure of the compressibility (and of the resistance at
# the higher frequency); LaTeX for the proportional sign, which Noto Sans lacks


def paper(name, cx, y, height=None, width=None):
    """a panel cropped from a paper (figures/papers, tools/paper_panels.py), centered at cx with its top at y;
    returns (group, width, height)"""
    from PIL import Image
    from svgkit import image
    png = FG / "papers" / name
    w0, h0 = Image.open(png).size
    w, h = (width, width * h0 / w0) if width else (height * w0 / h0, height)
    if png.suffix == ".jpg":
        return jpeg(cx - w / 2, y, w, h, png), w, h
    return image(cx - w / 2, y, w, h, png), w, h


def jpeg(x, y, w, h, path):
    import base64
    raw = base64.b64encode(pathlib.Path(path).read_bytes()).decode()
    data = "\n".join(raw[i:i + 76] for i in range(0, len(raw), 76))
    return (f'<image x="{x:.3f}" y="{y:.3f}" width="{w:.3f}" height="{h:.3f}" preserveAspectRatio="none" '
            f'xlink:href="data:image/jpeg;base64,{data}"/>')


def phases(n):
    """CDB, Dec 8 (fourth pass): the slide says why moiré materials are of interest, so the platform message is the box at
    the bottom (no lead line), and the structure waits for the relaxation slides. Three columns of one kind, the
    material as the heading and its phases under it; the panels scaled so that their plot frames have one height and
    their tops on one line (the frames' rows in FRAMES, measured on the panel images: legends and top axes sit above
    them); the citations under each panel (the panel's source first; Cao et al.'s two papers on one line); the reviews
    in green in the bottom-left corner: Andrei et al., Nat. Rev. Mater. 6, 201 (2021); Mak and Shan, Nat. Nanotechnol.
    17, 686 (2022) and Natl. Sci. Rev. 13, nwag069 (2026)."""
    from PIL import Image
    cx, cw = columns(3)
    yh, ys, yf, hf = 6.4, 10.2, 18.8, 25.6                    # headings, subheadings; the frames: top and height
    tops, bottoms, panels = [], [], []
    for head, sub, png, refs in COLS:
        w0, h0 = Image.open(FG / "papers" / png).size
        f0, f1 = FRAMES[png]
        h = hf / ((f1 - f0) / h0)                             # the panel's height for a frame of height hf
        tops.append(yf - f0 / h0 * h)
        bottoms.append(tops[-1] + h)
        panels.append((png, h, w0 * h / h0))
    yc = max(bottoms) + 3.4                                   # the citations: one baseline under the lowest panel
    g = ""
    for i, ((head, sub, png, refs), (_, h, w)) in enumerate(zip(COLS[:n], panels)):
        x = cx[i]
        assert w <= cw + 0.5, (png, w, cw)
        c = (text(x, yh, [(head, "b")], SZ["body"], anchor="middle")
             + text(x, ys, sub, SZ["label"], anchor="middle")
             + paper(png, x, tops[i], height=h)[0])
        c += "".join(text(x, yc + 2.4 * j, r, SZ["cite"], anchor="middle", color=C["cite"]) for j, r in enumerate(refs))
        wu = textwidth(refs[0], SZ["cite"])                   # the panel's source, underlined (CDB, Dec 8, 21:08)
        c += line(x - wu / 2, yc + 0.45, x + wu / 2, yc + 0.45, color=C["cite"], sw=0.13)
        if png in YLABELS:                                    # our own y label, left of the panel, centered on its frame
            f0, f1 = FRAMES[png]
            h0 = Image.open(FG / "papers" / png).size[1]
            yl = tops[i] + (f0 + f1) / 2 / h0 * h
            c += (f'<g transform="translate({x - w / 2 - 1.3:.2f},{yl:.2f}) rotate(-90)">'
                  + mixed(0, 0, YLABELS[png], SZ["label"], "middle")[0] + "</g>")
        g += layer(head, c)
    if n == 3:
        ylast = yc + 2.4 * (max(len(r) for *_, r in COLS) - 1)  # the last line of citations
        yk = (ylast + 1.0 + CORNER["bottom"] - 2.0) / 2           # the box halfway to the reviews (CDB, Dec 8, 21:08: lower)
        g += layer("platform", keybox(80, yk, [("moiré materials", "b"), (": a tunable platform for the interplay of "
                                                                         "correlations and topology", "")])[0])
        # CDB, Dec 8 (23:30): the materials are the platform, not the bands; "tunable", "the interplay of"
        reviews = [("reviews: E. Y. Andrei et al., Nat. Rev. Mater. ", ""), ("6", "b"), (", 201 (2021); K. F. Mak and "
                   "J. Shan, Nat. Nanotechnol. ", ""), ("17", "b"), (", 686 (2022); Natl. Sci. Rev. ", ""), ("13", "b"),
                   (", nwag069 (2026)", "")]
        g += layer("reviews", text(CORNER["xl"], CORNER["bottom"], reviews, SZ["cite"], color=C["cite"]))
    save(f"phases-{n}", g)


FRAMES = {"cao2018_sc.png": (63.5, 547.0),                  # the plot frame's top and bottom rows in each panel image
          "regan2020_odrc.png": (65.5, 556.5),              # (rows where more than 45 % of the pixels are dark)
          "lu2024_fqah.png": (103.0, 526.0)}


# ------------------------------------------------------------------ frame 3: lattice relaxation
def relax(n):
    """CDB, Dec 8 (after the first mock's spacing): rigid and relaxed side by side, the stacking energy larger on the
    right (no reference: the curve is well known). The relaxed map (MoireRelax, 0.5 deg) marks the local rotation at
    every AA, AB and BA site: ~3.6 theta at AA (twists more, red), ~0.24 theta in the AB and BA domains (untwist, blue),
    and the line under its equation says so in the same colors. Below: the message as bullets on the left, beside Yoo et
    al.'s dark-field TEM (Fig. 1d: the graphene diffraction peak g = 10-10 selected) on the right (CDB, Dec 8, 23:30:
    Alden et al.'s citation removed, "it does not add anything").
    CDB, Dec 8 (21:08): the opening line further from the content; u_l defined (the displacement field of layer l by
    relaxation; for a twist u2 - u1 is nearly a pure curl, z x grad chi, as the arrows show); Yoo et al.'s panel larger,
    with its technique; the bullets as one block, the citation under it."""
    from figures import TWIST_MORE, UNTWIST
    top, ms = 10.4, 28.0                                     # headings; map width (CDB, Dec 9: all up)
    xr, xd, xe = 26.0, 67.0, 122.0                           # rigid, relaxed, stacking energy
    ym = top + 2.6
    _, mh = figsize("twist_moire_stackings_28", ms)
    ye = ym + mh + 4.4                                       # the equations
    g = layer("wrinkle", text(80, 3.8, [("there is a slight wrinkle to this story …", "i")], SZ["key"], anchor="middle"))
    g += layer("rigid moiré", text(xr, top, [("rigid", "b")], SZ["body"], anchor="middle")
               + fig("twist_moire_stackings_28", xr, ym, ms)
               + mixed(xr, ye, [("$", r"\bm\phi_0(\bm r)=\theta\,\hat{\bm z}\times\bm r")], SZ["body"], "middle")[0])
    xc = xe - 24.5 + 30.0                                    # the plot's center (figures.stacking_energy: box 13-47 mm)
    g += layer("stacking energy", text(xc, top, [("stacking energy", "b"), (" (bilayer graphene)", "")], SZ["body"],
                                       anchor="middle")    # CDB, Dec 9 (09:40): over the curve, the symmetry under it
               + mixed(xc, top + 3.2, [("$", r"C_{6v}"), " stacking symmetry: AB and BA equivalent"], SZ["small"],
                       "middle")[0]
               + fig("stacking_energy", xe, top + 4.2, 49))        # drawn 49 mm wide
    if n >= 2:
        g += layer("relaxed", mixed(xd, top, [("relaxed", "b"), " (", ("$", r"\theta=0.5^\circ"), ")"], SZ["body"],
                                    "middle")[0]
                   + fig("twist_moire_relaxed_28", xd, ym, ms)
                   + mixed(xd, ye, [("$", r"\bm\phi(\bm r)=\bm\phi_0(\bm r)+\bm u_2(\bm r)-\bm u_1(\bm r)")],
                           SZ["body"], "middle")[0]
                   + text(xd, ye + 4.8, [("AB and BA untwist", "", UNTWIST), (", ", ""), ("AA twists more", "", TWIST_MORE)],
                          SZ["label"], anchor="middle"))
    if n >= 3:
        yh = 15.4                                            # Yoo et al.: height (CDB, Dec 8, 21:08: a little larger)
        yt = ye + 11.2                                       # its top (Dec 9: clear of the C6v line)
        xy = 152.0 - yh * 4.158 / 2                          # its center: the panel ends at the right margin
        yoo, wy, hy = paper("yoo2019_df.jpg", xy, yt, height=yh)
        yc = yt + hy + 5.4                                   # the citations' baseline
        c = (text(xy, yt - 1.4, "dark-field TEM", SZ["label"], anchor="middle")
             + yoo + "".join(text(xy - wy / 2 + wy * (k + 0.5) / 4, yt + hy + 2.4, lab, SZ["small"], anchor="middle")
                             for k, lab in enumerate(["0.1°", "0.4°", "0.8°", "1.2°"]))
             + cite(xy, yc, "H. Yoo et al.", "Nat. Mater.", "18", "448 (2019)", "middle"))
        rows = [["•  atomic displacements ", ("$", r"\bm u_l(\bm r)"), " of layer ", ("$", "l")],   # CDB, 22:29: no "relaxation:"
                ["•  twist: ", ("$", r"\bm u_2-\bm u_1\simeq\hat{\bm z}\times\nabla\chi"), ", a pure curl"],
                ["•  AB/BA domains, walls ", ("$", r"\sim6"), " nm wide: partial dislocations"],
                ["•  below ", ("$", r"\theta\sim1^\circ"), ": triangular domains"]]
        xb, y0b = 12.0, yt + 0.2                             # CDB, Dec 8 (23:30): no Alden et al.; the block lower,
        dyb = (yc - 1.8 - y0b) / (len(rows) - 1)             # away from "AB and BA untwist" (Dec 9: a little up again)
        c += "".join(mixed(xb, y0b + dyb * j, r, SZ["body"])[0] for j, r in enumerate(rows))
        for r in rows:
            assert xb + mixed(0, 0, r, SZ["body"])[1] < xy - wy / 2 - 3.0, r
        g += layer("experiment and message", c)
    save(f"relax-{n}", g)


# ------------------------------------------------------------------ frame 4: relaxation shapes the bands
def relaxbands(n):
    """why relaxation matters for electrons. Nam and Koshino, PRB 96, 075311 (2017), panel from the corrected Fig. 3(d)
    (1.05 deg); CDB, Dec 8: the gaps that relaxation opens marked by our own double arrows beside the panel, at the
    energies of the paper's arrows (rows 282-357 and 396-477 of the panel image: frame 0.10 eV at row 55, -0.10 eV at
    row 729.5), with the paper's values (~24 and ~25 meV); the top text spaced out, the figures lower and larger, the
    references lower. Jung et al. (2015), aligned graphene on hBN: the gap at the Dirac point is ~1 meV rigid, ~7 meV
    relaxed, ~20 meV with exchange (Fig. 1b)."""
    cx, cw = columns(2, gutter=8)
    top, ph_h = 14.6, 42.0                                   # CDB, Dec 8: the panels and citations a little higher
    nk, wn, hn = paper("namkoshino2020_bands.png", cx[0], top, height=ph_h)
    k = ph_h / 780.0                                          # mm per pixel of the panel image
    xa = cx[0] + wn / 2 + 2.0                                 # the gap arrows, right of the panel
    gaps = ""
    for (r0, r1), lab in (((282.0, 357.0), r"\sim24"), ((396.0, 477.0), r"\sim25")):   # CDB, Dec 8 (23:10): \sim
        y0, y1 = top + r0 * k, top + r1 * k                                            # in LaTeX (Noto Sans has no ∼)
        gaps += arrow(xa, y0, xa, y1, sw=0.3, head=0.9, both=True)
        gaps += mixed(xa + 1.4, (y0 + y1) / 2 + 0.7, [("$", lab), " meV"], SZ["small"])[0]
    g = layer("twisted bilayer graphene",
              text(cx[0], 5.6, [("twisted bilayer graphene", "b")], SZ["body"], anchor="middle")
              + text(cx[0], 10.2, "relaxation isolates flat bands from dispersive bands", SZ["label"], anchor="middle")
              + nk + text(cx[0] + wn / 2 + 1.2, top + 6.0, "relaxed", SZ["small"])
              + text(cx[0] + wn / 2 + 1.2, top + 9.0, "rigid", SZ["small"], color="#d40000")
              + layer("gaps", gaps)
              + cite(cx[0], top + ph_h + 4.2, "N. N. T. Nam and M. Koshino", "PRB", "96", "075311 (2017)", "middle"))
    if n >= 2:
        wj = ph_h * 485.0 / 634.0                            # CDB, Dec 8 (21:08): the plot frame (columns 86.5 to 479 of
        xj = cx[1] - wj * ((86.5 + 479.0) / 2 / 485.0 - 0.5)   # the 485-pixel panel) centered on the column, under its
        jg, wj, hj = paper("jung2015_gap.png", xj, top, height=ph_h)   # headings and over its citation
        g += layer("graphene on hBN",
                   text(cx[1], 5.6, [("graphene on hBN", "b")], SZ["body"], anchor="middle")
                   + text(cx[1], 10.2, "relaxation opens the gap at the Dirac point", SZ["label"], anchor="middle")
                   + jg
                   + cite(cx[1], top + ph_h + 4.2, "J. Jung et al.", "Nat. Commun.", "6", "6308 (2015)", "middle"))
        arrow_ = ("$", r"\;\rightarrow\;")
        g += layer("message", keybox(80, 69.6, ["lattice relaxation", arrow_, "interlayer moiré potential", arrow_,
                                                "electronic bands"])[0])          # CDB, Dec 8 (23:30): no bold, the
        # box is the emphasis and the three links of the chain are equal; (Dec 9, 00:55) "structure" only once:
        # relaxation, the moiré potential it changes, the bands of the two panels (and of the title)
    save(f"relaxbands-{n}", g)


def make_all():
    acknowledgments()                                       # the title slide is CDB's slides/titleslide.svg
    for k in range(len(PARTS) + 1):
        outline(k)
    for n in (1, 2):
        patterns(n)                                         # CDB's introduction-1.svg, redrawn in Noto Sans
    for n in (1, 2, 3):
        moire(n)
        phases(n)
        relax(n)
    for n in (1, 2):
        relaxbands(n)
        flatbands(n)


if __name__ == "__main__":
    make_all()
    print(sorted(p.name for p in SL.glob("*.svg")))

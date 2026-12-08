"""slides.py (v2): mock slides of "Slip superlattices: bending the rules of moire" (slides/*.svg).

Part 1 (title, acknowledgments, outline and dividers, introduction) and shared helpers; part 2 is in slides2.py.
Grid: content between x = 8 and 152 mm; boxes 0.15 mm; key messages at 3.0 mm in boxes of one height."""
import pathlib

from svgkit import (BOX, C, KEYBOX, MARGIN, SZ, W, arrow, boxwidth, circle, columns, document, embed, eq, eqbox, highlight, keybox, layer, line,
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
           "bending-to-moire": ("question",),
           "outlook": ("electrons", "tunneling"),
           "backup": ("models", "stacking", "cost", "suspended-ghbn", "suspended-ghbn-moire", "free-edges", "suspended-tbg",
                      "energetics", "interlayer")}


def save(name, content, h=76.4, title=None):
    base = name.rsplit("-", 1)[0] if name[-1].isdigit() else name
    sub = next((f for f, frames in FOLDERS.items() if base in frames), "")
    out = SL / sub / f"{name}.svg"
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(document(content, 160, h, title or name))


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


def stacking_colorbar(x, y, h=26.0, w=2.2):
    """a vertical colorbar of the stacking energy E from AB/BA (0, bottom) to AA (top) on the square-root scale of the
    3D figure, (E/E_AA)^0.5, with the stackings named at their energies (the study's stacking energy along the
    armchair line: SP at 3.06, AA at 17.62 meV/cell)"""
    import csv
    import numpy as np
    from svgkit import DATA, energy_color
    rows = list(csv.DictReader(open(DATA / "gamma_cut.csv")))
    sc = np.array([float(r["s_A"]) for r in rows]); gc = np.array([float(r["gamma_meV_per_cell"]) for r in rows])
    e_aa, e_sp = float(gc[0]), float(np.interp(1.5 * 2.46 / np.sqrt(3), sc, gc))
    n = 60
    g = "".join(f'<rect x="{x:.3f}" y="{y + h - h * (i + 1) / n:.3f}" width="{w}" height="{h / n + 0.05:.3f}" '
                f'fill="{energy_color((i + 0.5) / n)}"/>' for i in range(n))
    g += rect(x, y, w, h)
    g += text(x + w / 2, y - 5.2, [("layer", "b")], SZ["label"], anchor="middle")
    g += text(x + w / 2, y - 2.2, [("stacking", "b")], SZ["label"], anchor="middle")
    for frac, lab in ((1.0, "AA"), ((e_sp / e_aa) ** 0.5, "SP"), (0.0, "AB, BA")):     # square-root scale, as the figure
        yy = y + h - h * frac
        g += line(x + w, yy, x + w + 1.0, yy, sw=BOX)
        g += text(x + w + 1.8, yy + 0.36 * SZ["label"], lab, SZ["label"])
    return g


def titleslide_3d():
    """version B: the 3D view of the relaxed bilayer on a lattice of bumps (results/title_slip_superlattice.png),
    centered under the centered title, with a colorbar that names the stackings"""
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
    g += layer("colorbar: stacking", stacking_colorbar(80 + w / 2 + 7.0, top + h / 2 - 9.25, h=22.0))
    g += text(6, 86.0, "9 December 2026 @ CTCP, National Yang Ming Chiao Tung University", 2.8)
    g += placeholder(125, 78, 13, 10, ["NCKU", "logo"])
    g += placeholder(141, 78, 13, 10, ["QFort", "logo"])
    save("titleslide-generated", g, h=90)                      # slides/titleslide.svg is CDB's edited version


# ------------------------------------------------------------------ acknowledgments
def acknowledgments():
    """CDB, Dec 8: the photos and the UAntwerp logo from CDB's acknowledgments_figs.svg (figures/people,
    figures/logos/uantwerp.png), what each collaborator does (theory, experiment), the institutes' logos beside the
    photos (UAntwerp left, QFort right, larger), and the funding: the NCKU start-up grant, from TSMC's endowment of
    NCKU (figures/logos/tsmc.png, rendered from CDB's tsmc.svg); the reference in the bottom-right corner"""
    from PIL import Image
    from svgkit import image
    ph, top = 27.0, 4.6
    people = ((44.0, "covaci.png", "Lucian Covaci", ["University of Antwerp, Belgium",
                                                     "theory: atomistic modeling, molecular dynamics"]),
              (102.0, "chen.png", "Tse-Ming Chen", ["NCKU and QFort, Taiwan",
                                                    "experiment: patterned hBN substrates and devices"]))
    g, edges = "", []
    for x, png, name, lines in people:
        w0, h0 = Image.open(FG / "people" / png).size
        w = ph * w0 / h0
        g += image(x - w / 2, top, w, ph, FG / "people" / png)
        g += text(x, top + ph + 4.6, [(name, "b")], SZ["body"], anchor="middle")
        for j, line in enumerate(lines):
            g += text(x, top + ph + 8.4 + 3.2 * j, line, SZ["small"], anchor="middle")
        edges.append((x - w / 2, x + w / 2))
    ua = 14.0                                                 # UAntwerp, left of Lucian
    g += image(edges[0][0] - 4.0 - ua, top + ph / 2 - ua / 2, ua, ua, FG / "logos" / "uantwerp.png")
    qh = 10.5                                                 # QFort, right of Tse-Ming
    g += image(edges[1][1] + 4.0, top + ph / 2 - qh / 2, qh * 839 / 302, qh, FG / "logos" / "qfort.png")
    runs = [("Funding", "b"), (": NCKU start-up grant (TSMC endowment)", "")]
    tw = textwidth(runs, SZ["body"])
    sh, th = 17.0, 14.0                                       # the NCKU seal and the TSMC logo
    tsw = th * 1000 / 789
    x0, yc = 80 - (sh + 5 + tw + 5 + tsw) / 2, 57.0
    g += image(x0, yc - sh / 2, sh, sh * 958 / 960, FG / "logos" / "ncku.png")
    g += text(x0 + sh + 5, yc + 0.8, runs, SZ["body"])
    g += image(x0 + sh + 5 + tw + 5, yc - th / 2, tsw, th, FG / "logos" / "tsmc.png")
    g += own(152.0, 71.6, ", L. Covaci, and T.-M. Chen, in preparation", anchor="end")
    save("acknowledgments", g)


# ------------------------------------------------------------------ outline and dividers (new layout)
PARTS = [
    ("introduction", "what are moiré materials and why are they interesting"),
    ("moiré gives bending", "a membrane Peierls–Nabarro theory of buckled graphene on hBN"),
    ("bending gives moiré", "stretch or slip: slip superlattices"),
    ("outlook: electronic properties and experiments", "a tight-binding model with smooth displacements, and patterned substrates"),
]


def outline(k):
    """k = 0: the outline, numbered parts; k = 1..5: the divider of part k, which is highlighted (navy number,
    bold title, one-line description) while the other parts fade. The parts never move."""
    n, dy, r = len(PARTS), 13.0, 3.0
    yc0 = 76.4 / 2 - (n - 1) * dy / 2 - 1.5
    ds = 7 * 0.352778                                       # the one-line descriptions: 7 pt
    tw = max(max(textwidth([(p, "b")], SZ["outline"]), textwidth(d, ds)) for p, d in PARTS)
    x0 = 80 - (2 * r + 4.0 + tw) / 2
    xt = x0 + 2 * r + 4.0
    g = ""
    for i, (part, desc) in enumerate(PARTS, 1):
        yc = yc0 + (i - 1) * dy
        cur = k == i
        fs = SZ["outline"]
        item = (circle(x0 + r, yc, r, C["navy"]) + text(x0 + r, yc + 0.36 * fs, [(str(i), "b")], fs, anchor="middle",
                                                       color="#ffffff")
                if cur else
                circle(x0 + r, yc, r, "none", stroke=C["navy"], sw=0.25) + text(x0 + r, yc + 0.36 * fs, str(i), fs,
                                                                                anchor="middle", color=C["navy"]))
        item += text(xt, yc + 0.36 * SZ["outline"], [(part, "b" if cur else "")], SZ["outline"])
        if cur:
            item += text(xt, yc + 5.6, desc, ds)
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


def patterns():
    """CDB's introduction-1.svg (Dec 8), redrawn in Noto Sans on the column grid: two square grids, the second turned
    by 10 deg, and their moiré; below, moirés in daily life (CDB's photos; the parrot and the textile from Wikipedia)
    and the word's origin. The photos are in figures/intro, taken from CDB's slide."""
    from PIL import Image
    cx, _ = columns(3)                                     # 30, 80, 130
    yc = 23.0                                              # the centers of the grids
    g = text(80, 7.4, [("a ", ""), ("moiré", "b"), (" is a visual interference pattern", "")], SZ["key"], anchor="middle")
    g += grid(cx[0], yc) + grid(cx[1], yc, angle=10.0) + grid(cx[2], yc) + grid(cx[2], yc, angle=10.0)
    xp, xe = (cx[0] + cx[1]) / 2, (cx[1] + cx[2]) / 2      # + and =
    g += line(xp - 4.0, yc, xp + 4.0, yc, sw=0.4) + line(xp, yc - 4.0, xp, yc + 4.0, sw=0.4)
    g += line(xe - 4.0, yc - 1.3, xe + 4.0, yc - 1.3, sw=0.4) + line(xe - 4.0, yc + 1.3, xe + 4.0, yc + 1.3, sw=0.4)
    for x, lab in zip(cx, ("pattern 1", "pattern 2", "moiré")):
        g += text(x, 41.0, lab, SZ["body"], anchor="middle")
    ph, top, gap = 17.0, 45.0, 3.0                         # the photos
    names = ("chair", "screen", "parrot")
    ws = [ph * Image.open(FG / "intro" / f"{nm}.jpg").size[0] / Image.open(FG / "intro" / f"{nm}.jpg").size[1]
          for nm in names]
    xl = (cx[0] + cx[1]) / 2 - (sum(ws) + gap * (len(ws) - 1)) / 2
    for nm, w in zip(names, ws):
        g += jpeg(xl, top, w, ph, FG / "intro" / f"{nm}.jpg")
        xl += w + gap
    g += text(xl - gap, top + ph + 2.6, "from Wikipedia", SZ["cite"], anchor="end")
    w0, h0 = Image.open(FG / "intro" / "textile.jpg").size
    wt = ph * w0 / h0
    g += jpeg(cx[2] - wt / 2, top + 0.0, wt, ph, FG / "intro" / "textile.jpg")
    g += text(cx[2] + wt / 2, top + ph + 2.6, "from Wikipedia", SZ["cite"], anchor="end")
    yl = 70.0
    g += text((cx[0] + cx[1]) / 2, yl, "moirés in daily life", SZ["body"], anchor="middle")
    g += text(cx[2], yl, [("from French ", ""), ("moire", "i"), (" “watered textile”", "")], SZ["body"], anchor="middle")
    save("patterns", g)


# ------------------------------------------------------------------ frame 1: moire superlattices
def caption(x, y, head, rows):
    """a bold head and lines below it (black), centered at x; rows: mixed() parts per line"""
    g = text(x, y, [(head, "b")], SZ["body"], anchor="middle")
    for j, r in enumerate(rows):
        g += mixed(x, y + 3.7 + 3.3 * j, r, SZ["label"] if j == 0 else SZ["small"], "middle")[0]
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
    g += mixed(cx, ya - 1.0, dim, SZ["label"], "middle")[0]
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
    yb, yt = 62.8, 70.6                       # the bottom row: center of the period box; baseline of its last line
    ag, ah = 4.2, 4.2 * 1.1                   # the unit cells: graphene and hBN (drawn 10 % larger)
    ya = yb - 1.75 * ah / 3 ** 0.5 - 1.1      # their arrows, on one line
    g = layer("twist", fig(f"twist_moire{st}", cx[0], top, 40)
              + caption(cx[0], yc, "twist", [["identical layers, angle ", ("$", r"\theta")],
                                             ["e.g. twisted bilayer graphene"]]))
    if n >= 2:
        g += layer("graphene", micro_cell(18.0, yb, ag, ("#000000", "#000000"), [("$", r"a\approx0.25"), " nm"],
                                          "graphene", ya, yt))
        g += layer("mismatch", fig(f"mismatch_moire{st}", cx[1], top, 40)
                   + caption(cx[1], yc, "lattice mismatch", [["lattice constants ", ("$", "a"), " and ", ("$", r"(1+\epsilon)\,a"), ""],
                                                             ["e.g. graphene on hBN, ", ("$", r"\epsilon\approx1.8\%")]]))
        g += layer("hBN", micro_cell(42.0, yb, ah, (C["boron"], C["nitrogen"]), [("$", r"(1+\epsilon)\,a")], "hBN",
                                     ya, yt))
        e, w, h, _ = eq(r"L\simeq\frac{a}{\sqrt{\epsilon^2+\theta^2}}", cx[1], yb, SZ["key"], "c")
        hh, pw = h + 2.0, w + 2 * KEYBOX["padx"]
        g += layer("moire period", text(cx[1], yb - hh / 2 - 1.7, [("moiré period", "b")], SZ["body"], anchor="middle")
                   + rect(cx[1] - pw / 2, yb - hh / 2, pw, hh, sw=KEYBOX["sw"]) + e
                   + mixed(cx[1], yt, [("$", r"\approx14"), " nm for ", ("$", r"\theta=1^\circ"), " or graphene on hBN"],
                           SZ["label"], "middle")[0])
    if n >= 3:
        x = cx[2]
        kb, _, _ = keybox(x, top + KEYH / 2, [("locally a twist is a shift", "i")])
        _, ih = figsize("stacking_icons", 40)
        _, eh = figsize("energy_bar", 26)
        ye = yc                                   # the equation on the row of the captions
        y1 = ye - 6.8                             # the line above it
        icons_top = (top + KEYH + y1 - 2.0) / 2 - ih / 2
        g += layer("local stacking", kb + fig("stacking_icons", x, icons_top, 40)
                   + text(x, y1, "the moiré is a map of local stackings", SZ["label"], anchor="middle")
                   + eq(r"\bm\phi_0(\bm r)\simeq\theta\,\hat{\bm z}\times\bm r+\epsilon\,\bm r", x, ye, SZ["body"], "bc")[0])
        g += layer("stacking energy colorbar", fig("energy_bar", x, yb - eh / 2, 26))
    save(f"moire-{n}", g)


# ------------------------------------------------------------------ frame: flat moire bands
def flatbands(n):
    """the continuum model of twisted bilayer graphene (Bistritzer and MacDonald 2011): bands at 2 deg and at the
    model's magic angle, the moiré Brillouin zone (gamma, kappa, mu, kappa': CDB's notation), and the bandwidth of the
    two central bands against the twist (figures/tbg_flat_bands.svg, w = 110 meV, v_F = 1e6 m/s; BMContinuum.jl)"""
    g = layer("bands", fig("tbg_flat_bands", 80, 3.0, 144)
              + cite(80, 58.4, "R. Bistritzer and A. H. MacDonald", "PNAS", "108", "12233 (2011)", "middle"))
    if n >= 2:
        g += layer("message", keybox(80, 65.6, [("flat bands", "b"), (": kinetic energy is quenched, Coulomb interaction "
                                                                  "dominates", "")])[0])
    save(f"flatbands-{n}", g)


# ------------------------------------------------------------------ frame 2: quantum phases in moire materials
COLS = [   # (heading, subheading, panel from figures/papers, citations: the panel's source first)
    ("twisted bilayer graphene", "correlated insulators and superconductivity", "cao2018_sc.png",
     [("Y. Cao et al.", "Nature", "556", "43 (2018)"), ("Y. Cao et al.", "Nature", "556", "80 (2018)")]),
    ("TMD heterobilayers", "Hubbard physics, Mott and Wigner crystal states", "regan2020_odrc.png",
     [("E. C. Regan et al.", "Nature", "579", "359 (2020)"), ("Y. Tang et al.", "Nature", "579", "353 (2020)")]),
    ("topology", "quantum and fractional anomalous Hall effects", "lu2024_fqah.png",
     [("Z. Lu et al.", "Nature", "626", "759 (2024)"), ("M. Serlin et al.", "Science", "367", "900 (2020)"),
      ("J. Cai et al.", "Nature", "622", "63 (2023)"), ("H. Park et al.", "Nature", "622", "74 (2023)")]),
]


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
    """CDB, Dec 8: the spacing of the first mock (boxes of one width, panels of one height and aligned), the bottom
    box lower, and a line that this is a very incomplete overview, with both reviews of Mak and Shan: Nat. Nanotechnol.
    17, 686 (2022) and Natl. Sci. Rev. 13, nwag069 (2026), "Simulating the Hubbard model with moiré semiconductors"."""
    from PIL import Image
    top = [("flat moiré bands", "b"), (": strong correlations, topology, and quantum geometry", "")]
    bot = [("the local stacking sets the moiré bands → ", ""), ("the structure matters", "b")]
    bw = max(boxwidth(top), boxwidth(bot))
    g = layer("message", keybox(80, 6.6, top, width=bw)[0])
    cx, cw = columns(3)
    ptop, ph = 21.4, 26.0
    for i, (head, sub, png, refs) in enumerate(COLS[:n]):
        x = cx[i]
        w0, h0 = Image.open(FG / "papers" / png).size
        w, h = min(cw, ph * w0 / h0), min(ph, cw * h0 / w0)
        c = (text(x, 15.0, [(head, "b")], SZ["body"], anchor="middle")
             + text(x, 18.6, sub, SZ["small"], anchor="middle")
             + paper(png, x, ptop + (ph - h) / 2, height=h)[0])
        for j, (au, jo, vo, rest) in enumerate(refs):
            c += cite(x, ptop + ph + 3.4 + 2.6 * j, au, jo, vo, rest, anchor="middle")
        g += layer(head, c)
    if n == 3:                                # CDB, Dec 8: both reviews of Mak and Shan (2022, and NSR 2026)
        lead = [("a very incomplete overview; for reviews: ", "")]
        refs = [("K. F. Mak and J. Shan, Nat. Nanotechnol. ", ""), ("17", "b"), (", 686 (2022); Natl. Sci. Rev. ", ""),
                ("13", "b"), (", nwag069 (2026)", "")]
        wl, wr = textwidth(lead, SZ["small"]), textwidth(refs, SZ["cite"])
        x0 = 80 - (wl + wr) / 2                 # the line centered as a whole
        g += layer("reviews", text(x0, 63.2, lead, SZ["small"]) + text(x0 + wl, 63.2, refs, SZ["cite"], color=C["cite"]))
        g += layer("structure matters", keybox(80, 69.0, bot, width=bw)[0])
    save(f"phases-{n}", g)


# ------------------------------------------------------------------ frame 3: lattice relaxation
def relax(n):
    """CDB, Dec 8 (after the first mock's spacing): rigid and relaxed side by side, the stacking energy larger on the
    right (Zhou et al. 2015, the study's fit), no text the figures already show. The relaxed map (MoireRelax, 0.5 deg)
    marks the local rotation: ~3.6 theta at AA (twists more), ~0.24 theta in the AB and BA domains (untwist). Below:
    the experiments (Alden 2013, Yoo 2019) and the message; CDB's relaxation theory under the relaxed map"""
    top, ms = 4.6, 29.0                                      # headings; map width
    xr, xd, xe = 27.0, 68.0, 122.0                           # rigid, relaxed, stacking energy
    ym = top + 2.2
    _, mh = figsize("twist_moire_stackings", ms)
    ye = ym + mh + 4.4                                       # the equations
    g = layer("rigid moiré", text(xr, top, [("rigid", "b")], SZ["body"], anchor="middle")
              + fig("twist_moire_stackings", xr, ym, ms)
              + mixed(xr, ye, [("$", r"\bm\phi_0(\bm r)=\theta\,\hat{\bm z}\times\bm r")], SZ["body"], "middle")[0])
    _, eh = figsize("stacking_energy", 52)
    g += layer("stacking energy", text(xe, top, [("stacking energy", "b"), (" (bilayer graphene)", "")], SZ["body"],
                                       anchor="middle")
               + fig("stacking_energy", xe, top + 2.6, 52)
               + cite(xe, top + 2.6 + eh + 2.6, "S. Zhou et al.", "PRB", "92", "155438 (2015)", "middle"))
    if n >= 2:
        g += layer("relaxed", text(xd, top, [("relaxed", "b"), (" (θ = 0.5°)", "")], SZ["body"], anchor="middle")
                   + fig("twist_moire_relaxed", xd, ym, ms)
                   + mixed(xd, ye, [("$", r"\bm\phi(\bm r)=\bm\phi_0(\bm r)+\bm u_2(\bm r)-\bm u_1(\bm r)")],
                           SZ["body"], "middle")[0]
                   + text(xd, ye + 3.8, "AB and BA untwist, AA twists more", SZ["label"], anchor="middle",
                          color=C["slip"])
                   + text(xd, ye + 6.9, [("M. M. Al Ezzi, G. N. Pallewela, ", ""), ("CDB", "b"), (" et al., PRL ", ""),
                                         ("133", "b"), (", 266201 (2024)", "")], SZ["cite"], anchor="middle",
                          color=C["cite"])
                   + own(xd, ye + 9.3, " et al., arXiv:2503.19162 (2025)", anchor="middle"))
    if n >= 3:
        ph_top, ph_h = ye + 12.4, 11.6
        xa, xy = 27.0, 112.0
        alden, wa, _ = paper("alden2013_df.jpg", xa, ph_top, height=ph_h)
        yoo, wy, _ = paper("yoo2019_df.jpg", xy, ph_top + ph_h * 0.07, height=ph_h * 0.86)
        y1 = ph_top + ph_h
        c = (alden + cite(xa, y1 + 2.6, "J. S. Alden et al.", "PNAS", "110", "11256 (2013)", "middle")
             + text(xa - wa / 2 - 1.2, ph_top + ph_h / 2 + 0.7, "bilayer", SZ["small"], anchor="end")
             + yoo + "".join(text(xy - wy / 2 + wy * (k + 0.5) / 4, ph_top + ph_h * 0.93 + 2.2, lab, SZ["small"],
                                  anchor="middle") for k, lab in enumerate(["0.1°", "0.4°", "0.8°", "1.2°"]))
             + cite(xy, y1 + 5.0, "H. Yoo et al.", "Nat. Mater.", "18", "448 (2019)", "middle")
             + keybox(80, 69.2, [("relaxation", "b"), (": AB/BA domains separated by domain walls (partial dislocations)",
                                                        "")])[0])
        g += layer("experiment and message", c)
    save(f"relax-{n}", g)


# ------------------------------------------------------------------ frame 4: relaxation shapes the bands
def relaxbands(n):
    """why relaxation matters for electrons (CDB, Dec 8: less text; Nam and Koshino's panel marks the gaps itself, so
    no angle range and no erratum line; no 'different environments' line). Nam and Koshino, PRB 96, 075311 (2017),
    panel from the corrected Fig. 3(d) (1.05 deg, gaps ~24-25 meV). Jung et al. (2015), aligned graphene on hBN: the
    gap at the Dirac point is ~1 meV rigid, ~7 meV relaxed, ~20 meV with exchange (Fig. 1b)."""
    cx, cw = columns(2, gutter=8)
    top, ph_h = 11.6, 40.0
    nk, wn, hn = paper("namkoshino2020_bands.png", cx[0], top, height=ph_h)
    g = layer("twisted bilayer graphene",
              text(cx[0], 5.4, [("twisted bilayer graphene", "b")], SZ["body"], anchor="middle")
              + text(cx[0], 9.0, "relaxation isolates the flat bands", SZ["label"], anchor="middle")
              + nk + text(cx[0] + wn / 2 + 1.2, top + 6.0, "relaxed", SZ["small"])
              + text(cx[0] + wn / 2 + 1.2, top + 9.0, "rigid", SZ["small"], color="#d40000")
              + cite(cx[0], top + ph_h + 3.6, "N. N. T. Nam and M. Koshino", "PRB", "96", "075311 (2017)", "middle"))
    if n >= 2:
        jg, wj, hj = paper("jung2015_gap.png", cx[1], top, height=ph_h)
        g += layer("graphene on hBN",
                   text(cx[1], 5.4, [("graphene on hBN", "b")], SZ["body"], anchor="middle")
                   + text(cx[1], 9.0, "relaxation opens the gap at the Dirac point", SZ["label"], anchor="middle")
                   + jg
                   + cite(cx[1], top + ph_h + 3.6, "J. Jung et al.", "Nat. Commun.", "6", "6308 (2015)", "middle"))
        g += layer("message", keybox(80, 65.6, [("structural relaxation", "b"), (" reshapes the moiré bands", "")])[0])
    save(f"relaxbands-{n}", g)


def make_all():
    acknowledgments()                                       # the title slide is CDB's slides/titleslide.svg
    for k in range(len(PARTS) + 1):
        outline(k)
    patterns()                                              # CDB's introduction-1.svg, redrawn in Noto Sans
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

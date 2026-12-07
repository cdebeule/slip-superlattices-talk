"""slides.py (v2): mock slides of "Slip superlattices: bending the rules of moire" (slides/*.svg).

Part 1 (title, acknowledgments, outline and dividers, introduction) and shared helpers; part 2 is in slides2.py.
Grid: content between x = 8 and 152 mm; boxes 0.15 mm; key messages at 3.0 mm in boxes of one height."""
import pathlib

from svgkit import (BOX, C, MARGIN, SZ, W, arrow, boxwidth, circle, columns, document, embed, eq, eqbox, keybox, layer, line,
                    mixed, own, placeholder, rect, text, textwidth)
from svgkit import cite as _cite

ROOT = pathlib.Path(__file__).resolve().parent.parent
SL, FG = ROOT / "slides", ROOT / "figures"
SL.mkdir(parents=True, exist_ok=True)
KEYH = 1.9 * SZ["key"]                       # height of every key-message box


# slides of a part go into a folder of their own (as in CDB's talks): slides/<folder>/<frame>-<k>.svg
FOLDERS = {"introduction": ("moire", "flatbands", "phases", "relax", "relaxbands"),
           "moire-to-bending": ("environments", "ghbn", "fvk", "normal", "pn", "mechanisms", "buckled", "suspended",
                                "question")}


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
    bh = max(KEYH, h + 1.6)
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
    save("titleslide", g, h=90)


# ------------------------------------------------------------------ acknowledgments
def acknowledgments():
    g = ""
    people = ((56, "Lucian Covaci", ["University of Antwerp, Belgium"]),
              (104, "Tse-Ming Chen", ["NCKU and QFort, Taiwan", "patterned hBN substrates and devices"]))
    for x, name, lines in people:
        g += placeholder(x - 9, 5, 18, 21, ["photo"])
        g += text(x, 30.5, [(name, "b")], SZ["body"], anchor="middle")
        for j, line in enumerate(lines):
            g += text(x, 34.0 + 3.0 * j, line, SZ["small"], anchor="middle")
    g += own(80, 44.5, ", L. Covaci, and T.-M. Chen, in preparation", anchor="middle")
    runs = [("Funding", "b"), (": NCKU start-up grant", "")]
    tw = textwidth(runs, SZ["body"])
    x0 = 80 - (15 + 4 + tw) / 2
    g += placeholder(x0, 55, 15, 15, ["NCKU", "logo"])
    g += text(x0 + 19, 63.3, runs, SZ["body"])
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


# ------------------------------------------------------------------ frame 1: moire superlattices
def caption(x, y, head, rows):
    """a bold head and lines below it (black), centered at x; rows: mixed() parts per line"""
    g = text(x, y, [(head, "b")], SZ["body"], anchor="middle")
    for j, r in enumerate(rows):
        g += mixed(x, y + 3.7 + 3.3 * j, r, SZ["label"] if j == 0 else SZ["small"], "middle")[0]
    return g


def moire(n):
    cx, _ = columns(3)                        # 30, 80, 130
    st = "_stackings" if n == 3 else ""
    top = 4.0
    _, fh = figsize("twist_moire", 40)
    yc = top + fh + 5.0
    g = layer("twist", fig(f"twist_moire{st}", cx[0], top, 40)
              + caption(cx[0], yc, "twist", [["identical layers, angle ", ("$", r"\theta")],
                                             ["e.g. twisted bilayer graphene"]]))
    if n >= 2:
        g += layer("mismatch", fig(f"mismatch_moire{st}", cx[1], top, 40)
                   + caption(cx[1], yc, "lattice mismatch", [["lattice constants ", ("$", "a"), " and ", ("$", r"(1+\epsilon)\,a"), ""],
                                                             ["e.g. graphene on hBN, ", ("$", r"\epsilon\approx1.8\%")]]))
        box, bw, bh = keybox((cx[0] + cx[1]) / 2, 64.0,
                             [("$", r"L\simeq a/\sqrt{\epsilon^2+\theta^2}"), "  ≈ 14 nm for ", ("$", r"\theta=1^\circ"),
                              " or graphene on hBN"], SZ["key"])
        g += layer("moire period", box)
    if n >= 3:
        x = cx[2]
        kb, _, _ = keybox(x, top + KEYH / 2, [("locally a twist is a shift", "i")])
        _, ih = figsize("stacking_icons", 40)
        _, eh = figsize("energy_bar", 26)
        bar_top = 64.0 - eh / 2 - 1.0               # the colorbar on the row of the L box
        gap = (bar_top - (yc - 3.0)) / 4            # the rest of the column spread evenly above it (full height)
        icons_top = top + KEYH + 3.0 + gap
        y1 = icons_top + ih + 4.0 + gap
        g += layer("local stacking", kb + fig("stacking_icons", x, icons_top, 40)
                   + text(x, y1, "the moiré is a map of local stackings", SZ["label"], anchor="middle")
                   + eq(r"\bm\phi_0(\bm r)\simeq\theta\,\hat{\bm z}\times\bm r+\epsilon\,\bm r", x, y1 + 5.2 + gap,
                        SZ["body"], "bc")[0])
        g += layer("stacking energy colorbar", fig("energy_bar", x, bar_top, 26))
    save(f"moire-{n}", g)


# ------------------------------------------------------------------ frame: flat moire bands
def flatbands(n):
    """the continuum model of twisted bilayer graphene (Bistritzer and MacDonald 2011): bands at 2 deg and at the
    model's magic angle, and the bandwidth of the two central bands against the twist (results/tbg_flat_bands.svg,
    w = 110 meV, v_F = 1e6 m/s; computed with BMContinuum.jl)"""
    g = layer("bands", fig("tbg_flat_bands", 80, 3.5, 144)
              + cite(80, 56.0, "R. Bistritzer and A. H. MacDonald", "PNAS", "108", "12233 (2011)", "middle")
              + mixed(80, 59.6, ["continuum model of twisted bilayer graphene, ", ("$", r"w=110"), " meV, ",
                                 ("$", r"v_F=10^6"), " m/s"], SZ["small"], "middle")[0])
    if n >= 2:
        g += layer("message", keybox(80, 66.5, [("flat bands: kinetic energy is quenched, ", ""),
                                            ("Coulomb interaction dominates", "b")])[0]
                   + mixed(80, 73.2, ["in this rigid model the dispersive bands still touch the flat bands at Γ"], SZ["small"],
                           "middle")[0])
    save(f"flatbands-{n}", g)


# ------------------------------------------------------------------ frame 2: quantum phases in moire materials
COLS = [
    ("twisted bilayer graphene", "correlated insulators and superconductivity",
     ["panel from Cao et al. (2018):", "insulating and superconducting states", "in the magic-angle flat bands"],
     [("Y. Cao et al.", "Nature", "556", "80 (2018)"), ("Y. Cao et al.", "Nature", "556", "43 (2018)")]),
    ("TMD heterobilayers", "Hubbard physics, Mott and Wigner crystal states",
     ["panel from Tang et al. or Regan et al. (2020):", "insulating states at integer and", "fractional fillings of WSe₂/WS₂"],
     [("Y. Tang et al.", "Nature", "579", "353 (2020)"), ("E. C. Regan et al.", "Nature", "579", "359 (2020)")]),
    ("topology", "quantum and fractional anomalous Hall effects",
     ["panel: quantized Hall resistance", "(TBG on hBN, twisted MoTe₂,", "rhombohedral graphene on hBN)"],
     [("M. Serlin et al.", "Science", "367", "900 (2020)"), ("J. Cai et al.", "Nature", "622", "63 (2023)"),
      ("H. Park et al.", "Nature", "622", "74 (2023)"), ("Z. Lu et al.", "Nature", "626", "759 (2024)")]),
]


def phases(n):
    top = [("flat moiré bands: strong ", ""), ("correlations", "b"), (", ", ""), ("topology", "b"), (", and ", ""),
           ("quantum geometry", "b")]
    bot = [("the local stacking sets the moiré potential, so ", ""), ("it depends on the structure", "b")]
    bw = max(boxwidth(top), boxwidth(bot))
    g = layer("message", keybox(80, 4.0 + KEYH / 2, top, width=bw)[0])
    cx, cw = columns(3)
    for i, (head, sub, ph, refs) in enumerate(COLS[:n]):
        x, left = cx[i], cx[i] - cw / 2
        c = (text(x, 16.0, [(head, "b")], SZ["body"], anchor="middle")
             + text(x, 19.6, sub, SZ["small"], anchor="middle")
             + placeholder(left, 22.0, cw, 25.0, ph))
        for j, (au, jo, vo, rest) in enumerate(refs):
            c += cite(x, 50.5 + 2.6 * j, au, jo, vo, rest, anchor="middle")
        g += layer(head, c)
    if n == 3:
        g += layer("structure matters", keybox(80, 69.0, bot, width=bw)[0])
    save(f"phases-{n}", g)


# ------------------------------------------------------------------ frame 3: lattice relaxation
def relax(n):
    L0, L1, R0, R1 = MARGIN, 78.0, 82.0, W - MARGIN          # left and right columns
    top = 4.0
    ideas = rect(L0, top, L1 - L0, 18.5) + text(L0 + 3.0, top + 5.4, [("key ideas", "b"), (":", "")], SZ["body"])
    for j, s in enumerate(("1. the moiré modulates the layer stacking", "2. some stackings are energetically favorable",
                           "3. stacking deformations cost elastic energy")):
        ideas += text(L0 + 17.0, top + 5.4 + 4.6 * j, s, SZ["body"])
    xm, yb = (L0 + L1) / 2, 31.0
    e, bounds, ew = terms([r"\bm\delta(\bm r)=", r"\bm\phi_0(\bm r)", r"+", r"\bm u_2(\bm r)-\bm u_1(\bm r)"], xm, yb)
    box = rect(xm - ew / 2 - 2.2, yb - 0.70 * KEYH, ew + 4.4, KEYH) + e
    lab = (text((bounds[1][0] + bounds[1][1]) / 2, yb + 4.6, "rigid moiré", SZ["small"], anchor="middle")
           + text((bounds[3][0] + bounds[3][1]) / 2, yb + 4.6, "relaxation", SZ["small"], anchor="middle"))
    g = layer("key ideas", ideas + box + lab)
    xr = (R0 + R1) / 2
    g += layer("stacking energy", text(xr, top + 2.4, [("bilayer graphene", "b")], SZ["label"], anchor="middle")
               + fig("stacking_energy", xr, top + 4.0, 60))
    ph_top, ph_h = 43.0, 18.0
    if n >= 2:
        wph = (L1 - L0 - 4.0) / 2
        c = (placeholder(L0, ph_top, wph, ph_h, ["panel: dark-field TEM,", "AB/BA domains and", "domain walls in",
                                                  "bilayer graphene"])
             + cite(L0 + wph / 2, ph_top + ph_h + 3.0, "J. S. Alden et al.", "PNAS", "110", "11256 (2013)", "middle")
             + placeholder(L0 + wph + 4.0, ph_top, wph, ph_h, ["panel: TEM, twisted", "bilayer graphene",
                                                                "reconstructed into", "AB/BA domains"])
             + cite(L0 + 1.5 * wph + 4.0, ph_top + ph_h + 3.0, "H. Yoo et al.", "Nat. Mater.", "18", "448 (2019)", "middle"))
        g += layer("experiment", c)
    if n >= 3:
        c = (placeholder(R0, ph_top, R1 - R0, ph_h, ["reuse: rigid vs relaxed stacking maps",
                                                      "(soft-side talk, 'triangular soliton network')"])
             + keybox(80, 71.6, [("relaxation: ", "b"), ("AB/BA domains separated by domain walls (partial dislocations)", "")])[0])
        g += layer("rigid vs relaxed", c)
    save(f"relax-{n}", g)


# ------------------------------------------------------------------ frame 4: relaxation shapes the bands
def relaxbands(n):
    """why relaxation matters for electrons. Nam and Koshino (2017), in-plane relaxation of TBG: a gap of up to
    ~20 meV opens between the lowest subband and the first excited one, on the electron and hole sides, for
    roughly 1 deg < theta < 1.5 deg (Fig. 9: relaxed vs non-relaxed bands). Jung et al. (2015), aligned graphene on
    hBN: the gap at the Dirac point is ~1 meV with rigid lattices, ~7 meV with relaxation, ~20 meV with exchange
    (Fig. 1b)."""
    cx, cw = columns(2, gutter=8)
    top, ph_h = 13.0, 33.0
    g = layer("twisted bilayer graphene",
              text(cx[0], 6.5, [("twisted bilayer graphene", "b")], SZ["body"], anchor="middle")
              + text(cx[0], 10.2, "relaxation isolates the flat bands", SZ["label"], anchor="middle")
              + placeholder(cx[0] - cw / 2, top, cw, ph_h, ["panel: rigid (dashed) and relaxed (solid) bands",
                                                           "near the magic angle (Fig. 9)"])
              + mixed(cx[0], top + ph_h + 5.0, ["gaps up to ~20 meV between the lowest subbands"], SZ["label"], "middle")[0]
              + mixed(cx[0], top + ph_h + 8.6, ["and the next ones, for ", ("$", r"1^\circ\lesssim\theta\lesssim1.5^\circ")],
                      SZ["label"], "middle")[0]
              + cite(cx[0], top + ph_h + 13.0, "N. N. T. Nam and M. Koshino", "PRB", "96", "075311 (2017)", "middle"))
    if n >= 2:
        g += layer("graphene on hBN",
                   text(cx[1], 6.5, [("graphene on hBN", "b")], SZ["body"], anchor="middle")
                   + text(cx[1], 10.2, "relaxation opens the gap at the Dirac point", SZ["label"], anchor="middle")
                   + placeholder(cx[1] - cw / 2, top, cw, ph_h, ["panel: the gap against the lattice mismatch,",
                                                                "rigid and relaxed (Fig. 1b)"])
                   + mixed(cx[1], top + ph_h + 5.0, ["aligned: ~1 meV rigid, ~7 meV relaxed,"], SZ["label"], "middle")[0]
                   + mixed(cx[1], top + ph_h + 8.6, ["~20 meV with exchange"], SZ["label"], "middle")[0]
                   + cite(cx[1], top + ph_h + 13.0, "J. Jung et al.", "Nat. Commun.", "6", "6308 (2015)", "middle"))
        g += layer("message", keybox(80, 70.0, [("the bands follow the relaxed stacking: ", ""), ("we need the structure", "b")])[0])
    save(f"relaxbands-{n}", g)


def make_all():
    titleslide()
    titleslide_3d()
    acknowledgments()
    for k in range(len(PARTS) + 1):
        outline(k)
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

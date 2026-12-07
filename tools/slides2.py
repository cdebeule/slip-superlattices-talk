"""slides2.py: mock slides of part 2, "moire gives bending: a membrane Peierls-Nabarro theory".

Content from the project derivations (buckling_mechanisms_reference.tex, interlayer_curved_substrate.tex,
bilayer_elastic_energy.tex). Parameters there: graphene lambda = 3.43, mu = 9.01 eV/A^2, kappa = 1.46 eV;
hBN lambda = 3.66, mu = 6.89 eV/A^2, kappa = 1.29 eV; d0 = h0 = 3.4 A; G/hBN at theta = 0: flat relaxation
-0.78 meV/cell, buckled -3.13 meV/cell (full model, fixed box), 5.3 A peak to peak; TBG theta_c = 2.7-2.9 deg."""
import math

import numpy as np

from slides import FG, KEYH, cite, fig, figsize, save, terms
from svgkit import (BOX, C, DATA, MARGIN, SZ, TMP, W, arrow, circle, columns, energy_color, eq, keybox, layer, line,
                    mixed, placeholder, polyline, rect, text, textwidth)

S3 = math.sqrt(3)
HINGE = r"\bm\delta=\bm\phi_0+\bm u_2-\bm u_1+\textcolor{slip}{h_0\nabla\hb}"


def heads(x, y, head, sub=None):
    g = text(x, y, [(head, "b")], SZ["body"], anchor="middle")
    if sub:
        g += mixed(x, y + 3.7, sub if isinstance(sub, list) else [sub], SZ["label"], "middle")[0]
    return g


def boxed(cx, cy, expr, size=SZ["key"], padx=2.4):
    """an equation in a box of the key-message height (taller if the equation needs it)"""
    e, w, h, asc = eq(expr, cx, cy, size, "c")
    bh = max(KEYH, h + 1.6)
    return rect(cx - w / 2 - padx, cy - bh / 2, w + 2 * padx, bh) + e


# ------------------------------------------------------------------ frame: one moiré, three environments
def bilayer(x0, x1, y, amp=0.0, periods=0, gap=0.9, flat=0.0):
    """the bilayer as two lines, top black and bottom gray, flat or rippled (amp, periods) between flat ends"""
    xs = [x0 + (x1 - x0) * i / 240 for i in range(241)]
    a, b = x0 + flat, x1 - flat
    f = lambda x: amp * math.sin(2 * math.pi * periods * (x - a) / (b - a)) if periods and a <= x <= b else 0.0
    return (polyline([(x, y + f(x) + gap / 2) for x in xs], color=C["bottom"], sw=0.35)
            + polyline([(x, y + f(x) - gap / 2) for x in xs], color=C["top"], sw=0.35))


def slab(x, y, w, h, label=None):
    g = rect(x, y, w, h, stroke="none", fill=C["substrate"])
    if label:
        g += text(x + w / 2, y + h / 2 + 0.36 * SZ["small"], label, SZ["small"], anchor="middle")
    return g


ENVIRONMENTS = [("encapsulated", ["out-of-plane motion suppressed", "relaxes in plane only"]),
                ("free-standing", ["free to bend", "buckles: heterobilayers and homobilayers"]),
                ("on a thick substrate", ["held flat by the substrate", "almost no buckling"])]


def environments(n):
    """the same moiré in three environments: hBN on both sides, suspended, on thick hBN (CDB, Dec 7)"""
    cx, _ = columns(3)
    w, yb = 38.0, 25.0                              # schematic width; the bilayer's center line
    g = ""
    for i, (head, lines) in enumerate(ENVIRONMENTS):
        x, x0, x1 = cx[i], cx[i] - w / 2, cx[i] + w / 2
        s = text(x, 8.0, [(head, "b")], SZ["body"], anchor="middle")
        if i == 0:
            s += slab(x0, yb - 9.5, w, 8.0, "hBN") + bilayer(x0, x1, yb) + slab(x0, yb + 1.5, w, 8.0, "hBN")
        elif i == 1:
            s += slab(x0, yb + 0.55, 5.0, 8.5) + slab(x1 - 5.0, yb + 0.55, 5.0, 8.5)
            s += bilayer(x0, x1, yb, amp=1.3, periods=3, flat=5.0)
        else:
            s += bilayer(x0, x1, yb) + slab(x0, yb + 1.5, w, 11.0, "hBN")
        for j, line_ in enumerate(lines):
            s += text(x, 44.0 + 3.6 * j, line_, SZ["label"], anchor="middle")
        g += layer(head, s)
    if n >= 2:
        g += layer("message", keybox(80, 66.0, [("same materials, ", ""), ("different moirés", "b"),
                                                (": can the bilayer bend?", "")])[0])
    save(f"environments-{n}", g)


# ------------------------------------------------------------------ frame 4: graphene on hBN
def ghbn(n):
    """Woods et al. (2014): graphene on thick hBN; commensurate domains in the Young's-modulus map of a 14 nm
    moire (Fig. 2D), walls ~2 nm wide; no moire in the AFM topography (precision ~50 pm).
    Argentero et al. (2017): suspended monolayer graphene on monolayer hBN (aligned to ~1 deg); STEM data match a
    relaxed model that ripples with the moire period (Figs. 5 and 6b)."""
    cx, cw = columns(2, gutter=8)
    top, ph_h = 13.0, 36.0
    g = layer("on a substrate",
              heads(cx[0], 6.5, "on thick hBN", "graphene stretches to match the hBN: commensurate domains")
              + placeholder(cx[0] - cw / 2, top, cw, ph_h, ["panel: Young's-modulus map of a 14 nm moiré (Fig. 2D):",
                                                           "commensurate domains separated by ~2 nm walls"])
              + cite(cx[0], top + ph_h + 3.0, "C. R. Woods et al.", "Nat. Phys.", "10", "451 (2014)", "middle")
              + mixed(cx[0], top + ph_h + 9.0, ["no moiré in the topography (< 50 pm): flat, in-plane relaxation"],
                      SZ["label"], "middle")[0])
    if n >= 2:
        g += layer("suspended",
                   heads(cx[1], 6.5, "suspended", "monolayer graphene on monolayer hBN")
                   + placeholder(cx[1] - cw / 2, top, cw, ph_h, ["panel: the relaxed model that matches the STEM data,",
                                                                "rippled with the moiré period (Fig. 6b)"])
                   + cite(cx[1], top + ph_h + 3.0, "G. Argentero et al.", "Nano Lett.", "17", "1409 (2017)", "middle")
                   + mixed(cx[1], top + ph_h + 9.0, ["the bilayer bends with the moiré period"], SZ["label"], "middle")[0])
        g += layer("question", keybox(80, 70.0, [("why does the moiré ", ""), ("bend", "b"), (" the bilayer?", "")])[0])
    save(f"ghbn-{n}", g)


# ------------------------------------------------------------------ frame 5: elastic energy of a membrane
def icon_inplane(x, y, w=34.0):
    """reference atoms (gray) and displaced atoms (black) of a stretched row, with the displacement u"""
    g, n = "", 7
    for i in range(n):
        x0 = x - w / 2 + w * i / (n - 1)
        x1 = x + (x0 - x) * 1.16
        g += circle(x0, y, 0.7, C["bottom"]) + circle(x1, y + 5.5, 0.7, C["top"])
        if i in (0, n - 1):
            g += arrow(x0, y + 1.5, x1, y + 4.2, color=C["slip"], sw=0.25, head=0.8)
    g += line(x - w / 2 - 3, y, x + w / 2 + 3, y, color=C["bottom"], sw=0.35)
    g += line(x - w / 2 * 1.16 - 1, y + 5.5, x + w / 2 * 1.16 + 1, y + 5.5, color=C["top"], sw=0.35)
    g += eq(r"\bm u", x + w / 2 * 1.16 + 2.4, y + 3.0, SZ["label"], "w", color=C["slip"])[0]
    return g


def icon_bend(x, y, w=40.0, A=3.2):
    xs = np.linspace(-w / 2, w / 2, 120)
    g = line(x - w / 2, y + A, x + w / 2, y + A, color=C["bottom"], sw=0.25, dash="0.8,0.6")
    g += polyline([(x + t, y + A - A * math.cos(2 * math.pi * t / w)) for t in xs], sw=0.45)
    g += arrow(x, y + A, x, y + A - 2 * A + 0.3, color=C["slip"], sw=0.25, head=0.8)
    g += eq("h", x + 1.0, y + 0.8, SZ["label"], "w", color=C["slip"])[0]
    return g


def icon_tilt(x, y, w=30.0, t=0.5):
    """a tilted segment and its projection, which is shorter by about w h'^2/2"""
    x0, y0 = x - w / 2, y + 6.5
    x1, y1 = x0 + w * math.cos(t), y0 - w * math.sin(t)
    g = line(x0, y0, x1, y1, sw=0.45)
    g += line(x0, y0 + 1.6, x1, y0 + 1.6, color=C["slip"], sw=0.3)
    g += line(x0, y0 + 1.0, x0, y0 + 2.2, color=C["slip"], sw=0.3) + line(x1, y0 + 1.0, x1, y0 + 2.2, color=C["slip"], sw=0.3)
    g += line(x1, y1, x1, y0 + 1.0, sw=0.2, dash="0.5,0.5")
    g += circle(x0, y0, 0.6, "#000000") + circle(x1, y1, 0.6, "#000000")
    return g


def fvk(n):
    cx, cw = columns(3)
    yh, yi, ye1, ye2, yc = 6.5, 12.0, 32.0, 40.0, 46.0
    cols = [
        ("in-plane", icon_inplane(cx[0], yi + 2.0),
         r"e_{ij}=\tfrac12(\partial_iu_j+\partial_ju_i)",
         r"E_\parallel=\tfrac12\!\int\!\big[\lambda e_{ii}^2+2\mu\, e_{ij}e_{ij}\big]",
         [["stretching: ", ("$", r"\lambda+2\mu\approx21"), " eV/Å²"]]),
        ("out-of-plane", icon_bend(cx[1], yi + 3.0),
         r"h(\bm r)",
         r"E_h=\tfrac\kappa2\!\int\!(\nabla^2h)^2+\tfrac{\lambda+2\mu}8\!\int\!|\nabla h|^4",
         [["bending: ", ("$", r"\kappa\approx1.5"), " eV, easy"], ["and stretching by the tilt"]]),
        ("coupling", icon_tilt(cx[2], yi + 3.5),
         r"u_{ij}=e_{ij}+\tfrac12\partial_ih\,\partial_jh",
         r"E_c=\tfrac12\!\int\!\sigma_{ij}\,\partial_ih\,\partial_jh",
         [["a tilt shortens the projection:"], ["compression ", ("$", r"(\sigma<0)"), " favors buckling"]]),
    ]
    g = ""
    for i, (head, icon, e1, e2, cm) in enumerate(cols[:n]):
        x = cx[i]
        c = text(x, yh, [(head, "b")], SZ["body"], anchor="middle") + icon
        c += eq(e1, x, ye1, SZ["body"], "bc")[0] + eq(e2, x, ye2, SZ["body"], "bc")[0]
        for j, r in enumerate(cm):
            c += mixed(x, yc + 3.2 * j, r, SZ["label"], "middle")[0]
        g += layer(head, c)
    if n >= 3:
        yb = 59.0
        e, bounds, ew = terms([r"E_l=\tfrac12\!\int\!\big[\lambda u_{ii}^2+2\mu\,u_{ij}u_{ij}+\kappa(\nabla^2h_l)^2\big]=",
                               r"E_\parallel", r"+", r"E_c", r"+", r"E_h"], 80, yb)
        box = rect(80 - ew / 2 - 2.4, yb - 0.70 * 6.4, ew + 4.8, 6.4) + e
        bil = mixed(80, 67.3, [("bilayer: ", "b"), ("$", r"E_{\rm el}=\sum_lE_l[\bm u_l,h_l]"),
                               ", each layer with its own fields"], SZ["body"], "middle")[0]
        refs = (cite(80 - 2.0, 72.6, "H. Şahin et al.", "PRB", "80", "155453 (2009)", "end")
                + cite(80 + 2.0, 72.6, "K. N. Kudin et al.", "PRB", "64", "235406 (2001)"))
        g += layer("energy per layer", box + bil + refs)
    save(f"fvk-{n}", g)


# ------------------------------------------------------------------ frame 6: the stacking is measured along the normal
def normal(n):
    cx, cw = columns(2, gutter=8)
    g = layer("statement", mixed(80, 5.8, ["the interlayer energy depends on which atoms ", ("face each other", "b"),
                                           " along the normal"], SZ["body"], "middle")[0])
    top = 13.0
    fw = 58.0
    _, fh_flat = figsize("tilt_flat", fw)
    _, fh_bent = figsize("tilt_bent", fw)
    ybot = top + 3.0 + fh_bent
    left = (text(cx[0], top, [("flat", "b")], SZ["body"], anchor="middle")
            + fig("tilt_flat", cx[0], top + 3.0 + (fh_bent - fh_flat) / 2, fw)
            + mixed(cx[0], ybot + 4.0, ["facing atoms: ", ("$", r"\bm\delta=\bm\phi_0+\bm u_2-\bm u_1")], SZ["body"], "middle")[0])
    g += layer("flat", left)
    if n >= 2:
        right = (text(cx[1], top, [("bent", "b")], SZ["body"], anchor="middle")
                 + fig("tilt_bent", cx[1], top + 3.0, fw)
                 + mixed(cx[1], ybot + 4.0, ["facing atoms are offset by ", ("$", r"h_0\sin\theta\simeq h_0|\nabla\hb|")],
                         SZ["body"], "middle")[0])
        g += layer("bent", right)
        g += layer("hinge", boxed(80, ybot + 11.5, HINGE))
    if n >= 3:
        y = ybot + 18.5
        chk = (mixed(80, y, [("check: ", "b"), "a rigid tilt keeps the stacking, since in projection ",
                             ("$", r"\bm u_2-\bm u_1=-h_0\nabla\hb")], SZ["label"], "middle")[0]
               + mixed(80, y + 4.0, [("meaning: ", "b"), "a bend by an angle ", ("$", r"\Delta\theta"),
                                     " makes the outer layer longer by ", ("$", r"h_0\Delta\theta"),
                                     ": the layers stretch, or the stacking shifts"], SZ["label"], "middle")[0])
        g += layer("checks", chk)
    save(f"normal-{n}", g)


# ------------------------------------------------------------------ frame 7: adding the moire potential
def domain_wall(x0, y0, w=64.0, h=16.0):
    """1D Peierls-Nabarro: the stacking goes from AB to BA across a wall of width ~ ell; the strip below is
    colored by the stacking energy along the path (the gamma_cut of bilayer graphene)"""
    import csv
    rows = list(csv.DictReader(open(DATA / "gamma_cut.csv")))
    s = np.array([float(r["s_A"]) for r in rows])
    gm = np.array([float(r["gamma_meV_per_cell"]) for r in rows])
    a0 = 2.46 / S3
    ell = 0.14 * w
    xs = np.linspace(-w / 2, w / 2, 200)
    sx = a0 + a0 * (2 / math.pi) * np.arctan(np.exp(xs / ell * 1.6))
    Y = lambda v: y0 + h - (v - a0) / a0 * (h - 3.0) - 1.5
    g = line(x0 - w / 2, Y(a0), x0 + w / 2, Y(a0), color=C["bottom"], sw=0.2, dash="0.8,0.6")
    g += line(x0 - w / 2, Y(2 * a0), x0 + w / 2, Y(2 * a0), color=C["bottom"], sw=0.2, dash="0.8,0.6")
    g += polyline([(x0 + x, Y(v)) for x, v in zip(xs, sx)], sw=0.45)
    g += text(x0 + w / 2 + 1.5, Y(a0) + 0.7, "AB", SZ["label"]) + text(x0 + w / 2 + 1.5, Y(2 * a0) + 0.7, "BA", SZ["label"])
    ys = y0 + h + 1.5
    n = 80
    for i in range(n):
        xa = -w / 2 + w * i / n
        e = float(np.interp(np.interp(xa + w / (2 * n), xs, sx), s, gm))
        g += f'<rect x="{x0 + xa:.3f}" y="{ys:.3f}" width="{w / n + 0.04:.3f}" height="3.2" fill="{energy_color(e / 17.62)}"/>'
    g += rect(x0 - w / 2, ys, w, 3.2)
    g += text(x0 - w / 4, ys + 2.4, [("AB", "b")], SZ["small"], anchor="middle")
    g += text(x0 + w / 4, ys + 2.4, [("BA", "b")], SZ["small"], anchor="middle")
    g += arrow(x0 - ell, ys + 5.6, x0 + ell, ys + 5.6, sw=0.25, head=0.9, both=True)
    g += eq(r"\sim\ell", x0 + ell + 1.2, ys + 5.6, SZ["label"], "w")[0]
    g += text(x0 - w / 2 - 1.5, Y(1.5 * a0) + 0.7, "stacking", SZ["small"], anchor="end")
    return g


def pn(n):
    e, bounds, ew = terms([r"E=", r"\sum_lE_{\rm el}[\bm u_l,h_l]", r"+", r"\int\!d^2\bm r\;V(\bm\delta)"], 80, 8.6)
    lab = (text(bounds[1][1] - 1.0, 14.0, "elastic: smooth fields", SZ["small"], anchor="end")
           + text(bounds[3][0] + 1.0, 14.0, "stacking: AB or BA everywhere", SZ["small"]))
    g = layer("energy", e + lab)
    cx, cw = columns(2, gutter=8)
    left = (text(cx[0], 21.0, [("stacking energy", "b"), (" (bilayer graphene)", "")], SZ["label"], anchor="middle")
            + fig("stacking_energy", cx[0], 22.5, 56)
            + mixed(cx[0], 54.5, ["periodic in ", ("$", r"\bm\delta"), ": one lattice constant"], SZ["label"], "middle")[0])
    _, mh = figsize("twist_moire_stackings", 33)
    right = (text(cx[1], 21.0, [("the rigid moiré", "b"), (" visits every stacking", "")], SZ["label"], anchor="middle")
             + fig("twist_moire_stackings", cx[1] - 8.0, 23.0, 33)
             + fig("energy_bar", cx[1] + 21.0, 30.0, 18)
             + mixed(cx[1], 54.5, [("$", r"V(\bm\phi_0(\bm r))"), " with ", ("$", r"\bm\phi_0=\theta\,\hat{\bm z}\times\bm r+\epsilon\,\bm r")],
                     SZ["label"], "middle")[0])
    g += layer("stacking energy", left + right)
    if n >= 2:
        g += layer("Peierls-Nabarro", keybox(80, 63.0, [("Peierls–Nabarro: ", "b"), ("domains, and walls of width ", ""),
                                                        ("$", r"\ell=\sqrt{(\lambda+2\mu)/2V''}\approx4"), " nm",
                                                        (" (bilayer graphene)", "")])[0]
                   + mixed(80, 70.6, ["moiré period ", ("$", r"L\gg\ell"), ": domains (twisted bilayer graphene below ~1°);   ",
                                      ("$", r"L\lesssim\ell"), ": nearly rigid"], SZ["label"], "middle")[0])
    save(f"pn-{n}", g)


# ------------------------------------------------------------------ frame 8: two ways to fix the stacking
def icon_shear(x, y, w=44.0):
    """two flat layers whose atoms move in opposite directions: an in-plane change of the stacking"""
    g = line(x - w / 2, y, x + w / 2, y, color=C["top"], sw=0.5) + line(x - w / 2, y + 7, x + w / 2, y + 7, color=C["bottom"], sw=0.5)
    for i in range(9):
        xa = x - w / 2 + w * i / 8
        dx = 1.4 * math.sin(2 * math.pi * i / 8)
        g += circle(xa + dx, y, 0.6, C["top"]) + circle(xa - dx, y + 7, 0.6, C["bottom"])
        if abs(dx) > 0.5:
            g += arrow(xa, y - 1.6, xa + 2.2 * dx, y - 1.6, color=C["slip"], sw=0.25, head=0.7)
            g += arrow(xa, y + 8.6, xa - 2.2 * dx, y + 8.6, color=C["slip"], sw=0.25, head=0.7)
    return g


def mechanisms(n):
    g = layer("linear response", mixed(80, 5.8, ["near the rigid stacking: ", ("$", r"\bm\delta=\bm\phi_0+\bm\Delta"),
                                                 ",  ", ("$", r"\int V(\bm\delta)\simeq\int V(\bm\phi_0)+\int\bm f\cdot\bm\Delta"),
                                                 ",  with the moiré force ", ("$", r"\bm f=\partial V/\partial\bm\delta")],
                                       SZ["body"], "middle")[0])
    cx, cw = columns(2, gutter=8)
    yh, yfig, yd, yc, yk = 13.0, 17.0, 37.2, 45.0, 50.6
    left = (text(cx[0], yh, [("in-plane", "b"), (": the layers slide", "")], SZ["body"], anchor="middle")
            + icon_shear(cx[0], yfig + 6.0)
            + eq(r"\bm\Delta=\bm u_2-\bm u_1", cx[0], yd, SZ["body"], "bc")[0]
            + eq(r"E=\frac12\sum_{\bm g}\frac{g^2}{K_\parallel}|\bm\Delta_{\bm g}|^2", cx[0], yc, SZ["key"], "bc")[0]
            + eq(r"K_\parallel=\sum_l\frac1{\lambda_l+2\mu_l}", cx[0], yk + 2.0, SZ["label"], "bc")[0])
    g += layer("in-plane", left)
    if n >= 2:
        _, bh = figsize("tilt_bent", 40)
        right = (text(cx[1], yh, [("bending", "b"), (": the bilayer tilts", "")], SZ["body"], anchor="middle")
                 + fig("tilt_bent", cx[1], yfig + 0.3, 30)
                 + eq(r"\bm\Delta=h_0\nabla\hb", cx[1], yd, SZ["body"], "bc", color=None)[0]
                 + eq(r"E=\frac12\sum_{\bm g}\frac{\kappa_b\,g^2}{h_0^2}|\bm\Delta_{\bm g}|^2", cx[1], yc, SZ["key"], "bc")[0]
                 + eq(r"\kappa_b=\kappa_1+\kappa_2", cx[1], yk + 2.0, SZ["label"], "bc")[0])
        g += layer("bending", right)
    if n >= 3:
        g += layer("ratio", mixed(80, 56.4, ["for a longitudinal shift ", ("$", r"\bm\Delta_{\bm g}\parallel\bm g"),
                                             " (bending makes no other)"], SZ["label"], "middle")[0]
                   + keybox(80, 62.3, [("bending is cheaper by ", ""), ("$", r"h_0^2/\kappa_bK_\parallel"),
                                              (" ≈ 40", "b"), (" (G/hBN), for every twist angle", "")])[0]
                   + mixed(80, 70.4, ["a monolayer is thin: ", ("$", r"\ell_b=\sqrt{\kappa_bK_\parallel}\approx0.5"), " Å against ", ("$", r"h_0=3.4"), " Å"], SZ["label"], "middle")[0])
    save(f"mechanisms-{n}", g)


# ------------------------------------------------------------------ frame 9: buckled graphene on hBN
def bars(x0, y0, w, h, items, vmax, unit):
    """a small horizontal bar chart: items = [(label, value, color)], values negative (energy gains)"""
    g, bh = "", h / (2 * len(items))
    for i, (lab, v, col) in enumerate(items):
        y = y0 + (2 * i + 0.5) * bh
        L = w * abs(v) / vmax
        g += rect(x0, y, L, bh, stroke="none", fill=col)
        g += text(x0 - 1.5, y + bh / 2 + 0.75, lab, SZ["label"], anchor="end")
        g += text(x0 + L + 1.2, y + bh / 2 + 0.75, f"{v:+.2f}".replace("-", "−") + " " + unit, SZ["label"])
    g += line(x0, y0, x0, y0 + h, sw=0.25)
    return g


def buckled(n):
    cx, cw = columns(2, gutter=8)
    left = (heads(cx[0], 6.5, "full model", ["suspended graphene on hBN"])
            + placeholder(cx[0] - cw / 2, 13.0, cw, 38.0, ["reuse: height maps from the NCKU poster",
                                                           "(nearly flat, bending (C₃), nematic)",
                                                           "and the buckling amplitude against θ"])
            + mixed(cx[0], 56.0, [("$", r"\theta=0"), ": ≈ 5 Å peak to peak, bent toward the graphene at AA"], SZ["label"],
                    "middle")[0])
    g = layer("maps", left)
    right = (heads(cx[1], 6.5, "energy gain", ["graphene on hBN, θ = 0 (meV/cell)"])
             + bars(cx[1] - 14.0, 15.0, 38.0, 14.0, [("flat", -0.78, "#bdbdbd"), ("buckled", -3.13, C["slip"])], 3.13, "")
             + mixed(cx[1], 36.0, ["linear response: bending gains 40× more"], SZ["label"], "middle")[0]
             + mixed(cx[1], 40.0, ["the tilt stretches the layers ", ("$", r"(\propto|\nabla h|^4)"), ": 4× in the end"],
                     SZ["label"], "middle")[0])
    g += layer("energy", right)
    if n >= 2:
        y = 47.0
        c = (mixed(cx[1], y + 4.0, [("only longitudinal shifts: ", "b"), ("$", r"h_0\nabla\hb"), " is a gradient"],
                   SZ["label"], "middle")[0]
             + mixed(cx[1], y + 8.5, ["mismatch: corrugated at every angle"], SZ["label"], "middle")[0]
             + mixed(cx[1], y + 12.5, ["twist: buckles only below ", ("$", r"\theta_c\approx2.8^\circ"), " (TBG)"], SZ["label"], "middle")[0])
        g += layer("longitudinal", c)
    save(f"buckled-{n}", g)


# ------------------------------------------------------------------ frame: free-standing moirés (after "buckled")
def suspended(n):
    """free-standing graphene on hBN (the poster's diagram, recomputed) and twisted bilayer graphene: the lowest state
    against the twist for the three box conditions, over the moiré cell and the 2×1 and √3×√3 supercells
    (MoireRelaxBuckling, studies/Suspended-TBG; figures/suspended_phases.svg from tools/suspended_figure.py)"""
    g = layer("phases", fig("suspended_phases", 80, 2.0, 144))
    if n >= 2:
        g += layer("message", keybox(80, 70.0, [("twisted bilayer graphene buckles ", ""), ("in larger cells", "b"),
                                                (" first: up to 3.5°, the moiré cell below 2.8°", "")])[0])
    save(f"suspended-{n}", g)


def question():
    g = text(80, 22.0, "if a moiré can bend a bilayer,", 4.2, anchor="middle")
    g += text(80, 30.0, [("can bending make a moiré?", "b")], 4.2, anchor="middle")
    g += boxed(80, 45.0, HINGE)
    g += mixed(52, 56.5, [("read forward", "b"), ": stacking → curvature"], SZ["body"], "middle")[0]
    g += mixed(108, 56.5, [("read backward", "b"), ": curvature → stacking"], SZ["body"], "middle")[0]
    g += text(52, 61.0, "graphene on hBN buckles (part 2)", SZ["label"], anchor="middle")
    g += text(108, 61.0, "slip superlattices (part 3)", SZ["label"], anchor="middle")
    save("question", g)


def make_all():
    for k in (1, 2):
        environments(k)
        ghbn(k)
    for k in (1, 2, 3):
        fvk(k)
        normal(k)
        mechanisms(k)
    for k in (1, 2):
        pn(k)
        buckled(k)
        suspended(k)
    question()


if __name__ == "__main__":
    make_all()

"""slides2.py: mock slides of part 2, "moire gives bending: a membrane Peierls-Nabarro theory".

Content from the project derivations (buckling_mechanisms_reference.tex, interlayer_curved_substrate.tex,
bilayer_elastic_energy.tex). Parameters there: graphene lambda = 3.43, mu = 9.01 eV/A^2, kappa = 1.46 eV;
hBN lambda = 3.66, mu = 6.89 eV/A^2, kappa = 1.29 eV; d0 = h0 = 3.4 A; G/hBN at theta = 0: flat relaxation
-0.78 meV/cell, buckled -3.13 meV/cell (full model, fixed box), 5.3 A peak to peak; TBG theta_c = 2.7-2.9 deg."""
import math

import numpy as np

from slides import FG, KEYH, cite, fig, figsize, save, terms
from svgkit import (BOX, C, DATA, KEYBOX, MARGIN, SZ, TMP, W, arrow, circle, columns, energy_color, eq, keybox, layer, line,
                    mixed, placeholder, polyline, rect, text, textwidth)

S3 = math.sqrt(3)
HINGE = r"\bm\phi=\bm\phi_0+\bm u_2-\bm u_1+\textcolor{slip}{h_0\nabla\bar h}"


def heads(x, y, head, sub=None):
    g = text(x, y, [(head, "b")], SZ["body"], anchor="middle")
    if sub:
        g += mixed(x, y + 3.7, sub if isinstance(sub, list) else [sub], SZ["label"], "middle")[0]
    return g


def boxed(cx, cy, expr, size=SZ["key"], padx=KEYBOX["padx"]):
    """an equation in a key box of CDB's style (taller if the equation needs it)"""
    e, w, h, asc = eq(expr, cx, cy, size, "c")
    bh = max(KEYH, h + 1.2)
    return rect(cx - w / 2 - padx, cy - bh / 2, w + 2 * padx, bh, sw=KEYBOX["sw"]) + e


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


ENVIRONMENTS = [("encapsulated", ["twisted bilayer graphene in hBN", "out-of-plane motion suppressed",
                                    "relaxes in plane only"]),
                ("free-standing", ["homo- or heterobilayer", "free to bend", "it can buckle"]),
                ("on a thick substrate", ["graphene on thick hBN: the moiré", "forms with the top hBN layer",
                                          "held flat: almost no buckling"])]


def environments(n):
    """the same moiré in three environments (CDB, Dec 7): hBN / twisted bilayer graphene / hBN; a suspended homo- or
    heterobilayer; monolayer graphene on thick hBN, whose moiré forms with the top hBN layer"""
    cx, _ = columns(3)
    w, yb = 42.0, 27.5                              # schematic width; the center line of the moiré interface (Dec 8: larger)
    g = ""
    for i, (head, rows) in enumerate(ENVIRONMENTS):
        x, x0, x1 = cx[i], cx[i] - w / 2, cx[i] + w / 2
        s_ = text(x, 8.0, [(head, "b")], SZ["body"], anchor="middle")
        if i == 0:
            s_ += slab(x0, yb - 11.5, w, 10.0, "hBN") + bilayer(x0, x1, yb) + slab(x0, yb + 1.5, w, 10.0, "hBN")
        elif i == 1:
            s_ += slab(x0, yb + 0.55, 5.5, 10.95) + slab(x1 - 5.5, yb + 0.55, 5.5, 10.95)   # bottoms at yb + 11.5
            s_ += bilayer(x0, x1, yb, amp=1.6, periods=3, flat=5.5)
        else:
            s_ += polyline([(x0, yb - 0.45), (x1, yb - 0.45)], color=C["top"], sw=0.35)       # monolayer graphene
            s_ += slab(x0, yb + 0.2, w, 11.3, "hBN")
        for j, row in enumerate(rows):
            s_ += text(x, 48.0 + 4.0 * j, row, SZ["body"], anchor="middle")
        g += layer(head, s_)
    if n >= 2:
        g += layer("message", keybox(80, 65.0, [("same materials, different moirés: the ", ""), ("environment", "b"),
                                                (" sets the relaxation", "")])[0])
    save(f"environments-{n}", g)


# ------------------------------------------------------------------ frame 4: graphene on hBN
def ghbn(n):
    """Woods et al. (2014): graphene on thick hBN; commensurate domains in the Young's-modulus map of a 14 nm
    moire (Fig. 2d), walls ~2 nm wide; no moire in the AFM topography (precision ~50 pm).
    Argentero et al. (2017): suspended monolayer graphene on monolayer hBN (aligned to ~1 deg); STEM data match a
    relaxed model that ripples with the moire period (Fig. 6a,b: rigid and relaxed models).
    CDB, Dec 8: the two panels in one band of height ph, their citations and statements on common lines"""
    from PIL import Image
    from slides import paper
    cx, cw = columns(2, gutter=8)
    top, ph = 13.2, 36.0
    w0, h0 = Image.open(FG / "papers" / "argentero2017_relaxed.png").size
    wa = min(cw - 4.0, ph * w0 / h0)
    ha = wa * h0 / w0
    wd, ww, hw = paper("woods2014_modulus.jpg", cx[0], top, height=ph)
    g = layer("on a substrate",
              heads(cx[0], 6.4, "on thick hBN", "graphene stretches to match the hBN: commensurate domains")
              + wd + text(cx[0] + ww / 2 + 1.2, top + 3.0, "Young's", SZ["small"])
              + text(cx[0] + ww / 2 + 1.2, top + 5.6, "modulus", SZ["small"])
              + text(cx[0] + ww / 2 + 1.2, top + 8.2, "(14 nm moiré)", SZ["small"])
              + cite(cx[0], top + ph + 3.2, "C. R. Woods et al.", "Nat. Phys.", "10", "451 (2014)", "middle")
              + text(cx[0], top + ph + 8.2, "flat (< 50 pm): in-plane relaxation", SZ["body"], anchor="middle"))
    if n >= 2:
        ag = paper("argentero2017_relaxed.png", cx[1], top + (ph - ha) / 2, width=wa)[0]
        g += layer("suspended",
                   heads(cx[1], 6.4, "suspended", "graphene on monolayer hBN: (a) rigid and (b) relaxed model of STEM data")
                   + ag
                   + cite(cx[1], top + ph + 3.2, "G. Argentero et al.", "Nano Lett.", "17", "1409 (2017)", "middle")
                   + text(cx[1], top + ph + 8.2, "bends with the moiré period", SZ["body"], anchor="middle"))
        g += layer("question", keybox(80, 66.0, [("why does the moiré ", ""), ("bend", "b"), (" the bilayer?", "")])[0])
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


def eqbox_mixed(cx, cy, parts, size=SZ["key"], padx=KEYBOX["padx"], pady=1.0):
    """a key box whose height fits its content (an equation taller than the text): parts as in mixed()"""
    g, w = mixed(cx, cy + 0.36 * size, parts, size, "middle")
    hh = max(KEYBOX["h"] * size, max((eq(p[1], 0, 0, size)[2] for p in parts if isinstance(p, tuple) and p[0] == "$"),
                                     default=0.0) + 2 * pady)
    return rect(cx - w / 2 - padx, cy - hh / 2, w + 2 * padx, hh, sw=KEYBOX["sw"]) + g, w + 2 * padx, hh


def fvk(n):
    """CDB, Dec 8: orders of magnitude (kappa ~ 1 eV, lambda + 2 mu ~ 20 eV/A^2), a box that fits the equation, more
    room, and one reference in the corner: Landau and Lifshitz (the numbers need none)"""
    cx, cw = columns(3)
    yh, yi, ye1, ye2, yc = 5.6, 11.0, 31.6, 39.8, 46.4
    cols = [
        ("in-plane", icon_inplane(cx[0], yi + 2.0),
         r"e_{ij}=\tfrac12(\partial_iu_j+\partial_ju_i)",
         r"E_\parallel=\tfrac12\!\int\!\big[\lambda e_{ii}^2+2\mu\, e_{ij}e_{ij}\big]",
         [["stretching: ", ("$", r"\lambda+2\mu\sim20"), " eV/Å²"]]),
        ("out-of-plane", icon_bend(cx[1], yi + 3.0),
         r"h(\bm r)",
         r"E_h=\tfrac\kappa2\!\int\!(\nabla^2h)^2+\tfrac{\lambda+2\mu}8\!\int\!|\nabla h|^4",
         [["bending: ", ("$", r"\kappa\sim1"), " eV, easy"], ["and stretching by the tilt"]]),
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
            c += mixed(x, yc + 3.4 * j, r, SZ["label"], "middle")[0]
        g += layer(head, c)
    if n >= 3:
        box = eqbox_mixed(80, 58.0, [("Föppl–von Kármán", "b"), (": ", ""),
                                     ("$", r"E=\tfrac12\!\int\!\big[\lambda u_{ii}^2+2\mu\,u_{ij}u_{ij}+\kappa(\nabla^2h)^2\big]"
                                           r"=E_\parallel+E_c+E_h")])[0]
        bil = mixed(80, 67.6, [("bilayer", "b"), ": ", ("$", r"\textstyle E_{\rm el}=\sum_lE_l[\bm u_l,h_l]"),
                               ", each layer with its own fields"], SZ["body"], "middle")[0]
        ref = text(152.0, 71.8, "L. D. Landau and E. M. Lifshitz, Theory of Elasticity (1986)", SZ["cite"], anchor="end",
                   color=C["cite"])
        g += layer("energy per layer", box + bil + ref)
    save(f"fvk-{n}", g)


def icon_rigid_tilt(x, y, w=15.0, t=0.38, gap=2.6, k=5):
    """a flat bilayer tilted as a whole: the facing atoms (joined along the normal) do not change"""
    c, s_ = math.cos(t), math.sin(t)
    nx, ny = -s_, -c                                          # the normal, toward the top layer (screen y down)
    x0, y0 = x - w / 2 * c, y + w / 2 * s_                    # the left end of the bottom layer
    pts = [(x0 + w * c * i / (k - 1), y0 - w * s_ * i / (k - 1)) for i in range(k)]
    top = [(px + gap * nx, py + gap * ny) for px, py in pts]
    g = "".join(line(*b, *a, color="#b4b4b4", sw=0.18) for a, b in zip(top, pts))
    g += polyline(pts, color=C["bottom"], sw=0.4) + polyline(top, color=C["top"], sw=0.4)
    g += "".join(circle(*p_, 0.42, C["bottom"]) for p_ in pts) + "".join(circle(*p_, 0.42, C["top"]) for p_ in top)
    return g


def icon_bend_slip(x, y, R=11.0, gap=2.6, half=0.6, k=5):
    """a bilayer bent around a center below: the atoms keep their spacing in each layer, so the outer (top) layer
    lags behind the normals through the bottom atoms; at the end the offset is h0 times the bend angle"""
    cy = y + R                                                # the center of the arcs
    arc = lambda r, a0, a1: [(x + r * math.sin(a), cy - r * math.cos(a)) for a in np.linspace(a0, a1, 40)]
    step = 2 * half * R / (k - 1)                             # the atom spacing, the same in both layers
    bot = [-half + i * step / R for i in range(k)]
    top = [-half + i * step / (R + gap) for i in range(k)]
    g = "".join(line(x + R * math.sin(a), cy - R * math.cos(a), x + (R + gap) * math.sin(a), cy - (R + gap) * math.cos(a),
                     color="#b4b4b4", sw=0.18) for a in bot)
    g += polyline(arc(R, -half, half), color=C["bottom"], sw=0.4) + polyline(arc(R + gap, -half, half), color=C["top"], sw=0.4)
    g += "".join(circle(x + R * math.sin(a), cy - R * math.cos(a), 0.42, C["bottom"]) for a in bot)
    g += "".join(circle(x + (R + gap) * math.sin(a), cy - (R + gap) * math.cos(a), 0.42, C["top"]) for a in top)
    a0, a1 = top[-1], bot[-1]                                 # the last top atom lags the normal of the last bottom atom
    g += polyline(arc(R + gap + 0.9, a0, a1), color=C["slip"], sw=0.32)
    for a in (a0, a1):
        g += line(x + (R + gap + 0.4) * math.sin(a), cy - (R + gap + 0.4) * math.cos(a),
                  x + (R + gap + 1.4) * math.sin(a), cy - (R + gap + 1.4) * math.cos(a), color=C["slip"], sw=0.32)
    return g


def normal(n):
    """flat: facing atoms give phi = phi0 + u2 - u1. Bent: the atoms that face each other along the normal are offset
    by h0 sin(theta), with tan(theta) = |grad hbar|, which adds h0 grad hbar (the hinge). A rigid tilt gives
    u2 - u1 = -h0 grad hbar in projection, so it keeps the stacking; a bend by dtheta makes the outer layer longer by
    h0 dtheta: it stretches, or the layers slip. The full derivation is a backup slide. CDB, Dec 8: no opening
    sentence (the title says it), the two bottom rows spaced, the icons further from their text."""
    cx, cw = columns(2, gutter=8)
    top, fw = 4.8, 38.0
    _, fh_flat = figsize("tilt_flat", fw)
    _, fh_bent = figsize("tilt_bent", fw)
    ybot = top + 2.4 + fh_bent
    left = (text(cx[0], top, [("flat", "b")], SZ["body"], anchor="middle")
            + fig("tilt_flat", cx[0], top + 2.4 + (fh_bent - fh_flat) / 2, fw)
            + mixed(cx[0], ybot + 3.6, ["facing atoms: ", ("$", r"\bm\phi=\bm\phi_0+\bm u_2-\bm u_1")],
                    SZ["body"], "middle")[0])
    g = layer("flat", left)
    if n >= 2:
        right = (text(cx[1], top, [("bent", "b")], SZ["body"], anchor="middle")
                 + fig("tilt_bent", cx[1], top + 2.4, fw)
                 + mixed(cx[1], ybot + 3.6, ["facing atoms are offset by ", ("$", r"h_0\sin\theta\simeq h_0|\nabla\bar h|")],
                         SZ["body"], "middle")[0]
                 + mixed(cx[1], ybot + 7.6, ["slope of the mid-surface ", ("$", r"\bar h"), ": ",
                                             ("$", r"\tan\theta=|\nabla\bar h|")], SZ["label"], "middle")[0])
        g += layer("bent", right)
        g += layer("hinge", boxed(80, ybot + 13.6, HINGE))
    if n >= 3:
        y1, y2 = ybot + 24.0, ybot + 35.0
        rows = [(y1 - 1.8, [[("a rigid tilt", "b"), (" does not change the stacking", "")]], SZ["body"]),
                (y1 + 2.6, ["in projection the layers shift by ", ("$", r"\bm u_2-\bm u_1=-h_0\nabla\bar h"),
                            ", which cancels the new term"], SZ["label"]),
                (y2 - 1.8, [[("a bend", "b"), (" does: the outer layer is longer by ", "")], ("$", r"h_0\,\Delta\theta")],
                 SZ["body"]),
                (y2 + 2.6, ["it stretches, or the layers slip (red)"], SZ["label"])]
        wmax = max(mixed(0, 0, parts, size)[1] for _, parts, size in rows)
        xt = 80 - (wmax + 22.0) / 2 + 22.0                     # the block of icons and text is centered
        xi = xt - 13.0
        tilt = icon_rigid_tilt(xi, y1 + 0.4) + "".join(mixed(xt, y, parts, size)[0] for y, parts, size in rows[:2])
        bend = icon_bend_slip(xi, y2 + 1.4) + "".join(mixed(xt, y, parts, size)[0] for y, parts, size in rows[2:])
        g += layer("rigid tilt", tilt) + layer("bend", bend)
    save(f"normal-{n}", g)


# ------------------------------------------------------------------ the Peierls-Nabarro model (CDB, Dec 8: new)
def pn_schematic(x0, y0, w=104.0, ell=6.0, s=4.0):
    """two half crystals across a slip plane: the top row is displaced by u(x) = (2a/pi) arctan exp(x/ell) relative to
    the bottom row, in registry far left and far right (one spacing apart) and misfit in a core of width ~ell; the top
    atoms are colored by the misfit energy (the stacking-energy colors), guides join each bottom atom to the top row"""
    from figures import energy_color
    n = int(w / s) + 1
    xs = [x0 - w / 2 + k * s for k in range(n)]
    yt, yb = y0, y0 + 6.0
    g = line(x0 - w / 2 - 2.0, (yt + yb) / 2, x0 + w / 2 + 2.0, (yt + yb) / 2, color=C["bottom"], sw=0.2, dash="0.8,0.6")
    for x in xs:
        u = (2 / math.pi) * math.atan(math.exp((x - x0) / ell))            # units of the spacing s
        xt = x + u * s
        g += line(x, yb, x, yt, color="#d0d0d0", sw=0.18)
        for dy in (-3.0, 0.0):                                             # two rows above the slip plane
            g += circle(xt, yt + dy, 0.75, energy_color(math.sin(math.pi * u) ** 2) if dy == 0 else "#ffffff",
                        stroke=C["top"], sw=0.18)
        for dy in (0.0, 3.0):                                              # two rows below
            g += circle(x, yb + dy, 0.75, "#ffffff", stroke=C["bottom"], sw=0.18)
    g += arrow(x0 - 1.6 * ell, yt - 6.2, x0 + 1.6 * ell, yt - 6.2, sw=0.25, head=0.9, both=True)
    g += eq(r"\sim\ell", x0 + 1.6 * ell + 1.2, yt - 6.2, SZ["label"], "w")[0]
    g += text(x0 - w / 2 - 3.0, (yt + yb) / 2 + 0.7, "slip plane", SZ["small"], anchor="end")
    g += text(x0 - w / 2, yt - 6.2 + 0.7, "registry", SZ["small"]) + text(x0 + w / 2, yt - 6.2 + 0.7, "registry", SZ["small"],
                                                                         anchor="end")
    return g


def peierls(n):
    """the classical Peierls-Nabarro model (CDB, Dec 8: 'I never explain what the Peierls-Nabarro theory is'): a misfit
    between two half crystals; the elastic energy spreads it out, the misfit energy V(u), periodic in the lattice,
    pulls the crystal into registry; the balance is a core (a soliton) of width ell = sqrt(K/V''). In a moiré the misfit
    is the stacking: AB/BA domains and walls (~4 nm in graphene); a membrane can also bend."""
    g = layer("schematic", pn_schematic(80, 15.6))
    e, bounds, ew = terms([r"E[u]=\int\!dx\,\Big[", r"\tfrac K2\,(\partial_xu)^2", r"+", r"V(u)", r"\Big]"], 80, 33.0,
                          SZ["key"])
    xm = (bounds[2][0] + bounds[2][1]) / 2                  # the plus sign: the labels part there
    lab = (text(xm - 2.0, 38.4, "elasticity spreads the misfit", SZ["label"], anchor="end")
           + text(xm + 2.0, 38.4, "the misfit energy restores registry", SZ["label"]))
    g += layer("energy", e + lab
               + mixed(80, 46.0, [("$", r"V(u+a)=V(u)"), "   ⇒   ", ("$", r"u(x)=\tfrac{2a}\pi\arctan e^{x/\ell}"), ",   ",
                                  ("$", r"\ell=\sqrt{K/V''}")], SZ["body"], "middle")[0])
    g += layer("references", text(152.0, 3.8, [("R. Peierls, Proc. Phys. Soc. ", ""), ("52", "b"), (", 34 (1940)", "")],
                                  SZ["cite"], anchor="end", color=C["cite"])
               + text(152.0, 6.2, [("F. R. N. Nabarro, Proc. Phys. Soc. ", ""), ("59", "b"), (", 256 (1947)", "")],
                      SZ["cite"], anchor="end", color=C["cite"]))
    rows = [["•  ", ("moiré", "b"), ": the misfit is the stacking: AB/BA domains, walls of ", ("$", r"\ell\sim4"),
             " nm in graphene"],
            ["•  ", ("membranes", "b"), ": bending also shifts the stacking, by ", ("$", r"h_0\nabla\bar h")]]
    xl = 80 - max(mixed(0, 0, r, SZ["body"])[1] for r in rows) / 2      # the bullets line up on the left
    bullets_left = "".join(mixed(xl, y, r, SZ["body"])[0] for y, r in zip((65.4, 69.6), rows))
    if n >= 2:
        g += layer("moiré", keybox(80, 57.0, [("Peierls–Nabarro", "b"), (": registered regions, misfit in walls of width ", ""),
                                             ("$", r"\ell")])[0]
                   + bullets_left)
    save(f"peierls-{n}", g)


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
    """the moiré as a Peierls-Nabarro problem (CDB, Dec 8: after the classical model; no repeat of frame 7's stacking
    energy and rigid map): the energy, elastic energy of each layer and stacking energy V of the local stacking phi(r)
    (periodic in the monolayer lattice); a single wall from AB to BA, width l = sqrt((lambda + 2 mu)/2V''); in 2D the
    relaxed twisted bilayer (frame 7) is a network of such walls"""
    e, bounds, ew = terms([r"E=", r"\sum\nolimits_lE_{\rm el}[\bm u_l,h_l]", r"+", r"\int\!d^2\bm r\;V(\bm\phi(\bm r))"], 80, 8.0)
    xm = (bounds[2][0] + bounds[2][1]) / 2
    lab = (text(xm - 2.0, 13.4, "elastic energy of each layer", SZ["small"], anchor="end")
           + text(xm + 2.0, 13.4, "stacking energy", SZ["small"], anchor="start")
           + mixed(80, 19.4, [("$", r"\bm\phi(\bm r)=\bm\phi_0(\bm r)+\bm u_2(\bm r)-\bm u_1(\bm r)+"
                                    r"\textcolor{slip}{h_0\nabla\bar h(\bm r)}"), ",   ", ("$", r"V(\bm\phi+\bm a)=V(\bm\phi)")],
                   SZ["body"], "middle")[0])
    g = layer("energy", e + lab)
    cx, cw = columns(2, gutter=8)
    yh = 27.4
    left = (text(cx[0], yh, [("one wall", "b"), (": from AB to BA", "")], SZ["body"], anchor="middle")
            + domain_wall(cx[0], yh + 3.4, w=56.0, h=17.0))
    _, mh = figsize("twist_moire_relaxed", 27.0)
    right = (text(cx[1], yh, [("a network of walls", "b"), (": relaxed twisted bilayer", "")], SZ["body"], anchor="middle")
             + fig("twist_moire_relaxed", cx[1], yh + 2.2, 27.0))
    g += layer("walls", left + right)
    if n >= 2:
        g += layer("Peierls-Nabarro", keybox(80, 63.4, [("Peierls–Nabarro", "b"), (": domains, with walls of width ", ""),
                                                        ("$", r"\ell=\sqrt{(\lambda+2\mu)/2V''}\sim4"), " nm"])[0]
                   + mixed(80, 70.6, [("$", r"L\gg\ell"), ": domains (twisted bilayer graphene below ", ("$", r"\sim1^\circ"),
                                      ");   ", ("$", r"L\lesssim\ell"), ": nearly rigid"], SZ["label"], "middle")[0])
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
    """a heterobilayer (graphene on hBN): the mismatch phi0 = eps r is undone by longitudinal shifts Delta_g || g. In
    plane, the two layers are springs in series: E = 1/2 sum g^2 |Delta_g|^2 / K_par, K_par = sum_l 1/(lambda_l + 2 mu_l).
    Bending gives Delta = h0 grad hbar (curl free, so longitudinal only): Delta_g = i h0 g hbar_g and
    E_b = 1/2 kappa_b sum g^4 |hbar_g|^2 = 1/2 sum kappa_b g^2 |Delta_g|^2 / h0^2. Ratio h0^2/(kappa_b K_par) ~ 40,
    the same for every g, i.e. for any moiré period. Homobilayers (twist) relax by local twists, Delta_g perp g, which
    bending cannot supply: encapsulated or free, twisted bilayers relax in plane. The steps are a backup slide.
    CDB, Dec 8: descriptive title ('why graphene on hBN bends'), the bending sketch as large as the in-plane one,
    orders of magnitude (h0 ~ 0.3 nm)."""
    from figures import rot_arrow
    g = layer("heterobilayer",
              mixed(80, 5.0, [("heterobilayer", "b"), " (graphene on hBN): the mismatch ", ("$", r"\bm\phi_0=\epsilon\,\bm r"),
                              " is undone by longitudinal shifts, ", ("$", r"\bm\Delta_{\bm g}\parallel\bm g")],
                    SZ["body"], "middle")[0])
    cx, cw = columns(2, gutter=8)
    yh, y1, y2 = 11.8, 34.6, 43.4
    left = (text(cx[0], yh, [("in-plane", "b"), (": the layers slide", "")], SZ["body"], anchor="middle")
            + icon_shear(cx[0], yh + 8.0, w=40.0)
            + mixed(cx[0], y1, ["springs in series: ", ("$", r"\textstyle K_\parallel=\sum_l(\lambda_l+2\mu_l)^{-1}")],
                    SZ["label"], "middle")[0]
            + mixed(cx[0], y2, [("$", r"E=\frac12\sum_{\bm g}\frac{g^2}{K_\parallel}|\bm\Delta_{\bm g}|^2")], SZ["body"],
                    "middle")[0])
    g += layer("in-plane", left)
    if n >= 2:
        _, fh = figsize("tilt_bent", 40.0)
        right = (text(cx[1], yh, [("bending", "b"), (": the bilayer tilts", "")], SZ["body"], anchor="middle")
                 + fig("tilt_bent", cx[1], yh + 2.0 + max(0.0, (19.0 - fh) / 2), 40.0)
                 + mixed(cx[1], y1, [("$", r"\bm\Delta=h_0\nabla\bar h"), ": longitudinal only, ",
                                     ("$", r"\kappa_b=\kappa_1+\kappa_2")], SZ["label"], "middle")[0]
                 + mixed(cx[1], y2, [("$", r"E=\frac12\sum_{\bm g}\frac{\kappa_b\,g^2}{h_0^2}|\bm\Delta_{\bm g}|^2")],
                         SZ["body"], "middle")[0])
        g += layer("bending", right)
    if n >= 3:
        g += layer("ratio", keybox(80, 54.0, [("bending", "b"), (" is cheaper by ", ""), ("$", r"h_0^2/\kappa_bK_\parallel\sim40"),
                                              (" for any moiré period", "")])[0]
                   + mixed(80, 59.6, [("$", r"h_0\sim0.3"), " nm,  ", ("$", r"\kappa\sim1"), " eV,  ",
                                      ("$", r"\lambda+2\mu\sim20"), " eV/Å² per layer"], SZ["small"], "middle")[0])
        hb = [[("homobilayers", "b"), " (twist): local twists, ", ("$", r"\bm\Delta_{\bm g}\perp\bm g"),
               ", which bending (curl free) cannot give"],
              ["so encapsulated or not, twisted bilayers relax in plane, into AB/BA domains"]]
        wmax = max(mixed(0, 0, r, SZ["body"] if i == 0 else SZ["label"])[1] for i, r in enumerate(hb))
        xt = 80 - wmax / 2 + 3.0
        g += layer("homobilayers", rot_arrow(xt - 4.2, 66.0, 1.6, False, C["slip"], sw=0.3, head=0.9)
                   + mixed(xt, 66.0, hb[0], SZ["body"])[0] + mixed(xt, 69.8, hb[1], SZ["label"])[0])
    save(f"mechanisms-{n}", g)


# ------------------------------------------------------------------ frame 9: buckled graphene on hBN
def bars(x0, y0, w, h, items, vmax, unit):
    """a small horizontal bar chart: items = [(label, value, color)], values negative (energy gains)"""
    g, bh = "", h / (2 * len(items))
    for i, item in enumerate(items):
        lab, v, col = item[:3]
        vlab = item[3] if len(item) > 3 else f"{v:+.2f}".replace("-", "−") + " " + unit
        y = y0 + (2 * i + 0.5) * bh
        L = w * abs(v) / vmax
        g += rect(x0, y, L, bh, stroke="none", fill=col)
        g += text(x0 - 1.5, y + bh / 2 + 0.75, lab, SZ["label"], anchor="end")
        g += text(x0 + L + 1.2, y + bh / 2 + 0.75, vlab, SZ["label"])
    g += line(x0, y0, x0, y0 + h, sw=0.25)
    return g


def rms_plot(x0, y0, w, h):
    """the rms buckling of the lowest state against the twist angle, fixed box (Suspended-TBG, 18 shells): graphene
    on hBN bends at every angle (the mismatch drives it linearly); twisted bilayer graphene buckles only below ~3.5 deg"""
    import csv
    series = []
    for system, col, lab in (("ghbnsc", "#000000", "graphene on hBN"), ("tbg", C["slip"], "twisted bilayer graphene")):
        rows = [r for r in csv.DictReader(open(DATA / "suspended" / f"phases_{system}.csv")) if r["box"] == "fixed"]
        pts = sorted((float(r["theta"]), float(r["rms_A"])) for r in rows)
        series.append((pts, col, lab))
    ymax = 1.6
    X = lambda t: x0 + w * t / 4.0
    Y = lambda v: y0 + h - h * v / ymax
    g = line(x0, y0 + h, x0 + w, y0 + h, sw=0.25) + line(x0, y0, x0, y0 + h, sw=0.25)
    for t in range(5):
        g += line(X(t), y0 + h, X(t), y0 + h + 0.8, sw=0.25) + text(X(t), y0 + h + 3.0, f"{t}°", SZ["small"], anchor="middle")
    for v in (0.0, 0.5, 1.0, 1.5):
        g += line(x0 - 0.8, Y(v), x0, Y(v), sw=0.25) + text(x0 - 1.3, Y(v) + 0.65, f"{v:g}", SZ["small"], anchor="end")
    g += (f'<text transform="translate({x0 - 6.4:.2f},{y0 + h / 2:.2f}) rotate(-90)" font-family="Noto Sans" '
          f'font-size="{SZ["label"]}" text-anchor="middle">rms (Å)</text>')
    g += text(x0 + w / 2, y0 + h + 6.4, "twist angle", SZ["label"], anchor="middle")
    for k, (pts, col, lab) in enumerate(series):
        g += polyline([(X(t), Y(v)) for t, v in pts], color=col, sw=0.45)
        yl = Y(1.5 - 0.28 * k)                                        # a legend in the empty upper right
        g += line(X(2.0), yl, X(2.35), yl, color=col, sw=0.45) + text(X(2.45), yl + 0.6, lab, SZ["small"])
    return g


def buckled(n):
    """CDB, Dec 8: finished with the study's own data (Suspended-TBG, fixed box, the condition of the next slide):
    the mid-surface of graphene on hBN at theta = 0 (~5 A peak to peak); the energy against the rigid flat bilayer,
    in-plane relaxation only (bending suppressed, kappa x 1e4: -0.93 meV/cell) and with bending (-4.56 meV/cell),
    from tools/data/suspended/flat_vs_buckled.txt (about 5x at 0, 1.2 and 2 deg); the rms against the twist for both
    systems. Orders of magnitude on the slide."""
    from svgkit import image
    cx, cw = columns(2, gutter=8)
    meta = map_meta()
    size, top = 36.0, 13.0
    name = "map_ghbnsc_0.00_fixed"
    left = (heads(cx[0], 6.4, "graphene on hBN, θ = 0", "suspended, clamped edges")
            + map_tile(cx[0] - size / 2, top, size, name, meta)
            + text(cx[0], top + size + 4.2, "mid-surface: ~5 Å peak to peak", SZ["body"], anchor="middle")
            + text(cx[0], top + size + 7.8, "red up, blue down; dots: AA", SZ["small"], anchor="middle"))
    g = layer("map", left)
    right = (heads(cx[1], 6.4, "energy gain", "against the rigid flat bilayer (meV/cell)")
             + bars(cx[1] - 12.0, 12.6, 30.0, 12.0, [("in-plane only", -0.93, "#bdbdbd", "~1"),
                                                     ("with bending", -4.56, C["slip"], "~5")], 4.56, "")
             + text(cx[1], 30.6, "bending gains ~5× more", SZ["body"], anchor="middle"))
    g += layer("energy", right)
    if n >= 2:
        g += layer("amplitude", rms_plot(cx[1] - 18.0, 36.0, 40.0, 15.0))
        g += layer("message", keybox(80, 66.0, [("mismatch", "b"), (": bends at every angle;  ", ""), ("twist", "b"),
                                                (": buckles only below ~3.5°", "")])[0])
    save(f"buckled-{n}", g)


# ------------------------------------------------------------------ frame: free-standing moirés (after "buckled")
SUSP = FG / "suspended"                                     # maps and 3D views from tools/suspended_maps.py
PHASE = {"flat": ("flat", "#f0f0f0"), "bending": ("bending", "#c4c4c4"), "nematic": ("nematic", "#cdb8de"),
         "2x1": ("2×1", "#bcdcae"), "sqrt3": ("√3×√3", "#79b273"), "stripes": ("stripes", "#f2d39b")}
SYSNAME = {"ghbn": "graphene on hBN", "ghbnsc": "graphene on hBN", "tbg": "twisted bilayer graphene"}
BOXNAME = {"free": "free contraction", "iso": "isotropic contraction", "fixed": "fixed box"}
TMAX = 4.0


def phase_rows(system):
    """the phases of studies/Suspended-TBG (tools/data/suspended), named by pattern rather than by cell: a state of the
    sqrt3 x sqrt3 cell whose largest K mode carries more than 80 % of the K-mode power (k_<system>.csv, from the saved
    states) is a stripe of period 1.5 L, not a sqrt3 x sqrt3 superlattice"""
    import csv
    rows = list(csv.DictReader(open(DATA / "suspended" / f"phases_{system}.csv")))
    out = {(round(float(r["theta"]), 2), r["box"]): r for r in rows}
    kfile = DATA / "suspended" / f"k_{system}.csv"
    if kfile.exists():
        for k in csv.DictReader(open(kfile)):
            key = (round(float(k["theta"]), 2), k["box"])
            if key in out and out[key]["phase"] == "sqrt3" and float(k["kmax_frac"]) > 0.8:
                out[key] = dict(out[key], phase="stripes")
    return out


def map_meta():
    import json
    return json.loads((SUSP / "maps.json").read_text())


def phase_strip(x0, y0, w, system, box, h=3.4, labels=True, data=None, tmin=0.0):
    """the phase of the lowest state against the twist angle (0 to 4 degrees), one colored run per phase; angles
    below tmin are left blank"""
    data = data or phase_rows(system)
    X = lambda t: x0 + w * t / TMAX
    thetas = sorted({k[0] for k in data if k[0] >= tmin - 1e-9})
    runs = []
    for t in thetas:
        ph = data[(t, box)]["phase"]
        a, b = max(t - 0.025, 0.0), min(t + 0.025, TMAX)
        if runs and runs[-1][0] == ph:
            runs[-1][2] = b
        else:
            runs.append([ph, a, b])
    g = ""
    if thetas[0] > 0:                                       # not computed below the first angle
        g += rect(X(0), y0, X(thetas[0] - 0.025) - X(0), h, stroke="none", fill="#ffffff")
    for ph, a, b in runs:
        g += rect(X(a), y0, X(b) - X(a), h, stroke="none", fill=PHASE[ph][1])
        if labels and X(b) - X(a) > textwidth(PHASE[ph][0], SZ["small"]) + 2.0:
            g += text((X(a) + X(b)) / 2, y0 + h / 2 + 0.36 * SZ["small"], PHASE[ph][0], SZ["small"], anchor="middle")
    return g + rect(x0, y0, w, h, sw=0.15)


def angle_axis(x0, y, w, step=1.0):
    X = lambda t: x0 + w * t / TMAX
    g = ""
    for t in np.arange(0, TMAX + 1e-9, step):
        g += line(X(t), y, X(t), y + 0.8, sw=0.2) + text(X(t), y + 3.3, f"{t:g}°", SZ["small"], anchor="middle")
    return g


def map_tile(x, y, size, name, meta, border=None):
    """an hbar map (figures/suspended/<name>.png) with the AA points of the rigid moiré as dots"""
    from svgkit import image
    m = meta[name]
    g = image(x, y, size, size, SUSP / f"{name}.png")
    k, w = size / (2 * m["w"]), m["w"]
    for ax, ay in m["aa"]:
        g += circle(x + (ax + w) * k, y + (w - ay) * k, 0.28, "#000000")
    return g + rect(x, y, size, size, sw=0.25 if border else 0.15, stroke=border or "#000000")


MAIN_BOX = "fixed"                                          # the box of the main slide (CDB, Dec 7: fixed, clamped)
CONFIG = {"fixed": {"ghbnsc": dict(theta3d=0.0, thetas=[0.0, 1.2, 2.0, 3.0], tmin=0.0),
                    "tbg": dict(theta3d=1.0, thetas=[0.6, 1.0, 2.0, 3.0], tmin=0.0)},
          "free": {"ghbnsc": dict(theta3d=0.0, thetas=[0.0, 0.6, 1.2, 3.0], tmin=0.0),   # TBG from 0.85 deg: below,
                   "tbg": dict(theta3d=1.0, thetas=[1.0, 2.0, 3.0, 3.5], tmin=0.85)}}  # the cell sets the amplitude


def suspended_column(cx, system, theta3d, thetas, top, box, tmin=0.0):
    """one system: a 3D view, h-bar maps at a few angles, and the phase strip (of the box) they point to"""
    from svgkit import image
    meta, data = map_meta(), phase_rows(system)
    g = text(cx, top, [(SYSNAME[system], "b")], SZ["body"], anchor="middle")
    from PIL import Image as _I
    pic = SUSP / f"view3d_{system}_{theta3d:.2f}_{box}.png"
    pw, ph = _I.open(pic).size
    H3 = 25.0
    W3 = H3 * pw / ph
    g += image(cx - W3 / 2, top + 2.0, W3, H3, pic)
    g += text(cx - W3 / 2 - 0.5, top + 4.8, f"{theta3d:g}°", SZ["small"], anchor="end")
    ym, size, gap = top + 29.0, 11.5, 4.8
    x0 = cx - (len(thetas) * size + (len(thetas) - 1) * gap) / 2
    sw, sx0 = 64.0, cx - 32.0
    ys = ym + size + 9.2                                    # the strip
    for i, t in enumerate(thetas):
        name = f"map_{system}_{t:.2f}_{box}"
        x = x0 + i * (size + gap)
        ph = data[(round(t, 2), box)]["phase"]
        g += map_tile(x, ym, size, name, meta)
        g += text(x + size / 2, ym + size + 2.6, f"{t:g}°: {PHASE[ph][0]}", SZ["small"], anchor="middle")
        g += text(x + size / 2, ym + size + 5.2, f"±{meta[name]['vmax']:.1f} Å", SZ["small"], anchor="middle")
        xs_ = sx0 + sw * t / TMAX
        g += polyline([(x + size / 2, ym + size + 6.0), (x + size / 2, ys - 1.6), (xs_, ys - 0.2)],
                      color="#7a7a7a", sw=0.2)
        g += circle(xs_, ys - 0.2, 0.35, "#7a7a7a")
    g += phase_strip(sx0, ys, sw, system, box, data=data, tmin=tmin)
    g += angle_axis(sx0, ys + 3.4, sw)
    return g


def suspended(n, box=MAIN_BOX, name="suspended"):
    """free-standing moirés (MoireRelaxBuckling, studies/Suspended-TBG, 18 shells, the moiré cell and the 2x1 and
    sqrt3 x sqrt3 supercells for both systems), in one box (MAIN_BOX; CDB, Dec 7): 3D views (top layer colored by the
    stacking energy, heights x4 or x5), maps of the mid-surface hbar in the moiré frame (red up, blue down, each to its
    own extreme) and the lowest state against the twist angle. Related work: Wang and Tosatti, PNAS 121, e2418390121
    (2024), atomistic at zero in-plane stress (pxx = pyy = 0); Dai, Xiang and Srolovitz, Nano Lett. 16, 5923 (2016),
    continuum in a fixed cell of two moiré cells. The other boxes and the energetics are backup slides."""
    cfg = CONFIG[box]
    cx, cw = columns(2, gutter=8)
    g = layer("graphene on hBN", suspended_column(cx[0], "ghbnsc", top=4.6, box=box, **cfg["ghbnsc"]))
    g += layer("stacking energy colorbar", fig("energy_bar", 80, 12.0, 22))
    if n >= 2:
        g += layer("twisted bilayer graphene", suspended_column(cx[1], "tbg", top=4.6, box=box, **cfg["tbg"]))
    g += layer("related work",
               text(80, 67.0, [("J. Wang and E. Tosatti, PNAS ", ""), ("121", "b"), (", e2418390121 (2024);    S. Dai et al., "
                               "Nano Lett. ", ""), ("16", "b"), (", 5923 (2016)", "")], SZ["cite"], anchor="middle",
                    color=C["cite"]))
    key = {"fixed": "fixed box (clamped)", "free": "free contraction", "iso": "isotropic contraction"}[box]
    g += layer("key", mixed(80, 71.0, [key + ";  maps: ", ("$", r"\bar h"), " over three moiré periods, red up, blue down;  "
                                       "dots: AA"], SZ["small"], "middle")[0])
    save(f"{name}-{n}", g)


def make_all():
    for k in (1, 2):
        environments(k)
        ghbn(k)
    for k in (1, 2, 3):
        fvk(k)
        normal(k)
        mechanisms(k)
    for k in (1, 2):
        peierls(k)
        pn(k)
        buckled(k)
        suspended(k)                                        # CDB, Dec 8: only the slides of the talk (free box: git history)


if __name__ == "__main__":
    make_all()

"""slides2.py: mock slides of part 2, "moire gives bending: a membrane Peierls-Nabarro theory".

Content from the project derivations (buckling_mechanisms_reference.tex, interlayer_curved_substrate.tex,
bilayer_elastic_energy.tex). Parameters there: graphene lambda = 3.43, mu = 9.01 eV/A^2, kappa = 1.46 eV;
hBN lambda = 3.66, mu = 6.89 eV/A^2, kappa = 1.29 eV; d0 = h0 = 3.4 A; G/hBN at theta = 0: flat relaxation
-0.78 meV/cell, buckled -3.13 meV/cell (full model, fixed box), 5.3 A peak to peak; TBG theta_c = 2.7-2.9 deg."""
import math

import numpy as np

from slides import FG, KEYH, cite, fig, figsize, save, terms
from svgkit import (CORNER, BOX, C, DATA, KEYBOX, MARGIN, SZ, TMP, W, arrow, circle, columns, energy_color, eq, keybox, layer, line,
                    mixed, placeholder, polyline, rect, text, textwidth)

S3 = math.sqrt(3)
HINGE = r"\bm\phi=\bm\phi_0+\bm u_2-\bm u_1+\textcolor{slip}{h_0\nabla\bar h}"


def heads(x, y, head, sub=None, gap=3.7):
    """a bold heading (text, or mixed() parts for one with math) and a line under it"""
    g = (mixed(x, y, head, SZ["body"], "middle")[0] if isinstance(head, list)
         else text(x, y, [(head, "b")], SZ["body"], anchor="middle"))
    if sub:
        g += mixed(x, y + gap, sub if isinstance(sub, list) else [sub], SZ["label"], "middle")[0]
    return g


def bullet_block(cx, y, rows, size=SZ["label"], dy=3.4):
    """left-aligned bullets whose block is centered on cx (rows: mixed() parts)"""
    w = max(mixed(0, 0, ["•  "] + r, size)[1] for r in rows)
    return "".join(mixed(cx - w / 2, y + dy * k, ["•  "] + r, size)[0] for k, r in enumerate(rows))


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


ENVIRONMENTS = [("encapsulated", ["twisted bilayer graphene in hBN", "relaxes in plane only"]),     # CDB, Dec 8:
                ("free-standing", ["homo- or heterobilayer", "free to bend: it can buckle"]),         # two lines each,
                ("on a thick substrate", ["aligned graphene on thick hBN", "held flat, no buckling"])]  # no repeats (CDB, 23:56)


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
            s_ += text(x, 49.6 + 4.2 * j, row, SZ["body"], anchor="middle")
        g += layer(head, s_)
    if n >= 2:
        g += layer("message", keybox(80, 67.0, [("same materials, different moirés: the ", ""), ("environment", "b"),
                                                (" sets the relaxation", "")])[0])
    save(f"environments-{n}", g)


# ------------------------------------------------------------------ frame 4: graphene on hBN
def ghbn(n):
    """Woods et al. (2014): graphene on thick hBN; commensurate domains in the Young's-modulus map of a 14 nm moire (Fig.
    2d: PeakForce tapping AFM, force curves at each point, the modulus in arbitrary units; scale bar 10 nm, rows 368-374
    and columns 20-113 of the 397 x 400 panel), walls ~2 nm wide; no moire in the AFM topography (precision ~50 pm).
    Argentero et al. (2017): suspended monolayer graphene on monolayer hBN (aligned to ~1 deg); STEM data match a
    relaxed model that ripples with the moire period (Fig. 6a,b: rigid and relaxed models; ~8.5 A per layer).
    CDB, Dec 8: the two panels in one band of height ph, their citations and statements on common lines. CDB, Dec 8
    (21:08): the technique and the scale written on the left panel; "hBN" for "monolayer hBN"; the two columns
    centered on the slide as a pair (the right one was pushed to the right edge); the flatness in angstroms."""
    from PIL import Image
    from slides import paper
    xl, xr = 40.0, 115.0                                      # the two columns' centers
    top, ph = 13.4, 37.0                                      # CDB, Dec 8 (19:16): one line per column, larger panels
    w0, h0 = Image.open(FG / "papers" / "argentero2017_relaxed.png").size
    wa = 62.0
    ha = wa * h0 / w0
    wd, ww, hw = paper("woods2014_modulus.jpg", xl, top, height=ph)
    x0 = xl - ww / 2
    sb = text(x0 + ww * 66.5 / 397, top + hw * 368 / 400 - 0.9, [("10 nm", "b")], SZ["small"], anchor="middle",
              color="#ffffff")                                # the scale bar's length, above it
    yc, ys = top + ph + 4.0, top + ph + 9.4                   # citations; statements
    g = layer("on a substrate",
              text(xl, 5.6, [("on thick hBN", "b")], SZ["body"], anchor="middle")
              + text(xl, 9.6, "graphene stretches to match hBN (AFM stiffness map)", SZ["label"], anchor="middle")
              + wd + sb      # CDB, Dec 8 (23:30): what it shows and how it is measured, no "commensurate domains" and
                             # no bare "Young's modulus" beside the image (PeakForce AFM maps an apparent local stiffness)
              + cite(xl, yc, "C. R. Woods et al.", "Nat. Phys.", "10", "451 (2014)", "middle")
              + mixed(xl, ys, ["flat (", ("$", r"<0.5"), " Å): in-plane relaxation"], SZ["body"], "middle")[0])
    if n >= 2:
        ag = paper("argentero2017_relaxed.png", xr, top + (ph - ha) / 2, width=wa)[0]
        g += layer("suspended",
                   text(xr, 5.6, [("suspended", "b")], SZ["body"], anchor="middle")
                   + text(xr, 9.6, "graphene on hBN: (a) rigid and (b) relaxed model of STEM data", SZ["label"],
                          anchor="middle")
                   + ag
                   + cite(xr, yc, "G. Argentero et al.", "Nano Lett.", "17", "1409 (2017)", "middle")
                   + text(xr, ys, "bends with the moiré period", SZ["body"], anchor="middle"))
        g += layer("question", keybox(80, 67.6, [("why does the moiré ", ""), ("bend", "b"), (" the bilayer?", "")])[0])
    save(f"ghbn-{n}", g)


# ------------------------------------------------------------------ frame 5: elastic energy of a membrane
def icon_inplane(x, y, w=34.0):
    """reference atoms (gray) and displaced atoms (black) of a stretched row, with the displacement u"""
    g, n = "", 7
    for i in range(n):
        x0 = x - w / 2 + w * i / (n - 1)
        x1 = x + (x0 - x) * 1.16
        g += circle(x0, y, 0.7, C["bottom"]) + circle(x1, y + 5.5, 0.7, C["top"])
        if i in (0, n - 1):                                   # CDB, Dec 8 (21:08): thicker, larger heads
            g += arrow(x0, y + 1.3, x1, y + 4.4, color=U_COLOR, sw=0.42, head=1.35)
    g += line(x - w / 2 - 3, y, x + w / 2 + 3, y, color=C["bottom"], sw=0.35)
    g += line(x - w / 2 * 1.16 - 1, y + 5.5, x + w / 2 * 1.16 + 1, y + 5.5, color=C["top"], sw=0.35)
    g += eq(r"\bm u", x + w / 2 * 1.16 + 2.4, y + 2.9, SZ["body"], "w", color=U_COLOR)[0]
    return g


U_COLOR, H_COLOR = C["slip"], C["nitrogen"]                 # CDB, Dec 8 (21:08): u and h in two colors


def icon_bend(x, y, w=40.0, A=3.2):
    xs = np.linspace(-w / 2, w / 2, 120)
    g = line(x - w / 2, y + A, x + w / 2, y + A, color=C["bottom"], sw=0.25, dash="0.8,0.6")
    g += polyline([(x + t, y + A - A * math.cos(2 * math.pi * t / w)) for t in xs], sw=0.45)
    g += arrow(x, y + A, x, y + A - 2 * A + 0.3, color=H_COLOR, sw=0.42, head=1.35)
    g += eq("h", x + 1.1, y + 1.0, SZ["body"], "w", color=H_COLOR)[0]
    return g


def icon_tilt(x, y, w=30.0, t=0.5):
    """a tilted line element dl and its projection dx (red), shorter by about dl h'^2/2, with the rise dh: dl^2 = dx^2 +
    dh^2, so the strain of a tilted membrane has the extra term (dh/dx)^2/2 (CDB, Dec 8, 21:08: labeled)"""
    x0, y0 = x - w / 2, y + 6.5
    x1, y1 = x0 + w * math.cos(t), y0 - w * math.sin(t)
    g = line(x0, y0, x1, y1, sw=0.45)
    g += line(x0, y0 + 1.6, x1, y0 + 1.6, color=C["slip"], sw=0.3)
    g += line(x0, y0 + 1.0, x0, y0 + 2.2, color=C["slip"], sw=0.3) + line(x1, y0 + 1.0, x1, y0 + 2.2, color=C["slip"], sw=0.3)
    g += line(x1, y1, x1, y0 + 1.0, sw=0.2, dash="0.5,0.5")
    g += circle(x0, y0, 0.6, "#000000") + circle(x1, y1, 0.6, "#000000")
    xm, ym = (x0 + x1) / 2, (y0 + y1) / 2
    g += eq(r"d\ell", xm - 1.2 * math.sin(t) - 1.0, ym - 1.2 * math.cos(t) - 0.9, SZ["body"], "c")[0]
    g += eq(r"dx", xm, y0 + 4.2, SZ["body"], "c", color=C["slip"])[0]
    g += eq(r"dh", x1 + 1.0, (y1 + y0) / 2, SZ["body"], "w")[0]
    return g


def eqbox_mixed(cx, cy, parts, size=SZ["key"], padx=KEYBOX["padx"], pady=1.0):
    """a key box whose height fits its content (an equation taller than the text): parts as in mixed()"""
    g, w = mixed(cx, cy + 0.36 * size, parts, size, "middle")
    hh = max(KEYBOX["h"] * size, max((eq(p[1], 0, 0, size)[2] for p in parts if isinstance(p, tuple) and p[0] == "$"),
                                     default=0.0) + 2 * pady)
    return rect(cx - w / 2 - padx, cy - hh / 2, w + 2 * padx, hh, sw=KEYBOX["sw"]) + g, w + 2 * padx, hh


def fvk(n):
    """CDB, Dec 8: orders of magnitude (kappa ~ 1 eV, lambda + 2 mu ~ 20 eV/A^2), a box that fits the equation, all
    lower (less white space at the bottom); three books stacked in the bottom-right corner (Landau and Lifshitz;
    Timoshenko and Woinowsky-Krieger, CDB's suggestion; Nelson, Piran and Weinberg, cited in CDB's heterobilayer
    preprint); the bilayer line under the box's left edge, without the words the equation already says; one caption
    line per column (the tilt icon already shows that a tilt shortens the projection)"""
    cx, cw = columns(3)
    yh, yi, ye1, ye2, yc = 6.4, 12.4, 34.2, 42.6, 51.0         # CDB, Dec 8: all lower, one caption line each (23:30:
                                                               # the captions lower still)
    cols = [
        ("in-plane", icon_inplane(cx[0], yi + 2.0),
         r"e_{ij}=\tfrac12(\partial_iu_j+\partial_ju_i)",
         r"E_u=\tfrac12\!\int\!\big[\lambda e_{ii}^2+2\mu\, e_{ij}e_{ij}\big]\ge0",      # CDB, Dec 8 (23:10): E_u, as
         [["stretching: ", ("$", r"\lambda+2\mu\sim20"), " eV/Å²"]]),
        ("out-of-plane", icon_bend(cx[1], yi + 3.0),
         r"h(\bm r)",
         r"E_h=\tfrac\kappa2\!\int\!(\nabla^2h)^2+\tfrac{\lambda+2\mu}8\!\int\!|\nabla h|^4\ge0",
         [["bending: ", ("$", r"\kappa\sim1"), " eV, soft"]]),
        ("coupling", icon_tilt(cx[2], yi + 3.5),
         r"u_{ij}=e_{ij}+\tfrac12\partial_ih\,\partial_jh",
         r"E_c=\tfrac12\!\int\!\sigma_{ij}\,\partial_ih\,\partial_jh",
         [[("$", r"E_c<0"), " under compression: buckling"]]),          # CDB, Dec 8 (21:08): E_c can be < 0
    ]
    g = ""
    for i, (head, icon, e1, e2, cm) in enumerate(cols[:n]):
        x = cx[i]
        c = text(x, yh, [(head, "b")], SZ["body"], anchor="middle") + icon
        c += eq(e1, x, ye1, SZ["body"], "bc")[0] + eq(e2, x, ye2, SZ["body"], "bc")[0]
        for j, r in enumerate(cm):
            c += mixed(x, yc + 3.4 * j, r, SZ["body"], "middle")[0]          # CDB, Dec 8: math at the body size
        g += layer(head, c)
    if n >= 3:                                # CDB, Dec 8: all lower; three books stacked in the corner
        box, bw_, bh_ = eqbox_mixed(80, 60.6, [("Föppl–von Kármán", "b"), (": ", ""),
                                               ("$", r"E=\tfrac12\!\int\!\big[\lambda u_{ii}^2+2\mu\,u_{ij}u_{ij}+\kappa(\nabla^2h)^2\big]")])
        bil = mixed(CORNER["xl"], CORNER["bottom"] - CORNER["dy"], [("bilayer", "b"), ": ",  # CDB, Dec 8: in the corner,
                                                           ("$", r"\textstyle E_{\rm el}=\sum_lE_l[\bm u_l,h_l]")],
                    SZ["body"])[0]                                                        # on the books' middle line
        books = ["L. D. Landau and E. M. Lifshitz, Theory of Elasticity (1986)",
                 "S. P. Timoshenko and S. Woinowsky-Krieger, Theory of Plates and Shells (1959)",
                 "D. R. Nelson, T. Piran, and S. Weinberg, Statistical Mechanics of Membranes and Surfaces (2004)"]
        ref = "".join(text(CORNER["x"], CORNER["bottom"] - CORNER["dy"] * (len(books) - 1 - j), b, SZ["cite"], anchor="end",
                           color=C["cite"]) for j, b in enumerate(books))
        g += layer("energy per layer", box + bil + ref)
    save(f"fvk-{n}", g)


def icon_rigid_tilt(x, y, w=15.0, t=0.38, gap=2.2, k=5):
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


def icon_bend_slip(x, y, R=17.6, gap=2.2, half=0.41, k=5):
    """a bilayer bent around a center below: the atoms keep their spacing in each layer, so the outer (top) layer
    lags behind the normals (dashed) through the bottom atoms; at the end the offset is h0 times the bend angle.
    CDB, Dec 8 (21:08): the offset half a spacing (gap (k - 1)/R = 1/2), so that the outer layer reads as shifted, not
    as one atom short; the outer layer ends at its last atom; the red marker clear of the atoms"""
    cy = y + R                                                # the center of the arcs
    arc = lambda r, a0, a1: [(x + r * math.sin(a), cy - r * math.cos(a)) for a in np.linspace(a0, a1, 40)]
    step = 2 * half * R / (k - 1)                             # the atom spacing, the same in both layers
    bot = [-half + i * step / R for i in range(k)]
    top = [-half + i * step / (R + gap) for i in range(k)]
    g = "".join(line(x + R * math.sin(a), cy - R * math.cos(a), x + (R + gap) * math.sin(a), cy - (R + gap) * math.cos(a),
                     color="#a0a0a0", sw=0.18, dash="0.45,0.35") for a in bot)
    g += polyline(arc(R, -half, half), color=C["bottom"], sw=0.4) + polyline(arc(R + gap, top[0], top[-1]), color=C["top"], sw=0.4)
    g += "".join(circle(x + R * math.sin(a), cy - R * math.cos(a), 0.42, C["bottom"]) for a in bot)
    g += "".join(circle(x + (R + gap) * math.sin(a), cy - (R + gap) * math.cos(a), 0.42, C["top"]) for a in top)
    a0, a1 = top[-1], bot[-1]                                 # the last top atom lags the normal of the last bottom atom
    rm = R + gap + 1.5
    g += polyline(arc(rm, a0, a1), color=C["slip"], sw=0.32)
    for a in (a0, a1):
        g += line(x + (rm - 0.55) * math.sin(a), cy - (rm - 0.55) * math.cos(a),
                  x + (rm + 0.55) * math.sin(a), cy - (rm + 0.55) * math.cos(a), color=C["slip"], sw=0.32)
    return g


def normal(n):
    """flat: the local stacking is phi = phi0 + u2 - u1 (phi0: the stacking of the rigid moiré). Bent (exaggerated): the
    tilt angle alpha of the mid-surface has tan(alpha) = |grad hbar| (CDB, Dec 8: lead with it; alpha, not theta, which is
    the twist angle), and the atoms that face each other along the normal are offset by h0 sin(alpha) ~ h0 |grad hbar|,
    which adds h0 grad hbar (Dai, Xiang and Srolovitz, PRB 93, 085410 (2016), Sec. II: their u_perp to leading order). A
    rigid tilt gives u2 - u1 = -h0 grad hbar in projection, so it keeps the stacking; a bend by dtheta makes the outer
    layer longer by h0 dtheta: it stretches, or the layers slip. Both schematics at one scale; their labels larger, on
    white halos. CDB, Dec 8 (21:08): "local stacking" for "facing atoms"; "(exaggerated)" on the baseline of "bent"; the
    right column's lines shorter and higher, the box lower; the two rows further apart, their icons further from the
    text."""
    cx, cw = columns(2, gutter=8)
    top, fw = 7.4, 50.0                                      # the bent schematic's width; the flat one at its scale
    yh = 5.4                                                 # CDB, Dec 8 (17:23): the top panels up, the rows apart
    fwf = fw * 63.0 / 67.0
    _, fh_flat = figsize("tilt_flat", fwf)
    _, fh_bent = figsize("tilt_bent", fw)
    ybot = top + fh_bent
    left = (text(cx[0], yh, [("flat", "b")], SZ["key"], anchor="middle")
            + fig("tilt_flat", cx[0], top + (fh_bent - fh_flat) / 2, fwf)
            + mixed(cx[0], ybot + 3.6, ["local stacking: ", ("$", r"\bm\phi=\bm\phi_0+\bm u_2-\bm u_1")],
                    SZ["body"], "middle")[0]
            )                                                  # CDB, Dec 8: phi0 is known from slide 5
    g = layer("flat", left)
    if n >= 2:
        wb = textwidth([("bent", "b")], SZ["key"])
        right = (text(cx[1], yh, [("bent", "b")], SZ["key"], anchor="middle")
                 + text(cx[1], yh + 3.2, "(exaggerated)", SZ["label"], anchor="middle")   # CDB, 23:30: under "bent"
                 + fig("tilt_bent", cx[1], top, fw)
                 + mixed(cx[1], ybot + 3.6, ["tilt of the average height: ", ("$", r"\tan\alpha=|\nabla\bar h|")],
                         SZ["body"], "middle")[0]
                 + mixed(cx[1], ybot + 8.6, ["local stacking shifts by ", ("$", r"h_0\sin\alpha\simeq h_0|\nabla\bar h|")],
                         SZ["body"], "middle")[0])
        g += layer("bent", right)
        g += layer("hinge", boxed(80, ybot + 16.6, HINGE)          # Dai et al.: the title leaves no room in the header
                   + text(CORNER["x"], CORNER["bottom"], [("S. Dai, Y. Xiang, and D. J. Srolovitz, PRB ", ""), ("93", "b"),
                                                          (", 085410 (2016)", "")], SZ["cite"], anchor="end",
                          color=C["cite"]))
    if n >= 3:                                # CDB, Dec 8 (third pass): one line per icon, the icon centered on it
        y1, y2 = ybot + 27.0, ybot + 36.6                     # the baselines of the two rows (CDB, Dec 9: the bend
                                                              # row up, clear of Dai et al.'s citation)
        rows = [[[("a rigid tilt", "b"), (" keeps the stacking: in projection ", "")], ("$", r"\bm u_2-\bm u_1=-h_0\nabla\bar h")],
                [[("a bend", "b"), (" does not: the outer layer is longer by ", "")], ("$", r"h_0\,\Delta\alpha"),
                 ", so the layers stretch or slip"]]
        wmax = max(mixed(0, 0, r, SZ["body"])[1] for r in rows)
        wi, gi = 15.0, 5.0                                    # the icons' width, the gap to the text (CDB: wider)
        xi = 80 - (wi + gi + wmax) / 2 + wi / 2               # the block of icons and text is centered
        xt = xi + wi / 2 + gi
        xc = 0.27 * SZ["body"]                                # the middle of the x-height above the baseline
        tilt = icon_rigid_tilt(xi, y1 - xc + 1.1) + mixed(xt, y1, rows[0], SZ["body"])[0]
        bend = icon_bend_slip(xi, y2 - xc - 0.6) + mixed(xt, y2, rows[1], SZ["body"])[0]
        g += layer("rigid tilt", tilt) + layer("bend", bend)
    save(f"normal-{n}", g)


# ------------------------------------------------------------------ the Peierls-Nabarro model (CDB, Dec 8: new)
# ------------------------------------------------------------------ frame 7: adding the moire potential
def domain_wall(x0, y0, w=64.0, h=16.0, sp=False):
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
    if sp:                                                    # CDB, Dec 8: V1 named on the wall, at the SP stacking:
        col = energy_color(0.85)                              # a dashed line in the stacking energy's color, not red
        g += line(x0 - w / 2, Y(1.5 * a0), x0 + w / 2, Y(1.5 * a0), color=col, sw=0.3, dash="1.0,0.7")
        bl = ["barrier: ", ("$", r"V(\mathrm{SP})-V(\mathrm{AB})=V_1")]   # CDB, Dec 9: on the dashed line's left end,
        bw = mixed(0, 0, bl, SZ["small"])[1]                  # at the small size, so that it ends before the wall
        assert x0 - w / 2 + bw < x0 - 1.0, "the barrier label reaches the wall"
        g += mixed(x0 - w / 2, Y(1.5 * a0) - 1.0, bl, SZ["small"], color=col)[0]
    return g


def pn(n):
    """the moiré as a generalized Peierls-Nabarro problem (CDB, Dec 8: the name used for two elastic layers coupled by the
    stacking energy of their relative displacement: Dai, Xiang and Srolovitz, PRB 93, 085410 (2016), membranes in
    place of Peierls's half-crystals, with buckling, and Nano Lett. 16, 5923 (2016), twisted bilayer graphene; no
    separate slide on the classical model). The energy, with each label centered under its term; the local stacking
    phi and the periodicity of V apart, with a the monolayer lattice vector; one wall from AB to BA, and in 2D the
    relaxed twisted bilayer as a network of walls. CDB, Dec 8: the walls of twisted bilayer graphene are pure shear, so
    their width has no lambda: the full width at half maximum of the AB/SP/BA wall is
    ln(1 + sqrt3)/(2 pi sqrt(c1)) a ~ a/(2 pi sqrt(c1)), c1 = V1/mu, V1 the first-star amplitude (the SP barrier),
    about 24 a ~ 6 nm for c1 ~ 4.5e-5 (CDB et al., PRB 113, L241402 (2026), SM Eqs. (S12)-(S20))."""
    e, bounds, ew = terms([r"E=", r"\sum\nolimits_lE_{\rm el}[\bm u_l,h_l]", r"+", r"\int\!d^2\bm r\;V(\bm\phi(\bm r))"], 80, 8.0)
    xm1, xm3 = (bounds[1][0] + bounds[1][1]) / 2, (bounds[3][0] + bounds[3][1]) / 2
    yl, ya = 15.0, 11.4                                      # CDB, Dec 9 (09:40): the words below and outward, an
    lab = (text(xm1 - 6.2, yl, "elastic energy of each layer", SZ["label"], anchor="end")   # arrow to each term
           + arrow(xm1 - 5.6, yl - 1.9, xm1 - 0.8, ya, sw=0.25, head=0.9)
           + text(xm3 + 6.2, yl, "interlayer stacking energy", SZ["label"])
           + arrow(xm3 + 5.6, yl - 1.9, xm3 + 0.8, ya, sw=0.25, head=0.9))
    phi = [("$", r"\bm\phi=\bm\phi_0+\bm u_2-\bm u_1+\textcolor{slip}{h_0\nabla\bar h}")]
    per = [("$", r"V(\bm\phi+\bm a)=V(\bm\phi)")]
    gl = [("$", r"\bm a"), ": monolayer lattice vector"]           # CDB, Dec 8: math at the body size
    w1, w2 = mixed(0, 0, phi, SZ["body"])[1], mixed(0, 0, per, SZ["body"])[1]
    w3 = mixed(0, 0, gl, SZ["body"])[1]
    gap, gap2 = 14.0, 2.4                                     # CDB: the two equations well apart
    x0 = 80 - (w1 + gap + w2 + gap2 + w3) / 2
    lab += (mixed(x0, 20.4, phi, SZ["body"])[0] + mixed(x0 + w1 + gap, 20.4, per, SZ["body"])[0]
            + mixed(x0 + w1 + gap + w2 + gap2, 20.4, gl, SZ["body"])[0])
    g = layer("energy", e + lab)
    cx, cw = columns(2, gutter=8)
    yh = 29.0                                                 # CDB, Dec 8: the walls lower and larger
    left = (text(cx[0], yh, [("stacking soliton", "b"), (" from AB to BA", "")], SZ["body"], anchor="middle")   # CDB, 21:08
            + domain_wall(cx[0], yh + 3.6, w=58.0, h=18.5, sp=True))
    _, mh = figsize("twist_moire_relaxed_30", 30.0)
    right = (text(cx[1], yh, [("a soliton network", "b"), (": relaxed twisted bilayer", "")], SZ["body"], anchor="middle")
             + fig("twist_moire_relaxed_30", cx[1], yh + 2.4, 30.0))
    g += layer("walls", left + right)
    if n >= 2:                                                # CDB, Dec 8 (17:23): the result of the model in the box,
        g += layer("domains", eqbox_mixed(80, 67.6, [("domain formation", "b"), (" for ", ""),   # CDB, Dec 8 (21:08):
                                                     ("$", r"L\gg\ell\simeq(a/2\pi)\sqrt{\mu/V_1}\approx6"), (" nm", "")],
                                          pady=1.6)[0])                                  # taller, lower
        g += layer("Letter", text(CORNER["x"], CORNER["bottom"], [("analytical theory of the domain-wall network: ", ""),
                                                                  ("CDB", "b"), (" et al., PRB ", ""), ("113", "b"),
                                                                  (", L241402 (2026)", "")], SZ["cite"], anchor="end",
                                  color=C["cite"]))
    refs = [[("S. Dai, Y. Xiang, and D. J. Srolovitz,", "")], [("PRB ", ""), ("93", "b"), (", 085410 (2016)", "")],
            [("Nano Lett. ", ""), ("16", "b"), (", 5923 (2016)", "")]]       # CDB, Dec 8: a narrow block, spaced
    g += layer("references", "".join(text(CORNER["x"], CORNER["top"] + CORNER["dy"] * j, r, SZ["cite"], anchor="end", color=C["cite"])
                                     for j, r in enumerate(refs)))
    # CDB, Dec 8 (23:30): the continuum relaxation models of the moiré literature are this model without bending (both
    # read in full, arXiv versions): Nam and Koshino, PRB 96, 075311 (2017), elastic layers (lambda, mu) and an
    # interlayer energy of the local relative displacement, in-plane only ("an interacting two-chain version of the
    # Frenkel-Kontorova model" in 1D); Carr et al., PRB 98, 224102 (2018), "a continuum model in combination with a
    # generalized stacking fault energy", in configuration space, in-plane only. In the top-left corner, opposite Dai et al.
    same = [[("the same model, in plane:", "")],
            [("N. N. T. Nam and M. Koshino, PRB ", ""), ("96", "b"), (", 075311 (2017)", "")],
            [("S. Carr et al., PRB ", ""), ("98", "b"), (", 224102 (2018)", "")]]
    g += layer("in-plane models", "".join(text(CORNER["xl"], CORNER["top"] + CORNER["dy"] * j, r, SZ["cite"],
                                               color=C["cite"]) for j, r in enumerate(same)))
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


def mechanisms(n, name="mechanisms"):
    """why graphene on hBN bends, and twisted bilayers do not (CDB, Dec 8, third pass: remade; the boxes under their own
    columns, not centered on the slide). Left, graphene on hBN: the mismatch phi0 = eps r is undone by longitudinal
    shifts, Delta_g || g, with Delta(r) = sum_g Delta_g e^{i g.r} the stacking shift of the relaxation (u2 - u1 in plane,
    h0 grad hbar by bending). In plane the two layers are springs in series, E = 1/2 sum g^2 |Delta_g|^2 / K_par with
    K_par = sum_l 1/(lambda_l + 2 mu_l); bending gives Delta = h0 grad hbar (curl free, so longitudinal only),
    Delta_g = i h0 g hbar_g and E_b = 1/2 sum kappa_b g^2 |Delta_g|^2 / h0^2: both costs go as g^2, so their ratio
    h0^2/(kappa_b K_par) ~ 40 does not depend on g: the moiré period drops out. Right, twisted bilayer graphene: the
    twist phi0 = theta z x r needs transverse shifts (local twists), Delta_g perp g, which bending cannot give: twisted
    bilayers relax in plane, encapsulated or not, unless a free-standing bilayer buckles below theta_c (the next
    slides). CDB, Dec 8 (17:23): the boxes lower, apart from the bullets; the twisted bilayer's column wider and as far
    from the right edge as graphene on hBN is from the left one. CDB, Dec 8 (21:08): Delta and Delta_g defined;
    "(curl free)" in parentheses; the rows further apart; the line under the left box lower, and the caveat of the
    free-standing twisted bilayer under the right box; the relaxed map larger. CDB, Dec 9 (13:53): the right bullet
    says why, in the words of the column heading: a slope is curl free, so it cannot change the local twist, the only
    thing the twist's stacking force drives (div f = V_ij d_i phi0_j = 0: a symmetric Hessian against an antisymmetric
    gradient), and the stacking energy changes by int f . h0 grad hbar = 0 to first order in hbar; the gain is of second
    order, (h0^2/2) int d_i hbar V_ij d_j hbar < 0 where V curves down, and beats the bending cost only below theta_c.
    The caveat under the box accordingly: not "buckles by breaking moiré translations" (the moiré cell itself buckles
    below about 2.8 deg)."""
    from figures import TWIST_MORE, UNTWIST
    xL, cA, cB, xR, xd = 51.0, 29.0, 74.0, 127.0, 95.0        # graphene on hBN (its two columns); twisted bilayer; divider
                                                               # (CDB, Dec 8, 23:30 and Dec 9, 01:00: further left)
    yh, ys, yk, yi = 6.0, 10.6, 17.6, 21.0                    # headings, their lines, column headings, icons
    yb, dy, yk2 = 46.0, 6.6, 67.0                             # bullets, their spacing; the key boxes (Dec 9: 1 mm
                                                              # lower, for the right bullet's third line)
    fs, fb = SZ["label"], SZ["body"]                          # CDB, Dec 8: lines with math at the body size
    bul = lambda x, y, parts: mixed(x, y, ["•  "] + parts, fb)[0]
    g = layer("graphene on hBN",
              text(xL, yh, [("graphene on hBN", "b"), (": mismatch", "")], SZ["body"], anchor="middle")
              + mixed(xL, ys, [("$", r"\bm\phi_0=\epsilon\,\bm r"), ": longitudinal shifts, ",
                               ("$", r"\bm\Delta_{\bm g}\parallel\bm g")], fb, "middle")[0])
    xa = cA - 20.0
    g += layer("in-plane",
               text(cA, yk, [("in-plane", "b"), (": the layers slide", "")], fs, anchor="middle")
               + icon_shear(cA, yi + 5.6, w=36.0)
               + bul(xa, yb, [("$", r"\bm\Delta=\bm u_2-\bm u_1=\textstyle\sum_{\bm g}\bm\Delta_{\bm g}\,e^{i\bm g\cdot\bm r}")])
               + bul(xa, yb + dy, [("$", r"E_u=\tfrac12\textstyle\sum_{\bm g}g^2|\bm\Delta_{\bm g}|^2/K_\parallel")])
               + mixed(xa + textwidth("•  ", fb), yb + dy + 4.6,                 # CDB, Dec 9: K_par defines a
                       [("$", r"K_\parallel=\textstyle\sum_l(\lambda_l+2\mu_l)^{-1}")], fb)[0])  # symbol, no bullet
    if n >= 2:
        xb = cB - 19.0
        _, fh = figsize("tilt_bent_plain", 31.0)
        row = mixed(0, 0, ["•  ", ("$", r"\bm\Delta=h_0\nabla\bar h")], fb)[1]
        g += layer("bending",
                   text(cB, yk, [("bending", "b"), (": the bilayer tilts", "")], fs, anchor="middle")
                   + fig("tilt_bent_plain", cB, yi + (18.6 - fh) / 2, 31.0)
                   + bul(xb, yb, [("$", r"\bm\Delta=h_0\nabla\bar h")])
                   + text(xb + row + 3.0, yb, "(curl free)", fb)              # CDB, Dec 8 (21:08): apart, in parentheses
                   + bul(xb, yb + dy, [("$", r"E_h=\tfrac12\textstyle\sum_{\bm g}\kappa_b\,g^2|\bm\Delta_{\bm g}|^2/h_0^2")])
                   + mixed(xb + textwidth("•  ", fb), yb + dy + 4.6,                  # CDB, Dec 9: kappa_b under E_h,
                           [("$", r"\kappa_b=\textstyle\sum_l\kappa_l")], fb)[0])          # as K_par under E_u
        g += layer("ratio", keybox(xL, yk2, [("bending", "b"), (" is cheaper by ", ""), ("$", r"h_0^2/\kappa_bK_\parallel\sim40")])[0]
                   + mixed(xL, yk2 + 6.3, ["independent of the moiré period;  ", ("$", r"h_0\sim3"),
                                           " Å: interlayer distance"], SZ["label"], "middle")[0])   # CDB, Dec 9
    if n >= 3:
        ind = textwidth("•  ", fb)
        rows = [["bending gives only ", ("$", r"\bm\Delta=h_0\nabla\bar h"), ","],      # CDB, Dec 9 (13:53): why
                ["curl free: it cannot change the local twist"],                        # no first-order gain, in the
                ["(no energy gain to first order in ", ("$", r"\bar h"), ")"]]          # heading's words
        wb = ind + max(mixed(0, 0, r, fb)[1] for r in rows)
        xr = xR - wb / 2                                       # the bullet centered on the column, by its widest line
        right = (text(xR, yh, [("twisted bilayer graphene", "b"), (": twist", "")], SZ["body"], anchor="middle")
                 + mixed(xR, ys, [("$", r"\bm\phi_0=\theta\,\hat{\bm z}\times\bm r"), ": transverse shifts, ",
                                  ("$", r"\bm\Delta_{\bm g}\perp\bm g")], fb, "middle")[0]
                 + text(xR, yk, [("local twists", "b"), (": ", ""), ("AA twists more", "", TWIST_MORE), (", ", ""),
                                 ("AB/BA untwist", "", UNTWIST)], fs, anchor="middle")
                 + fig("twist_moire_relaxed_28", xR, yi + 0.6, 28.0)          # CDB, Dec 8 (23:30): the map and the
                 + bul(xr, yb + dy, rows[0])                                   # bullet lower, on the left's second row
                 + "".join(mixed(xr + ind, yb + dy + 4.2 * k, rows[k], fb)[0] for k in (1, 2))
                 + keybox(xR, yk2, [("twist", "b"), (": relaxes ", ""), ("in plane", "b")])[0]
                 + mixed(xR, yk2 + 6.3, ["free standing: buckles only below ", ("$", r"\theta_c")], SZ["label"],
                         "middle")[0])                         # CDB, Dec 8 (21:08): the caveat; Dec 9 (13:53): not
                                                               # "by breaking moiré translations"
        g += layer("twisted bilayer", right + line(xd, 4.0, xd, 74.0, color="#d0d0d0", sw=0.2))
        for parts, x in (([("$", r"\bm\phi_0=\theta\,\hat{\bm z}\times\bm r"), ": transverse shifts, ",
                           ("$", r"\bm\Delta_{\bm g}\perp\bm g")], xR),):
            w_ = mixed(0, 0, parts, fb)[1]
            assert x - w_ / 2 > xd + 1.0 and x + w_ / 2 < 153.0, (x - w_ / 2, x + w_ / 2)
        assert xr > xd + 1.0 and xr + wb < 153.0, (xr, xr + wb)
    save(f"{name}-{n}", g)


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
        g += (mixed(x0 + L + 1.2, y + bh / 2 + 0.75, [("$", vlab)], SZ["label"])[0] if vlab.startswith("\\")
              else text(x0 + L + 1.2, y + bh / 2 + 0.75, vlab, SZ["label"]))
    g += line(x0, y0, x0, y0 + h, sw=0.25)
    return g


TBG_COLOR = C["nitrogen"]                                   # CDB, Dec 8 (21:08): not red, the bars' "with bending"


def rms_plot(x0, y0, w, h):
    """the rms buckling of the lowest state against the twist angle, fixed box (Suspended-TBG, 18 shells): graphene
    on hBN bends at every angle (the mismatch drives it linearly); twisted bilayer graphene buckles only below
    theta_c ~ 3.6 deg, where its rms vanishes (as sqrt(theta_c - theta))"""
    import csv
    series = []
    for system, col, lab in (("ghbnsc", "#000000", "graphene on hBN"), ("tbg", TBG_COLOR, "twisted bilayer graphene")):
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
          f'font-size="{SZ["label"]}" text-anchor="middle">rms height (Å)</text>')        # CDB: rms of what
    g += text(x0 + w / 2, y0 + h + 6.4, "twist angle", SZ["label"], anchor="middle")
    rows = [r for r in csv.DictReader(open(DATA / "suspended" / "phases_tbg.csv")) if r["box"] == "fixed"]
    flat = min(float(r["theta"]) for r in rows if phase_of(r) == "flat")                 # where the rms vanishes:
    tc = (flat + max(float(r["theta"]) for r in rows if float(r["theta"]) < flat)) / 2    # ~3.6 deg (CDB, Dec 9)
    g += line(X(tc), Y(0.0), X(tc), Y(0.6), color=TBG_COLOR, sw=0.25, dash="0.7,0.5")     # CDB, Dec 8 (21:08): shorter,
    g += eq(r"\theta_c", X(tc), Y(0.6) - 1.3, SZ["label"], "bc", color=TBG_COLOR)[0]       # its label apart
    for k, (pts, col, lab) in enumerate(series):
        g += polyline([(X(t), Y(v)) for t, v in pts], color=col, sw=0.45)
        yl = Y(1.6 - 0.28 * k)                                        # a legend in the empty upper right (higher)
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
    size, top = 36.0, 15.6
    name = "map_ghbnsc_0.00_fixed"
    xm = cx[0] - size / 2 - 3.5                               # the map and its color bar, centered together
    vmax = meta[name]["vmax"]
    xc = xm + size / 2                                        # CDB, Dec 8 (17:23): centered on the map's frame
    left = (heads(xc, 6.4, [("graphene on hBN, ", "b"), ("$", r"\bm{\theta=0}")], "suspended, clamped edges")
            + map_tile(xm, top, size, name, meta)
            + hbar_colorbar(xm + size + 1.8, top, size, -vmax, vmax, [-2, -1, 0, 1, 2], r"\bar h\;(\text{\AA})")
            + mixed(xc, top + size + 4.6, ["average height: ", ("$", r"\sim5"), " Å peak to peak"], SZ["body"],
                    "middle")[0]
            + text(xc, top + size + 8.2, "dots: AA", SZ["small"], anchor="middle"))
    g = layer("map", left)
    right = (heads(cx[1], 6.4, "energy gain", "against the rigid flat bilayer (meV/cell)")
             + bars(cx[1] - 12.0, 12.6, 30.0, 12.0, [("in-plane only", -0.93, "#bdbdbd", r"\sim1"),
                                                     ("with bending", -4.56, C["slip"], r"\sim5")], 4.56, ""))
    g += layer("energy", right)
    if n >= 2:
        g += layer("amplitude", rms_plot(cx[1] - 18.0, 33.4, 40.0, 18.0))   # CDB, Dec 8: higher and taller
        g += layer("message", keybox(80, 68.2, [("graphene on hBN", "b"), (": bends at every angle;  ", ""), ("TBG", "b"),
                                                (": buckles only below a critical angle ", ""), ("$", r"\theta_c")])[0])
    save(f"buckled-{n}", g)


# ------------------------------------------------------------------ frame: free-standing moirés (after "buckled")
SUSP = FG / "suspended"                                     # maps and 3D views from tools/suspended_maps.py
PHASE = {"flat": ("flat", "#f0f0f0"), "bending": ("bending", "#c4c4c4"), "nematic": ("nematic", "#cdb8de"),
         "2x1": ("2×1", "#bcdcae", r"2{\times}1"), "sqrt3": ("√3×√3", "#79b273", r"\sqrt3{\times}\sqrt3"),
         "stripes": ("stripes", "#f2d39b")}
# CDB, Dec 8 (22:29): the cells in LaTeX (Noto Sans has no square root, so the text one came from a fallback font),
# at the label size inside the strips and legends; the patterns in Noto Sans


def phase_label(ph, x, y, size=SZ["small"], anchor="middle", yc=None):
    """the name of a phase at baseline y: a cell in LaTeX (at the label size), a pattern in text; returns (svg, width).
    yc: inside a strip, the cell one point smaller and its TeX box centered on yc (CDB, Dec 9: the square roots of
    sqrt3 x sqrt3 crowded the strip's top edge)"""
    lab = PHASE[ph]
    if len(lab) > 2:
        if yc is not None:
            g, w, _, _ = eq(lab[2], x, yc, SZ["small"], "c")
            return g, w
        return mixed(x, y, [("$", lab[2])], SZ["label"], anchor)
    return text(x, y, lab[0], size, anchor=anchor), textwidth(lab[0], size)
SYSNAME = {"ghbn": "graphene on hBN", "ghbnsc": "graphene on hBN", "tbg": "twisted bilayer graphene"}
BOXNAME = {"free": "free contraction", "iso": "isotropic contraction", "fixed": "fixed box"}
TMAX = 4.0


FLAT_A = 0.01      # A: a state is flat only where its buckling vanishes (CDB, Dec 9, 01:04: the study's own label uses
# rms < 0.1 A, which put theta_c at 3.475 deg, 0.13 deg below the angle where the TBG rms vanishes, and called graphene
# on hBN flat above 3.8 deg although it bends at every angle; the rms grows as sqrt(theta_c - theta), zero at 3.61 deg)


def phase_of(r):
    """the phase of one row of a phases_*.csv by the rule of Suspended-TBG.jl (classify), with flat = no buckling"""
    if float(r["rms_A"]) < FLAT_A:
        return "flat"
    if r["cell"] != "1x1":
        return r["cell"]
    return "nematic" if float(r["asym"]) > 0.05 else "bending"


def phase_rows(system):
    """the phases of studies/Suspended-TBG (tools/data/suspended), named by pattern rather than by cell: a state of the
    sqrt3 x sqrt3 cell whose largest K mode carries more than 80 % of the K-mode power (k_<system>.csv, from the saved
    states) is a stripe of period 1.5 L, not a sqrt3 x sqrt3 superlattice; flat only where the buckling vanishes"""
    import csv
    rows = list(csv.DictReader(open(DATA / "suspended" / f"phases_{system}.csv")))
    out = {(round(float(r["theta"]), 2), r["box"]): dict(r, phase=phase_of(r)) for r in rows}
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


def hatch(x, y, w, h, step=0.85, color="#a6a6a6", sw=0.14):
    """a rectangle hatched with lines at 45 degrees (rising to the right), drawn as segments inside it"""
    g = ""
    c = x + y + step / 2                                    # the lines x + y = c (SVG: y down)
    while c < x + w + y + h:
        x1, y1 = max(x, c - (y + h)), min(y + h, c - x)       # where the line enters (bottom or left side)
        x2, y2 = min(x + w, c - y), max(y, c - (x + w))       # where it leaves (top or right side)
        if x2 > x1:
            g += line(x1, y1, x2, y2, color=color, sw=sw)
        c += step
    return g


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
    if thetas[0] > 0:                                       # not computed below the first angle: hatched (CDB, Dec 8,
        g += hatch(X(0), y0, X(thetas[0] - 0.025) - X(0), h)  # 21:08: not white, which reads as flat)
    for ph, a, b in runs:
        g += rect(X(a), y0, X(b) - X(a), h, stroke="none", fill=PHASE[ph][1])
        lab, wl = phase_label(ph, (X(a) + X(b)) / 2, y0 + h / 2 + 0.36 * SZ["small"], yc=y0 + h / 2)
        if labels and X(b) - X(a) > wl + 2.0:
            g += lab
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
    r = max(0.42, 0.016 * size)                             # CDB, Dec 8: larger dots, with a thin white rim
    for ax, ay in m["aa"]:
        g += circle(x + (ax + w) * k, y + (w - ay) * k, r, "#000000", stroke="#ffffff", sw=0.12)
    return g + rect(x, y, size, size, sw=0.25 if border else 0.15, stroke=border or "#000000")


def hbar_colorbar(x, y, h, lo, hi, ticks, label, w=2.0, labels=None):
    """a vertical color bar of the h-bar maps (white at 0, red up, blue down: suspended_maps.diverging), from lo (bottom)
    to hi (top), as tall as the maps; ticks with their labels on the right, the label (LaTeX) above"""
    import matplotlib
    cm = matplotlib.colormaps["RdBu_r"]
    vmax = max(abs(lo), abs(hi))
    n, g = 64, ""
    for i in range(n):
        v = hi - (hi - lo) * (i + 0.5) / n
        r, gg, b, _ = cm(0.5 + 0.44 * v / vmax)
        col = "#%02x%02x%02x" % (round(255 * r), round(255 * gg), round(255 * b))
        g += f'<rect x="{x:.3f}" y="{y + h * i / n:.3f}" width="{w:.3f}" height="{h / n + 0.03:.3f}" fill="{col}"/>'
    g += rect(x, y, w, h, sw=0.15)
    Y = lambda v: y + h * (hi - v) / (hi - lo)
    for k, v in enumerate(ticks):
        g += line(x + w, Y(v), x + w + 0.6, Y(v), sw=0.15)
        g += eq(labels[k] if labels else f"{v:g}", x + w + 1.2, Y(v), SZ["small"], "w")[0]
    g += eq(label, x + w / 2, y - 2.0, SZ["label"], "bc")[0]
    return g


MAIN_BOX = "fixed"                                          # the box of the main slide (CDB, Dec 7: fixed, clamped)
TOP, MAPS_DY = 5.6, 33.8                                    # the titles; the maps' row below them (CDB, Dec 8: all lower)
CONFIG = {"fixed": {"ghbnsc": dict(theta3d=0.0, thetas=[0.0, 1.2, 2.0, 3.0], tmin=0.0),
                    "tbg": dict(theta3d=1.0, thetas=[0.6, 1.0, 2.0, 3.0], tmin=0.0)},
          "free": {"ghbnsc": dict(theta3d=0.0, thetas=[0.0, 0.6, 1.2, 3.0], tmin=0.0),   # TBG from 0.85 deg: below,
                   "tbg": dict(theta3d=1.0, thetas=[1.0, 2.0, 3.0, 3.5], tmin=0.85)}}  # the cell sets the amplitude


def suspended_column(cx, system, theta3d, thetas, top, box, tmin=0.0):
    """one system: a 3D view, h-bar maps at a few angles, and the phase strip (of the box) they point to"""
    from svgkit import image
    meta, data = map_meta(), phase_rows(system)
    g = text(cx, top, [(SYSNAME[system], "b")], SZ["body"], anchor="middle")
    d3 = 3.2                                                  # CDB, Dec 8 (17:23): the 3D view further from the title
    from PIL import Image as _I
    pic = SUSP / f"view3d_{system}_{theta3d:.2f}_{box}.png"
    pw, ph = _I.open(pic).size
    H3 = 25.0
    W3 = H3 * pw / ph
    g += image(cx - W3 / 2, top + d3, W3, H3, pic)
    g += text(cx - W3 / 2 - 0.5, top + d3 + 2.8, f"{theta3d:g}°", SZ["small"], anchor="end")
    ym, size, gap = top + MAPS_DY, 11.5, 4.8                  # CDB, Dec 8: the maps lower, apart from the 3D views
    x0 = cx - (len(thetas) * size + (len(thetas) - 1) * gap) / 2
    sw, sx0 = 64.0, cx - 32.0
    ys = ym + size + 9.2                                    # the strip
    for i, t in enumerate(thetas):
        name = f"map_{system}_{t:.2f}_{box}"
        x = x0 + i * (size + gap)
        ph = data[(round(t, 2), box)]["phase"]
        g += map_tile(x, ym, size, name, meta)
        g += text(x + size / 2, ym + size + 2.6, f"{t:g}°,  ±{meta[name]['vmax']:.1f} Å", SZ["small"], anchor="middle")
        xs_ = sx0 + sw * t / TMAX                            # CDB, Dec 8: one line, the strip names the phase
        g += polyline([(x + size / 2, ym + size + 3.4), (x + size / 2, ys - 1.6), (xs_, ys - 0.2)],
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
    g = layer("graphene on hBN", suspended_column(cx[0], "ghbnsc", top=TOP, box=box, **cfg["ghbnsc"]))
    g += layer("stacking energy colorbar", fig("energy_bar_22", 80, TOP + 8.6, 22))   # the 3D views' scale (CDB, Dec 8,
                                                                                    # 21:08: the talk's palette)
    if n >= 2:
        g += layer("twisted bilayer graphene", suspended_column(cx[1], "tbg", top=TOP, box=box, **cfg["tbg"]))
    ym = TOP + MAPS_DY                                        # the maps' row (suspended_column)
    g += layer("map colorbar", hbar_colorbar(79.0, ym, 11.5, -1, 1, [-1, 0, 1], r"\bar h", labels=["-", "0", "+"])
               + text(80.0, ym + 11.5 + 2.8, "dots: AA", SZ["small"], anchor="middle"))
    refs = [[("J. Wang and E. Tosatti, PNAS ", ""), ("121", "b"), (", e2418390121 (2024)", "")],
            [("S. Dai, Y. Xiang, and D. J. Srolovitz, Nano Lett. ", ""), ("16", "b"), (", 5923 (2016)", "")]]
    g += layer("related work", "".join(text(CORNER["x"], CORNER["bottom"] - CORNER["dy"] * (1 - j), r, SZ["cite"],
                                            anchor="end", color=C["cite"]) for j, r in enumerate(refs)))
    key = {"fixed": "fixed box (clamped)", "free": "free contraction", "iso": "isotropic contraction"}[box]
    g += layer("key", text(CORNER["xl"], CORNER["bottom"], key + ";  three moiré periods per map"
                           + (";  hatched: not computed" if n >= 2 else ""), SZ["small"]))   # CDB, Dec 9: with the hatch
    save(f"{name}-{n}", g)


def make_all():
    for k in (1, 2):                                        # only the builds of talk.tex
        environments(k)
        ghbn(k)
        pn(k)
        buckled(k)
        suspended(k)                                        # CDB, Dec 8: only the slides of the talk (free box: git history)
    for k in (1, 2, 3):
        fvk(k)
        normal(k)
        mechanisms(k)


if __name__ == "__main__":
    make_all()

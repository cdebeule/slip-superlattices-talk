"""slides_backup.py: backup slides. The local stacking of a bent bilayer, in detail (from the project derivation
interlayer_curved_substrate.tex), and the free-standing moirés for the three box conditions (MoireRelaxBuckling,
studies/Suspended-TBG)."""
import math

import numpy as np

from slides import FG, KEYH, cite, fig, save, terms
from slides2 import (BOXNAME, PHASE, SYSNAME, TMAX, angle_axis, map_meta, map_tile, phase_rows, phase_strip)
from svgkit import CORNER, C, SZ, arrow, circle, columns, eq, keybox, layer, line, mixed, polyline, rect, text, textwidth


def aligned(x, rows, size=SZ["body"], gap=1.6, bullets=True):
    """bullets with their labels in one column and their equations aligned in the next (CDB, Dec 8: align, bullets):
    rows = [(y, label parts or None, equation parts)]; a row without a label continues the one above. Returns
    (group, x of the equations)"""
    b = ["•  "] if bullets else []
    lw = max(mixed(0, 0, b + lab, size)[1] for _, lab, _ in rows if lab)
    xe = x + lw + gap
    g = ""
    for y, lab, parts in rows:
        if lab:
            g += mixed(x, y, b + lab, size)[0]
        g += mixed(xe, y, parts, size)[0]
    return g, xe



# ------------------------------------------------------------------ the local stacking of a bent bilayer
def facing_figure(x, y, R=46.0, D=9.0, half=0.36, k=7, shift=0.55, a0=-0.075, ra=0.6, sw=0.45, ls=SZ["label"]):
    """two concentric arcs (layer 1 inside, layer 2 outside, a distance D apart along the normal), atoms at equal
    spacing; layer 2 shifted along the arc by `shift` atom spacings, so that the atom of the same label r is not the one
    that faces X1(r) along the normal. (x, y): the top of the outer arc"""
    cx, cy = x, y + R + D                                    # the center of the arcs
    P = lambda r, a: (cx + r * math.sin(a), cy - r * math.cos(a))
    arc = lambda r, a0_, a1_: [P(r, a) for a in np.linspace(a0_, a1_, 60)]
    step = 2 * half / (k - 1)
    g = polyline(arc(R, -half - 0.05, half + 0.05), color=C["bottom"], sw=sw)
    g += polyline(arc(R + D, -half - 0.05, half + 0.05), color=C["top"], sw=sw)
    bot = [-half + i * step for i in range(k)]
    top = [a + shift * step for a in bot[:-1]]
    for a in bot:
        g += circle(*P(R, a), ra, C["bottom"])
    for a in top:
        g += circle(*P(R + D, a), ra, C["top"])
    ar = bot[k // 2 - 1]                                      # the atom r of layer 1
    X1, X2p, X2 = P(R, ar), P(R + D, ar), P(R + D, top[k // 2 - 1])
    f = sw / 0.45                                              # line widths scale with the arcs
    g += arrow(*X1, *X2p, sw=0.42 * f, head=1.4 * f)           # D n (CDB, Dec 8, 21:08: larger arrows)
    g += arrow(*X1, *X2, color="#7a7a7a", sw=0.36 * f, head=1.25 * f)  # Delta X between the atoms of the same label
    g += polyline(arc(R + D + 2.1 * f, ar, top[k // 2 - 1]), color=C["slip"], sw=0.35 * f)    # CDB, Dec 8: clear of
    for a in (ar, top[k // 2 - 1]):                                                          # the atom
        g += line(*P(R + D + 1.5 * f, a), *P(R + D + 2.7 * f, a), color=C["slip"], sw=0.35 * f)
    # tangent and normal at X1(r)
    t_ = (math.cos(ar), math.sin(ar))
    g += arrow(X1[0], X1[1], X1[0] + 6.5 * f * t_[0], X1[1] + 6.5 * f * t_[1], sw=0.36 * f, head=1.2 * f)
    lab = lambda s, px, py, anchor="c", color=None: eq(s, px, py, ls, anchor, color=color)[0]
    g += lab(r"\bm X^1(\bm r)", X1[0] - 1.2 * f, X1[1] + 3.0 * f, "e")
    g += lab(r"\bm X^2(\bm r')", X2p[0] - 1.8 * f, X2p[1] - 2.0 * f, "e")
    g += lab(r"\bm X^2(\bm r)", X2[0] + 1.2 * f, X2[1] - 2.4 * f, "w")
    g += lab(r"D\,\hat{\bm n}", (X1[0] + X2p[0]) / 2 - 1.2 * f, (X1[1] + X2p[1]) / 2, "e")
    g += lab(r"\Delta\bm X", (X1[0] + X2[0]) / 2 + 1.6 * f, (X1[1] + X2[1]) / 2 + 1.0 * f, "w", color="#7a7a7a")
    mid = (ar + top[k // 2 - 1]) / 2
    g += lab(r"\bm r-\bm r'", *P(R + D + 5.0 * f, mid), "c", color=C["slip"])   # CDB, Dec 8 (23:10): not sigma
    g += lab(r"\bm t", X1[0] + 7.6 * f * t_[0] + 0.6 * f, X1[1] + 7.6 * f * t_[1] + 1.2 * f, "w")
    g += lab(r"1", *P(R - 3.2 * f, -half), "c") + lab(r"2", *P(R + D + 3.0 * f, -half), "c")
    return g


def stacking_derivation():
    """CDB, Dec 7: a backup slide with the nitty-gritty of the local stacking of a bent bilayer, without boxes or bold
    (CDB, Dec 7, late). Atoms are labeled by their reference position r; the stacking is set by the atom of layer 2 that
    faces X1(r) along the normal. Splitting Delta X = X2(r) - X1(r) into normal and tangential parts gives
    D = n . Delta X and r - r' = sigma, so that phi = phi0 + w + (D/N) grad h; to second order in the slope,
    phi = phi0 + u2 - u1 + h0 grad hbar. CDB, Dec 8 (second pass): the steps as bullets with their equations aligned, the
    caption of the drawing on two lines, the slope written with hbar in the box (h1 and hbar differ at higher order)."""
    cx, cw = columns(2, gutter=6)
    fs = SZ["body"]
    g = layer("figure", facing_figure(cx[0] - 4.0, 14.6, R=72.0, D=14.0, half=0.33, ra=0.85, sw=0.6, ls=fs)
              + text(cx[0] - 4.0, 46.0, "local stacking: the atom of layer 2", fs, anchor="middle")   # CDB, Dec 8 (21:08):
              + mixed(cx[0] - 4.0, 50.0, ["on the normal through ", ("$", r"\bm X^1(\bm r)")], fs, "middle")[0])  # not "faces"
    rows = [                                                   # CDB, Dec 8 (third pass): the long equations split
        (7.4, ["atoms:"], [("$", r"\bm X^l(\bm r)=\big(\bm r+\bm u_l(\bm r),\,h_l(\bm r)\big)")]),
        (14.4, ["on the normal:"], [("$", r"\bm X^2(\bm r')=\bm X^1(\bm r)+D\,\hat{\bm n}")]),
        (19.6, None, ["normal ", ("$", r"\hat{\bm n}=(-\nabla h_1,1)/N")]),
        (26.8, ["expand:"], [("$", r"\bm X^2(\bm r')\simeq\bm X^2(\bm r)+(r'-r)^i\,\bm t_i")]),
        (32.0, None, ["tangents ", ("$", r"\bm t_i=\partial_i\bm X^2\simeq(\hat{\bm e}_i,\partial_ih_1)")]),   # CDB, Dec 8
        # (22:29): layer 2's tangents; dropping d_i u2 and d_i(h2 - h1), higher order, they have layer 1's slope
        (39.2, ["solve:"], [("$", r"D=[\Delta h-(\bm u_2-\bm u_1)\cdot\nabla h_1]/N")]),
        (45.0, None, [("$", r"\bm\phi=\bm\phi_0+\bm r-\bm r'=\bm\phi_0+\bm u_2-\bm u_1+(D/N)\,\nabla h_1")]),
    ]
    der, _ = aligned(79.0, rows, fs)
    dh = [("$", r"\Delta h=h_2-h_1")]                        # CDB, Dec 8: no "with" bullet; (23:38) the two
    der += (mixed(79.0, 53.4, dh, fs)[0]                       # definitions well apart (w = u2 - u1 is gone since
            + mixed(79.0 + mixed(0, 0, dh, fs)[1] + 10.0, 53.4,  # 23:10: the slide writes u2 - u1)
                    [("$", r"N=\sqrt{1+|\nabla h_1|^2}")], fs)[0])
    g += layer("derivation", der)
    from slides2 import eqbox_mixed                            # CDB, Dec 8: key equations boxed
    g += layer("second order",                                 # CDB, Dec 9: no box on the backups
               mixed(80, 66.0 + 0.36 * SZ["key"], ["to second order in the slope:   ",
                                      ("$", r"\bm\phi\simeq\bm\phi_0+\bm u_2-\bm u_1+h_0\nabla\bar h"), ",   ",
                                      ("$", r"D\simeq\Delta h-(\bm u_2-\bm u_1)\cdot\nabla\bar h-\tfrac12h_0|\nabla\bar h|^2")],
                     SZ["key"], "middle")[0])
    save("stacking", g)


def cost_derivation():
    """the steps behind 'why graphene on hBN bends' (slides2.mechanisms). CDB, Dec 8 (second pass): redone as one
    derivation, bullets with the equations aligned: the moiré force, the in-plane cost of a stacking shift for each layer
    (longitudinal and transverse), the two layers as springs in series at fixed Delta, and bending, whose shift
    h0 grad hbar is longitudinal only. Graphene on hBN: lambda + 2 mu = 21.45 and 17.44 eV/A^2, kappa_b = 1.46 + 1.29 eV,
    h0 = 3.4 A: h0^2/(kappa_b K_par) = 40.4. The transverse (shear) part is why twist moirés relax in plane, through mu
    alone (the pure-shear walls of CDB's PRB Letter)."""
    fs = SZ["body"]
    rows = [                                                   # CDB, Dec 8 (third pass): no box, the result as bullets
        (7.4, ["moiré force:"], [("$", r"\textstyle\int V(\bm\phi_0+\bm\Delta)\simeq\int V(\bm\phi_0)+\int\bm f\cdot\bm\Delta"),
                                 ",  ", ("$", r"\bm f=\partial V/\partial\bm\phi")]),
        (12.8, None, ["mismatch: ", ("$", r"\bm f_{\bm g}\parallel\bm g"), " (longitudinal);   twist: ",
                      ("$", r"\bm f_{\bm g}\perp\bm g"), " (transverse)"]),
        (20.6, ["in plane, layer ", ("$", "l"), ":"],
         [("$", r"\textstyle E_l=\frac12\sum_{\bm g}g^2\big[(\lambda_l+2\mu_l)|u^\parallel_{l,\bm g}|^2+\mu_l|u^\perp_{l,\bm g}|^2\big]")]),
        (28.8, ["fixed ", ("$", r"\bm\Delta=\bm u_2-\bm u_1"), ":"],
         [("$", r"\textstyle E_u=\frac12\sum_{\bm g}g^2\big[|\Delta^\parallel_{\bm g}|^2/K_\parallel+|\Delta^\perp_{\bm g}|^2/K_\perp\big]")]),
        (34.2, None, ["springs in series:  ", ("$", r"\textstyle K_\parallel=\sum_l(\lambda_l+2\mu_l)^{-1}"), ",  ",
                      ("$", r"\textstyle K_\perp=\sum_l\mu_l^{-1}")]),
        (42.0, ["bending:"], [("$", r"\textstyle E_h=\frac12\kappa_b\sum_{\bm g}g^4|\bar h_{\bm g}|^2"), ",  ",
                              ("$", r"\kappa_b=\kappa_1+\kappa_2")]),
        (47.4, None, [("$", r"\bm\Delta=h_0\nabla\bar h"), ", so ", ("$", r"\bm\Delta_{\bm g}=ih_0\,\bm g\,\bar h_{\bm g}"),
                      " is longitudinal:"]),
        (52.8, None, [("$", r"\textstyle E_h=\frac12\sum_{\bm g}\kappa_b\,g^2|\bm\Delta_{\bm g}|^2/h_0^2")]),
        (61.0, ["longitudinal shifts:"], ["bending is cheaper by ", ("$", r"h_0^2/\kappa_bK_\parallel\sim40"), " at every ",
                                          ("$", r"\bm g"), " (graphene on hBN)"]),
        (67.4, ["transverse shifts:"], ["bending cannot give them: twisted bilayers relax in plane, through ",
                                        ("$", r"\mu"), " alone"]),
    ]
    rows = [(8.2 + 1.035 * (y - 7.4), lab, parts) for y, lab, parts in rows]   # CDB, Dec 8 (17:23): lower, spread
    der, _ = aligned(10.0, rows, fs, gap=12.0)
    g = layer("derivation", der)
    save("cost", g)


def interlayer():
    """CDB, Dec 8: the interlayer tunneling of a bent bilayer with the corrected coefficients (checked against the
    lattice sums, Dec 7): alpha_1 without the 1/2, alpha_2 with the opposite sign, the hopping at a + phi + h0 z; an
    extension of the continuum model of Vafek and Kang (who keep the in-plane deformations and the local interlayer
    distance) to bent layers, not their model; their paper is cited in the header. For a hopping t(|r|),
    d_z t = (h0/|r|) t' and grad_y t = (y/|r|) t', so the tilt term (y.grad hbar) d_z t is h0 grad hbar . grad_y t, the
    first-order change of t when y = a + delta + phi is shifted by h0 grad hbar: the tunneling of the flat bilayer at
    the stacking phi + h0 grad hbar (the local stacking along the normal), so eta1 ~ gamma1 K h0/2 ~ 1 eV (CDB, Dec 9: eta, not tau, which also names the
    nearest-neighbor vectors; not alpha, the tilt angle).
    CDB, Dec 8 (23:38): "so cluttered and unclear": redone as B1, the steps named in one column and their equations
    aligned in the next, spread over the slide (no white space at the bottom), text and equations at the label size
    (6 and 7 pt), only the two boxes larger; no "Vafek and Kang's model" (the header cites them)."""
    from slides2 import eqbox_mixed
    fs, fb = SZ["label"], SZ["body"]
    x = 12.0
    lab = lambda t: [(t, "b")]
    rows = [
        (6.6, lab("tunneling"), [("$", r"T_{\sigma\sigma'}(\bm r)=\sum_{\bm a}e^{-i\bm K\cdot(\bm a+\bm\delta_{\sigma\sigma'})}\,"
                                        r"t\big(\bm y+[h_0+\bar h(\bm r+\tfrac{\bm y}2)-\bar h(\bm r-\tfrac{\bm y}2)]\hat{\bm z}\big)")]),
        (12.0, None, ["layers at ", ("$", r"\bar h\pm h_0/2"), ";  in-plane separation ",
                      ("$", r"\bm y=\bm a+\bm\delta_{\sigma\sigma'}+\bm\phi")]),
        (18.6, lab("small slopes"), [("$", r"t\simeq t_0+(\bm y\cdot\nabla\bar h)\,\partial_zt_0+\tfrac12(\bm y\cdot\nabla\bar h)^2\,"
                                           r"\partial_z^2t_0"), ",   ", ("$", r"t_0=t(\bm y+h_0\hat{\bm z})")]),
        (25.2, lab("Bernal"), [("$", r"\bm\phi=(a/\sqrt3)\,\hat{\bm y}"), "  (zigzag along ", ("$", "x"),
                               "), to second order in the slope:"]),
    ]
    yb = 33.0                                                  # the result, boxed
    tres = [("$", r"T_{\rm BA}\simeq\gamma_1+\eta_3|\nabla\bar h|^2"), ",    ",
            ("$", r"T_{\rm AA}\simeq i\eta_1(\partial_x\bar h+i\partial_y\bar h)+\eta_2(\partial_x\bar h-i\partial_y\bar h)^2")]
    _, _, bh1 = eqbox_mixed(80, yb, tres, fb, padx=4.0, pady=1.6)          # its height only: CDB, Dec 9, no box
    box1 = mixed(80, yb + 0.36 * fb, tres, fb, "middle")[0]                 # here, the last one stays
    y0 = yb + bh1 / 2 + 5.0                                    # the coefficients, in the equation column
    rows += [(y0, lab("with"), [("$", r"\eta_1=-\textstyle\sum_{\bm a}e^{-i\bm K\cdot\bm a}(\bm a+\bm\phi)_y\,"
                                       r"\partial_zt(\bm a+\bm\phi+h_0\hat{\bm z})\approx\gamma_1Kh_0/2\sim1"), " eV"]),
             (y0 + 5.0, None, [("$", r"\eta_2=-\tfrac12\textstyle\sum_{\bm a}e^{-i\bm K\cdot\bm a}\big[(\bm a+\bm\phi)_y\big]^2\,"
                                     r"\partial_z^2t(\bm a+\bm\phi+h_0\hat{\bm z})")]),
             (y0 + 10.0, None, [("$", r"\eta_3=\tfrac14\textstyle\sum_{\bm a}e^{-i\bm K\cdot(\bm a+\bm\delta_{\rm BA})}\,|\bm a|^2\,"
                                      r"\partial_z^2t(\bm a+h_0\hat{\bm z})"), ",   ", ("$", r"\gamma_1\approx0.4"), " eV"]),
             (y0 + 17.0, lab("first order"), [("$", r"(\bm y\cdot\nabla\bar h)\,\partial_zt=h_0\,\nabla\bar h\cdot\nabla_{\bm y}t"),
                                              "  for a hopping ", ("$", r"t(|\bm r|)"), ":  the change of ", ("$", "t"),
                                              " when ", ("$", r"\bm y"), " shifts by ", ("$", r"h_0\nabla\bar h")])]
    steps, xe = aligned(x, rows, fs, gap=4.0, bullets=False)
    g = layer("steps", steps) + layer("Bernal", box1)
    g += layer("first order", eqbox_mixed(80, y0 + 26.0, [("a slope shifts the stacking", "b"), ":  ",
                                                          ("$", r"T(\bm\phi)\;\to\;T(\bm\phi+h_0\nabla\bar h)")], fb,
                                          pady=1.6)[0])
    save("interlayer", g)


# ------------------------------------------------------------------ free-standing moirés: the three box conditions
ANGLES = {"ghbnsc": [0.0, 0.6, 1.2, 2.0, 3.0], "ghbn": [0.0, 1.2, 2.0, 3.0], "tbg": [0.6, 1.0, 2.0, 3.0, 3.5]}


PRETENSION = {"tbg": ["0.05 % pretension: ", ("$", r"2{\times}1"), " to 2.0°, ", ("$", r"\sqrt3{\times}\sqrt3"),
                      " to 2.4°, flat above"],
              "ghbnsc": ["0.05 % pretension: bending at every angle"]}    # the fixed box's row (its label says so);
# CDB, Dec 9: flat only where the buckling vanishes (slides2.FLAT_A), from tools/data/suspended/pretension


def suspended_backup(system):
    """the lowest state of the free-standing moiré for free and isotropic contraction and the fixed box: hbar maps at a
    few angles (each to its own extreme, framed in the color of its phase) and the phase against the twist angle"""
    meta, data = map_meta(), phase_rows(system)
    thetas = ANGLES[system]
    size, gap = 11.0, 2.2
    x0, y0, pitch = 30.0, 7.8, 15.4                            # CDB, Dec 8: the results a little higher
    sx0 = x0 + len(thetas) * (size + gap) + 6.0
    sw = 152.0 - sx0
    g = ""
    for j, t in enumerate(thetas):
        g += text(x0 + j * (size + gap) + size / 2, y0 - 1.4, f"{t:g}°", SZ["small"], anchor="middle")
    g += text(sx0 + sw / 2, y0 - 1.4, "lowest state against the twist angle", SZ["small"], anchor="middle")
    for i, box in enumerate(("free", "iso", "fixed")):
        y = y0 + i * pitch
        row = text(x0 - 2.0, y + size / 2 + 0.7, BOXNAME[box], SZ["label"], anchor="end")
        for j, t in enumerate(thetas):
            name = f"map_{system}_{t:.2f}_{box}"
            ph = data[(round(t, 2), box)]["phase"]
            xm = x0 + j * (size + gap)
            row += map_tile(xm, y, size, name, meta)
            row += rect(xm, y + size + 0.5, size, 1.1, stroke="none", fill=PHASE[ph][1])
            row += text(xm + size / 2, y + size + 3.7, f"±{meta[name]['vmax']:.1f} Å", SZ["cite"], anchor="middle")
        row += phase_strip(sx0, y + size / 2 - 1.7, sw, system, box, data=data)
        g += layer(BOXNAME[box], row)
    g += angle_axis(sx0, y0 + 2 * pitch + size / 2 + 1.7, sw)
    # legend of the phases that occur, and the hatched angles that were not computed (CDB, Dec 8, 21:08), in rows as
    # wide as the strips (CDB, Dec 8, 22:29: the cells in LaTeX make it longer)
    from slides2 import hatch, phase_label
    present = [p for p in PHASE if any(r["phase"] == p for r in data.values())]
    items = [(p, None) for p in present] + ([("hatch", "not computed")] if min(k[0] for k in data) > 0 else [])
    rows, cur, wcur = [], [], 0.0
    for p, lab in items:
        w_ = 4.0 + (textwidth(lab, SZ["small"]) if lab else phase_label(p, 0, 0)[1])
        if cur and wcur + w_ > sw:
            rows.append((cur, wcur - 3.2)); cur, wcur = [], 0.0
        cur.append((p, lab, w_)); wcur += w_ + 3.2
    rows.append((cur, wcur - 3.2))
    ly0 = y0 + 2 * pitch + size / 2 + 10.4                  # under the angle axis of the strips
    leg = ""
    xend = sx0 + sw / 2 + rows[0][1] / 2                    # the first row centered on the strips; the others end
    for r, (row, wrow) in enumerate(rows):                  # where it ends (CDB, Dec 8, 23:38: "computed" under "stripes")
        lx, ly = (sx0 + sw / 2 - wrow / 2 if r == 0 else xend - wrow), ly0 + 4.0 * r
        for p, lab, w_ in row:
            if lab:
                leg += hatch(lx, ly - 2.0, 3.0, 2.4, step=0.7) + rect(lx, ly - 2.0, 3.0, 2.4, sw=0.15)
                leg += text(lx + 4.0, ly, lab, SZ["small"])
            else:
                leg += rect(lx, ly - 2.0, 3.0, 2.4, sw=0.15, fill=PHASE[p][1]) + phase_label(p, lx + 4.0, ly, anchor="start")[0]
            lx += w_ + 3.2
    g += layer("legend", leg)
    from slides2 import hbar_colorbar                          # CDB, Dec 8 (17:27): the color bar of the main slide,
    g += layer("maps key", hbar_colorbar(11.0, 58.6, 11.0, -1, 1, [-1, 0, 1], r"\bar h", labels=["-", "0", "+"])  # each
               + text(12.0, 58.6 + 11.0 + 2.8, "dots: AA", SZ["small"], anchor="middle"))       # map to its own extreme;
    # the dots: the AA points of each relaxed state (CDB, Dec 8, 23:10; tools/aa_points.py)
    if system in PRETENSION:                                # the clamped box with a 0.05 % pretension (Dec 7)
        g += layer("pretension", mixed(sx0 + sw / 2, y0 + 2 * pitch + size / 2 - 3.4, PRETENSION[system], SZ["small"],
                                       "middle")[0])           # just above the fixed-box strip
    from slides2 import eqbox_mixed                            # CDB, Dec 8: key equation boxed, tighter wording
    g += layer("box conditions",
               mixed(80, 64.6 + 0.36 * SZ["body"], [("$", r"\bar f=\langle\nabla h\,\nabla h\rangle"), " costs  ",
                                      ("$", r"\frac{H_0}A=\frac{\lambda+\mu}8(\mathrm{tr}\,\bar f)^2+\frac\mu8\big|\bar f_{xx}"
                                            r"-\bar f_{yy}+2i\bar f_{xy}\big|^2"), "  per layer"], SZ["body"], "middle")[0]
               + text(80, 72.4, "the fixed box pays both terms, isotropic contraction the second, free contraction neither",
                      SZ["label"], anchor="middle"))
    save({"ghbnsc": "suspended-ghbn", "ghbn": "suspended-ghbn-moire"}.get(system, f"suspended-{system}"), g)


# CDB, Dec 8: "large supercells give larger and larger buckling". G/hBN at 1.2 deg with free edges, the lowest state in
# larger cells (/tmp/checks/free_cells.jl, output in tools/data/suspended/cells_check.txt): rms 2.47 A in 2x2 (C3
# symmetric, 147 ueV/cell below the moiré cell, the lowest of all cells tried) and 8.07 A in 3x1 (stripes, -130 ueV/cell);
# clamped: 0.73 A in every cell, no supercell gain
FREE_CELLS = [(r"1\times1", "rms_1x1"), (r"\sqrt3\times\sqrt3", "rms_sqrt3"), (r"2\times1", "rms_2x1"),
              (r"2\times2", 2.47), (r"3\times1", 8.07)]                 # the cells in LaTeX (CDB, Dec 8, 22:29)


def free_edges():
    """CDB, Dec 8: the nematic of graphene on hBN, kept as a backup (the draft of a slide after 17): G/hBN at 1.2 deg,
    the lowest state with clamped edges (C3-symmetric bending), with free edges in the moiré cell (the poster's
    nematic) and in the 2x1 cell (stripes with twice the period: a smectic, as it also breaks a moiré translation);
    C_3 in LaTeX, the box higher, and the message that the free-edge state depends on the cell (not physical)"""
    import csv
    from slides2 import PHASE, map_meta, map_tile
    meta = map_meta()
    rows = {(r["theta"], r["box"]): r for r in csv.DictReader(open(FG.parent / "tools" / "data" / "suspended" /
                                                                    "phases_ghbnsc.csv"))}
    fixed, free = rows[("1.20", "fixed")], rows[("1.20", "free")]
    e0 = float(fixed["E"])
    dE = [0.0, float(free["E_1x1"]) - e0, float(free["E_2x1"]) - e0]
    cx, cw = columns(3, gutter=8)
    size, top = 33.0, 12.6                                   # CDB, Dec 8 (22:29): the top line higher;
                                                             # (Dec 9) larger maps, into the box's room
    cols = [("clamped edges", "map_ghbnsc_1.20_fixed", ["bending (", ("$", "C_3"), ")"], "bending"),
            ("free edges, moiré cell", "map_ghbn_1.20_free", ["nematic"], "nematic"),
            ("free edges, 2×1 cell", "map_ghbnsc_1.20_free", ["smectic: stripes, period doubled"], "2x1")]
    heads = {2: [("free edges, ", "b"), ("$", r"\bm{2\times1}"), (" cell", "b")]}      # the cell in LaTeX
    g = layer("system", mixed(80, 4.8, ["graphene on hBN, ", ("$", r"\theta=1.2^\circ"),
                                        ": the lowest state for each edge condition"], SZ["body"], "middle")[0])
    for i, (head, name, phase, key) in enumerate(cols):
        x = cx[i] - size / 2
        s_ = (mixed(cx[i], top - 2.0, heads[i], SZ["body"], "middle")[0] if i in heads
              else text(cx[i], top - 2.0, [(head, "b")], SZ["body"], anchor="middle"))
        s_ += map_tile(x, top, size, name, meta)
        s_ += rect(x, top + size + 0.6, size, 1.3, stroke="none", fill=PHASE[key][1])
        s_ += mixed(cx[i], top + size + 5.4, phase + [f", ±{meta[name]['vmax']:.1f} Å"], SZ["label"], "middle")[0]
        de = ([("$", r"\Delta E=0"), " (reference)"] if i == 0
              else [("$", rf"\Delta E={dE[i]:+.2f}".replace("+", "{+}")), " meV/cell"])
        s_ += mixed(cx[i], top + size + 9.0, de, SZ["small"], "middle")[0]
        g += layer(head, s_)
    # CDB, Dec 9 (00:16): only what explains the panels: no box, two bullets (the cells' energies are in
    # cells_check.txt and the project notes: the lowest found, 2x2, is C3 symmetric with the period doubled)
    rms = [float(free[v]) if isinstance(v, str) else v for _, v in FREE_CELLS]
    notes = [["free edges: the lowest state changes with the cell (rms ", f"{rms[0]:.1f}", " Å in the moiré cell, up to ",
              f"{max(rms):.1f}", " Å in ", ("$", r"3\times1"), "), so it is not physical"],
             [f"clamped edges: the same state in every cell ({float(fixed['rms_A']):.1f} Å rms)"]]
    w = max(mixed(0, 0, ["•  "] + n, SZ["body"])[1] for n in notes)
    g += layer("notes", "".join(mixed(80 - w / 2, 62.4 + 5.2 * k, ["•  "] + n, SZ["body"])[0] for k, n in enumerate(notes)))
    g += layer("key", text(CORNER["x"], CORNER["top"], "dots: AA", SZ["small"], anchor="end"))
    save("free-edges", g)


def energetics():
    """the energetics of the free-standing moirés (CDB, Dec 7: is the 2x1 really much more stable?), in the style of
    the NCKU poster's lower panels: figures/suspended/energetics.svg from tools/energetics_figure.py. CDB, Dec 8 (22:29):
    the notes back under the figure (they had been cut to one box): what is plotted, and what larger cells do
    (tools/data/suspended/cells_check.txt: with the fixed box, 2x2, 3x1 and 4x1 give the state of the 2x1 cell or a
    higher one; with free or isotropic contraction they give lower states still, e.g. TBG 0.6 deg isotropic, 4x1
    -16.1 against 2x1 -10.5 ueV/cell; G/hBN 1.2 deg isotropic, 2x2 -512 against sqrt3 -191 ueV/cell)"""
    import energetics_figure as ef
    g = layer("energetics", fig("suspended/energetics", 80, 1.8, ef.SIZES["width_mm"]))
    fs = SZ["label"]
    notes = [["energy: lowest state in the ", ("$", r"2\times1"), " or ", ("$", r"\sqrt3\times\sqrt3"),
              " supercell minus that in the moiré cell, for each box"],
             ["rms of the average height: the lowest state of the three cells (solid), the moiré cell alone (dotted)"],
             [("fixed box", "b"), ": larger cells (", ("$", r"2\times2,\ 3\times1,\ 4\times1"), ") give the ",
              ("$", r"2\times1"), " state or a higher one, so its states are physical"],
             [("free or isotropic contraction", "b"), ": larger cells give lower states still; they depend on the cell"]]
    g += layer("notes", "".join(mixed(14.0, 58.6 + 4.6 * k, ["•  "] + n, fs)[0] for k, n in enumerate(notes)))
    save("energetics", g)


# ------------------------------------------------------------------ Peierls-Nabarro or Frenkel-Kontorova
def pn_schematic(x0, y0, w=104.0, ell=6.0, s=4.0):
    """two crystals across a slip plane: the top row is displaced by u(x) = (2a/pi) arctan exp(x/ell) relative to the
    bottom row, in registry far left and far right (one spacing apart) and out of registry in a wall of width ~ell; the
    top atoms are colored by the stacking energy (Peierls and Nabarro's misfit energy), guides join each bottom atom to
    the top row"""
    from svgkit import energy_color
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
    g += text(x0 - w / 2 - 3.0, yb + 1.6, "circles: atoms", SZ["small"], anchor="end")       # CDB, Dec 8: what the
    g += text(x0 - w / 2 - 3.0, yb + 3.8, "color: stacking energy", SZ["small"], anchor="end")  # dots and colors are
    g += text(x0 - w / 2, yt - 6.2 + 0.7, "registry", SZ["small"]) + text(x0 + w / 2, yt - 6.2 + 0.7, "registry", SZ["small"],
                                                                         anchor="end")
    return g


def models():
    """CDB, Dec 8: the name of the model, as a backup (the main talk keeps one slide, the moiré as a generalized
    Peierls-Nabarro problem). Peierls-Nabarro: two elastic bodies that both relax, coupled by the misfit energy of
    their relative slip (for bilayers: two elastic layers and the stacking energy, the generalized Peierls-Nabarro model
    of Dai, Xiang and Srolovitz, PRB 93, 085410 (2016), who replace the half-crystals by membranes and call the 1D
    soliton model of Alden et al. "Frenkel-Kontorova-like"). Frenkel-Kontorova: a discrete chain in a rigid periodic potential; its continuum limit
    is the same sine-Gordon wall as for layers with local elasticity. Both fit, for different questions: the bilayer has
    two relaxing layers (Peierls-Nabarro), its walls are much wider than a (continuum)."""
    g = layer("schematic", pn_schematic(80, 20.0))
    e, bounds, ew = terms([r"E[u]=\int\!dx\,\Big[", r"\tfrac K2\,(\partial_xu)^2", r"+", r"V(u)", r"\Big]"], 80, 37.0,
                          SZ["key"])
    # "stacking energy", the moiré name of Peierls and Nabarro's misfit energy (the energy of the disregistry across the
    # slip plane, the generalized stacking-fault energy)
    # CDB, Dec 8 (23:38): arrows from the words to their terms, not (1) and (2)
    x1, x3 = (bounds[1][0] + bounds[1][1]) / 2, (bounds[3][0] + bounds[3][1]) / 2
    ya, yl = 41.4, 45.6                                       # the arrow heads (under the terms), the words' baseline
    words = (text(x1 - 7.0, yl, "elasticity spreads the slip", SZ["label"], anchor="end")
             + arrow(x1 - 6.4, yl - 2.0, x1 - 0.8, ya, sw=0.25, head=0.9)
             + text(x3 + 7.0, yl, "the stacking energy restores registry", SZ["label"])
             + arrow(x3 + 6.4, yl - 2.0, x3 + 0.8, ya, sw=0.25, head=0.9))
    g += layer("energy", e + words
               + mixed(80, 51.6, ["layers (local elasticity): the sine-Gordon wall  ",       # CDB, Dec 9: named
                                  ("$", r"u(x)=\tfrac{2a}\pi\arctan e^{x/\ell}"), ",   ",
                                  ("$", r"\ell=\sqrt{K/V''}")], SZ["body"], "middle")[0])
    cols = [("Peierls–Nabarro", 28.0, [["two elastic bodies, both relax"], ["coupled by the stacking energy of their slip"]]),
            ("Frenkel–Kontorova", 86.0, [["a discrete chain in a rigid periodic potential"],    # CDB, 23:39: not "continuum
                                         ["for ", ("$", r"\ell\gg a"), ": the same sine-Gordon wall"]])]   # limit"
    for head, x, rows in cols:                                # CDB, Dec 8: heading and bullets on one left edge, the
        g += layer(head, text(x, 56.8, [(head, "b")], SZ["body"])  # blocks under the schematic's ends
                   + "".join(mixed(x, 60.8 + 3.8 * j, ["•  "] + r, SZ["label"])[0] for j, r in enumerate(rows)))
    g += layer("message", mixed(80, 70.8 + 0.36 * SZ["key"], [("moiré bilayers", "b"), (": both layers relax", ""),
                                                             ("$", r"\;\rightarrow\;"),
                                            ("generalized Peierls–Nabarro;  ", ""),   # the arrow in LaTeX: not in Noto Sans
                                            ("$", r"\ell\sim6"), " nm ", ("$", r"\gg a"), ": continuum"], SZ["key"],
                                "middle")[0])
    refs = [[("R. Peierls, Proc. Phys. Soc. ", ""), ("52", "b"), (", 34 (1940); F. R. N. Nabarro, Proc. Phys. Soc. ", ""),
             ("59", "b"), (", 256 (1947)", "")],                 # CDB, Dec 8: Peierls and Nabarro on one line
            [("Ya. I. Frenkel and T. A. Kontorova, Zh. Eksp. Teor. Fiz. ", ""), ("8", "b"), (", 1340 (1938)", "")],
            [("S. Dai, Y. Xiang, and D. J. Srolovitz, PRB ", ""), ("93", "b"), (", 085410 (2016)", "")]]
    g += layer("references", "".join(text(CORNER["x"], CORNER["top"] + CORNER["dy"] * j, r, SZ["cite"], anchor="end",
                                          color=C["cite"]) for j, r in enumerate(refs)))
    save("models", g)


def pn_dislocation():
    """CDB, Dec 9 (14:14): a backup with only the sketch of the classical Peierls-Nabarro dislocation (tools/pn_sketch.py:
    the elastic half-crystals, the glide plane, the disregistry), drawn at the slide's size with the body's text (7 pt,
    math 8 pt), centered in the frame; Peierls and Nabarro in the corner, as on the models slide"""
    from pn_sketch import sketch
    from svgkit import BODY_H
    k, fl = 1.6, SZ["body"]
    _, (l, t, r, b) = sketch(0.0, 0.0, k=k, fl=fl)          # the extent, then centered
    body, _ = sketch(80.0 - (r + l) / 2, BODY_H / 2 - (b + t) / 2, k=k, fl=fl)
    ref = [("R. Peierls, Proc. Phys. Soc. ", ""), ("52", "b"), (", 34 (1940); F. R. N. Nabarro, Proc. Phys. Soc. ", ""),
           ("59", "b"), (", 256 (1947)", "")]
    g = layer("sketch", body) + layer("references", text(CORNER["x"], CORNER["top"], ref, SZ["cite"], anchor="end",
                                                         color=C["cite"]))
    save("pn-dislocation", g)


def make_all():
    stacking_derivation()
    cost_derivation()
    interlayer()
    suspended_backup("ghbnsc")
    suspended_backup("ghbn")                                # the moiré cell alone, as on the poster: the nematic phase
    free_edges()
    suspended_backup("tbg")
    energetics()
    models()                                                # CDB, Dec 8: the classic Peierls-Nabarro slide
    pn_dislocation()                                        # CDB, Dec 9 (14:14): its sketch alone, the last backup


if __name__ == "__main__":
    make_all()

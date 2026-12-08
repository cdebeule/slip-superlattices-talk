"""slides_backup.py: backup slides. The local stacking of a bent bilayer, in detail (from the project derivation
interlayer_curved_substrate.tex), and the free-standing moirés for the three box conditions (MoireRelaxBuckling,
studies/Suspended-TBG)."""
import math

import numpy as np

from slides import FG, KEYH, cite, fig, save, terms
from slides2 import (BOXNAME, PHASE, SYSNAME, TMAX, angle_axis, map_meta, map_tile, phase_rows, phase_strip)
from svgkit import C, SZ, arrow, circle, columns, eq, keybox, layer, line, mixed, polyline, rect, text, textwidth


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
    g += arrow(*X1, *X2p, sw=0.3 * f, head=1.0 * f)            # D n
    g += arrow(*X1, *X2, color="#7a7a7a", sw=0.25 * f, head=0.9 * f)   # Delta X between the atoms of the same label
    g += polyline(arc(R + D + 1.3 * f, ar, top[k // 2 - 1]), color=C["slip"], sw=0.35 * f)
    for a in (ar, top[k // 2 - 1]):
        g += line(*P(R + D + 0.8 * f, a), *P(R + D + 1.8 * f, a), color=C["slip"], sw=0.35 * f)
    # tangent and normal at X1(r)
    t_ = (math.cos(ar), math.sin(ar))
    g += arrow(X1[0], X1[1], X1[0] + 6.5 * f * t_[0], X1[1] + 6.5 * f * t_[1], sw=0.25 * f, head=0.8 * f)
    lab = lambda s, px, py, anchor="c", color=None: eq(s, px, py, ls, anchor, color=color)[0]
    g += lab(r"\bm X^1(\bm r)", X1[0] - 1.2 * f, X1[1] + 3.0 * f, "e")
    g += lab(r"\bm X^2(\bm r')", X2p[0] - 1.8 * f, X2p[1] - 2.0 * f, "e")
    g += lab(r"\bm X^2(\bm r)", X2[0] + 1.2 * f, X2[1] - 2.4 * f, "w")
    g += lab(r"D\,\hat{\bm n}", (X1[0] + X2p[0]) / 2 - 1.2 * f, (X1[1] + X2p[1]) / 2, "e")
    g += lab(r"\Delta\bm X", (X1[0] + X2[0]) / 2 + 1.6 * f, (X1[1] + X2[1]) / 2 + 1.0 * f, "w", color="#7a7a7a")
    mid = (ar + top[k // 2 - 1]) / 2
    g += lab(r"\bm\sigma", *P(R + D + 4.4 * f, mid), "c", color=C["slip"])
    g += lab(r"\bm t", X1[0] + 7.6 * f * t_[0] + 0.6 * f, X1[1] + 7.6 * f * t_[1] + 1.2 * f, "w")
    g += lab(r"1", *P(R - 3.2 * f, -half), "c") + lab(r"2", *P(R + D + 3.0 * f, -half), "c")
    return g


def stacking_derivation():
    """CDB, Dec 7: a backup slide with the nitty-gritty of the local stacking of a bent bilayer, without boxes or bold
    (CDB, Dec 7, late). Atoms are labeled by their reference position r; the stacking is set by the atom of layer 2 that
    faces X1(r) along the normal. Splitting Delta X = X2(r) - X1(r) into normal and tangential parts gives
    D = n . Delta X and r - r' = sigma, so that phi = phi0 + w + (D/N) grad h; to second order in the slope,
    phi = phi0 + u2 - u1 + h0 grad hbar."""
    cx, cw = columns(2, gutter=6)
    fs = 2.6                                                     # CDB, Dec 8: larger, over the full height
    g = layer("figure", facing_figure(cx[0] - 2.0, 16.0, R=72.0, D=14.0, half=0.33, ra=0.85, sw=0.6, ls=fs)
              + mixed(cx[0] - 2.0, 44.6, ["the stacking is set by the atom that faces ", ("$", r"\bm X^1(\bm r)"),
                                          " along the normal"], SZ["body"], "middle")[0])
    x0 = cx[1] - cw / 2 - 2.0
    rows = [
        (10.0, ["atoms: ", ("$", r"\bm X^l(\bm r)=\big(\bm r+\bm u_l(\bm r),\,h_l(\bm r)\big)")]),
        (19.5, ["facing atom: ", ("$", r"\bm X^2(\bm r')=\bm X^1(\bm r)+D\,\hat{\bm n}"), ",  ",
                ("$", r"\hat{\bm n}=(-\nabla h_1,1)/N")]),
        (29.0, ["expand: ", ("$", r"\bm X^2(\bm r')\simeq\bm X^2(\bm r)+(r'-r)^i\,\bm t_i"), ",  ",
                ("$", r"\bm t_i=(\hat{\bm e}_i,\partial_ih_1)")]),
        (40.0, [("$", r"D=\frac{\Delta h-\bm w\cdot\nabla h_1}{N}"), ",   ",
                ("$", r"\bm\phi=\bm\phi_0+\bm r-\bm r'=\bm\phi_0+\bm w+\frac{D}{N}\nabla h_1")]),
        (50.0, [("$", r"\bm w=\bm u_2-\bm u_1"), ",  ", ("$", r"\Delta h=h_2-h_1"), ",  ",
                ("$", r"N=\sqrt{1+|\nabla h_1|^2}")]),
    ]
    g += layer("derivation", "".join(mixed(x0, y, parts, SZ["body"])[0] for y, parts in rows))
    from slides2 import eqbox_mixed                            # CDB, Dec 8: key equations boxed
    g += layer("second order",
               eqbox_mixed(80, 63.6, ["to second order in the slope:   ",
                                      ("$", r"\bm\phi\simeq\bm\phi_0+\bm u_2-\bm u_1+h_0\nabla\bar h"), ",   ",
                                      ("$", r"D\simeq\Delta h-\bm w\cdot\nabla h-\tfrac12h_0|\nabla h|^2")])[0])
    save("stacking", g)


def cost_derivation():
    """the steps behind 'two ways to fix the stacking' (slides2.mechanisms), as plain lines (CDB, Dec 7: the main slide
    keeps only the results; Dec 8: larger, in two columns, in-plane and bending, over the full height). Graphene on hBN:
    lambda + 2 mu = 21.45 and 17.44 eV/A^2, kappa_b = 1.46 + 1.29 eV, h0 = 3.4 A: h0^2/(kappa_b K_par) = 40.4."""
    cx, cw = columns(2, gutter=8)
    fs = 2.5
    g = layer("moire force", mixed(80, 7.0, ["near the rigid stacking, ", ("$", r"\bm\phi=\bm\phi_0+\bm\Delta"), ":   ",
                                             ("$", r"\textstyle\int V(\bm\phi)\simeq\int V(\bm\phi_0)+\int\bm f\cdot\bm\Delta"),
                                             ",   moiré force ", ("$", r"\bm f=\partial V/\partial\bm\phi")], fs, "middle")[0])
    left = [(18.0, ["in-plane, each layer (longitudinal):"]),
            (26.0, [("$", r"\textstyle E_l=\frac12(\lambda_l+2\mu_l)\sum_{\bm g}g^2|\bm u_{l,\bm g}|^2")]),
            (35.0, ["at fixed ", ("$", r"\bm\Delta=\bm u_2-\bm u_1"), ", minimize over ", ("$", r"\bm u_1+\bm u_2"), ":"]),
            (43.0, [("$", r"\textstyle E=\frac12\sum_{\bm g}g^2|\bm\Delta_{\bm g}|^2/K_\parallel"), ",   ",
                    ("$", r"\textstyle K_\parallel=\sum_l(\lambda_l+2\mu_l)^{-1}")])]
    right = [(18.0, ["bending:"]),
             (26.0, [("$", r"\textstyle E_b=\frac12\kappa_b\sum_{\bm g}g^4|\bar h_{\bm g}|^2"), ",   ",
                     ("$", r"\kappa_b=\kappa_1+\kappa_2")]),
             (35.0, [("$", r"\bm\Delta=h_0\nabla\bar h"), "  ⇒  ", ("$", r"\bm\Delta_{\bm g}=ih_0\,\bm g\,\bar h_{\bm g}"),
                     "  (longitudinal), so"]),
             (43.0, [("$", r"\textstyle E_b=\frac12\sum_{\bm g}\kappa_b\,g^2|\bm\Delta_{\bm g}|^2/h_0^2")])]
    g += layer("in-plane", "".join(mixed(cx[0], y, parts, fs, "middle")[0] for y, parts in left))
    g += layer("bending", "".join(mixed(cx[1], y, parts, fs, "middle")[0] for y, parts in right))
    from slides2 import eqbox_mixed
    g += layer("ratio", eqbox_mixed(80, 54.6, ["ratio, the same for every ", ("$", r"\bm g"), ":   ",
                                               ("$", r"h_0^2/\kappa_bK_\parallel\sim40"), "   (graphene on hBN)"])[0]
               + mixed(80, 61.0, [("$", r"\lambda+2\mu\sim20"), " eV/Å² per layer,  ", ("$", r"\kappa_b\sim3"), " eV,  ",
                                  ("$", r"h_0\sim0.3"), " nm"], SZ["label"], "middle")[0])
    g += layer("twisted bilayer", mixed(80, 68.4, ["twisted bilayer graphene: ", ("$", r"\bm\phi_0=\theta\,\hat{\bm z}\times\bm r"),
                                                   " relaxes by local twists, ", ("$", r"\bm\Delta_{\bm g}\perp\bm g"),
                                                   ", which the curl-free ", ("$", r"h_0\nabla\bar h"), " cannot give"],
                                        fs, "middle")[0])
    save("cost", g)


def interlayer():
    """CDB, Dec 8: the interlayer tunneling of a bent bilayer with the corrected coefficients (checked against the
    lattice sums, Dec 7): alpha_1 without the 1/2, alpha_2 with the opposite sign, the hopping at a + phi + d z. Key
    equations boxed; spread over the slide; Vafek and Kang cited in the corner, without an equation number."""
    from slides2 import eqbox_mixed
    fs = 2.5
    g = layer("setup", mixed(80, 7.4, ["pure out-of-plane: layers at ", ("$", r"h\pm d/2"), ", in-plane separation ",
                                       ("$", r"\bm y=\bm a+\bm\delta_{\sigma\sigma'}+\bm\phi")], fs, "middle")[0]
              + mixed(80, 15.6, [("$", r"T_{\sigma\sigma'}(\bm r)=\sum_{\bm a}e^{-i\bm K\cdot(\bm a+\bm\delta_{\sigma\sigma'})}\,"
                                        r"t\big(\bm y+[d+h(\bm r+\tfrac{\bm y}2)-h(\bm r-\tfrac{\bm y}2)]\hat{\bm z}\big)")],
                      fs, "middle")[0]
              + mixed(80, 23.6, ["expand: ", ("$", r"t\simeq t_0+(\bm y\cdot\nabla h)\,\partial_zt_0+\tfrac12(\bm y\cdot\nabla h)^2\,"
                                                     r"\partial_z^2t_0"), ",  ", ("$", r"t_0=t(\bm y+d\hat{\bm z})")],
                      fs, "middle")[0])
    g += layer("Bernal", mixed(80, 31.6, ["Bernal ", ("$", r"\bm\phi=a_0\hat{\bm y}"), " (zigzag along ", ("$", "x"), ", ",
                                          ("$", r"T_{\rm BA}"), " the dimer), to second order:"], fs, "middle")[0]
               + eqbox_mixed(80, 38.6, [("$", r"T_{\rm BA}\simeq\gamma_1+\alpha_3|\nabla h|^2"), ",    ",
                                        ("$", r"T_{\rm AA}\simeq i\alpha_1(\partial_xh+i\partial_yh)+\alpha_2(\partial_xh-i\partial_yh)^2")])[0])
    g += layer("coefficients",
               mixed(80, 48.0, [("$", r"\alpha_1=-\sum_{\bm a}e^{-i\bm K\cdot\bm a}(\bm a+\bm\phi)_y\,\partial_zt(\bm a+\bm\phi+d\hat{\bm z})"),
                                ",    ", ("$", r"\alpha_2=-\frac12\sum_{\bm a}e^{-i\bm K\cdot\bm a}\big[(\bm a+\bm\phi)_y\big]^2\,"
                                               r"\partial_z^2t(\bm a+\bm\phi+d\hat{\bm z})")], fs, "middle")[0]
               + mixed(80, 56.0, [("$", r"\alpha_3=\frac14\sum_{\bm a}e^{-i\bm K\cdot(\bm a+\bm\delta_{\rm BA})}\,a^2\,"
                                        r"\partial_z^2t(\bm a+d\hat{\bm z})")], fs, "middle")[0])
    g += layer("first order",
               eqbox_mixed(80, 64.4, ["isotropic hopping, first order:  ",
                                      ("$", r"(\bm y\cdot\nabla h)\,\partial_zt=d\,(\nabla h\cdot\nabla_{\bm y})\,t"), "  ⇒  ",
                                      ("$", r"T(\bm\phi)\to T(\bm\phi+d\nabla h)")])[0]
               + text(152.0, 71.8, [("O. Vafek and J. Kang, PRB ", ""), ("107", "b"), (", 075123 (2023)", "")], SZ["cite"],
                      anchor="end", color=C["cite"]))
    save("interlayer", g)


# ------------------------------------------------------------------ free-standing moirés: the three box conditions
ANGLES = {"ghbnsc": [0.0, 0.6, 1.2, 2.0, 3.0], "ghbn": [0.0, 1.2, 2.0, 3.0], "tbg": [0.6, 1.0, 2.0, 3.0, 3.5]}


PRETENSION = {"tbg": "0.05 % pretension (fixed box): 2×1 to 2.0°, √3×√3 to 2.35°, flat above",
              "ghbnsc": "0.05 % pretension (fixed box): bending to 3.5°"}


def suspended_backup(system):
    """the lowest state of the free-standing moiré for free and isotropic contraction and the fixed box: hbar maps at a
    few angles (each to its own extreme, framed in the color of its phase) and the phase against the twist angle"""
    meta, data = map_meta(), phase_rows(system)
    thetas = ANGLES[system]
    size, gap = 11.0, 2.2
    x0, y0, pitch = 30.0, 9.0, 15.4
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
    # legend of the phases that occur
    present = [p for p in PHASE if any(r["phase"] == p for r in data.values())]
    lx, ly, leg = 0.0, 0.0, ""
    for p in present:
        leg += rect(lx, ly - 2.0, 3.0, 2.4, sw=0.15, fill=PHASE[p][1]) + text(lx + 4.0, ly, PHASE[p][0], SZ["small"])
        lx += 4.0 + textwidth(PHASE[p][0], SZ["small"]) + 4.0
    ly0 = y0 + 2 * pitch + size / 2 + 10.4                  # under the angle axis of the strips
    g += layer("legend", f'<g transform="translate({sx0 + sw / 2 - (lx - 4.0) / 2:.3f},{ly0:.3f})">{leg}</g>')
    if system in PRETENSION:                                # the clamped box with a 0.05 % pretension (Dec 7)
        g += layer("pretension", text(sx0 + sw / 2, y0 + 2 * pitch + size / 2 - 3.4, PRETENSION[system], SZ["small"],
                                      anchor="middle"))         # just above the fixed-box strip
    from slides2 import eqbox_mixed                            # CDB, Dec 8: key equation boxed, tighter wording
    g += layer("box conditions",
               eqbox_mixed(80, 63.0, [("$", r"\bar f=\langle\nabla h\,\nabla h\rangle"), " costs  ",
                                      ("$", r"\frac{H_0}A=\frac{\lambda+\mu}8(\mathrm{tr}\,\bar f)^2+\frac\mu8\big|\bar f_{xx}"
                                            r"-\bar f_{yy}+2i\bar f_{xy}\big|^2"), "  per layer"], SZ["body"])[0]
               + text(80, 68.8, "fixed box: both terms, the same state in every cell;  isotropic: the second;  free: neither "
                                "(these two depend on the cell: not physical)", SZ["small"], anchor="middle")
               + mixed(80, 71.6, ["maps: ", ("$", r"\bar h"), ", red up, blue down;  dots: AA"], SZ["small"], "middle")[0])
    save({"ghbnsc": "suspended-ghbn", "ghbn": "suspended-ghbn-moire"}.get(system, f"suspended-{system}"), g)


# CDB, Dec 8: "large supercells give larger and larger buckling". G/hBN at 1.2 deg with free edges, the lowest state in
# larger cells (/tmp/checks/free_cells.jl, output in tools/data/suspended/cells_check.txt): rms 2.47 A in 2x2 (C3
# symmetric, 147 ueV/cell below the moiré cell, the lowest of all cells tried) and 8.07 A in 3x1 (stripes, -130 ueV/cell);
# clamped: 0.73 A in every cell, no supercell gain
FREE_CELLS = [("1×1", "rms_1x1"), ("√3×√3", "rms_sqrt3"), ("2×1", "rms_2x1"), ("2×2", 2.47), ("3×1", 8.07)]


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
    size, top = 31.0, 12.0
    cols = [("clamped edges", "map_ghbnsc_1.20_fixed", ["bending (", ("$", "C_3"), ")"], "bending"),
            ("free edges, moiré cell", "map_ghbn_1.20_free", ["nematic"], "nematic"),
            ("free edges, 2×1 cell", "map_ghbnsc_1.20_free", ["smectic: stripes, period doubled"], "2x1")]
    g = layer("system", text(80, 5.2, "graphene on hBN, θ = 1.2°: the lowest state for each edge condition", SZ["body"],
                             anchor="middle"))
    for i, (head, name, phase, key) in enumerate(cols):
        x = cx[i] - size / 2
        s_ = text(cx[i], top - 2.0, [(head, "b")], SZ["body"], anchor="middle")
        s_ += map_tile(x, top, size, name, meta)
        s_ += rect(x, top + size + 0.6, size, 1.3, stroke="none", fill=PHASE[key][1])
        s_ += mixed(cx[i], top + size + 5.4, phase + [f", ±{meta[name]['vmax']:.1f} Å"], SZ["label"], "middle")[0]
        de = "ΔE = 0 (reference)" if i == 0 else f"ΔE = {dE[i]:+.2f} meV/cell".replace("-", "−")
        s_ += text(cx[i], top + size + 9.0, de, SZ["small"], anchor="middle")
        g += layer(head, s_)
    g += layer("message", keybox(80, 59.0, [("free edges", "b"), (": the lowest state depends on the cell, so it is not "
                                                                  "physical", "")])[0])
    rms = ", ".join(f"{float(free[v]) if isinstance(v, str) else v:.1f}" for _, v in FREE_CELLS)
    cells = ", ".join(c for c, _ in FREE_CELLS)
    g += layer("notes", mixed(80, 66.2, [f"free edges: rms {rms} Å in the {cells} cells; the lowest, 2×2, keeps ",
                                         ("$", "C_3")], SZ["label"], "middle")[0]
               + text(80, 70.2, f"clamped: {float(fixed['rms_A']):.1f} Å in every cell, since an anisotropic average "
                                "slope costs stretching energy", SZ["label"], anchor="middle"))
    save("free-edges", g)


def energetics():
    """the energetics of the free-standing moirés (CDB, Dec 7: is the 2x1 really much more stable?), in the style of
    the NCKU poster's lower panels: figures/suspended/energetics.svg from tools/energetics_figure.py"""
    g = layer("energetics", fig("suspended/energetics", 80, 3.0, 144)
              + mixed(80, 67.2, [("$", r"\Delta E"), ": lowest supercell state minus the moiré cell;   rms: lowest state "
                                 "(solid), moiré cell alone (dotted)"], SZ["label"], "middle")[0]
              + text(80, 71.0, "isotropic and free contraction depend on the largest cell allowed (not physical); the "
                               "fixed box does not", SZ["label"], anchor="middle"))
    save("energetics", g)


# ------------------------------------------------------------------ Peierls-Nabarro or Frenkel-Kontorova
def pn_schematic(x0, y0, w=104.0, ell=6.0, s=4.0):
    """two crystals across a slip plane: the top row is displaced by u(x) = (2a/pi) arctan exp(x/ell) relative to the
    bottom row, in registry far left and far right (one spacing apart) and misfit in a wall of width ~ell; the top atoms
    are colored by the misfit energy (the stacking-energy colors), guides join each bottom atom to the top row"""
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
    xm = (bounds[2][0] + bounds[2][1]) / 2                  # the plus sign: the labels part there
    g += layer("energy", e
               + text(xm - 2.0, 42.0, "elasticity spreads the misfit", SZ["label"], anchor="end")
               + text(xm + 2.0, 42.0, "the misfit energy restores registry", SZ["label"])
               + mixed(80, 48.4, ["layers (local elasticity):  ", ("$", r"u(x)=\tfrac{2a}\pi\arctan e^{x/\ell}"), ",   ",
                                  ("$", r"\ell=\sqrt{K/V''}")], SZ["body"], "middle")[0])
    cx, _ = columns(2, gutter=8)
    cols = [("Peierls–Nabarro", ["two elastic bodies, both relax,", "coupled by the misfit energy of their slip"]),
            ("Frenkel–Kontorova", ["a discrete chain in a rigid periodic potential;", "continuum limit: the same wall"])]
    for x, (head, rows) in zip(cx, cols):
        g += layer(head, text(x, 54.4, [(head, "b")], SZ["body"], anchor="middle")
                   + "".join(text(x, 57.8 + 3.0 * j, r, SZ["label"], anchor="middle") for j, r in enumerate(rows)))
    g += layer("message", keybox(80, 68.2, [("moiré bilayers", "b"), (": both layers relax → generalized Peierls–Nabarro;  ", ""),
                                            ("$", r"\ell\sim4"), " nm ", ("$", r"\gg a"), ": continuum"])[0])
    refs = [("R. Peierls, Proc. Phys. Soc. ", "52", ", 34 (1940)"), ("F. R. N. Nabarro, Proc. Phys. Soc. ", "59", ", 256 (1947)"),
            ("Ya. I. Frenkel and T. A. Kontorova, Zh. Eksp. Teor. Fiz. ", "8", ", 1340 (1938)"),
            ("S. Dai, Y. Xiang, and D. J. Srolovitz, PRB ", "93", ", 085410 (2016)")]
    g += layer("references", "".join(text(152.0, 3.6 + 2.4 * j, [(a, ""), (v, "b"), (r, "")], SZ["cite"], anchor="end",
                                          color=C["cite"]) for j, (a, v, r) in enumerate(refs)))
    save("models", g)


def make_all():
    models()                                                # CDB, Dec 8: the classic Peierls-Nabarro slide, as a backup
    stacking_derivation()
    cost_derivation()
    interlayer()
    suspended_backup("ghbnsc")
    suspended_backup("ghbn")                                # the moiré cell alone, as on the poster: the nematic phase
    free_edges()
    suspended_backup("tbg")
    energetics()


if __name__ == "__main__":
    make_all()

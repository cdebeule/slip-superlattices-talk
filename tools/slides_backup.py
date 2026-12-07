"""slides_backup.py: backup slides. The local stacking of a bent bilayer, in detail (from the project derivation
interlayer_curved_substrate.tex), and the free-standing moirés for the three box conditions (MoireRelaxBuckling,
studies/Suspended-TBG)."""
import math

import numpy as np

from slides import FG, KEYH, fig, save
from slides2 import (BOXNAME, PHASE, SYSNAME, TMAX, angle_axis, map_meta, map_tile, phase_rows, phase_strip)
from svgkit import C, SZ, arrow, circle, columns, eq, keybox, layer, line, mixed, polyline, rect, text, textwidth


# ------------------------------------------------------------------ the local stacking of a bent bilayer
def facing_figure(x, y, R=46.0, D=9.0, half=0.36, k=7, shift=0.55, a0=-0.075):
    """two concentric arcs (layer 1 inside, layer 2 outside, a distance D apart along the normal), atoms at equal
    spacing; layer 2 shifted along the arc by `shift` atom spacings, so that the atom of the same label r is not the one
    that faces X1(r) along the normal. (x, y): the top of the outer arc"""
    cx, cy = x, y + R + D                                    # the center of the arcs
    P = lambda r, a: (cx + r * math.sin(a), cy - r * math.cos(a))
    arc = lambda r, a0_, a1_: [P(r, a) for a in np.linspace(a0_, a1_, 60)]
    step = 2 * half / (k - 1)
    g = polyline(arc(R, -half - 0.05, half + 0.05), color=C["bottom"], sw=0.45)
    g += polyline(arc(R + D, -half - 0.05, half + 0.05), color=C["top"], sw=0.45)
    bot = [-half + i * step for i in range(k)]
    top = [a + shift * step for a in bot[:-1]]
    for a in bot:
        g += circle(*P(R, a), 0.6, C["bottom"])
    for a in top:
        g += circle(*P(R + D, a), 0.6, C["top"])
    ar = bot[k // 2 - 1]                                      # the atom r of layer 1
    X1, X2p, X2 = P(R, ar), P(R + D, ar), P(R + D, top[k // 2 - 1])
    g += arrow(*X1, *X2p, sw=0.3, head=1.0)                    # D n
    g += arrow(*X1, *X2, color="#7a7a7a", sw=0.25, head=0.9)   # Delta X between the atoms of the same label
    g += polyline(arc(R + D + 1.3, ar, top[k // 2 - 1]), color=C["slip"], sw=0.35)
    for a in (ar, top[k // 2 - 1]):
        g += line(*P(R + D + 0.8, a), *P(R + D + 1.8, a), color=C["slip"], sw=0.35)
    # tangent and normal at X1(r)
    t_ = (math.cos(ar), math.sin(ar))
    g += arrow(X1[0], X1[1], X1[0] + 6.5 * t_[0], X1[1] + 6.5 * t_[1], sw=0.25, head=0.8)
    lab = lambda s, px, py, anchor="c", color=None: eq(s, px, py, SZ["label"], anchor, color=color)[0]
    g += lab(r"\bm X^1(\bm r)", X1[0] - 1.2, X1[1] + 3.0, "e")
    g += lab(r"\bm X^2(\bm r')", X2p[0] - 1.8, X2p[1] - 2.0, "e")
    g += lab(r"\bm X^2(\bm r)", X2[0] + 1.2, X2[1] - 2.4, "w")
    g += lab(r"D\,\hat{\bm n}", (X1[0] + X2p[0]) / 2 - 1.2, (X1[1] + X2p[1]) / 2, "e")
    g += lab(r"\Delta\bm X", (X1[0] + X2[0]) / 2 + 1.6, (X1[1] + X2[1]) / 2 + 1.0, "w", color="#7a7a7a")
    mid = (ar + top[k // 2 - 1]) / 2
    g += lab(r"\bm\sigma", *P(R + D + 4.4, mid), "c", color=C["slip"])
    g += lab(r"\bm t", X1[0] + 7.6 * t_[0] + 0.6, X1[1] + 7.6 * t_[1] + 1.2, "w")
    g += lab(r"1", *P(R - 3.2, -half), "c") + lab(r"2", *P(R + D + 3.0, -half), "c")
    return g


def stacking_derivation():
    """CDB, Dec 7: a backup slide with the nitty-gritty of the local stacking of a bent bilayer, without boxes or bold
    (CDB, Dec 7, late). Atoms are labeled by their reference position r; the stacking is set by the atom of layer 2 that
    faces X1(r) along the normal. Splitting Delta X = X2(r) - X1(r) into normal and tangential parts gives
    D = n . Delta X and r - r' = sigma, so that phi = phi0 + w + (D/N) grad h; to second order in the slope,
    phi = phi0 + u2 - u1 + h0 grad hbar."""
    cx, cw = columns(2, gutter=6)
    g = layer("figure", facing_figure(cx[0] - 4.0, 12.0)
              + mixed(cx[0] - 4.0, 40.0, ["the stacking is set by the atom that faces ", ("$", r"\bm X^1(\bm r)"),
                                          " along the normal"], SZ["label"], "middle")[0])
    x0 = cx[1] - cw / 2 - 2.0
    rows = [
        (9.0, ["atoms: ", ("$", r"\bm X^l(\bm r)=\big(\bm r+\bm u_l(\bm r),\,h_l(\bm r)\big)")]),
        (16.0, ["facing atom: ", ("$", r"\bm X^2(\bm r')=\bm X^1(\bm r)+D\,\hat{\bm n}"), ",  ",
                ("$", r"\hat{\bm n}=(-\nabla h_1,1)/N")]),
        (23.0, ["expand: ", ("$", r"\bm X^2(\bm r')\simeq\bm X^2(\bm r)+(r'-r)^i\,\bm t_i"), ",  ",
                ("$", r"\bm t_i=(\hat{\bm e}_i,\partial_ih_1)")]),
        (31.0, [("$", r"D=\frac{\Delta h-\bm w\cdot\nabla h_1}{N}"), ",   ",
                ("$", r"\bm\phi=\bm\phi_0+\bm r-\bm r'=\bm\phi_0+\bm w+\frac{D}{N}\nabla h_1")]),
        (38.0, [("$", r"\bm w=\bm u_2-\bm u_1"), ",  ", ("$", r"\Delta h=h_2-h_1"), ",  ",
                ("$", r"N=\sqrt{1+|\nabla h_1|^2}")]),
    ]
    g += layer("derivation", "".join(mixed(x0, y, parts, SZ["body"])[0] for y, parts in rows))
    g += layer("second order",
               mixed(80, 54.0, ["to second order in the slope:   ",
                                ("$", r"\bm\phi\simeq\bm\phi_0+\bm u_2-\bm u_1+h_0\nabla\bar h"), ",   ",
                                ("$", r"D\simeq\Delta h-\bm w\cdot\nabla h-\tfrac12h_0|\nabla h|^2")],
                     SZ["body"], "middle")[0])
    save("stacking", g)


def cost_derivation():
    """the steps behind 'two ways to fix the stacking' (slides2.mechanisms), as plain lines (CDB, Dec 7: the main slide
    keeps only the results). Graphene on hBN: lambda + 2 mu = 21.45 and 17.44 eV/A^2, kappa_b = 1.46 + 1.29 eV,
    h0 = 3.4 A: h0^2/(kappa_b K_par) = 40.4, sqrt(kappa_b K_par) = 0.53 A."""
    x0 = 12.0
    rows = [
        (8.0, ["near the rigid stacking, ", ("$", r"\bm\phi=\bm\phi_0+\bm\Delta"), ":   ",
               ("$", r"\textstyle\int V(\bm\phi)\simeq\int V(\bm\phi_0)+\int\bm f\cdot\bm\Delta"),
               ",   moiré force ", ("$", r"\bm f=\partial V/\partial\bm\phi")]),
        (17.0, ["in-plane, each layer:   ",
                ("$", r"\textstyle E_l=\frac12(\lambda_l+2\mu_l)\sum_{\bm g}g^2|\bm u_{l,\bm g}|^2"),
                "   (longitudinal)"]),
        (24.0, ["at fixed ", ("$", r"\bm\Delta=\bm u_2-\bm u_1"), ", minimize over ", ("$", r"\bm u_1+\bm u_2"), ":   ",
                ("$", r"\textstyle E=\frac12\sum_{\bm g}g^2|\bm\Delta_{\bm g}|^2/K_\parallel"), ",   ",
                ("$", r"\textstyle K_\parallel=\sum_l(\lambda_l+2\mu_l)^{-1}")]),
        (33.0, ["bending:   ", ("$", r"\textstyle E_b=\frac12\kappa_b\sum_{\bm g}g^4|\bar h_{\bm g}|^2"), ",   ",
                ("$", r"\kappa_b=\kappa_1+\kappa_2")]),
        (40.0, [("$", r"\bm\Delta=h_0\nabla\bar h"), "  ⇒  ", ("$", r"\bm\Delta_{\bm g}=ih_0\,\bm g\,\bar h_{\bm g}"),
                "   (longitudinal),   so   ",
                ("$", r"\textstyle E_b=\frac12\sum_{\bm g}\kappa_b\,g^2|\bm\Delta_{\bm g}|^2/h_0^2")]),
        (49.0, ["ratio, the same for every ", ("$", r"\bm g"), ":   ", ("$", r"h_0^2/\kappa_bK_\parallel\approx40"),
                "   for graphene on hBN   (", ("$", r"\lambda+2\mu=21.5"), " and ", ("$", "17.4"), " eV/Å², ",
                ("$", r"\kappa_b=2.75"), " eV, ", ("$", r"h_0=3.4"), " Å)"]),
        (58.0, ["twisted bilayer graphene: ", ("$", r"\bm\phi_0=\theta\,\hat{\bm z}\times\bm r"),
                " relaxes by local twists, ", ("$", r"\bm\Delta_{\bm g}\perp\bm g"), "; ", ("$", r"h_0\nabla\bar h"),
                " is curl free and cannot supply them"]),
    ]
    g = layer("steps", "".join(mixed(x0, y, parts, SZ["body"])[0] for y, parts in rows))
    save("cost", g)


# ------------------------------------------------------------------ free-standing moirés: the three box conditions
ANGLES = {"ghbnsc": [0.0, 0.6, 1.2, 2.0, 3.0], "ghbn": [0.0, 1.2, 2.0, 3.0], "tbg": [0.6, 1.0, 2.0, 3.0, 3.5]}


PRETENSION = {"tbg": "fixed box with a 0.05 % pretension: 2×1 up to 2.0°, √3×√3 up to 2.35°, flat above",
              "ghbnsc": "fixed box with a 0.05 % pretension: bending up to 3.5°"}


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
        g += layer("pretension", text(80, 60.6, PRETENSION[system], SZ["small"], anchor="middle"))
    note = [["the average slope ", ("$", r"\bar f=\langle\nabla h\,\nabla h\rangle"), " costs ",
             ("$", r"\frac{H_0}A=\frac{\lambda+\mu}8(\mathrm{tr}\,\bar f)^2+\frac\mu8\big|\bar f_{xx}-\bar f_{yy}+2i\bar f_{xy}\big|^2"),
             " per layer"],
            ["fixed box: both terms;  isotropic contraction: the second;  free contraction: neither;   maps: ",
             ("$", r"\bar h"), ", red up, blue down;  dots: AA"]]
    g += layer("box conditions", mixed(80, 66.0, note[0], SZ["small"], "middle")[0]
               + mixed(80, 71.2, note[1], SZ["small"], "middle")[0])
    save({"ghbnsc": "suspended-ghbn", "ghbn": "suspended-ghbn-moire"}.get(system, f"suspended-{system}"), g)


def energetics():
    """the energetics of the free-standing moirés (CDB, Dec 7: is the 2x1 really much more stable?), in the style of
    the NCKU poster's lower panels: figures/suspended/energetics.svg from tools/energetics_figure.py"""
    g = layer("energetics", fig("suspended/energetics", 80, 3.0, 144)
              + mixed(80, 70.4, [("$", r"\Delta E"), ": the lowest state of each supercell minus that of the moiré cell;  "
                                 "rms: the lowest state over the three cells (solid) and the moiré cell alone (dotted);  "
                                 "18 shells"], SZ["small"], "middle")[0])
    save("energetics", g)


def make_all():
    stacking_derivation()
    cost_derivation()
    suspended_backup("ghbnsc")
    suspended_backup("ghbn")                                # the moiré cell alone, as on the poster: the nematic phase
    suspended_backup("tbg")
    energetics()


if __name__ == "__main__":
    make_all()

"""slides_backup.py: backup slides. The local stacking of a bent bilayer, in detail (from the project derivation
interlayer_curved_substrate.tex), and the free-standing moirés for the three box conditions (MoireRelaxBuckling,
studies/Suspended-TBG)."""
import math

import numpy as np

from slides import KEYH, save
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
    """CDB, Dec 7: a backup slide with the nitty-gritty of the local stacking of a bent bilayer. Atoms are labeled by
    their reference position r; the stacking is set by the atom of layer 2 that faces X1(r) along the normal. Splitting
    Delta X = X2(r) - X1(r) into normal and tangential parts gives D = n . Delta X and r - r' = sigma, so that
    phi = phi0 + w + (D/N) grad h; to the order of Föppl-von Kármán, phi = phi0 + u2 - u1 + h0 grad hbar."""
    cx, cw = columns(2, gutter=6)
    g = layer("figure", facing_figure(cx[0] - 4.0, 12.0)
              + mixed(cx[0] - 4.0, 39.0, ["the stacking is set by the atom that ", ("faces", "b"), " ",
                                          ("$", r"\bm X^1(\bm r)"), " along the normal,"], SZ["label"], "middle")[0]
              + mixed(cx[0] - 4.0, 42.8, ["not by the atom of the same label: ", ("$", r"\bm\phi=\bm\phi_0+\bm r-\bm r'")],
                      SZ["label"], "middle")[0])
    x0 = cx[1] - cw / 2 - 4.0
    rows = [
        (6.0, ["atoms by reference position: ", ("$", r"\bm X^l(\bm r)=\big(\bm r+\bm u_l(\bm r),\,h_l(\bm r)\big)")]),
        (12.0, ["frame of layer 1: ", ("$", r"\bm t_i=(\hat{\bm e}_i,\partial_ih_1)"), ",  ",
                ("$", r"\hat{\bm n}=(-\nabla h_1,1)/N"), ",  ", ("$", r"N=\sqrt{1+|\nabla h_1|^2}")]),
        (18.0, ["facing atom: ", ("$", r"\bm X^2(\bm r')=\bm X^1(\bm r)+D\,\hat{\bm n}"), "  defines ", ("$", "D"),
                " and ", ("$", r"\bm r'")]),
        (24.0, ["split ", ("$", r"\Delta\bm X=\bm X^2(\bm r)-\bm X^1(\bm r)=(\bm w,\Delta h)=\nu\,\hat{\bm n}+\sigma^i\bm t_i"),
                ",  ", ("$", r"\bm w=\bm u_2-\bm u_1")]),
        (30.0, ["with ", ("$", r"\bm X^2(\bm r')\simeq\bm X^2(\bm r)+(r'-r)^i\,\bm t_i"), ":  ", ("$", r"D=\nu"), ",  ",
                ("$", r"\bm r-\bm r'=\bm\sigma")]),
    ]
    der = "".join(mixed(x0, y, parts, SZ["label"])[0] for y, parts in rows)
    der += mixed(x0, 38.6, [("result", "b"), ":  ", ("$", r"D=\frac{\Delta h-\bm w\cdot\nabla h_1}{N}"), ",   ",
                            ("$", r"\bm\phi=\bm\phi_0+\bm w+\frac{D}{N}\nabla h_1")], SZ["body"])[0]
    g += layer("derivation", der)
    g += layer("Föppl-von Kármán order",
               keybox(80, 52.6, [("to second order in the slope", "b"), (":  ", ""),
                                 ("$", r"\bm\phi\simeq\bm\phi_0+\bm u_2-\bm u_1+h_0\nabla\bar h"), ",   ",
                                 ("$", r"D\simeq\Delta h-\bm w\cdot\nabla h-\tfrac12h_0|\nabla h|^2")])[0])
    notes = [
        ["the normal of layer 1, of layer 2 or of the mid-surface ", ("$", r"\bar h"), " differ at order ",
         ("$", r"h_0/R"), " (", ("$", "R"), ": radius of curvature), so we use ", ("$", r"\bar h")],
        [("rigid tilt", "b"), ": ", ("$", r"\bm w=-h_0\nabla\bar h"), " keeps ", ("$", r"\bm\phi=\bm\phi_0"), ";  ",
         ("bend", "b"), ": the stacking changes by ", ("$", r"h_0\,\Delta(\nabla\bar h)"), " across a bump;  ",
         ("$", r"\textstyle E_{\rm int}=\int d^2\bm r\,V(\bm\phi,D)"), ", no factor ", ("$", "N"), ": ", ("$", r"\bm r"),
         " counts the atoms"],
    ]
    g += layer("notes", "".join(mixed(80, 62.6 + 5.0 * i, r, SZ["small"], "middle")[0] for i, r in enumerate(notes)))
    save("stacking", g)


# ------------------------------------------------------------------ free-standing moirés: the three box conditions
ANGLES = {"ghbn": [0.0, 1.2, 2.0, 3.0], "tbg": [0.6, 1.0, 2.0, 3.0, 3.5]}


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
    note = [["the average slope tensor ", ("$", r"\langle\nabla h\,\nabla h\rangle"),
             " (the zero Fourier mode of the out-of-plane strain) is relaxed by no periodic displacement; it costs"],
            [("$", r"E^0_l=b_{\rm iso}\frac{\lambda_l+\mu_l}8(\mathrm{tr}\,\bar f_l)^2"
                   r"+b_{\rm aniso}\frac{\mu_l}8\big|\bar f_{l,xx}-\bar f_{l,yy}+2i\bar f_{l,xy}\big|^2"),
             ":  fixed box ", ("$", r"b_{\rm iso}=b_{\rm aniso}=1"), ",  isotropic ", ("$", r"b_{\rm iso}=0"),
             ",  free: both 0"]]
    g += layer("box conditions", mixed(80, 63.4, note[0], SZ["small"], "middle")[0]
               + mixed(80, 69.6, note[1], SZ["small"], "middle")[0]
               + mixed(80, 74.6, ["free contraction lets the layers contract uniformly in any direction: stripes and "
                                  "nematic states gain; maps: ", ("$", r"\bar h"), ", red up, blue down; dots: AA"],
                       SZ["small"], "middle")[0])
    save(f"suspended-{system}", g)


def make_all():
    stacking_derivation()
    suspended_backup("ghbn")
    suspended_backup("tbg")


if __name__ == "__main__":
    make_all()

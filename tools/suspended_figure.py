"""figures/suspended_phases.svg: the lowest state of free-standing graphene on hBN and twisted bilayer graphene against
the twist angle, for the three box conditions (as the buckling diagram of the NCKU poster), from the CSV files of
MoireRelaxBuckling's studies/Suspended-TBG. Usage, from the repository root:
python3 tools/suspended_figure.py path/to/studies/Suspended-TBG [N_shell]"""
import csv
import pathlib
import sys

import numpy as np

import svgkit as sk

study = pathlib.Path(sys.argv[1] if len(sys.argv) > 1 else "../moirerelaxbuckling/studies/Suspended-TBG")
N = sys.argv[2] if len(sys.argv) > 2 else "18"

PHASES = {"flat": ("nearly flat (< 0.1 Å)", "#efefef"), "bending": ("bending (C3)", "#a9a9a9"),
          "nematic": ("nematic (C3 broken)", "#cf7fb0"), "2x1": ("stripes (2×1 cell)", "#9cc3e6"),
          "sqrt3": ("√3×√3 order", "#3f78b5")}
BOXES = [("free", "free contraction"), ("iso", "isotropic contraction"), ("fixed", "fixed box")]
TMAX, DT = 4.0, 0.05


def load(name):
    rows = list(csv.DictReader(open(study / f"data_{name}_N{N}" / f"phases_{name}.csv")))
    return {(float(r["theta"]), r["box"]): r for r in rows}


def strips(x0, y0, w, rows, title, data):
    """one row per box: the phase at each angle as a colored cell; L (nm) on top, θ at the bottom"""
    X = lambda t: x0 + w * t / TMAX
    rh, gap = 3.4, 1.0
    g = sk.text(x0 + w / 2, y0 - 6.6, [(title, "b")], sk.SZ["label"], anchor="middle")
    thetas = sorted({k[0] for k in data})
    for i, (box, label) in enumerate(rows):
        y = y0 + i * (rh + gap)
        g += sk.text(x0 - 1.5, y + rh / 2 + 0.65, label, sk.SZ["small"], anchor="end")
        runs = []                                   # consecutive angles of one phase: one rectangle each
        for t in thetas:
            ph = data[(t, box)]["phase"]
            a, b = max(t - DT / 2, 0.0), min(t + DT / 2, TMAX)
            if runs and runs[-1][0] == ph:
                runs[-1][2] = b
            else:
                runs.append([ph, a, b])
        for ph, a, b in runs:
            g += sk.rect(X(a), y, X(b) - X(a), rh, stroke="none", fill=PHASES[ph][1])
        g += sk.rect(x0, y, w, rh, sw=0.15)
    yb = y0 + len(rows) * (rh + gap) - gap
    for t in np.arange(0, TMAX + 1e-9, 0.5):
        g += sk.line(X(t), yb, X(t), yb + 0.8, sw=0.2)
        g += sk.text(X(t), yb + 3.2, f"{t:g}", sk.SZ["small"], anchor="middle")
        if t >= min(thetas) - 1e-9:
            L = np.interp(t, thetas, [float(data[(s, "fixed")]["L_nm"]) for s in thetas])
            g += sk.line(X(t), y0 - 0.8, X(t), y0, sw=0.2)
            g += sk.text(X(t), y0 - 1.6, f"{L:.1f}", sk.SZ["small"], anchor="middle")
    g += sk.text(x0 + w + 3.5, y0 - 1.6, "L (nm)", sk.SZ["small"])
    g += sk.text(x0 + w + 3.5, yb + 3.2, "θ (°)", sk.SZ["small"])
    return g, yb + 3.2


def legend(x, y, keys):
    g, cx = "", x
    for k in keys:
        label, color = PHASES[k]
        g += sk.rect(cx, y - 2.0, 3.0, 2.4, sw=0.15, fill=color)
        g += sk.text(cx + 4.0, y, label, sk.SZ["small"])
        cx += 4.0 + sk.textwidth(label, sk.SZ["small"]) + 4.0
    return g, cx - 4.0 - x


if __name__ == "__main__":
    ghbn, tbg = load("ghbn"), load("tbg")
    x0, w = 24.0, 96.0                                   # the strips centered in a 144 mm wide figure
    body, yb = strips(x0, 10.0, w, BOXES, "graphene on hBN (heterobilayer)", ghbn)
    g2, yb2 = strips(x0, yb + 13.0, w, BOXES, "twisted bilayer graphene (homobilayer)", tbg)
    body += g2
    lg, lw = legend(0, 0, list(PHASES))
    body += f'<g transform="translate({x0 + w / 2 - lw / 2:.3f},{yb2 + 6.5:.3f})">{lg}</g>'
    Wtot, Htot = 2 * x0 + w, yb2 + 8.0
    out = sk.ROOT / "figures" / "suspended_phases.svg"
    out.write_text(sk.document(body, round(Wtot, 2), round(Htot, 2), "suspended_phases"))
    print("wrote", out, f"{Wtot:.1f} x {Htot:.1f} mm")

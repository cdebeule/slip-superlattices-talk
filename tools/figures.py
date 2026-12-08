"""figures.py (v2): the key figures of the talk as separate SVG files (figures/), used by the slides.

Style of the NCKU poster (Nov 2026): top layer black, bottom layer gray; stacking shown by the stacking-energy
map (white -> gold) with AA, AB and BA written on it; slip in red. All text in Noto Sans.

- twist_moire, mismatch_moire (+ _stackings): the two moire lattices, plain and on the stacking-energy map
- energy_bar: the colorbar of the stacking-energy maps
- stacking_icons: AA, AB and BA
- stacking_energy: bilayer graphene along the armchair line AA-AB-SP-BA-AA (the study's stacking energy)
- tilt_flat, tilt_bent: the bilayer with the atoms that face each other along the normal (after CDB's
  tilt_shift_schematic.py), flat and on a cosine bump with the offset h0 sin(theta)
- slip_teaser, slip_mechanism: CDB's TikZ slip figure, typeset in Noto Sans"""
import csv
import math
import os
import pathlib
import re
import subprocess

import numpy as np
from PIL import Image

from svgkit import (BOX, C, DATA, ENERGY, ENERGY_POSTER, ROOT, SZ, TEXMF, TMP, arrow, circle, document, energy_color, eq, image, line, pdf_to_svg,
                    rect,
                    polyline, text)

FIGS = ROOT / "figures"
FIGS.mkdir(parents=True, exist_ok=True)
S3 = math.sqrt(3)


def write(name, body, w, h):
    out = FIGS / f"{name}.svg"
    out.write_text(document(body, w, h, name))
    return out


# ------------------------------------------------------------------ moire lattices
def rot(p, t):
    c, s = math.cos(t), math.sin(t)
    return (c * p[0] - s * p[1], s * p[0] + c * p[1])


def in_hexagon(p, R):                      # flat-top hexagon of circumradius R centered at 0
    x, y = abs(p[0]), abs(p[1])
    return y <= S3 / 2 * R and S3 * x + y <= S3 * R


def honeycomb_path(a, R, theta=0.0, scale=1.0, c=(0.0, 0.0), o=(0.0, 0.0)):
    """bonds of a honeycomb lattice (constant a*scale, rotated by theta about the point o) inside the hexagon of
    radius R centered at 0, as one path d string (y up; drawn relative to the canvas point c, y down);
    an A atom sits at o"""
    a = a * scale
    a1, a2 = (a, 0.0), (a / 2, a * S3 / 2)
    nb = [(0.0, a / S3), (-a / 2, -a / (2 * S3)), (a / 2, -a / (2 * S3))]        # A -> its three B neighbors
    n = int((R + abs(o[0]) + abs(o[1])) / a * 1.3) + 3
    d = []
    for i in range(-n, n + 1):
        for j in range(-n, n + 1):
            A = (i * a1[0] + j * a2[0], i * a1[1] + j * a2[1])
            for b in nb:
                p, q = rot(A, theta), rot((A[0] + b[0], A[1] + b[1]), theta)
                p, q = (p[0] + o[0], p[1] + o[1]), (q[0] + o[0], q[1] + o[1])
                if in_hexagon(p, R) and in_hexagon(q, R):
                    d.append(f"M{c[0] + p[0]:.2f} {c[1] - p[1]:.2f}L{c[0] + q[0]:.2f} {c[1] - q[1]:.2f}")
    return "\n".join("".join(d[i:i + 40]) for i in range(0, len(d), 40))      # no long lines


# exaggerated, so that the moire shows. CDB, Dec 8: AA at the center of the hexagon. CDB, Dec 8 (21:08): x along the
# zigzag direction in every figure (the lattice vector a1 = a x), so the two moirés are no longer drawn alike: the
# mismatch moiré is parallel to its lattices (g = eps G) and its six neighboring AA sites sit inside the corners of the
# flat-top hexagon (circumradius R = 20 mm, period L = 16 mm, mismatch 11.7 %), while the twist moiré is turned by 90 deg
# from its lattices (g = theta z x G), so its AA sites sit at the middles of the edges (period sqrt3 R/2 = 17.3 mm,
# twist 5.5 deg); the AB and BA sites lie on a ring of radius L/sqrt3 around the center AA. The period arrow points to
# a neighboring AA site: along x (zigzag) for the mismatch, along y (armchair) for the twist.
MOIRE = dict(R=20.0, L=16.0, theta=math.radians(6.0))
MOIRE["a"] = 2 * MOIRE["L"] * math.sin(MOIRE["theta"] / 2)            # 1.67 mm
MOIRE["eps"] = MOIRE["a"] / (MOIRE["L"] - MOIRE["a"])                  # L = a (1 + eps)/eps
MOIRE["L_twist"] = S3 / 2 * MOIRE["R"]                                 # the AA sites at the middles of the edges
MOIRE["theta"] = 2 * math.asin(MOIRE["a"] / (2 * MOIRE["L_twist"]))    # 5.5 deg
PHI0 = {"twist": 0.0, "mismatch": 0.0}                                  # both lattices with x along zigzag
L_DIR = {"twist": math.pi / 2, "mismatch": 0.0}                         # the direction of the period arrow
PT_MM = 25.4 / 72                                                       # mm per point
SW_LATTICE = 0.15                                                       # the bonds
TWIST_MORE, UNTWIST = C["slip"], C["nitrogen"]                          # the rotation arrows of the relaxed moiré


def moire_g(kind):
    """the moire reciprocal vectors g_n = G_n(top) - G_n(bottom) (1/mm, figure units)"""
    a, t, e = MOIRE["a"], MOIRE["theta"], MOIRE["eps"]
    G = [rot((0.0, 4 * math.pi / (S3 * a)), k * 2 * math.pi / 3 + PHI0[kind]) for k in range(3)]   # first star
    if kind == "twist":
        top, bot = [rot(g, t / 2) for g in G], [rot(g, -t / 2) for g in G]
    else:
        top, bot = [(g[0] / (1 + e), g[1] / (1 + e)) for g in G], G
    return [(p[0] - q[0], p[1] - q[1]) for p, q in zip(top, bot)], G


def moire_lattice(kind):
    """the moire lattice vectors (mm) dual to g_1, g_2, and the period vector L drawn on the figure, from the AA site
    at the center to a neighboring one along L_DIR[kind]"""
    g, _ = moire_g(kind)
    M = np.array([g[0], g[1]])
    Lm = 2 * np.pi * np.linalg.inv(M)                    # columns: L1, L2 with g_i . L_j = 2 pi delta_ij
    L1, L2 = Lm[:, 0], Lm[:, 1]
    cands = [L1, L2, L1 + L2, L1 - L2, -L1, -L2, -L1 - L2, L2 - L1]
    cands = [v for v in cands if abs(np.linalg.norm(v) - min(np.linalg.norm(L1), np.linalg.norm(L2))) < 1e-6]
    target = L_DIR[kind]
    Lv = min(cands, key=lambda v: abs(math.remainder(math.atan2(v[1], v[0]) - target, 2 * math.pi)))
    return L1, L2, Lv


def stacking_sites(kind, R, o):
    """positions (y up, relative to the hexagon center) of AA, AB and BA sites inside the hexagon, for the
    pattern with its AA site at o. The local stacking delta (shift of the top layer relative to the bottom)
    has G_n.delta = -(g_n.(r - o)) mod 2 pi; AB: delta = (0, a/sqrt3) (top A over bottom B), BA: the opposite"""
    a = MOIRE["a"]
    g, G = moire_g(kind)
    M = np.array([g[0], g[1]])
    out = {}
    for name, d in (("AA", (0.0, 0.0)), ("AB", (0.0, a / S3)), ("BA", (0.0, -a / S3))):
        d = rot(d, PHI0[kind])                                       # the lattices are turned by PHI0
        ph = [-(Gn[0] * d[0] + Gn[1] * d[1]) for Gn in G]
        pts = []
        for m1 in range(-4, 5):
            for m2 in range(-4, 5):
                r = np.linalg.solve(M, [ph[0] + 2 * math.pi * m1, ph[1] + 2 * math.pi * m2]) + np.array(o)
                if in_hexagon(r, R):
                    pts.append((float(r[0]), float(r[1])))
        out[name] = pts
    return out


def energy_map_png(kind, R, o, px=480):
    """the stacking energy sum_n cos(g_n.(r - o)) (first harmonic, AA = max) on the hexagon, as a PNG"""
    g, _ = moire_g(kind)
    w, h = 2 * R, S3 * R
    nx, ny = px, int(px * h / w)
    x = np.linspace(-R, R, nx)
    y = np.linspace(h / 2, -h / 2, ny)
    X, Y = np.meshgrid(x, y)
    V = sum(np.cos(gx * (X - o[0]) + gy * (Y - o[1])) for gx, gy in g)
    t = (V + 1.5) / 4.5
    cols = np.array([[int(c[k:k + 2], 16) for k in (1, 3, 5)] for c in ENERGY], float)
    s = np.clip(t, 0, 1) * (len(ENERGY) - 1)
    i = np.minimum(s.astype(int), len(ENERGY) - 2)
    f = (s - i)[..., None]
    rgb = cols[i] * (1 - f) + cols[i + 1] * f
    inside = (np.abs(Y) <= S3 / 2 * R) & (S3 * np.abs(X) + np.abs(Y) <= S3 * R)
    rgba = np.dstack([rgb, 255 * inside]).astype(np.uint8)
    out = TMP / f"energy_{kind}.png"
    Image.fromarray(rgba, "RGBA").save(out)
    return out


def _dist_to_segment(p, a, b):
    p, a, b = np.array(p), np.array(a), np.array(b)
    t = np.clip(np.dot(p - a, b - a) / np.dot(b - a, b - a), 0, 1)
    return float(np.linalg.norm(p - a - t * (b - a)))


def label_sites(kind, R, o):
    """where AA, AB and BA are written: AA at the center, AB and BA on the ring of radius L/sqrt3 around it, on the
    line through the center across the period arrow (above and below the center for the mismatch, left and right of
    it for the twist; which of the two is AB follows from stacking_sites)"""
    sites = stacking_sites(kind, R, o)
    _, _, Lv = moire_lattice(kind)
    r = float(np.linalg.norm(Lv)) / S3
    n = np.array([-Lv[1], Lv[0]]) / np.linalg.norm(Lv)              # across the period arrow
    out = {"AA": min(sites["AA"], key=lambda q: math.hypot(q[0] - o[0], q[1] - o[1]))}
    for name in ("AB", "BA"):
        out[name] = next(q for q in sites[name]
                         if abs(math.hypot(q[0] - o[0], q[1] - o[1]) - r) < 0.3
                         and abs(abs(n[0] * (q[0] - o[0]) + n[1] * (q[1] - o[1])) - r) < 0.3)
    return out


def label_pt(width, big, small):
    """the size (figure mm) of a label that is `big` pt on the slide when the 40 mm figure is drawn 35 mm wide or more,
    and `small` pt in the smaller copies (CDB, Dec 8, 23:16: whole points on the slide)"""
    return (big if width >= 35 else small) * PT_MM * 40.0 / width


def fig_name(base, width):
    return base if abs(width - 40.0) < 1e-9 else f"{base}_{width:g}"


def moire(kind, stackings=False, width=40.0):
    """twisted (6 degrees) or mismatched (11.7 %) bilayer in a flat-top hexagon, 40 mm wide, with an AA site at the
    center (CDB, Dec 8); with stackings, on the stacking-energy map with AA, AB and BA written on it. The moire period L
    in red, from the AA site at the center to the one in the right corner."""
    R, a, f = MOIRE["R"], MOIRE["a"], PHI0[kind]
    w, h = 2 * R, S3 * R
    c = (R, h / 2)
    L1, L2, Lv = moire_lattice(kind)
    o = (0.0, 0.0)                                          # the AA site, at the center
    if kind == "twist":
        t = MOIRE["theta"]
        pb, pt = honeycomb_path(a, R, f - t / 2, c=c, o=o), honeycomb_path(a, R, f + t / 2, c=c, o=o)
    else:
        pb, pt = honeycomb_path(a, R, f, c=c, o=o), honeycomb_path(a, R, f, scale=1 + MOIRE["eps"], c=c, o=o)
    body = ""
    if stackings:
        body += image(0, 0, w, h, energy_map_png(kind, R, o))
    body += (f'<path d="{pb}" fill="none" stroke="{C["bottom"]}" stroke-width="{SW_LATTICE}"/>'
             f'<path d="{pt}" fill="none" stroke="{C["top"]}" stroke-width="{SW_LATTICE}"/>')
    hexpts = [(c[0] + R * math.cos(math.radians(60 * k)), c[1] - R * math.sin(math.radians(60 * k))) for k in range(6)]
    body += polyline(hexpts, color="#555555", sw=0.25, closed=True)
    p0, p1 = o, (o[0] + Lv[0], o[1] + Lv[1])
    q0, q1 = (c[0] + p0[0], c[1] - p0[1]), (c[0] + p1[0], c[1] - p1[1])
    body += arrow(*q0, *q1, color=C["period"], sw=0.55, head=1.6)
    if abs(q1[1] - q0[1]) < 1e-6:                          # along x: the label above the arrow
        mx = q0[0] + 0.62 * (q1[0] - q0[0])
        body += text(mx, q0[1] - 1.4, [("L", "bi")], label_pt(width, 8, 6), anchor="middle", color=C["period"], halo=0.6)
    else:                                                  # along y: the label to the right of it
        my = q0[1] + 0.62 * (q1[1] - q0[1])
        body += text(q0[0] + 1.3, my + 1.05, [("L", "bi")], label_pt(width, 8, 6), anchor="start", color=C["period"],
                     halo=0.6)
    if stackings:
        for name, p in label_sites(kind, R, o).items():
            body += text(c[0] + p[0], c[1] - p[1] + 0.85, [(name, "b")], label_pt(width, 7, 5), anchor="middle",
                         halo=0.55)
    return write(fig_name(f"{kind}_moire" + ("_stackings" if stackings else ""), width), body, w, h)


def relaxed_fields(path=None):
    """the in-plane relaxed moiré of twisted bilayer graphene written by tools/relaxed_tbg.jl (MoireRelax, theta =
    0.5 deg, the stacking energy of the talk): grid xs (units L), stacking energy V (meV/cell), u = u1 - u2 (units a)
    as [i, j] at (xs[i], xs[j]), and V over all registries (lo, hi)"""
    path = path or DATA / "relaxed" / "tbg_0.50.bin"
    raw = path.read_bytes()
    n = int(np.frombuffer(raw[:8], np.int64)[0])
    th, Lc, lo, hi = np.frombuffer(raw[8:40], np.float64)
    arr = np.frombuffer(raw[40:], np.float32).astype(float)
    xs = arr[:n]
    V, ux, uy = (arr[n + k * n * n: n + (k + 1) * n * n].reshape(n, n, order="F") for k in range(3))
    return dict(theta=th, xs=xs, V=V, ux=ux, uy=uy, lo=lo, hi=hi)


def rot_arrow(cx, cy, r, ccw, color, sw=0.32, gap=70.0, head=1.0, halo=0.0):
    """a circular arrow around (cx, cy), SVG coordinates (y down); ccw: counterclockwise on the page; halo: a white
    edge (mm) around it, to keep it legible on a dark map"""
    a0 = 90.0 + gap / 2 if ccw else 90.0 - gap / 2
    a1 = a0 + (360.0 - gap) * (1 if ccw else -1)
    P = lambda a: (cx + r * math.cos(math.radians(a)), cy - r * math.sin(math.radians(a)))
    pts = [P(a0 + (a1 - a0) * k / 48) for k in range(49)]
    ae = math.radians(a1)
    d = (-math.sin(ae), -math.cos(ae)) if ccw else (math.sin(ae), math.cos(ae))   # the tangent at the end
    tip = (pts[-1][0] + 0.55 * head * d[0], pts[-1][1] + 0.55 * head * d[1])
    base = (pts[-1][0] - 0.45 * head * d[0], pts[-1][1] - 0.45 * head * d[1])
    nrm = (-d[1], d[0])
    tri = [tip, (base[0] + 0.45 * head * nrm[0], base[1] + 0.45 * head * nrm[1]),
           (base[0] - 0.45 * head * nrm[0], base[1] - 0.45 * head * nrm[1])]
    pp = " ".join(f"{x:.3f},{y:.3f}" for x, y in tri)
    out = ""
    if halo:
        out += (polyline(pts, color="#ffffff", sw=sw + 2 * halo)
                + f'<polygon points="{pp}" fill="#ffffff" stroke="#ffffff" stroke-width="{2 * halo:g}" '
                  f'stroke-linejoin="round"/>')
    return out + polyline(pts, color=color, sw=sw) + f'<polygon points="{pp}" fill="{color}"/>'


def relaxed_moire(px=480, width=40.0):
    """the relaxed counterpart of twist_moire_stackings, in the same frame: the stacking energy of the in-plane relaxed
    moiré (twisted bilayer graphene at 0.5 deg), and the two honeycombs of the rigid panel (exaggerated, 6 deg) moved by
    +u/2 (top) and -u/2 (bottom), so that their local stacking is the relaxed one: they lock into AB and BA domains and
    twist at AA. AA (center), AB and BA are written where the rigid panel has them. The figure's lattices are turned by
    PHI0 from those of the simulation: positions go to the simulation's frame by -PHI0, displacements come back by +PHI0."""
    from scipy.interpolate import RegularGridInterpolator
    R, a, t, f0 = MOIRE["R"], MOIRE["a"], MOIRE["theta"], PHI0["twist"]
    w, h = 2 * R, S3 * R
    c = (R, h / 2)
    L1, L2, Lv = moire_lattice("twist")
    o = (0.0, 0.0)                                         # the AA site, at the center as in the rigid panel
    Lfig = float(np.linalg.norm(L1))
    F = relaxed_fields()
    interp = {k: RegularGridInterpolator((F["xs"], F["xs"]), F[k]) for k in ("V", "ux", "uy")}
    Lm = np.column_stack([L1, L2])
    shifts = np.array([(i, j) for i in (-1, 0, 1) for j in (-1, 0, 1)], float)
    cf, sf = math.cos(f0), math.sin(f0)

    def cell(P):
        """points P (N x 2, mm, y up, relative to the center) -> the nearest image in the Wigner-Seitz cell of AA, in
        units of L, in the frame of the simulation"""
        q = P - np.array(o)
        fr_ = np.linalg.solve(Lm, q.T).T
        fr_ -= np.round(fr_)
        cand = (fr_[:, None, :] + shifts[None]) @ Lm.T                # the neighbors of the rounded image
        k = np.argmin(np.linalg.norm(cand, axis=2), axis=1)
        sP = cand[np.arange(len(P)), k] / Lfig
        return np.column_stack([cf * sP[:, 0] + sf * sP[:, 1], -sf * sP[:, 0] + cf * sP[:, 1]])

    def u_fig(sP):
        """the relative displacement u (units of a) at the simulation's points sP, in the figure's frame"""
        ux, uy = interp["ux"](sP), interp["uy"](sP)
        return np.column_stack([cf * ux - sf * uy, sf * ux + cf * uy])

    # the stacking energy on the hexagon
    nx, ny = px, int(px * h / w)
    X, Y = np.meshgrid(np.linspace(-R, R, nx), np.linspace(h / 2, -h / 2, ny))
    sg = cell(np.column_stack([X.ravel(), Y.ravel()]))
    tval = ((interp["V"](sg) - F["lo"]) / (F["hi"] - F["lo"])).reshape(ny, nx)
    cols = np.array([[int(col[k:k + 2], 16) for k in (1, 3, 5)] for col in ENERGY], float)
    sc = np.clip(tval, 0, 1) * (len(ENERGY) - 1)
    i = np.minimum(sc.astype(int), len(ENERGY) - 2)
    fr = (sc - i)[..., None]
    rgb = cols[i] * (1 - fr) + cols[i + 1] * fr
    inside = (np.abs(Y) <= S3 / 2 * R) & (S3 * np.abs(X) + np.abs(Y) <= S3 * R)
    png = TMP / "energy_twist_relaxed.png"
    Image.fromarray(np.dstack([rgb, 255 * inside]).astype(np.uint8), "RGBA").save(png)
    body = image(0, 0, w, h, png)

    # the honeycombs, each atom moved by +-u/2 (u in units of a, drawn in units of the figure's a)
    def bonds(theta, sign):
        a1, a2 = np.array([a, 0.0]), np.array([a / 2, a * S3 / 2])
        nb = [np.array([0.0, a / S3]), np.array([-a / 2, -a / (2 * S3)]), np.array([a / 2, -a / (2 * S3)])]
        n = int((R + abs(o[0]) + abs(o[1])) / a * 1.3) + 3
        rotm = np.array([[math.cos(theta), -math.sin(theta)], [math.sin(theta), math.cos(theta)]])
        A = np.array([i * a1 + j * a2 for i in range(-n, n + 1) for j in range(-n, n + 1)])
        P0 = A @ rotm.T + np.array(o)
        keep = np.array([in_hexagon(p, 1.1 * R) for p in P0])
        A, P0 = A[keep], P0[keep]

        def moved(P):
            return P + sign * 0.5 * a * u_fig(cell(P))
        PA = moved(P0)
        d = []
        for b in nb:
            PB = moved((A + b) @ rotm.T + np.array(o))
            for p, q in zip(PA, PB):
                if in_hexagon(p, R) and in_hexagon(q, R):
                    d.append(f"M{c[0] + p[0]:.2f} {c[1] - p[1]:.2f}L{c[0] + q[0]:.2f} {c[1] - q[1]:.2f}")
        return "\n".join("".join(d[k:k + 40]) for k in range(0, len(d), 40))
    body += (f'<path d="{bonds(f0 - t / 2, -1)}" fill="none" stroke="{C["bottom"]}" stroke-width="{SW_LATTICE}"/>'
             f'<path d="{bonds(f0 + t / 2, +1)}" fill="none" stroke="{C["top"]}" stroke-width="{SW_LATTICE}"/>')
    hexpts = [(c[0] + R * math.cos(math.radians(60 * k)), c[1] - R * math.sin(math.radians(60 * k))) for k in range(6)]
    body += polyline(hexpts, color="#555555", sw=0.25, closed=True)
    # the local rotation of the relaxed stacking (MoireRelax, 0.5 deg) at every AA, AB and BA site with room for its
    # arrow (CDB, Dec 8, 21:08): the local twist is ~3.6 theta at AA (counterclockwise, the sense of the twist: TWIST_MORE)
    # and ~0.24 theta in the AB and BA domains (they untwist: UNTWIST)
    ra = 3.2
    inside = lambda q: S3 / 2 * R - max(q[0] * math.cos(math.radians(30 + 60 * k)) + q[1] * math.sin(math.radians(30 + 60 * k))
                                        for k in range(6)) > ra + 0.6
    for name, pts in stacking_sites("twist", R, o).items():
        for p in pts:
            if inside(p):
                body += rot_arrow(c[0] + p[0], c[1] - p[1], ra, name == "AA", TWIST_MORE if name == "AA" else UNTWIST,
                                  sw=0.42, head=1.35, halo=0.22)
    for name, p in label_sites("twist", R, o).items():
        body += text(c[0] + p[0], c[1] - p[1] + 0.85, [(name, "b")], label_pt(width, 7, 5), anchor="middle", halo=0.55)
    return write(fig_name("twist_moire_relaxed", width), body, w, h)


def energy_bar(w=24.0, h=1.8, palette=None, name="energy_bar"):
    """the colorbar of the stacking-energy maps, with 'stacking energy', min and max (energy_bar_views: the poster's
    scale, for the 3D views, which are images)"""
    n = 60
    body = "".join(f'<rect x="{w * i / n:.3f}" y="3.2" width="{w / n + 0.05:.3f}" height="{h}" '
                   f'fill="{energy_color(i / (n - 1), palette)}"/>' for i in range(n))
    body += f'<rect x="0" y="3.2" width="{w}" height="{h}" fill="none" stroke="#000000" stroke-width="{BOX}"/>'
    body += text(w / 2, 2.4, "stacking energy", SZ["label"], anchor="middle")
    body += text(0, 3.2 + h + 2.3, "min", SZ["small"]) + text(w, 3.2 + h + 2.3, "max", SZ["small"], anchor="end")
    return write(name, body, w, 3.2 + h + 2.8)


# ------------------------------------------------------------------ stacking icons
def hexagon_pts(c, r):
    return [(c[0] + r * math.cos(math.radians(30 + 60 * k)), c[1] + r * math.sin(math.radians(30 + 60 * k))) for k in range(6)]


def stacking_icon(shift, a=3.4, cx=0.0, cy=0.0):
    """two layers of three hexagons (bottom gray and wider, top black), the top layer shifted by `shift` (mm),
    with the atoms; y down (SVG)"""
    r = a / S3
    cs = [(-a / 2, a * S3 / 4), (a / 2, a * S3 / 4), (0.0, -a * S3 / 4)]
    g = ""
    for col, sh, sw, rad in ((C["bottom"], (0.0, 0.0), 0.75, 0.55), (C["top"], shift, 0.22, 0.27)):
        atoms = set()
        for c in cs:
            pts = hexagon_pts((cx + c[0] + sh[0], cy + c[1] + sh[1]), r)
            g += polyline(pts, color=col, sw=sw, closed=True)
            atoms.update((round(x, 3), round(y, 3)) for x, y in pts)
        g += "".join(circle(x, y, rad, col) for x, y in atoms)
    return g


def stacking_icons(a=3.4, dx=40.0 / 3):                     # 40 mm wide: shown at its own size (whole points)
    """AA, AB and BA side by side with their names below; AB: top A over bottom B (shift a/sqrt3 along the bond)"""
    shifts = {"AA": (0.0, 0.0), "AB": (0.0, -a / S3), "BA": (0.0, a / S3)}
    body = ""
    for i, (k, s) in enumerate(shifts.items()):
        x = dx / 2 + i * dx
        body += stacking_icon(s, a, x, 5.4)
        body += text(x, 13.3, [(k, "b")], SZ["body"], anchor="middle")
    return write("stacking_icons", body, 3 * dx, 14.0)


# ------------------------------------------------------------------ stacking energy of bilayer graphene
def stacking_energy(w=49.0, h=31.0):                        # shown at its own size on slide 8 (whole points)
    """stacking energy of bilayer graphene along the armchair line AA-AB-SP-BA-AA (the study's parameters),
    drawn directly in SVG: black curve; the markers are filled with the color of the stacking-energy maps"""
    rows = list(csv.DictReader(open(DATA / "gamma_cut.csv")))
    s = np.array([float(r["s_A"]) for r in rows])
    gm = np.array([float(r["gamma_meV_per_cell"]) for r in rows])
    a0 = 2.46 / S3
    keep = s <= 3 * a0 + 1e-9
    s, gm = s[keep], gm[keep]
    x0, x1, y0, y1 = 13.0, w - 2.0, h - 8.0, 2.5                   # plot box (mm): left, right, bottom, top
    X = lambda v: x0 + (x1 - x0) * v / (3 * a0)
    Y = lambda v: y0 + (y1 - y0) * (v + 1.0) / 20.0
    body = line(x0, y0 + 0.6, x1, y0 + 0.6, sw=BOX * 1.3) + line(x0 - 0.6, y0 + 0.6, x0 - 0.6, y1, sw=BOX * 1.3)
    for v in (0, 5, 10, 15):
        body += line(x0 - 1.4, Y(v), x0 - 0.6, Y(v), sw=BOX * 1.3)
        body += text(x0 - 2.0, Y(v) + 0.65, str(v), SZ["small"], anchor="end")
    body += (f'<text transform="translate(2.9,{(y0 + y1) / 2:.2f}) rotate(-90)" font-family="Noto Sans" '
             f'font-size="{SZ["label"]}" text-anchor="middle" xml:space="preserve">energy (meV/cell)</text>')
    body += polyline([(X(a), Y(b)) for a, b in zip(s, gm)], sw=0.4)
    for v, lab in ((0, "AA"), (a0, "AB"), (1.5 * a0, "SP"), (2 * a0, "BA"), (3 * a0, "AA")):
        e = float(np.interp(v, s, gm))
        body += circle(X(v), Y(e), 0.95, energy_color(e / 17.62), stroke="#000000", sw=0.18)
        body += line(X(v), y0 + 0.6, X(v), y0 + 1.4, sw=BOX * 1.3)
        body += text(X(v), y0 + 3.6, lab, SZ["label"], anchor="middle")
    body += text((x0 + x1) / 2, h - 0.6, "stacking along the armchair line", SZ["label"], anchor="middle")
    return write("stacking_energy", body, w, h)


# ------------------------------------------------------------------ the stacking along the normal (CDB's schematic)
def tilt(kind="bent", W_=54.0, A=0.13, d=0.28, XK=0.75, npair=9, label_delta=True, plain=False):
    """after tilt_shift_schematic.py: two layers a distance d apart along the normal of the mid-surface
    h = A cos(2 pi x) (one period = 1, scaled to W_ mm); bars join the atoms that face each other along the
    normal. kind 'flat': A = 0. For the highlighted pair (at the steepest slope), the dotted vertical and the
    red arrow form a right triangle with the pair as hypotenuse: the arrow is the offset h0 sin(alpha), with alpha the
    tilt angle (CDB, Dec 8: alpha, so that theta stays the twist angle). plain: an icon,
    with the offset (red) and no labels, angles or slope mark (written as tilt_<kind>_plain)."""
    if kind == "flat":
        A = 0.0
    k = W_                                                   # mm per unit
    pad_l, pad_t = 7.0, (A + d / 2) * k + 2.5
    Xs = lambda x: pad_l + k * x
    Ys = lambda y: pad_t - k * y

    def surf(x):
        hh, hp = A * np.cos(2 * np.pi * x), -2 * np.pi * A * np.sin(2 * np.pi * x)
        nrm = np.sqrt(1 + hp ** 2)
        return hh, -hp / nrm, 1 / nrm

    def pair(xi):
        hh, nx, ny = surf(xi)
        return np.array([xi + d / 2 * nx, hh + d / 2 * ny]), np.array([xi - d / 2 * nx, hh - d / 2 * ny])

    x = np.linspace(0, 1, 400)
    hh, nx, ny = surf(x)
    body = ""
    for xi in np.linspace(0, 1, npair):
        T, B = pair(xi)
        hot = np.isclose(xi, XK) and kind != "flat"
        body += line(Xs(B[0]), Ys(B[1]), Xs(T[0]), Ys(T[1]), color="#000000" if hot else "#b4b4b4",
                     sw=0.32 if hot else 0.2)
    body += polyline(list(zip(Xs(x + d / 2 * nx), Ys(hh + d / 2 * ny))), color=C["top"], sw=0.7)
    body += polyline(list(zip(Xs(x - d / 2 * nx), Ys(hh - d / 2 * ny))), color=C["bottom"], sw=0.7)
    for xi in np.linspace(0, 1, npair):
        T, B = pair(xi)
        body += circle(Xs(T[0]), Ys(T[1]), 0.62, C["top"]) + circle(Xs(B[0]), Ys(B[1]), 0.62, C["bottom"])
    # CDB, Dec 8: larger symbols, on white halos; (23:16) at 8 pt (math 9 pt) on slide 14, where the schematics are drawn
    # 50/67 of their size (normal(): the bent one 50 mm wide, the flat one at its scale)
    LS, HA = 8 * PT_MM / (50.0 / 67.0), 0.9
    TEX = 9 / (50.0 / 67.0)                                    # the math at 9 pt on the slide (8 pt text + 1)
    if kind != "flat":                                         # the mid-surface hbar, dashed
        body += polyline(list(zip(Xs(x), Ys(hh))), color="#000000", sw=0.28, dash="1.0,0.8")
    if plain:
        T, B = pair(XK)
        body += line(Xs(T[0]), Ys(T[1]), Xs(T[0]), Ys(B[1]), sw=0.3, dash="0.5,0.6")
        body += arrow(Xs(T[0]), Ys(B[1]), Xs(B[0]), Ys(B[1]), color=C["slip"], sw=0.5, head=1.6, both=True)
        return write(f"tilt_{kind}_plain", body, pad_l + k + 2.0, 2 * pad_t + 0.6)
    body += eq(r"2", Xs(0) - 1.6, Ys(A + d / 2), LS, "e", tex_pt=TEX)[0]
    body += eq(r"1", Xs(0) - 1.6, Ys(A - d / 2), LS, "e", tex_pt=TEX)[0]
    if kind != "flat":
        body += eq(r"\bar h", Xs(1.0) + 1.0, Ys(A), LS, "w", tex_pt=TEX)[0]
    if kind == "flat":
        T, B = pair(0.375)
        xa = Xs(T[0]) + 3.2
        body += arrow(xa, Ys(B[1]) - 0.8, xa, Ys(T[1]) + 0.8, sw=0.4, head=1.5, both=True)   # CDB, Dec 8 (21:08)
        body += eq(r"h_0", xa + 1.0, (Ys(T[1]) + Ys(B[1])) / 2, LS, "w", tex_pt=TEX)[0]
    else:
        T, B = pair(XK)
        corner = (Xs(T[0]), Ys(B[1]))
        body += line(Xs(T[0]), Ys(T[1]), *corner, sw=0.3, dash="0.5,0.6")
        body += arrow(*corner, Xs(B[0]), Ys(B[1]), color=C["slip"], sw=0.5, head=1.5, both=True)
        # the tilt angle between the vertical and the pair, at the top atom
        ang_v, ang_p = math.atan2(1, 0), math.atan2(Ys(B[1]) - Ys(T[1]), Xs(B[0]) - Xs(T[0]))
        rr = 4.4
        arc = [(Xs(T[0]) + rr * math.cos(t), Ys(T[1]) + rr * math.sin(t)) for t in np.linspace(ang_v, ang_p, 20)]
        body += polyline(arc, sw=0.22)
        tm = (ang_v + ang_p) / 2
        body += eq(r"\alpha", Xs(T[0]) + (rr + 1.9) * math.cos(tm), Ys(T[1]) + (rr + 1.9) * math.sin(tm), LS,
                   halo=HA, tex_pt=TEX)[0]
        ux, uy = Xs(T[0]) - Xs(B[0]), Ys(T[1]) - Ys(B[1])
        L_ = math.hypot(ux, uy)
        px_, py_ = -uy / L_, ux / L_                     # perpendicular to the pair, pointing up and to the right
        # h0 beside the upper half of the pair, clear of the slope mark below it
        hx, hy = Xs(B[0]) + 0.75 * ux + 2.9 * px_, Ys(B[1]) + 0.75 * uy + 2.9 * py_
        body += eq(r"h_0", hx, hy, LS, "c", halo=HA, tex_pt=TEX)[0]
        # the slope of the mid-surface: the same angle theta between the horizontal and hbar, at the pair's center
        P = (Xs(XK), Ys(A * math.cos(2 * math.pi * XK)))
        phi = math.atan(-2 * math.pi * A * math.sin(2 * math.pi * XK))
        body += line(P[0], P[1], P[0] + 8.5, P[1], sw=0.25, dash="0.6,0.5")
        r2 = 5.0
        body += polyline([(P[0] + r2 * math.cos(t), P[1] - r2 * math.sin(t)) for t in np.linspace(0.0, phi, 20)], sw=0.22)
        body += eq(r"\alpha", P[0] + (r2 + 2.0) * math.cos(phi / 2), P[1] - (r2 + 2.0) * math.sin(phi / 2), LS,
                   halo=HA, tex_pt=TEX)[0]
        if label_delta:                                        # the offset, red, in the open space under the
            body += eq(r"h_0\sin\alpha", Xs(B[0]) - 1.3, Ys(B[1]) + 3.7, LS, "w", color=C["slip"],  # rising layer
                       halo=HA, tex_pt=TEX)[0]
    hmax = 2 * pad_t + (0.6 if kind == "bent" else 0.0)
    return write(f"tilt_{kind}", body, pad_l + k + (6.0 if kind != "flat" else 2.0), hmax)


# ------------------------------------------------------------------ TikZ figures, in standard LaTeX


def tikz_figure(name, source, drop_bottom=False):
    """compile a TikZ standalone figure to SVG (text as paths), in CDB's fonts (standard LaTeX)"""
    src = source                                               # standard LaTeX fonts, as CDB wrote it
    if drop_bottom:
        src = re.sub(r"%=+ stacking shift =+.*?\\end\{scope\}", "", src, flags=re.S)
    tex = TMP / f"{name}.tex"
    tex.write_text(src)
    env = dict(os.environ, TEXMFHOME=TEXMF) if TEXMF else dict(os.environ)
    subprocess.run(["pdflatex", "-interaction=nonstopmode", "-output-directory", str(TMP), str(tex)], check=True,
                   capture_output=True, env=env)
    out = FIGS / f"{name}.svg"
    pdf_to_svg(TMP / f"{name}.pdf", out)            # Inkscape's import: pdftocairo's SVG shrinks the glyphs
    return out


def make_all():
    for kind in ("twist", "mismatch"):
        moire(kind)
        moire(kind, stackings=True)
    moire("twist", stackings=True, width=28.0)               # slide 8
    for wd in (40.0, 28.0, 30.0, 26.0):                     # slides 8, 15 and 16
        relaxed_moire(width=wd)
    energy_bar(w=26.0)                                      # slide 5; each bar at the width it is shown at
    energy_bar(w=22.0, name="energy_bar_22")                # slide 18
    energy_bar(palette=ENERGY_POSTER, name="energy_bar_poster")   # the poster's scale (figures/suspended/poster_palette)
    stacking_icons()
    stacking_energy()
    tilt("flat")
    tilt("bent")
    tilt("bent", plain=True)
    src = (ROOT / "tools" / "slip_mechanism_figure.tex").read_text()
    tikz_figure("slip_mechanism", src)
    tikz_figure("slip_teaser", src, drop_bottom=True)


if __name__ == "__main__":
    make_all()
    print(sorted(p.name for p in FIGS.glob("*.svg")))

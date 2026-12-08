"""tunneling_maps.py: the moiré potential of a bent bilayer from CDB's tight-binding model (outlook slide).

The interlayer tunneling of the valley-K continuum model, T_ss'(r) = sum_a exp(-i K.(a + d_ss')) t(a + d_ss' + phi(r) +
d(r) z), at the local stacking phi(r) and interlayer distance d(r) (to first order in the gradients, this is the full
tunneling of a smoothly bent bilayer: the out-of-plane part enters through phi -> phi + d grad h). The hopping is that of
the monolayer model, isotropic, t(x) = -t0 exp[-beta(|x|/a0 - 1)] with beta = 3 (decay length a0/beta = 0.47 A, close
to the usual interlayer 0.45 A), used between the layers too, and the maps are |T|/gamma1, gamma1 the tunneling of
perfect Bernal stacking at the AB distance of the relaxed bilayer (median d near AB, 3.39 A), so the prefactor drops out
and gamma1 ~ 0.4 eV sets the scale (CDB, Dec 8). Where the layers come closer (the bump tops, d down to 3.2 A),
|T_BA| exceeds gamma1 (up to 1.6).

Fields: the relaxed AB bilayer on the lattice of bumps of studies/Patterned-Bernal (period 20 nm, substrate 6 A rms),
exported by bumps_fields.jl to tools/data/tunneling/bumps_fields.bin. CDB, Dec 8: the patterned substrates are lattices
of nanoholes, the bumps upside down. A 60 deg rotation with z -> -z (S6) is a symmetry of Bernal bilayer graphene, its
stacking energy and the first-star pattern, so the bilayer on holes is the bumps solution rotated by 60 deg, i.e. by
180 deg (each solution is C3 symmetric about a site), up to terms in the spacing modulation: at r it has the registry
of the bumps at -r and the opposite heights (HOLES = True). The spacing is the exception: the free layer flattens over
the pattern, which brings the layers closer over a bump (3.2 A at the tops) but should open them over a hole, and S6
does not see this (it puts the pinned layer on top). So for holes the interlayer distance is the optimal one of the
local stacking, d*(phi) of the fits of Zhou et al. (AB 3.39 A, AA 3.63 A), without the curvature part, until the holes
run of the study replaces it. The color bar has tick marks only: the slide writes its label and numbers in LaTeX.
Conventions (CDB's notes): zigzag along x, K = (4 pi/3a, 0), delta_A - delta_B = a0 y, Bernal phi = a0 y (layer 1, the
top, shifted), so T_BA is the dimer. The study's registry (MoireRelax lattice, phi_AB at 150 deg) is turned by -60 deg
into this frame, which maps its AB, AA and BA onto the Bernal shift, 0 and -a0 y.
Usage: python3 tools/tunneling_maps.py; writes figures/outlook/tunneling_maps.svg."""
import pathlib

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ROOT = pathlib.Path(__file__).resolve().parent.parent
DATA = ROOT / "tools" / "data" / "tunneling" / "bumps_fields.bin"
OUT = ROOT / "figures" / "outlook" / "tunneling_maps.svg"
A0 = 1.42                                         # carbon-carbon distance (Å)
A = np.sqrt(3) * A0
BETA = 3.0
MM = 1 / 25.4
HOLES = True                                      # the lattice of nanoholes (see above), not the bumps


def load():
    raw = DATA.read_bytes()
    n = int(np.frombuffer(raw[:8], np.int64)[0])
    nm, amp, a = np.frombuffer(raw[8:32], np.float64)
    arr = np.frombuffer(raw[32:], np.float64)
    xs = arr[:n]
    F = [arr[n + k * n * n: n + (k + 1) * n * n].reshape(n, n, order="F") for k in range(7)]
    names = ("hsub", "htop", "dist", "s1", "s2", "ux", "uy")
    q = dict(zip(names, F))
    if HOLES:                                     # r -> -r (the grid is symmetric about a site), heights reversed
        q = {k: (-1 if k in ("hsub", "htop") else 1) * v[::-1, ::-1] for k, v in q.items()}
        q["dist"] = dstar(q["s1"], q["s2"])       # the spacing of the local stacking (see above)
    return dict(xs=xs, nm=nm, amp=amp, **q)


def dstar(s1, s2, d0=3.47889, c=(0.010764, -0.000715, -0.000150)):
    """the optimal interlayer distance (A) at the registry with lattice coordinates s (b_i.phi/2pi): the D3 series of
    the study (Patterned-Bernal.jl, par.Vd, units a, cosines only for G/G), AB = BA 3.390 A, AA 3.625 A"""
    x1, x2 = 2 * np.pi * s1, 2 * np.pi * s2
    star1 = np.cos(x1) + np.cos(x2) + np.cos(x1 + x2)
    star2 = np.cos(x1 + 2 * x2) + np.cos(x2 + 2 * x1) + np.cos(x1 - x2)
    star3 = np.cos(2 * x1) + np.cos(2 * x2) + np.cos(2 * x1 + 2 * x2)
    return d0 + A * 2 * (c[0] * star1 + c[1] * star2 + c[2] * star3)


def tb_stacking(s1, s2, ux=None, uy=None):
    """the local stacking in the frame of the tight-binding model (Å), from the study's lattice coordinates s of the
    registry (MoireRelax lattice a1 = (-1/2, sqrt3/2), a2 = (-1, 0), units a), minus the slip u if given"""
    phx = -0.5 * s1 - s2
    phy = np.sqrt(3) / 2 * s1
    if ux is not None:
        phx, phy = phx - ux, phy - uy
    dx, dy = phx - (-0.5), phy - np.sqrt(3) / 6                       # from AB, phi_AB = (a1 + a2)/3
    c, s = np.cos(np.radians(-60)), np.sin(np.radians(-60))
    return A * (c * dx - s * dy), A0 + A * (s * dx + c * dy)


def tunneling(px, py, d, shells=3):
    """T_ss' (units of the hopping prefactor) at the stacking (px, py) (Å) and interlayer distance d (Å)"""
    a1, a2 = np.array([A, 0.0]), np.array([A / 2, A * np.sqrt(3) / 2])
    K = np.array([4 * np.pi / (3 * A), 0.0])
    pos = {"A": np.array([0.0, A0]), "B": np.array([0.0, 0.0])}
    lat = [i * a1 + j * a2 for i in range(-shells - 1, shells + 2) for j in range(-shells - 1, shells + 2)]
    lat = [v for v in lat if np.linalg.norm(v) <= shells * A + 1e-9]
    t = lambda r: np.exp(-BETA * (r / A0 - 1))
    out = {}
    for s1, s2 in (("B", "A"), ("A", "B"), ("A", "A")):
        dl = pos[s1] - pos[s2]
        T = 0
        for v in lat:
            yx, yy = v[0] + dl[0] + px, v[1] + dl[1] + py
            T = T + np.exp(-1j * K @ (v + dl)) * t(np.sqrt(yx**2 + yy**2 + d**2))
        out[s1 + s2] = T
    return out


# the layout in mm (CDB, Dec 8: the panel titles are slide text, set by slides4.tunneling; the color bar has the height
# of the panels): three square panels of side S, gaps G, then the color bar
S, G, CBGAP, CBW, CBLAB, M = 40.0, 3.0, 2.0, 2.4, 10.0, 1.8        # M: room above and below for the end ticks
VMAX, TICKS = 1.0, [0, 0.25, 0.5, 0.75, 1.0]                   # the color scale of |T|/gamma1 (holes: at most 1)
WIDTH = 3 * S + 2 * G + CBGAP + CBW + CBLAB
HEIGHT = S + 2 * M


def make():
    import subprocess
    from matplotlib import font_manager, patheffects
    import glob
    files = [subprocess.run(["fc-match", "-f", "%{file}", f"Noto Sans:style={style}"], capture_output=True,
                            text=True).stdout for style in ("Regular", "Bold")]
    files += glob.glob("/root/.julia/artifacts/*/fonts/NotoSans-Regular.ttf")[:1]      # where fc-match does not see it
    files += glob.glob("/root/.julia/artifacts/*/fonts/NotoSans-Bold.ttf")[:1]
    for f in files:
        if pathlib.Path(f).name.startswith("NotoSans-"):
            font_manager.fontManager.addfont(f)
    plt.rcParams.update({"font.family": "Noto Sans", "font.size": 6.0, "svg.fonttype": "none", "axes.linewidth": 0.4,
                         "savefig.bbox": "standard"})                     # the exact canvas, not a tight crop
    q = load()
    px, py = tb_stacking(q["s1"], q["s2"])
    rel = tunneling(px, py, q["dist"])
    nearAB = np.hypot(px, py - A0) < 0.15                              # Bernal: phi = a0 y
    d0 = float(np.median(q["dist"][nearAB]))                          # the AB distance of the relaxed bilayer
    norm = float(abs(tunneling(np.array(0.0), np.array(A0), np.array(d0))["BA"]))    # gamma1
    X = q["xs"] * q["nm"]
    ext = (X[0], X[-1], X[0], X[-1])
    fig = plt.figure(figsize=(WIDTH * MM, HEIGHT * MM))
    for j, key in enumerate(("BA", "AB", "AA")):
        ax = fig.add_axes([j * (S + G) / WIDTH, M / HEIGHT, S / WIDTH, S / HEIGHT])
        im = ax.imshow((np.abs(rel[key]) / norm).T, origin="lower", extent=ext, cmap="magma", vmin=0, vmax=VMAX,
                       interpolation="bilinear")
        ax.set_xticks([]), ax.set_yticks([])
        # CDB, Dec 8 (21:08, slide 24): marks that say what the maps mean. The rims of the holes, dashed, as on the
        # heterostrain slide; and each channel's local stacking where it is largest: T_BA is the Bernal dimer (AB, at
        # the hole's center), T_AB the opposite Bernal stacking (BA) and T_AA the AA stacking, on the rim
        lev = 0.5 * (q["hsub"].min() + q["hsub"].max())
        ax.contour(X, X, q["hsub"].T, levels=[lev], colors="#ffffff", alpha=0.75, linewidths=0.45,
                   linestyles=[(0, (2.2, 1.6))])
        Tk = np.abs(rel[key]) / norm
        near = np.hypot(*np.meshgrid(X, X, indexing="ij")) < 8.0          # the hole at the center
        i, k = np.unravel_index(np.argmax(np.where(near, Tk, -1.0)), Tk.shape)
        ax.text(X[i], X[k], {"BA": "AB", "AB": "BA", "AA": "AA"}[key], fontsize=6.0, fontweight="bold",
                ha="center", va="center", color="#000000",
                path_effects=[patheffects.withStroke(linewidth=1.6, foreground="#ffffff")])
        if j == 0:
            ax.plot([X[0] + 2, X[0] + 12], [X[0] + 2] * 2, color="white", lw=1.6, solid_capstyle="butt")
            ax.text(X[0] + 7, X[0] + 3.0, "10 nm", color="white", fontsize=6.0, ha="center", va="bottom", fontweight="bold",
                    path_effects=[patheffects.withStroke(linewidth=1.4, foreground="#2b0b3f")])   # over the rim
    cax = fig.add_axes([(3 * S + 2 * G + CBGAP) / WIDTH, M / HEIGHT, CBW / WIDTH, S / HEIGHT])
    cb = fig.colorbar(im, cax=cax)
    cb.set_ticks(TICKS)                                                 # the numbers and label: on the slide, LaTeX
    cb.ax.set_yticklabels([])
    cb.ax.tick_params(width=0.4, length=1.5)
    cb.outline.set_linewidth(0.4)
    OUT.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(OUT, transparent=True)                                  # the exact canvas: the slide places the titles
    return fig, dict(rel={k: float(np.abs(v).max() / norm) for k, v in rel.items()}, nm=q["nm"], amp=q["amp"], d0=d0,
                     dist=(float(q["dist"].min()), float(q["dist"].max())))


if __name__ == "__main__":
    fig, info = make()
    print(OUT, info)

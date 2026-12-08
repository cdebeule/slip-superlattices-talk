"""heterostrain_map.py: the heterostrain that curvature makes in the relaxed slip superlattice (part 3, slide
"curvature acts as a heterostrain"; CDB, Dec 8: "compute the local heterostrain from our calculations").

If the layers slip rather than stretch, the stacking phi = phi0 + u2 - u1 + h0 grad hbar changes as the heterostrain
eps_ij = h0 d_i d_j hbar. Here hbar is the average height of the relaxed AB bilayer on the lattice of nanoholes of
studies/Patterned-Bernal (period 20 nm, substrate 6 A rms; the bumps run turned upside down and rotated by 180 deg, as
in tunneling_maps.py), from tools/data/tunneling/bumps_fields.bin; its second derivatives by central differences on
the 0.1 nm grid. The map is the largest principal value |eps| of the tensor, in percent; the local moiré period is
L ~ a/|eps| and a twist theta (radians) gives the same period as |eps| = theta. No new relaxation: post-processing of
the exported fields only.
Usage: python3 tools/heterostrain_map.py; writes figures/bending-to-moire/heterostrain_map.svg and prints the numbers
quoted on the slide."""
import pathlib

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

import tunneling_maps as tm

ROOT = pathlib.Path(__file__).resolve().parent.parent
OUT = ROOT / "figures" / "bending-to-moire" / "heterostrain_map.svg"
H0 = 0.34                                         # interlayer distance (nm)
A = 0.246                                         # lattice constant (nm)
MM = 1 / 25.4
S, CBGAP, CBW, CBLAB, M = 34.0, 1.8, 2.2, 6.0, 1.2      # map side, gap, color bar width, room for its numbers (mm)
VMAX, TICKS = 3.5, [0, 1, 2, 3]                   # the color scale of |eps| (%)
WIDTH, HEIGHT = S + CBGAP + CBW + CBLAB, S + 2 * M


def fields():
    q = tm.load()                                 # HOLES = True: the lattice of nanoholes
    X = q["xs"] * q["nm"]                         # nm
    hb = 0.05 * (q["htop"] + q["hsub"])           # the average height (nm)
    dx = X[1] - X[0]
    d = lambda F, ax: np.gradient(F, dx, axis=ax)
    hxx, hyy, hxy = d(d(hb, 0), 0), d(d(hb, 1), 1), d(d(hb, 0), 1)
    exx, eyy, exy = H0 * hxx, H0 * hyy, H0 * hxy
    iso, shear = (exx + eyy) / 2, np.hypot((exx - eyy) / 2, exy)
    emax = np.maximum(np.abs(iso + shear), np.abs(iso - shear))
    slope = np.hypot(d(hb, 0), d(hb, 1))
    return dict(X=X, hb=hb, hsub=0.1 * q["hsub"], emax=emax, iso=iso, shear=shear, slope=slope, nm=q["nm"])


def make():
    import glob
    import subprocess
    from matplotlib import font_manager
    files = [subprocess.run(["fc-match", "-f", "%{file}", f"Noto Sans:style={style}"], capture_output=True,
                            text=True).stdout for style in ("Regular", "Bold")]
    files += glob.glob("/root/.julia/artifacts/*/fonts/NotoSans-Regular.ttf")[:1]
    for f in files:
        if pathlib.Path(f).name.startswith("NotoSans-"):
            font_manager.fontManager.addfont(f)
    plt.rcParams.update({"font.family": "Noto Sans", "font.size": 5.6, "svg.fonttype": "none", "axes.linewidth": 0.4,
                         "savefig.bbox": "standard"})
    q = fields()
    X = q["X"]
    ext = (X[0], X[-1], X[0], X[-1])
    fig = plt.figure(figsize=(WIDTH * MM, HEIGHT * MM))
    ax = fig.add_axes([0, M / HEIGHT, S / WIDTH, S / HEIGHT])
    im = ax.imshow(100 * q["emax"].T, origin="lower", extent=ext, cmap="RdPu", vmin=0, vmax=VMAX, interpolation="bilinear")
    lev = 0.5 * (q["hsub"].min() + q["hsub"].max())    # the rims of the nanoholes: the substrate at half depth
    ax.contour(X, X, q["hsub"].T, levels=[lev], colors="#555555", linewidths=0.35, linestyles=[(0, (2.2, 1.6))])
    ax.set_xticks([]), ax.set_yticks([])
    ax.plot([X[0] + 2, X[0] + 12], [X[0] + 2] * 2, color="black", lw=1.6, solid_capstyle="butt")
    ax.text(X[0] + 7, X[0] + 3.0, "10 nm", color="black", fontsize=5.6, ha="center", va="bottom", fontweight="bold")
    cax = fig.add_axes([(S + CBGAP) / WIDTH, M / HEIGHT, CBW / WIDTH, S / HEIGHT])
    cb = fig.colorbar(im, cax=cax)
    cb.set_ticks(TICKS)                                 # the numbers and label: on the slide, in LaTeX
    cb.ax.set_yticklabels([])
    cb.ax.tick_params(width=0.4, length=1.5)
    cb.outline.set_linewidth(0.4)
    OUT.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(OUT, transparent=True)
    e = 100 * q["emax"]
    info = dict(max=float(e.max()), median=float(np.median(e)), p90=float(np.percentile(e, 90)),
                iso=(float(100 * q["iso"].min()), float(100 * q["iso"].max())), shear=float(100 * q["shear"].max()),
                L_at_max=float(A / q["emax"].max()), L_at_median=float(A / np.median(q["emax"])),
                twist_deg=(float(np.degrees(np.median(q["emax"]))), float(np.degrees(q["emax"].max()))),
                slope_max=float(q["slope"].max()), hbar=(float(10 * q["hb"].min()), float(10 * q["hb"].max())))
    return fig, info


if __name__ == "__main__":
    fig, info = make()
    print(OUT)
    for k, v in info.items():
        print(f"  {k}: {v}")

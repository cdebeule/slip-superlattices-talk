"""energetics_figure.py: the energetics of the free-standing moirés (backup slide), from the sweeps of MoireRelaxBuckling's
studies/Suspended-TBG (18 shells; tools/data/suspended/phases_tbg.csv and phases_ghbnsc.csv, G/hBN with the supercells).

Top: the energy of the lowest state in the 2x1 and sqrt3 x sqrt3 supercells relative to the moiré (1x1) cell, per box
condition. Bottom: the rms height of the mid-surface hbar in the lowest state over the three cells (solid), and in the 1x1
cell only (dotted). CDB, Dec 8 (second pass): smaller panels, spaced; the keys in the empty corners of the top panels;
the stripes of twisted bilayer graphene with free contraction (the rms spike below 0.85 deg) named on the plot.
Usage: python3 tools/energetics_figure.py; writes figures/suspended/energetics.svg (and returns the figure)."""
import csv
import pathlib

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = pathlib.Path(__file__).resolve().parent.parent
DATA = ROOT / "tools" / "data" / "suspended"
OUT = ROOT / "figures" / "suspended" / "energetics.svg"
BOXES = {"free": ("free contraction", "#d9822b"), "iso": ("isotropic contraction", "#2a9d8f"),
         "fixed": ("fixed box (main slide)", "#1f4e9a")}
SIZES = dict(width_mm=136.0, height_mm=50.0)          # the canvas on the slide (CDB, Dec 8, 22:29: the notes back under it)
SYSTEMS = {"tbg": "twisted bilayer graphene", "ghbnsc": "graphene on hBN"}
MM = 1 / 25.4


def rows(system):
    out = {}
    for r in csv.DictReader(open(DATA / f"phases_{system}.csv")):
        out.setdefault(r["box"], []).append(r)
    for box in out:
        out[box].sort(key=lambda r: float(r["theta"]))
    return out


def _noto():
    """register Noto Sans with matplotlib (fontconfig knows it; matplotlib's cache may not)"""
    import subprocess
    from matplotlib import font_manager
    import glob
    files = [subprocess.run(["fc-match", "-f", "%{file}", f"Noto Sans:style={style}"], capture_output=True,
                            text=True).stdout for style in ("Regular", "Bold")]
    files += glob.glob("/root/.julia/artifacts/*/fonts/NotoSans-Regular.ttf")[:1]      # where fc-match does not see it
    files += glob.glob("/root/.julia/artifacts/*/fonts/NotoSans-Bold.ttf")[:1]
    for f in files:
        if pathlib.Path(f).name.startswith("NotoSans-"):
            font_manager.fontManager.addfont(f)


def make(width_mm=SIZES["width_mm"], height_mm=SIZES["height_mm"]):
    _noto()
    plt.rcParams.update({"font.family": "Noto Sans", "font.size": 6.0, "axes.labelsize": 6.0, "xtick.labelsize": 5.0,
                         "ytick.labelsize": 5.0, "legend.fontsize": 5.0, "axes.linewidth": 0.5, "xtick.major.width": 0.5,
                         "mathtext.fontset": "cm",
                         "ytick.major.width": 0.5, "xtick.major.size": 2.0, "ytick.major.size": 2.0, "svg.fonttype": "path",
                         "axes.spines.top": False, "axes.spines.right": False, "xtick.direction": "out",
                         "ytick.direction": "out", "legend.frameon": False})
    fig, axes = plt.subplots(2, 2, figsize=(width_mm * MM, height_mm * MM), sharex="col")
    for j, (system, title) in enumerate(SYSTEMS.items()):
        data = rows(system)
        ax_e, ax_r = axes[0, j], axes[1, j]
        for box, (label, col) in BOXES.items():
            rs = data[box]
            th = [float(r["theta"]) for r in rs]
            e1 = [float(r["E_1x1"]) for r in rs]
            for cell, ls in (("2x1", "-"), ("sqrt3", "--")):
                d = [1e3 * (float(r[f"E_{cell}"]) - b) for r, b in zip(rs, e1)]
                ax_e.plot(th, d, ls, color=col, lw=0.9)
            ax_r.plot(th, [float(r["rms_A"]) for r in rs], "-", color=col, lw=0.9)
            ax_r.plot(th, [float(r["rms_1x1"]) for r in rs], ":", color=col, lw=0.7)
            axes[0, 1].plot([], [], "-", color=col, lw=0.9, label=label) if j == 0 else None
        ax_e.axhline(0, color="#888888", lw=0.4)
        ax_e.set_title(title, fontsize=6.0, loc="center", pad=3)              # backups: no bold (CDB, Dec 7)
        ax_e.set_ylabel("supercell − moiré cell\n(μeV/cell)")               # CDB, Dec 8: what the notes said
        ax_r.set_ylabel(r"rms of $\bar h$ (Å)")                              # hbar and theta in LaTeX (CM)
        ax_r.set_xlabel(r"twist angle $\theta$ (°)")
        ax_r.set_xlim(0, 4)
        ax_r.set_ylim(bottom=0)
        ax_e.margins(x=0.0, y=0.04)
    # the keys in the empty corners, each with its own panels: the box conditions; the cells of the energies (top);
    # the lowest state and the moiré cell alone (bottom)
    axes[0, 1].legend(loc="lower right", handlelength=2.4)
    axes[0, 0].plot([], [], "-", color="#444444", lw=0.9, label=r"$2\times1$ cell")          # the cells in LaTeX;
    axes[0, 0].plot([], [], "--", color="#444444", lw=0.9, label=r"$\sqrt{3}\times\sqrt{3}$ cell")   # the key in the
    axes[0, 0].legend(loc="lower right", bbox_to_anchor=(1.1, -0.03), handlelength=1.3,              # empty corner,
                      borderaxespad=0.2)                                                             # clear of curves
    axes[1, 1].plot([], [], "-", color="#444444", lw=0.9, label="lowest state of the three cells")
    axes[1, 1].plot([], [], ":", color="#444444", lw=0.7, label="moiré cell alone")
    axes[1, 1].legend(loc="upper right", handlelength=2.4)
    # the spike of twisted bilayer graphene with free contraction: the stripes of the sqrt3 x sqrt3 cell (main phase strip)
    tbg_free = rows("tbg")["free"]
    t0, r0 = max(((float(r["theta"]), float(r["rms_A"])) for r in tbg_free if float(r["theta"]) <= 0.7),
                 key=lambda p: p[0])
    axes[1, 0].annotate("stripes", xy=(t0, r0), xytext=(t0 + 0.75, r0 + 1.2), fontsize=5.5,
                        arrowprops=dict(arrowstyle="-|>", lw=0.5, color="#333333", mutation_scale=5))
    fig.align_ylabels(axes[:, 0])
    fig.align_ylabels(axes[:, 1])
    fig.tight_layout(pad=0.8, h_pad=1.4, w_pad=4.0)
    OUT.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(OUT, transparent=True)
    return fig


if __name__ == "__main__":
    make()
    print(OUT)

"""title_figure.py: the 3D view of the slip superlattice (figures/title_slip_superlattice.png, on the summary slide):
AB bilayer graphene relaxed on a triangular lattice of substrate bumps (MoireRelaxBuckling, studies/Patterned-Bernal,
run bumps, phi = 0, isotropic box, rms height 6 A), from the fields that tools/data/title/hero_export.jl exported
(kept xz-compressed in tools/data/title). The rendering of CDB's Dec 7 notebook (results/notebook.ipynb, "Re-render the
3D figure: thinner honeycombs, stronger stacking colours"), in the talk's stacking-energy palette (svgkit.ENERGY; CDB,
Dec 8, 21:08); the poster-palette image is kept in figures/poster_palette.
Usage, from anywhere: python3 tools/title_figure.py"""
import lzma
import pathlib
import sys

import matplotlib
matplotlib.use("Agg")

ROOT = pathlib.Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "tools"))
from svgkit import ENERGY as _ENERGY  # noqa: E402

import csv
import numpy as np, matplotlib.pyplot as plt
from mpl_toolkits.mplot3d.art3d import Poly3DCollection, Line3DCollection
from scipy.interpolate import RegularGridInterpolator
from PIL import Image

raw = lzma.decompress((ROOT / "tools" / "data" / "title" / "hero_fields_A6.bin.xz").read_bytes())
n = int(np.frombuffer(raw[:8], np.int64)[0]); x0, x1, nm = np.frombuffer(raw[8:32], np.float64)
hsub, htop, gam = np.frombuffer(raw[32:], np.float64).reshape(3, n, n)
xs = np.linspace(x0, x1, n) * nm * 10
cut = list(csv.DictReader(open(ROOT / "tools" / "data" / "gamma_cut.csv")))
E_AA = float(cut[0]["gamma_meV_per_cell"])
ENERGY = np.array([[int(c[k:k + 2], 16) for k in (1, 3, 5)] for c in _ENERGY], float) / 255   # the talk's palette
def energy_rgb(t):
    s = np.clip(t, 0, 1) * (len(ENERGY) - 1); i = np.minimum(s.astype(int), len(ENERGY) - 2); f = (s - i)[..., None]
    return ENERGY[i] * (1 - f) + ENERGY[i + 1] * f
GAMMA = 0.5                                   # colour scale: (E/E_AA)^0.5, so that the weaker shifts show

zx, elev, azim, R = 4.0, 38, -60, 1.28 * nm * 10
gap = 3.4 * zx
gint = RegularGridInterpolator((xs, xs), gam.T)
ztop_ = RegularGridInterpolator((xs, xs), htop.T * zx)
zbot_ = RegularGridInterpolator((xs, xs), hsub.T * zx)
ztop, zbot = (lambda p: ztop_(p) + gap / 2), (lambda p: zbot_(p) - gap / 2)
corners = [np.array([R * np.cos(np.radians(60 * k)), R * np.sin(np.radians(60 * k))]) for k in range(7)]
N = 150
tri_pts, tris = [], []
for k in range(6):
    P0, P1, P2 = np.zeros(2), corners[k], corners[k + 1]
    idx = {}
    for i in range(N + 1):
        for j in range(N + 1 - i):
            idx[(i, j)] = len(tri_pts); tri_pts.append(P0 + (P1 - P0) * i / N + (P2 - P0) * j / N)
    for i in range(N):
        for j in range(N - i):
            tris.append((idx[(i, j)], idx[(i + 1, j)], idx[(i, j + 1)]))
            if j < N - i - 1:
                tris.append((idx[(i + 1, j)], idx[(i + 1, j + 1)], idx[(i, j + 1)]))
P = np.array(tri_pts); T = np.array(tris)
light = np.array([-0.5, 0.5, 0.75]); light /= np.linalg.norm(light)
def shading(V):
    e1, e2 = V[T[:, 1]] - V[T[:, 0]], V[T[:, 2]] - V[T[:, 0]]
    nrm = np.cross(e1, e2); nrm /= np.linalg.norm(nrm, axis=1, keepdims=True); nrm *= np.sign(nrm[:, 2:3])
    return np.clip(nrm @ light, 0, 1)
Vt = np.column_stack([P, ztop(P)]); Vb = np.column_stack([P, zbot(P)])
dt, db = shading(Vt), shading(Vb)
rgb_t = np.clip(energy_rgb((gint(P)[T].mean(axis=1) / E_AA) ** GAMMA) * (0.84 + 0.18 * dt[:, None]) + 0.06 * dt[:, None] ** 8, 0, 1)
rgb_b = np.clip(np.array([0.90, 0.90, 0.91]) * (0.82 + 0.20 * db[:, None]), 0, 1)
a = nm * 10 / 22
a1, a2 = np.array([a, 0.0]), np.array([a / 2, a * np.sqrt(3) / 2])
tau = (a1 + a2) / 3
inside = lambda x, y: (abs(y) <= np.sqrt(3) / 2 * R) & (np.sqrt(3) * abs(x) + abs(y) <= np.sqrt(3) * R)
def lattice(shift, zf, lift=0.4):
    K = int(R / a * 1.4) + 2; segs = []
    for i in range(-K, K + 1):
        for j in range(-K, K + 1):
            A = i * a1 + j * a2 + shift
            for b in (tau, tau - a1, tau - a2):
                p, q = A, A + b
                if inside(*p) and inside(*q):
                    t = np.linspace(0, 1, 4)[:, None]; pts = p + t * (q - p)
                    segs.append(np.column_stack([pts, zf(pts) + lift]))
    return segs
seg_b, seg_t = lattice(np.zeros(2), zbot), lattice(tau, ztop)
zlo, zhi = Vb[:, 2].min(), Vt[:, 2].max()
def frame():
    fig = plt.figure(figsize=(6.0, 4.6), dpi=300)
    fig.patch.set_alpha(0.0)
    ax = fig.add_axes([0, 0, 1, 1], projection="3d", computed_zorder=False)
    ax.set_facecolor((1, 1, 1, 0))
    ax.set_xlim(-R, R); ax.set_ylim(-R, R); ax.set_zlim(zlo, zhi)
    ax.set_box_aspect((2 * R, 2 * R, zhi - zlo)); ax.view_init(elev=elev, azim=azim); ax.set_axis_off()
    return fig, ax
def rim(ax, zf, color, lw):
    for k in range(6):
        t = np.linspace(0, 1, 160)[:, None]
        e = corners[k] + t * (corners[k + 1] - corners[k])
        ax.plot(e[:, 0], e[:, 1], zf(e), color=color, lw=lw)
def grab(fig):
    fig.canvas.draw()
    im = np.asarray(fig.canvas.buffer_rgba()).astype(float) / 255
    plt.close(fig)
    return im
def over(dst, src, alpha=1.0):
    a_s = src[..., 3:4] * alpha
    out = dst.copy()
    out[..., :3] = src[..., :3] * a_s + dst[..., :3] * dst[..., 3:4] * (1 - a_s)
    out[..., 3:4] = a_s + dst[..., 3:4] * (1 - a_s)
    out[..., :3] = np.where(out[..., 3:4] > 0, out[..., :3] / np.maximum(out[..., 3:4], 1e-9), 0)
    return out

fig, ax = frame()
ax.add_collection3d(Poly3DCollection(Vb[T], facecolors=rgb_b, edgecolors=rgb_b, linewidths=0.05))
ax.add_collection3d(Line3DCollection(seg_b, colors="#7a7a7a", linewidths=0.14, alpha=0.7))
rim(ax, zbot, "#6e6e6e", 0.5)
bottom = grab(fig)
fig, ax = frame()
ax.add_collection3d(Poly3DCollection(Vt[T], facecolors=rgb_t, edgecolors=rgb_t, linewidths=0.05))
topsurf = grab(fig)
fig, ax = frame()
ax.add_collection3d(Line3DCollection(seg_t, colors="#2a2a2a", linewidths=0.14, alpha=0.7))
rim(ax, ztop, "#3a3a3a", 0.6)
toplines = grab(fig)

# Methods:
# 1. Fields of one relaxed run of the Patterned-Bernal study (MoireRelaxBuckling): AB bilayer graphene on a triangular lattice of substrate bumps of period L (run bumps, phi = 0, isotropic box), exported by bernal_fields on a 421 x 421 grid.
# 2. The two sheets are the bottom layer (which follows the substrate) and the top layer, cut to a flat-top hexagon of circumradius 1.28 L, with heights and the 3.4 A interlayer distance both exaggerated 4 times.
# 3. The top sheet's colour is the stacking energy E of the local stacking (which includes the bending shift) on a square-root scale, (E/E_AA)^0.5, from 0 (AB and BA) to the energy of AA stacking (both from the study's stacking energy); the top sheet is drawn 82 % opaque, so that the bottom layer shows through.
# 4. Honeycomb lattices (top black, bottom grey, AB stacked) are drawn thin, for texture only: their lattice constant is L/22, about 37 times the real one.
# 5. Gentle Lambert shading from a light at the upper left.
img = over(bottom, topsurf, alpha=0.82)
img = over(img, toplines, alpha=1.0)
out = ROOT / "figures" / "title_slip_superlattice.png"
pic = Image.fromarray((np.clip(img, 0, 1) * 255).astype(np.uint8), "RGBA")
pic = pic.crop(pic.getbbox())
pic.save(out, dpi=(300, 300))
print("saved", out, pic.size, "; colour scale exponent", GAMMA)
